//! Multi-node read mapping with HydraMPP (`hydra-mpp` crate, RAW Lab).
//!
//! The unit of distribution is a **read batch** (≈`--batch-mb` megabases):
//! the host streams the FASTQ, submits each batch as the registered task
//! `wave_map`, keeps a bounded window of batches in flight across all nodes, and
//! writes results back **in input order**. Every node (host included) maps its
//! batch with rayon over its own cores, so HydraMPP's per-task overhead (~0.1 ms)
//! is amortised over seconds of work and fine-grained parallelism stays in rayon
//! — the composition HydraMPP's documentation recommends.
//!
//! Roles (flags are HydraMPP's own, parsed before the Wave CLI):
//! * `--hydra`                      local HydraMPP runtime on this machine
//! * `--hydra-host [--hydra-port P]` coordinator: maps locally and on clients
//! * `--hydra-client HOST`          worker: loads the same index, serves batches
//! * `--hydra-slurm NODELIST`       head node; `srun`s clients on the allocation
//!
//! Each node loads the index named on its own command line (`-x idx.wav2`), so
//! the index must be readable on every node (shared filesystem or copied).

use std::collections::VecDeque;
use std::sync::mpsc;
use std::time::Instant;

use anyhow::{Context, Result};
use hydra_mpp::prelude::*;
use hydra_mpp::Mode;

use crate::{fmt_opts, init_mapper, load_index, map_batch, spawn_reader, AlignArgs, Batch, Sink, INDEX, MAPPER};
use wave::dp::GapFill;
use wave::mapper::MapOpts;
use wave::io::rec::{self, FmtOpts};

/// Task argument: (preset, best_n, occ_frac, min_chain_score, zdrop, max_iter,
/// WFA (gap, read) budgets (None = DP gap fill), eqx, bam, rg_id ("" = none),
/// names, seqs, quals).
type TaskIn = (
    String,
    u32,
    Option<f64>,
    Option<i32>,
    Option<i32>,
    Option<u64>,
    Option<(u32, u32)>,
    bool,
    bool,
    String,
    Vec<String>,
    Vec<Vec<u8>>,
    Vec<Vec<u8>>,
);
/// Task result: (rendered SAM/BAM bytes, mapped reads).
type TaskOut = (Vec<u8>, u64);

/// Split HydraMPP's `--hydra-*` flags from the rest of the command line.
pub(crate) fn split_args(raw: Vec<String>) -> (Option<Config>, Vec<String>) {
    if !raw.iter().skip(1).any(|a| a.starts_with("--hydra-")) {
        return (None, raw);
    }
    let cfg = Config::parse(raw[1..].iter().cloned());
    let mut args = vec![raw[0].clone()];
    args.extend(cfg.rest_args().iter().cloned());
    (Some(cfg), args)
}

fn task_map(arg: TaskIn) -> TaskOut {
    let (preset, best_n, occ, mcs, zd, mi, wfa, eqx, bam, rg, names, seqs, quals) = arg;
    let m = MAPPER.get_or_init(|| {
        let mut o = MapOpts::preset(&preset).expect("preset validated by host");
        o.best_n = best_n as usize;
        if let Some(f) = occ {
            o.occ_frac = f;
        }
        if let Some(v) = mcs {
            o.min_chain_score = v;
        }
        if let Some(z) = zd {
            o.zdrop = z;
        }
        if let Some(x) = mi {
            o.max_iter = x as usize;
        }
        if let Some((budget_pct, read_pct)) = wfa {
            o.gap_fill = GapFill::Wfa { budget_pct, read_pct };
        }
        wave::mapper::Mapper::new(INDEX.get().expect("node loaded its index before serving"), o)
    });
    let fmt = FmtOpts { eqx, rg: if rg.is_empty() { None } else { Some(rg) } };
    let b = Batch { names, seqs, quals };
    map_batch(m, &b, &fmt, bam)
}

pub(crate) fn cmd_align_hydra(a: AlignArgs, hcfg: Option<Config>) -> Result<()> {
    crate::configure_threads(a.map.threads);
    let opts = a.map.opts()?;
    if opts.splice {
        anyhow::bail!("splice mode (--splice / splice presets) runs on one node in this version; drop the HydraMPP flags");
    }
    load_index(&a.src, a.map.k, a.map.w)?;
    let hydra = Hydra::new();
    hydra.register("wave_map", task_map);
    let cfg = hcfg.unwrap_or_else(Config::local);
    if let Mode::Client { .. } = cfg.mode {
        // Serves batches until the host disconnects, then exits the process.
        hydra.init(cfg).map_err(|e| anyhow::anyhow!("HydraMPP client: {e}"))?;
        return Ok(());
    }
    if a.reads.is_empty() {
        anyhow::bail!("no read files given");
    }
    let m = init_mapper(opts);
    hydra.init(cfg).map_err(|e| anyhow::anyhow!("HydraMPP init: {e}"))?;
    let nodes = hydra.nodes().map_err(|e| anyhow::anyhow!("HydraMPP nodes: {e}"))?;
    let cpus: usize = nodes.iter().map(|n| n.total_cpus).sum::<usize>().max(1);
    let window = (2 * cpus).max(2);
    eprintln!("[wave] HydraMPP: {} node(s), {} CPU slot(s), {} batches in flight", nodes.len(), cpus, window);

    let (fmt, rg_line): (FmtOpts, Option<String>) = fmt_opts(&a)?;
    let header = rec::sam_header(&m.idx.contigs, &std::env::args().collect::<Vec<_>>().join(" "), rg_line.as_deref());
    let sink = Sink::open(a.out.as_deref(), a.bam, &header, &m.idx.contigs)?;
    let (wtx, wrx) = mpsc::sync_channel::<Vec<u8>>(4);
    let writer = std::thread::spawn(move || -> std::io::Result<()> {
        let mut sink = sink;
        for bytes in wrx {
            sink.write(&bytes)?;
        }
        sink.finish()
    });
    let t = Instant::now();
    let (rx, reader) = spawn_reader(a.reads.clone(), a.map.batch_mb.max(1) << 20, 200_000, 2);
    let mut inflight: VecDeque<(JobId, usize)> = VecDeque::new();
    let (mut total, mut mapped) = (0u64, 0u64);
    let drain_one = |inflight: &mut VecDeque<(JobId, usize)>, total: &mut u64, mapped: &mut u64| -> Result<()> {
        let (id, n) = inflight.pop_front().expect("non-empty");
        let (bytes, nm): TaskOut = hydra.get_blocking(id).map_err(|e| anyhow::anyhow!("HydraMPP batch failed: {e}"))?;
        *total += n as u64;
        *mapped += nm;
        wtx.send(bytes).context("writer closed")?;
        Ok(())
    };
    for b in rx {
        let n = b.seqs.len();
        let arg: TaskIn = (
            a.map.preset.clone(),
            a.map.best_n as u32,
            a.map.occ_frac,
            a.map.min_chain_score,
            a.map.zdrop,
            a.map.max_iter.map(|x| x as u64),
            match a.map.gap_fill() {
                GapFill::Wfa { budget_pct, read_pct } => Some((budget_pct, read_pct)),
                GapFill::Dp => None,
            },
            fmt.eqx,
            a.bam,
            fmt.rg.clone().unwrap_or_default(),
            b.names,
            b.seqs,
            b.quals,
        );
        let id = hydra.remote("wave_map", &arg).map_err(|e| anyhow::anyhow!("HydraMPP submit: {e}"))?;
        inflight.push_back((id, n));
        while inflight.len() >= window {
            drain_one(&mut inflight, &mut total, &mut mapped)?;
        }
    }
    while !inflight.is_empty() {
        drain_one(&mut inflight, &mut total, &mut mapped)?;
    }
    drop(wtx);
    reader.join().map_err(|_| anyhow::anyhow!("reader thread panicked"))??;
    writer.join().map_err(|_| anyhow::anyhow!("writer thread panicked"))??;
    hydra.shutdown();
    eprintln!(
        "[wave] HydraMPP: {} reads, {} mapped ({:.2}%), {:.2}s",
        total,
        mapped,
        100.0 * mapped as f64 / total.max(1) as f64,
        t.elapsed().as_secs_f64()
    );
    Ok(())
}
