//! SAM/BAM record formatting for the v2 mapper ([`crate::mapper`]).
//!
//! Formatting is a pure function of one read's mapping, so worker threads can
//! render records in parallel and the writer thread only concatenates bytes in
//! input order.
//!
//! Conventions (minimap2-compatible):
//! * primary: soft clips, full `SEQ`/`QUAL` in alignment orientation;
//! * supplementary (`0x800`): hard clips, `SEQ`/`QUAL` restricted to the
//!   aligned bases (so the CIGAR's query length always equals `SEQ` length);
//! * secondary (`0x100`): soft clips, `SEQ`/`QUAL` = `*`, MAPQ 0;
//! * tags: `NM`, `AS`, `de` (gap-compressed divergence), `tp` (P/S), `XS`
//!   (transcript strand of a spliced alignment, from its splice motifs), `SA` on
//!   every record of a split read (listing all *other* primary/supplementary
//!   alignments), optional `RG`.

use crate::io::bam::{cigar_code, reg2bin, seq_nibble};
use crate::cigar::CigarOp;
use crate::mapper::{Aln, Kind, ReadMap};
use crate::mmidx::Contig;

/// Formatting options.
#[derive(Clone, Debug, Default)]
pub struct FmtOpts {
    /// Emit `=`/`X` instead of `M`.
    pub eqx: bool,
    /// Read-group ID to attach as `RG:Z`.
    pub rg: Option<String>,
}

#[inline]
fn push_int(out: &mut Vec<u8>, v: i64) {
    if v < 0 {
        out.push(b'-');
        push_uint(out, (-v) as u64);
    } else {
        push_uint(out, v as u64);
    }
}

#[inline]
fn push_uint(out: &mut Vec<u8>, mut v: u64) {
    let mut buf = [0u8; 20];
    let mut i = 20;
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    out.extend_from_slice(&buf[i..]);
}

/// Collapse `=`/`X` into `M` unless `eqx`.
fn core_ops(a: &Aln, eqx: bool) -> Vec<CigarOp> {
    let mut v: Vec<CigarOp> = Vec::with_capacity(a.cigar.len());
    for c in &a.cigar {
        let op = if !eqx && (c.op == b'=' || c.op == b'X') { b'M' } else { c.op };
        match v.last_mut() {
            Some(l) if l.op == op => l.len += c.len,
            _ => v.push(CigarOp { op, len: c.len }),
        }
    }
    v
}

/// Full CIGAR with clips of the given op (`S` or `H`).
fn full_cigar(a: &Aln, qlen: usize, clip: u8, eqx: bool) -> Vec<CigarOp> {
    let mut v = Vec::with_capacity(a.cigar.len() + 2);
    if a.qs > 0 {
        v.push(CigarOp { op: clip, len: a.qs as u32 });
    }
    v.extend(core_ops(a, eqx));
    if a.qe < qlen {
        v.push(CigarOp { op: clip, len: (qlen - a.qe) as u32 });
    }
    v
}

fn push_cigar(out: &mut Vec<u8>, cig: &[CigarOp]) {
    for c in cig {
        push_uint(out, c.len as u64);
        out.push(c.op);
    }
}

/// Gap-compressed divergence (`de`): (mismatches + gap opens) / (matches + gap opens).
fn divergence(a: &Aln) -> f64 {
    let (mut m, mut x, mut g) = (0u64, 0u64, 0u64);
    for c in &a.cigar {
        match c.op {
            b'=' => m += c.len as u64,
            b'X' => {
                m += c.len as u64;
                x += c.len as u64;
            }
            b'I' | b'D' => g += 1,
            _ => {}
        }
    }
    if m + g == 0 {
        0.0
    } else {
        (x + g) as f64 / (m + g) as f64
    }
}

fn flag_of(a: &Aln) -> u16 {
    let mut f = 0u16;
    if a.rev {
        f |= 0x10;
    }
    match a.kind {
        Kind::Primary => {}
        Kind::Supplementary => f |= 0x800,
        Kind::Secondary => f |= 0x100,
    }
    f
}

/// `SA:Z` value for record `me` (other primary/supplementary alignments).
fn sa_tag(rm: &ReadMap, me: usize, contigs: &[Contig], eqx: bool) -> Option<Vec<u8>> {
    let n = rm.alns.iter().filter(|a| a.kind != Kind::Secondary).count();
    if n < 2 || rm.alns[me].kind == Kind::Secondary {
        return None;
    }
    let mut out = Vec::new();
    for (i, a) in rm.alns.iter().enumerate() {
        if i == me || a.kind == Kind::Secondary {
            continue;
        }
        out.extend_from_slice(contigs[a.contig].name.as_bytes());
        out.push(b',');
        push_uint(&mut out, a.pos + 1);
        out.push(b',');
        out.push(if a.rev { b'-' } else { b'+' });
        out.push(b',');
        push_cigar(&mut out, &full_cigar(a, rm.qlen, b'S', eqx));
        out.push(b',');
        push_uint(&mut out, a.mapq as u64);
        out.push(b',');
        push_uint(&mut out, a.nm as u64);
        out.push(b';');
    }
    Some(out)
}

#[inline]
fn comp(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'a' => b't',
        b'c' => b'g',
        b'g' => b'c',
        b't' => b'a',
        b'N' => b'N',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x => x,
    }
}

/// Oriented SEQ/QUAL slices for an alignment: `[lo, hi)` of the oriented read.
fn oriented(seq: &[u8], qual: Option<&[u8]>, rev: bool, lo: usize, hi: usize, s_out: &mut Vec<u8>, q_out: &mut Vec<u8>) {
    s_out.clear();
    q_out.clear();
    let n = seq.len();
    if rev {
        for i in lo..hi {
            s_out.push(comp(seq[n - 1 - i]));
        }
        if let Some(q) = qual {
            for i in lo..hi {
                q_out.push(q[n - 1 - i]);
            }
        }
    } else {
        s_out.extend_from_slice(&seq[lo..hi]);
        if let Some(q) = qual {
            q_out.extend_from_slice(&q[lo..hi]);
        }
    }
}

/// Append the SAM lines for one read to `out`.
pub fn sam_read(out: &mut Vec<u8>, name: &[u8], seq: &[u8], qual: Option<&[u8]>, rm: &ReadMap, contigs: &[Contig], o: &FmtOpts) {
    let mut sb = Vec::new();
    let mut qb = Vec::new();
    if rm.alns.is_empty() {
        out.extend_from_slice(name);
        out.extend_from_slice(b"\t4\t*\t0\t0\t*\t*\t0\t0\t");
        out.extend_from_slice(if seq.is_empty() { b"*" } else { seq });
        out.push(b'\t');
        match qual {
            Some(q) if !q.is_empty() => out.extend_from_slice(q),
            _ => out.push(b'*'),
        }
        if let Some(rg) = &o.rg {
            out.extend_from_slice(b"\tRG:Z:");
            out.extend_from_slice(rg.as_bytes());
        }
        out.push(b'\n');
        return;
    }
    for (i, a) in rm.alns.iter().enumerate() {
        out.extend_from_slice(name);
        out.push(b'\t');
        push_uint(out, flag_of(a) as u64);
        out.push(b'\t');
        out.extend_from_slice(contigs[a.contig].name.as_bytes());
        out.push(b'\t');
        push_uint(out, a.pos + 1);
        out.push(b'\t');
        push_uint(out, a.mapq as u64);
        out.push(b'\t');
        let clip = if a.kind == Kind::Supplementary { b'H' } else { b'S' };
        push_cigar(out, &full_cigar(a, rm.qlen, clip, o.eqx));
        out.extend_from_slice(b"\t*\t0\t0\t");
        match a.kind {
            Kind::Secondary => out.extend_from_slice(b"*\t*"),
            Kind::Primary | Kind::Supplementary => {
                let (lo, hi) = if a.kind == Kind::Primary { (0, rm.qlen) } else { (a.qs, a.qe) };
                oriented(seq, qual, a.rev, lo, hi, &mut sb, &mut qb);
                out.extend_from_slice(&sb);
                out.push(b'\t');
                if qual.is_some() {
                    out.extend_from_slice(&qb);
                } else {
                    out.push(b'*');
                }
            }
        }
        out.extend_from_slice(b"\tNM:i:");
        push_uint(out, a.nm as u64);
        out.extend_from_slice(b"\tAS:i:");
        push_int(out, a.score as i64);
        out.extend_from_slice(b"\tde:f:");
        let de = divergence(a);
        out.extend_from_slice(format!("{:.4}", de).as_bytes());
        out.extend_from_slice(if a.kind == Kind::Secondary { b"\ttp:A:S" } else { b"\ttp:A:P" });
        if a.strand != 0 {
            out.extend_from_slice(b"\tXS:A:");
            out.push(a.strand);
        }
        if let Some(sa) = sa_tag(rm, i, contigs, o.eqx) {
            out.extend_from_slice(b"\tSA:Z:");
            out.extend_from_slice(&sa);
        }
        if let Some(rg) = &o.rg {
            out.extend_from_slice(b"\tRG:Z:");
            out.extend_from_slice(rg.as_bytes());
        }
        out.push(b'\n');
    }
}

fn bam_record(
    out: &mut Vec<u8>,
    name: &[u8],
    refid: i32,
    pos: i32,
    mapq: u8,
    flag: u16,
    cigar: &[CigarOp],
    rlen: i64,
    seq: &[u8],
    qual: Option<&[u8]>,
    tags: &[u8],
) {
    let start = out.len();
    out.extend_from_slice(&[0u8; 4]); // block_size placeholder
    out.extend_from_slice(&refid.to_le_bytes());
    out.extend_from_slice(&pos.to_le_bytes());
    out.push((name.len() + 1).min(255) as u8);
    out.push(mapq);
    let bin = if pos < 0 { 4680 } else { reg2bin(pos, (pos as i64 + rlen.max(1)) as i32) };
    out.extend_from_slice(&bin.to_le_bytes());
    // CIGARs longer than 65535 ops go to a CG:B,I tag with a kSmN placeholder.
    let long = cigar.len() > 65535;
    let n_cig = if long { 2 } else { cigar.len() };
    out.extend_from_slice(&(n_cig as u16).to_le_bytes());
    out.extend_from_slice(&flag.to_le_bytes());
    out.extend_from_slice(&(seq.len() as i32).to_le_bytes());
    out.extend_from_slice(&(-1i32).to_le_bytes());
    out.extend_from_slice(&(-1i32).to_le_bytes());
    out.extend_from_slice(&0i32.to_le_bytes());
    out.extend_from_slice(&name[..name.len().min(254)]);
    out.push(0);
    if long {
        let ql = seq.len() as u32;
        out.extend_from_slice(&((ql << 4) | 4).to_le_bytes());
        out.extend_from_slice(&(((rlen as u32) << 4) | 3).to_le_bytes());
    } else {
        for c in cigar {
            out.extend_from_slice(&((c.len << 4) | cigar_code(c.op)).to_le_bytes());
        }
    }
    let mut i = 0;
    while i < seq.len() {
        let hi = seq_nibble(seq[i]);
        let lo = if i + 1 < seq.len() { seq_nibble(seq[i + 1]) } else { 0 };
        out.push((hi << 4) | lo);
        i += 2;
    }
    match qual {
        Some(q) if q.len() == seq.len() => out.extend(q.iter().map(|&c| c.saturating_sub(33))),
        _ => out.extend(std::iter::repeat(0xffu8).take(seq.len())),
    }
    out.extend_from_slice(tags);
    if long {
        out.extend_from_slice(b"CGBI");
        out.extend_from_slice(&(cigar.len() as u32).to_le_bytes());
        for c in cigar {
            out.extend_from_slice(&((c.len << 4) | cigar_code(c.op)).to_le_bytes());
        }
    }
    let bs = (out.len() - start - 4) as i32;
    out[start..start + 4].copy_from_slice(&bs.to_le_bytes());
}

fn bam_tag_z(t: &mut Vec<u8>, key: &[u8; 2], v: &[u8]) {
    t.extend_from_slice(key);
    t.push(b'Z');
    t.extend_from_slice(v);
    t.push(0);
}

/// Append pre-encoded BAM records (with block sizes) for one read to `out`.
pub fn bam_read(out: &mut Vec<u8>, name: &[u8], seq: &[u8], qual: Option<&[u8]>, rm: &ReadMap, contigs: &[Contig], o: &FmtOpts) {
    let mut tags = Vec::new();
    if rm.alns.is_empty() {
        if let Some(rg) = &o.rg {
            bam_tag_z(&mut tags, b"RG", rg.as_bytes());
        }
        bam_record(out, name, -1, -1, 0, 0x4, &[], 0, seq, qual, &tags);
        return;
    }
    let mut sb = Vec::new();
    let mut qb = Vec::new();
    for (i, a) in rm.alns.iter().enumerate() {
        tags.clear();
        tags.extend_from_slice(b"NMi");
        tags.extend_from_slice(&(a.nm as i32).to_le_bytes());
        tags.extend_from_slice(b"ASi");
        tags.extend_from_slice(&a.score.to_le_bytes());
        tags.extend_from_slice(b"def");
        tags.extend_from_slice(&(divergence(a) as f32).to_le_bytes());
        tags.extend_from_slice(b"tpA");
        tags.push(if a.kind == Kind::Secondary { b'S' } else { b'P' });
        if a.strand != 0 {
            tags.extend_from_slice(b"XSA");
            tags.push(a.strand);
        }
        if let Some(sa) = sa_tag(rm, i, contigs, o.eqx) {
            bam_tag_z(&mut tags, b"SA", &sa);
        }
        if let Some(rg) = &o.rg {
            bam_tag_z(&mut tags, b"RG", rg.as_bytes());
        }
        let clip = if a.kind == Kind::Supplementary { b'H' } else { b'S' };
        let cig = full_cigar(a, rm.qlen, clip, o.eqx);
        match a.kind {
            Kind::Secondary => {
                sb.clear();
                qb.clear();
            }
            Kind::Primary => oriented(seq, qual, a.rev, 0, rm.qlen, &mut sb, &mut qb),
            Kind::Supplementary => oriented(seq, qual, a.rev, a.qs, a.qe, &mut sb, &mut qb),
        }
        let q = if qual.is_some() && !sb.is_empty() { Some(&qb[..]) } else { None };
        bam_record(out, name, a.contig as i32, a.pos as i32, a.mapq, flag_of(a), &cig, a.rlen as i64, &sb, q, &tags);
    }
}

/// SAM header for the v2 reference dictionary.
pub fn sam_header(contigs: &[Contig], pg_cl: &str, rg_line: Option<&str>) -> String {
    let mut h = String::from("@HD\tVN:1.6\tSO:unsorted\tGO:query\n");
    for c in contigs {
        h.push_str(&format!("@SQ\tSN:{}\tLN:{}\n", c.name, c.len));
    }
    if let Some(rg) = rg_line {
        h.push_str(rg);
        h.push('\n');
    }
    h.push_str(&format!("@PG\tID:wave\tPN:wave\tVN:{}\tCL:{}\n", env!("CARGO_PKG_VERSION"), pg_cl));
    h
}
