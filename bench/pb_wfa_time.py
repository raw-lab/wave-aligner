#!/usr/bin/env python3
"""Precise DP-vs-WFA timing for the application note.

For each read set, runs Wave 2.1, Wave 2.2 --gap-fill dp and Wave 2.2
--gap-fill wfa from the prebuilt index, N rounds in rotating order (output to
/dev/null, 2 threads), recording wall time (blocking wait4, no polling) and CPU
time (user + system from the same wait4), then one WAVE_PROF=1 single-thread
run per binary for the stage breakdown and the WFA counters.
Usage: pb_wfa_time.py [N] [OUT.json]   (WAVE21 / WAVE22 = the two binaries)"""
import json, os, re, subprocess, sys, time, statistics

os.chdir(os.path.dirname(os.path.abspath(__file__)))
N = int(sys.argv[1]) if len(sys.argv) > 1 else 5
W21 = os.environ.get("WAVE21", "/home/claude/fresh/v210/wave/target/release/wave")
W22 = os.environ.get("WAVE22", "/home/claude/wave/target/release/wave")
OUT = sys.argv[2] if len(sys.argv) > 2 else "results_pb_wfa.json"
SETS = [("ill", "out/pb_chr21.wave21.wav2", "chr21/ill_se.fq", "sr", []),
        ("ont_raw", "out/pb_chr21.wave21.wav2", "chr21/ont_raw.fq", "ont", []),
        ("ont_pol", "out/pb_chr21.wave21.wav2", "chr21/ont_pol.fq", "ont-hq", []),
        ("hifi", "out/pb_chr21.wave21.wav2", "chr21/hifi.fq", "hifi", []),
        ("real10k", "out/pb_chr21.wave21.wav2", "real/real10k.fq", "ont", []),
        ("real200mb", "out/pb_chr21.wave21.wav2", "real/real200mb.fq", "ont", []),
        ("rna_tx", "rna/out/pb_tx.wave21.wav2", "rna/data/reads.fq", "sr", ["-N", "100"]),
        ("rna_genome", "rna/out/pb_g.wave21.wav2", "rna/data/reads.fq", "sr", [])]
VARIANTS = [("wave21", W21, []), ("wave22dp", W22, ["--gap-fill", "dp"]), ("wave22wfa", W22, ["--gap-fill", "wfa"])]
env = dict(os.environ)
env.pop("MALLOC_MMAP_THRESHOLD_", None); env.pop("MALLOC_TRIM_THRESHOLD_", None)


def run(cmd, extra_env=None, threads="2"):
    e = dict(env, **(extra_env or {}))
    t0 = time.perf_counter()
    p = subprocess.Popen(cmd + ["-t", threads], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, env=e)
    _, st, ru = os.wait4(p.pid, 0)
    wall = time.perf_counter() - t0
    err = p.stderr.read().decode()
    p.returncode = os.waitstatus_to_exitcode(st)
    assert p.returncode == 0, (cmd, err[-500:])
    return wall, ru.ru_maxrss / 1024, err, ru.ru_utime + ru.ru_stime


res = {}
for name, idx, fq, preset, extra in SETS:
    walls = {v: [] for v, _, _ in VARIANTS}
    rss = {v: [] for v, _, _ in VARIANTS}
    cpus = {v: [] for v, _, _ in VARIANTS}
    for r in range(N):
        order = VARIANTS[r % 3:] + VARIANTS[:r % 3]
        for v, b, flags in order:
            w, m, _, c = run([b, "align", "-q", "-x", idx, fq, "-p", preset] + extra + flags)
            walls[v].append(round(w, 3)); rss[v].append(round(m, 1)); cpus[v].append(round(c, 3))
    prof = {}
    for v, b, flags in VARIANTS:
        _, _, err, _ = run([b, "align", "-q", "-x", idx, fq, "-p", preset] + extra + flags, {"WAVE_PROF": "1"}, threads="1")
        st = {m.group(1).strip(): float(m.group(2)) for m in re.finditer(r"\[prof\] (.{12}) +([0-9.]+)s", err)}
        wf = re.search(r"\[wfa\] gaps aligned (\d+)  declined to DP (\d+)  work units (\d+)", err)
        cells = sum(int(c) for c in re.findall(r"\[gap\].*cells +(\d+)", err))
        prof[v] = dict(stages_s=st, gap_dp_cells=cells, wfa_aligned=int(wf.group(1)) if wf else 0,
                       wfa_declined=int(wf.group(2)) if wf else 0, wfa_work=int(wf.group(3)) if wf else 0)
    res[name] = dict(walls=walls, rss=rss, cpus=cpus, median_cpu_s={v: statistics.median(x) for v, x in cpus.items()},
                     median_s={v: statistics.median(x) for v, x in walls.items()},
                     min_s={v: min(x) for v, x in walls.items()}, median_rss_mb={v: statistics.median(x) for v, x in rss.items()}, prof=prof)
    print(name, json.dumps(res[name]["median_s"]), json.dumps(res[name]["median_cpu_s"]),
          json.dumps({v: p["stages_s"].get("align gaps") for v, p in prof.items()}), flush=True)
json.dump(res, open(OUT, "w"), indent=1)
