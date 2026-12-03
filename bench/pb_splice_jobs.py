#!/usr/bin/env python3
"""Job list for the Wave 2.3 splice-aware benchmark: Wave --splice against HISAT2
(and minimap2's spliced presets for context) on GRCh38 chr21.

  pb_splice_jobs.py JOBS.json

Short reads: 1,000,000 simulated 150 bp RNA-seq reads (rna/data, sim_rna.py).
Long reads: 50,000 simulated nanopore-like cDNA reads, ~7 % errors
(rna/long, sim_rna_long.py), same transcriptome and TPMs.
Every mapper runs on 2 threads from a prebuilt index; index builds are separate
jobs. No annotation is given to any tool. Wave SAMs are kept; others removed
after scoring. Run with runjobs.py; timing repeats with cmp_repeat.py
(median of 3 for jobs under 120 s, output to /dev/null)."""
import json, os, sys

W = os.environ.get("WAVE23", "/home/claude/wave/target/release/wave")
E = os.environ.get("CMP_BIN", "/home/claude/tools/cmpenv/bin")
HS2, HS2B, MM2 = f"{E}/hisat2", f"{E}/hisat2-build", f"{E}/minimap2"
HERE = os.path.dirname(os.path.abspath(__file__))
ES = os.path.join(HERE, "rna", "eval_rna.py")
EL = os.path.join(HERE, "rna", "eval_rna_long.py")
REF = "rna/ref/chr21.fa"
SR, LR = "rna/data/reads.fq", "rna/long/reads.fq"
jobs = []
J = lambda **k: jobs.append(k)

J(id="idx/wave23/genome", cmd=f"{W} index -q -r {REF} -o rna/out/pb_g.wave23.wav2 -t 2", out=None, timeout=1800)
J(id="idx/hisat2/genome", cmd=f"{HS2B} -p 2 {REF} rna/out/pb_g.ht2", out=None, timeout=3600)
J(id="idx/minimap2-splicesr/genome", cmd=f"{MM2} -x splice:sr -t 2 -d rna/out/pb_g.mm2.splicesr.mmi {REF}", out=None, timeout=1800)
J(id="idx/minimap2-splice/genome", cmd=f"{MM2} -x splice -t 2 -d rna/out/pb_g.mm2.splice.mmi {REF}", out=None, timeout=1800)

sr_evals = lambda: {"genome": [ES, "genome", "{out}", "rna/data"], "junctions": [EL, "{out}", "rna/data"]}
lr_evals = lambda: {"junctions": [EL, "{out}", "rna/long"]}
WX = "rna/out/pb_g.wave23.wav2"
for tid, cmd, keep in [
    ("hisat2", f"{HS2} -p 2 -x rna/out/pb_g.ht2 -U {SR}", False),
    ("wave23-splice", f"{W} align -q -x {WX} {SR} -p splice:sr -t 2", True),
    ("wave23-splice-1pass", f"{W} align -q -x {WX} {SR} -p splice:sr -t 2 --single-pass", False),
    ("wave23-unspliced", f"{W} align -q -x {WX} {SR} -p sr -t 2", False),
    ("minimap2", f"{MM2} -ax splice:sr -t 2 rna/out/pb_g.mm2.splicesr.mmi {SR}", False),
]:
    out = f"rna/out/spl_sr_{tid}.sam"
    J(id=f"rna-sr/{tid}", cmd=cmd, out=out, timeout=3600, evals=sr_evals(), post=None if keep else f"rm -f {out}")

for tid, cmd, keep, to in [
    ("wave23-splice", f"{W} align -q -x {WX} {LR} -p splice -t 2", True, 3600),
    ("wave23-unspliced", f"{W} align -q -x {WX} {LR} -p ont -t 2", False, 3600),
    ("minimap2", f"{MM2} -ax splice -t 2 rna/out/pb_g.mm2.splice.mmi {LR}", False, 3600),
    ("hisat2", f"{HS2} -p 2 -x rna/out/pb_g.ht2 -U {LR}", False, 7200),
    ("hisat2-relaxed", f"{HS2} -p 2 --score-min L,0,-1.0 -x rna/out/pb_g.ht2 -U {LR}", False, 7200),
]:
    out = f"rna/out/spl_lr_{tid}.sam"
    J(id=f"rna-lr/{tid}", cmd=cmd, out=out, timeout=to, evals=lr_evals(), post=None if keep else f"rm -f {out}")

json.dump(jobs, open(sys.argv[1], "w"), indent=1)
print(len(jobs), "jobs", file=sys.stderr)
