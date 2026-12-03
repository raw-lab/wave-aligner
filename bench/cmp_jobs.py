#!/usr/bin/env python3
"""Job lists for the wide comparison: Wave vs bwa, bowtie2, HISAT2, minimap2 (C),
salmon, kallisto, bonefish and minimap2-pure-rs.

  cmp_jobs.py dna JOBS.json    chr21 DNA: index builds, short + long reads
  cmp_jobs.py rna JOBS.json    RNA-seq: transcriptome quantification and mapping,
                               genome (spliced) mapping

Tools come from the environment (WAVE, BONEFISH, MM2PURE, CMP_BIN = directory with
bwa, bowtie2, hisat2, minimap2, salmon, kallisto; SALMON1 = salmon 1.x binary).
One-step mappers (Wave, minimap2, bonefish, minimap2-pure-rs) are timed both
building the index in the run and from a prebuilt index; two-step tools (bwa,
bowtie2, HISAT2, salmon, kallisto) always build the index as a separate command,
so their end-to-end cost is index build + mapping (see cmp_tables.py)."""
import json, os, sys

W = os.environ.get("WAVE", "/home/claude/wave/target/release/wave")
B = os.environ.get("BONEFISH", "/home/claude/tools/bonefish/bin/bonefish")
M = os.environ.get("MM2PURE", "/home/claude/tools/mm2pure/bin/minimap2-pure-rs")
E = os.environ.get("CMP_BIN", "/home/claude/tools/cmpenv/bin")
S1 = os.environ.get("SALMON1", "/home/claude/tools/salmon1/bin/salmon")
BWA, BT2, BT2B, HS2, HS2B = f"{E}/bwa", f"{E}/bowtie2", f"{E}/bowtie2-build", f"{E}/hisat2", f"{E}/hisat2-build"
MM2, SAL, KAL = f"{E}/minimap2", f"{E}/salmon", f"{E}/kallisto"
HERE = os.path.dirname(os.path.abspath(__file__))
ZE = os.path.join(HERE, "zero_err.py")
ER = os.path.join(HERE, "rna", "eval_rna.py")
jobs = []
J = lambda **k: jobs.append(k)

if sys.argv[1] == "dna":
    REF = "ref/grch38_chr21.fa"
    ds = {  # name: reads, eval, wave, bonefish, mm2pure, minimap2, bwa (None = not run)
        "ill":       ("chr21/ill_se.fq",   "chr21/ill_se.truth",  "sr",     "dna",  "sr",       "sr",       ""),
        "ont_raw":   ("chr21/ont_raw.fq",  "chr21/ont_raw.truth", "ont",    "dna",  "map-ont",  "map-ont",  "-x ont2d"),
        "ont_pol":   ("chr21/ont_pol.fq",  "chr21/ont_pol.truth", "ont-hq", "dna",  "map-ont",  "lr:hq",    "-x ont2d"),
        "hifi":      ("chr21/hifi.fq",     "chr21/hifi.truth",    "hifi",   "hifi", "map-hifi", "map-hifi", ""),
        "real10k":   ("real/real10k.fq",   None,                  "ont",    "dna",  "map-ont",  "map-ont",  "-x ont2d"),
        "real200mb": ("real/real200mb.fq", None,                  "ont",    "dna",  "map-ont",  "map-ont",  "-x ont2d"),
    }
    mmi = lambda tool, p: f"out/c_chr21.{tool}.{p.replace(':', '_')}.mmi"
    # ---- index builds ----
    J(id="idx/wave/chr21", cmd=f"{W} index -q -r {REF} -o out/c_chr21.wav2 -t 2", out=None, timeout=900)
    J(id="idx/bonefish/chr21", cmd=f"{B} -t 2 -d out/c_chr21.bf.idx {REF}", out=None, timeout=900)
    for p in ["map-ont", "map-hifi", "sr"]:
        J(id=f"idx/mm2pure-{p}/chr21", cmd=f"{M} -x {p} -t 2 -d {mmi('mmp', p)} {REF}", out=None, timeout=900)
    for p in ["map-ont", "lr:hq", "map-hifi", "sr"]:
        J(id=f"idx/minimap2-{p}/chr21", cmd=f"{MM2} -x {p} -t 2 -d {mmi('mm2', p)} {REF}", out=None, timeout=900)
    J(id="idx/bwa/chr21", cmd=f"{BWA} index -p out/c_chr21.bwa {REF}", out=None, timeout=3600)
    J(id="idx/bowtie2/chr21", cmd=f"{BT2B} --threads 2 {REF} out/c_chr21.bt2", out=None, timeout=3600)
    J(id="idx/hisat2/chr21", cmd=f"{HS2B} -p 2 {REF} out/c_chr21.ht2", out=None, timeout=3600)
    # ---- mapping ----
    for name, (fq, truth, wp, bp, mp, m2, bw) in ds.items():
        ev = ["truth", truth] if truth else ["real"]
        evs = {"zero_error": [ZE, "{out}", truth]} if truth else {}
        one = [("wave", f"{W} align -q -r {REF} {fq} -p {wp} -t 2", f"{W} align -q -x out/c_chr21.wav2 {fq} -p {wp} -t 2"),
               ("bonefish", f"{B} -x {bp} -t 2 -a {REF} {fq}", f"{B} -x {bp} -t 2 -a out/c_chr21.bf.idx {fq}"),
               ("mm2pure", f"{M} -x {mp} -t 2 -a {REF} {fq}", f"{M} -x {mp} -t 2 -a {mmi('mmp', mp)} {fq}"),
               ("minimap2", f"{MM2} -x {m2} -t 2 -a {REF} {fq}", f"{MM2} -x {m2} -t 2 -a {mmi('mm2', m2)} {fq}")]
        for tool, cb, cp in one:
            J(id=f"build/{tool}/{name}", cmd=cb, out=f"out/c_{tool}_{name}.sam", timeout=3600, eval=ev, evals=evs)
            J(id=f"pre/{tool}/{name}", cmd=cp, out="/dev/null", timeout=3600)
        J(id=f"pre/bwa/{name}", cmd=f"{BWA} mem -t 2 {bw} out/c_chr21.bwa {fq}".replace("  ", " "),
          out=f"out/c_bwa_{name}.sam", timeout=3600, eval=ev, evals=evs)
        if name == "ill":
            J(id="pre/bowtie2/ill", cmd=f"{BT2} -p 2 -x out/c_chr21.bt2 -U {fq}", out="out/c_bowtie2_ill.sam", timeout=3600, eval=ev, evals=evs)
            J(id="pre/hisat2/ill", cmd=f"{HS2} -p 2 --no-spliced-alignment -x out/c_chr21.ht2 -U {fq}", out="out/c_hisat2_ill.sam",
              timeout=3600, eval=ev, evals=evs)

elif sys.argv[1] == "rna":
    D, O, G = "rna/data", "rna/out", "rna/ref/chr21.fa"
    TX, FQ = f"{D}/tx.fa", f"{D}/reads.fq"
    q = lambda f, fmt: [ER, "quant", f, fmt, D]
    # ---- transcriptome indexes ----
    J(id="rna/idx/salmon/tx", pre=f"rm -rf {O}/tx_salmon2", cmd=f"{SAL} index -t {TX} -i {O}/tx_salmon2 -k 31 -p 2", out=None, timeout=1800)
    J(id="rna/idx/salmon1/tx", pre=f"rm -rf {O}/tx_salmon1", cmd=f"{S1} index -t {TX} -i {O}/tx_salmon1 -k 31 -p 2", out=None, timeout=1800)
    J(id="rna/idx/kallisto/tx", cmd=f"{KAL} index -t 2 -i {O}/tx.kallisto.idx {TX}", out=None, timeout=1800)
    J(id="rna/idx/wave/tx", cmd=f"{W} index -q -r {TX} -o {O}/tx.wav2 -t 2", out=None, timeout=1800)
    J(id="rna/idx/bowtie2/tx", cmd=f"{BT2B} --threads 2 {TX} {O}/tx.bt2", out=None, timeout=1800)
    J(id="rna/idx/bwa/tx", cmd=f"{BWA} index -p {O}/tx.bwa {TX}", out=None, timeout=1800)
    J(id="rna/idx/minimap2/tx", cmd=f"{MM2} -x sr -t 2 -d {O}/tx.mm2.sr.mmi {TX}", out=None, timeout=1800)
    J(id="rna/idx/mm2pure/tx", cmd=f"{M} -x sr -t 2 -d {O}/tx.mmp.sr.mmi {TX}", out=None, timeout=1800)
    # ---- pseudo-alignment quantifiers ----
    J(id="rna/quant/salmon", pre=f"rm -rf {O}/q_salmon2", cmd=f"{SAL} quant -i {O}/tx_salmon2 -l A -r {FQ} -p 2 -o {O}/q_salmon2",
      out=None, timeout=3600, eval=q(f"{O}/q_salmon2/quant.sf", "salmon"))
    J(id="rna/quant/salmon1", pre=f"rm -rf {O}/q_salmon1", cmd=f"{S1} quant -i {O}/tx_salmon1 -l A -r {FQ} -p 2 -o {O}/q_salmon1",
      out=None, timeout=3600, eval=q(f"{O}/q_salmon1/quant.sf", "salmon"))
    J(id="rna/quant/kallisto", pre=f"rm -rf {O}/q_kallisto", cmd=f"{KAL} quant -i {O}/tx.kallisto.idx --single -l 250 -s 25 -t 2 -o {O}/q_kallisto {FQ}",
      out=None, timeout=3600, eval=q(f"{O}/q_kallisto/abundance.tsv", "kallisto"))
    # ---- aligners against the transcriptome, then salmon's alignment-mode EM ----
    tx_al = [("wave", f"{W} align -q -x {O}/tx.wav2 {FQ} -p sr -N 100 -t 2"),
             ("bowtie2", f"{BT2} -p 2 -k 100 -x {O}/tx.bt2 -U {FQ}"),
             ("bwa", f"{BWA} mem -t 2 -a {O}/tx.bwa {FQ}"),
             ("minimap2", f"{MM2} -ax sr --secondary=yes -N 100 -t 2 {O}/tx.mm2.sr.mmi {FQ}"),
             ("mm2pure", f"{M} -ax sr --secondary=yes -N 100 -t 2 {O}/tx.mmp.sr.mmi {FQ}")]
    for tool, cmd in tx_al:
        sam = f"{O}/tx_{tool}.sam"
        J(id=f"rna/txmap/{tool}", cmd=cmd, out=sam, timeout=3600,
          evals={"txmap": [ER, "txmap", "{out}", D], "primary_counts": [ER, "quant", "{out}", "samcount", D]})
        J(id=f"rna/txquant/{tool}+salmon", pre=f"rm -rf {O}/qa_{tool}", cmd=f"{SAL} quant -t {TX} -l A -a {sam} -p 2 -o {O}/qa_{tool}",
          out=None, timeout=3600, eval=q(f"{O}/qa_{tool}/quant.sf", "salmon"), post=f"rm -f {sam}")
    # ---- genome (spliced) mapping ----
    J(id="rna/idx/hisat2/genome", cmd=f"{HS2B} -p 2 {G} {O}/g.ht2", out=None, timeout=3600)
    J(id="rna/idx/bowtie2/genome", cmd=f"{BT2B} --threads 2 {G} {O}/g.bt2", out=None, timeout=3600)
    J(id="rna/idx/bwa/genome", cmd=f"{BWA} index -p {O}/g.bwa {G}", out=None, timeout=3600)
    J(id="rna/idx/wave/genome", cmd=f"{W} index -q -r {G} -o {O}/g.wav2 -t 2", out=None, timeout=1800)
    J(id="rna/idx/minimap2/genome", cmd=f"{MM2} -x splice:sr -t 2 -d {O}/g.mm2.splicesr.mmi {G}", out=None, timeout=1800)
    J(id="rna/idx/mm2pure/genome", cmd=f"{M} -x sr -t 2 -d {O}/g.mmp.sr.mmi {G}", out=None, timeout=1800)
    g_al = [("hisat2", f"{HS2} -p 2 -x {O}/g.ht2 -U {FQ}"),
            ("minimap2", f"{MM2} -ax splice:sr -t 2 {O}/g.mm2.splicesr.mmi {FQ}"),
            ("wave", f"{W} align -q -x {O}/g.wav2 {FQ} -p sr -t 2"),
            ("bwa", f"{BWA} mem -t 2 {O}/g.bwa {FQ}"),
            ("bowtie2", f"{BT2} -p 2 -x {O}/g.bt2 -U {FQ}"),
            ("mm2pure", f"{M} -ax sr -t 2 {O}/g.mmp.sr.mmi {FQ}")]
    for tool, cmd in g_al:
        J(id=f"rna/genome/{tool}", cmd=cmd, out=f"{O}/g_{tool}.sam", timeout=3600,
          evals={"genome": [ER, "genome", "{out}", D]}, post=f"rm -f {O}/g_{tool}.sam")

json.dump(jobs, open(sys.argv[2], "w"), indent=1)
print(len(jobs), "jobs", file=sys.stderr)
