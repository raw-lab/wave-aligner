#!/usr/bin/env python3
"""Job lists for the application-note benchmark (Wave 2.2 paper).

  pb_jobs.py dna JOBS.json    chr21 DNA: index builds, short + long reads
  pb_jobs.py rna JOBS.json    RNA-seq: transcriptome quantification and mapping,
                              genome mapping

Tools: Wave 2.1.0 (banded-DP gap filling), Wave 2.2.0 with --gap-fill wfa,
bonefish 0.5.0, minimap2-pure-rs 0.5.3, minimap2 2.31 (C), HISAT2 2.2.3,
salmon (2.12.0 and 1.10.3) and kallisto 0.52.0. One-step mappers (Wave,
bonefish, minimap2, minimap2-pure-rs) are timed building the index inside the
run and from a prebuilt index; HISAT2, salmon and kallisto always build their
index as a separate command. Wave SAMs are kept for validation; other SAMs are
removed after scoring."""
import json, os, sys

W21 = os.environ.get("WAVE21", "/home/claude/fresh/v210/wave/target/release/wave")
W22 = os.environ.get("WAVE22", "/home/claude/wave/target/release/wave")
B = os.environ.get("BONEFISH", "/home/claude/tools/bonefish/bin/bonefish")
M = os.environ.get("MM2PURE", "/home/claude/tools/mm2pure/bin/minimap2-pure-rs")
E = os.environ.get("CMP_BIN", "/home/claude/tools/cmpenv/bin")
S1 = os.environ.get("SALMON1", "/home/claude/tools/salmon1/bin/salmon")
HS2, HS2B, MM2, SAL, KAL = f"{E}/hisat2", f"{E}/hisat2-build", f"{E}/minimap2", f"{E}/salmon", f"{E}/kallisto"
HERE = os.path.dirname(os.path.abspath(__file__))
ZE = os.path.join(HERE, "zero_err.py")
ER = os.path.join(HERE, "rna", "eval_rna.py")
WAVES = [("wave21", W21, ""), ("wave22wfa", W22, " --gap-fill wfa")]
jobs = []
J = lambda **k: jobs.append(k)

if sys.argv[1] == "dna":
    REF = "ref/grch38_chr21.fa"
    ds = {  # name: reads, truth, wave, bonefish, mm2pure, minimap2
        "ill":       ("chr21/ill_se.fq",   "chr21/ill_se.truth",  "sr",     "dna",  "sr",       "sr"),
        "ont_raw":   ("chr21/ont_raw.fq",  "chr21/ont_raw.truth", "ont",    "dna",  "map-ont",  "map-ont"),
        "ont_pol":   ("chr21/ont_pol.fq",  "chr21/ont_pol.truth", "ont-hq", "dna",  "map-ont",  "lr:hq"),
        "hifi":      ("chr21/hifi.fq",     "chr21/hifi.truth",    "hifi",   "hifi", "map-hifi", "map-hifi"),
        "real10k":   ("real/real10k.fq",   None,                  "ont",    "dna",  "map-ont",  "map-ont"),
        "real200mb": ("real/real200mb.fq", None,                  "ont",    "dna",  "map-ont",  "map-ont"),
    }
    mmi = lambda tool, p: f"out/pb_chr21.{tool}.{p.replace(':', '_')}.mmi"
    # ---- index builds ----
    for v, w, _ in WAVES:
        J(id=f"idx/{v}/chr21", cmd=f"{w} index -q -r {REF} -o out/pb_chr21.{v}.wav2 -t 2", out=None, timeout=900)
    J(id="idx/bonefish/chr21", cmd=f"{B} -t 2 -d out/pb_chr21.bf.idx {REF}", out=None, timeout=900)
    for p in ["map-ont", "map-hifi", "sr"]:
        J(id=f"idx/mm2pure-{p}/chr21", cmd=f"{M} -x {p} -t 2 -d {mmi('mmp', p)} {REF}", out=None, timeout=900)
    for p in ["map-ont", "lr:hq", "map-hifi", "sr"]:
        J(id=f"idx/minimap2-{p}/chr21", cmd=f"{MM2} -x {p} -t 2 -d {mmi('mm2', p)} {REF}", out=None, timeout=900)
    J(id="idx/hisat2/chr21", cmd=f"{HS2B} -p 2 {REF} out/pb_chr21.ht2", out=None, timeout=3600)
    # ---- mapping ----
    for name, (fq, truth, wp, bp, mp, m2) in ds.items():
        ev = ["truth", truth] if truth else ["real"]
        evs = {"zero_error": [ZE, "{out}", truth]} if truth else {}
        one = [(v, f"{w} align -q -r {REF} {fq} -p {wp} -t 2{x}", f"{w} align -q -x out/pb_chr21.{v}.wav2 {fq} -p {wp} -t 2{x}", True)
               for v, w, x in WAVES]
        one += [("bonefish", f"{B} -x {bp} -t 2 -a {REF} {fq}", f"{B} -x {bp} -t 2 -a out/pb_chr21.bf.idx {fq}", False),
                ("mm2pure", f"{M} -x {mp} -t 2 -a {REF} {fq}", f"{M} -x {mp} -t 2 -a {mmi('mmp', mp)} {fq}", False),
                ("minimap2", f"{MM2} -x {m2} -t 2 -a {REF} {fq}", f"{MM2} -x {m2} -t 2 -a {mmi('mm2', m2)} {fq}", False)]
        for tool, cb, cp, keep in one:
            sam = f"out/pb_{tool}_{name}.sam"
            J(id=f"build/{tool}/{name}", cmd=cb, out=sam, timeout=3600, eval=ev, evals=evs, **({} if keep else {"post": f"rm -f {sam}"}))
            J(id=f"pre/{tool}/{name}", cmd=cp, out="/dev/null", timeout=3600)
        if name == "ill":
            sam = "out/pb_hisat2_ill.sam"
            J(id="pre/hisat2/ill", cmd=f"{HS2} -p 2 --no-spliced-alignment -x out/pb_chr21.ht2 -U {fq}", out=sam,
              timeout=3600, eval=ev, evals=evs, post=f"rm -f {sam}")

elif sys.argv[1] == "rna":
    D, O, G = "rna/data", "rna/out", "rna/ref/chr21.fa"
    TX, FQ = f"{D}/tx.fa", f"{D}/reads.fq"
    q = lambda f, fmt: [ER, "quant", f, fmt, D]
    # ---- transcriptome indexes ----
    J(id="rna/idx/salmon/tx", pre=f"rm -rf {O}/pb_tx_salmon2", cmd=f"{SAL} index -t {TX} -i {O}/pb_tx_salmon2 -k 31 -p 2", out=None, timeout=1800)
    J(id="rna/idx/salmon1/tx", pre=f"rm -rf {O}/pb_tx_salmon1", cmd=f"{S1} index -t {TX} -i {O}/pb_tx_salmon1 -k 31 -p 2", out=None, timeout=1800)
    J(id="rna/idx/kallisto/tx", cmd=f"{KAL} index -t 2 -i {O}/pb_tx.kallisto.idx {TX}", out=None, timeout=1800)
    for v, w, _ in WAVES:
        J(id=f"rna/idx/{v}/tx", cmd=f"{w} index -q -r {TX} -o {O}/pb_tx.{v}.wav2 -t 2", out=None, timeout=1800)
    J(id="rna/idx/bonefish/tx", cmd=f"{B} -x tx -t 2 -d {O}/pb_tx.bf.idx {TX}", out=None, timeout=1800)
    J(id="rna/idx/minimap2/tx", cmd=f"{MM2} -x sr -t 2 -d {O}/pb_tx.mm2.sr.mmi {TX}", out=None, timeout=1800)
    J(id="rna/idx/mm2pure/tx", cmd=f"{M} -x sr -t 2 -d {O}/pb_tx.mmp.sr.mmi {TX}", out=None, timeout=1800)
    # ---- k-mer quantifiers ----
    J(id="rna/quant/salmon", pre=f"rm -rf {O}/pb_q_salmon2", cmd=f"{SAL} quant -i {O}/pb_tx_salmon2 -l A -r {FQ} -p 2 -o {O}/pb_q_salmon2",
      out=None, timeout=3600, eval=q(f"{O}/pb_q_salmon2/quant.sf", "salmon"))
    J(id="rna/quant/salmon1", pre=f"rm -rf {O}/pb_q_salmon1", cmd=f"{S1} quant -i {O}/pb_tx_salmon1 -l A -r {FQ} -p 2 -o {O}/pb_q_salmon1",
      out=None, timeout=3600, eval=q(f"{O}/pb_q_salmon1/quant.sf", "salmon"))
    J(id="rna/quant/kallisto", pre=f"rm -rf {O}/pb_q_kallisto",
      cmd=f"{KAL} quant -i {O}/pb_tx.kallisto.idx --single -l 250 -s 25 -t 2 -o {O}/pb_q_kallisto {FQ}",
      out=None, timeout=3600, eval=q(f"{O}/pb_q_kallisto/abundance.tsv", "kallisto"))
    # ---- aligners against the transcriptome, then salmon's alignment-mode EM ----
    tx_al = [(v, f"{w} align -q -x {O}/pb_tx.{v}.wav2 {FQ} -p sr -N 100 -t 2{x}") for v, w, x in WAVES]
    tx_al += [("bonefish", f"{B} -x tx -t 2 -a {O}/pb_tx.bf.idx {FQ}"),
              ("minimap2", f"{MM2} -ax sr --secondary=yes -N 100 -t 2 {O}/pb_tx.mm2.sr.mmi {FQ}"),
              ("mm2pure", f"{M} -ax sr --secondary=yes -N 100 -t 2 {O}/pb_tx.mmp.sr.mmi {FQ}")]
    for tool, cmd in tx_al:
        sam = f"{O}/pb_tx_{tool}.sam"
        J(id=f"rna/txmap/{tool}", cmd=cmd, out=sam, timeout=3600,
          evals={"txmap": [ER, "txmap", "{out}", D], "primary_counts": [ER, "quant", "{out}", "samcount", D]})
        J(id=f"rna/txquant/{tool}+salmon", pre=f"rm -rf {O}/pb_qa_{tool}", cmd=f"{SAL} quant -t {TX} -l A -a {sam} -p 2 -o {O}/pb_qa_{tool}",
          out=None, timeout=3600, eval=q(f"{O}/pb_qa_{tool}/quant.sf", "salmon"), post=f"rm -f {sam}")
    # ---- genome mapping (HISAT2, minimap2 splice:sr and bonefish cdna are spliced) ----
    J(id="rna/idx/hisat2/genome", cmd=f"{HS2B} -p 2 {G} {O}/pb_g.ht2", out=None, timeout=3600)
    for v, w, _ in WAVES:
        J(id=f"rna/idx/{v}/genome", cmd=f"{w} index -q -r {G} -o {O}/pb_g.{v}.wav2 -t 2", out=None, timeout=1800)
    J(id="rna/idx/bonefish/genome", cmd=f"{B} -x cdna -t 2 -d {O}/pb_g.bf.cdna.idx {G}", out=None, timeout=1800)
    J(id="rna/idx/minimap2/genome", cmd=f"{MM2} -x splice:sr -t 2 -d {O}/pb_g.mm2.splicesr.mmi {G}", out=None, timeout=1800)
    J(id="rna/idx/mm2pure/genome", cmd=f"{M} -x splice:sr -t 2 -d {O}/pb_g.mmp.splicesr.mmi {G}", out=None, timeout=1800)
    g_al = [("hisat2", f"{HS2} -p 2 -x {O}/pb_g.ht2 -U {FQ}"),
            ("minimap2", f"{MM2} -ax splice:sr -t 2 {O}/pb_g.mm2.splicesr.mmi {FQ}"),
            ("mm2pure", f"{M} -ax splice:sr -t 2 {O}/pb_g.mmp.splicesr.mmi {FQ}"),
            ("bonefish", f"{B} -x cdna -t 2 -a {O}/pb_g.bf.cdna.idx {FQ}")]
    g_al += [(v, f"{w} align -q -x {O}/pb_g.{v}.wav2 {FQ} -p sr -t 2{x}") for v, w, x in WAVES]
    for tool, cmd in g_al:
        J(id=f"rna/genome/{tool}", cmd=cmd, out=f"{O}/pb_g_{tool}.sam", timeout=3600,
          evals={"genome": [ER, "genome", "{out}", D]}, post=f"rm -f {O}/pb_g_{tool}.sam")

json.dump(jobs, open(sys.argv[2], "w"), indent=1)
print(len(jobs), "jobs", file=sys.stderr)
