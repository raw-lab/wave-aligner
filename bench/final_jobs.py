#!/usr/bin/env python3
"""Generate the final benchmark job list (all tools x datasets x {build, prebuilt})."""
import json, os, sys
B = os.environ.get("BONEFISH", "bonefish")
M = os.environ.get("MM2PURE", "minimap2-pure-rs")
W = os.environ.get("WAVE", "wave")
REF = os.environ.get("REF", "ref/grch38_chr21.fa")
S347 = os.environ.get("SCALE_REF", "ref/scale347.fa")
ds = {
    #  name       reads                 wave-preset bonefish  mm2pure    eval
    "ont_raw":  ("chr21/ont_raw.fq",   "ont",    "dna",  "map-ont",  ["truth", "chr21/ont_raw.truth"]),
    "ont_pol":  ("chr21/ont_pol.fq",   "ont-hq", "dna",  "map-ont",  ["truth", "chr21/ont_pol.truth"]),
    "hifi":     ("chr21/hifi.fq",      "hifi",   "hifi", "map-hifi", ["truth", "chr21/hifi.truth"]),
    "ill":      ("chr21/ill_se.fq",    "sr",     "dna",  "sr",       ["truth", "chr21/ill_se.truth"]),
    "real10k":  ("real/real10k.fq",    "ont",    "dna",  "map-ont",  ["real"]),
    "real200mb":("real/real200mb.fq",  "ont",    "dna",  "map-ont",  ["real"]),
}
mmi = {"map-ont": "out/f_chr21.mm.ont.mmi", "map-hifi": "out/f_chr21.mm.hifi.mmi", "sr": "out/f_chr21.mm.sr.mmi"}
jobs = []
# index builds (chr21)
jobs.append(dict(id="idx/wave/chr21", cmd=f"{W} index -q -r {REF} -o out/f_chr21.wav2 -t 2", out=None, timeout=900))
jobs.append(dict(id="idx/bonefish/chr21", cmd=f"{B} -t 2 -d out/f_chr21.bf.idx {REF}", out=None, timeout=900))
for p, f in mmi.items():
    jobs.append(dict(id=f"idx/mm2pure-{p}/chr21", cmd=f"{M} -x {p} -t 2 -d {f} {REF}", out=None, timeout=900))
for name, (fq, wp, bp, mp, ev) in ds.items():
    # index built on the fly (Rick's protocol)
    jobs.append(dict(id=f"build/wave/{name}", cmd=f"{W} align -q -r {REF} {fq} -p {wp} -t 2", out=f"out/f_w_{name}.sam", timeout=3600, eval=ev))
    jobs.append(dict(id=f"build/bonefish/{name}", cmd=f"{B} -x {bp} -t 2 -a {REF} {fq}", out=f"out/f_bf_{name}.sam", timeout=3600, eval=ev))
    jobs.append(dict(id=f"build/mm2pure/{name}", cmd=f"{M} -x {mp} -t 2 -a {REF} {fq}", out=f"out/f_mm_{name}.sam", timeout=3600, eval=ev))
    # prebuilt index (mapping only)
    jobs.append(dict(id=f"pre/wave/{name}", cmd=f"{W} align -q -x out/f_chr21.wav2 {fq} -p {wp} -t 2", out="/dev/null", timeout=3600))
    jobs.append(dict(id=f"pre/bonefish/{name}", cmd=f"{B} -x {bp} -t 2 -a out/f_chr21.bf.idx {fq}", out="/dev/null", timeout=3600))
    jobs.append(dict(id=f"pre/mm2pure/{name}", cmd=f"{M} -x {mp} -t 2 -a {mmi[mp]} {fq}", out="/dev/null", timeout=3600))
# 347 Mb scale (chr21 + 300 Mb random)
jobs.append(dict(id="idx/wave/s347", cmd=f"{W} index -q -r {S347} -o out/f_s347.wav2 -t 2", out=None, timeout=1800))
jobs.append(dict(id="idx/bonefish/s347", cmd=f"{B} -t 2 -d out/f_s347.bf.idx {S347}", out=None, timeout=1800))
jobs.append(dict(id="idx/mm2pure-map-ont/s347", cmd=f"{M} -x map-ont -t 2 -d out/f_s347.mm.mmi {S347}", out=None, timeout=1800))
for tool, cmd_b, cmd_p in [
    ("wave", f"{W} align -q -r {S347} real/real10k.fq -p ont -t 2", f"{W} align -q -x out/f_s347.wav2 real/real10k.fq -p ont -t 2"),
    ("bonefish", f"{B} -t 2 -a {S347} real/real10k.fq", f"{B} -t 2 -a out/f_s347.bf.idx real/real10k.fq"),
    ("mm2pure", f"{M} -x map-ont -t 2 -a {S347} real/real10k.fq", f"{M} -x map-ont -t 2 -a out/f_s347.mm.mmi real/real10k.fq"),
]:
    jobs.append(dict(id=f"s347-build/{tool}/real10k", cmd=cmd_b, out="/dev/null", timeout=3600))
    jobs.append(dict(id=f"s347-pre/{tool}/real10k", cmd=cmd_p, out="/dev/null", timeout=3600))
json.dump(jobs, open(sys.argv[1], "w"), indent=1)
print(len(jobs), "jobs")
