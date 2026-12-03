#!/bin/bash
# Map every benchmark data set with an overflow-checked build (release speed,
# debug-build integer checks) and compare with the release output (minus @PG).
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
C=${WAVE_CHECKED:-wave-checked}
python3 - "$C" <<'PY'
import json, subprocess, sys
C = sys.argv[1]
jobs = [("ont_raw", "ONT raw (chr21)", ["-r", "ref/grch38_chr21.fa", "chr21/ont_raw.fq", "-p", "ont"], "out/f_w_ont_raw.sam"),
        ("ont_pol", "ONT polished (chr21)", ["-r", "ref/grch38_chr21.fa", "chr21/ont_pol.fq", "-p", "ont-hq"], "out/f_w_ont_pol.sam"),
        ("hifi", "PacBio HiFi (chr21)", ["-r", "ref/grch38_chr21.fa", "chr21/hifi.fq", "-p", "hifi"], "out/f_w_hifi.sam"),
        ("ill", "Illumina (chr21)", ["-r", "ref/grch38_chr21.fa", "chr21/ill_se.fq", "-p", "sr"], "out/f_w_ill.sam"),
        ("real10k", "Real ONT 10k (chr21)", ["-r", "ref/grch38_chr21.fa", "real/real10k.fq", "-p", "ont"], "out/f_w_real10k.sam"),
        ("real200mb", "Real ONT 200 MB (chr21)", ["-r", "ref/grch38_chr21.fa", "real/real200mb.fq", "-p", "ont"], "out/f_w_real200mb.sam"),
        ("t2t_real10k", "Real ONT 10k (3.12 Gb set)", ["-r", "ref/t2tsize.fa", "real/real10k.fq", "-p", "ont"], "out/t2t_w_build_real10k.sam")]
def body(path):
    with open(path) as f:
        return [l for l in f if not l.startswith("@PG")]
res = {}
for key, label, args, ref_sam in jobs:
    out = f"out/chk_{key}.sam"
    with open(out, "w") as fo:
        r = subprocess.run([C, "align", "-q", *args, "-t", "2"], stdout=fo, stderr=subprocess.PIPE, text=True)
    a = body(out)
    same = r.returncode == 0 and a == body(ref_sam)
    res[key] = {"label": label, "exit": r.returncode, "records": sum(1 for l in a if l[0] != "@"), "identical": "yes" if same else "no"}
    print(key, res[key], flush=True)
json.dump(res, open("results_checked.json", "w"), indent=1)
PY
