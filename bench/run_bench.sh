#!/bin/bash
# Full benchmark (as run for the Wave 2.1 release), all tools, glibc malloc defaults
# (the sandbox's MALLOC_* tuning is removed so memory reflects an ordinary Linux
# machine). Sequential: no job shares the 2 vCPUs with another.
set -u
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
export WAVE=${WAVE:-wave} BONEFISH=${BONEFISH:-bonefish} MM2PURE=${MM2PURE:-minimap2-pure-rs}
export WAVE_V1=${WAVE_V1:-}            # Wave 1.2.0 binary; the 1.2.0-vs-2.0 stage is skipped if unset
export T2T_REF=${T2T_REF:-ref/t2tsize.fa}  # the large reference (real T2T-CHM13 when you have it)
export WAVE_CHECKED=${WAVE_CHECKED:-}  # `cargo build --profile checked` binary; that stage is skipped if unset
log() { echo "[$(date +%T)] $*"; }

log "chr21 + 347 Mb matrix"
python3 final_jobs.py jobs_final2.json
rm -f results_final2.jsonl
python3 runjobs.py jobs_final2.json results_final2.jsonl > final2.log 2>&1

log "T2T-sized reference"
python3 - <<'PY'
import json
import os
W=os.environ["WAVE"]; B=os.environ["BONEFISH"]; M=os.environ["MM2PURE"]
R=os.environ["T2T_REF"]; Q="real/real10k.fq"
jobs=[
 dict(id="t2t/idx/wave", cmd=f"{W} index -q -r {R} -o out/t2t.wav2 -t 2", out=None, timeout=1800),
 dict(id="t2t/pre/wave/real10k", cmd=f"{W} align -q -x out/t2t.wav2 {Q} -p ont -t 2", out="out/t2t_w_real10k.sam", timeout=1800, eval=["real"]),
 dict(id="t2t/build/wave/real10k", cmd=f"{W} align -q -r {R} {Q} -p ont -t 2", out="out/t2t_w_build_real10k.sam", timeout=1800, eval=["real"]),
 dict(id="t2t/idx/bonefish", cmd=f"{B} -t 2 -d out/t2t.bf.idx {R}", out=None, timeout=1800),
 dict(id="t2t/idx/mm2pure", cmd=f"{M} -x map-ont -t 2 -d out/t2t.mm.mmi {R}", out=None, timeout=1800),
 dict(id="t2t/build-I600M/bonefish/real10k", cmd=f"{B} -t 2 -a -I 600M --split-prefix out/bfsplit {R} {Q}", out="out/t2t_bf_build_real10k.sam", timeout=1800, eval=["real"]),
 dict(id="t2t/build-I600M/mm2pure/real10k", cmd=f"{M} -x map-ont -t 2 -a -I 600M --split-prefix out/mmsplit {R} {Q}", out="out/t2t_mm_build_real10k.sam", timeout=1800, eval=["real"]),
]
json.dump(jobs, open("jobs_t2t_final.json","w"), indent=1)
PY
rm -f results_t2t_final.jsonl
python3 runjobs.py jobs_t2t_final.json results_t2t_final.jsonl > t2t_final.log 2>&1
rm -f out/t2t.bf.idx out/t2t.mm.mmi

log "Wave 1.2.0 vs 2.x on the same subsets"
python3 - <<'PY'
import json
import os, sys
W=os.environ["WAVE"]; V1=os.environ["WAVE_V1"]; R=os.environ.get("REF", "ref/grch38_chr21.fa")
if not V1: sys.exit(0)
# truth restricted to each subset (made by subset_truth.py), so rates are per subset read
sub=[("ont_raw_1k","chr21/ont_raw_1k.fq","ont","long",["truth","chr21/ont_raw_1k.truth"]),
     ("hifi_300","chr21/hifi_300.fq","hifi","long",["truth","chr21/hifi_300.truth"]),
     ("ill_20k","chr21/ill_20k.fq","sr","short",["truth","chr21/ill_20k.truth"]),
     ("real1k","real/real1k.fq","ont","long",["real"])]
jobs=[]
for sid, fq, p2, p1, ev in sub:
    jobs.append(dict(id=f"v2/{sid}", cmd=f"{W} align -q -r {R} {fq} -p {p2} -t 2", out=f"out/v2_{sid}.sam", timeout=1800, eval=ev))
    jobs.append(dict(id=f"wave120/{sid}_subset", cmd=f"{V1} align -r {R} {fq} --preset {p1} -t 2", out=f"out/v1_{sid}.sam", timeout=1800, eval=ev))
json.dump(jobs, open("jobs_v1v2.json","w"), indent=1)
PY
if [ -n "$WAVE_V1" ]; then rm -f results_v1v2.jsonl; python3 runjobs.py jobs_v1v2.json results_v1v2.jsonl > v1v2.log 2>&1; fi

log "SAM validation of every chr21 output"
python3 - <<'PY'
import json, subprocess, sys
fq = {"ont_raw": "chr21/ont_raw.fq", "ont_pol": "chr21/ont_pol.fq", "hifi": "chr21/hifi.fq",
      "ill": "chr21/ill_se.fq", "real10k": "real/real10k.fq", "real200mb": "real/real200mb.fq"}
tag = {"wave": "w", "bonefish": "bf", "mm2pure": "mm"}
out = {}
for t, short in tag.items():
    for d, f in fq.items():
        r = subprocess.run([sys.executable, "evalsam.py", "check", f"out/f_{short}_{d}.sam", "ref/grch38_chr21.fa", f],
                           capture_output=True, text=True)
        out[f"{t}/{d}"] = json.loads(r.stdout)
        print(t, d, out[f"{t}/{d}"]["records"], flush=True)
json.dump(out, open("validation.json", "w"), indent=1)
PY

log "HydraMPP equivalence"
bash hydra_check.sh > hydra.log 2>&1

log "identity distribution"
python3 identity_hist.py > identity.log 2>&1

log "Wave's own alternatives for the reads it misplaces (ties between copies?)"
bash ties.sh > ties.log 2>&1

if [ -n "$WAVE_CHECKED" ]; then
    log "overflow-checked build on every data set"
    bash checked_run.sh > checked.log 2>&1
fi

log "tables"
python3 dash_data.py && python3 tables_md.py > tables_readme.md && python3 head_md.py > bench_head.md

log "done"
