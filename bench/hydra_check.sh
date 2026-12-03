#!/bin/bash
# Wave through HydraMPP must give the same SAM as plain `wave align`
# (the @PG line, which records the command, excepted).
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
W=${WAVE:-wave}
IDX=out/f_chr21.wav2
Q=chr21/ont_raw.fq
now() { date +%s.%N; }
sha() { grep -v '^@PG' "$1" | sha256sum | cut -d' ' -f1; }
t0=$(now); $W align -q -x $IDX $Q -p ont -t 2 > out/h_plain.sam; t1=$(now)
$W align -q -x $IDX $Q -p ont -t 2 --hydra > out/h_local.sam 2> out/h_local.err; t2=$(now)
# host + one client over localhost TCP, one core each
$W align -q -x $IDX $Q -p ont -t 1 --hydra-host --hydra-cpus 1 > out/h_host.sam 2> out/h_host.err &
hp=$!
sleep 1
$W align -q -x $IDX -p ont -t 1 --hydra-client 127.0.0.1 --hydra-cpus 1 > /dev/null 2> out/h_client.err
wait $hp; t3=$(now)
python3 - "$t0" "$t1" "$t2" "$t3" "$(sha out/h_plain.sam)" "$(sha out/h_local.sam)" "$(sha out/h_host.sam)" <<'PY'
import json, sys
t0, t1, t2, t3 = map(float, sys.argv[1:5]); a, b, c = sys.argv[5:8]
r = {"plain": {"mode": "wave align (rayon only)", "wall_s": round(t1 - t0, 2), "sha256": a},
     "local": {"mode": "--hydra (local HydraMPP runtime)", "wall_s": round(t2 - t1, 2), "sha256": b},
     "host_client": {"mode": "--hydra-host + 1 --hydra-client over localhost TCP (incl. 10 s accept window)", "wall_s": round(t3 - t2, 2), "sha256": c}}
json.dump(r, open("results_hydra.json", "w"), indent=1)
print(json.dumps(r, indent=1))
PY
grep -h "HydraMPP\|HOST\|accepted" out/h_host.err out/h_client.err | head -5
