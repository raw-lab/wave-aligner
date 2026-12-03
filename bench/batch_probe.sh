#!/bin/bash
# Wave peak memory and wall time against --batch-mb (prebuilt chr21 index), 3 runs each.
cd "$(dirname "$0")"
unset MALLOC_MMAP_THRESHOLD_ MALLOC_TRIM_THRESHOLD_
W=${WAVE:-wave}
python3 - "$W" <<'PY'
import json, os, subprocess, sys, time
W = sys.argv[1]
sets = [("ill", "chr21/ill_se.fq", "sr"), ("ont_raw", "chr21/ont_raw.fq", "ont"), ("hifi", "chr21/hifi.fq", "hifi"), ("real10k", "real/real10k.fq", "ont")]
for sid, fq, p in sets:
    for mb in [8, 4, 2, 1]:
        walls, rss = [], []
        for _ in range(3):
            t = time.time()
            pr = subprocess.Popen([W, "align", "-q", "-x", "out/c_chr21.wav2", fq, "-p", p, "-t", "2", "--batch-mb", str(mb)],
                                  stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            _, st, ru = os.wait4(pr.pid, 0)
            walls.append(time.time() - t); rss.append(ru.ru_maxrss / 1024)
        walls.sort(); rss.sort()
        print(json.dumps(dict(set=sid, batch_mb=mb, wall_s=round(walls[1], 2), peak_mb=round(rss[1], 1))), flush=True)
PY
