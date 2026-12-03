#!/usr/bin/env python3
"""T2T-CHM13v2.0-sized reference (3,117,275,501 bp): real GRCh38 chr21 + synthetic
contigs. Measures index build time/memory at human-genome scale (not accuracy):
random sequence has more distinct minimizers than a real genome, so it is a
conservative (harder) memory test."""
import numpy as np
TARGET = 3_117_275_501
rng = np.random.default_rng(3117)
B = np.frombuffer(b"ACGT", dtype=np.uint8)
with open("ref/t2tsize.fa", "w") as out:
    n = 0
    for line in open("ref/grch38_chr21.fa"):
        out.write(line)
        if line[0] != ">":
            n += len(line) - 1
    left = TARGET - n
    c = 0
    while left > 0:
        c += 1
        L = min(left, 130_000_000)
        out.write(f">synth{c}\n")
        buf = B[rng.integers(0, 4, L, dtype=np.uint8)]
        # 80-column lines without building one giant string
        width = 80
        full = (L // width) * width
        if full:
            body = np.concatenate([buf[:full].reshape(-1, width), np.full((full // width, 1), 10, dtype=np.uint8)], axis=1)
            out.write(body.tobytes().decode())
        if L > full:
            out.write(buf[full:].tobytes().decode() + "\n")
        left -= L
print("contigs:", c + 1, "bases:", TARGET)
