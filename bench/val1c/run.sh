#!/bin/bash
# Single-crate merge check: new binary must reproduce the 2.2.0 workspace binary byte for byte.
cd /home/claude/bench
OLD=/tmp/wave_220
NEW=/home/claude/wave/target/release/wave
run() { # name index reads preset extra
  for gf in dp wfa; do
    $OLD align -q -x $2 $3 -p $4 $5 -t 2 --gap-fill $gf | grep -v '^@PG' | md5sum > val1c/$1.$gf.old
    $NEW align -q -x $2 $3 -p $4 $5 -t 2 --gap-fill $gf | grep -v '^@PG' | md5sum > val1c/$1.$gf.new
    if cmp -s val1c/$1.$gf.old val1c/$1.$gf.new; then echo "$1 $gf IDENTICAL $(cut -c1-12 val1c/$1.$gf.new)"; else echo "$1 $gf DIFFERENT"; fi
  done
}
run ill out/c_chr21.wav2 chr21/ill_se.fq sr ""
run ont_raw out/c_chr21.wav2 chr21/ont_raw.fq ont ""
run ont_pol out/c_chr21.wav2 chr21/ont_pol.fq ont-hq ""
run hifi out/c_chr21.wav2 chr21/hifi.fq hifi ""
run real10k out/c_chr21.wav2 real/real10k.fq ont ""
run real200mb out/c_chr21.wav2 real/real200mb.fq ont ""
run rna_tx rna/out/tx.wav2 rna/data/reads.fq sr "-N 100"
run rna_genome rna/out/g.wav2 rna/data/reads.fq sr ""
# BAM path and index build
$OLD align -q -x out/c_chr21.wav2 chr21/ill_se.fq -p sr -t 2 --bam -o val1c/old.bam; $NEW align -q -x out/c_chr21.wav2 chr21/ill_se.fq -p sr -t 2 --bam -o val1c/new.bam
python3 - <<'PY'
import gzip
a=gzip.open('/home/claude/bench/val1c/old.bam').read(); b=gzip.open('/home/claude/bench/val1c/new.bam').read()
# header text holds @PG; compare everything after the header block
import struct
def body(x):
    l=struct.unpack('<i',x[4:8])[0]; p=8+l; n=struct.unpack('<i',x[p:p+4])[0]; p+=4
    for _ in range(n):
        ln=struct.unpack('<i',x[p:p+4])[0]; p+=4+ln+4
    return x[p:]
print('BAM records', 'IDENTICAL' if body(a)==body(b) else 'DIFFERENT', len(body(a)))
PY
$OLD index -r ref/grch38_chr21.fa -o val1c/old.wav2 -t 2 >/dev/null 2>&1
$NEW index -r ref/grch38_chr21.fa -o val1c/new.wav2 -t 2 >/dev/null 2>&1
cmp val1c/old.wav2 val1c/new.wav2 && echo "INDEX IDENTICAL $(md5sum < val1c/new.wav2 | cut -c1-12)"
rm -f val1c/*.bam val1c/*.wav2
echo DONE
