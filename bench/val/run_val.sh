#!/bin/bash
# Validation: Wave 2.2 --gap-fill dp must reproduce Wave 2.1 byte for byte
# (SAM minus @PG); --gap-fill wfa must keep every placement, flag, MAPQ and AS.
cd /home/claude/bench
W21=/home/claude/fresh/v210/wave/target/release/wave
W22=/home/claude/wave/target/release/wave
WCK=/home/claude/wave/target/checked/wave
run() { # name index reads preset extra
  $W21 align -q -x $2 $3 -p $4 $5 -t 2 > val/$1.21.sam
  $W22 align -q -x $2 $3 -p $4 $5 -t 2 --gap-fill dp > val/$1.22dp.sam
  $W22 align -q -x $2 $3 -p $4 $5 -t 2 --gap-fill wfa > val/$1.22wfa.sam
  $WCK align -q -x $2 $3 -p $4 $5 -t 2 --gap-fill wfa > val/$1.ckwfa.sam || echo "CHECKED BUILD FAILED $1"
  python3 val/cmp_sam.py $1 val/$1.21.sam val/$1.22dp.sam val/$1.22wfa.sam val/$1.ckwfa.sam
  rm -f val/$1.ckwfa.sam val/$1.21.sam val/$1.22dp.sam val/$1.22wfa.sam
}
run ill out/c_chr21.wav2 chr21/ill_se.fq sr ""
run ont_raw out/c_chr21.wav2 chr21/ont_raw.fq ont ""
run ont_pol out/c_chr21.wav2 chr21/ont_pol.fq ont-hq ""
run hifi out/c_chr21.wav2 chr21/hifi.fq hifi ""
run real10k out/c_chr21.wav2 real/real10k.fq ont ""
run real200mb out/c_chr21.wav2 real/real200mb.fq ont ""
run rna_tx rna/out/tx.wav2 rna/data/reads.fq sr "-N 100"
run rna_genome rna/out/g.wav2 rna/data/reads.fq sr ""
echo VALIDATION DONE
