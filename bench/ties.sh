#!/bin/bash
# Wave's own alternatives (-N 5) for every simulated set, then ties.py: are the reads
# Wave misplaces (where another mapper is right) ties between identical-scoring copies?
cd "$(dirname "$0")"
W=${WAVE:-wave}
for d in "ont_raw chr21/ont_raw.fq ont" "ont_pol chr21/ont_pol.fq ont-hq" "hifi chr21/hifi.fq hifi" "ill chr21/ill_se.fq sr"; do
    set -- $d
    $W align -q -x out/f_chr21.wav2 "$2" -p "$3" -t 2 -N 5 > "out/n5_$1.sam" 2>/dev/null
done
python3 ties.py
