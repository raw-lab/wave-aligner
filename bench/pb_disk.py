#!/usr/bin/env python3
"""On-disk size (MB = 2^20 bytes) of every index the application-note benchmark
built, keyed by the job id that built it -> results_pb_disk.json. Run while the
index files exist."""
import glob, json, os

os.chdir(os.path.dirname(os.path.abspath(__file__)))
F = {
    "idx/wave21/chr21": ["out/pb_chr21.wave21.wav2"], "idx/wave22wfa/chr21": ["out/pb_chr21.wave22wfa.wav2"],
    "idx/bonefish/chr21": ["out/pb_chr21.bf.idx"], "idx/hisat2/chr21": ["out/pb_chr21.ht2.*.ht2"],
    "rna/idx/salmon/tx": ["rna/out/pb_tx_salmon2/**"], "rna/idx/salmon1/tx": ["rna/out/pb_tx_salmon1/**"],
    "rna/idx/kallisto/tx": ["rna/out/pb_tx.kallisto.idx"], "rna/idx/wave21/tx": ["rna/out/pb_tx.wave21.wav2"],
    "rna/idx/wave22wfa/tx": ["rna/out/pb_tx.wave22wfa.wav2"], "rna/idx/bonefish/tx": ["rna/out/pb_tx.bf.idx"],
    "rna/idx/minimap2/tx": ["rna/out/pb_tx.mm2.sr.mmi"], "rna/idx/mm2pure/tx": ["rna/out/pb_tx.mmp.sr.mmi"],
    "rna/idx/hisat2/genome": ["rna/out/pb_g.ht2.*.ht2"], "rna/idx/wave21/genome": ["rna/out/pb_g.wave21.wav2"],
    "rna/idx/wave22wfa/genome": ["rna/out/pb_g.wave22wfa.wav2"], "rna/idx/bonefish/genome": ["rna/out/pb_g.bf.cdna.idx"],
    "rna/idx/minimap2/genome": ["rna/out/pb_g.mm2.splicesr.mmi"], "rna/idx/mm2pure/genome": ["rna/out/pb_g.mmp.splicesr.mmi"],
}
for p in ["map-ont", "lr_hq", "map-hifi", "sr"]:
    F[f"idx/minimap2-{p.replace('_', ':')}/chr21"] = [f"out/pb_chr21.mm2.{p}.mmi"]
for p in ["map-ont", "map-hifi", "sr"]:
    F[f"idx/mm2pure-{p}/chr21"] = [f"out/pb_chr21.mmp.{p}.mmi"]
res = {}
for k, pats in F.items():
    files = [f for p in pats for f in glob.glob(p, recursive=True) if os.path.isfile(f)]
    if files:
        res[k] = round(sum(os.path.getsize(f) for f in files) / 2 ** 20, 1)
json.dump(res, open("results_pb_disk.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res, indent=1, sort_keys=True))
