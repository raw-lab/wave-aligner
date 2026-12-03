#!/usr/bin/env python3
"""Record the on-disk size (MB = 2^20 bytes) of every index the wide comparison
built, keyed by the job id that built it -> results_cmp_disk.json. Run while the
index files still exist; keeps entries already recorded."""
import glob, json, os

os.chdir(os.path.dirname(os.path.abspath(__file__)))
F = {
    "idx/wave/chr21": ["out/c_chr21.wav2"], "idx/bonefish/chr21": ["out/c_chr21.bf.idx"],
    "idx/bwa/chr21": ["out/c_chr21.bwa.*"], "idx/bowtie2/chr21": ["out/c_chr21.bt2.*.bt2"],
    "idx/hisat2/chr21": ["out/c_chr21.ht2.*.ht2"],
    "rna/idx/salmon/tx": ["rna/out/tx_salmon2/**"], "rna/idx/salmon1/tx": ["rna/out/tx_salmon1/**"],
    "rna/idx/kallisto/tx": ["rna/out/tx.kallisto.idx"], "rna/idx/wave/tx": ["rna/out/tx.wav2"],
    "rna/idx/bowtie2/tx": ["rna/out/tx.bt2.*.bt2"], "rna/idx/bwa/tx": ["rna/out/tx.bwa.*"],
    "rna/idx/minimap2/tx": ["rna/out/tx.mm2.sr.mmi"], "rna/idx/mm2pure/tx": ["rna/out/tx.mmp.sr.mmi"],
    "rna/idx/hisat2/genome": ["rna/out/g.ht2.*.ht2"], "rna/idx/bowtie2/genome": ["rna/out/g.bt2.*.bt2"],
    "rna/idx/bwa/genome": ["rna/out/g.bwa.*"], "rna/idx/wave/genome": ["rna/out/g.wav2"],
    "rna/idx/minimap2/genome": ["rna/out/g.mm2.splicesr.mmi"], "rna/idx/mm2pure/genome": ["rna/out/g.mmp.sr.mmi"],
}
for p in ["map-ont", "lr_hq", "map-hifi", "sr"]:
    F[f"idx/minimap2-{p.replace('_', ':')}/chr21"] = [f"out/c_chr21.mm2.{p}.mmi"]
for p in ["map-ont", "map-hifi", "sr"]:
    F[f"idx/mm2pure-{p}/chr21"] = [f"out/c_chr21.mmp.{p}.mmi"]
res = json.load(open("results_cmp_disk.json")) if os.path.exists("results_cmp_disk.json") else {}
for k, pats in F.items():
    files = [f for p in pats for f in glob.glob(p, recursive=True) if os.path.isfile(f)]
    if files:
        res[k] = round(sum(os.path.getsize(f) for f in files) / 2 ** 20, 1)
json.dump(res, open("results_cmp_disk.json", "w"), indent=1, sort_keys=True)
print(json.dumps(res, indent=1, sort_keys=True))
