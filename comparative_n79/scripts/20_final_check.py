#!/usr/bin/env python3
import sys, shutil, glob, subprocess, tempfile
import numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_final"
LOCI = {
 "382": ("NC_030812.1", 47979001, 48015000, "deletion"), "789": ("NC_030817.1", 7144001, 7180000, "deletion"),
 "807": ("NC_030817.1", 34394001, 34409000, "deletion"), "1019": ("NC_030820.1", 66892001, 66918000, "deletion"),
 "1134": ("NC_030822.1", 71998001, 72023000, "deletion"), "1861": ("NC_030810.1", 87536001, 87708000, "duplication"),
 "2409": ("NC_030824.1", 60062001, 60297000, "duplication"), "2410": ("NC_030824.1", 60301001, 61173000, "duplication")}
t = pd.read_csv(f"{D}/cnvr_table.tsv", sep="\t")
print("== candidate loci in the final 83-sample CNVR table (old label -> new cnvr id) ==")
for k, (c, s, e, ty) in LOCI.items():
    ov = t[(t["chrom"] == c) & (t["type"] == ty) & (t["start"] <= e) & (t["end"] >= s)].copy()
    ov["ov"] = (np.minimum(ov["end"], e) - np.maximum(ov["start"], s) + 1) / (e - s + 1)
    ov = ov[ov["ov"] >= 0.5]
    if ov.empty: print(f"{k}: no CNVR overlapping >=50%"); continue
    for _, r in ov.iterrows():
        print(f"{k}: cnvr {int(r['cnvr'])} n_BBG={int(r['n_BBG'])} n_public={int(r['n_public'])} freq_BBG={r['freq_BBG']:.2f} fdr={r['fdr']:.3g} class={r['class']}")
bam = "public_wgs/ITCH-SA-0002/ITCH-SA-0002.8x.bam"
ST = shutil.which("samtools") or glob.glob("/opt/conda/envs/*/bin/samtools")[0]
bed = tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False)
for k, (c, s, e, ty) in LOCI.items():
    F = int(min(max(2 * (e - s), 100000), 300000))
    for x in [(c, s - 1, e, k + "|reg"), (c, max(0, s - 1 - F), s - 1, k + "|L"), (c, e, e + F, k + "|R")]:
        bed.write("\t".join(map(str, x)) + "\n")
bed.close()
p = subprocess.run([ST, "bedcov", "-Q", "10", bed.name, bam], capture_output=True, text=True)
out = {}
for ln in p.stdout.splitlines():
    f = ln.split("\t"); out[f[3]] = float(f[4]) / (int(f[2]) - int(f[1]))
print("\n== ITCH-SA-0002 (Saanen) relative depth at candidate loci (~1.0 = non-carrier) ==")
for k in LOCI:
    print(f"{k}: rel={out[k + '|reg'] / ((out[k + '|L'] + out[k + '|R']) / 2):.2f}")
