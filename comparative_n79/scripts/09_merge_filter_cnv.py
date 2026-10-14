#!/usr/bin/env python3
"""Filter per-sample CNVpytor calls and merge into one cohort table.
Columns of *.pytor.txt: type, coord, size, RD, e1, e2, e3, e4, q0, pN, dG"""
import glob, os
import pandas as pd

BASE = "/data/bbg_comparative"
OUT = f"{BASE}/cnv_merged"
MIN_SIZE, MAX_E1, MAX_Q0, MAX_PN, MIN_DG = 10_000, 0.01, 0.5, 0.5, 50_000
EXCLUDE = {"BBGOWN-3237-M"}          # ~4x, below 8x comparability threshold
cols = ["type","coord","size","RD","e1","e2","e3","e4","q0","pN","dG"]
os.makedirs(OUT, exist_ok=True)

frames, summ = [], []
for f in sorted(glob.glob(f"{BASE}/cnv/calls/*.pytor.txt")):
    sid = os.path.basename(f).replace(".pytor.txt", "")
    if os.path.getsize(f) < 1000:
        print("skip (empty/running):", sid); continue
    if sid in EXCLUDE:
        print("excluded (low coverage):", sid); continue
    d = pd.read_csv(f, sep="\t", header=None, names=cols, comment="#")
    n_raw = len(d)
    d = d[(d["size"] >= MIN_SIZE) & (d["e1"] < MAX_E1) & (d["q0"] < MAX_Q0)
          & (d["pN"] < MAX_PN) & (d["dG"] >= MIN_DG)].copy()
    d[["chrom","pos"]] = d["coord"].str.split(":", n=1, expand=True)
    d[["start","end"]] = d["pos"].str.split("-", expand=True).astype(int)
    d["sample"] = sid
    d["group"] = "BBG" if sid.startswith("BBGOWN") else "public"
    frames.append(d.drop(columns=["pos"]))
    summ.append((sid, "BBG" if sid.startswith("BBGOWN") else "public",
                 n_raw, len(d), int((d["type"] == "deletion").sum())))

cols_out = ["sample","group","chrom","start","end","type","size","RD","e1","q0","pN","dG"]
allc = pd.concat(frames)[cols_out]
allc.to_csv(f"{OUT}/cnv_filtered_all_samples.tsv", sep="\t", index=False)
s = pd.DataFrame(summ, columns=["sample","group","raw_calls","filtered_calls","deletions"])
s["duplications"] = s["filtered_calls"] - s["deletions"]
s.to_csv(f"{OUT}/per_sample_summary.tsv", sep="\t", index=False)
print(s.to_string(index=False))
print(f"\nSamples kept: {len(frames)}  |  total filtered calls: {len(allc)}")
print(allc.groupby("group")["sample"].nunique().to_string())
