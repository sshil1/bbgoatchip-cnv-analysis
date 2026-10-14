#!/usr/bin/env python3
import glob, os, sys
import pandas as pd
BASE = "/data/bbg_comparative"
CALLS = sys.argv[1] if len(sys.argv) > 1 else f"{BASE}/cnv/calls_bin1000"
OUT = f"{BASE}/cnv_merged_{os.path.basename(CALLS)}"
MIN_SIZE, MAX_E1, MAX_Q0, MAX_PN, MIN_DG = 10_000, 0.01, 0.5, 0.5, 50_000
LOWCOV = {"NZCH-BOE-0293"}          # ~4x
cols = ["type","coord","size","RD","e1","e2","e3","e4","q0","pN","dG"]
os.makedirs(OUT, exist_ok=True)
frames, rows = [], []
for f in sorted(glob.glob(f"{CALLS}/*.pytor.txt")):
    sid = os.path.basename(f).replace(".pytor.txt", "")
    if os.path.getsize(f) < 1000:
        print("skip (empty):", sid); continue
    d = pd.read_csv(f, sep="\t", header=None, names=cols, comment="#")
    raw = len(d)
    d = d[(d["size"] >= MIN_SIZE) & (d["e1"] < MAX_E1) & (d["q0"] < MAX_Q0)
          & (d["pN"] < MAX_PN) & (d["dG"] >= MIN_DG)].copy()
    d[["chrom","pos"]] = d["coord"].str.split(":", n=1, expand=True)
    d[["start","end"]] = d["pos"].str.split("-", expand=True).astype(int)
    d["sample"] = sid
    d["group"] = "BBG" if sid.startswith("BBGOWN") else "public"
    d["lowcov"] = sid in LOWCOV
    frames.append(d.drop(columns=["pos"]))
    dl, du = d[d.type == "deletion"], d[d.type == "duplication"]
    rows.append((sid, d["group"].iloc[0] if len(d) else "NA", sid in LOWCOV, raw, len(d),
                 len(dl), len(du), dl["size"].sum()/1e6, du["size"].sum()/1e6,
                 dl["RD"].median(), du["RD"].median()))
allc = pd.concat(frames)
allc[["sample","group","lowcov","chrom","start","end","type","size","RD","e1","q0","pN","dG"]].to_csv(
    f"{OUT}/cnv_filtered_all_samples.tsv", sep="\t", index=False)
s = pd.DataFrame(rows, columns=["sample","group","lowcov","raw","filt","n_del","n_dup",
                                "mb_del","mb_dup","rd_med_del","rd_med_dup"])
s.to_csv(f"{OUT}/per_sample_summary.tsv", sep="\t", index=False)
print(s.round(2).to_string(index=False))
q = [.05, .25, .5, .75, .95, .99]
print("\nDUP RD quantiles 5/25/50/75/95/99:", allc[allc.type=="duplication"]["RD"].quantile(q).round(2).tolist())
print("DEL RD quantiles 5/25/50/75/95/99:", allc[allc.type=="deletion"]["RD"].quantile(q).round(2).tolist())
print("SIZE (kb) quantiles 5/25/50/75/95/99:", (allc["size"].quantile(q)/1000).round(0).tolist())
print(f"\nSamples: {len(frames)} | total filtered calls: {len(allc)}")
