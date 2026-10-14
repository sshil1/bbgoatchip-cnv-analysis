#!/usr/bin/env python3
"""13_cnvr_analysis.py -- build CNVRs, recurrence classes, BBG-vs-public comparison."""
import argparse, math, os
import numpy as np
import pandas as pd

BASE = "/data/bbg_comparative"
ap = argparse.ArgumentParser()
ap.add_argument("--calls", default=f"{BASE}/cnv_merged_calls_bin1000/cnv_filtered_all_samples.tsv")
ap.add_argument("--out", default=f"{BASE}/cnvr_bin1000")
ap.add_argument("--exclude", default="", help="comma-separated sample IDs to drop")
ap.add_argument("--drop-lowcov", action="store_true")
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)

d = pd.read_csv(a.calls, sep="\t")
drop = {x for x in a.exclude.split(",") if x}
if a.drop_lowcov:
    drop |= set(d.loc[d["lowcov"], "sample"])
d = d[~d["sample"].isin(drop)].copy()
grp = d.drop_duplicates("sample").set_index("sample")["group"].to_dict()
samples = sorted(grp)
N = len(samples); nB = sum(g == "BBG" for g in grp.values()); nP = N - nB
print(f"Samples: {N} (BBG {nB}, public {nP}); dropped: {sorted(drop) or 'none'}")

# ---- CNVRs: union of overlapping calls, per type and chromosome ----
d = d.sort_values(["type", "chrom", "start", "end"]).reset_index(drop=True)
assign = np.full(len(d), -1)
cnvrs = []
for (t_, c_), g in d.groupby(["type", "chrom"], sort=False):
    cur = None
    for i, s0, e0, sm in zip(g.index, g["start"], g["end"], g["sample"]):
        if cur is not None and s0 <= cur["end"]:
            cur["end"] = max(cur["end"], e0); cur["samples"].add(sm)
        else:
            cur = {"type": t_, "chrom": c_, "start": s0, "end": e0, "samples": {sm}}
            cnvrs.append(cur)
        assign[i] = len(cnvrs) - 1
d["cnvr"] = assign

def fisher(a1, b1, c1, d1):
    n1, n2, k, tot = a1 + b1, c1 + d1, a1 + c1, a1 + b1 + c1 + d1
    def pr(x): return math.comb(n1, x) * math.comb(n2, k - x) / math.comb(tot, k)
    lo, hi = max(0, k - n2), min(k, n1)
    p0 = pr(a1)
    return min(1.0, sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= p0 * (1 + 1e-7)))

def bh(p):
    p = np.asarray(p, float); q = np.full_like(p, np.nan)
    ok = ~np.isnan(p); pv = p[ok]; m = len(pv)
    order = np.argsort(pv); ranked = pv[order] * m / (np.arange(m) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m); out[order] = np.minimum(ranked, 1.0); q[ok] = out
    return q

rows = []
for k, cn in enumerate(cnvrs):
    ss = cn["samples"]; n = len(ss)
    nb = sum(grp[s] == "BBG" for s in ss); npb = n - nb
    f = n / N
    cls = "fixed" if f >= 0.9 else "common" if f >= 0.1 else "private" if n == 1 else "rare"
    p = np.nan if cls == "fixed" else fisher(nb, nB - nb, npb, nP - npb)
    rows.append((k, cn["chrom"], cn["start"], cn["end"], cn["end"] - cn["start"] + 1, cn["type"],
                 n, round(f, 3), nb, npb, round(nb / nB, 3) if nB else np.nan,
                 round(npb / nP, 3) if nP else np.nan, cls, p))
t = pd.DataFrame(rows, columns=["cnvr", "chrom", "start", "end", "size", "type", "n_samples", "freq",
                                "n_BBG", "n_public", "freq_BBG", "freq_public", "class", "p_fisher"])
t["fdr"] = bh(t["p_fisher"].values)
t["delta"] = t["freq_BBG"] - t["freq_public"]
t.to_csv(f"{a.out}/cnvr_table.tsv", sep="\t", index=False)

d["class"] = d["cnvr"].map(t["class"]); d["n_in_cnvr"] = d["cnvr"].map(t["n_samples"])
d.to_csv(f"{a.out}/calls_annotated.tsv", sep="\t", index=False)
qc = d.groupby(["sample", "group"]).agg(
    n_calls=("cnvr", "size"),
    n_fixed=("class", lambda x: int((x == "fixed").sum())),
    n_common=("class", lambda x: int((x == "common").sum())),
    n_rare=("class", lambda x: int((x == "rare").sum())),
    n_private=("class", lambda x: int((x == "private").sum()))).reset_index()
qc.to_csv(f"{a.out}/per_sample_cnvr_qc.tsv", sep="\t", index=False)

# ---- report ----
print("\n== CNVRs by type and class ==")
print(t.groupby(["type", "class"]).agg(n=("cnvr", "size"), mb=("size", lambda x: x.sum() / 1e6)).round(2).to_string())
print("CNVR size (kb) quantiles 50/90/99/max:", (t["size"].quantile([.5, .9, .99, 1.0]) / 1000).round(0).tolist())
print("\n== per-sample QC (top 12 by private calls) ==")
print(qc.sort_values("n_private", ascending=False).head(12).to_string(index=False))
print("median private calls per sample:", qc["n_private"].median())
var = t[t["class"] != "fixed"]
enr = var[(var["fdr"] < 0.05) & (var["delta"].abs() >= 0.3)].sort_values("fdr")
print(f"\n== variable CNVRs: {len(var)}; BBG-vs-public significant (FDR<0.05, |delta|>=0.3): {len(enr)} ==")
cols = ["cnvr", "chrom", "start", "end", "size", "type", "n_BBG", "n_public", "freq_BBG", "freq_public", "fdr"]
print(enr[cols].head(20).to_string(index=False))
only = var[(var["n_BBG"] >= 3) & (var["n_public"] == 0)]
print(f"\nBBG-only recurrent CNVRs (>=3 BBG, 0 public): {len(only)}")
