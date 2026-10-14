#!/usr/bin/env python3
"""14_group_analysis.py -- group-aware CNV analysis (PCA, Jaccard, group-specific CNVRs, BBG vs groups)."""
import argparse, math
import numpy as np
import pandas as pd

BASE = "/data/bbg_comparative"
ap = argparse.ArgumentParser()
ap.add_argument("--dir", default=f"{BASE}/cnvr_bin1000")
ap.add_argument("--manifest", default=f"{BASE}/runs_panel72.tsv")
a = ap.parse_args()

d = pd.read_csv(f"{a.dir}/calls_annotated.tsv", sep="\t")
t = pd.read_csv(f"{a.dir}/cnvr_table.tsv", sep="\t").set_index("cnvr")
man = pd.read_csv(a.manifest, sep="\t", usecols=["ID", "Group"]).drop_duplicates("ID").set_index("ID")["Group"]
def gname(s): return "G0_BBG" if s.startswith("BBGOWN") else man.get(s, "UNK")
samples = sorted(d["sample"].unique())
grp = pd.Series({s: gname(s) for s in samples})
print("== group sizes ==\n" + grp.value_counts().sort_index().to_string())
if (grp == "UNK").any(): print("UNMATCHED samples:", list(grp[grp == "UNK"].index))
G = sorted(grp.unique())

M = pd.crosstab(d["sample"], d["cnvr"]).clip(upper=1).reindex(samples).fillna(0)
keep = [c for c in M.columns if t.loc[c, "class"] in ("common", "rare")]
X = M[keep].values.astype(float)
print(f"\nCNVRs used (common+rare): {len(keep)}")
freq = pd.DataFrame({g: M.loc[list(grp.index[grp == g]), keep].mean() for g in G})

# ---- PCA ----
Xc = X - X.mean(0)
U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
var = S ** 2 / np.sum(S ** 2)
pcs = pd.DataFrame(U[:, :5] * S[:5], index=samples, columns=[f"PC{i}" for i in range(1, 6)])
pcs["group"] = grp
pcs.to_csv(f"{a.dir}/pca_coords.tsv", sep="\t")
print("\nvariance explained PC1-5 (%):", (var[:5] * 100).round(1).tolist())
def eta2(v):
    gm = v.mean(); tot = ((v - gm) ** 2).sum()
    bet = sum(len(v[grp.values == g]) * (v[grp.values == g].mean() - gm) ** 2 for g in G)
    return bet / tot
print("eta^2 (share of PC variance explained by group): " +
      ", ".join(f"PC{i+1}={eta2(pcs[f'PC{i+1}'].values):.2f}" for i in range(4)))
print("\nPC centroids by group (mean, sd):")
print(pcs.groupby("group")[["PC1", "PC2", "PC3"]].agg(["mean", "std"]).round(2).to_string())

# ---- Jaccard between groups ----
Xb = X.astype(int)
inter = Xb @ Xb.T; sz = Xb.sum(1)
J = inter / (sz[:, None] + sz[None, :] - inter)
idx = {g: np.where(grp.values == g)[0] for g in G}
Jg = pd.DataFrame(index=G, columns=G, dtype=float)
for gi in G:
    for gj in G:
        sub = J[np.ix_(idx[gi], idx[gj])]
        if gi == gj:
            n = len(idx[gi]); Jg.loc[gi, gj] = (sub.sum() - np.trace(sub)) / (n * (n - 1)) if n > 1 else np.nan
        else:
            Jg.loc[gi, gj] = sub.mean()
print("\nMean Jaccard similarity between groups (diagonal = within group):")
print(Jg.round(3).to_string())
Jg.to_csv(f"{a.dir}/group_jaccard.tsv", sep="\t")

# ---- group-specific CNVRs ----
rows = []
for g in G:
    others = [x for x in G if x != g]
    base = freq[g] >= 0.5
    strict = freq[base & (freq[others].max(axis=1) == 0)]
    lenient = freq[base & (freq[others].max(axis=1) <= 0.1)]
    rows.append((g, int((grp == g).sum()), len(strict), len(lenient)))
    lenient.join(t[["chrom", "start", "end", "size", "type"]]).to_csv(f"{a.dir}/specific_{g}.tsv", sep="\t")
print("\nGroup-specific CNVRs (freq>=0.5 in group; other groups: strict=0, lenient<=0.1):")
print(pd.DataFrame(rows, columns=["group", "n_samples", "strict", "lenient"]).to_string(index=False))

# ---- BBG vs each group (Fisher + BH) ----
def fisher(a1, b1, c1, d1):
    n1, n2, k, tot = a1 + b1, c1 + d1, a1 + c1, a1 + b1 + c1 + d1
    pr = lambda x: math.comb(n1, x) * math.comb(n2, k - x) / math.comb(tot, k)
    lo, hi = max(0, k - n2), min(k, n1); p0 = pr(a1)
    return min(1.0, sum(pr(x) for x in range(lo, hi + 1) if pr(x) <= p0 * (1 + 1e-7)))
def bh(p):
    p = np.asarray(p, float); m = len(p); o = np.argsort(p)
    r = np.minimum.accumulate((p[o] * m / (np.arange(m) + 1))[::-1])[::-1]
    q = np.empty(m); q[o] = np.minimum(r, 1.0); return q
Mk = M[keep]; bbg = list(grp.index[grp == "G0_BBG"]); nb = len(bbg)
print(f"\nBBG (n={nb}) vs each group: significant CNVRs (FDR<0.05 and |delta freq|>=0.4)")
out = []
for g in G:
    if g == "G0_BBG": continue
    og = list(grp.index[grp == g]); no = len(og)
    cb, co = Mk.loc[bbg].sum(axis=0).values, Mk.loc[og].sum(axis=0).values
    p = np.array([fisher(int(x), nb - int(x), int(y), no - int(y)) for x, y in zip(cb, co)])
    q = bh(p); delta = cb / nb - co / no
    sig = (q < 0.05) & (np.abs(delta) >= 0.4)
    out.append((g, no, int(sig.sum()), int((sig & (delta > 0)).sum()), int((sig & (delta < 0)).sum())))
print(pd.DataFrame(out, columns=["vs_group", "n", "n_sig", "higher_in_BBG", "lower_in_BBG"]).to_string(index=False))
