#!/usr/bin/env python3
"""Call-independent group test: BBG vs contrast group on continuous region/flank depth (rel_q10)."""
import os, sys, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_final"
ps = pd.read_csv(f"{D}/validation_union_persample.tsv", sep="\t")
pca = pd.read_csv(f"{D}/pca_coords.tsv", sep="\t", index_col=0)
grp = pca["group"].to_dict(); ps["group"] = ps["sample"].map(grp)
tab = pd.read_csv(f"{D}/validation_union.tsv", sep="\t").set_index("cnvr")
rows = []
for g in ("G4_Boer", "G5_Saanen", "G6_Bezoar"):
    f = f"{D}/bbg_vs_{g}_sig.tsv"
    ids = pd.read_csv(f, sep="\t")["cnvr"].astype(int).tolist()
    for c in ids:
        d = ps[ps.cnvr == c]; b = d[d.bbg].rel_q10.dropna(); o = d[d.group == g].rel_q10.dropna()
        if len(b) < 3 or len(o) < 3: continue
        p = mannwhitneyu(b, o, alternative="two-sided").pvalue
        rows.append(dict(contrast=g.split("_")[1], cnvr=c, type=tab.loc[c, "type"], kb=tab.loc[c, "kb"],
                         bbg_med=round(b.median(), 2), grp_med=round(o.median(), 2),
                         delta=round(b.median() - o.median(), 2), p=p, call_verdict=tab.loc[c, "verdict"]))
r = pd.DataFrame(rows)
r["fdr"] = np.nan
for g, i in r.groupby("contrast").groups.items():
    p = r.loc[i, "p"].values; n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    adj = np.empty(n); adj[o] = np.minimum(q, 1); r.loc[i, "fdr"] = adj
r["depth_confirmed"] = (r.fdr < 0.05) & (r.delta.abs() >= 0.3)
r["p"] = r.p.map("{:.1e}".format); r["fdr"] = r.fdr.map("{:.1e}".format)
r.to_csv(f"{D}/depth_group_test.tsv", sep="\t", index=False)
print(r.to_string(index=False))
print("\n", r.groupby("contrast").depth_confirmed.agg(["sum", "count"]).to_string())
