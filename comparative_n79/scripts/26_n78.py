#!/usr/bin/env python3
import sys, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
D = "cnvr_no0314"; EXC = {"IRCA-M7-5041", "IRCA-M7-5147"}
ps = pd.read_csv(f"{D}/validation_union_persample.tsv", sep="\t")
pca = pd.read_csv(f"{D}/pca_coords.tsv", sep="\t", index_col=0); ps["group"] = ps["sample"].map(pca["group"].to_dict())
ids = pd.read_csv(f"{D}/bbg_vs_G6_Bezoar_sig.tsv", sep="\t")["cnvr"].astype(int).tolist()
rows = []
for c in ids:
    d = ps[ps.cnvr == c]; b = d[d.bbg].rel_q10.dropna(); r = {"cnvr": c}
    for tag, mask in (("all10", d.group == "G6_Bezoar"), ("no_M7", (d.group == "G6_Bezoar") & ~d["sample"].isin(EXC))):
        o = d[mask].rel_q10.dropna()
        r[f"med_{tag}"] = round(o.median(), 2); r[f"delta_{tag}"] = round(b.median() - o.median(), 2)
        r[f"p_{tag}"] = mannwhitneyu(b, o, alternative="two-sided").pvalue
    r["bbg_med"] = round(b.median(), 2); rows.append(r)
t = pd.DataFrame(rows)
for k in ("all10", "no_M7"):
    p = t[f"p_{k}"].values; n = len(p); o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]; a = np.empty(n); a[o] = np.minimum(q, 1)
    t[f"fdr_{k}"] = a; t[f"ok_{k}"] = (a < 0.05) & (t[f"delta_{k}"].abs() >= 0.3)
for k in ("all10", "no_M7"): t[f"p_{k}"] = t[f"p_{k}"].map("{:.1e}".format); t[f"fdr_{k}"] = t[f"fdr_{k}"].map("{:.1e}".format)
print(t[["cnvr", "bbg_med", "med_all10", "delta_all10", "fdr_all10", "ok_all10", "med_no_M7", "delta_no_M7", "fdr_no_M7", "ok_no_M7"]].to_string(index=False))
print("\nconfirmed all10:", int(t.ok_all10.sum()), "| confirmed without M7 pair:", int(t.ok_no_M7.sum()))
