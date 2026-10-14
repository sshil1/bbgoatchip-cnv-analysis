import sys
import numpy as np
import pandas as pd

d = sys.argv[1]
calls = pd.read_csv(f"{d}/calls_annotated.tsv", sep="\t")
pca = pd.read_csv(f"{d}/pca_coords.tsv", sep="\t", index_col=0)
tab = pd.read_csv(f"{d}/cnvr_table.tsv", sep="\t")

grp = pca["group"]
samples = list(grp.index)
print("samples in pca_coords:", len(samples))
n_before = len(calls)
calls = calls[calls["sample"].isin(samples)]
print("calls kept:", len(calls), "of", n_before)

tab = tab[tab["class"].isin(["common", "rare"])].copy()
ids = list(tab["cnvr"])
print("CNVRs analysed (common+rare):", len(ids))

agg = calls.groupby(["cnvr", "sample"])["RD"].mean().unstack("sample")
agg = agg.reindex(index=ids, columns=samples)
carr = agg.notna()
rd = agg.fillna(1.0)

def fst_hudson(p1, p2, n1, n2):
    num = (p1 - p2) ** 2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
    den = p1 * (1 - p2) + p2 * (1 - p1)
    out = np.full(len(p1), np.nan)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out

def vst(A, B):
    n1, n2 = A.shape[1], B.shape[1]
    v1 = A.var(axis=1, ddof=1)
    v2 = B.var(axis=1, ddof=1)
    vt = np.concatenate([A, B], axis=1).var(axis=1, ddof=1)
    vs = (v1 * n1 + v2 * n2) / (n1 + n2)
    out = np.full(A.shape[0], np.nan)
    ok = vt > 0
    out[ok] = (vt[ok] - vs[ok]) / vt[ok]
    return out

bbg = [s for s in samples if grp[s] == "G0_BBG"]
others = sorted(set(grp) - {"G0_BBG"})
rows = []
for g in others:
    gs = [s for s in samples if grp[s] == g]
    n1, n2 = len(bbg), len(gs)
    assert n1 > 1 and n2 > 1, (g, n1, n2)
    p1 = carr[bbg].mean(axis=1).values
    p2 = carr[gs].mean(axis=1).values
    f = fst_hudson(p1, p2, n1, n2)
    v = vst(rd[bbg].values, rd[gs].values)
    df = pd.DataFrame({"cnvr": ids, "group": g, "n_BBG": n1, "n_group": n2,
                       "p_BBG": p1, "p_group": p2, "FST_carrier": f, "VST": v})
    rows.append(df)
res = pd.concat(rows, ignore_index=True)
res = res.merge(tab[["cnvr", "chrom", "start", "end", "type", "class"]], on="cnvr", how="left")
out = f"{d}/fst_vst_bbg_vs_groups.tsv"
res.to_csv(out, sep="\t", index=False)
print("wrote", out, "rows", len(res))

print("\n=== distribution per group (BBG vs group) ===")
for g in others:
    r = res[res["group"] == g]
    print(g, "n_group", int(r["n_group"].iloc[0]),
          "| FST median %.3f p95 %.3f max %.3f" % (r["FST_carrier"].median(), r["FST_carrier"].quantile(0.95), r["FST_carrier"].max()),
          "| VST median %.3f p95 %.3f max %.3f" % (r["VST"].median(), r["VST"].quantile(0.95), r["VST"].max()))

print("\n=== top 5 by FST per group ===")
for g in others:
    r = res[res["group"] == g].sort_values("FST_carrier", ascending=False).head(5)
    print(g)
    print(r[["cnvr", "chrom", "start", "end", "type", "p_BBG", "p_group", "FST_carrier", "VST"]].to_string(index=False))

print("\n=== loci in the manuscript tables and BMPR1B CNVR 466 ===")
want = [466]
for fn in ["final_group_loci.tsv", "final_bbg_restricted.tsv"]:
    t = pd.read_csv(f"{d}/{fn}", sep="\t")
    want += list(t["cnvr"])
want = [w for w in dict.fromkeys(want)]
sub = res[res["cnvr"].isin(want)].copy()
sub["g"] = sub["group"].str.split("_").str[0]
w = sub.pivot(index="cnvr", columns="g", values="FST_carrier").round(2)
print("FST_carrier (columns = comparison group)")
print(w.reindex(want).to_string())
