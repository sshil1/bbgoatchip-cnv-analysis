#!/usr/bin/env python3
import sys, math
import numpy as np, pandas as pd
try:
    from scipy.stats import fisher_exact
except Exception:
    fisher_exact = None
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_final"
GFF = "/data/ref/GCF_001704415.1_ARS1_genomic.gff"
t = pd.read_csv(f"{D}/cnvr_table.tsv", sep="\t").set_index("cnvr")
a = pd.read_csv(f"{D}/calls_annotated.tsv", sep="\t")
grp = pd.read_csv(f"{D}/pca_coords.tsv", sep="\t", index_col=0)["group"].to_dict()
samples = sorted(grp)
cnvrs = t.index[t["class"].isin(["common", "rare"])]
ct = pd.crosstab(a["cnvr"], a["sample"]).clip(upper=1).reindex(index=cnvrs, columns=samples, fill_value=0)

genes, prod = {}, {}
for ln in open(GFF):
    if ln.startswith("#"): continue
    f = ln.rstrip("\n").split("\t")
    if len(f) < 9: continue
    at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if f[2] == "gene" and at.get("gene_biotype") == "protein_coding":
        genes.setdefault(f[0], []).append((int(f[3]), int(f[4]), at.get("Name", "NA")))
    elif f[2] == "CDS" and "gene" in at and "product" in at:
        prod.setdefault(at["gene"], at["product"])

def fisher(a1, n1, a2, n2):
    if fisher_exact: return fisher_exact([[a1, n1 - a1], [a2, n2 - a2]])[1]
    K, N = a1 + a2, n1 + n2
    pr = lambda x: math.comb(n1, x) * math.comb(n2, K - x) / math.comb(N, K)
    p0 = pr(a1)
    return sum(pr(x) for x in range(max(0, K - n2), min(n1, K) + 1) if pr(x) <= p0 * (1 + 1e-9))
def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p); q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]; out = np.empty(n); out[o] = np.minimum(q, 1); return out

bbg = [s for s in samples if grp[s] == "G0_BBG"]
for g in ["G1_BDG_Bengal", "G2_Pakistan", "G3_EastAsia"]:
    og = [s for s in samples if grp[s] == g]
    ab, ag = ct[bbg].sum(axis=1), ct[og].sum(axis=1)
    idx = ct.index
    pv = [fisher(int(ab[i]), len(bbg), int(ag[i]), len(og)) for i in idx]
    res = pd.DataFrame({"cnvr": idx, "n_BBG": ab[idx].values, "n_grp": ag[idx].values, "fdr": bh(pv)})
    res["freq_BBG"] = res.n_BBG / len(bbg); res["freq_grp"] = res.n_grp / len(og); res["delta"] = res.freq_BBG - res.freq_grp
    sig = res[(res.fdr < 0.05) & (res.delta.abs() >= 0.4)].copy()
    rows = []
    for _, r in sig.iterrows():
        c = t.loc[int(r["cnvr"])]
        gl = [x[2] for x in genes.get(c["chrom"], []) if x[0] <= c["end"] and x[1] >= c["start"]]
        gs = ";".join(f"{n}" + (f"({prod[n][:25]})" if n.startswith("LOC") and n in prod else "") for n in gl[:6])
        rows.append((int(r["cnvr"]), f"{c['chrom']}:{int(c['start'])}-{int(c['end'])}", c["type"], int(c["size"]) // 1000,
                     int(r["n_BBG"]), int(r["n_grp"]), round(r["freq_BBG"], 2), round(r["freq_grp"], 2), f"{r['fdr']:.1e}",
                     "higher_in_BBG" if r["delta"] > 0 else "lower_in_BBG", gs))
    o = pd.DataFrame(rows, columns=["cnvr","locus","type","size_kb","n_BBG","n_grp","freq_BBG","freq_grp","fdr","direction","genes"])
    o.to_csv(f"{D}/bbg_vs_{g}_sig.tsv", sep="\t", index=False)
    pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 60)
    print(f"\n== BBG vs {g}: n_sig={len(o)} (tested {len(res)}) ==")
    print(o.to_string(index=False))
