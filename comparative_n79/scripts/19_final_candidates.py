#!/usr/bin/env python3
import sys, math
import numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_bin1000_clean"
ann = pd.read_csv(f"{D}/final_candidates_annot.tsv", sep="\t")
val = pd.read_csv(f"{D}/validation_bedcov.tsv", sep="\t")
tab = pd.read_csv(f"{D}/cnvr_table.tsv", sep="\t").set_index("cnvr")
pca = pd.read_csv(f"{D}/pca_coords.tsv", sep="\t", index_col=0)
grp = pca["group"].to_dict()
def hyp(N, K, n, k):
    return sum(math.comb(K, i) * math.comb(N - K, n - i) for i in range(k, min(K, n) + 1)) / math.comb(N, n)
N = val["sample"].nunique(); rows = []
for c, d in val.groupby("cnvr"):
    r = tab.loc[c]; car = d[d.carrier]; non = d[~d.carrier]
    cm = car.rel_q10.median() if len(car) else np.nan; nm = non.rel_q10.median(); mq = d.mq_ratio.median()
    ok = (cm < 0.75) if r["type"] == "deletion" else (cm > 1.25)
    v = "ARTIFACT (low-cov region)" if (mq < 0.8 or not 0.85 <= nm <= 1.15) else ("VALIDATED" if ok else "UNSUPPORTED")
    gs = car["sample"].map(grp).value_counts(); sz = d["sample"].map(grp).value_counts()
    top = gs.index[0]; p = hyp(N, len(car), int(sz[top]), int(gs[top]))
    g = ann.loc[ann.cnvr == c, "genes_products"]
    genes = ";".join(x.split("=")[0] for x in str(g.iloc[0]).split("; ")) if len(g) and isinstance(g.iloc[0], str) else ""
    rows.append(dict(cnvr=c, locus=f"{r['chrom']}:{int(r['start'])}-{int(r['end'])}", type=r["type"], size_kb=int(r["size"]) // 1000,
                     genes=genes, n_BBG=int(r["n_BBG"]), n_public=int(r["n_public"]), car_rel=round(cm, 2), noncar_rel=round(nm, 2),
                     mq=round(mq, 2), verdict=v, top_group=f"{top}:{int(gs[top])}/{int(sz[top])}", p_group_enrich=f"{p:.1e}"))
o = pd.DataFrame(rows).sort_values(["verdict", "cnvr"], ascending=[False, True])
o.to_csv("reports/candidates_final.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 40)
print(o.to_string(index=False))
