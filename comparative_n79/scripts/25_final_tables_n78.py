#!/usr/bin/env python3
import sys, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_final"
v = pd.read_csv(f"{D}/validation_union.tsv", sep="\t").set_index("cnvr")
d = pd.read_csv(f"{D}/depth_group_test.tsv", sep="\t")
genes = {}
for g in ("G4_Boer", "G5_Saanen", "G6_Bezoar"):
    s = pd.read_csv(f"{D}/bbg_vs_{g}_sig.tsv", sep="\t")
    for _, r in s.iterrows(): genes[int(r["cnvr"])] = r.get("genes", "") if isinstance(r.get("genes", ""), str) else ""
rows = []
for c, x in d.groupby("cnvr"):
    conf = x[x.depth_confirmed]
    callok = str(v.loc[c, "verdict"]).startswith("SUPPORTED")
    tier = "A" if (callok and len(conf)) else ("B" if len(conf) else "excluded")
    best = x.iloc[(x.delta.abs()).argmax()]
    rows.append(dict(cnvr=c, locus=v.loc[c, "locus"], type=v.loc[c, "type"], kb=v.loc[c, "kb"], tier=tier,
        confirmed_vs=",".join(conf.contrast) or "-", tested_vs=",".join(x.contrast),
        bbg_med=best.bbg_med, grp_med=best.grp_med, delta=best.delta, call_verdict=v.loc[c, "verdict"],
        mq_ratio=v.loc[c, "mq_ratio"], genes=genes.get(c, "")))
t = pd.DataFrame(rows).sort_values(["tier", "locus"])
t.to_csv(f"{D}/final_group_loci.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(t.drop(columns=["bbg_med", "grp_med"]).to_string(index=False))
print("\n", t.tier.value_counts().to_string())
b = v.loc[[380, 789, 807, 1020, 1138, 1863]].reset_index()
b.to_csv(f"{D}/final_bbg_restricted.tsv", sep="\t", index=False)
print("\nBBG-restricted:\n", b[["cnvr", "locus", "type", "kb", "n_carr", "carr_rel", "noncarr_rel", "mq_ratio", "verdict"]].to_string(index=False))
