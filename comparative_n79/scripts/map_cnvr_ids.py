import pandas as pd
old = pd.read_csv("cnvr_no0314/cnvr_table.tsv", sep="\t").set_index("cnvr")
new = pd.read_csv("cnvr_n79/cnvr_table.tsv", sep="\t").set_index("cnvr")
rows = []
for oid, o in old.iterrows():
    c = new[(new["type"] == o["type"]) & (new["chrom"] == o["chrom"]) & (new["start"] < o["end"]) & (new["end"] > o["start"])]
    best, bs = -1, 0.0
    for nid, n in c.iterrows():
        ov = min(o["end"], n["end"]) - max(o["start"], n["start"])
        s = ov / max(o["end"] - o["start"], n["end"] - n["start"])
        if s > bs:
            best, bs = nid, s
    rows.append((oid, o["type"], o["chrom"], o["start"], o["end"], best if bs >= 0.5 else -1, round(bs, 3)))
m = pd.DataFrame(rows, columns=["old_cnvr", "type", "chrom", "start", "end", "new_cnvr", "overlap"])
m.to_csv("reports/cnvr_id_map_no0314_to_n79.tsv", sep="\t", index=False)
keep = [380, 789, 807, 1020, 1138, 1863]
print(m[m.old_cnvr.isin(keep)].to_string(index=False))
print("old CNVRs:", len(m), "| unmapped:", int((m.new_cnvr == -1).sum()), "| renumbered:", int(((m.new_cnvr != -1) & (m.new_cnvr != m.old_cnvr)).sum()))
