#!/usr/bin/env python3
"""Annotate CNVRs with overlapping genes (ARS1 RefSeq GFF) and QTLs."""
import sys, glob, os, re
import pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_bin1000_clean"
GFF = "/data/ref/GCF_001704415.1_ARS1_genomic.gff"
QTL = "/data/ref/goat_QTLs.bed"

genes = {}
for ln in open(GFF):
    if ln.startswith("#"): continue
    f = ln.rstrip("\n").split("\t")
    if len(f) < 9 or f[2] not in ("gene", "pseudogene"): continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    name = a.get("Name") or a.get("gene") or a.get("ID", "NA")
    bt = a.get("gene_biotype", "NA")
    genes.setdefault(f[0], []).append((int(f[3]), int(f[4]), name, bt))

qtl = {}
if os.path.exists(QTL):
    for ln in open(QTL):
        f = ln.split("\t")
        if len(f) >= 4 and not ln.startswith(("#", "track", "browser")):
            try: qtl.setdefault(f[0], []).append((int(f[1]), int(f[2]), f[3].strip()))
            except ValueError: pass
print("GFF chroms:", len(genes), "| QTL chroms:", len(qtl),
      "| QTL chrom overlap with GFF:", len(set(qtl) & set(genes)))

def annot(df):
    rows = []
    for _, r in df.iterrows():
        c, s, e = r["chrom"], int(r["start"]), int(r["end"])
        g = [x for x in genes.get(c, []) if x[0] <= e and x[1] >= s]
        pc = sorted({x[2] for x in g if x[3] == "protein_coding"})
        oth = sorted({x[2] for x in g if x[3] != "protein_coding"})
        q = sorted({x[2] for x in qtl.get(c, []) if x[0] <= e and x[1] >= s})
        rows.append((len(pc), ";".join(pc), ";".join(oth), len(q), ";".join(q[:8])))
    out = df.copy()
    out[["n_pc_genes", "protein_coding", "other_genes", "n_qtl", "qtl_traits"]] = pd.DataFrame(rows, index=df.index)
    return out

t = pd.read_csv(f"{D}/cnvr_table.tsv", sep="\t")
sets = {
  "bbg_only_recurrent": t[(t.n_BBG >= 3) & (t.n_public == 0)],
  "bbg_vs_public_sig": t[(t.fdr < 0.05) & (t.delta.abs() >= 0.4)],
}
for fn in glob.glob(f"{D}/specific_*.tsv"):
    s = pd.read_csv(fn, sep="\t")
    if {"chrom", "start", "end"} <= set(s.columns) and len(s):
        sets[os.path.basename(fn)[:-4]] = s
for k, df in sets.items():
    if not len(df): print(f"\n## {k}: 0 CNVRs"); continue
    a = annot(df); a.to_csv(f"{D}/annot_{k}.tsv", sep="\t", index=False)
    print(f"\n## {k}: {len(a)} CNVRs")
    cols = [c for c in ["cnvr","type","size","n_BBG","n_public","n_pc_genes","protein_coding","n_qtl"] if c in a.columns]
    print(a[cols].to_string(index=False, max_colwidth=70))
