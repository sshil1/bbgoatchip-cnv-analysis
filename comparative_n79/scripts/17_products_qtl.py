#!/usr/bin/env python3
import sys, re, glob, os
import pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_bin1000_clean"
GFF = "/data/ref/GCF_001704415.1_ARS1_genomic.gff"
MAP = {f"Chr.{n}": nc for nc, n in (l.split()[:2] for l in open("/data/ref/chrom_mapping.txt") if l.strip())}
prod, genes = {}, {}
for ln in open(GFF):
    if ln.startswith("#"): continue
    f = ln.rstrip("\n").split("\t")
    if len(f) < 9: continue
    a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    if f[2] == "gene":
        genes.setdefault(f[0], []).append((int(f[3]), int(f[4]), a.get("Name", "NA"), a.get("gene_biotype", "NA")))
    elif f[2] == "CDS" and "gene" in a and "product" in a:
        prod.setdefault(a["gene"], a["product"])
qtl = {}
for ln in open("/data/ref/goat_QTLs.bed"):
    f = ln.rstrip("\n").split("\t")
    if len(f) >= 4 and f[0] in MAP:
        try: qtl.setdefault(MAP[f[0]], []).append((int(f[1]), int(f[2]), f[3].strip()))
        except ValueError: pass
print("QTL records mapped:", sum(len(v) for v in qtl.values()))
t = pd.read_csv(f"{D}/cnvr_table.tsv", sep="\t").set_index("cnvr")
ids = set()
for fn in glob.glob(f"{D}/annot_*.tsv") + glob.glob(f"{D}/specific_*.tsv"):
    ids |= set(pd.read_csv(fn, sep="\t")["cnvr"])
ids |= {2409, 2410}
rows = []
for i in sorted(ids):
    r = t.loc[i]
    g = [x for x in genes.get(r.chrom, []) if x[0] <= r.end and x[1] >= r.start and x[3] == "protein_coding"]
    names = "; ".join(f"{x[2]}={prod.get(x[2], '?')[:40]}" for x in g)
    q = sorted({x[2] for x in qtl.get(r.chrom, []) if x[0] <= r.end and x[1] >= r.start})
    rows.append((i, r.chrom, r.start, r.end, r.type, r.n_BBG, r.n_public, names, len(q), "|".join(q[:5])))
o = pd.DataFrame(rows, columns=["cnvr","chrom","start","end","type","n_BBG","n_public","genes_products","n_qtl","qtl_traits"])
o.to_csv(f"{D}/final_candidates_annot.tsv", sep="\t", index=False)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 90)
print(o.to_string(index=False))
