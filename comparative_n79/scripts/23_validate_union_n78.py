#!/usr/bin/env python3
"""Depth validation (samtools bedcov, region vs flanks) of all loci from the BBG-vs-group contrasts + BBG-restricted loci."""
import sys, os, glob, shutil, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_final"
EXTRA = [380, 789, 807, 1020, 1138, 1863]          # BBG-restricted loci (final IDs)
BASE = "/data/bbg_comparative"
ST = shutil.which("samtools") or next(iter(glob.glob("/opt/conda/envs/*/bin/samtools") + glob.glob("/home/*/*conda*/envs/*/bin/samtools")), None)
if not ST: sys.exit("samtools not found")
t = pd.read_csv(f"{D}/cnvr_table.tsv", sep="\t").set_index("cnvr")
a = pd.read_csv(f"{D}/calls_annotated.tsv", sep="\t")
samples = sorted(a["sample"].unique())
why = {}
for g in ("G4_Boer", "G5_Saanen", "G6_Bezoar"):
    f = f"{D}/bbg_vs_{g}_sig.tsv"
    if os.path.exists(f):
        for c in pd.read_csv(f, sep="\t")["cnvr"]: why.setdefault(int(c), []).append(g.split("_")[1])
for c in EXTRA: why.setdefault(c, []).append("BBG-only")
CANDS = sorted(why)
print(f"{len(CANDS)} loci to check")
car = {c: set(a.loc[a["cnvr"] == c, "sample"]) for c in CANDS}

def bam(s):
    for p in (f"{BASE}/public_wgs/{s}/{s}.8x.bam", f"{BASE}/own_8x/{s}.8x.bam"):
        if os.path.exists(p) and os.path.exists(p + ".bai"): return p

rows = []
for c in CANDS:
    r = t.loc[c]; s = int(r["start"]) - 1; e = int(r["end"]); sz = e - s
    F = int(min(max(2 * sz, 100000), 300000))
    rows += [(r["chrom"], s, e, f"{c}|reg"), (r["chrom"], max(0, s - F), s, f"{c}|L"), (r["chrom"], e, e + F, f"{c}|R")]
bedf = tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False)
for x in rows: bedf.write("\t".join(map(str, x)) + "\n")
bedf.close()

def run(s):
    b = bam(s)
    if not b: return s, None
    out = {}
    for q in (0, 10):
        p = subprocess.run([ST, "bedcov", "-Q", str(q), bedf.name, b], capture_output=True, text=True)
        if p.returncode: return s, None
        for ln in p.stdout.splitlines():
            f = ln.split("\t"); out[(f[3], q)] = np.float64(f[4]) / (int(f[2]) - int(f[1]))
    return s, out

res = {}
with ThreadPoolExecutor(8) as ex:
    for s, o in ex.map(run, samples):
        if o: res[s] = o
print(f"samples with BAM: {len(res)} / {len(samples)}", flush=True)

recs = []
with np.errstate(all="ignore"):
    for s, o in res.items():
        for c in CANDS:
            g = lambda n, q: o[(f"{c}|{n}", q)]
            f10 = (g("L", 10) + g("R", 10)) / 2; f0 = (g("L", 0) + g("R", 0)) / 2
            recs.append(dict(cnvr=c, sample=s, carrier=s in car[c], bbg=s.startswith("BBGOWN"),
                             rel_q10=float(g("reg", 10) / f10), mq_ratio=float((g("reg", 10) / g("reg", 0)) / (f10 / f0))))
df = pd.DataFrame(recs); df.to_csv(f"{D}/validation_union_persample.tsv", sep="\t", index=False)

out = []
for c in CANDS:
    d = df[df.cnvr == c]; r = t.loc[c]; dele = str(r["type"]).startswith("del")
    cm = d[d.carrier].rel_q10.median(); nm = d[~d.carrier].rel_q10.median(); mq = d.mq_ratio.median()
    n_car = int(d.carrier.sum())
    if n_car < 3: v = "FEW_CARRIERS"
    elif dele: v = "SUPPORTED" if (cm <= 0.75 and nm >= 0.85) else ("WEAK" if cm <= 0.85 else "NOT_SUPPORTED")
    else:      v = "SUPPORTED" if (cm >= 1.25 and nm <= 1.15) else ("WEAK" if cm >= 1.15 else "NOT_SUPPORTED")
    if mq < 0.7: v += "+LOWMAP"
    out.append(dict(cnvr=c, locus=f"{r['chrom']}:{int(r['start'])}-{int(r['end'])}", type=str(r["type"])[:3], kb=int(r["size"]) // 1000,
                    contrasts=",".join(why[c]), n_carr=n_car, carr_rel=round(cm, 2), noncarr_rel=round(nm, 2), mq_ratio=round(mq, 2), verdict=v))
o = pd.DataFrame(out); o.to_csv(f"{D}/validation_union.tsv", sep="\t", index=False)
print(o.to_string(index=False))
print("\n", o.verdict.value_counts().to_string())
