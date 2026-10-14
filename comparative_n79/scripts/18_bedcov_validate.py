#!/usr/bin/env python3
"""Orthogonal read-depth validation of candidate CNVRs: samtools bedcov, region vs flanks."""
import sys, os, glob, shutil, subprocess, tempfile
from concurrent.futures import ThreadPoolExecutor
import numpy as np, pandas as pd
D = sys.argv[1] if len(sys.argv) > 1 else "cnvr_bin1000_clean"
CANDS = [int(x) for x in (sys.argv[2] if len(sys.argv) > 2 else "1019,1861,2409,2410,344,382,789,807,858,1134").split(",")]
BASE = "/data/bbg_comparative"
ST = shutil.which("samtools") or next(iter(glob.glob("/opt/conda/envs/*/bin/samtools")), None)
if not ST: sys.exit("samtools not found")
t = pd.read_csv(f"{D}/cnvr_table.tsv", sep="\t").set_index("cnvr")
a = pd.read_csv(f"{D}/calls_annotated.tsv", sep="\t")
samples = sorted(a["sample"].unique())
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
print(f"samples with BAM: {len(res)} / {len(samples)}")

recs = []
with np.errstate(all="ignore"):
    for s, o in res.items():
        for c in CANDS:
            g = lambda n, q: o[(f"{c}|{n}", q)]
            f10 = (g("L", 10) + g("R", 10)) / 2; f0 = (g("L", 0) + g("R", 0)) / 2
            rel = g("reg", 10) / f10
            mq = (g("reg", 10) / g("reg", 0)) / (f10 / f0)
            recs.append(dict(cnvr=c, sample=s, carrier=s in car[c], bbg=s.startswith("BBGOWN"),
                             rel_q10=float(rel), mq_ratio=float(mq), reg_depth=float(g("reg", 10)), flank_depth=float(f10)))
df = pd.DataFrame(recs); df.to_csv(f"{D}/validation_bedcov.tsv", sep="\t", index=False)
def m(x): return f"{x.median():.2f} (n={len(x)})" if len(x) else "NA"
for c in CANDS:
    r = t.loc[c]; d = df[df.cnvr == c]
    print(f"\nCNVR {c} {r['chrom']}:{int(r['start'])}-{int(r['end'])} {r['type']} {int(r['size'])//1000}kb | mq_ratio median={d.mq_ratio.median():.2f}")
    print(f"  BBG carriers rel: {m(d[d.carrier & d.bbg].rel_q10)} | BBG non-carriers: {m(d[~d.carrier & d.bbg].rel_q10)}")
    print(f"  pub carriers rel: {m(d[d.carrier & ~d.bbg].rel_q10)} | pub non-carriers: {m(d[~d.carrier & ~d.bbg].rel_q10)}")
    v = d[d.carrier & d.bbg].rel_q10.sort_values()
    if len(v): print("  BBG carrier values:", ", ".join(f"{x:.2f}" for x in v))
