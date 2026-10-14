"""Robustness checks for the BBG comparative CNV analysis (n=79; 1,366 tested CNVRs).
Reimplements Fisher exact + BH-FDR + |delta freq| >= 0.4 and runs:
 (1) label permutation (500), (2) BBG down-sampling to 9/10 (200 draws),
 (3) leave-one-project-out for Saanen.
Usage: python3 16_robustness_checks.py [BASE_DIR] > 16_robustness_checks.out
Random seed: 42 (numpy default_rng). Requires pandas, numpy, scipy.
"""
import sys
import pandas as pd, numpy as np
from functools import lru_cache
from scipy.stats import fisher_exact
rng=np.random.default_rng(42)
B=(sys.argv[1] if len(sys.argv)>1 else "/data/bbg_comparative").rstrip("/")+"/"
pc=pd.read_csv(B+"cnvr_n79/pca_coords.tsv",sep="\t",index_col=0)
grp=pc["group"]; samples=list(pc.index)
t=pd.read_csv(B+"cnvr_n79/cnvr_table.tsv",sep="\t")
ids=t[t["class"].isin(["common","rare"])].cnvr.tolist()
c=pd.read_csv(B+"cnvr_n79/calls_annotated.tsv",sep="\t",usecols=["sample","cnvr"]).drop_duplicates()
c=c[c.cnvr.isin(ids)]
X=pd.crosstab(c["sample"],c.cnvr).reindex(index=samples,columns=ids).fillna(0).clip(upper=1).values.astype(int)
print("matrix",X.shape)
@lru_cache(None)
def fp(k1,n1,k2,n2): return fisher_exact([[k1,n1-k1],[k2,n2-k2]])[1]
def bh(p):
    p=np.asarray(p); m=len(p); o=np.argsort(p); r=np.empty(m); r[o]=np.arange(1,m+1)
    q=p*m/r; qs=q[o][::-1]; qs=np.minimum.accumulate(qs)[::-1]; out=np.empty(m); out[o]=np.minimum(qs,1); return out
def sig(a,b,Xm):
    k1=Xm[a].sum(0); k2=Xm[b].sum(0); n1=len(a); n2=len(b)
    p=np.array([fp(int(x),n1,int(y),n2) for x,y in zip(k1,k2)])
    q=bh(p); d=k1/n1-k2/n2
    return (q<0.05)&(np.abs(d)>=0.4)
G=lambda g:[i for i,s in enumerate(samples) if grp[s]==g]
bbg=G("G0_BBG"); out={}
print("== 1. reproduction (expect Saanen 13, Bezoar 13)")
for g in ["G1_BDG_Bengal","G2_Pakistan","G3_EastAsia","G4_Boer","G5_Saanen","G6_Bezoar"]:
    out[g]=sig(bbg,G(g),X); print(g,int(out[g].sum()))
print("distinct:",int((out["G5_Saanen"]|out["G6_Bezoar"]).sum()))
print("\n== 2. label permutation (500): loci passing, BBG-sized vs Saanen-/Bezoar-sized")
allidx=np.arange(len(samples)); res={"G5_Saanen":[],"G6_Bezoar":[]}
for _ in range(500):
    perm=rng.permutation(allidx); a=list(perm[:22]); pos=22
    for g in res:
        n=len(G(g)); b=list(perm[pos:pos+n]); pos+=n; res[g].append(int(sig(a,b,X).sum()))
for g,v in res.items(): v=np.array(v); print(g,"mean",v.mean().round(2),"95th pct",np.percentile(v,95),"max",v.max(),"P(>=obs)",(v>=out[g].sum()).mean())
print("\n== 3. BBG down-sampled to comparator size (200 draws): median [min-max] loci, overlap with full-data loci")
for g,n in [("G5_Saanen",9),("G6_Bezoar",10)]:
    r=[];ov=[]
    for _ in range(200):
        a=list(rng.choice(bbg,n,replace=False)); s_=sig(a,G(g),X); r.append(int(s_.sum())); ov.append(int((s_&out[g]).sum()))
    print(g,"n_BBG=%d"%n,np.median(r),[min(r),max(r)],"| median of the full-data loci recovered:",np.median(ov),"of",int(out[g].sum()))
print("\n== 4. leave-one-project-out, Saanen: loci (of the full-data set) still significant")
sp=pd.read_csv(B+"reports/supp_sample_table_n78.tsv",sep="\t"); r2=pd.read_csv(B+"reports/run_to_study.tsv",sep="\t",header=None,names=["run","proj","st","bs"]); m=dict(zip(r2.run,r2.proj))
def pj(r):
    if isinstance(r["BioProject"],str) and r["BioProject"].startswith("PRJ"): return r["BioProject"]
    for k in [r["Sample"]]+str(r["Runs"]).replace(";",",").split(","):
        if k.strip() in m: return m[k.strip()]
    return "NA"
sp["proj"]=sp.apply(pj,axis=1); pm=dict(zip(sp.Sample,sp.proj))
sa=G("G5_Saanen"); projs=sorted({pm.get(samples[i],"NA") for i in sa})
for p in projs:
    keep=[i for i in sa if pm.get(samples[i],"NA")!=p]; s_=sig(bbg,keep,X)
    print("drop",p,"(n left %d)"%len(keep),"-> significant",int(s_.sum()),"| of full-data loci still significant:",int((s_&out["G5_Saanen"]).sum()),"of",int(out["G5_Saanen"].sum()))
