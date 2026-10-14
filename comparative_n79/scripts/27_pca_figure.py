#!/usr/bin/env python3
"""PC1-PC2 scatter + per-group summary table from pca_coords.tsv (no re-computation of the PCA)."""
import sys, re, argparse
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
ap = argparse.ArgumentParser()
ap.add_argument("--dir", default="cnvr_final")
ap.add_argument("--var1", type=float, default=4.2, help="PC1 variance explained (%%), from reports/final_14.txt")
ap.add_argument("--var2", type=float, default=3.3, help="PC2 variance explained (%%)")
ap.add_argument("--out", default="reports/fig_pca_pc1_pc2")
a = ap.parse_args()

p = pd.read_csv(f"{a.dir}/pca_coords.tsv", sep="\t", index_col=0)
groups = sorted(p["group"].unique())
bbg = next(g for g in groups if "BBG" in g)
label = lambda g: re.sub(r"^G\d+_", "", g).replace("_", " ")
# Okabe-Ito colour-blind-safe palette; marker shape also differs per group
pal = ["#D55E00", "#0072B2", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#7F7F7F"]
mk = ["o", "s", "^", "v", "D", "P", "X"]
style = {g: (pal[i % len(pal)], mk[i % len(mk)]) for i, g in enumerate(groups)}

fig, ax = plt.subplots(figsize=(6.4, 5.0), dpi=300)
for g in groups:
    d = p[p.group == g]; col, m = style[g]
    big = g == bbg
    ax.scatter(d.PC1, d.PC2, s=46 if big else 30, c=col, marker=m, alpha=0.9 if big else 0.75,
               edgecolors="black" if big else "white", linewidths=0.7 if big else 0.4,
               label=f"{label(g)} (n = {len(d)})", zorder=3 if big else 2)
    ax.scatter(d.PC1.mean(), d.PC2.mean(), s=150, c=col, marker="*", edgecolors="black", linewidths=0.9, zorder=4)
ax.axhline(0, color="0.85", lw=0.6, zorder=1); ax.axvline(0, color="0.85", lw=0.6, zorder=1)
ax.set_xlabel(f"PC1 ({a.var1:g}% of variance)"); ax.set_ylabel(f"PC2 ({a.var2:g}% of variance)")
ax.spines[["top", "right"]].set_visible(False)
ax.legend(frameon=False, fontsize=8, loc="center left", bbox_to_anchor=(1.01, 0.5), title="Group (stars = centroids)", title_fontsize=8)
fig.tight_layout()
for ext in ("png", "pdf", "svg"): fig.savefig(f"{a.out}.{ext}", bbox_inches="tight")

g = p.groupby("group")[["PC1", "PC2"]].agg(["count", "mean", "std", "min", "max"])
g.columns = [f"{x}_{y}" for x, y in g.columns]
g = g.drop(columns=["PC2_count"]).rename(columns={"PC1_count": "n"})
c = p.groupby("group")[["PC1", "PC2"]].mean()
g["dist_to_BBG_centroid"] = np.sqrt(((c - c.loc[bbg]) ** 2).sum(axis=1))
g = g.round(2); g.to_csv(f"{a.out}_group_summary.tsv", sep="\t")
print(g.to_string()); print("\nwrote:", ", ".join(f"{a.out}.{e}" for e in ("png", "pdf", "svg")), f"{a.out}_group_summary.tsv")
