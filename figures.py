"""Figures for the PVAT pilot. Run after analysis.py."""
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

R = Path("results"); F = Path("figures"); F.mkdir(exist_ok=True)
plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False,
                     "font.family": "DejaVu Sans"})

res = pd.read_csv(R / "genome_wide_paired.csv", index_col=0)
gs = pd.read_csv(R / "gene_set_scores.csv")
gsd = pd.read_csv(R / "gene_set_diff_by_patient.csv", index_col=0)

# genes shown in panel C, grouped by theme (selected from the genome-wide ranking)
THEMES = {
    "Endothelial activation": ["ICAM1", "VCAM1", "SELE"],
    "NF-\u03baB signalling": ["NFKBIA", "TNFAIP3", "BIRC3"],
    "Cytokines": ["IL6", "CCL2", "CCL8"],
    "Macrophages": ["CD68", "CD163", "SPP1"],
    "Lymphoid / antibody": ["CCL21", "CCL19", "IGKC", "IGLC2", "JCHAIN"],
}

# per-patient log2FC for the selected genes from the analysis output
import gzip
expr_fc = pd.read_csv(R / "marker_log2FC_by_patient.csv", index_col=0)


def per_patient_fc(genes):
    # recompute from the raw matrix to include genes outside the marker sets
    from analysis import load
    expr, ann = load()
    a = ann[ann.site == "aorta"].sort_values("patient"); l = ann[ann.site == "LIMA"].sort_values("patient")
    A, L = expr[a.index], expr[l.index]
    A.columns = L.columns = a.patient.values
    return (A - L).loc[genes]


fig = plt.figure(figsize=(15, 5.2))
gsp = fig.add_gridspec(1, 3, width_ratios=[1.25, 1, 1.15], wspace=0.42)

# A: pre-specified gene-set scores
ax = fig.add_subplot(gsp[0])
order = gs.sort_values("mean_score_diff").gene_set.tolist()
rng = np.random.default_rng(1)
for i, name in enumerate(order):
    d = gsd[name].values
    row = gs.set_index("gene_set").loc[name]
    col = "#b5446e" if row.fdr < 0.1 else "#9a9aa6"
    ax.barh(i, d.mean(), color=col, alpha=0.35, height=0.6)
    ax.scatter(d, np.full(len(d), i) + rng.uniform(-0.15, 0.15, len(d)), s=14, color=col, zorder=3)
    if row.fdr < 0.1:
        ax.text(1.0, i, f"FDR {row.fdr:.2f}", va="center", fontsize=8, color=col, transform=ax.get_yaxis_transform(), ha="right")
ax.axvline(0, color="grey", lw=0.8)
ax.set_yticks(range(len(order))); ax.set_yticklabels(order, fontsize=8.5)
ax.set_xlabel("score difference, aortic − LIMA PVAT\n(dots = 5 patients)")
ax.set_title("A  Pre-specified gene sets", loc="left", fontweight="bold")

# B: genome-wide
ax = fig.add_subplot(gsp[1])
hit = (res.patients_up.isin([0, 5])) & (res.log2FC_aorta_vs_LIMA.abs() > np.log2(1.5))
ax.scatter(res.log2FC_aorta_vs_LIMA[~hit], res.mod_t[~hit], s=2, color="#cfd0d6", rasterized=True)
ax.scatter(res.log2FC_aorta_vs_LIMA[hit], res.mod_t[hit], s=3, color="#6d597a", rasterized=True)
for g in ["CCL21", "IGKC", "IGLC2", "JCHAIN", "IL6", "CCL2", "HSPA1A"]:
    if g in res.index:
        ax.annotate(g, (res.loc[g, "log2FC_aorta_vs_LIMA"], res.loc[g, "mod_t"]), fontsize=7.5,
                    xytext=(3, 2), textcoords="offset points")
ax.axhline(0, color="grey", lw=0.8); ax.axvline(0, color="grey", lw=0.8)
ax.set_xlabel("mean log2 fold change, aortic vs LIMA")
ax.set_ylabel("moderated paired t")
ax.set_title(f"B  {len(res):,} genes", loc="left", fontweight="bold")
ax.text(0.03, 0.97, f"{int((hit & (res.log2FC_aorta_vs_LIMA > 0)).sum())} genes \u22651.5\u00d7 higher in aortic PVAT\nin all 5 patients", transform=ax.transAxes, va="top", ha="left", fontsize=8)

# C: per-patient heatmap
ax = fig.add_subplot(gsp[2])
genes = [g for v in THEMES.values() for g in v]
M = per_patient_fc(genes)
im = ax.imshow(M.values, aspect="auto", cmap="RdBu_r", norm=TwoSlopeNorm(0, -5, 5))
ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=8)
ax.set_xticks(range(M.shape[1])); ax.set_xticklabels(M.columns, fontsize=8)
ax.set_xlabel("patient")
y = 0
for theme, gl in THEMES.items():
    ax.axhline(y - 0.5, color="white", lw=2)
    ax.text(M.shape[1] - 0.4, y + len(gl) / 2 - 0.5, theme, fontsize=8, va="center")
    y += len(gl)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.38)
cb.set_label("log2 fold change\n(aortic − LIMA)", fontsize=8)
ax.set_title("C  Same direction in every patient", loc="left", fontweight="bold")

fig.savefig(F / "main_figure.png", dpi=180, bbox_inches="tight")
print("ok")
