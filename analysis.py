"""Inflamed vs. protected perivascular fat: a paired pilot on GSE152326.

Perivascular adipose tissue (PVAT) from the proximal aorta (atherosclerosis-prone)
and from the left internal mammary artery (LIMA, atherosclerosis-resistant) of the
same 5 patients with coronary artery disease (Human Gene 2.0 ST, Entrez CDF, RMA log2).

Run:  python download_data.py && python analysis.py
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats, special, optimize
from statsmodels.stats.multitest import multipletests

DATA = Path("data")
OUT = Path("results"); OUT.mkdir(exist_ok=True)

# Marker-gene sets, chosen from well-established cell-type and pathway markers.
GENE_SETS = {
    "Chemokines & cytokines": ["CCL2", "CCL8", "CCL3", "CCL4", "CXCL9", "CXCL10", "IL6", "IL1B", "TNF"],
    "Macrophages": ["CD68", "CD163", "MRC1", "LYVE1", "C1QA", "C1QB", "TREM2", "SPP1"],
    "T cells": ["CD3D", "CD3E", "CD2", "CD4", "CD8A"],
    "B cells & lymphoid niches": ["MS4A1", "CD79A", "CD19", "CXCL13", "CCL19", "CCL21"],
    "Neutrophils": ["S100A8", "S100A9", "CSF3R", "FCGR3B", "CXCR2"],
    "Thermogenic (brown-like) fat": ["UCP1", "PPARGC1A", "CIDEA", "PRDM16", "DIO2", "CKMT2"],
    "Adipocyte function": ["ADIPOQ", "LEP", "PLIN1", "LPL", "FABP4", "PPARG"],
    "Fibrosis / ECM": ["COL1A1", "COL3A1", "COL6A3", "POSTN", "FN1", "LOX"],
    "Endocannabinoid system": ["CNR1", "CNR2", "GPR55", "FAAH", "MGLL", "DAGLA", "DAGLB", "NAPEPLD"],
    # Experimentally validated targets reported in the literature (exploratory, short lists)
    "let-7 targets": ["HMGA2", "LIN28B", "IGF2BP1", "IGF2BP2", "KRAS", "NRAS", "TRIM71"],
    "miR-21 targets": ["PTEN", "PDCD4", "SPRY1", "RECK", "TIMP3", "SMAD7"],
}


def load():
    m = pd.read_csv(DATA / "GSE152326_series_matrix.txt.gz", sep="\t", comment="!", index_col=0)
    m.index = m.index.str.replace("_at", "", regex=False).astype(int)
    gi = pd.read_csv(DATA / "Homo_sapiens.gene_info.gz", sep="\t", usecols=["GeneID", "Symbol"])
    sym = gi.set_index("GeneID").Symbol.reindex(m.index)
    m = m[sym.notna().values]
    m.index = sym.dropna().values
    m = m[~m.index.duplicated()]
    # sample annotation from the matrix header
    lines = [l for l in __import__("gzip").open(DATA / "GSE152326_series_matrix.txt.gz", "rt") if l.startswith("!Sample_title")]
    titles = [t.strip('"') for t in lines[0].rstrip("\n").split("\t")[1:]]
    patient = [t.split()[0] for t in titles]
    site = ["aorta" if " diseased" in t and "non-diseased" not in t else "LIMA" for t in titles]
    ann = pd.DataFrame({"patient": patient, "site": site}, index=m.columns)
    return m, ann


def squeeze_var(s2, df):
    """Empirical-Bayes variance shrinkage (Smyth 2004, method of moments)."""
    z = np.log(s2)
    e = z - special.digamma(df / 2) + np.log(df / 2)
    emean, evar = e.mean(), e.var(ddof=1) - special.polygamma(1, df / 2)
    if evar <= 0:
        return np.full_like(s2, np.exp(emean)), np.inf
    d0 = 2 * optimize.brentq(lambda x: special.polygamma(1, x) - evar, 1e-8, 1e8)
    s02 = np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2))
    post = (d0 * s02 + df * s2) / (d0 + df)
    return post, d0


def main():
    expr, ann = load()
    aorta = ann[ann.site == "aorta"].sort_values("patient")
    lima = ann[ann.site == "LIMA"].sort_values("patient")
    assert list(aorta.patient) == list(lima.patient)
    A, L = expr[aorta.index], expr[lima.index]
    A.columns = L.columns = aorta.patient.values

    # keep genes expressed above the lowest-quartile level in either site
    thr = np.percentile(expr.values, 40)
    keep = (A.mean(1) > thr) | (L.mean(1) > thr)
    A, L = A[keep], L[keep]
    D = A - L                                  # per-patient log2 fold change
    n = D.shape[1]
    s2 = D.var(axis=1, ddof=1).values
    post, d0 = squeeze_var(s2, n - 1)
    t_mod = D.mean(1).values / np.sqrt(post / n)
    df_tot = (n - 1) + (d0 if np.isfinite(d0) else 1e6)
    p = 2 * stats.t.sf(np.abs(t_mod), df_tot)
    res = pd.DataFrame({
        "log2FC_aorta_vs_LIMA": D.mean(1).values,
        "patients_up": (D > 0).sum(1).values,
        "mod_t": t_mod, "p": p,
        "mean_aorta": A.mean(1).values, "mean_LIMA": L.mean(1).values,
    }, index=D.index)
    res["fdr"] = multipletests(res.p, method="fdr_bh")[1]
    res = res.sort_values("p")
    res.to_csv(OUT / "genome_wide_paired.csv")

    # gene-set scores: z-score each gene across all 10 samples, average per sample
    allx = pd.concat([A, L], axis=1)
    rows, per_patient = [], {}
    for name, genes in GENE_SETS.items():
        g = [x for x in genes if x in allx.index]
        z = allx.loc[g].sub(allx.loc[g].mean(axis=1), axis=0).div(allx.loc[g].std(axis=1, ddof=1) + 1e-9, axis=0)
        score = z.mean(axis=0)
        sa = score.iloc[:n].values; sl = score.iloc[n:].values
        diff = sa - sl
        per_patient[name] = pd.Series(diff, index=A.columns)
        rows.append({"gene_set": name, "genes_found": len(g), "genes": ",".join(g),
                     "mean_score_diff": diff.mean(), "patients_higher_in_aorta": int((diff > 0).sum()),
                     "paired_t_p": stats.ttest_rel(sa, sl).pvalue})
    gs = pd.DataFrame(rows)
    gs["fdr"] = multipletests(gs.paired_t_p, method="fdr_bh")[1]
    gs.to_csv(OUT / "gene_set_scores.csv", index=False)
    pd.DataFrame(per_patient).to_csv(OUT / "gene_set_diff_by_patient.csv")

    # per-gene table for all marker genes
    marker = [(n_, g) for n_, gl in GENE_SETS.items() for g in gl if g in res.index]
    mk = pd.DataFrame([{"gene_set": a, "gene": g, **res.loc[g].to_dict()} for a, g in marker])
    mk.to_csv(OUT / "marker_genes.csv", index=False)
    D.loc[[g for _, g in marker]].to_csv(OUT / "marker_log2FC_by_patient.csv")

    summary = {
        "patients": n, "genes_tested": int(len(res)), "prior_df_d0": float(d0),
        "fdr05": int((res.fdr < 0.05).sum()), "fdr10": int((res.fdr < 0.10).sum()),
        "fdr05_up": int(((res.fdr < 0.05) & (res.log2FC_aorta_vs_LIMA > 0)).sum()),
        "fdr05_down": int(((res.fdr < 0.05) & (res.log2FC_aorta_vs_LIMA < 0)).sum()),
        "up_1.5x_all5": int(((res.log2FC_aorta_vs_LIMA > np.log2(1.5)) & (res.patients_up == 5)).sum()),
        "down_1.5x_all5": int(((res.log2FC_aorta_vs_LIMA < -np.log2(1.5)) & (res.patients_up == 0)).sum()),
    }
    pd.Series(summary).to_json(OUT / "summary.json", indent=2)
    print(summary)
    print(gs.round(4).to_string())
    print(res.head(30).round(4).to_string())


if __name__ == "__main__":
    main()
