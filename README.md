# Why is the fat around some arteries inflamed?

[![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/iMaryam-omics/perivascular-fat-inflammation/blob/main/perivascular_fat.ipynb)

A small independent pilot on public data about **perivascular adipose tissue (PVAT)**: the fat that surrounds blood vessels and talks to the vessel wall "from the outside in".

Some arteries get atherosclerosis and others almost never do. The **proximal aorta** is atherosclerosis-prone. The **left internal mammary artery (LIMA)** is famously resistant, which is why surgeons use it for bypass grafts. This dataset has PVAT from **both sites in the same 5 patients** with coronary artery disease, so every patient is their own control.

**Question:** what makes the fat around an atherosclerosis-prone artery different from the fat around a resistant one?

![Main figure](figures/main_figure.png)

## Data

- [GSE152326](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE152326): PVAT from the proximal aorta and the LIMA, collected during coronary artery bypass surgery
- 5 patients × 2 sites = 10 samples, Affymetrix Human Gene 2.0 ST (Entrez-gene CDF, RMA, log2)
- Original study: "Perivascular adipose tissue inflammation in ischemic heart disease", *Arterioscler Thromb Vasc Biol* 2021;41(3):1239–1250

## Method

1. Map Entrez IDs to gene symbols (NCBI gene_info) and keep 18,769 expressed genes.
2. For each patient: **log2 fold change = aortic PVAT − LIMA PVAT**.
3. Genome-wide: moderated paired t-test (empirical-Bayes variance shrinkage, as in limma) with Benjamini–Hochberg FDR.
4. **Pre-specified marker-gene sets**, fixed before looking at the results: macrophages, T cells, B cells & lymphoid niches, neutrophils, chemokines & cytokines, thermogenic fat, adipocyte function, fibrosis/ECM, the endocannabinoid system, and short lists of validated let-7 and miR-21 targets. Each set gets a per-sample score (mean z-score), and the scores are compared between sites with a paired t-test and FDR.

## Results

**Fat around the atherosclerosis-prone aorta is inflamed, and it is inflamed in every patient.**

| Theme | Genes (fold change, aortic vs LIMA) | Patients with the same direction |
|---|---|---|
| Lymphoid chemokine | **CCL21 24×**, CCL19 2.1× | 5/5 |
| Antibody / plasma-cell transcripts | **IGKC 14×, IGLC2 13×, JCHAIN 10.5×** | 5/5 |
| Cytokines | IL6 3.2×, CCL2 4.4×, CCL8 2.4× | 5/5 |
| Endothelial activation | ICAM1 2.9×, VCAM1 2.3×, SELE 2.9× | 5/5 |
| NF-κB signalling | NFKBIA 2.8×, TNFAIP3 3.0× | 5/5 |
| Macrophages | CD68 3.3×, CD163 4.1×, SPP1 2.4× | 5/5 |
| Complement | C7 8.7× | 5/5 |

- Pre-specified gene sets: the **macrophage score (FDR 0.04)** and the **chemokine & cytokine score (FDR 0.06)** are higher in aortic PVAT. The T-cell, B-cell, neutrophil, thermogenic, endocannabinoid and microRNA-target sets show no clear difference.
- Genome-wide: 1,313 genes are at least 1.5× higher in aortic PVAT in all 5 patients. With only 5 patients, no single gene passes FDR < 0.05 (lowest FDR 0.09), so single-gene results are for hypothesis generation only.

**The most interesting signal** is the combination of **CCL21** (a chemokine that organises lymphoid tissue) with very high **immunoglobulin transcripts** (IGKC, IGLC2, JCHAIN). Together they suggest that antibody-producing B/plasma cells, and possibly organised lymphoid niches, sit in the fat around atherosclerosis-prone arteries. Classical B-cell surface markers (MS4A1, CD19) do not change clearly, so the signal is more likely to come from plasma cells than from naive B cells. This fits the idea of adventitial tertiary lymphoid structures in atherosclerosis.

Full tables: [`results/gene_set_scores.csv`](results/gene_set_scores.csv), [`results/marker_genes.csv`](results/marker_genes.csv), [`results/genome_wide_paired.csv`](results/genome_wide_paired.csv)

## Limitations

- **5 patients only.** Effects are consistent across all of them, but the study is small and nothing survives strict genome-wide FDR.
- **Site is not only disease.** The two fat depots also differ in anatomy and development: the aortic PVAT lies next to the epicardial fat, the LIMA PVAT is in the chest wall.
- **Bulk tissue.** Higher immune-gene expression can mean more immune cells, more active cells, or both. Cell-type deconvolution or single-cell data are needed to tell them apart.
- **Surgical handling.** Heat-shock genes (HSPA1A/B) are about 5× *lower* in aortic PVAT, which may reflect differences in sampling time during surgery.
- Validated microRNA-target lists are short and exploratory; microRNAs themselves are not measured on this array.

## Next steps

- **Single-cell / spatial data** of human PVAT to locate the CCL21⁺ cells and the antibody-producing cells.
- **Mouse models:** test whether perivascular B/plasma cells or CCL21 signalling change plaque development, and how this inflammation reaches distant organs such as the heart, brain and kidney.
- **Histology + image analysis:** automated quantification of immune-cell clusters in perivascular fat sections.

## Reproduce

```bash
pip install -r requirements.txt
python download_data.py      # ~7 MB from NCBI GEO
python analysis.py
python figures.py
```
