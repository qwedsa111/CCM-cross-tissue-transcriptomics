# Cross-tissue Transcriptomic Integration in Cirrhotic Cardiomyopathy (CCM)

This repository contains the analysis scripts, software environment records, and intermediate summary tables supporting the manuscript:

**"Cross-tissue transcriptomic integration identifies liver–heart fibrotic programs and candidate MSC-EV miRNAs in cirrhotic cardiomyopathy"** (Version 4.0)

## 1. Public Datasets (NCBI GEO)

All original transcriptomic datasets analyzed in this study are publicly available from the NCBI Gene Expression Omnibus (GEO). Raw sequencing matrices are not redistributed here; download the deposited files from GEO and place them under `./data/` (or `./data/GSE166178/` for the 10x single-cell matrices).

| Tier | GEO Accession | Species / Tissue | Expected GEO Input File(s) | Corresponding Script |
| :--- | :--- | :--- | :--- | :--- |
| Tier B | GSE183882 | Mouse liver (BDL days 7 and 28 vs. sham) | `GSE183882_normalized_counts_mouse_deseq2.txt.gz` | `scripts/01_GSE183882_BDL_bulk_limma.R` |
| Tier B | GSE166178 | Mouse liver non-parenchymal cells (BDL vs. control) | 6 raw 10x matrices (`GSM5065204_CON1`–`GSM5065215_BDL3`) + per-cell QC table (`GSE166178_all_samples_QC.csv`; 300–4,000 genes, <20% MT) | `scripts/initial_sc_analysis.py`, `scripts/macrophage_subcluster.py`, `scripts/run_pydeseq2.py` |
| Tier B | GSE136103 | Human cirrhotic vs. healthy liver (sorted fractions) | Donor-level lineage-restricted pseudobulk count matrices (CD45+ MPs; CD45− endothelia and mesenchyme) | `scripts/run_edgeR_pseudobulk_v0.3.R` |
| Tier A | GSE277073 | Mouse cardiac fibroblasts (CCl4 vs. control) | `GSE277073_All_samples_fpkm.csv.gz` | `scripts/public_cross_tissue_analysis_v1.py` |
| Tier A | GSE304630 | Mouse whole heart (MASLD-HFpEF & regression) | `GSE304630_All_HTSeq_Counts.txt.gz` | `scripts/public_cross_tissue_analysis_v1.py` |
| Tier C | GSE296110 | Human bone marrow & Wharton's jelly MSC / MSC-EV | `GSE296110_Count_matrix.xlsx` (sheet `1.RawCounts`) | `scripts/public_cross_tissue_analysis_v1.py` |
| Tier C | GSE229889 | Rat MSC-EV | `GSE229889_differential_expression.txt.gz` | `scripts/public_cross_tissue_analysis_v1.py` |
| Tier C | GSE305310 (GSM9168570) | Human placental MSC-EV | `GSM9168570_featureCounts.txt.gz` | `scripts/public_cross_tissue_analysis_v1.py` |

## 2. Software Environment

- **R (mouse bulk RNA-seq, GSE183882):** R v4.5.0 (`limma` v3.62.2)
- **R (human donor-level pseudobulk, GSE136103):** R v4.5.2 (`edgeR` v4.8.2, `limma` v3.66.0); full session output archived in `env/sessionInfo_R.txt`
- **Python (scRNA-seq, direct cardiac bulk, and MSC-EV analyses):** Python v3.12.16 (`pandas` v3.1.2, `NumPy` v2.5.5, `SciPy` v1.18.1, `matplotlib` v3.11.2, `seaborn` v0.13.2, `PyDESeq2` v0.7.0, `scikit-learn` v1.9.1, `umap-learn` v0.6.0, `python-igraph` / `igraph` v1.0.0, `leidenalg` v0.12.0); full dependency list archived in `env/requirements.txt`

## 3. Execution Order and Reproducibility

1. `scripts/01_GSE183882_BDL_bulk_limma.R` — Mouse BDL liver bulk `limma-trend` (`robust = TRUE`) analysis (reproduces Table 2).
2. `scripts/initial_sc_analysis.py` — Broad lineage annotation (`TruncatedSVD`, `UMAP`, cosine kNN, `Leiden` resolution = 0.6) and animal-level raw-count pseudobulk aggregation (reproduces Supplementary Table S1 & S2B).
3. `scripts/run_pydeseq2.py` — Animal-level `PyDESeq2` differential expression across macrophage, endothelial, and mesenchymal compartments (`refit_cooks = True`, cumulative count ≥ 10; reproduces Table 3).
4. `scripts/macrophage_subcluster.py` — Exploratory macrophage subclustering (`TruncatedSVD` 30 components, *k*-means *k* = 12, `UMAP`) and state-level marker expression (reproduces Figure 2).
5. `scripts/run_edgeR_pseudobulk_v0.3.R` — Donor-aware human cirrhotic liver `edgeR` quasi-likelihood modeling (`filterByExpr`, TMM normalization, `estimateDisp(robust = TRUE)`, `glmQLFit(robust = TRUE)`, `glmQLFTest`; reproduces Figure 3 and Table 4 human entries).
6. `scripts/public_cross_tissue_analysis_v1.py` — Direct cardiac module/gene Welch *t*-tests and MSC-EV miRNA cargo enrichment ranking (reproduces Figures 4–5 and Tables 4–5).

### Fixed Random Seeds
- `scripts/initial_sc_analysis.py`: `TruncatedSVD(random_state=1)`, `UMAP(random_state=1, n_jobs=1)`, and `leidenalg.find_partition(..., seed=1)`.
- `scripts/macrophage_subcluster.py`: `TruncatedSVD(random_state=2)`, `KMeans(n_clusters=12, n_init=10, random_state=2)`, and `UMAP(random_state=2, n_jobs=1)`.

Intermediate summary tables supporting all manuscript tables (Tables 1–5 and Supplementary Tables S1–S2B) are archived in `results/`.

## 4. License and Archival DOI

This repository is released under the MIT License (see `LICENSE`). A permanent archival snapshot is deposited on Zenodo (DOI: `10.5281/zenodo.24913350`, https://doi.org/10.5281/zenodo.24913350).
