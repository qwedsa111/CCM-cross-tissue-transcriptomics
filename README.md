# Cross-Tissue Comparative Transcriptomics in Cirrhotic Cardiomyopathy

This repository contains the analysis scripts, software environment records, intermediate summary tables, and figures supporting the manuscript:

**"Cross-tissue comparative transcriptomics identifies candidate liver–heart fibrotic axes and MSC-EV miRNAs in cirrhotic cardiomyopathy"**

## 1. Study Design and Evidence Architecture

Public transcriptomic datasets from NCBI GEO are organized into three comparative evidence tiers rather than combined in a single cross-species statistical model:

- **Tier B (Hepatic source programs):**
  - `GSE183882`: Mouse bile duct ligation (BDL) liver bulk RNA-seq (days 7 and 28 vs. sham, *n* = 4/group; `limma-trend`).
  - `GSE166178`: Mouse BDL liver non-parenchymal cell scRNA-seq (*n* = 3/group; animal-level `PyDESeq2` pseudobulk).
  - `GSE136103`: Human healthy vs. cirrhotic liver scRNA-seq sorted fractions (donor-level `edgeR` quasi-likelihood models).
- **Tier A (Exploratory direct cardiac comparators — nominal evidence only, *n* = 3/group):**
  - `GSE277073`: Mouse $\text{CCl}_4$-associated cardiac fibroblast bulk RNA-seq.
  - `GSE304630`: Mouse MASLD-HFpEF progression and regression whole-heart bulk RNA-seq.
- **Tier C (MSC-EV miRNA cargo prioritization):**
  - `GSE296110`: Human bone marrow and Wharton's jelly MSC and MSC-EV small-RNA-seq (*n* = 2 libraries/condition).
  - `GSE229889`: Rat MSC-EV small-RNA-seq reference.
  - `GSE305310` (`GSM9168570`): Human placental MSC-EV small-RNA-seq reference.

## 2. Repository Layout

- `scripts/`: Analysis scripts for BDL bulk RNA-seq (`01_GSE183882_BDL_bulk_limma.R`), donor-aware human pseudobulk (`run_edgeR_pseudobulk_v0.3.R`), cross-tissue module/cargo analyses (`public_cross_tissue_analysis_v1.py`), single-cell lineage annotation (`initial_sc_analysis.py`), and macrophage subclustering (`macrophage_subcluster.py`).
- `env/`: R session information (`sessionInfo_R.txt`) and Python environment specification (`requirements.txt` for conda environment `ccm_env`).
- `results/`: Intermediate statistical tables and summary outputs.
- `figures/`: Manuscript figures (`Figure_1.png` to `Figure_5.png`).
- `CITATION.cff`: Citation metadata for the archived repository release.

## 3. Software Environments

- **R:** v4.5.0 (`limma` v3.62.2 for `GSE183882`) and v4.5.2 (`edgeR` v4.8.2, `limma` v3.66.0 for `GSE136103`).
- **Python:** v3.12.16 (conda environment `ccm_env`) with `pandas` v2.2.3, `NumPy` v2.3.5, `SciPy` v1.17.0, `matplotlib` v3.10.8, `seaborn` v0.13.2, `PyDESeq2` v0.7.0, `scikit-learn` v1.9.1, `umap-learn` v0.6.0, `python-igraph` v1.0.0, and `leidenalg` v0.12.0.

## 4. Archive and Citation

- **GitHub:** https://github.com/qwedsa111/CCM-cross-tissue-transcriptomics
- **Zenodo Archive:** https://doi.org/10.5281/zenodo.24913350 (`10.5281/zenodo.24913350`)