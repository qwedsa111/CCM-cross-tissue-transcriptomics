# Cross-tissue comparative transcriptomics identifies candidate liver-heart fibrotic axes and MSC-EV miRNAs relevant to cirrhotic cardiomyopathy

Reproducible analysis scripts, software environment records, intermediate summary tables, and publication figures for the V6 manuscript.

## Authors
- Tiantian Chen
- Huimin Yi (Co-Corresponding Author)
- Xin Sui (Corresponding Author)

## Public Datasets (NCBI GEO)
GSE183882, GSE166178, GSE136103, GSE277073, GSE304630, GSE296110, GSE229889, GSE305310 (GSM9168570).

## Repository Structure
- `scripts/`: 8 R and Python analysis and plotting scripts (marker lists deduplicated in `initial_sc_analysis.py`; includes `plot_Figure4_cardiac_remodeling.R`).
- `env/`: Software version records (`requirements.txt`, `sessionInfo_R.txt`).
- `results/`: Intermediate DEG tables (GSE183882, GSE277073, GSE304630), multiMiR validated summaries, and `TableS4_Genomewide_Liver_Heart_Concordance.csv`.
- `figures/`: Main Figures 1-5 (including two-column 600 dpi `Figure_4.png`).

## Archive
Zenodo DOI: https://doi.org/10.5281/zenodo.24913350
