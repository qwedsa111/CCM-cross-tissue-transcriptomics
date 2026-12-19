# Release Notes - v1.2.0 (V6 Reproducible Package)

## Summary of Updates
- Updated manuscript title to: Cross-tissue comparative transcriptomics identifies candidate liver-heart fibrotic axes and MSC-EV miRNAs relevant to cirrhotic cardiomyopathy.
- Removed placeholder files and added all 8 R/Python scripts, including `plot_Figure4_cardiac_remodeling.R`.
- Deduplicated canonical lineage markers (`Kdr` in Endothelial; `Krt18` in Cholangiocyte) in `scripts/initial_sc_analysis.py` to match Supplementary Table S2B.
- Added intermediate DEG tables for GSE183882, GSE277073, and GSE304630 (with exact nominal P values), multiMiR validated summaries, and `TableS4_Genomewide_Liver_Heart_Concordance.csv`.
- Replaced `figures/Figure_4.png` with an updated two-column 600 dpi figure.
- Added Python (`requirements.txt`) and R (`sessionInfo_R.txt`) environment records.
