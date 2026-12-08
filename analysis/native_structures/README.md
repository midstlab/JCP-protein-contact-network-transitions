# Native structures

This folder exports the 1,525-chain table used for native protein network analyses. It reads saved 7 Å and 12 Å network tables plus final 12 Å residual/CV exports, and does not recompute networks or refit models.

Input: `protein_network_7A.csv`, `protein_network_12A.csv`, `figure2_12A_constitutive_residuals.csv`, and `figure2_12A_constitutive_cv_local_calibration.csv` in the original workspace.

Supports: Main Figures 1–2 and the 12 Å supplementary analysis. The primary cutoff is 7 Å; 12 Å is the coarse-grained supplementary/constitutive analysis.

Requirements: Python 3 and pandas. Run `python export_clean_dataset.py` from the original workspace.
