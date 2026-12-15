# PLS release candidate (1.0.1.9000)

- Restored NewCor's actual PLS estimator, not the independent PCA code on main.
- MultiFactor.R, ClusterNorm.R, BW.R and LocAvg.cpp are byte-identical to the archive. The main function differs only in its default MF=FALSE (historical benchmark calls already set this).
- Added package imports and a five-argument Rcpp interface. Existing benchmark scientific operations and seeds were preserved in the simulation copies.
- Added project-relative paths, output isolation, incomplete-replicate checks, corrected PBMC F1 calculation, and corrected replicate-level boxplots.
- Original files and result images are separate and unchanged. See reproducibility/changes.diff and original_sha256.tsv.
- Package installation, native LocAvg validation, smoke tests and saved-result plotting passed with R 4.6.0. Full experimental reruns remain unverified.
