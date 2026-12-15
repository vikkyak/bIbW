# Reproducibility materials

Run commands from the repository root. The archived scripts are historical evidence, not portable launchers. Use `scripts/` for the adapted candidates. `results_original/` and `figures_original/` are immutable archived outputs, not newly validated plots. `historical/` contains exact archived sources; `original_sha256.tsv` identifies every copied original. `changes.diff` records changes to the runnable code.

## Fast verification and plotting (no normalization rerun)

```sh
python3 reproducibility/scripts/verify_saved_results.py
Rscript reproducibility/scripts/plot_simulations.R
```

The six saved tables contain 50 rows and 30 metric columns each. Corrected boxplots use the raw 50 observations, not `summary()` values. The plotting script creates three separate multi-panel figures in `output/plots_from_saved_results`. Check layout and manuscript captions before replacing Figures 7–9. The original panels are retained for provenance.

## Re-run simulations (requires installed and smoke-tested package)

| Manuscript | Library size | RNA composition | Dropout |
|---|---|---|---|
| SIM-I | SimII-1.R | SimII-2.R | SimII-3.R |
| SIM-II | SimIII-1.R | SimIII-2.R | SimIII-3.R |

```sh
for script in SimII-1 SimII-2 SimII-3 SimIII-1 SimIII-2 SimIII-3; do
  Rscript "reproducibility/scripts/${script}.R" || exit 1
done
```

Outputs are separate from the saved results. The original 50-replicate loops, RNG seeds, generators, comparators, and metric code are retained. A nonfinite result table stops the adapted script. Original simulation filenames are preserved; extensions are `.csv` but delimiter is tab. The saved results do not prove equivalence of a fresh run. For library-size perturbations, references are separate simulated matrices at fixed depth; for composition/dropout the corresponding perturbed matrices serve as references.

## Real-data inputs

The original archive was supplied by the author. Data are not included in this public-code candidate to avoid unreviewed redistribution. Extract the required three exact inputs locally, using Python 3.11+:

```sh
python3 reproducibility/scripts/extract_inputs.py /absolute/path/to/NormWithPLS.zip
```

The extractor verifies byte lengths and SHA-256. `data/` is gitignored. An optional `--zeisel` flag extracts the original GSE60361-related files too, into an empty data directory. Public source pages: [PBMC33K](https://www.10xgenomics.com/datasets/33-k-pbm-cs-from-a-healthy-donor-1-standard-1-1-0), [GSE29087](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE29087), [GSE60361](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60361). The exact processed B-cell input and reference gene list require author-provided provenance and redistribution permission or a documented reconstruction; a GEO link alone does not recreate them.

```sh
Rscript reproducibility/scripts/GSE29087dataset_Rcode.R
Rscript reproducibility/scripts/PBMC33K_Rcode.R
```

The PBMC runnable copy defaults to the ACTIVE archived 25% balanced configuration, with seed 8213, not an asserted historical 10% or 30% run. New explicit configurations can be evaluated with `BIBW_PBMC_DE=0.10 BIBW_PBMC_N2=400 Rscript reproducibility/scripts/PBMC33K_Rcode.R` (or 0.30 and 1000). Such reruns are not proof of original figure provenance. The PBMC F1 correction counts TP, FP and FN using the original BH and nonzero absolute logFC filter; missing calls are treated as negatives, and forced endpoints and undefined disabled-comparator variables are removed. Recheck manuscript F1 panels after running. The original code is untouched. GSE29087 outputs ranked proportions and a PNG. GSE60361 plot assets are retained but the exact generator was not identified in the supplied archive; no fabricated script is supplied.

## Before public release

1. Compile and smoke-test; compare fresh runs against original archived tables and verify any differences. Inspect failed or nonfinite cases; do not suppress them.
2. Resolve PBMC exact figure configurations, regenerate F1 and simulation panels, and locate GSE60361 generation scripts. Document preprocessing, comparator versions, hardware, timing and random seeds. A corrected plotting script does not certify the original figures.
3. Check redistribution rights, deposit permitted exact input assets with checksums (or supply verified reconstruction), and record tested `sessionInfo()` / `renv.lock`.
4. Resolve the license discrepancy, and update the package version, README and manuscript link to the actual tested release. Do not cite a tag that does not exist.

## Validation boundary

Static archive extraction, byte comparison, and six numerical result-table checks are performed. Package compilation, native LocAvg validation, single-group and multiple-group smoke tests, and saved-result plotting passed on the author system. Full experimental reruns remain unverified. The original main function retains historical edge-case behavior, including optional scaling, invalid correlations and degenerate bandwidth handling. The public package should not be represented as production-tested yet.
