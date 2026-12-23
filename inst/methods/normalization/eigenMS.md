# EigenMS SVD residual normalization ("eigenMS", normalization)

## In one sentence

Removes residual SVD bias trends after fitting biological group effects on complete log data (`ProteoMM`).

## When to use it, and when not

Label-aware option on complete log layers when QCs and internal standards are unavailable (`ProteoMM` installed). Do not compare it head to head with label-free normalizers.

## How it works

Fits group linear effects with `ProteoMM::eig_norm1` and subtracts permutation-significant residual singular vectors with `ProteoMM::eig_norm2`, stamping `usesLabels = TRUE` (Karpievitch et al. 2009, 2014). Only samples with a group label are corrected: pooled QCs, blanks and other unlabeled samples are copied unchanged and named in a warning. The number of bias trends is chosen by permutation, so set `seed` for a reproducible result. It cannot be fitted on a subset of samples.

## Assumptions

- **Core assumption:** Major residual SVD trends after group ANOVA are technical.
- **Missing values:** requires a complete matrix (`allowsNA = FALSE`); filter to complete features (`filterFeatures()`) before `transformValues()`, or run `imputeMissing()` on the log layer first (which emits `mastro_warning_order` because imputation precedes normalization).
- **Biological group labels:** uses group labels (`usesLabels = TRUE`); excluded from rankings.

## What your data need

- **Step verb:** `normalizeSamples(x, method = "eigenMS")`
- **Accepted input scale:** `log`
- **Learns parameters from (`fitOn`):** `all` (active non-blank samples with non-missing `group` labels; unlabeled pooled QCs and blanks are excluded)
- **QC samples:** `none`: requires no pooled QCs (runs without them; unlabeled pooled QCs and blanks are excluded from fitting and copied unchanged)
- **Metadata requirements:** `groupLabels`
- **Minimum active size:** 15 feature(s) per ion mode, 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** `ProteoMM` (`Suggests`)

## Where it goes in a pipeline

Run after `transformValues()` on a complete `"log"` layer (either complete features or an imputed log layer, which emits `mastro_warning_order`), and before `scaleFeatures()`.

## Internal standards

`skip`: internal standards are not modified by this analyte-only step; their values are copied into the new layer unchanged.

## Evidence

- **Grade:** `C` (last reviewed `2026-11-21`)
- **Summary:** Wraps `ProteoMM::eig_norm1()` and `eig_norm2()` and stamps `usesLabels = TRUE`; evaluated on LC-MS serum metabolomics in Karpievitch et al. (2014) and on label-free proteomics in Välikangas et al. (2018).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `ProteoMM` is missing; install with `BiocManager::install("ProteoMM")`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with EigenMS SVD residual normalization (normalization = "eigenMS", internal standards left unchanged; doi:10.1371/journal.pone.0116221), using `normalizeSamples(..., method = "eigenMS")` in MastroLab.

## References

- Primary citation: Karpievitch YV et al. (2014). Metabolomics Data Normalization with EigenMS. *PLoS ONE* 9(12):e116221. [doi:10.1371/journal.pone.0116221](https://doi.org/10.1371/journal.pone.0116221)
- Karpievitch YV et al. (2009). Normalization of peak intensities in bottom-up MS-based proteomics using singular value decomposition. *Bioinformatics* 25(19):2573-2580. [doi:10.1093/bioinformatics/btp426](https://doi.org/10.1093/bioinformatics/btp426)
- Välikangas T, Suomi T & Elo LL (2018). A systematic evaluation of normalization methods in quantitative label-free proteomics. *Briefings in Bioinformatics* 19(1):1-11. [doi:10.1093/bib/bbw095](https://doi.org/10.1093/bib/bbw095)
