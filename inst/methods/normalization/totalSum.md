# Total-sum normalization ("totalSum", normalization)

## In one sentence

Divides each sample on the linear scale by its total intensity sum relative to the median sample sum.

## When to use it, and when not

Use only as a constant-sum baseline on linear data; rarely optimal because a few abundant peaks dominate the sum (Low et al. 2024). Never run on log-transformed data.

## How it works

Constant-sum normalization (Craig et al. 2006): computes `s_j = sum_i(X_ij)` on linear intensities over the features observed in every active non-blank, non-dilution sample (after any `featureSubset`), `f_j = s_j / median(s_fitOn)`, and `X'_ij = X_ij / f_j`. The number of features summed is recorded in the provenance; the run stops when no feature is complete.

## Assumptions

- **Core assumption:** Total ion signal is constant across samples (baseline).
- **Missing values:** only features observed in every active non-blank, non-dilution sample enter the sum, and the run stops (`mastro_error_requirement`) when there is none. Filter sparse features or samples first, or name complete features with `featureSubset`.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "totalSum")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `positiveValues`
- **Minimum active size:** 10 feature(s) per ion mode, 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run on a `"linear"` layer (after any drift/batch adjustment) before `transformValues()`, `imputeMissing()`, and `scaleFeatures()`; log-transformed layers are refused (`mastro_error_order`).

## Internal standards

`sameFactors`: per-sample dilution factors (or log shifts) learned from the analytes are applied unchanged to `altExp(x, "internal_standards")` within each matching ion mode.

## Evidence

- **Grade:** `B` (last reviewed `2026-09-25`)
- **Summary:** Constant-sum baseline computed over features observed in every active non-blank, non-dilution sample; Low et al. (2024) evaluated sum normalization alongside five other sample normalizers and showed sensitivity to unbalanced regulation and large abundant-peak changes.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with total-sum normalization (normalization = "totalSum", same per-sample factors applied to internal standards; doi:10.1021/ac0519312), using `normalizeSamples(..., method = "totalSum")` in MastroLab.

## References

- Primary citation: Craig A et al. (2006). Scaling and Normalization Effects in NMR Spectroscopic Metabonomic Data Sets. *Analytical Chemistry* 78(7):2262-2267. [doi:10.1021/ac0519312](https://doi.org/10.1021/ac0519312)
- Low B et al. (2024). Closing the Knowledge Gap of Post-Acquisition Sample Normalization in Untargeted Metabolomics. *ACS Measurement Science Au* 4(6):702-711. [doi:10.1021/acsmeasuresciau.4c00047](https://doi.org/10.1021/acsmeasuresciau.4c00047)
