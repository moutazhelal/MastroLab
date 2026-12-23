# MS total useful signal normalization ("mstus", normalization)

## In one sentence

Normalizes linear sample intensities by the sum of consistently detected ('useful') features (`>= 90%` detection across samples).

## When to use it, and when not

Use on linear urinary or GC-MS profiles (covering TUPA/TDPA) where erratic xenobiotic peaks would distort `totalSum`. Never run on log data.

## How it works

Selects features detected in `>= minDetection` (0.90) of the active non-blank, non-dilution samples, sums their linear intensities per sample, and divides by relative sum factors (Warrack et al. 2009).

## Assumptions

- **Core assumption:** Sum of consistently detected features tracks amount.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "mstus")`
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
- **Summary:** Sums linear intensities per sample over features detected in at least `minDetection` (default `0.90`) of samples; Nam et al. (2020) evaluated a useful-peak-area MSTUS variant (TUPA) on 54 urine GC×GC-TOFMS profiles.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with MS total useful signal normalization (normalization = "mstus", same per-sample factors applied to internal standards; doi:10.1016/j.jchromb.2009.01.007), using `normalizeSamples(..., method = "mstus")` in MastroLab.

## References

- Primary citation: Warrack BM et al. (2009). Normalization strategies for metabonomic analysis of urine samples. *Journal of Chromatography B* 877(5-6):547-552. [doi:10.1016/j.jchromb.2009.01.007](https://doi.org/10.1016/j.jchromb.2009.01.007)
- Nam SL et al. (2020). Towards Standardization of Data Normalization Strategies to Improve Urinary Metabolomics Studies by GC×GC-TOFMS. *Metabolites* 10(9):376. [doi:10.3390/metabo10090376](https://doi.org/10.3390/metabo10090376)
