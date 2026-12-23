# Sample median normalization ("median", normalization)

## In one sentence

Scales each sample by its median intensity computed over nearly complete features (`>= 95%` detection across samples) so missingness cannot bias factors.

## When to use it, and when not

Use as a simple robust alternative to PQN when feature completeness is high. Avoid on heavily left-censored subsets without completeness filtering.

## How it works

Median normalization (Craig et al. 2006) restricted to features observed in `>= minDetection` (0.95) of the active non-blank, non-dilution samples, not only the reference samples. It computes sample medians `m_j`, rescales `f_j = m_j / median(m_fitOn)`, and divides `X` by `f_j` (subtracts the shift on a log layer). A sample whose median rests on fewer than 5 values is named in a warning.

## Assumptions

- **Core assumption:** Sample median over complete features tracks amount.
- **Missing values:** features observed in fewer than `minDetection` of the active non-blank, non-dilution samples are left out of the factor estimate; no imputation is needed.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "median")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `positiveValues`
- **Minimum active size:** 20 feature(s) per ion mode, 2 sample(s)
- **Log base of a log layer:** not needed; the log-scale form gives the same values in every base (only diagnostics need the base, and are skipped when `layers(x)$logBase` is `NA`)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run before `imputeMissing()` and `scaleFeatures()`. Accepts `"linear"` or `"log"` layers: the linear and zero-offset log forms agree when each median is taken over an odd count of values and differ slightly when an even count averages two middle values on the linear vs log scale (on `exampleData()`, up to 0.0122 log2 for `mdfc` with `reference = "pooledQC"`, 0.0167 for `median`, and 0.0067 for `pqn` with `reference = "pooledQC"`), or at low intensities when a nonzero log offset was used.

## Internal standards

`sameFactors`: per-sample dilution factors (or log shifts) learned from the analytes are applied unchanged to `altExp(x, "internal_standards")` within each matching ion mode.

## Evidence

- **Grade:** `B` (last reviewed `2026-09-25`)
- **Summary:** Scales each sample by its median intensity over features meeting `minDetection`, preventing sparse-feature censoring from biasing sample factors; Low et al. (2024) evaluated median normalization alongside five other sample normalizers under balanced and unbalanced regulation.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with sample median normalization (normalization = "median", same per-sample factors applied to internal standards; doi:10.1021/ac0519312), using `normalizeSamples(..., method = "median")` in MastroLab.

## References

- Primary citation: Craig A et al. (2006). Scaling and Normalization Effects in NMR Spectroscopic Metabonomic Data Sets. *Analytical Chemistry* 78(7):2262-2267. [doi:10.1021/ac0519312](https://doi.org/10.1021/ac0519312)
- Low B et al. (2024). Closing the Knowledge Gap of Post-Acquisition Sample Normalization in Untargeted Metabolomics. *ACS Measurement Science Au* 4(6):702-711. [doi:10.1021/acsmeasuresciau.4c00047](https://doi.org/10.1021/acsmeasuresciau.4c00047)
