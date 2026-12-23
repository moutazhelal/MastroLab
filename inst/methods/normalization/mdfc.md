# Maximal density fold change normalization ("mdfc", normalization)

## In one sentence

Estimates each sample's dilution factor from the kernel-density peak (mode) of log2 fold changes relative to the reference spectrum.

## When to use it, and when not

Consider when independent evidence (such as `plotSymmetry()`, biological design, or comparison with a measured dilution factor) indicates unbalanced up- or down-regulation and the mode of the log2 quotients is still formed by unchanged features. A fixed share of unchanged features does not guarantee this (for example, 40% unchanged features alongside 60% shifted together still biases the mode toward the shifted group); do not switch to `mdfc` on a symmetry-factor warning alone. Like PQN, MDFC needs neither pooled QCs nor a control group (the default `reference = "all"` uses all active samples except blanks and dilution QCs). On balanced cohorts with modest fold changes, `pqn` is a simpler default; fixed-bandwidth mode estimation can be noisier when few features are measured or fold-change distributions are broad.

## How it works

Computes `z_ij = log2(X_ij / r_i)` against reference `r_i`, built over all active samples except blanks and dilution QCs by default. Assumes the density mode of `z_j` is formed by unchanged features, requires at least 20 active features per ion mode, finds the modal log2 fold change via `stats::density(z_j, bw = 0.30)` (fixed bandwidth, not label-tuned), records per-sample usable quotient counts (`quotientSupport`, printed when `verbose = TRUE`), and divides by `2^mode_j` (Yu & Huan 2022; Low et al. 2024).

## Assumptions

- **Core assumption:** The mode of log2 quotients is formed by unchanged features.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "mdfc")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `optional`: runs without pooled QCs by default (`reference = "all"`), or uses pooled QCs when `reference = "pooledQC"` is passed
- **Metadata requirements:** `positiveValues`
- **Minimum active size:** 20 feature(s) per ion mode, 2 sample(s)
- **Log base of a log layer:** must be recorded (`layers(x)$logBase`); the log-scale form's values depend on it
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run before `imputeMissing()` and `scaleFeatures()`. Accepts `"linear"` or `"log"` layers: the linear and zero-offset log forms agree when each median is taken over an odd count of values and differ slightly when an even count averages two middle values on the linear vs log scale (on `exampleData()`, up to 0.0122 log2 for `mdfc` with `reference = "pooledQC"`, 0.0167 for `median`, and 0.0067 for `pqn` with `reference = "pooledQC"`), or at low intensities when a nonzero log offset was used.

## Internal standards

`sameFactors`: per-sample dilution factors (or log shifts) learned from the analytes are applied unchanged to `altExp(x, "internal_standards")` within each matching ion mode.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Estimates per-sample dilution from the mode of log2 quotients (`bw = 0.30`); Low et al. (2024) evaluated MDFC alongside five other sample normalizers under balanced and unbalanced regulation.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with maximal density fold change normalization (normalization = "mdfc", same per-sample factors applied to internal standards; doi:10.1093/bioinformatics/btac355), using `normalizeSamples(..., method = "mdfc")` in MastroLab.

## References

- Primary citation: Yu H & Huan T (2022). MAFFIN: metabolomics sample normalization using maximal density fold change with high-quality metabolic features and corrected signal intensities. *Bioinformatics* 38(13):3429-3437. [doi:10.1093/bioinformatics/btac355](https://doi.org/10.1093/bioinformatics/btac355)
- Low B et al. (2024). Closing the Knowledge Gap of Post-Acquisition Sample Normalization in Untargeted Metabolomics. *ACS Measurement Science Au* 4(6):702-711. [doi:10.1021/acsmeasuresciau.4c00047](https://doi.org/10.1021/acsmeasuresciau.4c00047)
