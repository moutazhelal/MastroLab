# Probabilistic quotient normalization ("pqn", normalization)

## In one sentence

Divides each sample by the median quotient of its feature intensities relative to a reference spectrum (Dieterle et al. 2006), checked by the symmetry factor.

## When to use it, and when not

Default normalizer for biofluids, plasma, serum, urine and extracts when `>= 20` active features per ion mode are measured and most features are not unidirectionally regulated. Needs neither pooled QCs nor a control group: the default `reference = "all"` builds the reference spectrum from all active samples except blanks and dilution QCs (or pass `reference = "pooledQC"` or `"study"`). If the sampling-aware symmetry-factor diagnostic warns, do not switch methods on that warning alone; inspect with `assessNormalization()` and `plotSymmetry()`, and use `measuredFactor` when physiological dilution is measured. In `assessRobustness()`, a disagreement between `"pqn"` and `"mdfc"` can reveal an unbalanced change; their agreement does not confirm a balanced one, because both methods rest on the assumption that most features are unchanged.

## How it works

Separately per ion mode, computes the reference spectrum `r_i = median(X[i, fitOn])` (excluding `processBlank`, `solventBlank`, and `dilutionQC` samples under the default `reference = "all"`). From per-feature quotients `q_ij = X_ij / r_i`, it takes sample dilution factor `f_j = median_i(q_ij)` and sets `X'_ij = X_ij / f_j` (subtraction on log scale). Requires at least 20 active features per ion mode (including inside `featureSubset`). The per-sample usable quotient counts are recorded in `provenance(x)` (`quotientSupport`), printed when `verbose = TRUE`, and any sample with fewer than 5 valid quotients is named in a warning.

## Assumptions

- **Core assumption:** Most features (>50%) are not unidirectionally regulated.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `normalizeSamples(x, method = "pqn")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `optional`: runs without pooled QCs by default (`reference = "all"`), or uses pooled QCs when `reference = "pooledQC"` is passed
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

- **Grade:** `A` (last reviewed `2026-09-25`)
- **Summary:** In Di Guida et al. (2016), PQN and total-sum normalization showed minimal univariate difference (81 vs 80 of 96 modified features detected at 0% false positives without imputation, transformation, or scaling), with PQN recommended over total-sum when a few abundant features change strongly; Tseng et al. (2025) identified PQN and LOESS-QC as top methods for QC feature consistency in metabolomics and lipidomics. MastroLab applies PQN separately per ion mode (the normalization-before-merging workflow examined on urinary FT-ICR-MS data in Brix et al. 2024).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the normalization stage with probabilistic quotient normalization (normalization = "pqn", same per-sample factors applied to internal standards; doi:10.1021/ac051632c), using `normalizeSamples(..., method = "pqn")` in MastroLab.

## References

- Primary citation: Dieterle F et al. (2006). Probabilistic Quotient Normalization as Robust Method to Account for Dilution of Complex Biological Mixtures. Application in 1H NMR Metabonomics. *Analytical Chemistry* 78(13):4281-4290. [doi:10.1021/ac051632c](https://doi.org/10.1021/ac051632c)
- Brix F et al. (2024). Evaluating the Effect of Data Merging and Postacquisition Normalization on Statistical Analysis of Untargeted High-Resolution Mass Spectrometry Based Urinary Metabolomics Data. *Analytical Chemistry* 96(1):33-40. [doi:10.1021/acs.analchem.3c01380](https://doi.org/10.1021/acs.analchem.3c01380)
- Tseng CY et al. (2025). Evaluation of normalization strategies for mass spectrometry-based multi-omics datasets. *Metabolomics* 21(4):98. [doi:10.1007/s11306-025-02297-1](https://doi.org/10.1007/s11306-025-02297-1)
- Di Guida R et al. (2016). Non-targeted UHPLC-MS metabolomic data processing methods: a comparative investigation of normalisation, missing value imputation, transformation and scaling. *Metabolomics* 12(5):93. [doi:10.1007/s11306-016-1030-9](https://doi.org/10.1007/s11306-016-1030-9)
