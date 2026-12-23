# QC-RLSC LOESS signal-drift correction ("loess", drift)

## In one sentence

Fits a within-batch local polynomial curve (QC-RLSC) through pooled QC injections to remove smooth non-linear drift in analytical signal.

## When to use it, and when not

Use when pooled QCs (`>= 8` per batch ideal) bracket study injections and show smooth non-linear sensitivity drift. It runs with 3 or more QCs per batch. The default local quadratic (`degree = 2`) needs at least 6 QC values in a batch; with 3 to 5 the fit is a local line. A feature with fewer than 3 QC values in a batch has no trend removed there, and every fallback is counted in one warning. Avoid unbracketed runs.

## How it works

Within each batch, fits `stats::loess(log2(y) ~ injectionOrder, span = span, degree = degree)` on `fitOn` QCs, clamps study injection orders outside `[min(QC), max(QC)]` to boundary QCs to prevent edge blow-up, and removes the curve minus the median of the fitted QC values. Where a position is equidistant from its neighboring QCs, `stats::loess` gives the farthest of them weight zero, and the local fit can break down. The span is therefore widened just enough that enough QCs keep a positive weight for the polynomial. A fit that `stats::loess` reports as numerically unstable removes no trend. Widened and unstable fits are both counted in the fallback warning, and the log records the spans and degrees used (`spanUsed`, `degreeUsed`) next to the requested ones. The fit also bounds its noise gain. The fitted value at an injection is a weighted sum of the QC values, and the sum of the squared weights is the variance of the fit in units of the variance of one QC measurement. This gain exceeds 1 where the local polynomial rests on barely more QCs than it has coefficients, and it grows far above 1 where the QCs with a positive weight all lie on one side of a sample (several QCs at the start of a run and the next one much later). The fit keeps it at or below `maxNoiseGain` (default 1) at every corrected injection, first by using a local line and then by widening the span, which moves the fit toward a straight line through the QCs of the batch. The warning counts these fits, and `noiseGainUsed` records the range.

## Assumptions

- **Core assumption:** Smooth within-batch drift tracked by bracketing pooled QCs.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `correctDrift(x, method = "loess")`
- **Accepted input scale:** `either`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `required`: pooled QCs, or repeated reference injections supplied via `qcSamples`
- **Metadata requirements:** `injectionOrder`, `pooledQCPerBatch`, `positiveValues`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Pooled QCs checked before the run:** at least `3` in every batch
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 4 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run early on `raw` (or normalized/log data when a log-scale form is supported), before `imputeMissing()` and `scaleFeatures()`.

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `A` (last reviewed `2026-11-21`)
- **Summary:** MastroLab's base-R local-polynomial QC-RLSC drift smoother (Dunn et al. 2011); requires no optional package dependencies. Salanon et al. (2026) evaluated LOESS alongside ComBat on a large-scale serum metabolomics dataset.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: resolved fitting samples include study samples from two or more groups (curve fitting on study samples across groups is refused), or a numerical assumption check failed.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the drift stage with QC-RLSC LOESS signal-drift correction (drift = "loess", same method applied to internal standards; doi:10.1038/nprot.2011.335), using `correctDrift(..., method = "loess")` in MastroLab.

## References

- Primary citation: Dunn WB et al. (2011). Procedures for large-scale metabolic profiling of serum and plasma using gas chromatography and liquid chromatography coupled to mass spectrometry. *Nature Protocols* 6(7):1060-1083. [doi:10.1038/nprot.2011.335](https://doi.org/10.1038/nprot.2011.335)
- Salanon E et al. (2026). Integrated workflow for univariate and multivariate evaluation of batch correction reliability. *Metabolomics* 22(4):131. [doi:10.1007/s11306-026-02453-1](https://doi.org/10.1007/s11306-026-02453-1)
