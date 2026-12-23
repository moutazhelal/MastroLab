# Centered log-ratio (CLR) ("clr", transformation)

## In one sentence

Replaces zeros multiplicatively and transforms each sample to log2 ratios relative to its per-mode geometric mean.

## When to use it, and when not

Use only for compositional data workflows. Avoid in standard biomarker discovery when unbalanced changes shift the geometric mean.

## How it works

Replaces zeros multiplicatively (rescaling positive entries to preserve sample closure via `0.65 * LOD`, or via `zCompositions::cmultRepl`), refuses strictly negative inputs, computes `log2(X)`, and subtracts each sample's mean log2 intensity (recording the layer as both normalized and transformed), applying the same per-sample shift to internal standards. With missing values, each sample's geometric mean is taken over its observed features only, which is biased when samples miss different features: a warning says so.

## Assumptions

- **Core assumption:** Compositional data; geometric mean stable across samples; differences are relative to sample geometric mean, not raw logFC.
- **Missing values:** accepted, but each sample is then centered on its observed features only, which is biased when samples miss different features (`mastro_warning_assumption`). Impute or filter first.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "clr")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 10 feature(s) per ion mode, 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none for the default (`zeroMethod = "multiplicative"`); `zCompositions` (`Suggests`) when `zeroMethod = "cmultRepl"`

## Where it goes in a pipeline

Run once on an untransformed `"linear"` layer (preferably after drift correction and feature filtering or linear-scale imputation, in place of separate `normalizeSamples()`) and before `scaleFeatures()`. Records both `normalized` and `transformed` in `layers(x)`; combining with a separate sample normalization emits `mastro_warning_order`, `"halfMin"` imputation is refused on CLR values (`mastro_error_requirement`), and transforming twice is refused (`mastro_error_order`).

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Compositional log-ratio transform relative to each sample's geometric mean (discussed in Greenacre et al. 2021); unbalanced feature changes shift the geometric mean and can affect differential tests.

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `zCompositions` is missing when `zeroMethod = "cmultRepl"`; install with `BiocManager::install("zCompositions")` or use the default `zeroMethod = "multiplicative"`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with centered log-ratio (CLR, transformation = "clr", same method applied to internal standards; doi:10.3389/fmicb.2021.727398), using `transformValues(..., method = "clr")` in MastroLab.

## References

- Primary citation: Greenacre M, Martínez-Álvaro M & Blasco A (2021). Compositional Data Analysis of Microbiome and Any-Omics Datasets: A Validation of the Additive Logratio Transformation. *Frontiers in Microbiology* 12:727398. [doi:10.3389/fmicb.2021.727398](https://doi.org/10.3389/fmicb.2021.727398)
