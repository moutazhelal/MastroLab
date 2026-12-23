# Additive log-ratio (ALR) ("alr", transformation)

## In one sentence

Transforms positive linear intensities into log2 ratios against an invariant internal standard or reference feature (additive log-ratio).

## When to use it, and when not

Use when a single internal standard or reference peak provides an exact compositional denominator across samples.

## How it works

Replaces zeros multiplicatively if present (refusing strictly negative inputs), takes `log2`, and subtracts the `log2` profile of `referenceIS` (default first same-mode internal standard) or `referenceFeature`, recording the layer as both normalized and transformed.

## Assumptions

- **Core assumption:** Chosen reference feature or standard is invariant; differences are log-ratios to the reference, not raw logFC.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "alr")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `all`
- **QC samples:** `none`: requires no pooled QCs (runs without them; when pooled QCs are present, methods that fit on all active samples still include them)
- **Metadata requirements:** `internalStandards` (default `referenceIS`), or a named `referenceFeature`
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none for the default (`zeroMethod = "multiplicative"`); `zCompositions` (`Suggests`) when `zeroMethod = "cmultRepl"`

## Where it goes in a pipeline

Run once on an untransformed `"linear"` layer (after any drift correction and optional feature filtering or linear-scale imputation, serving as single-reference normalization and log-ratio transformation) and before `scaleFeatures()`. Records both `normalized` and `transformed` in `layers(x)`; combining with a separate sample normalization emits `mastro_warning_order`, `"halfMin"` imputation is refused on ALR values (`mastro_error_requirement`), and transforming twice is refused (`mastro_error_order`).

## Internal standards

`source`: spiked internal standards in `altExp(x, "internal_standards")` serve as the reference input that corrects the analytes, and the IS layer is carried forward.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** Exact log-scale equivalent of single-reference ratio normalization (Greenacre et al. 2021).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_error_backend`: optional package `zCompositions` is missing when `zeroMethod = "cmultRepl"`; install with `BiocManager::install("zCompositions")` or use the default `zeroMethod = "multiplicative"`.
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with additive log-ratio (ALR, transformation = "alr", internal standards used as reference and left unchanged; doi:10.3389/fmicb.2021.727398), using `transformValues(..., method = "alr")` in MastroLab.

## References

- Primary citation: Greenacre M, Martínez-Álvaro M & Blasco A (2021). Compositional Data Analysis of Microbiome and Any-Omics Datasets: A Validation of the Additive Logratio Transformation. *Frontiers in Microbiology* 12:727398. [doi:10.3389/fmicb.2021.727398](https://doi.org/10.3389/fmicb.2021.727398)
