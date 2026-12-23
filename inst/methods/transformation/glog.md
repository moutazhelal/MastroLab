# Generalized logarithm (glog / arsinh) ("glog", transformation)

## In one sentence

Applies the variance-stabilizing generalized logarithm `log2(x + sqrt(x^2 + lambda))` (covering `arsinh`), fitting `lambda` per ion mode on the pooled QCs when there are at least 3, otherwise on the study samples.

## When to use it, and when not

Use after sample normalization when low-intensity features have inflated log variance or zeros, especially before PCA and PLS-DA (Parsons et al. 2007; Di Guida et al. 2016).

## How it works

Optimizes `lambda` per ion mode to minimize cross-intensity SD heterogeneity, on the `pooledQC` samples when at least 3 are present and otherwise on the study samples. The squared 5th-percentile noise floor is used only when fewer than 2 fitting samples or fewer than 10 usable features remain. Then applies `log2((x - y0) + sqrt((x - y0)^2 + lambda))` (where `y0` is an optional shift parameter, `0` by default) to analytes and same-mode internal standards.

## Assumptions

- **Core assumption:** Constant additive plus proportional variance across range.
- **Missing values:** accepted without prior imputation.
- **Biological group labels:** label-free by default (`usesLabels = FALSE`).

## What your data need

- **Step verb:** `transformValues(x, method = "glog")`
- **Accepted input scale:** `linear`
- **Learns parameters from (`fitOn`):** `pooledQC`
- **QC samples:** `optional`: runs without pooled QCs (fits on pooled QCs when >= 3 are active, otherwise on study samples)
- **Metadata requirements:** feature matrix only (no special sample or feature metadata)
- **Minimum active size:** 1 feature(s), 2 sample(s)
- **Computed separately per ion mode:** `TRUE`
- **Complexity tier:** 2 (0-5)
- **Optional backend package:** none beyond `MastroLab` `Imports`

## Where it goes in a pipeline

Run once on an untransformed linear layer (after drift/sample normalization, before log-scale imputation and scaling). Transforming twice is refused (`mastro_error_order`).

## Internal standards

`apply`: the same transformation or feature-wise model runs on `altExp(x, "internal_standards")` (sharing per-mode `offset` / `lambda` where applicable) so internal standards stay aligned.

## Evidence

- **Grade:** `C` (last reviewed `2026-09-25`)
- **Summary:** In Parsons et al. (2007), glog gave the highest PCA classification accuracy in two of three NMR datasets; Di Guida et al. (2016) recommended PQN + RF imputation + glog + no scaling for PCA on UHPLC-MS data; evaluated alongside `log` in Wanichthanarak et al. (2024).

## Messages you may see

- `mastro_error_order`: input layer scale or step sequence violates method rules; pass `from` or inspect `layers(x)`.
- `mastro_error_requirement`: required QCs, batches, standards, or metadata columns are absent; run `checkData(x)`.
- `mastro_error_assumption`: a numerical assumption check failed (e.g. zero variance, non-positive values, or empty subset).
- `mastro_warning_assumption` / `mastro_warning_requirement` / `mastro_warning_order`: actionable diagnostic warning recorded in `provenance(x)`.

## How to report it

> Data were processed at the transformation stage with generalized logarithm (glog / arsinh, transformation = "glog", same method applied to internal standards; doi:10.1186/1471-2105-8-234), using `transformValues(..., method = "glog")` in MastroLab.

## References

- Primary citation: Parsons HM et al. (2007). Improved classification accuracy in 1- and 2-dimensional NMR metabolomics data using the variance stabilising generalised logarithm transformation. *BMC Bioinformatics* 8(1):234. [doi:10.1186/1471-2105-8-234](https://doi.org/10.1186/1471-2105-8-234)
- Di Guida R et al. (2016). Non-targeted UHPLC-MS metabolomic data processing methods: a comparative investigation of normalisation, missing value imputation, transformation and scaling. *Metabolomics* 12(5):93. [doi:10.1007/s11306-016-1030-9](https://doi.org/10.1007/s11306-016-1030-9)
- Wanichthanarak K et al. (2024). Data processing solutions to render metabolomics more quantitative: case studies in food and clinical metabolomics using Metabox 2.0. *GigaScience* 13:giae005. [doi:10.1093/gigascience/giae005](https://doi.org/10.1093/gigascience/giae005)
