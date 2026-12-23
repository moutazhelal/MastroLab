#' @include transformValues.R
NULL

## Feature-wise centering and scaling verb, pure workers, and registrations
## (van den Berg et al. 2006).

.scaleNone <- function(values, fitOn = seq_len(ncol(values))) {
    list(values = values, learned = list())
}

.abortSpreadAboveLimit <- function(label, bad, badNames, nRows, subAbove) {
    info <- .summarizeAboveLimit(subAbove)
    canDrop <- nRows > sum(bad)
    advice <- if (canDrop) {
        sprintf(
            paste(
                "Exclude those feature(s) explicitly with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` before `scaleFeatures()`."
            ),
            .excludeAdviceArg(badNames)
        )
    } else {
        paste(
            "Excluding those feature(s) would leave no active features;",
            "scaling needs positive spread and these cells stay empty."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "%s encountered %d zero-spread feature(s): %s.",
                label, sum(bad), .formatExamples(badNames)
            )),
            "x" = .cliLiteral(sprintf(
                paste(
                    "%s (%s) in the fitting samples are never filled by",
                    "MastroLab and are counted as detected by `qcMetrics()`",
                    "by default, so plain `filterFeatures(x)` keeps them."
                ),
                .aboveLimitCountText(info), .formatExamples(info$features)
            )),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_error_assumption"
    )
}

.abortMeanAboveLimit <- function(label, bad, badNames, nRows, subAbove) {
    info <- .summarizeAboveLimit(subAbove)
    canDrop <- nRows > sum(bad)
    advice <- if (canDrop) {
        sprintf(
            paste(
                "Exclude those feature(s) explicitly with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` before `scaleFeatures()`."
            ),
            .excludeAdviceArg(badNames)
        )
    } else {
        sprintf(
            paste(
                "Excluding those feature(s) would leave no active features;",
                "%s needs positive feature means and these cells stay empty."
            ),
            tolower(label)
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%s requires positive feature means on linear data, but",
                    "%d feature(s) have no positive mean in the fitting",
                    "samples: %s."
                ),
                label, sum(bad), .formatExamples(badNames)
            )),
            "x" = .cliLiteral(sprintf(
                paste(
                    "%s (%s) in the fitting samples are never filled by",
                    "MastroLab and are counted as detected by `qcMetrics()`",
                    "by default, so plain `filterFeatures(x)` keeps them."
                ),
                .aboveLimitCountText(info), .formatExamples(info$features)
            )),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_error_assumption"
    )
}

.checkPositiveMeans <- function(
    center, rowIds, label, fitOn = NULL, aboveLimit = NULL
) {
    bad <- !is.finite(center) | center <= 0
    if (any(bad)) {
        nonFin <- !is.finite(center)
        subAbove <- if (!is.null(aboveLimit) && any(nonFin)) {
            cols <- if (is.null(fitOn)) seq_len(ncol(aboveLimit)) else fitOn
            aboveLimit[nonFin, cols, drop = FALSE]
        } else {
            NULL
        }
        if (!is.null(subAbove) && any(subAbove)) {
            badNames <- if (!is.null(rowIds)) {
                rowIds[bad]
            } else {
                as.character(which(bad))
            }
            .abortMeanAboveLimit(
                label, bad, badNames, length(center), subAbove
            )
        }
        .mastroAbort(
            .cliLiteral(sprintf(
                "%s requires positive feature means on linear data.",
                label
            )),
            class = "mastro_error_assumption"
        )
    }
}

.checkPositiveSpread <- function(
    spread, rowIds, label, fitOn = NULL, aboveLimit = NULL
) {
    bad <- !is.finite(spread) | spread <= 0
    if (any(bad)) {
        badNames <- if (!is.null(rowIds)) {
            rowIds[bad]
        } else {
            as.character(which(bad))
        }
        subAbove <- if (!is.null(aboveLimit)) {
            cols <- if (is.null(fitOn)) seq_len(ncol(aboveLimit)) else fitOn
            aboveLimit[bad, cols, drop = FALSE]
        } else {
            NULL
        }
        if (!is.null(subAbove) && any(subAbove)) {
            .abortSpreadAboveLimit(
                label, bad, badNames, length(spread), subAbove
            )
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "%s encountered %d zero-spread feature(s): %s.",
                    label, sum(bad), .formatExamples(badNames)
                )),
                "x" = "Dividing by zero spread produces infinite/NaN values.",
                "i" = "Filter constant features first via `filterFeatures(x)`."
            ),
            class = "mastro_error_assumption"
        )
    }
}

.checkFiniteCenter <- function(
    center, rowIds, fitOn = NULL, aboveLimit = NULL
) {
    badCenter <- !is.finite(center)
    if (!any(badCenter)) {
        return(invisible(NULL))
    }
    badIds <- if (!is.null(rowIds)) {
        rowIds[badCenter]
    } else {
        as.character(which(badCenter))
    }
    subAbove <- if (!is.null(aboveLimit)) {
        cols <- if (is.null(fitOn)) seq_len(ncol(aboveLimit)) else fitOn
        aboveLimit[badCenter, cols, drop = FALSE]
    } else {
        NULL
    }
    if (!is.null(subAbove) && any(subAbove)) {
        info <- .summarizeAboveLimit(subAbove)
        advice <- if (length(badIds) < length(center)) {
            sprintf(
                paste(
                    "Exclude them first with",
                    "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`."
                ),
                .excludeAdviceArg(badIds)
            )
        } else {
            "Excluding those feature(s) would leave no active features."
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Centering encountered %d feature(s) with no finite",
                        "values in the fitting samples: %s."
                    ),
                    sum(badCenter), .formatExamples(badIds)
                )),
                "x" = .cliLiteral(sprintf(
                    paste(
                        "%s (%s) in the fitting samples are never filled by",
                        "MastroLab and are counted as detected by",
                        "`qcMetrics()` by default, so plain",
                        "`filterFeatures(x)` keeps them."
                    ),
                    .aboveLimitCountText(info), .formatExamples(info$features)
                )),
                "i" = .cliLiteral(advice)
            ),
            class = "mastro_error_assumption"
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Centering encountered %d feature(s) with no",
                    "finite values in the fitting samples: %s."
                ),
                sum(badCenter), .formatExamples(badIds)
            )),
            "i" = paste(
                "Filter or impute empty features before",
                "`scaleFeatures()`."
            )
        ),
        class = "mastro_error_assumption"
    )
}

## Pareto-exponent scaling family (van den Berg et al. 2006,
## doi:10.1186/1471-2164-7-142; Varmuza & Filzmoser 2024,
## doi:10.1002/cem.3588): (x - mean) / SD^exponent, learned on `fitOn`.
## exponent = 0 gives centering, 0.5 Pareto scaling, 1.0 autoscaling.
.scaleParetoFamily <- function(
    values, fitOn = seq_len(ncol(values)), exponent = 0.5, aboveLimit = NULL
) {
    validExp <- is.numeric(exponent) &&
        length(exponent) == 1L &&
        exponent >= 0 &&
        exponent <= 1
    if (!validExp) {
        .mastroAbort("`exponent` must be a number in [0, 1].")
    }
    learning <- values[, fitOn, drop = FALSE]
    center <- rowMeans(learning, na.rm = TRUE)
    if (exponent == 0) {
        .checkFiniteCenter(center, rownames(values), fitOn, aboveLimit)
        spread <- rep(1, nrow(values))
        names(spread) <- rownames(values)
    } else {
        sds <- MatrixGenerics::rowSds(learning, na.rm = TRUE)
        .checkPositiveSpread(
            sds, rownames(values), "Scaling", fitOn, aboveLimit
        )
        spread <- sds^exponent
        names(spread) <- rownames(values)
    }
    list(
        values = (values - center) / spread,
        learned = list(center = center, spread = spread, exponent = exponent)
    )
}

.scaleCenter <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    .scaleParetoFamily(
        values, fitOn = fitOn, exponent = 0, aboveLimit = aboveLimit
    )
}

.scalePareto <- function(
    values, fitOn = seq_len(ncol(values)), exponent = 0.5, aboveLimit = NULL
) {
    .scaleParetoFamily(
        values, fitOn = fitOn, exponent = exponent, aboveLimit = aboveLimit
    )
}

.scaleAuto <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    .scaleParetoFamily(
        values, fitOn = fitOn, exponent = 1.0, aboveLimit = aboveLimit
    )
}

## Range scaling (van den Berg et al. 2006, doi:10.1186/1471-2164-7-142):
## (x - mean) / (max - min), learned on `fitOn`.
.scaleRange <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    learning <- values[, fitOn, drop = FALSE]
    center <- rowMeans(learning, na.rm = TRUE)
    ranges <- MatrixGenerics::rowMaxs(learning, na.rm = TRUE) -
        MatrixGenerics::rowMins(learning, na.rm = TRUE)
    .checkPositiveSpread(
        ranges, rownames(values), "Range scaling", fitOn, aboveLimit
    )
    names(ranges) <- rownames(values)
    list(
        values = (values - center) / ranges,
        learned = list(center = center, spread = ranges)
    )
}

## Vast scaling (Keun et al. 2003; van den Berg et al. 2006):
## ((x - mean) / SD) * (mean / SD) = (x - mean) * mean / SD^2. Linear only.
.scaleVast <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    learning <- values[, fitOn, drop = FALSE]
    center <- rowMeans(learning, na.rm = TRUE)
    .checkPositiveMeans(
        center, rownames(values), "Vast scaling", fitOn, aboveLimit
    )
    sds <- MatrixGenerics::rowSds(learning, na.rm = TRUE)
    .checkPositiveSpread(
        sds, rownames(values), "Vast scaling", fitOn, aboveLimit
    )
    .mastroWarn(
        paste(
            "Vast scaling downweights variable features by their coefficient",
            "of variation, which can attenuate group differences."
        ),
        class = "mastro_warning_assumption"
    )
    spread <- (sds^2) / center
    list(
        values = (values - center) / spread,
        learned = list(center = center, spread = spread)
    )
}

## Level scaling (van den Berg et al. 2006, doi:10.1186/1471-2164-7-142):
## (x - mean) / mean. Linear scale only.
.scaleLevel <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    learning <- values[, fitOn, drop = FALSE]
    center <- rowMeans(learning, na.rm = TRUE)
    .checkPositiveMeans(
        center, rownames(values), "Level scaling", fitOn, aboveLimit
    )
    .mastroWarn(
        paste(
            "Level scaling divides by the feature mean and can amplify",
            "near-LOD noise (van den Berg et al. 2006)."
        ),
        class = "mastro_warning_assumption"
    )
    list(
        values = (values - center) / center,
        learned = list(center = center, spread = center)
    )
}

## Robust median/MAD scaling: (x - median) / MAD, falling back to IQR / 1.349
## when MAD is zero.
.scaleRobust <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    learning <- values[, fitOn, drop = FALSE]
    center <- MatrixGenerics::rowMedians(learning, na.rm = TRUE)
    mads <- MatrixGenerics::rowMads(learning, na.rm = TRUE)
    zeroMad <- is.finite(mads) & mads == 0
    if (any(zeroMad)) {
        iqrs <- MatrixGenerics::rowIQRs(
            learning[zeroMad, , drop = FALSE], na.rm = TRUE
        ) / 1.34898
        mads[zeroMad] <- iqrs
    }
    .checkPositiveSpread(
        mads, rownames(values), "Robust scaling", fitOn, aboveLimit
    )
    names(center) <- rownames(values)
    names(mads) <- rownames(values)
    list(
        values = (values - center) / mads,
        learned = list(center = center, spread = mads)
    )
}

#' Center and scale features prior to multivariate modeling
#'
#' Centers and scales each feature across samples, learning centers and spreads
#' from `fitOn` (`"study"` samples by default). Methods:
#' - Pass-through baseline: `"none"`.
#' - Pareto-exponent family: `"center"`, `"pareto"`, and `"auto"`.
#' - Other scalings: `"range"`, `"vast"`, `"level"`, and `"robust"`
#'   (median/MAD).
#'
#' @inheritParams mastroParams
#' @param method Character string naming a registered scaling method (required;
#'     call `listMethods("scaling")` to inspect all 8 options).
#' @param ... Method-specific parameters checked against the chosen method's
#'     definition (for example `exponent` in `[0, 1]` for `"pareto"`).
#' @param fitOn Optional sample selection from which feature centers and spreads
#'     are learned: `"study"` (default), `"all"`, `"pooledQC"`, or sample IDs /
#'     indices (for example training samples inside cross-validation).
#' @param name Character string naming the new layer (`"scaled"` by default).
#'
#' @details
#' Scaling changes feature weights in multivariate projections (PCA, PLS-DA,
#' UMAP, clustering) without changing univariate *t*/*F* statistics, and no
#' single scaling rule wins across criteria (van den Berg et al. 2006; Tokareva
#' et al. 2021; Wanichthanarak et al. 2024). Scaling is always the final
#' pretreatment step. With `from = NULL`, statistical tests
#' and supervised models read the last unscaled layer; a scaled layer named
#' in their `from` is refused (`mastro_error_order`).
#'
#' @section What it needs:
#' An unscaled layer whose scale fits the method.
#' - Any unscaled layer (`"linear"`, `"log"`, `"power"`, `"logRatio"`, or
#'   `"normalScore"`): `"center"`, `"pareto"`, `"auto"`, `"range"`, `"robust"`,
#'   and `"none"`.
#' - Strictly `"linear"` layer with positive feature means: `"vast"` and
#'   `"level"`.
#'
#' Active features must have positive variance across `fitOn`.
#'
#' @return `x` (`MastroExperiment`) with one new assay layer `name`,
#'     synchronized internal standards, and one provenance record.
#'
#' @references
#' van den Berg RA et al. (2006) Centering, scaling, and transformations:
#' improving the biological information content of metabolomics data. *BMC
#' Genomics* 7(1):142. \doi{10.1186/1471-2164-7-142}
#'
#' Varmuza K, Filzmoser P (2024) Adjusted Pareto scaling for multivariate
#' calibration models. *J Chemom* 38(11):e3588. \doi{10.1002/cem.3588}
#'
#' Tokareva AO et al. (2021) Normalization methods for reducing interbatch
#' effect without quality control samples in liquid chromatography-mass
#' spectrometry-based studies. *Anal Bioanal Chem* 413(13):3479-3486.
#' \doi{10.1007/s00216-021-03294-8}
#'
#' Wanichthanarak K et al. (2024) Data processing solutions to render
#' metabolomics more quantitative: case studies in food and clinical
#' metabolomics using Metabox 2.0. *GigaScience* 13:giae005.
#' \doi{10.1093/gigascience/giae005}
#'
#' @family processing
#' @seealso `normalizeSamples()`, `transformValues()`, `listMethods()`,
#'     `methodInfo()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "glog", verbose = FALSE)
#' exScaled <- scaleFeatures(ex, method = "pareto")
#' layers(exScaled)
scaleFeatures <- function(
    x,
    method,
    ...,
    fitOn = NULL,
    qcSamples = NULL,
    from = NULL,
    name = "scaled",
    allowInvalidOrder = FALSE,
    seed = NULL,
    verbose = TRUE
) {
    if (missing(method)) {
        .mastroAbort(c(
            "{.arg method} is required for {.fn scaleFeatures}.",
            "i" = paste(
                "Choose e.g. {.val pareto}, {.val auto}, {.val center},",
                "{.val robust}, or {.val none}, or inspect",
                "{.code listMethods(\"scaling\")}."
            )
        ))
    }
    x <- .asMastro(x)
    spec <- .method("scaling", method)
    resolved <- .resolveLayer(
        x, from = from, spec = spec, allowInvalidOrder = allowInvalidOrder
    )
    .preflight(x, spec, resolved$layer, qcSamples)
    args <- .methodArgs(spec, ...)
    .applyStep(
        x = x, step = "scaling", spec = spec, resolved = resolved,
        name = name, args = args, extraParams = list(fitOn = fitOn),
        fitOn = fitOn, qcSamples = qcSamples,
        seed = seed, verb = "scaleFeatures", verbose = verbose
    )
}

## ---- Method registrations (8 scaling methods) ----

.registerMethod(
    step = "scaling", id = "none",
    label = "No feature scaling",
    worker = .scaleNone,
    scale = "any", sets = character(), fitOn = "study",
    isMode = "none", complexity = 0L,
    assumptions = "Native or log-transformed feature variances are kept as-is.",
    citation = "doi:10.1007/s11306-016-1030-9",
    evidence = list(grade = "A", reviewed = "2026-09-25"),
    card = "scaling/none.md"
)

.registerMethod(
    step = "scaling", id = "center",
    label = "Mean centering",
    worker = .scaleCenter,
    scale = "any", sets = "scaled", fitOn = "study",
    isMode = "apply", fitted = TRUE, complexity = 3L,
    assumptions = "Removes feature offsets, keeping variance hierarchy.",
    citation = "doi:10.1186/1471-2164-7-142",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "scaling/center.md"
)

.registerMethod(
    step = "scaling", id = "pareto",
    label = "Pareto scaling",
    worker = .scalePareto,
    scale = "any", sets = "scaled", fitOn = "study",
    isMode = "apply", fitted = TRUE, complexity = 3L, minSamples = 3L,
    assumptions = "Divides by SD^0.5 (or custom exponent) to temper noise.",
    citation = "doi:10.1186/1471-2164-7-142",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "scaling/pareto.md"
)

.registerMethod(
    step = "scaling", id = "auto",
    label = "Autoscaling (unit-variance scaling)",
    worker = .scaleAuto,
    scale = "any", sets = "scaled", fitOn = "study",
    isMode = "apply", fitted = TRUE, complexity = 3L, minSamples = 3L,
    assumptions = "All features contribute equal unit variance.",
    citation = "doi:10.1186/1471-2164-7-142",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "scaling/auto.md"
)

.registerMethod(
    step = "scaling", id = "range",
    label = "Range scaling",
    worker = .scaleRange,
    scale = "any", sets = "scaled", fitOn = "study",
    isMode = "apply", fitted = TRUE, complexity = 3L, minSamples = 3L,
    assumptions = "Scales by biological range; sensitive to extreme outliers.",
    citation = "doi:10.1186/1471-2164-7-142",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "scaling/range.md"
)

.registerMethod(
    step = "scaling", id = "vast",
    label = "Variable stability (vast) scaling",
    worker = .scaleVast,
    scale = "linear", sets = "scaled", fitOn = "study",
    requires = "positiveValues", isMode = "apply", fitted = TRUE,
    complexity = 3L, minSamples = 3L,
    assumptions = "Weights features inversely by CV on linear positive data.",
    citation = "doi:10.1186/1471-2164-7-142",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "scaling/vast.md"
)

.registerMethod(
    step = "scaling", id = "level",
    label = "Level scaling",
    worker = .scaleLevel,
    scale = "linear", sets = "scaled", fitOn = "study",
    requires = "positiveValues", isMode = "apply", fitted = TRUE,
    complexity = 3L, minSamples = 3L,
    assumptions = "Expresses deviations relative to the linear feature mean.",
    citation = "doi:10.1186/1471-2164-7-142",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "scaling/level.md"
)

.registerMethod(
    step = "scaling", id = "robust",
    label = "Robust median/MAD scaling",
    worker = .scaleRobust,
    scale = "any", sets = "scaled", fitOn = "study",
    isMode = "apply", fitted = TRUE, complexity = 3L, minSamples = 3L,
    assumptions = "Centers by median and scales by MAD to resist outliers.",
    citation = "doi:10.1186/1471-2164-7-142",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "scaling/robust.md"
)
