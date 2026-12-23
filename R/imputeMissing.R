#' @include scaleFeatures.R
NULL

## Missing-value imputation verb, pure workers, and method registrations.

## Runs a call into another package and converts any error it raises into
## `mastro_error_backend`, naming the package and the method and attaching
## the original message. Conditions MastroLab raised itself pass through as
## raised. Every backend call of the imputation, drift and batch workers goes
## through this wrapper.
.callBackend <- function(pkg, methodId, expr) {
    tryCatch(
        expr,
        mastro_error = function(e) stop(e),
        error = function(e) {
            .mastroAbort(
                c(
                    paste(
                        "Package {.pkg {pkg}} failed while running method",
                        "{.val {methodId}}."
                    ),
                    "x" = paste(
                        "Its message was:", .cliLiteral(conditionMessage(e))
                    ),
                    "i" = paste(
                        "Check that the data meet the method's requirements",
                        "({.code methodInfo(\"{methodId}\")}), or choose",
                        "another method with {.fn listMethods}."
                    )
                ),
                class = "mastro_error_backend", parent = e
            )
        }
    )
}

.impNone <- function(values, fitOn = seq_len(ncol(values))) {
    list(values = values, learned = list())
}

.abortZeroObsAboveLimit <- function(bad, nms, nRows, subAbove) {
    info <- .summarizeAboveLimit(subAbove)
    canDrop <- nRows > length(bad)
    advice <- if (canDrop) {
        sprintf(
            paste(
                "Exclude those feature(s) explicitly with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` before `imputeMissing()`,",
                "or use `method = \"none\"` if later steps tolerate missing",
                "values."
            ),
            .excludeAdviceArg(nms)
        )
    } else {
        paste(
            "Excluding those feature(s) would leave no active features; this",
            "method needs observed values in `fitOn`, these cells stay empty,",
            "and only `method = \"none\"` leaves them as is."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "Cannot impute %d feature(s) with 0 observed study values: %s.",
                length(bad), .formatExamples(nms)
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

.fillFeatureVector <- function(
    values, replacements, fitOn = NULL, aboveLimit = NULL
) {
    if (!anyNA(values)) {
        return(values)
    }
    if (any(!is.finite(replacements))) {
        bad <- which(!is.finite(replacements))
        nms <- if (!is.null(rownames(values))) {
            rownames(values)[bad]
        } else {
            as.character(bad)
        }
        cols <- if (is.null(fitOn)) seq_len(ncol(values)) else fitOn
        subAbove <- if (!is.null(aboveLimit)) {
            aboveLimit[bad, cols, drop = FALSE]
        } else {
            NULL
        }
        if (!is.null(subAbove) && any(subAbove)) {
            .abortZeroObsAboveLimit(bad, nms, nrow(values), subAbove)
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Cannot impute %d feature(s) with 0 observed",
                        "study values: %s."
                    ),
                    length(bad), .formatExamples(nms)
                )),
                "i" = "Run `filterFeatures(x)` to exclude empty features first."
            ),
            class = "mastro_error_assumption"
        )
    }
    out <- values
    naPos <- which(is.na(out), arr.ind = TRUE)
    out[naPos] <- replacements[naPos[, 1L]]
    out
}

.needsFillRows <- function(values, aboveLimit = NULL) {
    if (!is.null(aboveLimit)) {
        rowSums(is.na(values) & !aboveLimit) > 0L
    } else {
        MatrixGenerics::rowAnyNAs(values)
    }
}

## Half-minimum imputation (Wei et al. 2018, doi:10.1038/s41598-017-19120-0):
## 0.5 * min(observed in `fitOn`) on linear scale; on a log layer of base b
## (`logBase`) min - log_b(2), so b^(y_imp) == 0.5 * x_min whatever the base
## and even when log intensities are negative.
.impHalfMin <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    mins <- MatrixGenerics::rowMins(values[, fitOn, drop = FALSE], na.rm = TRUE)
    needsFill <- .needsFillRows(values, aboveLimit)
    bad <- is.finite(mins) & ((needsFill & mins <= 0) | mins < 0)
    if (any(bad)) {
        .mastroAbort(
            "Linear half-minimum imputation requires positive minimums.",
            class = "mastro_error_assumption"
        )
    }
    repVals <- 0.5 * pmax(mins, 0)
    names(repVals) <- rownames(values)
    list(
        values = .fillFeatureVector(values, repVals, fitOn, aboveLimit),
        learned = list(replacements = repVals)
    )
}

## Exact physical half-minimum metadata for a log-like layer: preserves
## per-mode `log` offset and `glog` (lambda, y0) parameters so half-minimum
## imputation operates in physical linear units (`0.5 * x_min`) and transforms
## back without producing negative linear intensities.
.resolveHalfMinSpec <- function(x, layerName) {
    tbl <- .fullLayerTable(x)
    sRow <- .findScaleSettingRow(tbl, layerName)
    if (is.null(sRow)) {
        return(list(kind = "plainLog"))
    }
    if (!is.data.frame(sRow)) {
        return(list(kind = "unsupported", method = "transformed"))
    }
    method <- as.character(sRow$method)
    if (!method %in% c("log", "glog")) {
        return(list(kind = "unsupported", method = method))
    }
    learned <- .learnedOfLayer(x, sRow$name)
    if (length(learned) == 0L) {
        return(if (identical(method, "log")) {
            list(kind = "plainLog")
        } else {
            list(kind = "unsupported", method = method)
        })
    }
    list(
        kind = method,
        learned = learned,
        modeMap = .featureModeMap(x)
    )
}

.checkHalfMinPhysical <- function(xMin, needsFill, scaleRef) {
    tolZero <- 1e-12 * max(scaleRef, 0)
    tolNeg <- -1e-9 * max(scaleRef, 1)
    bad <- is.finite(xMin) & ((needsFill & xMin <= tolZero) | xMin < tolNeg)
    if (any(bad)) {
        .mastroAbort(
            "Half-minimum imputation requires positive physical minimums.",
            class = "mastro_error_assumption"
        )
    }
    pmax(xMin, 0)
}

.halfMinLogExact <- function(
    mins, rows, el, fallbackBase, needsFill = rep(TRUE, length(mins))
) {
    b <- if (is.numeric(el$base) && length(el$base) == 1L) {
        el$base
    } else {
        fallbackBase
    }
    off <- if (is.numeric(el$offset) && length(el$offset) == 1L) {
        el$offset
    } else {
        0
    }
    if (off == 0) {
        return(mins[rows] - log(2, base = b))
    }
    xMin <- .checkHalfMinPhysical(
        b^mins[rows] - off, needsFill[rows], abs(off)
    )
    log(0.5 * xMin + off, base = b)
}

.halfMinGlogExact <- function(
    mins, rows, el, fallbackBase, needsFill = rep(TRUE, length(mins))
) {
    b <- if (is.numeric(el$base) && length(el$base) == 1L) {
        el$base
    } else {
        fallbackBase
    }
    lam <- el$lambda
    y0 <- if (is.numeric(el$y0) && length(el$y0) == 1L) el$y0 else 0
    u <- b^mins[rows]
    xMin <- .checkHalfMinPhysical(
        (u - lam / u) / 2 + y0,
        needsFill[rows],
        max(abs(y0), sqrt(max(lam, 0)))
    )
    sHalf <- 0.5 * xMin - y0
    log(sHalf + sqrt(sHalf^2 + lam), base = b)
}

.abortUnsupportedHalfMin <- function(method) {
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Physical half-minimum imputation is not defined on",
                    "\"%s\" values."
                ),
                method
            )),
            "x" = paste(
                "No feature-wise physical half-minimum inverse exists for",
                "this transformation."
            ),
            "i" = paste(
                "Impute before `transformValues()` or use `method = \"min\"`."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.applyHalfMinByMode <- function(
    mins, rowIds, perMode, modeMap, fn, logBase,
    needsFill = rep(TRUE, length(mins))
) {
    if (is.null(names(perMode)) || is.null(rowIds)) {
        return(fn(mins, seq_along(mins), perMode[[1L]], logBase, needsFill))
    }
    repVals <- rep(NA_real_, length(mins))
    modes <- unname(modeMap[rowIds])
    for (m in names(perMode)) {
        rIdx <- which(modes == m)
        if (length(rIdx) > 0L) {
            repVals[rIdx] <- fn(mins, rIdx, perMode[[m]], logBase, needsFill)
        }
    }
    repVals
}

.computeHalfMinLogReplacements <- function(
    mins, rowIds, logBase, halfMinSpec, needsFill = rep(TRUE, length(mins))
) {
    if (is.null(halfMinSpec) || identical(halfMinSpec$kind, "plainLog")) {
        return(mins - log(2, base = logBase))
    }
    if (identical(halfMinSpec$kind, "unsupported")) {
        .abortUnsupportedHalfMin(halfMinSpec$method)
    }
    isGlog <- identical(halfMinSpec$kind, "glog")
    field <- if (isGlog) "lambda" else "base"
    perMode <- .learnedPerMode(halfMinSpec$learned, field)
    if (is.null(perMode)) {
        if (!isGlog) {
            return(mins - log(2, base = logBase))
        }
        .mastroAbort(
            "Cannot recover glog parameters for physical half-minimum.",
            class = "mastro_error_requirement"
        )
    }
    fn <- if (isGlog) .halfMinGlogExact else .halfMinLogExact
    .applyHalfMinByMode(
        mins, rowIds, perMode, halfMinSpec$modeMap, fn, logBase, needsFill
    )
}

.impHalfMinLog <- function(
    values, fitOn = seq_len(ncol(values)), logBase = 2, halfMinSpec = NULL,
    aboveLimit = NULL
) {
    mins <- MatrixGenerics::rowMins(values[, fitOn, drop = FALSE], na.rm = TRUE)
    needsFill <- .needsFillRows(values, aboveLimit)
    repVals <- .computeHalfMinLogReplacements(
        mins, rownames(values), logBase, halfMinSpec, needsFill = needsFill
    )
    names(repVals) <- rownames(values)
    list(
        values = .fillFeatureVector(values, repVals, fitOn, aboveLimit),
        learned = list(replacements = repVals, logBase = logBase)
    )
}

## Feature minimum imputation (Kokla et al. 2019,
## doi:10.1186/s12859-019-3110-0; Chilimoniuk et al. 2024,
## doi:10.1093/bioinformatics/btae098).
.impMin <- function(values, fitOn = seq_len(ncol(values)), aboveLimit = NULL) {
    mins <- MatrixGenerics::rowMins(values[, fitOn, drop = FALSE], na.rm = TRUE)
    names(mins) <- rownames(values)
    list(
        values = .fillFeatureVector(values, mins, fitOn, aboveLimit),
        learned = list(replacements = mins)
    )
}

## Zero substitution on linear scale (Gromski et al. 2014,
## doi:10.3390/metabo4020433) via MsCoreUtils::impute_zero with distortion
## warning.
.impZero <- function(values, fitOn = seq_len(ncol(values))) {
    .mastroWarn(
        paste(
            "Zero imputation distorts feature variances and correlations",
            "when missingness is due to detection limits (Wehrens et al. 2016)."
        ),
        class = "mastro_warning_assumption"
    )
    out <- .callBackend("MsCoreUtils", "zero", MsCoreUtils::impute_zero(values))
    list(values = out, learned = list(replacement = 0))
}

## Feature median and mean imputation learned strictly on `fitOn` (never per
## biological group; Gromski et al. 2014; Wei et al. 2018).
.impMedian <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    meds <- MatrixGenerics::rowMedians(
        values[, fitOn, drop = FALSE], na.rm = TRUE
    )
    names(meds) <- rownames(values)
    list(
        values = .fillFeatureVector(values, meds, fitOn, aboveLimit),
        learned = list(replacements = meds)
    )
}

.impMean <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    means <- rowMeans(values[, fitOn, drop = FALSE], na.rm = TRUE)
    means[is.nan(means)] <- Inf
    names(means) <- rownames(values)
    list(
        values = .fillFeatureVector(values, means, fitOn, aboveLimit),
        learned = list(replacements = means)
    )
}

## Learning from `fitOn` with imputers that model the whole matrix. The
## backend first imputes the `fitOn` columns from the `fitOn` columns alone,
## so their imputed values cannot depend on any other column. Each remaining
## column that has missing values is then imputed from the `fitOn` columns
## plus that column alone (`extraFn(column, fitMat)` when the method supplies
## one, the backend on that augmented matrix otherwise), so it never
## influences another sample. Only missing cells are written. When the backend
## cannot impute such a column its missing cells stay `NA` and one classed
## warning names the samples. Cost: one backend run per column outside `fitOn`
## that has missing values. A stochastic backend (`seedPerSample`) gives each
## such run its own seed, made from one number drawn from the step's random
## stream after the `fitOn` run and the sample's name, so a sample's imputed
## values do not depend on the order the samples are processed in or on how
## many there are.
.sampleLabels <- function(values, idx) {
    if (is.null(colnames(values))) as.character(idx) else colnames(values)[idx]
}

.checkFillNames <- function(origNames, impNames, what) {
    mismatch <- !is.null(origNames) && !is.null(impNames) &&
        !identical(impNames, origNames)
    if (mismatch) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Internal imputation error: backend returned mismatched %s.",
                what
            )),
            class = "mastro_error_backend"
        )
    }
    invisible(TRUE)
}

.checkFillShape <- function(original, imputed) {
    if (!is.null(dim(original))) {
        if (!identical(dim(imputed), dim(original))) {
            got <- if (is.null(dim(imputed))) {
                sprintf("length-%d vector", length(imputed))
            } else {
                paste(dim(imputed), collapse = " x ")
            }
            want <- paste(dim(original), collapse = " x ")
            .mastroAbort(
                .cliLiteral(sprintf(
                    paste(
                        "Internal imputation error: backend returned a %s",
                        "matrix for a %s input."
                    ),
                    got, want
                )),
                class = "mastro_error_backend"
            )
        }
        .checkFillNames(rownames(original), rownames(imputed), "feature names")
        .checkFillNames(colnames(original), colnames(imputed), "sample names")
        return(invisible(TRUE))
    }
    badLen <- !is.null(dim(imputed)) ||
        !identical(length(imputed), length(original))
    if (badLen) {
        .mastroAbort(
            sprintf(
                paste(
                    "Internal imputation error: backend returned length %d",
                    "for a length-%d column."
                ),
                length(imputed), length(original)
            ),
            class = "mastro_error_backend"
        )
    }
    .checkFillNames(
        names(original), names(imputed), "feature names for an extra sample"
    )
}

.fillMissingCells <- function(original, imputed) {
    .checkFillShape(original, imputed)
    isNA <- is.na(original)
    original[isNA] <- imputed[isNA]
    original
}

.imputeExtraColumn <- function(
    column, fitMat, imputeFn, extraFn, allowEmptyFitRows = FALSE,
    colName = NULL
) {
    mustFill <- is.na(column)
    if (isTRUE(allowEmptyFitRows)) {
        mustFill <- mustFill & (rowSums(is.finite(fitMat)) > 0L)
    }
    if (!any(mustFill)) {
        return(column)
    }
    filled <- tryCatch(
        if (is.null(extraFn)) {
            aug <- cbind(fitMat, column)
            if (!is.null(colName) && nzchar(colName)) {
                colnames(aug)[ncol(aug)] <- colName
            }
            imputeFn(aug)[, ncol(aug)]
        } else {
            extraFn(column, fitMat)
        },
        error = function(e) NULL
    )
    if (is.null(filled) || any(!is.finite(filled[mustFill]))) {
        return(NULL)
    }
    .fillMissingCells(column, filled)
}

.warnColumnsNotImputed <- function(methodId, labels, aboveFailed = NULL) {
    if (length(labels) == 0L) {
        return(invisible(NULL))
    }
    if (!is.null(aboveFailed) && any(aboveFailed)) {
        info <- .summarizeAboveLimit(aboveFailed)
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "\"%s\" could not impute %d sample(s) outside the",
                        "samples it learns from: %s."
                    ),
                    methodId, length(labels), .formatExamples(labels)
                )),
                "!" = .cliLiteral(sprintf(
                    paste(
                        "Their missing values stay `NA` and include %s (%s),",
                        "which MastroLab never fills (even \"halfMin\" leaves",
                        "them empty)."
                    ),
                    .aboveLimitCountText(info), .formatExamples(info$features)
                )),
                "i" = .cliLiteral(sprintf(
                    paste(
                        "Exclude them with `filterSamples(x,",
                        "useQCFlags = FALSE, exclude = %s)` if later steps",
                        "need complete data."
                    ),
                    .excludeAdviceArg(labels)
                ))
            ),
            class = "mastro_warning_requirement"
        )
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            paste(
                "{.val {methodId}} could not impute {length(labels)}",
                "sample(s) outside the samples it learns from:",
                paste0(.cliLiteral(.formatExamples(labels)), ".")
            ),
            "!" = paste(
                "Their missing values stay {.code NA} in the new layer",
                "(typically blanks or QCs with too many missing values",
                "for the method)."
            ),
            "i" = paste(
                "Exclude them with {.fn filterSamples} if later steps need",
                "complete data, or use a single-value method such as",
                "{.val halfMin}."
            )
        ),
        class = "mastro_warning_requirement"
    )
}

## The seed of one sample's own run: the step's draw `baseSeed` and the
## sample's name, through SHA-256 (28 bits, a valid integer seed).
.sampleRunSeed <- function(baseSeed, sampleName) {
    hex <- .sha256Text(paste(baseSeed, sampleName, sep = ":"))
    strtoi(substr(hex, 1L, 7L), base = 16L)
}

.imputeFromFitOn <- function(
    values, fitOn, methodId, imputeFn, extraFn = NULL, seedPerSample = FALSE,
    aboveLimit = NULL, allowEmptyFitRows = FALSE
) {
    out <- values
    fitMat <- values[, fitOn, drop = FALSE]
    if (anyNA(fitMat)) {
        out[, fitOn] <- .fillMissingCells(fitMat, imputeFn(fitMat))
    }
    ## Drawn after the `fitOn` run so that run uses the step's seed as is.
    baseSeed <- if (isTRUE(seedPerSample)) sample.int(.Machine$integer.max, 1L)
    others <- setdiff(seq_len(ncol(values)), fitOn)
    if (isTRUE(allowEmptyFitRows)) {
        hasFitObs <- rowSums(is.finite(fitMat)) > 0L
        others <- others[
            colSums(is.na(values[hasFitObs, others, drop = FALSE])) > 0L
        ]
    } else {
        others <- others[colSums(is.na(values[, others, drop = FALSE])) > 0L]
    }
    labels <- .sampleLabels(values, seq_len(ncol(values)))
    failed <- integer()
    for (j in others) {
        runSeed <- if (!is.null(baseSeed)) {
            .sampleRunSeed(baseSeed, labels[j])
        }
        filled <- .withLocalSeed(runSeed, .imputeExtraColumn(
            values[, j], fitMat, imputeFn, extraFn,
            allowEmptyFitRows = allowEmptyFitRows,
            colName = labels[j]
        ))
        if (is.null(filled)) {
            failed <- c(failed, j)
        } else {
            out[, j] <- filled
        }
    }
    notImputed <- .sampleLabels(values, failed)
    aboveFailed <- if (!is.null(aboveLimit) && length(failed) > 0L) {
        aboveLimit[, failed, drop = FALSE]
    } else {
        NULL
    }
    .warnColumnsNotImputed(methodId, notImputed, aboveFailed)
    list(
        values = out,
        learned = list(
            nFitSamples = length(fitOn),
            nSamplesImputedSeparately = length(others) - length(failed),
            samplesNotImputed = notImputed
        )
    )
}

## Left-censored log-scale imputers via MsCoreUtils + imputeLCMD (Lazar C &
## Burger T, imputeLCMD: A Collection of Methods for Left-Censored Missing
## Data Imputation, doi:10.32614/CRAN.package.imputeLCMD; evaluated for
## metabolomics by Wei et al. 2018, doi:10.1038/s41598-017-19120-0).
## QRILC and MinDet work sample by sample: QRILC draws each sample's missing
## values from the left tail of a normal distribution whose mean and SD are
## estimated from that sample's observed quantiles; MinDet uses the q-th
## quantile of the sample's observed values.
.impQRILC <- function(
    values, fitOn = seq_len(ncol(values)), tuneSigma = 1.0
) {
    .requireBackend("imputeLCMD", "qrilc", "imputation")
    res <- .imputeFromFitOn(values, fitOn, "qrilc", function(mat) {
        .callBackend("imputeLCMD", "qrilc", MsCoreUtils::impute_matrix(
            mat, method = "QRILC", sigma = tuneSigma
        ))
    })
    res$learned$tuneSigma <- tuneSigma
    res
}

.impMinDet <- function(values, fitOn = seq_len(ncol(values)), q = 0.01) {
    .requireBackend("imputeLCMD", "minDet", "imputation")
    res <- .imputeFromFitOn(values, fitOn, "minDet", function(mat) {
        .callBackend("imputeLCMD", "minDet", MsCoreUtils::impute_matrix(
            mat, method = "MinDet", q = q
        ))
    })
    res$learned$q <- q
    res
}

## MinProb: each missing value is drawn from a normal distribution centered on
## the q-th quantile of its sample's observed values, with one SD for the
## whole matrix: `tuneSigma` times the median, over features observed in more
## than half of the samples, of the feature SD. The SD is learned from the
## `fitOn` samples (imputeLCMD computes it from every column it is given, so
## blanks would inflate it), and samples outside `fitOn` are drawn with that
## SD around their own quantile.
.minProbSD <- function(fitMat, tuneSigma) {
    enough <- rowMeans(!is.na(fitMat)) > 0.5
    featSD <- MatrixGenerics::rowSds(
        fitMat[enough, , drop = FALSE], na.rm = TRUE
    )
    stats::median(featSD, na.rm = TRUE) * tuneSigma
}

.impMinProb <- function(
    values, fitOn = seq_len(ncol(values)), q = 0.01, tuneSigma = 1.0
) {
    .requireBackend("imputeLCMD", "minProb", "imputation")
    backendFn <- function(mat) {
        out <- NULL
        utils::capture.output(
            out <- .callBackend("imputeLCMD", "minProb", {
                MsCoreUtils::impute_matrix(
                    mat, method = "MinProb", q = q, sigma = tuneSigma
                )
            })
        )
        out
    }
    drawColumn <- function(column, fitMat) {
        if (all(is.na(column))) {
            stop("no observed value to take the quantile from")
        }
        center <- stats::quantile(column, probs = q, na.rm = TRUE)
        stats::rnorm(
            length(column), mean = center, sd = .minProbSD(fitMat, tuneSigma)
        )
    }
    res <- .imputeFromFitOn(values, fitOn, "minProb", backendFn, drawColumn)
    res$learned <- c(
        res$learned,
        list(
            q = q, tuneSigma = tuneSigma,
            noiseSD = .minProbSD(values[, fitOn, drop = FALSE], tuneSigma)
        )
    )
    res
}

## k-Nearest Neighbors imputation (Troyanskaya et al. 2001,
## doi:10.1093/bioinformatics/17.6.520; Do et al. 2018,
## doi:10.1007/s11306-018-1420-2) with explicit orientation:
## MARGIN = 1L (neighbors across features) vs MARGIN = 2L (across samples).
## `impute::impute.knn()` refuses a matrix in which a sample (feature-wise
## form) or a feature (sample-wise form) has more than 80% missing values;
## that is checked on the `fitOn` samples before the backend runs.
.knnMaxMissing <- 0.8

.abortKnnAboveLimit <- function(
    methodId, bySample, labels, subAbove, nUnits
) {
    info <- .summarizeAboveLimit(subAbove)
    unitWord <- if (bySample) "sample(s)" else "feature(s)"
    fnName <- if (bySample) "filterSamples" else "filterFeatures"
    canDrop <- (nUnits - length(labels)) >= 2L
    advice <- if (canDrop) {
        sprintf(
            paste(
                "Exclude them explicitly with `%s(x, useQCFlags = FALSE,",
                "exclude = %s)` before `imputeMissing()`, or choose another",
                "method (`listMethods(\"imputation\", x)`)."
            ),
            fnName, .excludeAdviceArg(labels)
        )
    } else {
        paste(
            "Excluding them would leave too few to run kNN; these cells stay",
            "empty, so choose another method",
            "(`listMethods(\"imputation\", x)`)."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf("Can't impute with \"%s\".", methodId)),
            "x" = .cliLiteral(sprintf(
                paste(
                    "k-nearest-neighbor imputation (`impute`) refuses %s",
                    "with more than 80%% missing values among the samples it",
                    "learns from (%s); these include %s, which MastroLab",
                    "never fills and `qcMetrics()` counts as detected by",
                    "default, so plain `%s(x)` keeps them."
                ),
                unitWord, .formatExamples(labels),
                .aboveLimitCountText(info), fnName
            )),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_error_requirement"
    )
}

.checkKnnMissingness <- function(fitMat, methodId, margin, aboveFit = NULL) {
    bySample <- margin == 1L
    rate <- if (bySample) colMeans(is.na(fitMat)) else rowMeans(is.na(fitMat))
    tooSparse <- which(rate > .knnMaxMissing)
    if (length(tooSparse) == 0L) {
        return(invisible(TRUE))
    }
    labels <- if (bySample) {
        .sampleLabels(fitMat, tooSparse)
    } else {
        .orDefault(rownames(fitMat), as.character(seq_len(nrow(fitMat))))[
            tooSparse
        ]
    }
    subAbove <- if (!is.null(aboveFit)) {
        if (bySample) {
            aboveFit[, tooSparse, drop = FALSE]
        } else {
            aboveFit[tooSparse, , drop = FALSE]
        }
    } else {
        NULL
    }
    if (!is.null(subAbove) && any(subAbove)) {
        nUnits <- if (bySample) ncol(fitMat) else nrow(fitMat)
        .abortKnnAboveLimit(methodId, bySample, labels, subAbove, nUnits)
    }
    .mastroAbort(
        c(
            "Can't impute with {.val {methodId}}.",
            "x" = paste(
                "k-nearest-neighbor imputation ({.pkg impute}) refuses",
                if (bySample) "sample(s)" else "feature(s)",
                "with more than 80% missing values among the samples it",
                "learns from:",
                paste0(.cliLiteral(.formatExamples(labels)), ".")
            ),
            "i" = paste0(
                "Exclude them first with {.fn ",
                if (bySample) "filterSamples" else "filterFeatures", "}."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.knnFallbackColumnMeans <- function(x, imax) {
    xbar <- colMeans(x[!imax, , drop = FALSE], na.rm = TRUE)
    badBar <- !is.finite(xbar)
    if (any(badBar)) {
        allBar <- colMeans(x, na.rm = TRUE)
        xbar[badBar] <- allBar[badBar]
        badBar <- !is.finite(xbar)
        if (any(badBar)) {
            xbar[badBar] <- mean(x[!imax, , drop = FALSE], na.rm = TRUE)
        }
    }
    xbar
}

.abortKnnAllSparse <- function(methodId, margin) {
    bySample <- margin == 2L
    unitTxt <- if (bySample) "sample" else "feature"
    .mastroAbort(
        c(
            .cliLiteral(sprintf("Can't impute with \"%s\".", methodId)),
            "x" = .cliLiteral(sprintf(
                paste(
                    "Every %s in the imputation block exceeds 50%%",
                    "missingness, so no non-sparse neighbors exist for",
                    "k-nearest-neighbor or fallback mean imputation."
                ),
                unitTxt
            )),
            "i" = paste(
                "Use a single-value imputer that handles >50% missingness",
                "such as `imputeMissing(x, method = \"median\")` (see",
                "`listMethods(\"imputation\", x)`), or leave missing values",
                "unfilled with `imputeMissing(x, method = \"none\")`."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.imputeKnnNonSparse <- function(x, imax, methodId, margin, kSafe) {
    xSub <- x[!imax, , drop = FALSE]
    if (!anyNA(xSub)) {
        return(xSub)
    }
    if (nrow(xSub) < 2L) {
        xbarSub <- .knnFallbackColumnMeans(x, imax)
        mSub <- is.na(xSub)
        xSub[mSub] <- xbarSub[col(xSub)[mSub]]
        return(xSub)
    }
    subMat <- if (margin == 2L) t(xSub) else xSub
    kSub <- min(kSafe, nrow(xSub) - 1L)
    ## MsCoreUtils announces the margin at every call.
    subOut <- .callBackend("impute", methodId, suppressMessages(
        MsCoreUtils::impute_knn(
            subMat, MARGIN = margin, k = kSub, colmax = 1
        )
    ))
    if (margin == 2L) t(subOut) else subOut
}

.runImputeKnnSafe <- function(mat, methodId, margin, kSafe, sparseEnv) {
    x <- if (margin == 2L) t(mat) else mat
    imiss <- is.na(x)
    if (any(colSums(imiss) > .knnMaxMissing * nrow(x))) {
        .mastroAbort(
            .cliLiteral(sprintf(
                paste(
                    "A %s in the imputation block exceeds 80%% missingness",
                    "for \"%s\"."
                ),
                if (margin == 2L) "feature" else "sample", methodId
            )),
            class = "mastro_error_requirement"
        )
    }
    imax <- rowSums(imiss) > trunc(0.5 * ncol(x))
    if (all(imax)) {
        .abortKnnAllSparse(methodId, margin)
    }
    if (any(imax)) {
        uNames <- .orDefault(rownames(x), as.character(seq_len(nrow(x))))[imax]
        sparseEnv$ids <- unique(c(sparseEnv$ids, uNames))
    }
    outX <- x
    outX[!imax, ] <- .imputeKnnNonSparse(x, imax, methodId, margin, kSafe)
    outX[is.nan(outX)] <- NA_real_
    if (any(imax)) {
        xbar <- .knnFallbackColumnMeans(x, imax)
        for (r in which(imax)) {
            missCols <- imiss[r, ]
            outX[r, missCols] <- xbar[missCols]
        }
    }
    outX[is.nan(outX)] <- NA_real_
    out <- if (margin == 2L) t(outX) else outX
    dimnames(out) <- dimnames(mat)
    out
}

.warnKnnUnimputedUnits <- function(ids, methodId, margin) {
    if (length(ids) == 0L) {
        return(invisible(NULL))
    }
    byFeat <- margin == 2L
    unitTxt <- if (byFeat) "feature(s)" else "sample(s)"
    sparseTxt <- if (byFeat) "samples" else "features"
    fnName <- if (byFeat) "filterFeatures" else "filterSamples"
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "\"%s\" could not impute %d %s with no observed values",
                    "outside the sparse (>50%% missing) %s: %s."
                ),
                methodId, length(ids), unitTxt, sparseTxt,
                .formatExamples(ids)
            )),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Their missing cells stay `NA` in the imputed layer;",
                    "exclude them with `%s(x, useQCFlags = FALSE, exclude =",
                    "%s)` or use a single-value imputer such as",
                    "`imputeMissing(x, method = \"median\")` if later steps",
                    "need complete data."
                ),
                fnName, .excludeAdviceArg(ids)
            ))
        ),
        class = "mastro_warning_input"
    )
    invisible(NULL)
}

.checkKnnUnimputedFitOn <- function(res, fitOn, methodId, margin,
                                    aboveLimit = NULL) {
    fitOut <- res$values[, fitOn, drop = FALSE]
    remNA <- is.na(fitOut)
    if (!is.null(aboveLimit)) {
        remNA <- remNA & !aboveLimit[, fitOn, drop = FALSE]
    }
    if (!any(remNA)) {
        return(res)
    }
    if (margin == 2L) {
        rIds <- .orDefault(
            rownames(fitOut), as.character(seq_len(nrow(fitOut)))
        )
        badIds <- rIds[rowSums(remNA) > 0L]
        res$diagnostics$unimputedFeatures <- badIds
    } else {
        badIds <- .sampleLabels(fitOut, which(colSums(remNA) > 0L))
        res$diagnostics$unimputedSamples <- badIds
    }
    .warnKnnUnimputedUnits(badIds, methodId, margin)
    res
}

.warnKnnHighMissing <- function(ids, methodId, margin) {
    if (length(ids) == 0L) {
        return(invisible(NULL))
    }
    bySample <- margin == 2L
    unitTxt <- if (bySample) "sample(s)" else "feature(s)"
    meanTxt <- if (bySample) {
        "feature mean over the remaining samples"
    } else {
        "sample mean over the remaining features"
    }
    fnName <- if (bySample) "filterSamples" else "filterFeatures"
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%d active %s exceed 50%% missingness in \"%s\" and were",
                    "filled with the %s instead of k-nearest neighbors: %s."
                ),
                length(ids), unitTxt, methodId, meanTxt, .formatExamples(ids)
            )),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Exclude sparse %s before `imputeMissing()` with",
                    "`%s(x, useQCFlags = FALSE, exclude = %s)` or after",
                    "`qcMetrics(x)`."
                ),
                unitTxt, fnName, .excludeAdviceArg(ids)
            ))
        ),
        class = "mastro_warning_requirement"
    )
    invisible(NULL)
}

.impKnn <- function(values, fitOn, k, methodId, margin, aboveLimit = NULL) {
    .requireBackend("impute", methodId, "imputation")
    if (anyNA(values[, fitOn, drop = FALSE])) {
        aboveFit <- if (!is.null(aboveLimit)) {
            aboveLimit[, fitOn, drop = FALSE]
        } else {
            NULL
        }
        .checkKnnMissingness(
            values[, fitOn, drop = FALSE], methodId, margin, aboveFit
        )
    }
    sparseEnv <- new.env(parent = emptyenv())
    sparseEnv$ids <- character()
    res <- .imputeFromFitOn(values, fitOn, methodId, function(mat) {
        kSafe <- min(as.integer(k), max(1L, dim(mat)[margin] - 1L))
        .runImputeKnnSafe(mat, methodId, margin, kSafe, sparseEnv)
    }, aboveLimit = aboveLimit)
    .warnKnnHighMissing(sparseEnv$ids, methodId, margin)
    res <- .checkKnnUnimputedFitOn(res, fitOn, methodId, margin, aboveLimit)
    nUnits <- if (margin == 1L) nrow(values) else length(fitOn)
    res$learned$k <- min(as.integer(k), max(1L, nUnits - 1L))
    res$learned$margin <- if (margin == 1L) "feature" else "sample"
    res
}

.impKnnFeature <- function(
    values, fitOn = seq_len(ncol(values)), k = 10L, aboveLimit = NULL
) {
    .impKnn(values, fitOn, k, methodId = "knnFeature", margin = 1L,
            aboveLimit = aboveLimit)
}

.impKnnSample <- function(
    values, fitOn = seq_len(ncol(values)), k = 10L, aboveLimit = NULL
) {
    .impKnn(values, fitOn, k, methodId = "knnSample", margin = 2L,
            aboveLimit = aboveLimit)
}

## missForest from version 1.6 grows its forests with ranger, which uses two
## threads unless told otherwise. One thread here: MastroLab parallelizes only
## through the `BPPARAM` of the assessment functions. ranger seeds each tree,
## so the values do not depend on the number of threads. Earlier missForest
## versions grow them serially with randomForest and have no such argument.
.missForestThreadArgs <- function() {
    if ("num.threads" %in% names(formals(missForest::missForest))) {
        return(list(num.threads = 1L))
    }
    list()
}

.abortRfTooFewFeatures <- function(mat, keepRows, aboveFit = NULL) {
    bad <- which(!keepRows)
    nms <- .orDefault(rownames(mat), as.character(seq_len(nrow(mat))))[bad]
    hasFitAbove <- !is.null(aboveFit) && length(bad) > 0L &&
        identical(dim(aboveFit), dim(mat))
    subAbove <- if (hasFitAbove) aboveFit[bad, , drop = FALSE] else NULL
    if (!is.null(subAbove) && any(subAbove)) {
        info <- .summarizeAboveLimit(subAbove)
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Can't impute with \"rf\": fewer than 2 active",
                        "features have observed values (%d feature(s) with",
                        "0 observed values: %s)."
                    ),
                    length(bad), .formatExamples(nms)
                )),
                "x" = .cliLiteral(sprintf(
                    paste(
                        "%s (%s) in the fitting samples are never filled by",
                        "MastroLab and are counted as detected by",
                        "`qcMetrics()` by default, so plain",
                        "`filterFeatures(x)` keeps them; random-forest",
                        "imputation (`missForest`) predicts each feature from",
                        "the remaining features and needs at least 2 features",
                        "with observed values."
                    ),
                    .aboveLimitCountText(info), .formatExamples(info$features)
                )),
                "i" = .cliLiteral(paste(
                    "Excluding those feature(s) would leave fewer than 2",
                    "active features with observed values; these cells stay",
                    "empty, so choose another method",
                    "(`listMethods(\"imputation\", x)`)."
                ))
            ),
            class = "mastro_error_requirement"
        )
    }
    headMsg <- if (length(bad) > 0L) {
        .cliLiteral(sprintf(
            paste(
                "Can't impute with \"rf\": fewer than 2 active features have",
                "observed values (%d feature(s) with 0 observed values: %s)."
            ),
            length(bad), .formatExamples(nms)
        ))
    } else {
        paste(
            "Can't impute with {.val rf}: fewer than 2 active features have",
            "observed values."
        )
    }
    .mastroAbort(
        c(
            headMsg,
            "x" = paste(
                "Random-forest imputation ({.pkg missForest}) predicts each",
                "feature from the remaining features and needs at least 2",
                "features with observed values."
            ),
            "i" = paste(
                "Choose a method that does not predict across features with",
                "{.code listMethods(\"imputation\", x)}."
            )
        ),
        class = "mastro_error_requirement"
    )
}

## Runs `missForest` on the rows of `mat` that carry at least one finite value
## and maps the imputed rows back into a `dim(mat)` matrix with any all-NA rows
## left `NA_real_`. Without this, `missForest` drops all-NA columns of `t(mat)`
## and returns a shorter matrix, shifting imputed values across features.
.runMissForest <- function(mat, maxiter, ntree, aboveFit = NULL) {
    keepRows <- rowSums(is.finite(mat)) > 0L
    if (sum(keepRows) < 2L) {
        .abortRfTooFewFeatures(mat, keepRows, aboveFit)
    }
    if (all(keepRows)) {
        rfFit <- .callBackend("missForest", "rf", do.call(
            missForest::missForest,
            c(list(
                xmis = t(mat),
                maxiter = as.integer(maxiter),
                ntree = as.integer(ntree),
                verbose = FALSE
            ), .missForestThreadArgs())
        ))
        impMat <- t(rfFit$ximp)
        .checkFillShape(mat, impMat)
        return(list(values = impMat, oobError = rfFit$OOBerror))
    }
    subMat <- mat[keepRows, , drop = FALSE]
    out <- mat
    oobError <- NULL
    if (anyNA(subMat)) {
        rfFit <- .callBackend("missForest", "rf", do.call(
            missForest::missForest,
            c(list(
                xmis = t(subMat),
                maxiter = as.integer(maxiter),
                ntree = as.integer(ntree),
                verbose = FALSE
            ), .missForestThreadArgs())
        ))
        impSub <- t(rfFit$ximp)
        .checkFillShape(subMat, impSub)
        out[keepRows, ] <- impSub
        oobError <- rfFit$OOBerror
    }
    out[!keepRows, ] <- NA_real_
    list(values = out, oobError = oobError)
}

## Iterative Random Forest imputation (Stekhoven & Bühlmann 2012,
## doi:10.1093/bioinformatics/btr597; Kokla et al. 2019,
## doi:10.1186/s12859-019-3110-0) via missForest. The forests are grown on the
## `fitOn` samples; every other sample with missing values needs its own
## missForest run on the `fitOn` samples plus that sample.
.impRF <- function(
    values, fitOn = seq_len(ncol(values)), maxiter = 10L, ntree = 100L,
    aboveLimit = NULL
) {
    .requireBackend("missForest", "rf", "imputation")
    oob <- new.env(parent = emptyenv())
    aboveFit <- if (!is.null(aboveLimit)) {
        aboveLimit[, fitOn, drop = FALSE]
    } else {
        NULL
    }
    res <- .imputeFromFitOn(values, fitOn, "rf", function(mat) {
        isFit <- ncol(mat) == length(fitOn)
        rfRun <- .runMissForest(
            mat, maxiter = maxiter, ntree = ntree,
            aboveFit = if (isFit) aboveFit else NULL
        )
        if (isFit) {
            oob$error <- rfRun$oobError
        }
        rfRun$values
    }, seedPerSample = TRUE, aboveLimit = aboveLimit, allowEmptyFitRows = TRUE)
    res$learned <- c(res$learned, list(oobError = oob$error, ntree = ntree))
    res
}

## Subspace PCA imputers (Oba et al. 2003, doi:10.1093/bioinformatics/btg287;
## Stacklies et al. 2007, doi:10.1093/bioinformatics/btm069) via pcaMethods.
.abortPcaSubspaceAboveLimit <- function(methodId, bad, nms, nRows, subAbove) {
    info <- .summarizeAboveLimit(subAbove)
    canDrop <- (nRows - length(bad)) >= 2L
    advice <- if (canDrop) {
        sprintf(
            paste(
                "Exclude those feature(s) explicitly with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` before `imputeMissing()`,",
                "or choose another method (`listMethods(\"imputation\", x)`)."
            ),
            .excludeAdviceArg(nms)
        )
    } else {
        paste(
            "Excluding those feature(s) would leave too few active features;",
            "these cells stay empty, so choose another method",
            "(`listMethods(\"imputation\", x)`)."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Cannot impute %d feature(s) with 0 observed study values",
                    "using \"%s\": %s."
                ),
                length(bad), methodId, .formatExamples(nms)
            )),
            "x" = .cliLiteral(sprintf(
                paste(
                    "%s (%s) in the fitting samples are never filled by",
                    "MastroLab and are counted as detected by `qcMetrics()`",
                    "by default, so plain `filterFeatures(x)` keeps them;",
                    "`pcaMethods` refuses all-missing features."
                ),
                .aboveLimitCountText(info), .formatExamples(info$features)
            )),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_error_assumption"
    )
}

.impPcaSubspace <- function(
    values, fitOn, pcaMethod, methodId, nPcs = 3L, aboveLimit = NULL
) {
    .requireBackend("pcaMethods", methodId, "imputation")
    nPcsFor <- function(mat) {
        min(as.integer(nPcs), max(1L, min(dim(mat)) - 1L))
    }
    res <- .imputeFromFitOn(values, fitOn, methodId, function(mat) {
        pcFit <- tryCatch(
            .callBackend("pcaMethods", methodId, pcaMethods::pca(
                object = t(mat),
                method = pcaMethod,
                nPcs = nPcsFor(mat),
                scale = "none",
                center = TRUE,
                verbose = FALSE
            )),
            error = function(e) {
                if (!is.null(aboveLimit) && ncol(mat) == length(fitOn)) {
                    bad <- which(rowSums(!is.na(mat)) == 0L)
                    if (length(bad) > 0L) {
                        subAbove <- aboveLimit[bad, fitOn, drop = FALSE]
                        if (any(subAbove)) {
                            nms <- .orDefault(
                                rownames(mat), as.character(seq_len(nrow(mat)))
                            )[bad]
                            .abortPcaSubspaceAboveLimit(
                                methodId, bad, nms, nrow(mat), subAbove
                            )
                        }
                    }
                }
                stop(e)
            }
        )
        t(pcaMethods::completeObs(pcFit))
    }, aboveLimit = aboveLimit)
    res$learned$nPcs <- nPcsFor(values[, fitOn, drop = FALSE])
    res$learned$pcaMethod <- pcaMethod
    res
}

.impBPCA <- function(
    values, fitOn = seq_len(ncol(values)), nPcs = 3L, aboveLimit = NULL
) {
    .impPcaSubspace(
        values, fitOn, pcaMethod = "bpca", methodId = "bpca", nPcs = nPcs,
        aboveLimit = aboveLimit
    )
}

.impPPCA <- function(
    values, fitOn = seq_len(ncol(values)), nPcs = 3L, aboveLimit = NULL
) {
    .impPcaSubspace(
        values, fitOn, pcaMethod = "ppca", methodId = "ppca", nPcs = nPcs,
        aboveLimit = aboveLimit
    )
}

.impSVD <- function(
    values, fitOn = seq_len(ncol(values)), nPcs = 3L, aboveLimit = NULL
) {
    .impPcaSubspace(
        values, fitOn, pcaMethod = "svdImpute", methodId = "svd", nPcs = nPcs,
        aboveLimit = aboveLimit
    )
}

.impNIPALS <- function(
    values, fitOn = seq_len(ncol(values)), nPcs = 3L, aboveLimit = NULL
) {
    .impPcaSubspace(
        values, fitOn, pcaMethod = "nipals", methodId = "nipals", nPcs = nPcs,
        aboveLimit = aboveLimit
    )
}

.resolveHybridSubSpec <- function(subMethod) {
    if (identical(subMethod, "hybrid")) {
        .mastroAbort(
            paste(
                "`mar` and `mnar` sub-methods of `hybrid` imputation cannot",
                "themselves be `\"hybrid\"`."
            ),
            class = "mastro_error_input"
        )
    }
    subSpec <- .method("imputation", subMethod)
    if (length(subSpec$package) > 0L) {
        .requireBackend(subSpec$package, subSpec$id, "imputation")
    }
    if (identical(subSpec$scale, "linear") && is.null(subSpec$logForm)) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Hybrid sub-method \"%s\" cannot run on log data.", subMethod
            ))
        )
    }
    subSpec
}

.runSubImputerOnLog <- function(
    subMat, fitOn, subMethod, logBase = 2, halfMinSpec = NULL,
    aboveLimit = NULL
) {
    if (nrow(subMat) == 0L || !anyNA(subMat)) {
        return(subMat)
    }
    subSpec <- .resolveHybridSubSpec(subMethod)
    wFn <- .lookupSpecWorker(subSpec, !is.null(subSpec$logForm))
    fitSub <- intersect(fitOn, seq_len(ncol(subMat)))
    if (length(fitSub) == 0L) {
        fitSub <- seq_len(ncol(subMat))
    }
    wFormals <- names(formals(wFn))
    callArgs <- list(subMat, fitOn = fitSub)
    if ("logBase" %in% wFormals) {
        callArgs$logBase <- logBase
    }
    if ("halfMinSpec" %in% wFormals) {
        callArgs$halfMinSpec <- halfMinSpec
    }
    if ("aboveLimit" %in% wFormals && !is.null(aboveLimit)) {
        callArgs$aboveLimit <- aboveLimit
    }
    do.call(wFn, callArgs)$values
}

.hybridApplyPartition <- function(
    values, rowMask, fitOn, subMethod, logBase, halfMinSpec, aboveLimit
) {
    rowWise <- c("halfMin", "min", "median", "mean")
    if (subMethod %in% rowWise) {
        subAbove <- if (!is.null(aboveLimit)) {
            aboveLimit[rowMask, , drop = FALSE]
        } else {
            NULL
        }
        return(.runSubImputerOnLog(
            values[rowMask, , drop = FALSE], fitOn, subMethod,
            logBase, halfMinSpec, subAbove
        ))
    }
    fullOut <- .runSubImputerOnLog(
        values, fitOn, subMethod, logBase, halfMinSpec, aboveLimit
    )
    fullOut[rowMask, , drop = FALSE]
}

## Two-step mechanism-aware MAR + MNAR imputation (Dekermanjian et al. 2022,
## doi:10.1186/s12859-022-04659-1; hybrid strategies were suggested by Lazar
## et al. 2016, doi:10.1021/acs.jproteome.5b00981): splits incomplete features
## into MAR (`randna = TRUE`) vs low-abundance MNAR (`randna = FALSE`) and
## applies dedicated MAR and MNAR imputers. `logBase` is the base of the log
## layer, handed on to sub-imputers whose log form depends on it.
.impHybrid <- function(
    values,
    fitOn = seq_len(ncol(values)),
    mar = "median",
    mnar = "halfMin",
    mnarQuantile = 0.30,
    randna = NULL,
    logBase = 2,
    halfMinSpec = NULL,
    aboveLimit = NULL
) {
    .resolveHybridSubSpec(mar)
    .resolveHybridSubSpec(mnar)
    if (!is.null(randna)) {
        validRandna <- is.logical(randna) &&
            length(randna) == nrow(values) &&
            !anyNA(randna)
        if (!validRandna) {
            .mastroAbort(paste(
                "`randna` must be a non-NA logical vector with one entry",
                "per active feature."
            ))
        }
        isMar <- randna
    } else {
        means <- rowMeans(values[, fitOn, drop = FALSE], na.rm = TRUE)
        cutoff <- stats::quantile(means, probs = mnarQuantile, na.rm = TRUE)
        isMar <- is.finite(means) & (means > cutoff)
    }
    ## Run cross-feature/sample-distribution sub-imputers on the full active
    ## matrix (Lazar et al. 2016) while running row-wise summary sub-imputers
    ## strictly on their assigned partition.
    out <- values
    if (any(isMar) && anyNA(values[isMar, , drop = FALSE])) {
        out[isMar, ] <- .hybridApplyPartition(
            values, isMar, fitOn, mar, logBase, halfMinSpec, aboveLimit
        )
    }
    if (any(!isMar) && anyNA(values[!isMar, , drop = FALSE])) {
        out[!isMar, ] <- .hybridApplyPartition(
            values, !isMar, fitOn, mnar, logBase, halfMinSpec, aboveLimit
        )
    }
    list(
        values = out,
        learned = list(
            mar = mar,
            mnar = mnar,
            nMarFeatures = sum(isMar),
            nMnarFeatures = sum(!isMar)
        )
    )
}

## The layer where the log scale of `layer` began: walking up the lineage
## while the parent is on a log scale too.
.logOriginRow <- function(full, layer) {
    row <- full[match(layer, full$name), , drop = FALSE]
    repeat {
        parentIdx <- match(row$parent, full$name)
        parentLog <- !is.na(parentIdx) &&
            full$scale[parentIdx] %in% .logLikeScales
        if (!parentLog) {
            return(row)
        }
        row <- full[parentIdx, , drop = FALSE]
    }
}

## A log form that subtracts log_b(2) (half-minimum, and `hybrid`, which
## hands the base to its half-minimum step) needs the base of the layer
## (`.needsUnrecordedLogBase()`, the rule `listMethods()` applies too). When
## it is not recorded, this refuses before the run with advice the user can
## follow: declare the base of the layer they imported or declared, or, when
## a MastroLab transformation made the log scale without one base (VSN), impute
## before it or use a method that needs no base. No base is guessed.
.checkImputeLogBase <- function(x, spec, resolved) {
    full <- .fullLayerTable(x)
    if (!.needsUnrecordedLogBase(full, resolved$layer, resolved$worker, spec)) {
        return(invisible(TRUE))
    }
    advice <- .logBaseAdvice(.logOriginRow(full, resolved$layer))
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "Can't impute layer \"%s\" with %s (\"%s\").",
                resolved$layer, spec$label, spec$id
            )),
            "x" = paste(
                "Its log-scale form uses the base b of the layer's logarithm",
                "(half-minimum subtracts log_b(2) from the minimum).",
                .cliLiteral(advice$why)
            ),
            "i" = .cliLiteral(advice$fix)
        ),
        class = "mastro_error_requirement"
    )
}

## `hybrid` runs on log values and hands its MAR and MNAR steps to their
## log-scale forms (half-minimum has one). On values that are not a plain
## logarithm (glog, VSN, CLR, ALR) such a form is an approximation, as for
## any step (`.warnApproximateLogForm()`): warned once and recorded through
## `resolved$approxLogForm`.
.noteHybridLogForms <- function(x, spec, resolved, args) {
    if (!identical(spec$id, "hybrid")) {
        return(resolved)
    }
    dflt <- formals(spec$worker)
    subs <- c(
        if (is.null(args$mar)) dflt$mar else args$mar,
        if (is.null(args$mnar)) dflt$mnar else args$mnar
    )
    withForm <- Filter(function(id) {
        !is.null(.method("imputation", id)$logForm)
    }, unique(subs))
    approx <- .nonPlainLogSetter(x, resolved$layer)
    exactGlogHalfMin <- identical(approx, "glog") &&
        all(withForm == "halfMin") &&
        identical(.resolveHalfMinSpec(x, resolved$layer)$kind, "glog")
    if (length(withForm) == 0L || is.na(approx) || exactGlogHalfMin) {
        return(resolved)
    }
    subSpec <- .method("imputation", withForm[1L])
    .warnApproximateLogForm(
        subSpec, resolved$layer, approx,
        sprintf("%s within hybrid imputation", subSpec$label)
    )
    resolved$approxLogForm <- approx
    resolved
}

## Why the base is unknown and what to do, from the layer where the log scale
## began. A layer a MastroLab step made is never offered to `declareLayer()`:
## inside a pipeline it is an intermediate layer the user does not hold.
.logBaseAdvice <- function(origin) {
    if (!origin$step %in% .validSteps) {
        return(list(
            why = paste(
                "Its log base was not given when it was declared or",
                "imported."
            ),
            fix = sprintf(
                paste(
                    "Declare the base of layer \"%s\" (layers made from it",
                    "take it over): `x <- declareLayer(x, \"%s\", scale =",
                    "\"%s\", logBase = 2)` for log2 values."
                ),
                origin$name, origin$name, origin$scale
            )
        ))
    }
    verbName <- unname(.stepToVerbMap[origin$step])
    list(
        why = sprintf(
            paste(
                "It holds values from `%s(method = \"%s\")`, which are not",
                "logarithms of one recorded base."
            ),
            verbName, origin$method
        ),
        fix = sprintf(
            paste(
                "Impute before `%s()` (on its input layer), or use a method",
                "that needs no base, e.g. `method = \"min\"`."
            ),
            verbName
        )
    )
}

.warnUnfilteredHighMissing <- function(x, fromLayer, qcSamples = NULL) {
    prov <- provenance(x)
    if ("filterFeatures" %in% prov$verb) {
        return(invisible(NULL))
    }
    actFeat <- .activeFeatures(x)
    studyCols <- .selectSampleMask(x, "study", qcSamples = qcSamples)
    if (!any(actFeat) || !any(studyCols)) {
        return(invisible(NULL))
    }
    mat <- SummarizedExperiment::assay(x, fromLayer)[
        actFeat, studyCols, drop = FALSE
    ]
    missRate <- rowMeans(is.na(mat))
    sparseIdx <- which(missRate > 0.50)
    nSparse <- length(sparseIdx)
    if (nSparse > 0L) {
        above <- .aboveLimitMask(x, fromLayer, actFeat, studyCols)
        subAbove <- if (!is.null(above)) {
            above[sparseIdx, , drop = FALSE]
        } else {
            NULL
        }
        if (!is.null(subAbove) && any(subAbove)) {
            info <- .summarizeAboveLimit(subAbove)
            otherRate <- rowMeans(
                is.na(mat[sparseIdx, , drop = FALSE]) & !subAbove
            )
            advice <- if (all(otherRate <= 0.50)) {
                sprintf(
                    paste(
                        "Exclude those feature(s) explicitly with",
                        "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`",
                        "if you do not want them in the layer."
                    ),
                    .excludeAdviceArg(info$features)
                )
            } else {
                sprintf(
                    paste(
                        "Run `filterFeatures(x)` for the other sparse",
                        "feature(s), and exclude above-limit feature(s)",
                        "explicitly with `filterFeatures(x,",
                        "useQCFlags = FALSE, exclude = %s)` if needed."
                    ),
                    .excludeAdviceArg(info$features)
                )
            }
            .mastroWarn(
                c(
                    .cliLiteral(sprintf(
                        paste(
                            "%d active feature(s) exceed 50%% missingness",
                            "before imputation, including %s (%s)."
                        ),
                        nSparse, .aboveLimitCountText(info),
                        .formatExamples(info$features)
                    )),
                    "x" = paste(
                        "MastroLab never fills values above the upper limit",
                        "and `qcMetrics()` counts them as detected by default,",
                        "so plain `filterFeatures(x)` keeps them."
                    ),
                    "i" = .cliLiteral(advice)
                ),
                class = "mastro_warning_order"
            )
            return(invisible(NULL))
        }
        .mastroWarn(
            c(
                sprintf(
                    paste(
                        "%d active feature(s) exceed 50%% missingness",
                        "before imputation."
                    ),
                    nSparse
                ),
                "i" = paste(
                    "Filter sparse features via `filterFeatures(x)` before",
                    "`imputeMissing()` (Schiffman et al. 2019)."
                )
            ),
            class = "mastro_warning_order"
        )
    }
}

## ---- Gaps recorded above the upper limit of quantification ------------

## No imputation method fills a gap recorded "aboveLOQ" in `valueStatus`:
## its value is known only to exceed the upper limit, and a fill would
## contradict that. Every method runs on the matrix and restores those cells
## to NA afterwards. Because QRILC estimates each sample's distribution from
## its missing share, QRILC (and the hybrid method when using QRILC)
## temporarily substitutes the largest observed value of the feature among the
## fitting samples (leaving features without an observed value as NA) and
## restores those cells to NA afterwards, reducing distortion of other imputed
## values. Only the input to imputeLCMD is adjusted.

## The gaps of layer `from` recorded "aboveLOQ" among the active cells, as a
## logical matrix with the dimensions of `x`; NULL when there are none. A
## labeled cell that holds a number in the layer is not a gap (a record that
## came through `asMastro()` is not compared with the values).
.aboveLimitMatrix <- function(x, from) {
    status <- as.matrix(.valueStatusOf(x))
    above <- status == "aboveLOQ" &
        is.na(as.matrix(SummarizedExperiment::assay(x, from)))
    above[!.activeFeatures(x), ] <- FALSE
    above[, !.activeSamples(x)] <- FALSE
    if (!any(above)) NULL else above
}

## Active feature names whose active study cells are all recorded "aboveLOQ"
## gaps in the input layer. Plain all-NA features without the "aboveLOQ" mark
## are not included.
.allStudyAboveLimitFeatures <- function(x, above, qcSamples = NULL) {
    if (is.null(above)) {
        return(character())
    }
    actFeat <- .activeFeatures(x)
    studyCols <- .selectSampleMask(x, "study", qcSamples = qcSamples) &
        .activeSamples(x)
    if (!any(actFeat) || !any(studyCols)) {
        return(character())
    }
    nStudy <- sum(studyCols)
    allAbove <- rowSums(above[actFeat, studyCols, drop = FALSE]) == nStudy
    rownames(x)[actFeat][allAbove]
}

## Active feature names with zero observed (non-NA) values in `fitOnIdx`,
## excluding features already recorded in `excludeFeats` (all active study
## cells recorded "aboveLOQ").
.allEmptyFitFeatures <- function(
    x, layerName, fitOnIdx, excludeFeats = character()
) {
    actFeat <- .activeFeatures(x)
    if (!any(actFeat) || length(fitOnIdx) == 0L) {
        return(character())
    }
    actSampIdx <- which(.activeSamples(x))
    fitCols <- actSampIdx[fitOnIdx]
    mat <- SummarizedExperiment::assay(x, layerName)[
        actFeat, fitCols, drop = FALSE
    ]
    allNA <- rowSums(!is.na(mat)) == 0L
    setdiff(rownames(x)[actFeat][allNA], excludeFeats)
}

.subsetImputeRandna <- function(randna, keep, nRows) {
    if (is.logical(randna) && length(randna) == nRows && !anyNA(randna)) {
        return(randna[keep])
    }
    randna
}

## Wraps an imputation worker so features in `skippedFeats` (all active study
## cells recorded "aboveLOQ", or zero observed values in `fitOn`) are skipped
## and returned with their input cells.
.withSkipAllAboveFeatures <- function(worker, skippedFeats, specId) {
    wrapped <- function() {
        a <- as.list(environment())
        rNames <- rownames(a$values)
        skipRows <- !is.null(rNames) & rNames %in% skippedFeats
        if (!any(skipRows)) {
            return(do.call(worker, a))
        }
        orig <- a$values
        keepRows <- !skipRows
        if (!any(keepRows)) {
            return(list(values = orig, learned = list()))
        }
        fitCols <- if (is.null(a$fitOn)) seq_len(ncol(orig)) else a$fitOn
        rfTooFew <- identical(specId, "rf") && sum(keepRows) < 2L &&
            anyNA(orig[keepRows, fitCols, drop = FALSE])
        if (rfTooFew) {
            res <- do.call(worker, a)
            res$values[skipRows, ] <- orig[skipRows, , drop = FALSE]
            return(res)
        }
        a$values <- orig[keepRows, , drop = FALSE]
        if (!is.null(a$aboveLimit)) {
            a$aboveLimit <- a$aboveLimit[keepRows, , drop = FALSE]
        }
        if (!is.null(a$randna)) {
            a$randna <- .subsetImputeRandna(a$randna, keepRows, nrow(orig))
        }
        res <- do.call(worker, a)
        out <- orig
        out[keepRows, ] <- res$values
        res$values <- out
        res
    }
    formals(wrapped) <- formals(worker)
    wrapped
}

## TRUE for QRILC, and for the hybrid method when either of its steps is
## QRILC (the methods that get the stand-in).
.usesQRILC <- function(spec, args) {
    if (identical(spec$id, "qrilc")) {
        return(TRUE)
    }
    if (!identical(spec$id, "hybrid")) {
        return(FALSE)
    }
    dflt <- formals(spec$worker)
    subs <- c(
        if (is.null(args$mar)) dflt$mar else args$mar,
        if (is.null(args$mnar)) dflt$mnar else args$mnar
    )
    "qrilc" %in% subs
}

## `values` with each cell of `above` (same dimensions) set to the largest
## observed value of its row among `fitOn` samples; a row without an observed
## `fitOn` value keeps it as NA so out-of-sample columns never leak.
.aboveLimitStandIn <- function(values, above, fitOn = seq_len(ncol(values))) {
    fitCols <- if (is.null(fitOn)) seq_len(ncol(values)) else fitOn
    for (r in which(rowSums(above) > 0L)) {
        rowFit <- values[r, fitCols]
        obs <- rowFit[!is.na(rowFit)]
        if (length(obs) > 0L) {
            values[r, above[r, ]] <- max(obs)
        }
    }
    values
}

## The worker with the stand-in put into the matrix it reads; `above` has
## the dimensions and names of the object, and the matrix the worker gets
## carries the names of its features and samples.
.withAboveLimitStandIn <- function(worker, above) {
    wrapped <- function() {
        a <- as.list(environment())
        sub <- above[rownames(a$values), colnames(a$values), drop = FALSE]
        a$values <- .aboveLimitStandIn(a$values, sub, fitOn = a$fitOn)
        do.call(worker, a)
    }
    formals(wrapped) <- formals(worker)
    wrapped
}

## Active non-blank samples that have zero finite values across active features
## (and no active `"aboveLOQ"` detections). Returns empty when every active
## feature is already completely missing (or already skipped by all-empty /
## all-aboveLOQ feature rules) so feature-level warnings handle it alone.
.allEmptyActiveSamples <- function(
    x, layerName, allSkipped = character(), above = NULL
) {
    actF <- .activeFeatures(x)
    actS <- .activeSamples(x)
    if (!any(actF) || !any(actS)) {
        return(character())
    }
    if (length(allSkipped) > 0L && all(rownames(x)[actF] %in% allSkipped)) {
        return(character())
    }
    mat <- SummarizedExperiment::assay(x, layerName)[actF, actS, drop = FALSE]
    if (all(!is.finite(mat))) {
        return(character())
    }
    hasAbove <- if (!is.null(above)) {
        colSums(above[actF, actS, drop = FALSE]) > 0L
    } else {
        rep(FALSE, sum(actS))
    }
    nonBlank <- .selectSampleMask(x, "nonBlank")[actS]
    emptyCols <- (colSums(is.finite(mat)) == 0L) & !hasAbove & nonBlank
    colnames(x)[actS][emptyCols]
}

.subsetEmptySampleArgs <- function(a, keepCols, origCols) {
    a$values <- a$values[, keepCols, drop = FALSE]
    if (!is.null(a$fitOn)) {
        fitOrig <- rep(FALSE, origCols)
        fitOrig[a$fitOn] <- TRUE
        a$fitOn <- which(fitOrig[keepCols])
    }
    if (!is.null(a$aboveLimit)) {
        a$aboveLimit <- a$aboveLimit[, keepCols, drop = FALSE]
    }
    perCol <- c("sampleRoles", "batchVec", "groupVec", "injectionOrder")
    for (nm in intersect(perCol, names(a))) {
        if (!is.null(a[[nm]]) && length(a[[nm]]) == origCols) {
            a[[nm]] <- a[[nm]][keepCols]
        }
    }
    a
}

.withSkipEmptySamples <- function(worker, emptySamples) {
    wrapped <- function() {
        a <- as.list(environment())
        cNames <- colnames(a$values)
        skipCols <- !is.null(cNames) & cNames %in% emptySamples
        if (!any(skipCols)) {
            return(do.call(worker, a))
        }
        orig <- a$values
        keepCols <- !skipCols
        if (!any(keepCols)) {
            return(list(values = orig, learned = list()))
        }
        subArgs <- .subsetEmptySampleArgs(a, keepCols, ncol(orig))
        if (!is.null(subArgs$fitOn) && length(subArgs$fitOn) == 0L) {
            return(list(values = orig, learned = list()))
        }
        res <- do.call(worker, subArgs)
        out <- orig
        out[, keepCols] <- res$values
        out[, skipCols] <- NA_real_
        res$values <- out
        res
    }
    formals(wrapped) <- formals(worker)
    wrapped
}

## Wraps an imputation worker with the QRILC above-limit stand-in, row
## skipping for all-aboveLOQ/all-empty features, and column skipping for
## completely empty active non-blank samples.
.wrapImputeWorker <- function(
    worker, spec, args, above, allSkipped, emptySamples = character()
) {
    if (identical(spec$id, "none")) {
        return(worker)
    }
    if (!is.null(above) && .usesQRILC(spec, args)) {
        worker <- .withAboveLimitStandIn(worker, above)
    }
    if (length(emptySamples) > 0L) {
        worker <- .withSkipEmptySamples(worker, emptySamples)
    }
    if (length(allSkipped) > 0L) {
        worker <- .withSkipAllAboveFeatures(worker, allSkipped, spec$id)
    }
    worker
}

## What `.applyStep()` needs for an imputation step: above-limit gaps, features
## with zero observed values in `fitOn`, empty active non-blank samples, and
## the wrapped worker; NULL when there is nothing to keep empty or skip.
.prepareAboveLimit <- function(
    x, step, spec, resolved, args, fitOn = NULL, qcSamples = NULL
) {
    if (!identical(step, "imputation")) {
        return(NULL)
    }
    fitTarget <- if (is.null(fitOn)) spec$fitOn else fitOn
    fitOnIdx <- .resolveFitOn(x, fitOn = fitTarget, qcSamples = qcSamples)
    above <- .aboveLimitMatrix(x, resolved$layer)
    skippedFeats <- .allStudyAboveLimitFeatures(
        x, above, qcSamples = qcSamples
    )
    emptyFeats <- .allEmptyFitFeatures(
        x, resolved$layer, fitOnIdx, excludeFeats = skippedFeats
    )
    allSkipped <- unique(c(skippedFeats, emptyFeats))
    emptySamples <- if (identical(spec$id, "none")) {
        character()
    } else {
        .allEmptyActiveSamples(
            x, resolved$layer, allSkipped = allSkipped, above = above
        )
    }
    hasAny <- !is.null(above) || length(emptyFeats) > 0L ||
        length(emptySamples) > 0L
    if (!hasAny) {
        return(NULL)
    }
    if (identical(spec$id, "none") && length(allSkipped) == 0L) {
        return(NULL)
    }
    worker <- .wrapImputeWorker(
        resolved$worker, spec, args, above, allSkipped,
        emptySamples = emptySamples
    )
    list(
        above = above, worker = worker,
        skippedFeats = skippedFeats, emptyFeats = emptyFeats,
        emptySamples = emptySamples
    )
}

.warnEmptyImputeSamples <- function(emptySamples) {
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Skipped %d sample(s) with no measured values across",
                    "active features: %s."
                ),
                length(emptySamples), .formatExamples(emptySamples)
            )),
            "!" = paste(
                "Filling an empty sample fabricates a complete profile from",
                "other samples and can place it spuriously inside models."
            ),
            "i" = paste(
                "Their cells stay `NA` in the imputed layer; exclude empty",
                "samples with {.fn filterSamples} before downstream modeling."
            )
        ),
        class = "mastro_warning_input"
    )
}

## Empties any above-limit gaps of the worker's result again, records skipped
## above-limit/empty features and empty samples in diagnostics, and warns.
.emptyAboveLimitCells <- function(run, lim, featureIds) {
    if (is.null(lim)) {
        return(run)
    }
    hasAbove <- !is.null(lim$above)
    nCells <- 0L
    feats <- character()
    skipped <- character()
    if (hasAbove) {
        sub <- lim$above[run$actFeat, run$actSamp, drop = FALSE]
        vals <- run$workerRes$values
        vals[sub] <- NA_real_
        run$workerRes$values <- vals
        nCells <- as.integer(sum(sub))
        feats <- featureIds[run$actFeat][rowSums(sub) > 0L]
        skipped <- intersect(lim$skippedFeats, featureIds[run$actFeat])
        run$workerRes$diagnostics$aboveLimitCells <- nCells
        run$workerRes$diagnostics$aboveLimitFeatures <- length(feats)
        if (length(skipped) > 0L) {
            run$workerRes$diagnostics$skippedAboveLimitFeatures <- skipped
        }
    }
    skippedEmpty <- intersect(lim$emptyFeats, featureIds[run$actFeat])
    if (length(skippedEmpty) > 0L) {
        run$workerRes$diagnostics$skippedEmptyFeatures <- skippedEmpty
    }
    emptySamps <- lim$emptySamples
    if (length(emptySamps) > 0L) {
        run$workerRes$diagnostics$skippedEmptySamples <- emptySamps
    }
    if (hasAbove && nCells > 0L) {
        .warnAboveLimitLeftEmpty(
            nCells, feats, skippedFeats = skipped, emptyFeats = skippedEmpty
        )
    } else if (length(skippedEmpty) > 0L) {
        .warnEmptyImputeFeatures(skippedEmpty)
    }
    if (length(emptySamps) > 0L) {
        .warnEmptyImputeSamples(emptySamps)
    }
    run
}

.warnEmptyImputeFeatures <- function(emptyFeats) {
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Skipped %d feature(s) with no observed value in the",
                    "fitting samples: %s."
                ),
                length(emptyFeats), .formatExamples(emptyFeats)
            )),
            "i" = paste(
                "An imputer cannot estimate a value from no observations.",
                "Their cells stay unchanged (`NA` in the fitting samples);",
                "exclude empty features with {.fn filterFeatures} before",
                "functions that need complete values (for example",
                "{.fn fitPLSDA})."
            )
        ),
        class = "mastro_warning_input"
    )
}

.warnAboveLimitLeftEmpty <- function(
    nCells, feats, skippedFeats = character(), emptyFeats = character()
) {
    emptyLine <- if (length(emptyFeats) > 0L) {
        c("!" = .cliLiteral(sprintf(
            paste(
                "Skipped %d feature(s) with no observed value in the",
                "fitting samples: %s."
            ),
            length(emptyFeats), .formatExamples(emptyFeats)
        )))
    }
    if (length(skippedFeats) > 0L) {
        otherFeats <- setdiff(feats, skippedFeats)
        otherLine <- if (length(otherFeats) > 0L) {
            c("!" = .cliLiteral(sprintf(
                paste(
                    "%d value(s) across %d feature(s) recorded above the",
                    "upper limit (\"aboveLOQ\") were left empty: %s."
                ),
                nCells, length(feats), .formatExamples(feats)
            )))
        }
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Skipped %d feature(s) whose active study cells are",
                        "all recorded above the upper limit of quantification",
                        "(\"aboveLOQ\"): %s."
                    ),
                    length(skippedFeats), .formatExamples(skippedFeats)
                )),
                otherLine,
                emptyLine,
                "i" = paste(
                    "Values above the upper limit are never imputed and stay",
                    "`NA` in the new layer; a function that needs complete",
                    "values (for example {.fn fitPLSDA}) stops on it."
                )
            ),
            class = "mastro_warning_input"
        )
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%d value(s) in %d feature(s) recorded above the upper",
                    "limit of quantification (\"aboveLOQ\") were left empty:",
                    "%s."
                ),
                nCells, length(feats), .formatExamples(feats)
            )),
            emptyLine,
            "i" = paste(
                "Their value is known only to exceed the limit, and a fill",
                "would contradict that. The new layer keeps these gaps; a",
                "function that needs complete values (for example",
                "{.fn fitPLSDA}) stops on it."
            )
        ),
        class = "mastro_warning_input"
    )
}

#' Impute missing values according to the diagnosed missingness mechanism
#'
#' Imputes missing analyte entries while keeping internal standards unimputed
#' (`isMode = "skip"`). Methods by missingness mechanism:
#' - Left-censored MNAR: `"halfMin"`, `"min"`, `"qrilc"`, and `"minDet"`.
#'   Method `"minProb"` is also in this group.
#' - MAR/MCAR (tree and neighbor): `"rf"`, `"knnSample"`, and `"knnFeature"`.
#' - MAR/MCAR (matrix and summary): `"bpca"`, `"ppca"`, `"svd"`, and
#'   `"nipals"`. Also `"median"` and `"mean"`.
#' - Other: two-mechanism `"hybrid"` imputation, `"zero"` substitution, or
#'   explicit `"none"`.
#'
#' @inheritParams mastroParams
#' @param method Character string naming a registered imputation method
#'     (required; call `listMethods("imputation")` to inspect all 17 options).
#' @param ... Method-specific parameters checked against the chosen method's
#'     definition. Examples include `k`, `ntree`, `maxiter`, and `nPcs`.
#'     Other methods accept `q`, `tuneSigma`, `mar`, or `mnar`. Hybrid
#'     imputation also uses `mnarQuantile` and `randna`.
#' @param fitOn Optional sample selection from which feature minimums, centers
#'     and the neighbor, forest and PCA models are learned (`"study"` by
#'     default so blanks and QCs never shape the values imputed in study
#'     samples). Samples outside `fitOn` are each imputed from the `fitOn`
#'     samples plus that sample alone; when a method cannot impute such a
#'     sample its missing values stay `NA`, with a warning naming it.
#' @param name Character string naming the new layer (`"imputed"` by default).
#'
#' @details
#' Neutral benchmarks demonstrate that optimal imputation depends on the
#' missingness mechanism and downstream statistical goal. `"none"` is preferred
#' before univariate `limma` tests (Di Guida et al. 2016; Mou et al. 2025).
#' `"rf"` is preferred for MAR/mixed missingness before multivariate models
#' (Wei et al. 2018; Kokla et al. 2019), and `"qrilc"`, `"min"`, or
#' `"halfMin"` for left-censored LOD missingness. Do et al. (2018) compared 31
#' methods on
#' `n = 1,750` KORA F4 serum metabolomics profiles. In that benchmark, kNN over
#' samples with pre-selection of variables (KNN-obs-sel) ranked highly in all
#' evaluation schemes, while kNN over samples without it (KNN-obs), which is
#' what `"knnSample"` runs, consistently showed poor performance across all
#' evaluation schemes. Run `diagnoseMissingness()` and `filterFeatures()`
#' before `imputeMissing()`.
#'
#' When `from = NULL`, `testContrast()`, `testANOVA()`, and
#' `testDetection(method = "twoPart")` step back past `imputeMissing()` to the
#' layer it read so group tests run on measured values by default. Pass
#' `from = "imputed"` to `testContrast()` or `testANOVA()` to test the
#' imputed layer instead; `testDetection(method = "twoPart")` reads measured
#' values and the detection pattern by design. `scaleFeatures()`,
#' `fitPCA()` and the multivariate models do not step back past imputation:
#' they read the imputed values when imputation ran. `fitPLSDA()` and
#' `fitOPLSDA()` need a complete or imputed layer; `fitPCA()` can fit a layer
#' with missing values by NIPALS. Single
#' imputation adds no new information about the tested feature and counts a
#' filled cell like a measured one. Across studies with a known truth, no
#' single imputer was reliably better than testing measured values and several
#' were worse (Di Guida et al. 2016; Karpievitch et al. 2012; O'Brien et al.
#' 2018; Hughes et al. 2019; Li and Smyth 2023; Mou et al. 2025). Testing
#' measured values has limits: under a detection limit the fold change of a
#' true difference shrinks toward zero (Karpievitch et al. 2012; O'Brien et al.
#' 2018; counter-case in censored regression: Uh et al. 2008). Features absent
#' in one group belong to `testDetection()`, features
#' above about 70% missing should be filtered first, and a detection-limit
#' model is not implemented in this package. Practice differs across software,
#' and the field does not agree on this point. Test functions such as `limma`
#' fit observed values, whereas documented workflows in metabolomics
#' packages such as `notame` and `statTarget` impute first and test the filled
#' table, so `from` leaves the choice open. Filling all missing entries with one
#' constant below the smallest measured value under a single common detection
#' limit yields a valid rank test. This does not hold when random missingness is
#' mixed in or when detection limits differ between batches.
#'
#' @section Gaps above the upper limit of quantification:
#' A gap recorded `"aboveLOQ"` in `valueStatus(x)` (for example a `">ULOQ"`
#' cell declared to `readTable()`) is filled by no method: its value is known
#' only to exceed the limit, and a fill, low or high, would contradict that.
#' After imputation it is still empty, a warning counts such cells and their
#' features and names up to five, the step's log holds their number
#' (`aboveLimitCells`, `aboveLimitFeatures`), and `methodsText()` says so.
#' Every method reads the matrix as it would without the label, and the cells
#' are emptied again afterwards. `"qrilc"` estimates each sample's distribution
#' from its share of gaps. Therefore `"qrilc"` (and `"hybrid"` when one of its
#' steps is `"qrilc"`) reads each above-limit gap as the largest observed value
#' of its feature among the samples it reads. A feature without one keeps the
#' gap, and those cells are emptied again afterwards. With this stand-in the
#' other filled values of QRILC still move, and they move most when the high
#' values of a whole sample or a whole class are above the limit. A feature
#' whose active study cells are all recorded `"aboveLOQ"` is skipped by all 17
#' imputation methods: its study cells stay `NA`, its measured non-study cells
#' are kept, and one warning (`mastro_warning_input`) names the skipped
#' features. A labeled cell that holds a number in the layer is not a gap and
#' is kept. Gaps marked `"notDetected"`, `"belowLOD"`, `"belowLOQ"`, or
#' `"missing"` are imputed by the chosen method.
#'
#' @section What it needs:
#' An unscaled linear or log layer is required, depending on method.
#' - Log scale required (left-censored and hybrid): `"qrilc"`, `"minDet"`,
#'   `"minProb"`, and `"hybrid"`.
#' - Log scale required (PCA/SVD): `"bpca"`, `"ppca"`, `"svd"`, and `"nipals"`.
#' - Linear scale required: `"zero"`.
#' - Either scale: `"none"`, `"halfMin"`, `"min"`, and `"median"`.
#' - Either scale (other): `"mean"`, `"knnFeature"`, `"knnSample"`, and `"rf"`.
#'
#' On a log layer, `"halfMin"` and `"hybrid"` need the layer's log base
#' recorded (`layers(x)$logBase`); a VSN layer records none. A feature with no
#' observed value in `fitOn` is skipped by all 17 imputation methods: its cells
#' stay unchanged (`NA` in `fitOn`), and one warning (`mastro_warning_input`)
#' names the skipped features.
#'
#' @return `x` (`MastroExperiment`) with one new assay layer `name`, internal
#'     standards carried forward unchanged, and one provenance record.
#'
#' @references
#' Wei R et al. (2018) Missing value imputation approach for mass
#' spectrometry-based metabolomics data. *Sci Rep* 8(1):663.
#' \doi{10.1038/s41598-017-19120-0}
#'
#' Do KT et al. (2018) Characterization of missing values in untargeted
#' MS-based metabolomics data and evaluation of missing data handling
#' strategies. *Metabolomics* 14(10):128. \doi{10.1007/s11306-018-1420-2}
#'
#' Kokla M et al. (2019) Random forest-based imputation outperforms other
#' methods for imputing LC-MS metabolomics data: a comparative study. *BMC
#' Bioinformatics* 20(1):492. \doi{10.1186/s12859-019-3110-0}
#'
#' Lazar C, Burger T (2022) imputeLCMD: A Collection of Methods for
#' Left-Censored Missing Data Imputation. R package version 2.1 (the software
#' that provides `"qrilc"`, `"minDet"` and `"minProb"`; evaluated for
#' metabolomics by Wei et al. 2018). \doi{10.32614/CRAN.package.imputeLCMD}
#'
#' Dekermanjian JP et al. (2022) Mechanism-aware imputation: a two-step
#' approach in handling missing values in metabolomics. *BMC Bioinformatics*
#' 23(1):179. \doi{10.1186/s12859-022-04659-1}
#'
#' Di Guida R et al. (2016) Non-targeted UHPLC-MS metabolomic data processing
#' methods: a comparative investigation of normalisation, missing value
#' imputation, transformation and scaling. *Metabolomics* 12(5):93.
#' \doi{10.1007/s11306-016-1030-9}
#'
#' Mou X, Du H, Qiao G, Li J (2025) Evaluation of imputation and
#' imputation-free strategies for differential abundance analysis in
#' metaproteomics data. *Brief Bioinform* 26(2):bbaf141.
#' \doi{10.1093/bib/bbaf141}
#'
#' Karpievitch YV, Dabney AR, Smith RD (2012) Normalization and missing value
#' imputation for label-free LC-MS analysis. *BMC Bioinformatics*
#' 13(Suppl 16):S5. \doi{10.1186/1471-2105-13-S16-S5}
#'
#' O'Brien JJ et al. (2018) The effects of nonignorable missing data on
#' label-free mass spectrometry proteomics experiments. *Ann Appl Stat*
#' 12(4):2075-2095. \doi{10.1214/18-AOAS1144}
#'
#' Hughes RA, Heron J, Sterne JAC, Tilling K (2019) Accounting for missing data
#' in statistical analyses: multiple imputation is not always the answer.
#' *Int J Epidemiol* 48(4):1294-1304. \doi{10.1093/ije/dyz032}
#'
#' Li M, Smyth GK (2023) Neither random nor censored: estimating
#' intensity-dependent probabilities for missing values in label-free
#' proteomics. *Bioinformatics* 39(5):btad200.
#' \doi{10.1093/bioinformatics/btad200}
#'
#' Uh H-W, Hartgers FC, Yazdanbakhsh M, Houwing-Duistermaat JJ (2008) Evaluation
#' of regression methods when immunological measurements are constrained by
#' detection limits. *BMC Immunol* 9(1):59. \doi{10.1186/1471-2172-9-59}
#'
#' @family processing
#' @seealso `diagnoseMissingness()`, `filterFeatures()`, `listMethods()`,
#'     `methodInfo()`, and `vignette("missing-values", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' exImp <- imputeMissing(ex, method = "halfMin")
#' layers(exImp)
imputeMissing <- function(
    x,
    method,
    ...,
    fitOn = NULL,
    qcSamples = NULL,
    from = NULL,
    name = "imputed",
    allowInvalidOrder = FALSE,
    seed = NULL,
    verbose = TRUE
) {
    if (missing(method)) {
        .mastroAbort(c(
            "{.arg method} is required for {.fn imputeMissing}.",
            "i" = paste(
                "Run {.code diagnoseMissingness(x)} first, then choose e.g.",
                "{.val none} (for univariate limma), {.val halfMin} /",
                "{.val qrilc} (MNAR), {.val rf} / {.val knnSample} (MAR), or",
                "{.val hybrid}."
            )
        ))
    }
    x <- .asMastro(x)
    spec <- .method("imputation", method)
    resolved <- .resolveLayer(
        x, from = from, spec = spec, allowInvalidOrder = allowInvalidOrder
    )
    .preflight(x, spec, resolved$layer, qcSamples)
    .checkImputeLogBase(x, spec, resolved)
    if (!identical(method, "none")) {
        .warnUnfilteredHighMissing(x, resolved$layer, qcSamples = qcSamples)
    }
    args <- .methodArgs(spec, ...)
    resolved <- .noteHybridLogForms(x, spec, resolved, args)
    .applyStep(
        x = x, step = "imputation", spec = spec, resolved = resolved,
        name = name, args = args, extraParams = list(fitOn = fitOn),
        fitOn = fitOn, qcSamples = qcSamples,
        seed = seed, verb = "imputeMissing", verbose = verbose
    )
}

## ---- Method registrations (17 imputation methods) ----

.registerMethod(
    step = "imputation", id = "none",
    label = "No missing-value imputation",
    worker = .impNone,
    scale = "either", sets = "imputed", fitOn = "study",
    isMode = "none", complexity = 0L,
    assumptions = "Downstream test handles missing entries natively.",
    citation = "doi:10.1007/s11306-016-1030-9",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/none.md"
)

.registerMethod(
    step = "imputation", id = "halfMin",
    label = "Half-minimum LOD imputation",
    worker = .impHalfMin, logForm = .impHalfMinLog,
    scale = "either", sets = "imputed", fitOn = "study",
    requires = "positiveValues", isMode = "skip", fitted = TRUE,
    complexity = 3L,
    assumptions = "Missing values are left-censored below detection limit.",
    citation = "doi:10.1038/s41598-017-19120-0",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/halfMin.md"
)

.registerMethod(
    step = "imputation", id = "min",
    label = "Feature minimum imputation",
    worker = .impMin,
    scale = "either", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 3L,
    assumptions = "Missing values lie near the minimum observed study signal.",
    citation = "doi:10.1186/s12859-019-3110-0",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/min.md"
)

.registerMethod(
    step = "imputation", id = "zero",
    label = "Zero value substitution",
    worker = .impZero,
    scale = "linear", sets = "imputed", fitOn = "study",
    isMode = "skip", baselineOnly = TRUE, complexity = 0L,
    assumptions = "Missing entries represent true zero concentration.",
    citation = "doi:10.3390/metabo4020433",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/zero.md"
)

.registerMethod(
    step = "imputation", id = "median",
    label = "Feature median imputation",
    worker = .impMedian,
    scale = "either", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 3L,
    assumptions = "Very low-rate MCAR (<5%); shrinks feature variance.",
    citation = "doi:10.3390/metabo4020433",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/median.md"
)

.registerMethod(
    step = "imputation", id = "mean",
    label = "Feature mean imputation",
    worker = .impMean,
    scale = "either", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 3L,
    assumptions = "Very low-rate symmetric MCAR; shrinks feature variance.",
    citation = "doi:10.3390/metabo4020433",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/mean.md"
)

.registerMethod(
    step = "imputation", id = "qrilc",
    label = "Quantile regression imputation of left-censored data (QRILC)",
    worker = .impQRILC,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, stochastic = TRUE, complexity = 4L,
    minSamples = 4L, package = "imputeLCMD",
    assumptions = "Log-normal intensities with left-censored MNAR missingness.",
    citation = "doi:10.32614/CRAN.package.imputeLCMD",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/qrilc.md"
)

.registerMethod(
    step = "imputation", id = "minDet",
    label = "Deterministic low-quantile imputation (MinDet)",
    worker = .impMinDet,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 3L,
    package = "imputeLCMD",
    assumptions = "Left-censored MNAR replaced by low sample quantile.",
    citation = "doi:10.1021/acs.jproteome.5b00981",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/minDet.md"
)

.registerMethod(
    step = "imputation", id = "minProb",
    label = "Probabilistic low-quantile imputation (MinProb)",
    worker = .impMinProb,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, stochastic = TRUE, complexity = 3L,
    package = "imputeLCMD",
    assumptions = "Left-censored MNAR drawn around low sample quantile.",
    citation = "doi:10.1021/acs.jproteome.5b00981",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/minProb.md"
)

.registerMethod(
    step = "imputation", id = "knnFeature",
    label = "k-Nearest Neighbors imputation (feature-wise)",
    worker = .impKnnFeature,
    scale = "either", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 4L,
    minFeatures = 5L, minSamples = 3L, package = "impute",
    assumptions = "MAR/MCAR with correlated metabolic features.",
    citation = "doi:10.1093/bioinformatics/17.6.520",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/knnFeature.md"
)

.registerMethod(
    step = "imputation", id = "knnSample",
    label = "k-Nearest Neighbors imputation (sample-wise)",
    worker = .impKnnSample,
    scale = "either", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 4L,
    minFeatures = 3L, minSamples = 5L, package = "impute",
    assumptions = "MAR/MCAR across biologically similar samples.",
    citation = "doi:10.1007/s11306-018-1420-2",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/knnSample.md"
)

.registerMethod(
    step = "imputation", id = "rf",
    label = "Random-forest imputation (missForest)",
    worker = .impRF,
    scale = "either", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, stochastic = TRUE, complexity = 5L,
    minFeatures = 4L, minSamples = 5L, package = "missForest",
    assumptions = "MAR/MCAR or mixed missingness predictable from features.",
    citation = "doi:10.1093/bioinformatics/btr597",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/rf.md"
)

.registerMethod(
    step = "imputation", id = "bpca",
    label = "Bayesian PCA imputation (BPCA)",
    worker = .impBPCA,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 4L,
    minFeatures = 5L, minSamples = 5L, package = "pcaMethods",
    assumptions = "MAR/MCAR on log data with low-rank latent structure.",
    citation = "doi:10.1093/bioinformatics/btg287",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "imputation/bpca.md"
)

.registerMethod(
    step = "imputation", id = "ppca",
    label = "Probabilistic PCA imputation (PPCA)",
    worker = .impPPCA,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, stochastic = TRUE, complexity = 4L,
    minFeatures = 5L, minSamples = 5L, package = "pcaMethods",
    assumptions = "MAR/MCAR Gaussian latent subspace on log data.",
    citation = "doi:10.1093/bioinformatics/btm069",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "imputation/ppca.md"
)

.registerMethod(
    step = "imputation", id = "svd",
    label = "Iterative SVD imputation",
    worker = .impSVD,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 4L,
    minFeatures = 5L, minSamples = 5L, package = "pcaMethods",
    assumptions = "Low-rate MCAR/MAR low-rank structure on log data.",
    citation = "doi:10.1093/bioinformatics/17.6.520",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "imputation/svd.md"
)

.registerMethod(
    step = "imputation", id = "nipals",
    label = "NIPALS PCA imputation",
    worker = .impNIPALS,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 4L,
    minFeatures = 5L, minSamples = 5L, package = "pcaMethods",
    assumptions = "MAR/MCAR collinear structure on log data.",
    citation = "doi:10.1093/bioinformatics/btm069",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "imputation/nipals.md"
)

.registerMethod(
    step = "imputation", id = "hybrid",
    label = "Two-step hybrid MAR + MNAR imputation",
    worker = .impHybrid,
    scale = "log", sets = "imputed", fitOn = "study",
    isMode = "skip", fitted = TRUE, complexity = 4L, minFeatures = 5L,
    assumptions = "Low-abundance missingness is MNAR; high-abundance is MAR.",
    citation = "doi:10.1186/s12859-022-04659-1",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "imputation/hybrid.md"
)
