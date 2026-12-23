#' @include selectionRule.R
NULL

## Label-free step criteria, out-of-sample QC cross-fitting, and physical
## threshold-mixture imputation masking.

## ---- One scale for scoring -------------------------------------------------

## Every candidate's output is converted to log2 of its linear values before
## scoring, so criteria compare across scales and no pipeline wins merely by
## shrinking numerical values.
##
## A scale spec is `list(name, toLinear, reason, isLog2)`. `toLinear` turns a
## matrix on that scale back into linear values exactly, from what the
## transformation learned; it is `NULL` when no exact inverse is known, with
## the `reason`. The scale-dependent criteria are then `NA`: they are never
## computed on the transformed values. A bare scale name stands for a layer
## with no recorded transformation: `"linear"` as is, `"log"` with the base
## the layer records (`layers(x)$logBase`); a log layer of unknown base has
## no inverse.
.scaleSpec <- function(name, toLinear = NULL, reason = "", isLog2 = FALSE) {
    list(name = name, toLinear = toLinear, reason = reason, isLog2 = isLog2)
}

.plainScaleSpec <- function(name, logBase = NA_real_) {
    if (identical(name, "linear")) {
        return(.scaleSpec("linear", function(mat) mat))
    }
    knownBase <- length(logBase) == 1L && is.finite(logBase)
    if (identical(name, "log") && knownBase) {
        return(.scaleSpec(
            "log", function(mat) logBase^mat, isLog2 = logBase == 2
        ))
    }
    why <- if (identical(name, "log")) {
        "log values of unrecorded base have"
    } else {
        sprintf("values on the '%s' scale have", name)
    }
    .scaleSpec(name, NULL, paste(
        why, "no exact back-conversion to linear values, so criteria that",
        "compare across scales are not computed."
    ))
}

.asScaleSpec <- function(scale) {
    if (is.character(scale)) .plainScaleSpec(scale) else scale
}

.toLinearMatrix <- function(mat, scale) {
    spec <- .asScaleSpec(scale)
    if (is.null(spec$toLinear)) {
        out <- mat
        out[] <- NA_real_
        return(out)
    }
    spec$toLinear(mat)
}

.toLog2Matrix <- function(mat, scale, zeroFloor = NULL) {
    spec <- .asScaleSpec(scale)
    if (isTRUE(spec$isLog2)) {
        return(mat)
    }
    out <- .toLinearMatrix(mat, spec)
    nonPos <- !is.na(out) & (out <= 0)
    if (any(nonPos)) {
        if (is.null(zeroFloor)) {
            out[nonPos] <- NA_real_
        } else {
            out[nonPos] <- zeroFloor
        }
    }
    log2(out)
}

## Exact inverses of the transformations, from what each learned. `base` is
## the base the transformation recorded (`learned$base`); without it there
## is no inverse.
## - log (`.transLog`): y = log_base(x + offset), so x = base^y - offset.
## - glog (`.evalGlog2`): y = log_base(s + sqrt(s^2 + lambda)), s = x - y0.
##   With u = base^y, u - lambda / u = 2 s, so x = (u - lambda / u) / 2 + y0.
## - CLR (`.transCLR`): y = log_base(x) - g_j, with g_j the learned log mean
##   of sample j, so x = base^(y + g_j) (matched by column name). Zeros the
##   CLR replaced come back as their replacement values.
## - sqrt and cube root: fixed exponents, x = y^2 and x = y^3.
## ALR stores no values of its reference, so it has no inverse here.
.transformInverse <- function(method, learned, preserveNormalization = FALSE) {
    switch(
        method,
        sqrt = function(mat) mat^2,
        cubeRoot = function(mat) mat^3,
        log = .logInverse(learned),
        glog = .glogInverse(learned),
        clr = .clrInverse(
            learned, preserveNormalization = preserveNormalization
        ),
        NULL
    )
}

.learnedBase <- function(learned) {
    b <- learned$base
    if (is.numeric(b) && length(b) == 1L && is.finite(b)) b else NULL
}

.logInverse <- function(learned) {
    base <- .learnedBase(learned)
    offset <- learned$offset
    if (is.null(base) || !is.numeric(offset)) {
        return(NULL)
    }
    function(mat) {
        lin <- base^mat - offset
        lin[!is.na(lin) & abs(lin) < 1e-9 * abs(offset)] <- 0
        lin
    }
}

.glogInverse <- function(learned) {
    base <- .learnedBase(learned)
    lambda <- learned$lambda
    if (is.null(base) || !is.numeric(lambda)) {
        return(NULL)
    }
    y0 <- if (is.numeric(learned$y0)) learned$y0 else 0
    function(mat) {
        u <- base^mat
        (u - lambda / u) / 2 + y0
    }
}

.clrPreservedInverse <- function(base, logGeo) {
    fin <- logGeo[is.finite(logGeo)]
    if (length(fin) == 0L) {
        return(NULL)
    }
    refLogGeo <- stats::median(fin)
    function(mat) base^(mat + refLogGeo)
}

.clrInverse <- function(learned, preserveNormalization = FALSE) {
    base <- .learnedBase(learned)
    logGeo <- learned$logGeoMean
    if (is.null(base) || !is.numeric(logGeo) || is.null(names(logGeo))) {
        return(NULL)
    }
    if (isTRUE(preserveNormalization)) {
        return(.clrPreservedInverse(base, logGeo))
    }
    function(mat) {
        out <- mat
        out[] <- NA_real_
        ids <- colnames(mat)
        if (is.null(ids) || !all(ids %in% names(logGeo))) {
            return(out)
        }
        base^sweep(mat, 2L, logGeo[ids], "+")
    }
}

## VSN (Huber et al. 2002): `vsn` computes, for sample j, y = asinh(a_j +
## exp(b_j) x) / log(2) - hoffset, so x = (sinh((y + hoffset) log(2)) - a_j)
## / exp(b_j). The fit stores a_j and b_j by position, so `sampleIds` (the
## samples the fit saw, in order) gives the mapping; a matrix is inverted by
## its column names. Columns of samples the fit did not see (excluded ones)
## stay NA; every other column is inverted.
.vsnCoefficients <- function(fit, sampleIds) {
    cf <- vsn::coef(fit)
    hOff <- fit@hoffset
    usable <- length(dim(cf)) == 3L && dim(cf)[1L] == 1L &&
        dim(cf)[2L] == length(sampleIds) && length(hOff) == 1L
    if (!usable) {
        return(NULL)
    }
    list(
        a = stats::setNames(cf[1L, , 1L], sampleIds),
        b = stats::setNames(exp(cf[1L, , 2L]), sampleIds),
        hOff = hOff
    )
}

.vsnPreservedInverse <- function(co, learned, sampleIds) {
    skipped <- as.integer(learned$skippedBlanks)
    keepB <- rep(TRUE, length(co$b))
    if (length(skipped) > 0L) {
        inBounds <- is.finite(skipped) & skipped >= 1L &
            skipped <= length(keepB)
        keepB[skipped[inBounds]] <- FALSE
    }
    bVals <- co$b[keepB & is.finite(co$b) & co$b > 0]
    if (length(bVals) == 0L) {
        return(NULL)
    }
    bRef <- exp(stats::median(log(bVals)))
    function(mat) {
        out <- mat
        out[] <- NA_real_
        fitted <- which(colnames(mat) %in% sampleIds)
        if (length(fitted) == 0L) {
            return(out)
        }
        out[, fitted] <- sinh(
            (mat[, fitted, drop = FALSE] + co$hOff) * log(2)
        ) / bRef
        out
    }
}

.vsnInverse <- function(learned, sampleIds, preserveNormalization = FALSE) {
    fit <- learned$vsnFit
    if (is.null(fit) || !requireNamespace("vsn", quietly = TRUE)) {
        return(NULL)
    }
    co <- .vsnCoefficients(fit, sampleIds)
    if (is.null(co)) {
        return(NULL)
    }
    if (isTRUE(preserveNormalization)) {
        return(.vsnPreservedInverse(co, learned, sampleIds))
    }
    function(mat) {
        out <- mat
        out[] <- NA_real_
        fitted <- which(colnames(mat) %in% sampleIds)
        if (length(fitted) == 0L) {
            return(out)
        }
        ids <- colnames(mat)[fitted]
        lin <- sinh((mat[, fitted, drop = FALSE] + co$hOff) * log(2))
        shifted <- sweep(lin, 2L, co$a[ids], "-")
        out[, fitted] <- sweep(shifted, 2L, co$b[ids], "/")
        out
    }
}

## Learned values of a per-ion-mode method are keyed by ion mode; otherwise
## they are one flat list. Returns a list of learned lists, named by mode, or
## unnamed with one element.
.learnedPerMode <- function(learned, field) {
    if (is.null(field) || field %in% names(learned)) {
        return(list(learned))
    }
    keyed <- length(learned) > 0L && !is.null(names(learned)) &&
        all(vapply(learned, function(el) {
            is.list(el) && field %in% names(el)
        }, logical(1)))
    if (keyed) learned else NULL
}

.applyInverseByMode <- function(mat, invList, modeOf) {
    if (is.null(names(invList))) {
        return(invList[[1L]](mat))
    }
    out <- mat
    out[] <- NA_real_
    if (is.null(rownames(mat))) {
        return(out)
    }
    modes <- unname(modeOf[rownames(mat)])
    for (m in names(invList)) {
        rows <- which(modes == m)
        if (length(rows) > 0L) {
            out[rows, ] <- invList[[m]](mat[rows, , drop = FALSE])
        }
    }
    out
}

.featureModeMap <- function(x) {
    getModes <- function(se) {
        rd <- SummarizedExperiment::rowData(se)
        if (!"ionMode" %in% colnames(rd)) {
            return(character())
        }
        stats::setNames(as.character(rd$ionMode), rownames(se))
    }
    out <- getModes(x)
    isExp <- .internalStandardsOf(x)
    if (!is.null(isExp)) {
        out <- c(out, getModes(isExp))
    }
    out
}

## Synthesizes a scale-setting row from the root layer's declared scaleSetter.
.rootScaleSettingRow <- function(row) {
    hasSetter <- "scaleSetter" %in% colnames(row) &&
        !is.na(row$scaleSetter) &&
        !identical(as.character(row$scaleSetter), "none") &&
        !identical(as.character(row$scale), "linear")
    if (!hasSetter) {
        return(NULL)
    }
    row$method <- as.character(row$scaleSetter)
    row
}

## Whether a layer-table row represents a non-linear transformation step.
.isScaleSettingRow <- function(row) {
    identical(as.character(row$step), "transformation") &&
        !identical(as.character(row$method), "none") &&
        !identical(as.character(row$scale), "linear")
}

## Row of the layer table (kept and dropped layers, `.fullLayerTable()`)
## holding the step that set `layerName`'s scale: the nearest transformation
## in its lineage. `NULL` when the lineage has none (the root's declared
## scale applies); `NA` when the lineage is incomplete or passes through
## feature scaling, so no inverse can be trusted.
.findScaleSettingRow <- function(tbl, layerName) {
    row <- tbl[match(layerName, tbl$name), , drop = FALSE]
    repeat {
        if (identical(as.character(row$step), "scaling") ||
                "scaled" %in% .splitSteps(row$steps)) {
            return(NA)
        }
        if (.isScaleSettingRow(row)) {
            return(row)
        }
        if (is.na(row$parent)) {
            return(.rootScaleSettingRow(row))
        }
        if (!row$parent %in% tbl$name) {
            transformed <- "transformed" %in% .splitSteps(row$steps)
            return(if (transformed) NA else NULL)
        }
        row <- tbl[match(row$parent, tbl$name), , drop = FALSE]
    }
}

.noInverseSpec <- function(scaleName, what) {
    .scaleSpec(scaleName, NULL, sprintf(
        paste(
            "%s has no exact back-conversion to linear values here, so",
            "criteria that compare across scales (QC RSD, RLE, agreement",
            "with a measured factor, log2 error) are not computed rather",
            "than scored on the transformed values."
        ),
        what
    ))
}

## A per-sample inverse (VSN) is trusted only if it reproduces the layer the
## transformation was applied to, on the samples the fit saw (the columns of
## the layer that hold values; an excluded sample's column is NA); both
## layers must still hold values.
.inverseReproducesParent <- function(x, row, toLinear) {
    have <- SummarizedExperiment::assayNames(x)
    if (is.na(row$parent) || !all(c(row$name, row$parent) %in% have)) {
        return(FALSE)
    }
    layer <- as.matrix(SummarizedExperiment::assay(x, row$name))
    seen <- colSums(is.finite(layer)) > 0L
    back <- toLinear(layer[, seen, drop = FALSE])
    parent <- as.matrix(SummarizedExperiment::assay(x, row$parent))[
        , seen, drop = FALSE
    ]
    ok <- is.finite(back) & is.finite(parent)
    if (!any(ok)) {
        return(FALSE)
    }
    relErr <- abs(back[ok] - parent[ok]) / pmax(abs(parent[ok]), 1e-12)
    max(relErr) < 1e-6
}

## VSN learns one calibration per sample; use recorded `sampleIds` when
## stored (preserving alignment even when sparse blank columns are NA), else
## fall back to columns of the transformed layer with finite values.
.vsnModeInverse <- function(
    x, row, learnedMode, modeName, preserveNormalization = FALSE
) {
    if (!row$name %in% SummarizedExperiment::assayNames(x)) {
        return(NULL)
    }
    sampleIds <- learnedMode$sampleIds
    if (is.null(sampleIds)) {
        layerMat <- SummarizedExperiment::assay(x, row$name)
        rows <- if (is.null(modeName)) {
            seq_len(nrow(layerMat))
        } else {
            which(.featureModeMap(x)[rownames(layerMat)] == modeName)
        }
        seen <- colSums(is.finite(layerMat[rows, , drop = FALSE])) > 0L
        sampleIds <- colnames(layerMat)[seen]
    }
    .vsnInverse(
        learnedMode, sampleIds,
        preserveNormalization = preserveNormalization
    )
}

.buildModeInverses <- function(
    x, row, method, learned, preserveNormalization = FALSE
) {
    field <- switch(
        method, log = "base", glog = "lambda", vsn = "vsnFit",
        clr = "logGeoMean", NULL
    )
    perMode <- .learnedPerMode(learned, field)
    if (is.null(perMode)) {
        return(NULL)
    }
    invList <- lapply(seq_along(perMode), function(k) {
        if (identical(method, "vsn")) {
            return(.vsnModeInverse(
                x, row, perMode[[k]], names(perMode)[k],
                preserveNormalization = preserveNormalization
            ))
        }
        .transformInverse(
            method, perMode[[k]],
            preserveNormalization = preserveNormalization
        )
    })
    if (any(vapply(invList, is.null, logical(1)))) {
        return(NULL)
    }
    names(invList) <- names(perMode)
    modeOf <- .featureModeMap(x)
    function(mat) .applyInverseByMode(mat, invList, modeOf)
}

.learnedOfLayer <- function(x, layerName) {
    prov <- provenance(x)
    hits <- which(
        prov$output == layerName &
            (prov$step == "transformation" | prov$verb == "combineIonModes")
    )
    if (length(hits) == 0L) list() else prov$learned[[hits[length(hits)]]]
}

.selectLayerInverse <- function(
    x, row, method, learned, preserveNormalization
) {
    exactToLinear <- .buildModeInverses(
        x, row, method, learned, preserveNormalization = FALSE
    )
    unverified <- !is.null(exactToLinear) && identical(method, "vsn") &&
        !.inverseReproducesParent(x, row, exactToLinear)
    if (is.null(exactToLinear) || unverified) {
        return(NULL)
    }
    wantPreserved <- isTRUE(preserveNormalization) &&
        method %in% c("vsn", "clr")
    if (!wantPreserved) {
        return(exactToLinear)
    }
    .buildModeInverses(x, row, method, learned, preserveNormalization = TRUE)
}

## Scale spec of a stored layer, read from its lineage and the provenance of
## the transformation that set its scale. When `preserveNormalization = TRUE`,
## normalizing transformations (`vsn`, `clr`) invert only the nonlinear scale
## compression using a global reference constant, keeping their per-sample
## calibration intact for cross-pipeline scoring.
.layerScaleSpec <- function(x, layerName, preserveNormalization = FALSE) {
    tbl <- .fullLayerTable(x)
    here <- tbl[match(layerName, tbl$name), , drop = FALSE]
    scaleName <- as.character(here$scale)
    row <- .findScaleSettingRow(tbl, layerName)
    if (is.null(row)) {
        return(.plainScaleSpec(scaleName, here$logBase))
    }
    if (!is.data.frame(row)) {
        return(.noInverseSpec(scaleName, sprintf(
            "Layer \"%s\" (scaled, or its transformation is not recorded)",
            layerName
        )))
    }
    method <- as.character(row$method)
    learned <- .learnedOfLayer(x, row$name)
    toLinear <- .selectLayerInverse(
        x, row, method, learned, preserveNormalization
    )
    if (is.null(toLinear)) {
        return(.noInverseSpec(scaleName, sprintf(
            "Transformation \"%s\" (layer \"%s\")", method, row$name
        )))
    }
    .scaleSpec(scaleName, toLinear)
}

## Feature RSD (%) on linear intensities. Both single-batch and within-batch
## pooled RSD share one minimum rule: at least 2 total degrees of freedom per
## feature (here `nFin >= 3L`, i.e., `df = nFin - 1 >= 2L`).
.featureRSDPercent <- function(linearMat) {
    if (ncol(linearMat) < 3L || nrow(linearMat) == 0L) {
        return(rep(NA_real_, nrow(linearMat)))
    }
    nFin <- rowSums(is.finite(linearMat))
    means <- MatrixGenerics::rowMeans2(linearMat, na.rm = TRUE)
    sds <- MatrixGenerics::rowSds(linearMat, na.rm = TRUE)
    ok <- (nFin >= 3L) & is.finite(means) & (means > 0) & is.finite(sds)
    out <- rep(NA_real_, nrow(linearMat))
    out[ok] <- 100 * sds[ok] / means[ok]
    out
}

## Within-batch df-weighted pooled feature RSD (%) on linear intensities.
## Reduces identically to `.featureRSDPercent()` on single-batch inputs
## (`is.null(batches)` or <= 1 unique batch). Uses the same minimum rule as
## `.featureRSDPercent()`: each batch with >= 2 finite values contributes
## `df = nOk - 1`, and a feature is scored only when total pooled degrees of
## freedom `den >= 2L`.
.featureWithinBatchRSDPercent <- function(mat, batches = NULL) {
    if (is.null(batches)) {
        return(.featureRSDPercent(mat))
    }
    ub <- unique(batches[!is.na(batches)])
    if (length(ub) <= 1L) {
        return(.featureRSDPercent(mat))
    }
    nFeat <- nrow(mat)
    if (nFeat == 0L || ncol(mat) < 2L) {
        return(rep(NA_real_, nFeat))
    }
    finMat <- is.finite(mat)
    allFin <- all(finMat)
    num <- numeric(nFeat)
    den <- numeric(nFeat)
    for (b in ub) {
        cols <- which(batches == b)
        nCol <- length(cols)
        if (nCol < 2L) {
            next
        }
        nOk <- if (allFin) {
            rep.int(nCol, nFeat)
        } else {
            rowSums(finMat[, cols, drop = FALSE])
        }
        mu <- MatrixGenerics::rowMeans2(mat, cols = cols, na.rm = TRUE)
        va <- MatrixGenerics::rowVars(mat, cols = cols, na.rm = TRUE)
        ok <- (nOk >= 2L) & is.finite(mu) & (mu > 0) & is.finite(va)
        df <- nOk - 1L
        num[ok] <- num[ok] + df[ok] * (va[ok] / (mu[ok]^2))
        den[ok] <- den[ok] + df[ok]
    }
    out <- rep(NA_real_, nFeat)
    ok <- den >= 2L
    out[ok] <- 100 * sqrt(num[ok] / den[ok])
    out
}

.winsorizedRMS <- function(vec, prob = 0.99) {
    fin <- vec[is.finite(vec)]
    if (length(fin) == 0L) {
        return(NA_real_)
    }
    cap <- unname(stats::quantile(fin, probs = prob, names = FALSE))
    sqrt(mean(pmin(fin, cap)^2))
}

.stratifiedBootIndices <- function(batchVec, nBoot) {
    n <- length(batchVec)
    if (n < 2L || nBoot < 1L) {
        return(matrix(seq_len(n), nrow = n, ncol = max(1L, nBoot)))
    }
    batches <- unique(batchVec)
    replicate(as.integer(nBoot), {
        idx <- unlist(lapply(batches, function(b) {
            inB <- which(batchVec == b)
            if (length(inB) <= 1L) {
                return(inB)
            }
            sample(inB, size = length(inB), replace = TRUE)
        }), use.names = FALSE)
        if (length(unique(idx)) < min(3L, n)) {
            idx <- sample(seq_len(n), size = n, replace = TRUE)
        }
        idx
    })
}

## Held-out QCs of the drift criterion. The first and last QC of each batch
## along `injectionOrder` always stay in the fit, so they are never held out.
## A batch contributes its interior QCs only when, with one of them left out,
## at least `minFitQCs` QCs remain in that batch to fit the model; otherwise
## the worker would return the batch uncorrected and the method would score
## like "none".
.selectEvaluatedQCs <- function(
    qcIdx, batchVec, injectionOrder = NULL, minFitQCs = 0L
) {
    if (length(qcIdx) < 3L) {
        return(integer())
    }
    if (is.null(injectionOrder)) {
        return(qcIdx)
    }
    evalIdx <- unlist(lapply(unique(batchVec[qcIdx]), function(b) {
        inB <- qcIdx[batchVec[qcIdx] == b]
        if (length(inB) < 3L || (length(inB) - 1L) < minFitQCs) {
            return(integer())
        }
        ordB <- injectionOrder[inB]
        inB[!(ordB %in% range(ordB, na.rm = TRUE))]
    }), use.names = FALSE)
    sort(as.integer(evalIdx))
}

## Minimum number of held-out pooled QCs required to compare drift
## corrections (5). With three held-out QCs about one paired resample in
## eleven draws a single distinct QC, whose RSD is 0 for every method, so
## "none" cannot leave the top group; with four, paired resamples across one
## batch lack power to separate drift corrections from "none", whereas five
## held-out QCs give reliable separation. This is the only place the number
## is written: a check that compares corrections on held-out QCs asks
## `.enoughHeldOutQCs()`, and every message, help page and record reads it.
.minHeldOutQCs <- function() {
    5L
}

## TRUE when the held-out QCs `evalQCs` (from `.selectEvaluatedQCs()`) are
## enough to compare corrections.
.enoughHeldOutQCs <- function(evalQCs) {
    length(evalQCs) >= .minHeldOutQCs()
}

## Pooled QCs per batch, the same number in each of `nBatches` batches, that
## give `.enoughHeldOutQCs()` when the candidates need `minFitQCs` QCs left
## in the fit: found by asking `.selectEvaluatedQCs()` itself.
.qcsPerBatchNeeded <- function(nBatches, minFitQCs = 0L) {
    nBatches <- max(1L, as.integer(nBatches))
    for (k in seq_len(.minHeldOutQCs() + max(0L, minFitQCs) + 3L)) {
        batchVec <- rep(seq_len(nBatches), each = k)
        held <- .selectEvaluatedQCs(
            seq_along(batchVec), batchVec, seq_along(batchVec), minFitQCs
        )
        if (.enoughHeldOutQCs(held)) {
            return(k)
        }
    }
    NA_integer_
}

.newLoessWarnTracker <- function() {
    env <- new.env(parent = emptyenv())
    env$count <- 0L
    env$methods <- character()
    env$batches <- character()
    env
}

.isBaseLoessWarning <- function(w) {
    if (inherits(w, "mastro_warning")) {
        return(FALSE)
    }
    cl <- conditionCall(w)
    fn <- if (is.call(cl)) paste(deparse(cl[[1L]]), collapse = "") else ""
    if (fn %in% c("simpleLoess", "loess", "stats::loess", "predLoess")) {
        return(TRUE)
    }
    msg <- conditionMessage(w)
    grepl(
        paste0(
            "pseudoinverse used|neighborhood radius|",
            "reciprocal condition number|other near singularities|",
            "k-d tree limited by memory|span too small|",
            "zero-width neighborhood|NaNs produced"
        ),
        msg
    )
}

.recordLoessWarning <- function(tracker, methodId = NULL, batchId = NULL) {
    if (is.null(tracker)) {
        return(invisible(NULL))
    }
    tracker$count <- tracker$count + 1L
    if (!is.null(methodId) && nzchar(as.character(methodId)[1L])) {
        tracker$methods <- union(tracker$methods, as.character(methodId)[1L])
    }
    if (!is.null(batchId) && nzchar(as.character(batchId)[1L])) {
        tracker$batches <- union(tracker$batches, as.character(batchId)[1L])
    }
    invisible(NULL)
}

.emitLoessWarningSummary <- function(tracker) {
    if (is.null(tracker) || tracker$count < 1L) {
        return(invisible(NULL))
    }
    nWarn <- as.integer(tracker$count)
    methPart <- if (length(tracker$methods) > 0L) {
        sprintf(" across method(s) %s", .formatExamples(tracker$methods))
    } else {
        ""
    }
    batchPart <- if (length(tracker$batches) > 0L) {
        sprintf(" in batch(es) %s", .formatExamples(tracker$batches))
    } else {
        ""
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste0(
                    "`stats::loess()` raised %d numerical warning(s) while ",
                    "computing held-out trend smoothness%s%s."
                ),
                nWarn, methPart, batchPart
            )),
            "i" = paste(
                "These warnings occur when a batch has few or closely spaced",
                "held-out pooled QCs; the trend smoother uses the fitted",
                "values returned by `stats::loess()`."
            )
        ),
        class = "mastro_warning_backend"
    )
    invisible(NULL)
}

.batchLoessSmoothRSD <- function(
    y, xOrd, loessTracker = NULL, methodId = NULL, batchId = NULL
) {
    ok <- is.finite(y) & is.finite(xOrd)
    if (sum(ok) < 4L) {
        return(NA_real_)
    }
    fit <- tryCatch(
        withCallingHandlers(
            stats::loess(y[ok] ~ xOrd[ok], span = 0.75, degree = 1L),
            warning = function(w) {
                if (.isBaseLoessWarning(w)) {
                    .recordLoessWarning(loessTracker, methodId, batchId)
                    invokeRestart("muffleWarning")
                }
            }
        ),
        error = function(e) NULL
    )
    if (is.null(fit)) {
        return(NA_real_)
    }
    sm <- stats::fitted(fit)
    m <- mean(sm)
    if (!is.finite(m) || m <= 0) NA_real_ else 100 * stats::sd(sm) / m
}

.withinBatchTrendRSD <- function(
    linHeldOut, qcBatches, qcOrder, loessTracker = NULL, methodId = NULL
) {
    if (is.null(qcOrder) || ncol(linHeldOut) < 4L) {
        return(NA_real_)
    }
    batches <- unique(qcBatches)
    validBatches <- batches[vapply(batches, function(b) {
        sum(qcBatches == b) >= 4L
    }, logical(1))]
    if (length(validBatches) == 0L) {
        return(NA_real_)
    }
    ownTracker <- is.null(loessTracker)
    tracker <- if (ownTracker) .newLoessWarnTracker() else loessTracker
    featTrends <- vapply(seq_len(nrow(linHeldOut)), function(i) {
        bVals <- vapply(validBatches, function(b) {
            inB <- which(qcBatches == b)
            .batchLoessSmoothRSD(
                linHeldOut[i, inB], qcOrder[inB],
                loessTracker = tracker,
                methodId = methodId,
                batchId = as.character(b)
            )
        }, numeric(1))
        if (all(is.na(bVals))) NA_real_ else mean(bVals, na.rm = TRUE)
    }, numeric(1))
    if (ownTracker) {
        .emitLoessWarningSummary(tracker)
    }
    if (all(is.na(featTrends))) {
        NA_real_
    } else {
        stats::median(featTrends, na.rm = TRUE)
    }
}

.fillRowMeanFinite <- function(mat) {
    work <- mat
    for (i in seq_len(nrow(work))) {
        nas <- !is.finite(work[i, ])
        if (any(nas) && !all(nas)) {
            work[i, nas] <- mean(work[i, !nas])
        }
    }
    work
}

.computeMultiPCBatchR2 <- function(log2Mat, batchVec, maxPC = 5L) {
    batches <- unique(batchVec[!is.na(batchVec)])
    if (length(batches) < 2L || ncol(log2Mat) < 4L || nrow(log2Mat) < 3L) {
        return(NA_real_)
    }
    work <- .fillRowMeanFinite(log2Mat)
    sds <- MatrixGenerics::rowSds(work)
    keep <- is.finite(sds) & (sds > 1e-8)
    if (sum(keep) < 2L) {
        return(NA_real_)
    }
    k <- min(as.integer(maxPC), sum(keep), ncol(work) - 1L)
    subW <- work[keep, , drop = FALSE]
    centered <- sweep(subW, 1L, MatrixGenerics::rowMeans2(subW), "-")
    sv <- svd(t(centered), nu = k, nv = 0L)
    vars <- sv$d[seq_len(k)]^2
    bFac <- as.factor(batchVec)
    r2Vec <- vapply(seq_len(k), function(j) {
        dfLm <- data.frame(sc = sv$u[, j], bFac = bFac)
        summary(stats::lm(sc ~ bFac, data = dfLm))$r.squared
    }, numeric(1))
    sum(vars * r2Vec) / sum(vars)
}

## Out-of-sample single-QC prediction for `limmaBatch` (location shift) and
## `combat` (location and scale match) from the batch's remaining samples.
.predictCombatOrLimmaHoldout <- function(
    methodId, rawSub, leftCol, trCols, trSameB, adjTr
) {
    posB <- match(trSameB, trCols)
    mRaw <- MatrixGenerics::rowMeans2(
        rawSub[, trSameB, drop = FALSE], na.rm = TRUE
    )
    mAdj <- MatrixGenerics::rowMeans2(
        adjTr[, posB, drop = FALSE], na.rm = TRUE
    )
    if (identical(methodId, "limmaBatch")) {
        shiftB <- mRaw - mAdj
        shiftB[!is.finite(shiftB)] <- 0
        return(rawSub[, leftCol] - shiftB)
    }
    sRaw <- MatrixGenerics::rowSds(rawSub[, trSameB, drop = FALSE])
    sAdj <- MatrixGenerics::rowSds(adjTr[, posB, drop = FALSE])
    scaleFac <- ifelse(is.finite(sRaw) & sRaw > 1e-8, sAdj / sRaw, 1)
    mAdj + (rawSub[, leftCol] - mRaw) * scaleFac
}

## Out-of-sample single-QC prediction for all-sample batch methods so
## `limmaBatch`, `combat`, and `ruvIS` cannot leak the held-out QC into their
## own batch/factor estimate.
.predictAllSampleBatchHoldout <- function(
    methodId, rawSub, isSub, leftCol, runSliceFn, batchVec,
    featModes = NULL, isModes = NULL, reqK = NULL
) {
    trCols <- setdiff(seq_len(ncol(rawSub)), leftCol)
    trSameB <- intersect(trCols, which(batchVec == batchVec[leftCol]))
    if (methodId %in% c("limmaBatch", "combat")) {
        if (length(trSameB) < 2L) {
            return(rawSub[, leftCol])
        }
        trRes <- runSliceFn(trCols)
        return(.predictCombatOrLimmaHoldout(
            methodId, rawSub, leftCol, trCols, trSameB, trRes$values
        ))
    }
    if (identical(methodId, "ruvIS") && !is.null(isSub) && nrow(isSub) >= 1L) {
        trRes <- runSliceFn(trCols)
        return(.predictRuvISHoldout(
            rawSub, isSub, trCols, leftCol, trRes,
            featModes = featModes, isModes = isModes, reqK = reqK
        ))
    }
    rawSub[, leftCol]
}

.resolveRuvISK <- function(learned, mode = NULL, reqK = NULL) {
    if (!is.null(mode) && is.list(learned[[mode]]) &&
            !is.null(learned[[mode]]$k)) {
        return(as.integer(learned[[mode]]$k))
    }
    if (!is.null(learned$k)) {
        return(as.integer(learned$k))
    }
    if (!is.null(reqK)) {
        return(as.integer(reqK))
    }
    1L
}

.predictRuvISOneMode <- function(rawMat, isMat, trCols, leftCol, kInt) {
    if (is.null(isMat) || nrow(isMat) == 0L) {
        return(as.numeric(rawMat[, leftCol]))
    }
    ctlTr <- t(isMat[, trCols, drop = FALSE])
    ctlMean <- colMeans(ctlTr)
    zCtlTr <- sweep(ctlTr, 2L, ctlMean, "-")
    kUse <- min(as.integer(kInt), ncol(zCtlTr), nrow(zCtlTr) - 1L)
    if (kUse < 1L) {
        return(as.numeric(rawMat[, leftCol]))
    }
    wHat <- svd(zCtlTr, nu = kUse, nv = 0L)$u[, seq_len(kUse), drop = FALSE]
    gramW <- crossprod(wHat) + diag(1e-8, kUse)
    alphaY <- solve(gramW, crossprod(wHat, t(rawMat[, trCols, drop = FALSE])))
    alphaC <- solve(gramW, crossprod(wHat, zCtlTr))
    zLeft <- as.numeric(isMat[, leftCol]) - ctlMean
    gramA <- tcrossprod(alphaC) + diag(1e-8, kUse)
    wLeft <- solve(gramA, alphaC %*% zLeft)
    as.numeric(rawMat[, leftCol] - as.numeric(t(wLeft) %*% alphaY))
}

.predictRuvISHoldout <- function(
    rawSub, isSub, trCols, leftCol, trRes,
    featModes = NULL, isModes = NULL, reqK = NULL
) {
    hasModes <- !is.null(featModes) && length(unique(featModes)) > 1L &&
        !is.null(isModes)
    if (!hasModes) {
        mKey <- if (!is.null(featModes) && length(unique(featModes)) == 1L) {
            unique(featModes)[1L]
        } else {
            NULL
        }
        kInt <- .resolveRuvISK(trRes$learned, mode = mKey, reqK = reqK)
        return(.predictRuvISOneMode(rawSub, isSub, trCols, leftCol, kInt))
    }
    out <- as.numeric(rawSub[, leftCol])
    for (m in unique(featModes)) {
        fRows <- which(featModes == m)
        iRows <- which(isModes == m)
        kInt <- .resolveRuvISK(trRes$learned, mode = m, reqK = reqK)
        out[fRows] <- .predictRuvISOneMode(
            rawSub[fRows, , drop = FALSE],
            isSub[iRows, , drop = FALSE],
            trCols, leftCol, kInt
        )
    }
    out
}

## Low et al. (2024) symmetry profile (using the shared kernel-density
## definition and distribution-free band of `.computeSymmetryStats()`) and
## cross-method disagreement helpers.
.modeSymmetryLog2Quot <- function(
    rawSub, rawLog2, layerScale, studyPos, refPos
) {
    if (identical(layerScale, "linear")) {
        refVec <- MatrixGenerics::rowMedians(
            rawSub[, refPos, drop = FALSE], na.rm = TRUE
        )
        validRef <- is.finite(refVec) & refVec > 0
        subMat <- rawSub[validRef, studyPos, drop = FALSE]
        return(log2(subMat / refVec[validRef]))
    }
    refVec <- MatrixGenerics::rowMedians(
        rawLog2[, refPos, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refVec)
    rawLog2[validRef, studyPos, drop = FALSE] - refVec[validRef]
}

.combineModeSymmetry <- function(byMode, studyNames) {
    nS <- length(studyNames)
    modes <- names(byMode)
    sf <- stats::setNames(rep(NA_real_, nS), studyNames)
    nF <- stats::setNames(rep(0L, nS), studyNames)
    logSE <- stats::setNames(rep(NA_real_, nS), studyNames)
    lower <- stats::setNames(rep(NA_real_, nS), studyNames)
    upper <- stats::setNames(rep(NA_real_, nS), studyNames)
    outside <- stats::setNames(rep(FALSE, nS), studyNames)
    pickMode <- stats::setNames(rep(modes[1L], nS), studyNames)
    bestScore <- rep(-Inf, nS)
    for (m in modes) {
        s <- byMode[[m]]
        halfW <- log(s$upper)
        score <- ifelse(
            is.finite(s$sf) & s$sf > 0 & is.finite(halfW) & halfW > 0,
            abs(log(s$sf)) / halfW, -Inf
        )
        take <- score > bestScore | (!is.finite(bestScore) & !is.finite(sf))
        idx <- which(take)
        if (length(idx) > 0L) {
            sf[idx] <- s$sf[idx]
            nF[idx] <- s$nFeatures[idx]
            logSE[idx] <- s$logSE[idx]
            lower[idx] <- s$lower[idx]
            upper[idx] <- s$upper[idx]
            outside[idx] <- s$outside[idx]
            pickMode[idx] <- m
            bestScore[idx] <- score[idx]
        }
    }
    list(
        sf = sf, nFeatures = nF, logSE = logSE, lower = lower, upper = upper,
        outside = outside, ionMode = pickMode
    )
}

.symmetryReferencePos <- function(sampleRoles, nCol, studyPos, qcPos) {
    if (!is.null(sampleRoles) && length(sampleRoles) == nCol) {
        roles <- as.character(sampleRoles)
        refMask <- !roles %in% c("processBlank", "solventBlank", "dilutionQC")
        if (!any(refMask)) {
            refMask <- !roles %in% c("processBlank", "solventBlank")
        }
        if (any(refMask)) {
            return(which(refMask))
        }
    }
    sort(unique(c(studyPos, qcPos)))
}

.studySymmetryProfile <- function(
    rawSub, rawLog2, layerScale, studyPos, qcPos, sampleRoles = NULL,
    ionMode = NULL
) {
    refPos <- .symmetryReferencePos(sampleRoles, ncol(rawSub), studyPos, qcPos)
    modes <- if (!is.null(ionMode) && length(ionMode) == nrow(rawSub)) {
        unique(as.character(ionMode))
    } else {
        character()
    }
    byMode <- NULL
    if (length(modes) > 1L) {
        byMode <- stats::setNames(lapply(modes, function(m) {
            keep <- as.character(ionMode) == m
            lq <- .modeSymmetryLog2Quot(
                rawSub[keep, , drop = FALSE], rawLog2[keep, , drop = FALSE],
                layerScale, studyPos, refPos
            )
            .computeSymmetryStats(lq)
        }), modes)
        studyNames <- colnames(rawSub)[studyPos]
        sym <- .combineModeSymmetry(byMode, studyNames)
    } else {
        lq <- .modeSymmetryLog2Quot(
            rawSub, rawLog2, layerScale, studyPos, refPos
        )
        sym <- .computeSymmetryStats(lq)
        mLab <- if (length(modes) == 1L) modes[1L] else "all"
        sym$ionMode <- stats::setNames(
            rep(mLab, length(sym$sf)), names(sym$sf)
        )
    }
    flagged <- isTRUE(length(sym$outside) > 0L) && any(sym$outside)
    nFin <- sum(is.finite(sym$sf))
    list(
        symmetryFactor = sym$sf,
        nFeatures = sym$nFeatures,
        expectedLogSE = sym$logSE,
        expectedLower = sym$lower,
        expectedUpper = sym$upper,
        outside = sym$outside,
        ionMode = sym$ionMode,
        byMode = byMode,
        flaggedSamples = if (flagged) {
            names(sym$sf)[sym$outside]
        } else {
            character()
        },
        nOutside = as.integer(sum(sym$outside)),
        pctOutside = if (nFin > 0L) {
            100 * mean(sym$outside[is.finite(sym$sf)])
        } else {
            NA_real_
        }
    )
}

.computeFactorDisagreement <- function(factorList) {
    scaleMethods <- intersect(
        c("totalSum", "mstus", "median", "pqn", "mdfc"),
        names(factorList)
    )
    if (length(scaleMethods) < 2L) {
        return(list(perSamplePct = numeric(), medianPct = NA_real_))
    }
    mat <- vapply(scaleMethods, function(m) {
        f <- factorList[[m]]
        f - mean(f, na.rm = TRUE)
    }, numeric(length(factorList[[scaleMethods[1L]]])))
    if (is.null(dim(mat))) {
        mat <- matrix(mat, nrow = 1L)
    }
    pct <- vapply(seq_len(nrow(mat)), function(i) {
        rowF <- mat[i, ]
        rowF <- rowF[is.finite(rowF)]
        if (length(rowF) < 2L) {
            return(NA_real_)
        }
        100 * (2^diff(range(rowF)) - 1)
    }, numeric(1))
    names(pct) <- names(factorList[[scaleMethods[1L]]])
    list(
        perSamplePct = pct,
        medianPct = stats::median(pct, na.rm = TRUE),
        methodsCompared = scaleMethods
    )
}

## The places of the active samples along the run in a figure; NULL when the run
## order is not recorded.
.contextPositions <- function(sampleCtx) {
    if (is.null(sampleCtx$injectionOrder)) {
        return(NULL)
    }
    .runPositions(sampleCtx$injectionOrder, sampleCtx$batchVec)
}

## Per-sample RLE median and spread, with each sample's place along the run and
## the title of that axis (.contextPositions(); NA when the run order is not
## recorded) so the panel can follow the run.
.sampleRLESummary <- function(
    log2Mat, candidateId, roles, run = NULL
) {
    medRow <- MatrixGenerics::rowMedians(log2Mat, na.rm = TRUE)
    rle <- log2Mat - medRow
    sMed <- MatrixGenerics::colMedians(rle, na.rm = TRUE)
    sIqr <- MatrixGenerics::colIQRs(rle, na.rm = TRUE)
    known <- length(run$at) == ncol(log2Mat)
    data.frame(
        method = candidateId,
        sampleId = colnames(log2Mat),
        sampleIndex = seq_len(ncol(log2Mat)),
        injectionOrder = if (known) run$at else NA_real_,
        runLabel = if (known) run$label else NA_character_,
        sampleType = as.character(roles),
        rleMedian = sMed,
        rleLow = sMed - 0.5 * sIqr,
        rleHigh = sMed + 0.5 * sIqr,
        stringsAsFactors = FALSE
    )
}

.scoreMeasuredFactorAgreement <- function(
    estFactors, measuredLog2, bootIdxMat
) {
    ok <- is.finite(estFactors) & is.finite(measuredLog2)
    if (sum(ok) < 4L) {
        return(list(score = NA_real_, boot = rep(NA_real_, ncol(bootIdxMat))))
    }
    diffFull <- (estFactors[ok] - mean(estFactors[ok])) -
        (measuredLog2[ok] - mean(measuredLog2[ok]))
    score <- stats::sd(diffFull)
    bootVec <- vapply(seq_len(ncol(bootIdxMat)), function(b) {
        idx <- bootIdxMat[, b]
        okB <- is.finite(estFactors[idx]) & is.finite(measuredLog2[idx])
        if (sum(okB) < 4L) {
            return(NA_real_)
        }
        fSub <- estFactors[idx][okB]
        mSub <- measuredLog2[idx][okB]
        stats::sd((fSub - mean(fSub)) - (mSub - mean(mSub)))
    }, numeric(1))
    list(score = score, boot = bootVec)
}

.featureSkewnessAbs <- function(mat) {
    if (ncol(mat) < 4L || nrow(mat) == 0L) {
        return(NA_real_)
    }
    sk <- vapply(seq_len(nrow(mat)), function(i) {
        v <- mat[i, ]
        v <- v[is.finite(v)]
        if (length(v) < 4L) {
            return(NA_real_)
        }
        s <- stats::sd(v)
        if (!is.finite(s) || s <= 1e-12) {
            return(0)
        }
        abs(mean(((v - mean(v)) / s)^3))
    }, numeric(1))
    if (all(is.na(sk))) NA_real_ else stats::median(sk, na.rm = TRUE)
}

## Decile SD dispersion: the median held-out QC SD in each raw-abundance
## decile, and the CV (SD / mean) of those medians.
.decileSDProfile <- function(hoQCMat, decileBin) {
    sds <- MatrixGenerics::rowSds(hoQCMat, na.rm = TRUE)
    meds <- tapply(sds, decileBin, stats::median, na.rm = TRUE)
    m <- mean(meds, na.rm = TRUE)
    cv <- if (is.finite(m) && m > 1e-12) {
        stats::sd(meds, na.rm = TRUE) / m
    } else {
        NA_real_
    }
    list(cv = cv, medians = meds)
}

.decileSDCVBoot <- function(hoQCMat, decileBin, qcBootMat) {
    vapply(seq_len(ncol(qcBootMat)), function(b) {
        .decileSDProfile(
            hoQCMat[, qcBootMat[, b], drop = FALSE], decileBin
        )$cv
    }, numeric(1))
}

.scoreTransformationMetrics <- function(
    hoQCMat, studyTransMat, decileBin, qcBootMat
) {
    hoSD <- MatrixGenerics::rowSds(hoQCMat, na.rm = TRUE)
    hoMean <- MatrixGenerics::rowMeans2(hoQCMat, na.rm = TRUE)
    stSD <- MatrixGenerics::rowSds(studyTransMat, na.rm = TRUE)

    prof <- .decileSDProfile(hoQCMat, decileBin)
    decMeds <- prof$medians
    decCV <- prof$cv

    validDR <- is.finite(hoSD) & is.finite(stSD) & (stSD > 1e-12)
    dRatio <- if (any(validDR)) {
        stats::median(100 * hoSD[validDR] / stSD[validDR], na.rm = TRUE)
    } else {
        NA_real_
    }

    okRho <- is.finite(hoMean) & is.finite(hoSD)
    absRho <- if (sum(okRho) >= 5L && stats::sd(hoSD[okRho]) > 0) {
        abs(stats::cor(hoMean[okRho], hoSD[okRho], method = "spearman"))
    } else {
        NA_real_
    }

    bootCV <- .decileSDCVBoot(hoQCMat, decileBin, qcBootMat)

    list(
        decileSDCV = decCV,
        medianDRatio = dRatio,
        spearmanAbsRho = absRho,
        studySkewness = .featureSkewnessAbs(studyTransMat),
        decileProfile = data.frame(
            decile = as.integer(names(decMeds)),
            medianQCSD = as.numeric(decMeds),
            stringsAsFactors = FALSE
        ),
        boot = bootCV
    )
}

## Fewest features partially missing in the study samples (some, not all,
## values missing) for the missing-rate / intensity correlation to be
## computed; with fewer no mechanism is assigned and w_MNAR is not inferred.
.minPartialFeatures <- 5L

## Shared detection-limit intensity test used by both `diagnoseMissingness()`
## and `assessImputation()`. Computes the one-sided Spearman rank correlation
## (`alternative = "less"`) between per-feature median log2 study intensity
## and study missing rate across all active non-all-NA features, provided at
## least `minPartial` features are partially missing.
.lodIntensityTest <- function(
    fIntensity, fMiss, minPartial = .minPartialFeatures
) {
    ok <- is.finite(fIntensity) & is.finite(fMiss) & (fMiss < 1)
    nPartial <- sum(ok & (fMiss > 0))
    if (nPartial < minPartial) {
        return(list(
            rho = NA_real_, pValue = NA_real_, n = sum(ok),
            nPartial = nPartial, significant = FALSE
        ))
    }
    xo <- fIntensity[ok]
    yo <- fMiss[ok]
    if (stats::sd(xo) <= 0 || stats::sd(yo) <= 0) {
        return(list(
            rho = 0, pValue = 1, n = sum(ok),
            nPartial = nPartial, significant = FALSE
        ))
    }
    ct <- stats::cor.test(
        xo, yo, method = "spearman", alternative = "less", exact = FALSE
    )
    rho <- unname(as.numeric(ct$estimate))
    pVal <- as.numeric(ct$p.value)
    sig <- is.finite(rho) && (rho <= -0.15) &&
        is.finite(pVal) && (pVal < 0.05)
    list(
        rho = rho, pValue = pVal, n = sum(ok),
        nPartial = nPartial, significant = sig
    )
}

## The missing rate of each feature for `.lodIntensityTest()` when some gaps
## are recorded above the upper limit of quantification (`aboveLimit`, a
## logical matrix like `missMat`): such a gap counts neither as missing nor
## as present, so it leaves both the count of missing cells and the count of
## cells. `NA` for a feature whose every cell is such a gap. Without
## `aboveLimit`, `fMiss` as given.
.missingRateWithoutAboveLimit <- function(missMat, aboveLimit, fMiss) {
    if (is.null(aboveLimit)) {
        return(fMiss)
    }
    kept <- rowSums(!aboveLimit)
    rate <- rowSums(missMat & !aboveLimit) / kept
    rate[kept == 0] <- NA_real_
    rate
}

## Calibrates MNAR share `w_MNAR in [0, 1]` from excess missingness above the
## high-abundance tercile MAR baseline: uses the shared one-sided Spearman
## test (`.lodIntensityTest()`; `rho <= -0.15` and `p < 0.05`, requiring
## `>= 5` partially missing features) so `diagnoseMissingness()` and
## `assessImputation()` agree on whether detection-limit censoring is
## present. Gaps recorded above the upper limit (`aboveLimit`) are left out
## of that test and of the shares calibrated from the same rates
## (`.calibrateMechanismRates()`).
.calibrateImputationMechanism <- function(log2Study, aboveLimit = NULL) {
    if (!is.null(aboveLimit) && !any(aboveLimit)) {
        aboveLimit <- NULL
    }
    out <- .calibrateMechanismRates(log2Study, aboveLimit)
    if (!is.null(aboveLimit)) {
        out$aboveLimitCells <- as.integer(sum(aboveLimit))
    }
    out
}

## The rates of the gaps to be filled: a gap recorded above the upper limit
## is not filled, so it leaves the test, `overallMissing`,
## `highTercileMissing` and so `wMNAR`; the masks then imitate the gaps that
## are filled.
.calibrateMechanismRates <- function(log2Study, aboveLimit) {
    fMed <- MatrixGenerics::rowMedians(log2Study, na.rm = TRUE)
    fMiss <- .missingRateWithoutAboveLimit(
        is.na(log2Study), aboveLimit,
        MatrixGenerics::rowMeans2(is.na(log2Study))
    )
    mTot <- mean(fMiss, na.rm = TRUE)
    if (!is.finite(mTot) || mTot <= 0) {
        if (!is.null(aboveLimit) && any(aboveLimit)) {
            return(list(
                wMNAR = 0,
                rhoIntensity = NA_real_,
                pValue = NA_real_,
                nPartial = 0L,
                significantMNAR = FALSE,
                overallMissing = 0,
                highTercileMissing = 0,
                calibratedFrom = "aboveLimitOnlyNoFillableGaps"
            ))
        }
        return(list(
            wMNAR = 0.50,
            rhoIntensity = 0,
            pValue = NA_real_,
            nPartial = 0L,
            significantMNAR = FALSE,
            overallMissing = 0,
            highTercileMissing = 0,
            calibratedFrom = "completeDataDefault50_50"
        ))
    }
    lod <- .lodIntensityTest(fMed, fMiss)
    ok <- is.finite(fMed) & is.finite(fMiss) & (fMiss < 1)
    mHigh <- if (any(ok)) {
        highCut <- unname(stats::quantile(
            fMed[ok], probs = 2 / 3, names = FALSE
        ))
        mean(fMiss[ok & (fMed >= highCut)], na.rm = TRUE)
    } else {
        mTot
    }
    wMNAR <- if (isTRUE(lod$significant) && mTot > 0) {
        min(1, max(0, (mTot - mHigh) / mTot))
    } else {
        0
    }
    list(
        wMNAR = wMNAR,
        rhoIntensity = lod$rho,
        pValue = lod$pValue,
        nPartial = lod$nPartial,
        significantMNAR = lod$significant,
        overallMissing = mTot,
        highTercileMissing = mHigh,
        calibratedFrom = "empiricalStudyMissingness"
    )
}

.applyMnarTailCensoring <- function(
    studyMat, mMat, fMed, wellObs, nMnar, maskable = !is.na(studyMat)
) {
    if (nMnar <= 0L || length(wellObs) < 2L) {
        return(mMat)
    }
    ordLow <- wellObs[order(fMed[wellObs])]
    nPool <- max(3L, min(length(ordLow), ceiling(0.25 * length(ordLow))))
    lowPool <- ordLow[seq_len(nPool)]
    picked <- sample(lowPool, size = length(lowPool), replace = FALSE)
    added <- 0L
    for (r in picked) {
        if (added >= nMnar) {
            break
        }
        obsCols <- which(maskable[r, ])
        nTake <- min(
            max(2L, round(0.38 * length(obsCols))),
            length(obsCols) - 3L,
            nMnar - added
        )
        if (nTake >= 1L) {
            ordCols <- obsCols[order(studyMat[r, obsCols])]
            mMat[r, ordCols[seq_len(nTake)]] <- TRUE
            added <- added + nTake
        }
    }
    mMat
}

## `maskable` marks the observed values that may be hidden and scored: those
## with a log2 value. An observed zero on a linear layer has none, so it is
## never masked (it still counts as observed for the imputer).
.drawThresholdMixtureMask <- function(
    studyMat, fMed, wellObs, maskFraction, wMNAR, maskable = !is.na(studyMat)
) {
    nR <- nrow(studyMat)
    nC <- ncol(studyMat)
    mMat <- matrix(FALSE, nrow = nR, ncol = nC)
    obsWell <- sum(maskable[wellObs, , drop = FALSE])
    nTarget <- max(6L, round(maskFraction * obsWell))
    nMnar <- round(wMNAR * nTarget)
    mMat <- .applyMnarTailCensoring(
        studyMat, mMat, fMed, wellObs, nMnar, maskable
    )
    nMar <- max(0L, nTarget - sum(mMat))
    if (nMar > 0L) {
        avail <- which(maskable & !mMat & (row(studyMat) %in% wellObs))
        if (length(avail) > 0L) {
            mMat[sample(avail, size = min(nMar, length(avail)))] <- TRUE
        }
    }
    remRow <- rowSums(!is.na(studyMat) & !mMat)
    mMat[remRow < 3L, ] <- FALSE
    remCol <- colSums(!is.na(studyMat) & !mMat)
    for (j in which(remCol < 3L)) {
        mMat[, j] <- FALSE
    }
    mMat
}

.generateImputationMasks <- function(
    studyMat, log2Study, nRepeats = 20L, maskFraction = 0.10,
    maskable = !is.na(studyMat), aboveLimit = NULL
) {
    if (!is.null(aboveLimit) && !any(aboveLimit)) {
        aboveLimit <- NULL
    }
    mech <- .calibrateImputationMechanism(log2Study, aboveLimit)
    fMed <- MatrixGenerics::rowMedians(log2Study, na.rm = TRUE)
    ## The rate that picks the well-observed features leaves gaps above the
    ## upper limit out: they are not gaps to be filled.
    fMiss <- .missingRateWithoutAboveLimit(
        is.na(studyMat), aboveLimit,
        MatrixGenerics::rowMeans2(is.na(studyMat))
    )
    obsPerRow <- rowSums(!is.na(studyMat))
    wellObs <- which(fMiss <= 0.15 & obsPerRow >= 5L & is.finite(fMed))
    if (length(wellObs) < 5L) {
        wellObs <- which(fMiss <= 0.45 & obsPerRow >= 4L & is.finite(fMed))
    }
    if (length(wellObs) < 2L || ncol(studyMat) < 4L) {
        return(list(masks = list(), mechanism = mech))
    }
    masks <- replicate(
        as.integer(nRepeats),
        .drawThresholdMixtureMask(
            studyMat, fMed, wellObs, maskFraction, mech$wMNAR, maskable
        ),
        simplify = FALSE
    )
    list(masks = masks, mechanism = mech)
}

## The imputation score is the mean over masks, so its uncertainty is that of
## a mean: each resample draws masks with replacement (`idxMat`, one resample
## per column, the same for every method so differences stay paired) and
## takes the mean over them.
.resampleMaskMeans <- function(perMask, idxMat) {
    out <- vapply(seq_len(ncol(idxMat)), function(b) {
        sub <- perMask[, idxMat[, b], drop = FALSE]
        means <- rowMeans(sub, na.rm = TRUE)
        means[!is.finite(means)] <- NA_real_
        means
    }, numeric(nrow(perMask)))
    out <- matrix(out, nrow = nrow(perMask), dimnames = list(
        rownames(perMask), NULL
    ))
    out
}

.scoreOneImputationMask <- function(impLog2, trueLog2, maskMat) {
    mRows <- which(rowSums(maskMat) > 0L)
    if (length(mRows) == 0L) {
        return(c(rmse = NA_real_, bias = NA_real_, corErr = NA_real_))
    }
    rmses <- numeric(length(mRows))
    biases <- numeric(length(mRows))
    for (k in seq_along(mRows)) {
        r <- mRows[k]
        cols <- maskMat[r, ]
        dif <- impLog2[r, cols] - trueLog2[r, cols]
        dif <- dif[is.finite(dif)]
        rmses[k] <- if (length(dif) > 0L) sqrt(mean(dif^2)) else NA_real_
        biases[k] <- if (length(dif) > 0L) mean(dif) else NA_real_
    }
    corErr <- .computeMaskedCorError(impLog2, trueLog2, mRows)
    c(
        rmse = stats::median(rmses, na.rm = TRUE),
        bias = stats::median(biases, na.rm = TRUE),
        corErr = corErr
    )
}

.computeMaskedCorError <- function(impLog2, trueLog2, mRows) {
    useRows <- if (length(mRows) > 40L) {
        idx <- unique(as.integer(round(
            seq(1, length(mRows), length.out = 40L)
        )))
        mRows[idx]
    } else {
        mRows
    }
    if (length(useRows) < 3L) {
        return(NA_real_)
    }
    cTrue <- tryCatch(
        stats::cor(
            t(trueLog2[useRows, , drop = FALSE]),
            use = "pairwise.complete.obs"
        ),
        error = function(e) NULL
    )
    cImp <- tryCatch(
        stats::cor(
            t(impLog2[useRows, , drop = FALSE]),
            use = "pairwise.complete.obs"
        ),
        error = function(e) NULL
    )
    if (is.null(cTrue) || is.null(cImp)) {
        return(NA_real_)
    }
    up <- upper.tri(cTrue)
    diffs <- abs(cImp[up] - cTrue[up])
    diffs <- diffs[is.finite(diffs)]
    if (length(diffs) == 0L) NA_real_ else stats::median(diffs)
}

.giniCoefficient <- function(weights) {
    w <- sort(abs(weights[is.finite(weights)]))
    n <- length(w)
    if (n < 2L || sum(w) <= 0) {
        return(NA_real_)
    }
    idx <- seq_len(n)
    (2 * sum(idx * w) / (n * sum(w))) - ((n + 1) / n)
}

.safeDistanceSpearman <- function(dVec, refDistVec) {
    valid <- !is.null(refDistVec) && length(refDistVec) == length(dVec)
    if (!valid || stats::sd(dVec) <= 0 || stats::sd(refDistVec) <= 0) {
        return(NA_real_)
    }
    stats::cor(dVec, refDistVec, method = "spearman")
}

.scoreScalingCandidate <- function(scaledStudyMat, refDistVec = NULL) {
    work <- .fillRowMeanFinite(scaledStudyMat)
    keep <- rowSums(is.finite(work)) == ncol(work)
    work <- work[keep, , drop = FALSE]
    emptyRes <- list(
        pc12VarPct = NA_real_, loadingGini = NA_real_,
        sampleDistCor = NA_real_, distVec = NULL
    )
    if (nrow(work) < 2L || ncol(work) < 3L) {
        return(emptyRes)
    }
    centered <- sweep(work, 1L, MatrixGenerics::rowMeans2(work), "-")
    totVar <- sum(centered^2)
    if (!is.finite(totVar) || totVar <= 1e-12) {
        return(emptyRes)
    }
    k <- min(2L, nrow(centered), ncol(centered) - 1L)
    sv <- svd(t(centered), nu = k, nv = 1L)
    dVec <- as.numeric(stats::dist(t(work)))
    list(
        pc12VarPct = 100 * sum(sv$d[seq_len(k)]^2) / totVar,
        loadingGini = .giniCoefficient(sv$v[, 1L]),
        sampleDistCor = .safeDistanceSpearman(dVec, refDistVec),
        distVec = dVec
    )
}
