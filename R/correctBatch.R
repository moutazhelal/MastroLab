#' @include correctDrift.R
NULL

## Inter-batch and latent unwanted-variation correction verb, pure workers,
## and method registrations.

.batchNone <- function(values, fitOn = seq_len(ncol(values))) {
    list(values = values, learned = list())
}

## Concurrent QC / reference-material / batch-median ratio scaling (Wehrens
## et al. 2016, doi:10.1007/s11306-016-1015-8; Quartet Project, Yu et al.
## 2023, doi:10.1186/s13059-023-03047-z): scales each feature in batch b by
## grand_ref_center / batch_ref_median, where grand_ref_center is the
## equal-batch-weighted geometric mean of non-empty batch medians on linear
## scale (arithmetic mean on log scale), preserving exact 2^log == linear
## invariance even when batch QC counts differ. The log form only subtracts
## differences of log values, so it is the same for every log base. Every
## batch must hold at least one anchor (`fitOn`) sample: MastroLab checks
## that QC-role samples cover every batch and refuses otherwise instead of
## leaving the batch unscaled.
.checkBatchAnchors <- function(fitOn, batchVec) {
    batches <- unique(batchVec)
    nAnchor <- vapply(
        batches, function(b) sum(batchVec[fitOn] == b), integer(1)
    )
    bare <- batches[nAnchor == 0L]
    if (length(bare) == 0L) {
        return(invisible(TRUE))
    }
    .mastroAbort(
        c(
            "Can't align batches with {.val batchRatio}.",
            "x" = paste(
                "Batch(es)", .cliLiteral(.formatExamples(bare)),
                "hold no anchor sample. Each batch is",
                "scaled to the median of its anchor samples (pooled QCs by",
                "default), so the anchors must cover every batch."
            ),
            "i" = paste(
                "Choose anchors measured in every batch with {.arg fitOn}",
                "or {.arg qcSamples} ({.code fitOn = \"study\"} for",
                "balanced designs without QCs), or exclude these batches",
                "with {.fn filterSamples}."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.computeBatchMedians <- function(values, fitOn, batchVec) {
    batches <- unique(batchVec)
    meds <- matrix(
        NA_real_, nrow = nrow(values), ncol = length(batches),
        dimnames = list(rownames(values), batches)
    )
    for (b in batches) {
        fitB <- intersect(fitOn, which(batchVec == b))
        if (length(fitB) > 0L) {
            meds[, b] <- MatrixGenerics::rowMedians(
                values[, fitB, drop = FALSE], na.rm = TRUE
            )
        }
    }
    meds
}

.collectUnsupportedAnchors <- function(values, bCols, valid, batch) {
    hasData <- rowSums(is.finite(values[, bCols, drop = FALSE])) > 0L
    missed <- which(!valid & hasData)
    if (length(missed) == 0L) {
        return(data.frame(
            feature = character(), batch = character(),
            stringsAsFactors = FALSE
        ))
    }
    fIds <- .orDefault(
        rownames(values), sprintf("F%04d", seq_len(nrow(values)))
    )
    data.frame(
        feature = as.character(fIds[missed]),
        batch = rep(as.character(batch), length(missed)),
        stringsAsFactors = FALSE
    )
}

.warnBatchRatioUnsupported <- function(unsupDf) {
    if (nrow(unsupDf) == 0L) {
        return(invisible(NULL))
    }
    exLabs <- sprintf("%s (%s)", unsupDf$feature, unsupDf$batch)
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "`batchRatio` left %d feature-batch pair(s) uncorrected",
                    "due to missing anchor support: %s."
                ),
                nrow(unsupDf), .formatExamples(exLabs)
            )),
            "!" = paste(
                "No valid anchor median was available in those batches, so",
                "their values were copied unchanged and batch offsets remain."
            ),
            "i" = paste(
                "Check per-batch QC/anchor detection, filter sparse features,",
                "or inspect `provenance(x)` for `unsupportedFeatureBatches`."
            )
        ),
        class = "mastro_warning_requirement"
    )
    invisible(NULL)
}

.batchRatio <- function(
    values, fitOn = seq_len(ncol(values)), batchVec = NULL
) {
    batches <- unique(batchVec)
    .checkBatchAnchors(fitOn, batchVec)
    bMeds <- .computeBatchMedians(values, fitOn, batchVec)
    posMeds <- bMeds
    posMeds[!is.finite(posMeds) | posMeds <= 0] <- NA_real_
    grandMed <- exp(rowMeans(log(posMeds), na.rm = TRUE))
    grandMed[is.nan(grandMed)] <- NA_real_
    out <- values
    batchScales <- matrix(
        1, nrow = nrow(values), ncol = length(batches),
        dimnames = list(rownames(values), batches)
    )
    unsupList <- vector("list", length(batches))
    for (k in seq_along(batches)) {
        b <- batches[k]
        bCols <- which(batchVec == b)
        bMed <- bMeds[, b]
        valid <- is.finite(bMed) & bMed > 0 & is.finite(grandMed) & grandMed > 0
        unsupList[[k]] <- .collectUnsupportedAnchors(values, bCols, valid, b)
        ratio <- rep(1, nrow(values))
        ratio[valid] <- bMed[valid] / grandMed[valid]
        batchScales[, b] <- ratio
        out[, bCols] <- values[, bCols, drop = FALSE] / ratio
    }
    unsupDf <- do.call(rbind, unsupList)
    rownames(unsupDf) <- NULL
    .warnBatchRatioUnsupported(unsupDf)
    list(
        values = out,
        learned = list(
            grandMedian = grandMed, batchRatios = batchScales,
            unsupportedFeatureBatches = unsupDf,
            nFeatureBatchesUncorrected = nrow(unsupDf)
        ),
        diagnostics = list(
            unsupportedFeatureBatches = unsupDf,
            nFeatureBatchesUncorrected = nrow(unsupDf)
        )
    )
}

.batchRatioLog <- function(
    values, fitOn = seq_len(ncol(values)), batchVec = NULL
) {
    batches <- unique(batchVec)
    .checkBatchAnchors(fitOn, batchVec)
    bMeds <- .computeBatchMedians(values, fitOn, batchVec)
    finMeds <- bMeds
    finMeds[!is.finite(finMeds)] <- NA_real_
    grandMed <- rowMeans(finMeds, na.rm = TRUE)
    grandMed[is.nan(grandMed)] <- NA_real_
    out <- values
    batchShifts <- matrix(
        0, nrow = nrow(values), ncol = length(batches),
        dimnames = list(rownames(values), batches)
    )
    unsupList <- vector("list", length(batches))
    for (k in seq_along(batches)) {
        b <- batches[k]
        bCols <- which(batchVec == b)
        bMed <- bMeds[, b]
        valid <- is.finite(bMed) & is.finite(grandMed)
        unsupList[[k]] <- .collectUnsupportedAnchors(values, bCols, valid, b)
        shift <- rep(0, nrow(values))
        shift[valid] <- bMed[valid] - grandMed[valid]
        batchShifts[, b] <- shift
        out[, bCols] <- values[, bCols, drop = FALSE] - shift
    }
    unsupDf <- do.call(rbind, unsupList)
    rownames(unsupDf) <- NULL
    .warnBatchRatioUnsupported(unsupDf)
    list(
        values = out,
        learned = list(
            grandMedian = grandMed, batchShifts = batchShifts,
            unsupportedFeatureBatches = unsupDf,
            nFeatureBatchesUncorrected = nrow(unsupDf)
        ),
        diagnostics = list(
            unsupportedFeatureBatches = unsupDf,
            nFeatureBatchesUncorrected = nrow(unsupDf)
        )
    )
}

## Raised once by the verb (not by the worker, which runs once per ion mode)
## when `group` protects the biology in `limmaBatch` or `combat`.
.warnProtectedGroups <- function(methodLabel) {
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "%s retained biological `group` differences during adjustment.",
                methodLabel
            )),
            "!" = paste(
                "Testing batch-adjusted matrices whose group means were",
                "protected inflates false positives (Nygaard et al. 2016)."
            ),
            "i" = paste(
                "Use this layer for visualization, and include `batch` in",
                "`testContrast()` on the unadjusted log layer."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

.buildGroupDesign <- function(groupVec, nCols) {
    if (is.null(groupVec)) {
        return(matrix(1, nrow = nCols, ncol = 1L))
    }
    cleanGrp <- as.character(groupVec)
    cleanGrp[is.na(cleanGrp) | !nzchar(cleanGrp)] <- ".unlabeled"
    if (length(unique(cleanGrp)) < 2L) {
        return(matrix(1, nrow = nCols, ncol = 1L))
    }
    stats::model.matrix(~ as.factor(cleanGrp))
}

## Additive linear batch removal on log scale via limma::removeBatchEffect
## (Ritchie et al. 2015, doi:10.1093/nar/gkv007).
.batchLimma <- function(
    values,
    fitOn = seq_len(ncol(values)),
    batchVec = NULL,
    groupVec = NULL
) {
    des <- .buildGroupDesign(groupVec, ncol(values))
    adj <- .callBackend("limma", "limmaBatch", {
        limma::removeBatchEffect(x = values, batch = batchVec, design = des)
    })
    dimnames(adj) <- dimnames(values)
    list(values = adj, learned = list(protectedGroups = ncol(des) > 1L))
}

## ComBat's empirical Bayes priors pool the batch estimates of all features
## in a set (the features of one ion mode), so a set needs two features.
.checkCombatFeatures <- function(nFeatures) {
    if (nFeatures >= 2L) {
        return(invisible(TRUE))
    }
    .mastroAbort(
        c(
            "Can't run ComBat ({.val combat}) on {nFeatures} feature.",
            "x" = paste(
                "ComBat pools batch estimates across features and needs at",
                "least 2 features in a set (the features of one ion mode",
                "form one set)."
            ),
            "i" = paste(
                "Use a method that works feature by feature, e.g.",
                "{.code method = \"limmaBatch\"} or",
                "{.code method = \"batchRatio\"}."
            )
        ),
        class = "mastro_error_requirement"
    )
}

## Empirical Bayes location-and-scale batch adjustment on complete log data
## (Johnson et al. 2007, doi:10.1093/biostatistics/kxj037) via `sva::ComBat`.
## ComBat needs two samples in every batch unless it shifts means only.
.checkCombatBatchSizes <- function(batchVec, meanOnly) {
    if (all(table(batchVec) >= 2L) || isTRUE(meanOnly)) {
        return(invisible(TRUE))
    }
    .mastroAbort(
        c(
            "ComBat requires >= 2 samples per batch (or `meanOnly = TRUE`).",
            "i" = "Pass `meanOnly = TRUE` or use `method = \"batchRatio\"`."
        ),
        class = "mastro_error_requirement"
    )
}

## Features constant within any batch, which ComBat cannot scale (a batch of
## one sample has no SD: `NA`, which is not "constant").
.combatConstantRows <- function(values, batchVec) {
    constRow <- vapply(seq_len(nrow(values)), function(i) {
        any(tapply(values[i, ], batchVec, stats::sd) == 0, na.rm = TRUE)
    }, logical(1))
    if (sum(!constRow) < 2L) {
        .mastroAbort(
            "Fewer than 2 features have non-zero variance across all batches.",
            class = "mastro_error_assumption"
        )
    }
    constRow
}

.batchCombat <- function(
    values,
    fitOn = seq_len(ncol(values)),
    parPrior = TRUE,
    meanOnly = FALSE,
    batchVec = NULL,
    groupVec = NULL
) {
    .requireBackend("sva", "combat", "batch")
    .checkCombatFeatures(nrow(values))
    .checkCombatBatchSizes(batchVec, meanOnly)
    mod <- if (!is.null(groupVec)) {
        .buildGroupDesign(groupVec, ncol(values))
    } else {
        NULL
    }
    constRow <- .combatConstantRows(values, batchVec)
    out <- values
    cb <- .callBackend("sva", "combat", sva::ComBat(
        dat = values[!constRow, , drop = FALSE],
        batch = as.factor(batchVec),
        mod = mod,
        par.prior = isTRUE(parPrior),
        mean.only = isTRUE(meanOnly)
    ))
    out[!constRow, ] <- as.matrix(cb)
    list(
        values = out,
        learned = list(
            parPrior = parPrior,
            meanOnly = meanOnly,
            nSkippedConstant = sum(constRow),
            protectedGroups = !is.null(mod) && ncol(mod) > 1L
        )
    )
}

.isPositiveIntScalar <- function(k) {
    isScalar <- is.numeric(k) && length(k) == 1L && is.finite(k)
    isScalar && k >= 1 && k <= .Machine$integer.max && k == floor(k)
}

.validateRuvK <- function(k, methodId) {
    if (!.isPositiveIntScalar(k)) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "`k` for `%s` must be a single positive integer (>= 1).",
                methodId
            )),
            class = "mastro_error_input"
        )
    }
    as.integer(k)
}

.checkRuvFiniteControls <- function(rawMat, methodId, what) {
    if (all(is.finite(rawMat))) {
        return(invisible(NULL))
    }
    nBad <- sum(!is.finite(rawMat))
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Cannot fit `%s`: %s contains %d missing or non-finite",
                    "value(s)."
                ),
                methodId, what, nBad
            )),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Impute or remove controls/replicates with missing values",
                    "before running `%s`, or choose another batch method."
                ),
                methodId
            ))
        ),
        class = "mastro_error_requirement"
    )
}

.spectralNormOrZero <- function(mat) {
    valid <- !is.null(mat) && nrow(mat) > 0L && ncol(mat) > 0L &&
        all(is.finite(mat))
    if (!valid) {
        return(0)
    }
    d <- svd(mat, nu = 0L, nv = 0L)$d
    if (length(d) == 0L || !is.finite(d[1L])) 0 else d[1L]
}

.matrixNumericalRank <- function(mat, rawMat = NULL) {
    if (nrow(mat) == 0L || ncol(mat) == 0L || !all(is.finite(mat))) {
        return(0L)
    }
    d <- svd(mat, nu = 0L, nv = 0L)$d
    if (length(d) == 0L || !is.finite(d[1L]) || d[1L] <= 0) {
        return(0L)
    }
    scaleRef <- max(d[1L], .spectralNormOrZero(rawMat))
    tol <- max(dim(mat)) * .Machine$double.eps * scaleRef
    as.integer(sum(d > tol))
}

.abortRuvInsufficientRank <- function(methodId, kInt, rankVal, what) {
    advice <- if (kInt > 1L) {
        paste(
            "Lower `k`, inspect constant/collinear controls or replicates,",
            "or choose another batch method."
        )
    } else {
        paste(
            "Inspect constant/collinear controls or replicates, or choose",
            "another batch method."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Cannot fit `%s` with `k = %d`: %s has numerical rank",
                    "%d (< %d)."
                ),
                methodId, kInt, what, rankVal, kInt
            )),
            "x" = paste(
                "Estimating more latent factors than the rank of the",
                "negative-control or replicate subspace removes arbitrary",
                "sample directions."
            ),
            "i" = advice
        ),
        class = "mastro_error_requirement"
    )
}

## Remove Unwanted Variation on continuous log data using internal standards
## as negative controls: RUV-2 (De Livera et al. 2012, doi:10.1021/ac302748b;
## De Livera et al. 2015, doi:10.1021/ac502439y), implemented here (no call
## into another package). The k unwanted factors W are the first k left
## singular vectors of the column-centered internal-standard matrix (samples x
## standards); each feature's coefficients on W are estimated by least squares
## (alpha = (W'W)^-1 W'Y) and W alpha is subtracted. With no factor of
## interest and an intercept this equals `ruv::RUV2(Y, X, ctl, k, Z = 1)`,
## which the backend test checks.
## Assumption: the internal standards carry the unwanted variation and no
## biology.
.batchRuvIS <- function(
    values,
    fitOn = seq_len(ncol(values)),
    k = 1L,
    isValues = NULL
) {
    kInt <- .validateRuvK(k, "ruvIS")
    if (is.null(isValues) || nrow(isValues) < kInt) {
        .mastroAbort(
            sprintf(
                "`ruvIS` with `k = %d` needs >= %d internal standards.",
                kInt, kInt
            ),
            class = "mastro_error_requirement"
        )
    }
    yCombined <- t(rbind(values, isValues))
    ctlMask <- c(rep(FALSE, nrow(values)), rep(TRUE, nrow(isValues)))
    rawCtl <- yCombined[, ctlMask, drop = FALSE]
    .checkRuvFiniteControls(rawCtl, "ruvIS", "internal-standard matrix")
    ## Unsupervised factor estimation from negative-control SVD (RUVg / RUVrand
    ## continuous matrix form; never integer-rounded).
    zCtl <- scale(rawCtl, center = TRUE, scale = FALSE)
    zRank <- .matrixNumericalRank(zCtl, rawMat = rawCtl)
    if (zRank < kInt) {
        .abortRuvInsufficientRank(
            "ruvIS", kInt, zRank, "centered internal-standard matrix"
        )
    }
    svdZ <- svd(zCtl, nu = kInt, nv = 0L)
    wHat <- svdZ$u[, seq_len(kInt), drop = FALSE]
    alphaHat <- solve(crossprod(wHat), crossprod(wHat, yCombined))
    yAdj <- yCombined - wHat %*% alphaHat
    out <- t(yAdj[, !ctlMask, drop = FALSE])
    dimnames(out) <- dimnames(values)
    list(values = out, learned = list(k = kInt, unwantedFactors = wHat))
}

## Replicate-based RUV-III on pooled QC technical replicates (Molania et al.
## 2019, doi:10.1093/nar/gkz433, which introduces RUV-III) via CRAN
## `ruv::RUVIII`, with the `fitOn` samples declared replicates of one another
## and every feature used as a control. Label-free (`usesLabels = FALSE`).
.batchRuvQC <- function(
    values, fitOn = seq_len(ncol(values)), k = 1L
) {
    .requireBackend("ruv", "ruvQC", "batch")
    kInt <- .validateRuvK(k, "ruvQC")
    if (length(fitOn) < kInt + 2L) {
        .mastroAbort(
            sprintf(
                "`ruvQC` with `k = %d` requires >= %d pooled QCs.",
                kInt, kInt + 2L
            ),
            class = "mastro_error_requirement"
        )
    }
    rawQc <- t(values[, fitOn, drop = FALSE])
    .checkRuvFiniteControls(rawQc, "ruvQC", "pooled-QC replicate matrix")
    qcRes <- scale(rawQc, center = TRUE, scale = FALSE)
    qcRank <- .matrixNumericalRank(qcRes, rawMat = rawQc)
    if (qcRank < kInt) {
        .abortRuvInsufficientRank(
            "ruvQC", kInt, qcRank, "centered pooled-QC replicate matrix"
        )
    }
    repIds <- sprintf("S_%d", seq_len(ncol(values)))
    repIds[fitOn] <- "POOLED_QC_REPLICATE"
    adjY <- .callBackend("ruv", "ruvQC", ruv::RUVIII(
        Y = t(values),
        M = ruv::replicate.matrix(repIds),
        ctl = seq_len(nrow(values)),
        k = kInt
    ))
    out <- t(as.matrix(adjY))
    dimnames(out) <- dimnames(values)
    list(values = out, learned = list(k = kInt))
}

## EigenMS as a batch method (Karpievitch et al. 2014,
## doi:10.1371/journal.pone.0116221): the worker shared with
## `normalizeSamples(method = "eigenMS")`, run on each ion mode's features.
## ProteoMM needs enough features to estimate the residual trends, so a set
## below the method's registered minimum is refused before the backend runs,
## and any backend failure comes back as `mastro_error_backend`.
.batchEigenMS <- function(
    values, fitOn = seq_len(ncol(values)), groupVec = NULL,
    sampleRoles = NULL, stepWarnOnce = NULL
) {
    minFeatures <- .method("batch", "eigenMS")$minFeatures
    if (nrow(values) < minFeatures) {
        .mastroAbort(
            c(
                paste(
                    "Can't run EigenMS ({.val eigenMS}) on {nrow(values)}",
                    "features."
                ),
                "x" = paste(
                    "It needs at least {minFeatures} features in a set",
                    "(the features of one ion mode form one set) to",
                    "estimate residual trends."
                ),
                "i" = paste(
                    "Use a method that works feature by feature, e.g.",
                    "{.code method = \"batchRatio\"}."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    .callBackend("ProteoMM", "eigenMS", {
        .runEigenMSWorker(
            values, fitOn = fitOn, groupVec = groupVec,
            sampleRoles = sampleRoles, stepWarnOnce = stepWarnOnce
        )
    })
}

.abortMissingBatchMethod <- function() {
    .mastroAbort(c(
        "{.arg method} is required for {.fn correctBatch}.",
        "i" = paste(
            "Choose e.g. {.val batchRatio}, {.val limmaBatch},",
            "{.val combat}, {.val ruvIS}, {.val ruvQC}, or {.val none},",
            "or inspect {.code listMethods(\"batch\")}."
        )
    ))
}

## Pre-flight for `correctBatch()`, counting batches in the column the user
## named (`batch`); `batchRatio` anchored on other samples needs no pooled QCs.
.preflightBatch <- function(x, spec, layer, qcSamples, gCol, fitOn, batch) {
    ratioNonQC <- .batchAllowsStudyFit(spec$id) &&
        !is.null(fitOn) && !identical(fitOn, "pooledQC")
    if (ratioNonQC) {
        spec$requires <- setdiff(spec$requires, "pooledQCPerBatch")
    }
    .preflight(x, spec, layer, qcSamples, groupCol = gCol, batchCol = batch)
}

.batchFitTarget <- function(x, fitOn) {
    if (!identical(fitOn, "reference")) {
        return(fitOn)
    }
    refMask <- .selectSampleMask(x, "reference")
    if (!any(refMask)) {
        .mastroAbort(
            paste(
                "No active `reference` samples found in",
                "`colData(x)$sampleType`."
            ),
            class = "mastro_error_requirement"
        )
    }
    colnames(x)[refMask]
}

## TRUE when the method removes batch means that are computed from study
## samples with no group term to protect the biology: `batchRatio` anchored on
## study samples, and `limmaBatch` / `combat` without `group`.
.removesStudyBatchMeans <- function(
    x, method, group, fitTarget, qcSamples = NULL
) {
    if (method %in% c("limmaBatch", "combat")) {
        return(is.null(group))
    }
    if (!identical(method, "batchRatio") || is.null(fitTarget)) {
        return(FALSE)
    }
    if (identical(fitTarget, "study") || identical(fitTarget, "all")) {
        return(TRUE)
    }
    if (identical(fitTarget, "pooledQC")) {
        return(FALSE)
    }
    anchors <- .resolveFitOn(x, fitOn = fitTarget, qcSamples = qcSamples)
    stMask <- .selectSampleMask(x, "study", qcSamples = qcSamples)
    any(stMask[.activeSamples(x)][anchors])
}

## Batch-group confounding (the design check of `checkData()`): when batch
## and group are confounded and the method removes batch means computed from
## study samples without protecting the group effect, real group differences
## are removed with the batch effect (Nygaard et al. 2016,
## doi:10.1093/biostatistics/kxv027). The correction still runs; the step's
## warning log records the warning in the provenance.
.warnBatchGroupConfounding <- function(
    x, method, batch, gCol, group, fitTarget, qcSamples = NULL
) {
    if (!.removesStudyBatchMeans(
        x, method, group, fitTarget, qcSamples = qcSamples
    )) {
        return(invisible(NULL))
    }
    design <- .evaluateDesignConfounding(
        x, gCol, batch, .selectSampleMask(x, "study", qcSamples = qcSamples)
    )
    if (!isTRUE(design$confounded)) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            paste(
                "Batch and {.field {gCol}} are confounded in the study",
                "samples:", .cliLiteral(design$note)
            ),
            "!" = paste(
                "{.val {method}} with these settings removes batch",
                "means computed from study samples without protecting",
                "the group effect, so real group differences are",
                "removed together with the batch effect (Nygaard et al.",
                "2016)."
            ),
            "i" = paste(
                "Anchor the correction on pooled QCs or reference",
                "material measured in every batch",
                "({.code method = \"batchRatio\"}), or keep the layer",
                "uncorrected and put {.field batch} in the statistical",
                "model. See {.code checkData(x, group = \"{gCol}\")}."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

.checkRuvQCFitOn <- function(x, fitOn, qcSamples = NULL) {
    if (is.null(fitOn) || identical(fitOn, "pooledQC") ||
            identical(fitOn, "reference")) {
        return(invisible(NULL))
    }
    badRole <- identical(fitOn, "study") || identical(fitOn, "all")
    if (!badRole) {
        anchors <- .resolveFitOn(x, fitOn = fitOn, qcSamples = qcSamples)
        roles <- .sampleRoles(x)[.activeSamples(x)][anchors]
        badRole <- any(!roles %in% c("pooledQC", "reference"))
    }
    if (!badRole) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            paste(
                "Method \"ruvQC\" (RUV-III) treats every `fitOn` sample as a",
                "technical replicate of the same material and cannot fit on",
                "study samples."
            ),
            "x" = paste(
                "Pooling biological study groups into one replicate set",
                "removes biological group differences along with batch shifts."
            ),
            "i" = paste(
                "Use `correctBatch(x, method = \"ruvQC\")` with pooled QCs,",
                "or `correctBatch(x, method = \"batchRatio\", fitOn =",
                "\"study\")` for balanced QC-free cohorts."
            )
        ),
        class = "mastro_error_assumption"
    )
}

.canAdviseRuvQC <- function(x, fitOn, hasNA, qcSamples = NULL) {
    if (isTRUE(hasNA)) {
        return(FALSE)
    }
    nQc <- sum(.selectSampleMask(x, "qc", qcSamples = qcSamples))
    if (identical(fitOn, "pooledQC")) {
        return(nQc >= 3L)
    }
    if (identical(fitOn, "reference")) {
        nRef <- sum(.selectSampleMask(x, "reference"))
        return(nRef >= 3L && nQc >= 3L)
    }
    FALSE
}

.checkBatchFitOnSupport <- function(
    x, spec, fitOn, hasNA = FALSE, qcSamples = NULL
) {
    if (identical(spec$id, "ruvQC")) {
        return(.checkRuvQCFitOn(x, fitOn, qcSamples = qcSamples))
    }
    allSample <- c("limmaBatch", "combat", "ruvIS", "eigenMS")
    if (is.null(fitOn) || identical(fitOn, "all") || !spec$id %in% allSample) {
        return(invisible(NULL))
    }
    fitArg <- .excludeAdviceArg(fitOn)
    altTxt <- if (.canAdviseRuvQC(x, fitOn, hasNA, qcSamples = qcSamples)) {
        sprintf(
            paste(
                "`correctBatch(x, method = \"batchRatio\", fitOn = %s)` or",
                "`correctBatch(x, method = \"ruvQC\", fitOn = %s)`"
            ),
            fitArg, fitArg
        )
    } else {
        sprintf(
            "`correctBatch(x, method = \"batchRatio\", fitOn = %s)`", fitArg
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Method \"%s\" fits on all active samples and does not",
                    "support a `fitOn` subset."
                ),
                spec$id
            )),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Run `correctBatch(x, method = \"%s\")` without `fitOn`,",
                    "or use %s to anchor on that sample subset."
                ),
                spec$id, altTxt
            ))
        ),
        class = "mastro_error_requirement"
    )
}

.validateProtectedBatchGroup <- function(x, spec, group) {
    if (is.null(group) || !spec$id %in% c("limmaBatch", "combat")) {
        return(invisible(NULL))
    }
    cd <- SummarizedExperiment::colData(x)
    .checkNamedColumn(cd, group, "group", NULL)
    gAct <- as.character(cd[[group]][.activeSamples(x)])
    gValid <- gAct[!is.na(gAct) & nzchar(trimws(gAct))]
    uLvls <- unique(gValid)
    if (length(uLvls) < 2L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Cannot protect `%s` in `%s`: column needs at least",
                        "2 distinct non-missing levels on active samples",
                        "(found %d)."
                    ),
                    group, spec$id, length(uLvls)
                )),
                "i" = paste(
                    "Provide a valid multi-level grouping column, or omit",
                    "`group` to run without group protection."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    invisible(NULL)
}

## The verb's own warnings (label protection, batch-group confounding), raised
## once per call before the step runs; the step's warning log copies them
## into the provenance.
.batchVerbWarnings <- function(
    x, method, batch, gCol, group, fitTarget, qcSamples = NULL
) {
    if (!is.null(group) && method %in% c("limmaBatch", "combat")) {
        .warnProtectedGroups(
            if (identical(method, "combat")) "ComBat" else "limmaBatch"
        )
    }
    .warnBatchGroupConfounding(
        x, method, batch, gCol, group, fitTarget, qcSamples = qcSamples
    )
}

## Whether a batch step uses the group labels, as `correctBatch()` records
## it on the layer: a label-aware method (EigenMS), or limmaBatch or ComBat
## given `group` (a protected covariate). Joint mode reads the same rule.
.batchStepUsesLabels <- function(spec, group) {
    isTRUE(spec$usesLabels) ||
        (!is.null(group) && spec$id %in% c("limmaBatch", "combat"))
}

#' Correct inter-batch shifts and latent unwanted technical variation
#'
#' Aligns multi-batch intensities or removes latent technical factors, keeping
#' internal standards in step. Methods:
#' - `"none"`: pass-through baseline recording the batch-correction step.
#' - `"batchRatio"`: concurrent QC/reference-material ratio scaling.
#' - `"limmaBatch"`: linear batch removal.
#' - `"combat"`: empirical Bayes location-scale adjustment.
#' - `"ruvIS"` and `"ruvQC"`: continuous-scale Remove Unwanted Variation with
#'   internal standards or QC replicates.
#' - `"eigenMS"`: label-aware SVD residual removal.
#'
#' @inheritParams mastroParams
#' @param method Character string naming a registered batch-correction method
#'     (required; call `listMethods("batch")` to inspect all 7 options).
#' @param ... Method-specific parameters checked against the chosen method's
#'     definition (for example `parPrior`, `meanOnly`, or `k`).
#' @param group Optional `colData(x)` biological grouping column. Required for
#'     `"eigenMS"`, and optional for `"limmaBatch"` and `"combat"`. Supplying
#'     `group` for the latter marks the layer `usesLabels = TRUE` in
#'     `layers(x)` and warns against overconfident downstream hypothesis tests
#'     (Nygaard et al. 2016).
#' @param fitOn Optional sample selection used as the inter-batch anchor for
#'     `"batchRatio"` and `"ruvQC"`. Defaults to `"pooledQC"`, or pass
#'     `"reference"` for concurrent reference materials; `"batchRatio"` also
#'     accepts `"study"` in balanced QC-free cohorts. Methods `"limmaBatch"`,
#'     `"combat"`, `"ruvIS"`, and `"eigenMS"` always fit on all active samples
#'     (`"eigenMS"` on those with a group label) and refuse a `fitOn` subset
#'     (`mastro_error_requirement`).
#' @param name Character string naming the new layer (`"batchCorrected"` by
#'     default).
#'
#' @details
#' Quartet multi-batch benchmarks (Yu et al. 2023) evaluated reference-material
#' ratio scaling (normalizing each batch against a cohort-wide reference median)
#' and found ratio scaling more robust than regression models when study groups
#' are unbalanced or confounded with batches. MastroLab's `"batchRatio"` uses
#' equal-weight batch geometric mean targets across batches so batch sizes do
#' not pull the global target. Its linear and log forms agree exactly when every
#' batch has an odd number of observed anchor samples; with an even anchor count
#' the median averages the two middle values on the scale of the layer
#' (arithmetic mean on linear vs geometric mean on log), so the linear and log
#' forms can differ. Model-based methods strictly require `"log"`
#' intensities. This applies to `"limmaBatch"`, `"combat"`, `"ruvIS"`, and
#' `"ruvQC"`. `"eigenMS"` also requires `"log"` intensities.
#'
#' When `group` is supplied explicitly to `"limmaBatch"`, `"combat"`, or
#' `"eigenMS"`, it must hold at least 2 estimable non-missing levels among the
#' active samples (otherwise the call aborts with `mastro_error_requirement`).
#' For `"ruvIS"` and `"ruvQC"`, `k` must be a positive integer strictly within
#' the numerical rank of the centered control matrix (judged with tolerance
#' scaled to uncentered control values so controls that are constant up to
#' floating-point rounding are refused).
#'
#' @section What it needs:
#' - `"batchRatio"`: a `"linear"` or `"log"` layer and >= 2 batches in
#'   `colData(x)[[batch]]`. Requires pooled QCs per batch unless `fitOn` is
#'   `"reference"` or `"study"`.
#' - `"limmaBatch"` and `"combat"`: a `"log"` layer and >= 2 batches.
#'   `"combat"` also requires complete data without `NA`s.
#' - `"ruvIS"` and `"ruvQC"`: complete `"log"` data plus internal standards or
#'   pooled QCs, respectively.
#' - `"eigenMS"`: complete `"log"` data and `group` labels.
#'
#' @return `x` (`MastroExperiment`) with one new assay layer `name`,
#'     synchronized internal standards, and one provenance record.
#'
#' @references
#' Yu Y et al. (2023) Correcting batch effects in large-scale multiomics studies
#' using a reference-material-based ratio method. *Genome Biol* 24(1):201.
#' \doi{10.1186/s13059-023-03047-z}
#'
#' Johnson WE, Li C, Rabinovic A (2007) Adjusting batch effects in microarray
#' expression data using empirical Bayes methods. *Biostatistics* 8(1):118-127.
#' \doi{10.1093/biostatistics/kxj037}
#'
#' Nygaard V, Rødland EA, Hovig E (2016) Methods that remove batch effects while
#' retaining group differences may lead to exaggerated confidence in downstream
#' analyses. *Biostatistics* 17(1):29-39. \doi{10.1093/biostatistics/kxv027}
#'
#' @family processing
#' @seealso `correctDrift()`, `checkData()`, `listMethods()`, `methodInfo()`,
#'     and the website article `r .articleLink("drift-and-batch-correction")`.
#' @export
#' @examples
#' ex <- exampleData()
#' exBat <- correctBatch(ex, method = "batchRatio")
#' layers(exBat)
correctBatch <- function(
    x,
    method,
    ...,
    batch = "batch",
    group = NULL,
    fitOn = NULL,
    qcSamples = NULL,
    from = NULL,
    name = "batchCorrected",
    allowInvalidOrder = FALSE,
    seed = NULL,
    verbose = TRUE
) {
    if (missing(method)) {
        .abortMissingBatchMethod()
    }
    x <- .asMastro(x)
    spec <- .method("batch", method)
    resolved <- .resolveLayer(
        x, from = from, spec = spec, allowInvalidOrder = allowInvalidOrder
    )
    gCol <- if (!is.null(group)) group else "group"
    .validateProtectedBatchGroup(x, spec, group)
    hasNA <- anyNA(SummarizedExperiment::assay(x, resolved$layer)[
        .activeFeatures(x), .activeSamples(x), drop = FALSE
    ])
    .checkBatchFitOnSupport(
        x, spec, fitOn, hasNA = hasNA, qcSamples = qcSamples
    )
    .preflightBatch(x, spec, resolved$layer, qcSamples, gCol, fitOn, batch)
    args <- .methodArgs(spec, ...)
    fitTarget <- .batchFitTarget(x, fitOn)
    .batchVerbWarnings(
        x, method, batch, gCol, group, fitTarget, qcSamples = qcSamples
    )
    passGrp <- if (spec$usesLabels) gCol else group
    usedLbls <- .batchStepUsesLabels(spec, group)
    extraVerb <- list(
        batch = if (!identical(batch, "batch")) batch else NULL,
        group = group,
        fitOn = fitOn
    )
    x <- .applyStep(
        x = x, step = "batch", spec = spec, resolved = resolved,
        name = name, args = args, extraParams = extraVerb,
        fitOn = fitTarget, qcSamples = qcSamples,
        batchCol = batch, groupCol = passGrp, usesLabels = usedLbls,
        seed = seed, verb = "correctBatch", verbose = verbose
    )
}

## ---- Method registrations (7 batch methods) ----

.registerMethod(
    step = "batch", id = "none",
    label = "No batch-effect correction",
    worker = .batchNone,
    scale = "either", sets = "batchCorrected", fitOn = "all",
    isMode = "none", complexity = 0L,
    assumptions =
        "Use for single-batch studies or when batch is modeled in testing.",
    citation = "doi:10.1007/s11306-018-1367-3",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "batch/none.md"
)

.registerMethod(
    step = "batch", id = "batchRatio",
    label = "Concurrent QC / reference-material batch ratio scaling",
    worker = .batchRatio, logForm = .batchRatioLog,
    scale = "either", sets = "batchCorrected", fitOn = "pooledQC",
    requires = c("batch", "pooledQCPerBatch", "positiveValues"),
    perIonMode = TRUE, isMode = "apply", fitted = TRUE, complexity = 3L,
    assumptions = "Per-batch multiplicative/log shift captured by QCs/RMs.",
    citation = "doi:10.1186/s13059-023-03047-z",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "batch/batchRatio.md"
)

.registerMethod(
    step = "batch", id = "limmaBatch",
    label = "Linear model batch-effect removal (limma)",
    worker = .batchLimma,
    scale = "log", sets = "batchCorrected", fitOn = "all",
    requires = "batch", perIonMode = TRUE,
    isMode = "apply", fitted = TRUE, complexity = 3L,
    assumptions = "Additive Gaussian batch offsets on log intensities.",
    citation = "doi:10.1093/nar/gkv007",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "batch/limmaBatch.md"
)

.registerMethod(
    step = "batch", id = "combat",
    label = "Empirical Bayes batch adjustment (ComBat)",
    worker = .batchCombat,
    scale = "log", sets = "batchCorrected", fitOn = "all",
    requires = "batch", perIonMode = TRUE,
    isMode = "apply", fitted = TRUE, complexity = 3L,
    allowsNA = FALSE, package = "sva",
    assumptions = "Complete log-normal data; batch shifts share EB priors.",
    citation = "doi:10.1093/biostatistics/kxj037",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "batch/combat.md"
)

.registerMethod(
    step = "batch", id = "ruvIS",
    label = "Remove Unwanted Variation using internal standards",
    worker = .batchRuvIS,
    scale = "log", sets = "batchCorrected", fitOn = "all",
    requires = "internalStandards", perIonMode = TRUE, isMode = "source",
    fitted = TRUE, complexity = 4L, allowsNA = FALSE,
    assumptions = "Internal standards span unwanted technical subspace.",
    citation = "doi:10.1021/ac502439y",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "batch/ruvIS.md"
)

.registerMethod(
    step = "batch", id = "ruvQC",
    label = "Remove Unwanted Variation using pooled QC replicates (RUV-III)",
    worker = .batchRuvQC,
    scale = "log", sets = "batchCorrected", fitOn = "pooledQC",
    requires = "pooledQC", perIonMode = TRUE, isMode = "apply",
    fitted = TRUE, complexity = 4L, allowsNA = FALSE, package = "ruv",
    assumptions = "Pooled QC replicate differences reflect unwanted factors.",
    citation = "doi:10.1093/nar/gkz433",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "batch/ruvQC.md"
)

.registerMethod(
    step = "batch", id = "eigenMS",
    label = "EigenMS SVD residual batch adjustment",
    worker = .batchEigenMS,
    scale = "log", sets = "batchCorrected", fitOn = "all",
    requires = "groupLabels", perIonMode = TRUE,
    isMode = "skip", usesLabels = TRUE,
    fitted = TRUE, stochastic = TRUE, complexity = 4L,
    minFeatures = 15L, allowsNA = FALSE,
    package = "ProteoMM",
    assumptions = "Major residual SVD trends after group ANOVA are technical.",
    citation = "doi:10.1371/journal.pone.0116221",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "batch/eigenMS.md"
)
