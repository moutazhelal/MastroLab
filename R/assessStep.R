#' @include criteria.R
NULL

## Single-step method assessment engine (`assessStep` and 6 stage wrappers).

## Each candidate gets its own seed, derived from the user's, so results do
## not depend on candidate evaluation order. The seed is the user's seed plus
## a deterministic hash of the candidate's id (a polynomial string hash, base
## 31, modulo 2^31 - 1, computed in doubles so it never overflows). `NULL`
## without a user seed.
.idHash <- function(id) {
    h <- 0
    for (code in utf8ToInt(enc2utf8(as.character(id)))) {
        h <- (h * 31 + code) %% 2147483647
    }
    h
}

.candidateSeed <- function(seed, id) {
    if (is.null(seed)) {
        return(NULL)
    }
    as.integer((as.double(seed) %% 2147483647 + .idHash(id)) %% 2147483647)
}

.parseSingleCandidateItem <- function(step, item, customName = NULL) {
    if (.isSingleString(item)) {
        sp <- .method(step, item)
        id <- if (!is.null(customName)) customName else item
        return(list(candId = id, method = item, args = list(), spec = sp))
    }
    if (is.list(item) && .isSingleString(item$method)) {
        sp <- .method(step, item$method)
        extra <- item[setdiff(names(item), "method")]
        if (length(extra) > 0L) {
            do.call(.methodArgs, c(list(spec = sp), extra))
        }
        id <- if (!is.null(customName)) customName else item$method
        return(list(
            candId = id, method = item$method, args = extra, spec = sp
        ))
    }
    .mastroAbort(
        "Each candidate must be a method ID or `list(method = ...)`."
    )
}

.formatCandArgSuffix <- function(args) {
    if (length(args) == 0L) {
        return("")
    }
    parts <- vapply(names(args), function(nm) {
        val <- args[[nm]]
        txt <- if (is.atomic(val) && length(val) <= 3L) {
            paste(as.character(val), collapse = "+")
        } else {
            class(val)[1L]
        }
        sprintf("%s=%s", nm, txt)
    }, character(1))
    sprintf("[%s]", paste(parts, collapse = ","))
}

.validateCandidateSpecs <- function(specs, explicitNames) {
    ids <- vapply(specs, `[[`, character(1), "candId")
    meths <- vapply(specs, `[[`, character(1), "method")
    badNone <- explicitNames & ids == "none" & meths != "none"
    if (any(badNone)) {
        .mastroAbort(
            c(
                paste(
                    "Candidate name \"none\" is reserved for the identity",
                    "baseline (`method = \"none\"`)."
                ),
                "x" = .cliLiteral(sprintf(
                    "Found candidate named \"none\" with `method = \"%s\"`.",
                    meths[which(badNone)[1L]]
                )),
                "i" = "Choose another name for that candidate."
            ),
            class = "mastro_error_input"
        )
    }
    expIds <- ids[explicitNames]
    dupExp <- unique(expIds[duplicated(expIds)])
    if (length(dupExp) > 0L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Duplicate explicit candidate name(s): %s.",
                    .formatExamples(dupExp)
                )),
                "i" = "Give every candidate in `candidates` a unique name."
            ),
            class = "mastro_error_input"
        )
    }
    if (anyDuplicated(ids) > 0L) {
        clashed <- ids %in% unique(ids[duplicated(ids)])
        for (i in which(clashed & !explicitNames)) {
            suf <- .formatCandArgSuffix(specs[[i]]$args)
            if (nzchar(suf)) {
                ids[i] <- paste0(ids[i], suf)
            }
        }
        if (anyDuplicated(ids) > 0L) {
            ids <- make.unique(ids, sep = "_")
        }
        for (i in seq_along(specs)) {
            specs[[i]]$candId <- ids[i]
        }
    }
    specs
}

## Registered methods that the default candidate set of a step leaves out;
## they are compared when named in `candidates`. `"tGAM"` is refitted once per
## held-out QC and feature, and each fit is iterative, so it alone takes most
## of the run time of the drift comparison.
.notDefaultCandidates <- list(drift = "tGAM")

.parseCandidateSpecs <- function(step, candidates = NULL) {
    if (is.null(candidates)) {
        entries <- .registryEntries(step)
        ids <- vapply(entries, function(e) e$id, character(1))
        entries <- entries[!ids %in% .notDefaultCandidates[[step]]]
        return(lapply(entries, function(e) {
            list(candId = e$id, method = e$id, args = list(), spec = e)
        }))
    }
    if (is.character(candidates) && length(candidates) >= 1L) {
        return(lapply(unique(candidates), function(id) {
            sp <- .method(step, id)
            list(candId = id, method = id, args = list(), spec = sp)
        }))
    }
    if (is.list(candidates) && length(candidates) >= 1L) {
        nms <- names(candidates)
        hasName <- if (!is.null(nms)) {
            !is.na(nms) & nzchar(nms)
        } else {
            rep(FALSE, length(candidates))
        }
        specs <- lapply(seq_along(candidates), function(i) {
            cName <- if (hasName[i]) nms[i] else NULL
            .parseSingleCandidateItem(step, candidates[[i]], cName)
        })
        return(.validateCandidateSpecs(specs, hasName))
    }
    .mastroAbort(
        "{.arg candidates} must be {.code NULL}, character IDs, or a list."
    )
}

## "none" is always included as a baseline candidate because the selection
## margin is measured against it, so it is added when the user's list omits
## it.
.ensureNoneCandidate <- function(step, candSpecs, verbose = TRUE) {
    methods <- vapply(candSpecs, `[[`, character(1), "method")
    if ("none" %in% methods) {
        return(candSpecs)
    }
    .mastroInform(
        c(
            .cliLiteral(sprintf("Added \"none\" to the %s candidates.", step)),
            "i" = paste(
                "\"none\" is the baseline of every assessment: the top",
                "group is judged against what processing achieves over it."
            )
        ),
        verbose = verbose
    )
    out <- c(.parseCandidateSpecs(step, "none"), candSpecs)
    ids <- vapply(out, `[[`, character(1), "candId")
    if (anyDuplicated(ids) > 0L) {
        .mastroAbort(
            "Duplicate candidate IDs remained after adding baseline \"none\".",
            class = "mastro_error_input"
        )
    }
    out
}

.candidateMetaVectors <- function(candSpecs) {
    cIds <- vapply(candSpecs, `[[`, character(1), "candId")
    cMethods <- vapply(candSpecs, `[[`, character(1), "method")
    list(
        ids = cIds,
        noneId = if ("none" %in% cMethods) {
            cIds[match("none", cMethods)]
        } else {
            NULL
        },
        methods = cMethods,
        labels = vapply(candSpecs, function(cs) cs$spec$label, character(1)),
        complexity = stats::setNames(
            vapply(candSpecs, function(cs) cs$spec$complexity, integer(1)),
            cIds
        ),
        grades = stats::setNames(
            vapply(
                candSpecs, function(cs) cs$spec$evidence$grade, character(1)
            ),
            cIds
        ),
        usesLabels = vapply(
            candSpecs, function(cs) cs$spec$usesLabels, logical(1)
        ),
        baselineOnly = vapply(
            candSpecs, function(cs) cs$spec$baselineOnly, logical(1)
        )
    )
}

## `inTopGroup` follows the interval rule for every scored candidate;
## `suggestable` says whether the candidate may be suggested at all (never
## for baseline-only, label-aware or failed candidates), with the reason in
## the table's `reason` column.
.candidateBaseTable <- function(meta, rawOuts, primScores, rule, elig) {
    data.frame(
        candidate = meta$ids,
        method = meta$methods,
        label = meta$labels,
        status = vapply(rawOuts, `[[`, character(1), "status"),
        complexity = unname(meta$complexity),
        grade = unname(meta$grades),
        usesLabels = meta$usesLabels,
        baselineOnly = meta$baselineOnly,
        primaryScore = unname(primScores),
        diffFromBest = unname(rule$diffFromBest),
        ciLower = unname(rule$ciLower),
        ciUpper = unname(rule$ciUpper),
        inTopGroup = unname(rule$inTopGroup),
        suggestable = unname(as.logical(elig)),
        stringsAsFactors = FALSE
    )
}

.okStatusMask <- function(rawOuts) {
    vapply(rawOuts, function(r) identical(r$status, "ok"), logical(1))
}

.checkCandidateEligibility <- function(
    x, spec, layerRow, qcSamples = NULL, groupCol = "group", batchCol = "batch"
) {
    if (identical(spec$step, "imputation") && identical(spec$id, "none")) {
        return(list(
            ok = FALSE, status = "excluded",
            reason = "leaves missing values as NA; evaluate downstream."
        ))
    }
    for (pkg in spec$package) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            return(list(
                ok = FALSE, status = "excluded",
                reason = sprintf("optional package '%s' is not installed.", pkg)
            ))
        }
    }
    priorSteps <- .splitSteps(layerRow$steps)
    viol <- .detectOrderViolation(
        spec, layerRow$name, layerRow$scale, priorSteps
    )
    if (!is.null(viol)) {
        return(list(ok = FALSE, status = "excluded", reason = viol[1L]))
    }
    avail <- .evaluateMethodAvailability(
        x = x, spec = spec, from = layerRow$name,
        qcSamples = qcSamples, groupCol = groupCol, batchCol = batchCol
    )
    if (!isTRUE(avail$ok)) {
        return(list(ok = FALSE, status = "excluded", reason = avail$reason))
    }
    list(ok = TRUE, status = "ok", reason = "")
}

## Scale spec of the assessed layer (see `.layerScaleSpec()`), attached to
## the layer row by `.dispatchStepAssessment()`.
.rowScaleSpec <- function(layerRow) {
    spec <- attr(layerRow, "scaleSpec")
    if (!is.null(spec)) {
        return(spec)
    }
    base <- if ("logBase" %in% names(layerRow)) layerRow$logBase else NA
    .plainScaleSpec(layerRow$scale, base)
}

## `outScale` says how the candidate's output converts back to linear values:
## the method's own output scale when it changes the scale, otherwise the
## scale spec of the layer it ran on. A method's log-scale form is used only
## on log (or log-ratio) layers (`.usesLogForm()`); on any other non-linear
## scale the candidate is excluded beforehand by `.detectOrderViolation()`
## unless its registry entry accepts that scale.
.resolveCandidateWorker <- function(spec, layerScale, layerSpec = layerScale) {
    useLog <- .usesLogForm(spec, layerScale)
    outScale <- if (!is.null(spec$outputScale)) spec$outputScale else layerSpec
    list(worker = .lookupSpecWorker(spec, useLog), outScale = outScale)
}

## Quiet warning collector using a local environment instead of `<<-`.
.evalQuietly <- function(expr) {
    wEnv <- new.env(parent = emptyenv())
    wEnv$messages <- character()
    val <- withCallingHandlers(
        expr,
        message = function(m) {
            invokeRestart("muffleMessage")
        },
        warning = function(w) {
            wEnv$messages <- c(wEnv$messages, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, warnings = wEnv$messages)
}

.runCandidateOnActive <- function(
    x, spec, worker, layerName, actFeat, actSamp, fitOnIdx, args, sampleCtx
) {
    if (identical(spec$id, "measuredFactor") && is.null(args$factorValues)) {
        args <- .addMeasuredFactorArgs(x, layerName, args, verbose = FALSE)
    }
    ctxUse <- sampleCtx
    if (!isTRUE(spec$usesLabels)) {
        ctxUse$groupVec <- NULL
    }
    .runWorkerByIonMode(
        x = x, worker = worker, spec = spec, from = layerName,
        actFeat = actFeat, actSamp = actSamp, fitOnIdx = fitOnIdx,
        args = args, sampleCtx = ctxUse, verbose = FALSE
    )
}

.candidateISMedianRSD <- function(
    x, spec, worker, wRes, layerName, layerScale, outScale,
    actSamp, fitOnIdx, qcPos, args, sampleCtx
) {
    isExp <- .internalStandardsOf(x)
    if (is.null(isExp) || nrow(isExp) == 0L || length(qcPos) < 3L) {
        return(NA_real_)
    }
    isAct <- as.matrix(SummarizedExperiment::assay(isExp, layerName))[
        , actSamp, drop = FALSE
    ]
    mode <- spec$isMode
    isOut <- if (mode %in% c("skip", "source", "none")) {
        isAct
    } else if (identical(mode, "sameFactors")) {
        .applySameFactorsToIS(isExp, isAct, wRes, layerScale)
    } else {
        .evalQuietly(.applyWorkerToIS(
            isExp, isAct, worker, fitOnIdx, args, sampleCtx, wRes
        ))$value
    }
    linIS <- .toLinearMatrix(isOut[, qcPos, drop = FALSE], outScale)
    rsds <- .featureRSDPercent(linIS)
    if (all(is.na(rsds))) NA_real_ else stats::median(rsds, na.rm = TRUE)
}

.resolveCandGroupArg <- function(x, gCol) {
    cd <- SummarizedExperiment::colData(x)
    if (!is.null(gCol) && gCol %in% colnames(cd)) gCol else NULL
}

.hasHighLinearLoss <- function(lossInfo) {
    if (is.null(lossInfo)) {
        return(FALSE)
    }
    isTRUE(lossInfo$expectedLoss > 0.10) ||
        isTRUE(lossInfo$medianFeatureExpectedLoss > 0.10)
}

.warnCandLinearLoss <- function(
    x, spec, fitTarget, gCol, sampleCtx, candArgs,
    fromLayer = NULL, qcSamples = NULL
) {
    if (!identical(spec$step, "drift") || !identical(spec$id, "linear")) {
        return(invisible(NULL))
    }
    info <- .inspectDriftFitSet(
        x, fitTarget, group = .resolveCandGroupArg(x, gCol)
    )
    if (!isTRUE(info$hasStudy) || is.null(info$groupCol) ||
            info$nFitGroups < 2L) {
        return(invisible(NULL))
    }
    bCol <- .orDefault(sampleCtx$batchColName, "batch")
    lossInfo <- .linearDriftExpectedLoss(
        x, fitTarget, info$groupCol, batch = bCol, minFit = candArgs$minFit,
        fromLayer = fromLayer, qcSamples = qcSamples
    )
    if (.hasHighLinearLoss(lossInfo)) {
        .warnLinearExpectedLoss(
            info$groupCol, lossInfo$expectedLoss,
            maxFeatureLoss = lossInfo$maxFeatureExpectedLoss,
            nHighFeatures = lossInfo$nFeaturesHighExpectedLoss,
            medianFeatureLoss = lossInfo$medianFeatureExpectedLoss
        )
    }
    invisible(NULL)
}

.candLinearConfoundedRefusal <- function(x, spec, fitTarget, gCol, sampleCtx) {
    bCol <- .orDefault(sampleCtx$batchColName, "batch")
    reason <- .driftLinearConfoundedReason(
        x, spec, fitTarget,
        group = .resolveCandGroupArg(x, gCol), batch = bCol
    )
    if (is.null(reason)) {
        return(NULL)
    }
    list(status = "excluded", reason = as.character(reason))
}

.evalDriftOrBatchCandidate <- function(
    cand, x, layerRow, actFeat, actSamp, qcPos, evalQCPos,
    qcSamples, sampleCtx, candSeed, foldTargets = NULL
) {
    spec <- cand$spec
    gCol <- if (!is.null(sampleCtx$groupColName)) {
        sampleCtx$groupColName
    } else {
        "group"
    }
    bCol <- .orDefault(sampleCtx$batchColName, "batch")
    elig <- .checkCandidateEligibility(
        x, spec, layerRow, qcSamples, gCol, batchCol = bCol
    )
    if (!isTRUE(elig$ok)) {
        return(list(status = elig$status, reason = elig$reason))
    }
    if (identical(spec$step, "drift")) {
        hoRefusal <- .heldOutRefusal(spec$step, spec, cand$args)
        if (!is.na(hoRefusal)) {
            return(list(
                status = "excluded",
                reason = paste("cannot be scored on held-out QCs:", hoRefusal)
            ))
        }
    }
    wInfo <- .resolveCandidateWorker(
        spec, layerRow$scale, .rowScaleSpec(layerRow)
    )
    fitTarget <- if (identical(spec$fitOn, "pooledQC")) {
        qcPos
    } else {
        seq_len(sum(actSamp))
    }
    linRefusal <- .candLinearConfoundedRefusal(
        x, spec, fitTarget, gCol, sampleCtx
    )
    if (!is.null(linRefusal)) {
        return(linRefusal)
    }
    unknownStudyCurve <- identical(spec$step, "drift") &&
        .isCurveStudyUnknownGroups(
            x, spec, fitTarget,
            group = .resolveCandGroupArg(x, gCol),
            viaQcSamples = !is.null(qcSamples)
        )
    .warnCandLinearLoss(
        x, spec, fitTarget, gCol, sampleCtx, cand$args,
        fromLayer = layerRow$name, qcSamples = qcSamples
    )

    ran <- tryCatch(
        .withLocalSeed(candSeed, .evalQuietly({
            fullRes <- .runCandidateOnActive(
                x, spec, wInfo$worker, layerRow$name, actFeat, actSamp,
                fitTarget, cand$args, sampleCtx
            )
            hoRes <- .computeHoldoutQCMatrix(
                cand, x, wInfo, layerRow, actFeat, actSamp,
                qcPos, evalQCPos, sampleCtx, fullRes$values,
                foldTargets = foldTargets
            )
            isRSD <- .candidateISMedianRSD(
                x, spec, wInfo$worker, fullRes, layerRow$name, layerRow$scale,
                wInfo$outScale, actSamp, fitTarget, qcPos, cand$args, sampleCtx
            )
            list(full = fullRes$values, ho = hoRes, isRSD = isRSD)
        })),
        error = function(e) e
    )
    if (inherits(ran, "error")) {
        return(list(
            status = "failed", reason = conditionMessage(ran),
            unknownStudyCurve = unknownStudyCurve
        ))
    }
    starved <- ran$value$ho$unadjusted
    list(
        status = "ok",
        reason = "",
        outScale = wInfo$outScale,
        fullValues = ran$value$full,
        hoQCValues = if (length(starved) > 0L) NULL else ran$value$ho$values,
        hoQCLinear = if (length(starved) > 0L) NULL else ran$value$ho$linear,
        hoUnadjusted = starved,
        isRSD = ran$value$isRSD,
        warnings = ran$warnings,
        unknownStudyCurve = unknownStudyCurve
    )
}

## The candidate's worker on some of the active samples (`cols`, positions
## among them), fitted on `fitCols`.
.runCandidateOnColumns <- function(
    cand, x, worker, layerName, actFeat, actSamp, cols, fitCols, sampleCtx
) {
    mask <- rep(FALSE, ncol(x))
    mask[which(actSamp)[cols]] <- TRUE
    perSample <- c(
        "injectionOrder", "batchVec", "groupVec", "sampleRoles", "studyMask"
    )
    for (nm in intersect(perSample, names(sampleCtx))) {
        sampleCtx[[nm]] <- sampleCtx[[nm]][cols]
    }
    .runCandidateOnActive(
        x, cand$spec, worker, layerName, actFeat, mask,
        match(fitCols, cols), cand$args, sampleCtx
    )
}

## Samples a held-out fold has to run on. `"linear"`, `"loess"` and `"tGAM"`
## correct every batch from its own QCs only, so the batch of the held-out QC
## is enough. A batch with too few QCs left goes through a run over all
## samples, in which it is left uncorrected and reported.
.holdoutFoldColumns <- function(cand, fitCols, leftCol, batchVec) {
    allCols <- seq_along(batchVec)
    perBatch <- identical(cand$spec$step, "drift") &&
        cand$spec$id %in% c("linear", "loess", "tGAM")
    if (!perBatch) {
        return(allCols)
    }
    ownBatch <- which(batchVec == batchVec[leftCol])
    needed <- max(.driftMinFitPerBatch[[cand$spec$id]], cand$args$minFit)
    if (length(intersect(fitCols, ownBatch)) < needed) allCols else ownBatch
}

## Held-out prediction of one QC by an all-sample batch method: the model is
## refitted on every active sample except the held-out QC.
.holdoutAllSampleColumn <- function(
    cand, x, wInfo, layerRow, actFeat, actSamp, sampleCtx, rawSub, isSub,
    leftCol
) {
    runSliceFn <- function(trCols) {
        .runCandidateOnColumns(
            cand, x, wInfo$worker, layerRow$name, actFeat, actSamp,
            trCols, trCols, sampleCtx
        )
    }
    rd <- SummarizedExperiment::rowData(x)
    featModes <- if ("ionMode" %in% colnames(rd)) {
        as.character(rd$ionMode[actFeat])
    } else {
        NULL
    }
    isExp <- .internalStandardsOf(x)
    hasIsMode <- !is.null(isExp) &&
        "ionMode" %in% colnames(SummarizedExperiment::rowData(isExp))
    isModes <- if (hasIsMode) {
        as.character(SummarizedExperiment::rowData(isExp)$ionMode)
    } else {
        NULL
    }
    .predictAllSampleBatchHoldout(
        cand$spec$id, rawSub, isSub, leftCol, runSliceFn, sampleCtx$batchVec,
        featModes = featModes, isModes = isModes, reqK = cand$args$k
    )
}

## TRUE for each batch whose values differ between two matrices.
.batchesChanged <- function(newMat, oldMat, batchVec) {
    batches <- unique(batchVec)
    out <- vapply(batches, function(b) {
        bCols <- which(batchVec == b)
        !isTRUE(all.equal(
            newMat[, bCols, drop = FALSE], oldMat[, bCols, drop = FALSE],
            check.attributes = FALSE
        ))
    }, logical(1))
    stats::setNames(out, batches)
}

## Held-out prediction and batch-starvation flag for a single left-out QC.
.evalOneHoldoutFold <- function(
    cand, x, wInfo, layerRow, actFeat, actSamp, qcPos, leftCol,
    sampleCtx, rawSub, isSub, allSampleBatch, fullChanged, foldTarget = NULL
) {
    if (allSampleBatch) {
        val <- .holdoutAllSampleColumn(
            cand, x, wInfo, layerRow, actFeat, actSamp, sampleCtx,
            rawSub, isSub, leftCol
        )
        return(list(val = val, lin = NULL, starved = character()))
    }
    spec <- cand$spec
    foldX <- if (!is.null(foldTarget)) foldTarget$x else x
    foldLay <- if (!is.null(foldTarget)) {
        foldTarget$layerRow$name
    } else {
        layerRow$name
    }
    foldRaw <- if (!is.null(foldTarget)) {
        as.matrix(SummarizedExperiment::assay(foldX, foldLay))[
            actFeat, actSamp, drop = FALSE
        ]
    } else {
        rawSub
    }
    if (identical(spec$id, "none")) {
        lin <- as.numeric(.toLinearMatrix(
            foldRaw[, leftCol, drop = FALSE], foldTarget$scaleSpec
        ))
        return(list(
            val = foldRaw[, leftCol], lin = lin, starved = character()
        ))
    }
    batchVec <- sampleCtx$batchVec
    fitCols <- setdiff(qcPos, leftCol)
    cols <- .holdoutFoldColumns(cand, fitCols, leftCol, batchVec)
    hoVals <- .runCandidateOnColumns(
        cand, foldX, wInfo$worker, foldLay, actFeat, actSamp, cols,
        intersect(fitCols, cols), sampleCtx
    )$values
    val <- hoVals[, match(leftCol, cols), drop = FALSE]
    lin <- if (!is.null(foldTarget)) {
        fOutScale <- .resolveCandidateWorker(
            spec, foldTarget$layerRow$scale, foldTarget$scaleSpec
        )$outScale
        as.numeric(.toLinearMatrix(val, fOutScale))
    }
    leftBatch <- batchVec[leftCol]
    own <- which(batchVec[cols] == leftBatch)
    hoChanged <- .batchesChanged(
        hoVals[, own, drop = FALSE], foldRaw[, cols[own], drop = FALSE],
        batchVec[cols[own]]
    )
    wasStarved <- isTRUE(fullChanged[[leftBatch]]) && !hoChanged[[leftBatch]]
    starved <- if (wasStarved) leftBatch else character()
    list(val = val[, 1L], lin = lin, starved = starved)
}

## Corrects each evaluated QC with a model fitted without it. Also returns
## the batches the held-out fit left unadjusted although the fit on all QCs
## adjusts them (`unadjusted`): there the fit had too few QCs left, and its
## held-out values would only repeat the uncorrected input.
.computeHoldoutQCMatrix <- function(
    cand, x, wInfo, layerRow, actFeat, actSamp,
    qcPos, evalQCPos, sampleCtx, fullValues, foldTargets = NULL
) {
    if (length(evalQCPos) < 3L) {
        return(NULL)
    }
    spec <- cand$spec
    if (identical(spec$id, "none") && is.null(foldTargets)) {
        return(list(
            values = fullValues[, evalQCPos, drop = FALSE],
            linear = NULL,
            unadjusted = character()
        ))
    }
    rawSub <- as.matrix(SummarizedExperiment::assay(x, layerRow$name))[
        actFeat, actSamp, drop = FALSE
    ]
    isSub <- .extractModeIS(x, layerRow$name, actSamp, NULL)
    allSampleBatch <- identical(spec$step, "batch") &&
        spec$id %in% c("limmaBatch", "combat", "ruvIS")
    fullChanged <- .batchesChanged(fullValues, rawSub, sampleCtx$batchVec)
    folds <- lapply(seq_along(evalQCPos), function(k) {
        ft <- if (!is.null(foldTargets)) foldTargets[[k]] else NULL
        .evalOneHoldoutFold(
            cand, x, wInfo, layerRow, actFeat, actSamp, qcPos, evalQCPos[k],
            sampleCtx, rawSub, isSub, allSampleBatch, fullChanged, ft
        )
    })
    hoValues <- do.call(cbind, lapply(folds, `[[`, "val"))
    dimnames(hoValues) <- list(
        rownames(fullValues), colnames(fullValues)[evalQCPos]
    )
    hoLinear <- if (!is.null(foldTargets)) {
        m <- do.call(cbind, lapply(folds, `[[`, "lin"))
        dimnames(m) <- dimnames(hoValues)
        m
    }
    starved <- unique(unlist(lapply(folds, `[[`, "starved")))
    list(values = hoValues, linear = hoLinear, unadjusted = starved)
}

.scoreOneDriftOrBatchOut <- function(
    step, ro, cId, qcPos, hasHoldout, qcBatches, qcOrder, bootMatIdx,
    sampleCtx, loessTracker = NULL
) {
    nB <- max(1L, ncol(bootMatIdx))
    empty <- list(
        prim = NA_real_, boot = rep(NA_real_, nB), medHO = NA_real_,
        rmsHO = NA_real_, trainRSD = NA_real_, trendRSD = NA_real_,
        bR2 = NA_real_, isRSD = NA_real_, hoVec = NULL, rsdCurve = NULL,
        rle = NULL
    )
    if (!identical(ro$status, "ok")) {
        return(empty)
    }
    fullLin <- .toLinearMatrix(ro$fullValues, ro$outScale)
    fullLog2 <- .toLog2Matrix(ro$fullValues, ro$outScale)
    trRSD <- if (length(qcPos) >= 3L) {
        stats::median(
            .featureRSDPercent(fullLin[, qcPos, drop = FALSE]), na.rm = TRUE
        )
    } else {
        NA_real_
    }
    rle <- .sampleRLESummary(
        fullLog2, cId, sampleCtx$sampleRoles, .contextPositions(sampleCtx)
    )
    bR2 <- .computeMultiPCBatchR2(fullLog2, sampleCtx$batchVec)
    if (!hasHoldout || is.null(ro$hoQCValues)) {
        empty$trainRSD <- trRSD
        empty$bR2 <- bR2
        empty$isRSD <- ro$isRSD
        empty$rle <- rle
        return(empty)
    }
    hoLin <- if (!is.null(ro$hoQCLinear)) {
        ro$hoQCLinear
    } else {
        .toLinearMatrix(ro$hoQCValues, ro$outScale)
    }
    isDrift <- identical(step, "drift")
    isMultiBatchDrift <- isDrift &&
        length(unique(qcBatches[!is.na(qcBatches)])) > 1L
    hoVec <- if (isDrift) {
        .featureWithinBatchRSDPercent(hoLin, qcBatches)
    } else {
        .featureRSDPercent(hoLin)
    }
    medHO <- stats::median(hoVec, na.rm = TRUE)
    rmsHO <- .winsorizedRMS(hoVec)
    ## In multi-batch drift resamples, deduplicate per-batch held-out QCs so
    ## duplicate draws (e.g. drawing the same interior QC twice in a 4-QC
    ## batch) do not inject zero-variance degrees of freedom and bias resampled
    ## scores toward zero; single-batch drift uses the full resampled index.
    bootVec <- vapply(seq_len(ncol(bootMatIdx)), function(b) {
        idx <- bootMatIdx[, b]
        if (isDrift) {
            if (isMultiBatchDrift) {
                idx <- unique(idx)
            }
            subVec <- .featureWithinBatchRSDPercent(
                hoLin[, idx, drop = FALSE], qcBatches[idx]
            )
            stats::median(subVec, na.rm = TRUE)
        } else {
            subVec <- .featureRSDPercent(hoLin[, idx, drop = FALSE])
            .winsorizedRMS(subVec)
        }
    }, numeric(1))
    list(
        prim = if (isDrift) medHO else rmsHO,
        boot = bootVec,
        medHO = medHO,
        rmsHO = rmsHO,
        trainRSD = trRSD,
        trendRSD = if (isDrift) {
            .withinBatchTrendRSD(
                hoLin, qcBatches, qcOrder,
                loessTracker = loessTracker, methodId = cId
            )
        } else {
            NA_real_
        },
        bR2 = bR2,
        isRSD = ro$isRSD,
        hoVec = hoVec,
        rsdCurve = sort(hoVec[is.finite(hoVec)]),
        rle = rle
    )
}

.minorityDriftShareMin <- 0.15

.oneFeatureImprovedShare <- function(candVec, baseVec, margin) {
    if (is.null(candVec) || length(candVec) != length(baseVec)) {
        return(list(share = NA_real_, nImp = NA_integer_, nComp = NA_integer_))
    }
    ok <- is.finite(baseVec) & is.finite(candVec) & baseVec > 0
    nc <- as.integer(sum(ok))
    if (nc == 0L) {
        return(list(share = NA_real_, nImp = NA_integer_, nComp = 0L))
    }
    ni <- as.integer(sum((baseVec[ok] - candVec[ok]) / baseVec[ok] > margin))
    list(share = ni / nc, nImp = ni, nComp = nc)
}

## Share of active features whose held-out QC RSD drops by more than `margin`
## relative to the baseline `"none"`.
.featureImprovedShare <- function(perCand, meta, margin) {
    n <- length(meta$ids)
    naShare <- stats::setNames(rep(NA_real_, n), meta$ids)
    naInt <- stats::setNames(rep(NA_integer_, n), meta$ids)
    noneIdx <- if (!is.null(meta$noneId)) {
        match(meta$noneId, meta$ids)
    } else {
        NA_integer_
    }
    if (is.na(noneIdx) || is.null(perCand[[noneIdx]]$hoVec)) {
        return(list(share = naShare, nImproved = naInt, nComparable = naInt))
    }
    baseVec <- perCand[[noneIdx]]$hoVec
    rows <- lapply(seq_len(n), function(i) {
        if (i == noneIdx) {
            nc <- as.integer(sum(is.finite(baseVec) & baseVec > 0))
            return(list(share = 0, nImp = 0L, nComp = nc))
        }
        .oneFeatureImprovedShare(perCand[[i]]$hoVec, baseVec, margin)
    })
    list(
        share = stats::setNames(
            vapply(rows, `[[`, numeric(1), "share"), meta$ids
        ),
        nImproved = stats::setNames(
            vapply(rows, `[[`, integer(1), "nImp"), meta$ids
        ),
        nComparable = stats::setNames(
            vapply(rows, `[[`, integer(1), "nComp"), meta$ids
        )
    )
}

.canFlagMinorityDrift <- function(rule, meta) {
    isTRUE(rule$ranked) && !isTRUE(rule$cannotTell) &&
        !is.null(meta$noneId) && (meta$noneId %in% rule$topGroup)
}

## Summary caveat when the median held-out QC RSD stayed flat (`none` stayed in
## the top group without triggering `cannotTell`) while a correction improved a
## substantial share of features and the held-out RMS RSD beyond `margin`.
.minorityDriftNote <- function(rule, meta, perCand, featImp, elig, margin) {
    if (!.canFlagMinorityDrift(rule, meta)) {
        return(character())
    }
    noneIdx <- match(meta$noneId, meta$ids)
    rmsBase <- if (!is.na(noneIdx)) perCand[[noneIdx]]$rmsHO else NA_real_
    if (!is.finite(rmsBase) || rmsBase <= 0) {
        return(character())
    }
    rmsAll <- vapply(perCand, `[[`, numeric(1), "rmsHO")
    rmsGain <- (rmsBase - rmsAll) / rmsBase
    sh <- featImp$share
    qual <- which(
        elig & seq_along(meta$ids) != noneIdx &
            is.finite(sh) & sh >= .minorityDriftShareMin &
            is.finite(rmsGain) & rmsGain > margin
    )
    if (length(qual) == 0L) {
        return(character())
    }
    bestI <- qual[order(-sh[qual], -rmsGain[qual])][1L]
    sprintf(
        paste(
            "Note: although the median held-out QC RSD stayed flat,",
            "\"%s\" improved held-out QC RSD by more than %d%% in %.0f%%",
            "of features (%d/%d; held-out RMS RSD %.1f%% against %.1f%%",
            "for \"%s\"). Check `plotRunOrder()` for drift affecting a",
            "subset of features."
        ),
        meta$ids[bestI], round(100 * margin), 100 * sh[bestI],
        featImp$nImproved[bestI], featImp$nComparable[bestI],
        rmsAll[bestI], rmsBase, meta$noneId
    )
}

.appendMinorityDriftNote <- function(
    rule, isBatch, meta, perCand, elig, margin
) {
    if (isBatch) {
        return(list(rule = rule, featImp = NULL))
    }
    featImp <- .featureImprovedShare(perCand, meta, margin)
    minNote <- .minorityDriftNote(rule, meta, perCand, featImp, elig, margin)
    if (length(minNote) > 0L) {
        rule$summary <- paste(rule$summary, minNote)
    }
    list(rule = rule, featImp = featImp)
}

## Reason for an unranked step when a candidate's held-out fits left a batch
## unadjusted (see `.computeHoldoutQCMatrix()`); `character()` when none did.
.describeStarvedHoldouts <- function(rawOuts, ids, qcPos, batchVec) {
    hit <- vapply(
        rawOuts, function(ro) length(ro$hoUnadjusted) > 0L, logical(1)
    )
    if (!any(hit)) {
        return(character())
    }
    qcPerBatch <- table(batchVec[qcPos])
    parts <- vapply(which(hit), function(i) {
        bNames <- rawOuts[[i]]$hoUnadjusted
        sprintf(
            "\"%s\" adjusted nothing in %s", ids[i],
            paste(
                sprintf(
                    "batch %s (%d QCs)", bNames,
                    as.integer(qcPerBatch[bNames])
                ),
                collapse = ", "
            )
        )
    }, character(1))
    paste0(
        "This step is unranked: with one QC left out of the fit, ",
        paste(parts, collapse = "; "),
        ", although the fit on all QCs adjusts it. Its held-out score would ",
        "only repeat \"none\", so no method is ranked. Add pooled QCs to ",
        "those batches, or assess without that candidate."
    )
}

## Drift gives no suggestion when too few QCs can be held out (`plan$enough`,
## `.enoughHeldOutQCs()`), or when fewer than two candidates could be scored,
## so that nothing was compared: the scores stay, not ranked. Otherwise it
## names a method only when the two halves of the resamples name the same one
## (`.selectWithHalves()`). `conclude` is passed to `.applySelectionRule()`.
.driftBatchSelection <- function(
    rawOuts, meta, primScores, bootScores, elig, hasHoldout, plan,
    qcPos, sampleCtx, margin, conclude = TRUE
) {
    starvedNote <- .describeStarvedHoldouts(
        rawOuts, meta$ids, qcPos, sampleCtx$batchVec
    )
    tooFew <- if (isFALSE(plan$enough)) plan$note else character()
    if (length(starvedNote) > 0L) {
        return(.unrankedRuleResult(primScores, c(starvedNote, tooFew)))
    }
    if (!hasHoldout || length(tooFew) > 0L) {
        return(.unrankedRuleResult(primScores, plan$note))
    }
    nothing <- .nothingComparedRule(primScores, rawOuts, meta, elig)
    if (!is.null(nothing)) {
        return(nothing)
    }
    .markTieBreak(.selectWithHalves(
        primScores, bootScores, meta$complexity, meta$grades, elig,
        baselineId = meta$noneId, margin = margin, unitLabel = "% RSD",
        conclude = conclude
    ), primScores, "% RSD")
}

## A check that ranks compares nothing when fewer than two of its candidates
## could be scored: then it names no method, and the scores stay, unranked,
## with `.describeNothingCompared()`'s reason. NULL when at least two were
## scored. Shared across all ranking checks: drift, normalization with a
## measured factor, and imputation.
.nothingComparedRule <- function(
    primScores, rawOuts, meta, elig, cannotTell = "whether a correction helps",
    selfRef = NULL
) {
    scored <- elig & is.finite(primScores)
    if (sum(scored) >= 2L) {
        return(NULL)
    }
    .unrankedRuleResult(primScores, .describeNothingCompared(
        rawOuts, meta, scored, cannotTell, selfRef
    ))
}

## Why a check compares nothing when fewer than two candidates could be
## scored (for example "none" and a method that a batch with too few pooled
## QCs excludes): no suggestion, which candidate was scored, what the check
## therefore cannot tell (`cannotTell`), and why each other candidate was
## not scored (`selfRef`: candidates scored on the benchmark itself).
.describeNothingCompared <- function(
    rawOuts, meta, scored, cannotTell = "whether a correction helps",
    selfRef = NULL
) {
    why <- vapply(which(!scored), function(i) {
        ro <- rawOuts[[i]]
        reason <- if (!identical(ro$status, "ok")) {
            sprintf("%s: %s", ro$status, sub("[.]\\s*$", "", ro$reason))
        } else if (isTRUE(ro$unknownStudyCurve)) {
            .curveStudyUnknownGroupsReason
        } else if (isTRUE(selfRef[i])) {
            "uses the benchmark measuredFactor itself"
        } else if (isTRUE(meta$usesLabels[[i]])) {
            "excluded from ranking: uses group labels"
        } else if (isTRUE(meta$baselineOnly[[i]])) {
            "baseline reference only"
        } else {
            "not scored"
        }
        sprintf("\"%s\" (%s)", meta$ids[[i]], reason)
    }, character(1))
    lead <- if (sum(scored) == 1L) {
        sprintf(
            "only one candidate could be scored (\"%s\")", meta$ids[scored]
        )
    } else {
        "no candidate could be scored"
    }
    sprintf(
        paste(
            "No suggestion: %s, so nothing was compared and this check cannot",
            "tell %s. Not compared: %s."
        ),
        lead, cannotTell, paste(why, collapse = "; ")
    )
}

.assessQCFreeStudyDrift <- function(
    x, batch, layerRow, qcSamples, sampleCtx
) {
    .evaluateStudyDrift(
        x, batch = batch, from = layerRow$name, qcSamples = qcSamples
    )
}

.maybeQCFreeStudyDrift <- function(
    step, hasHoldout, qcPos, x, batch, layerRow, qcSamples, sampleCtx
) {
    if (!identical(step, "drift") || hasHoldout || length(qcPos) >= 3L) {
        return(NULL)
    }
    .assessQCFreeStudyDrift(x, batch, layerRow, qcSamples, sampleCtx)
}

.appendStudyDriftSummary <- function(summaryTxt, studyDriftChk) {
    if (is.null(studyDriftChk)) {
        return(summaryTxt)
    }
    paste(summaryTxt, studyDriftChk$note)
}

.driftBatchNResamples <- function(rule, hasHoldout, isBatch, nBoot) {
    if (isBatch || !isTRUE(hasHoldout)) {
        return(0L)
    }
    if (isTRUE(rule$ranked) || !is.null(rule$nValidBoot)) {
        return(as.integer(nBoot))
    }
    0L
}

.scoreDriftOrBatchTable <- function(
    step, candSpecs, rawOuts, x, layerRow, actSamp, qcPos, evalQCPos,
    sampleCtx, group, batch, nBoot, margin, plan = list(note = ""),
    conclude = TRUE, qcSamples = NULL, loessTracker = NULL,
    warnUnknownStudyCurve = TRUE
) {
    hasHoldout <- length(evalQCPos) >= 3L
    qcBatches <- sampleCtx$batchVec[evalQCPos]
    qcOrder <- sampleCtx$injectionOrder[evalQCPos]
    bootMatIdx <- if (hasHoldout) {
        .stratifiedBootIndices(qcBatches, nBoot)
    } else {
        matrix(integer(), nrow = 0L, ncol = 0L)
    }
    meta <- .candidateMetaVectors(candSpecs)
    ownLoessTracker <- is.null(loessTracker)
    tracker <- if (ownLoessTracker) .newLoessWarnTracker() else loessTracker
    perCand <- lapply(seq_along(candSpecs), function(i) {
        .scoreOneDriftOrBatchOut(
            step, rawOuts[[i]], meta$ids[i], qcPos, hasHoldout,
            qcBatches, qcOrder, bootMatIdx, sampleCtx,
            loessTracker = tracker
        )
    })
    if (ownLoessTracker) {
        .emitLoessWarningSummary(tracker)
    }
    primScores <- stats::setNames(
        vapply(perCand, `[[`, numeric(1), "prim"), meta$ids
    )
    bootScores <- do.call(rbind, lapply(perCand, `[[`, "boot"))
    rownames(bootScores) <- meta$ids
    unknownStudyCurve <- vapply(
        rawOuts, function(r) isTRUE(r$unknownStudyCurve), logical(1)
    )
    if (isTRUE(warnUnknownStudyCurve) && any(unknownStudyCurve)) {
        .warnCurveStudyUnknownGroups()
    }
    elig <- stats::setNames(
        .okStatusMask(rawOuts) & !meta$usesLabels & !meta$baselineOnly &
            !unknownStudyCurve,
        meta$ids
    )
    isBatch <- identical(step, "batch")
    withinBatchRSD <- identical(step, "drift") && hasHoldout &&
        length(unique(qcBatches[!is.na(qcBatches)])) > 1L
    rule <- if (isBatch) {
        .batchNumbersOnlyRule(
            rawOuts, meta, primScores, hasHoldout, plan, qcPos, sampleCtx
        )
    } else {
        .driftBatchSelection(
            rawOuts, meta, primScores, bootScores, elig, hasHoldout, plan,
            qcPos, sampleCtx, margin, conclude
        )
    }
    minRes <- .appendMinorityDriftNote(
        rule, isBatch, meta, perCand, elig, margin
    )
    rule <- minRes$rule
    featImp <- minRes$featImp
    if (withinBatchRSD) {
        rule$summary <- paste(rule$summary, .withinBatchDriftSummaryNote)
    }
    studyDriftChk <- .maybeQCFreeStudyDrift(
        step, hasHoldout, qcPos, x, batch, layerRow, qcSamples, sampleCtx
    )
    rule$summary <- .appendStudyDriftSummary(rule$summary, studyDriftChk)
    designChk <- .evaluateDesignConfounding(
        x, sampleCtx$groupColName, batch,
        .selectSampleMask(x, "study", qcSamples = qcSamples)
    )
    rule$summary <- paste(
        rule$summary, .designCheckSentence(step, designChk, batch)
    )
    tbl <- .assembleDriftBatchDf(
        step, meta, candSpecs, rawOuts, rule, perCand, elig,
        featImp = featImp
    )
    res <- .buildDriftBatchResult(
        step, rule, tbl, perCand, meta, evalQCPos, designChk,
        .driftBatchNResamples(rule, hasHoldout, isBatch, nBoot),
        plan$record,
        withinBatchRSD = withinBatchRSD, featImp = featImp
    )
    res$diagnostics$studyDrift <- studyDriftChk
    if (any(unknownStudyCurve)) {
        res$diagnostics$unknownStudyCurve <- TRUE
    }
    if (isBatch) {
        res$diagnostics$numbersOnly <- TRUE
    }
    res
}

## Explains why the batch check reports diagnostic metrics without naming a
## single method.
.batchNumbersOnlyReason <- paste(
    "The batch check shows numbers only and names no method: held-out",
    "pooled-QC precision alone cannot tell which batch correction is better,",
    "because pooled QCs cannot show a correction that also removes",
    "biological differences, nor a design in which batch and group are",
    "mixed up. The held-out QC numbers are shown for information; you choose",
    "the batch method."
)

## The batch check is reported unranked: its scores stay, with the
## reason, and with why a held-out fit adjusted nothing or why no QC could be
## held out, when that happened.
.batchNumbersOnlyRule <- function(
    rawOuts, meta, primScores, hasHoldout, plan, qcPos, sampleCtx
) {
    starvedNote <- .describeStarvedHoldouts(
        rawOuts, meta$ids, qcPos, sampleCtx$batchVec
    )
    .unrankedRuleResult(primScores, c(
        .batchNumbersOnlyReason, starvedNote, if (!hasHoldout) plan$note
    ))
}

## Formats the batch x group confounding check (paired with batch-label
## criteria), naming the batch column checked. The batch check ranks nothing,
## so for it the sentence speaks of its numbers.
.designCheckSentence <- function(step, chk, column = NULL) {
    what <- paste0(
        "Batch x group design check",
        if (!is.null(column)) sprintf(" (batch column \"%s\")", column)
    )
    if (!isTRUE(chk$checked)) {
        return(sprintf("%s not done: %s", what, chk$note))
    }
    if (!isTRUE(chk$confounded)) {
        return(sprintf("%s: %s", what, chk$note))
    }
    judged <- if (identical(step, "batch")) {
        "held-out QC numbers of the batch check"
    } else {
        paste(step, "ranking")
    }
    sprintf(
        paste(
            "%s: %s Batch and group are confounded, so the %s",
            "should not be relied on: a correction can remove group",
            "differences along with the batch effect."
        ),
        what, chk$note, judged
    )
}

## Appended to multi-batch `assessDrift()` summaries when held-out QC RSD is
## computed within-batch: states what was judged, clarifies that
## `trainingQCRSD` stays run-wide, and directs between-batch offset checks to
## `assessBatch()` or the `batch` stage of `assessPipelines()`.
.withinBatchDriftSummaryNote <- paste(
    "Scored within-batch (`trainingQCRSD` is run-wide); differences between",
    "batches (batch offsets) are not judged (use `assessBatch()` or the",
    "`batch` stage of `assessPipelines()`)."
)

.isWithinBatchDriftAssessment <- function(x) {
    if (isTRUE(x$diagnostics$withinBatchRSD)) {
        return(TRUE)
    }
    identical(x$step, "pipelines") &&
        isTRUE(x$diagnostics$driftCheck$diagnostics$withinBatchRSD)
}

## `heldOutRecord` (drift only; `.heldOutRecord()`) is added to the
## diagnostics: whether too few QCs could be held out, and the numbers.
.buildDriftBatchResult <- function(
    step, rule, tbl, perCand, meta, evalQCPos, designChk, nResamples,
    heldOutRecord = NULL, withinBatchRSD = FALSE, featImp = NULL
) {
    rleList <- Filter(Negate(is.null), lapply(perCand, `[[`, "rle"))
    rsdList <- stats::setNames(lapply(perCand, `[[`, "rsdCurve"), meta$ids)
    c(list(
        ranked = rule$ranked,
        primaryCriterion = if (identical(step, "drift")) {
            "heldOutMedianRSD"
        } else {
            "heldOutRmsRSD"
        },
        primaryUnit = "% RSD",
        suggested = rule$suggested,
        topGroup = rule$topGroup,
        marginAbs = rule$marginAbs,
        nResamples = nResamples
    ), .agreementFields(rule), .tieBreakFields(rule), list(
        summary = rule$summary,
        table = tbl,
        diagnostics = c(
            list(
                nEvaluatedQCs = length(evalQCPos),
                designConfounding = designChk
            ),
            if (!is.null(featImp)) {
                list(improvedFeatureShare = featImp$share)
            },
            if (isTRUE(withinBatchRSD)) list(withinBatchRSD = TRUE),
            heldOutRecord
        ),
        plotData = list(
            rsdCurves = Filter(Negate(is.null), rsdList),
            rleSummary = if (length(rleList) > 0L) {
                do.call(rbind, rleList)
            } else {
                NULL
            }
        )
    ))
}

.singleCandidateNote <- function(sp, ro, isSelfRef, dropsFC) {
    if (!identical(ro$status, "ok")) {
        return(ro$reason)
    }
    if (length(ro$hoUnadjusted) > 0L) {
        return(sprintf(
            "not scored: held-out fit adjusted nothing in batch %s",
            paste(ro$hoUnadjusted, collapse = ", ")
        ))
    }
    if (isTRUE(ro$unknownStudyCurve)) {
        return(.curveStudyUnknownGroupsReason)
    }
    if (isTRUE(isSelfRef)) {
        return("uses the benchmark measuredFactor itself")
    }
    if (sp$usesLabels) {
        return("excluded from ranking: uses group labels")
    }
    if (sp$baselineOnly) {
        return("baseline reference only")
    }
    if (isTRUE(dropsFC)) {
        return(paste(
            "drops logFC units: not compatible with fold changes",
            "(goal = \"foldChange\")"
        ))
    }
    ""
}

.candidateNotes <- function(candSpecs, rawOuts, selfRef = NULL, goal = NULL) {
    isFC <- identical(goal, "foldChange")
    vapply(seq_along(candSpecs), function(i) {
        sp <- candSpecs[[i]]$spec
        sRef <- !is.null(selfRef) && isTRUE(selfRef[i])
        drops <- isFC && !sp$preservesFoldChange
        .singleCandidateNote(sp, rawOuts[[i]], sRef, drops)
    }, character(1))
}

.assembleDriftBatchDf <- function(
    step, meta, candSpecs, rawOuts, rule, perCand, elig, featImp = NULL
) {
    primScores <- stats::setNames(
        vapply(perCand, `[[`, numeric(1), "prim"), meta$ids
    )
    baseDf <- .candidateBaseTable(meta, rawOuts, primScores, rule, elig)
    notes <- .candidateNotes(candSpecs, rawOuts)
    medHO <- vapply(perCand, `[[`, numeric(1), "medHO")
    rmsHO <- vapply(perCand, `[[`, numeric(1), "rmsHO")
    trRSD <- vapply(perCand, `[[`, numeric(1), "trainRSD")
    isRsd <- vapply(perCand, `[[`, numeric(1), "isRSD")
    isCirc <- vapply(
        candSpecs, function(cs) identical(cs$spec$isMode, "source"), logical(1)
    )
    impShare <- if (!is.null(featImp)) {
        unname(featImp$share)
    } else {
        rep(NA_real_, length(meta$ids))
    }
    extraDf <- if (identical(step, "drift")) {
        data.frame(
            heldOutMedianRSD = medHO,
            heldOutRmsRSD = rmsHO,
            improvedFeatureShare = impShare,
            trainingQCRSD = trRSD,
            withinBatchTrend = vapply(perCand, `[[`, numeric(1), "trendRSD"),
            isRSD = isRsd,
            isCircular = isCirc,
            reason = notes,
            stringsAsFactors = FALSE
        )
    } else {
        data.frame(
            heldOutRmsRSD = rmsHO,
            heldOutMedianRSD = medHO,
            trainingQCRSD = trRSD,
            batchR2 = vapply(perCand, `[[`, numeric(1), "bR2"),
            isRSD = isRsd,
            isCircular = isCirc,
            reason = notes,
            stringsAsFactors = FALSE
        )
    }
    cbind(baseDf, extraDf)
}

.extractMeasuredBenchmarkLog2 <- function(
    x, measuredFactor, actSamp, studyPos, warnedEnv = NULL
) {
    if (is.null(measuredFactor)) {
        return(NULL)
    }
    cd <- SummarizedExperiment::colData(x)
    if (!.isSingleString(measuredFactor) || !measuredFactor %in% colnames(cd)) {
        .mastroAbort(c(
            "Column {.val {measuredFactor}} not found in {.code colData(x)}.",
            "i" = paste(
                "Pass a positive dilution column in {.arg measuredFactor}",
                "or leave {.code measuredFactor = NULL}."
            )
        ))
    }
    studyIds <- if (!is.null(colnames(x))) {
        colnames(x)[actSamp][studyPos]
    } else {
        NULL
    }
    vals <- .transformMeasuredFactorColumn(
        cd[[measuredFactor]][actSamp][studyPos],
        measuredFactor,
        sampleIds = studyIds,
        warnedEnv = warnedEnv,
        studyMask = rep(TRUE, length(studyPos))
    )
    pos <- is.finite(vals) & (vals > 0)
    if (sum(pos) < 4L) {
        needTxt <- if (identical(measuredFactor, "specificGravity")) {
            paste(
                "Column {.val {measuredFactor}} needs >= 4 study values in",
                "(1.000, 1.100] (positive `SG - 1`) to benchmark sample",
                "normalization."
            )
        } else {
            paste(
                "Column {.val {measuredFactor}} needs >= 4 positive study",
                "values to benchmark sample normalization."
            )
        }
        .mastroAbort(needTxt, class = "mastro_error_requirement")
    }
    out <- rep(NA_real_, length(vals))
    out[pos] <- log2(vals[pos])
    out
}

.nonBlankActivePos <- function(x, actSamp) {
    roles <- .sampleRoles(x)[actSamp]
    nonBlank <- which(!roles %in% c("processBlank", "solventBlank"))
    pos <- which(!roles %in% c("processBlank", "solventBlank", "dilutionQC"))
    if (length(pos) > 0L) {
        pos
    } else if (length(nonBlank) > 0L) {
        nonBlank
    } else {
        seq_len(sum(actSamp))
    }
}

.collectCandFactorCols <- function(candSpecs) {
    out <- list()
    for (cand in candSpecs) {
        isMf <- identical(cand$spec$id, "measuredFactor") &&
            is.null(cand$args$factorFeature) &&
            !isTRUE(cand$args$alreadyApplied)
        if (isMf) {
            out[[length(out) + 1L]] <- cand$args$factorColumn
        }
    }
    out
}

.assessNormStep <- function(
    candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcPos, dilPos,
    qcSamples, sampleCtx, measuredFactor, nBoot, margin, seed, BPPARAM
) {
    warnedEnv <- new.env(parent = emptyenv())
    warnedEnv$sgLikeCols <- character()
    mfLog2 <- .extractMeasuredBenchmarkLog2(
        x, measuredFactor, actSamp, studyPos, warnedEnv = warnedEnv
    )
    .warnMeasuredFactorColumns(
        x, .collectCandFactorCols(candSpecs), actSamp, studyPos, warnedEnv
    )
    rawSub <- as.matrix(SummarizedExperiment::assay(x, layerRow$name))[
        actFeat, actSamp, drop = FALSE
    ]
    rawLog2 <- .toLog2Matrix(rawSub, .rowScaleSpec(layerRow))
    rdAct <- SummarizedExperiment::rowData(x)
    ionModes <- if ("ionMode" %in% colnames(rdAct)) {
        as.character(rdAct$ionMode[actFeat])
    } else {
        NULL
    }
    symProf <- .studySymmetryProfile(
        rawSub, rawLog2, layerRow$scale, studyPos, qcPos,
        sampleRoles = sampleCtx$sampleRoles, ionMode = ionModes
    )
    gCol <- if (!is.null(sampleCtx$groupColName)) {
        sampleCtx$groupColName
    } else {
        "group"
    }

    rawOuts <- BiocParallel::bplapply(seq_along(candSpecs), function(i) {
        cand <- candSpecs[[i]]
        cSeed <- .candidateSeed(seed, paste0("normalization:", cand$candId))
        elig <- .checkCandidateEligibility(
            x, cand$spec, layerRow, qcSamples, gCol
        )
        if (!isTRUE(elig$ok)) {
            return(list(status = elig$status, reason = elig$reason))
        }
        wInfo <- .resolveCandidateWorker(
            cand$spec, layerRow$scale, .rowScaleSpec(layerRow)
        )
        fitIdx <- if (identical(cand$spec$fitOn, "pooledQC")) {
            qcPos
        } else if (identical(cand$spec$fitOn, "study")) {
            studyPos
        } else {
            .nonBlankActivePos(x, actSamp)
        }
        ran <- tryCatch(
            .withLocalSeed(cSeed, .evalQuietly(.runCandidateOnActive(
                x, cand$spec, wInfo$worker, layerRow$name, actFeat, actSamp,
                fitIdx, cand$args, sampleCtx
            ))),
            error = function(e) e
        )
        if (inherits(ran, "error")) {
            return(list(status = "failed", reason = conditionMessage(ran)))
        }
        list(
            status = "ok", reason = "", outScale = wInfo$outScale,
            values = ran$value$values
        )
    }, BPPARAM = BPPARAM)

    .scoreNormOutputs(
        candSpecs, rawOuts, rawLog2, studyPos, qcPos, dilPos,
        sampleCtx, mfLog2, measuredFactor, symProf, nBoot, margin,
        ionModes = ionModes
    )
}

.scoreOneNormOut <- function(
    ro, cId, rawLog2, studyPos, qcPos, dilPos, sampleCtx, mfLog2, bootIdx
) {
    empty <- list(
        prim = NA_real_, boot = rep(NA_real_, ncol(bootIdx)),
        qcRSD = NA_real_, stRLE = NA_real_, dilErr = NA_real_,
        estFac = NULL, rle = NULL, rsdCurve = NULL
    )
    if (!identical(ro$status, "ok")) {
        return(empty)
    }
    nLog2 <- .toLog2Matrix(ro$values, ro$outScale)
    nLin <- .toLinearMatrix(ro$values, ro$outScale)
    estFac <- MatrixGenerics::colMedians(
        rawLog2[, studyPos, drop = FALSE] - nLog2[, studyPos, drop = FALSE],
        na.rm = TRUE
    )
    names(estFac) <- colnames(rawLog2)[studyPos]
    stSub <- nLog2[, studyPos, drop = FALSE]
    stRle <- stSub - MatrixGenerics::rowMedians(stSub, na.rm = TRUE)
    stRLE <- stats::sd(
        MatrixGenerics::colMedians(stRle, na.rm = TRUE), na.rm = TRUE
    )
    qVec <- if (length(qcPos) >= 3L) {
        .featureRSDPercent(nLin[, qcPos, drop = FALSE])
    } else {
        numeric()
    }
    dilErr <- if (length(dilPos) >= 2L) {
        dSub <- nLog2[, dilPos, drop = FALSE]
        max(abs(MatrixGenerics::colMedians(dSub - dSub[, 1L], na.rm = TRUE)))
    } else {
        NA_real_
    }
    ag <- if (!is.null(mfLog2)) {
        .scoreMeasuredFactorAgreement(estFac, mfLog2, bootIdx)
    } else {
        list(score = NA_real_, boot = rep(NA_real_, ncol(bootIdx)))
    }
    qMed <- if (length(qVec) > 0L) {
        stats::median(qVec, na.rm = TRUE)
    } else {
        NA_real_
    }
    list(
        prim = ag$score,
        boot = ag$boot,
        qcRSD = qMed,
        stRLE = stRLE,
        dilErr = dilErr,
        estFac = estFac,
        rle = .sampleRLESummary(
            nLog2, cId, sampleCtx$sampleRoles, .contextPositions(sampleCtx)
        ),
        rsdCurve = if (length(qVec) > 0L) sort(qVec[is.finite(qVec)]) else NULL
    )
}

.minNormCommonCoverage <- 0.50

.normCommonSupportInfo <- function(
    estFacList, mfLog2, studyIds, eligBase, ids
) {
    benchMask <- is.finite(mfLog2)
    nBench <- as.integer(sum(benchMask))
    suppList <- lapply(seq_along(ids), function(i) {
        ef <- estFacList[[i]]
        if (is.null(ef)) {
            rep(FALSE, length(mfLog2))
        } else {
            is.finite(ef) & benchMask
        }
    })
    nSupp <- vapply(suppList, function(m) as.integer(sum(m)), integer(1))
    covFrac <- if (nBench > 0L) nSupp / nBench else rep(NA_real_, length(ids))
    lowSuppMask <- eligBase & (nSupp < 4L)
    compMask <- eligBase & (nSupp >= 4L)
    commonMask <- if (sum(compMask) >= 2L) {
        Reduce(`&`, suppList[compMask], init = benchMask)
    } else {
        benchMask
    }
    nCommon <- as.integer(sum(commonMask))
    commonCov <- if (nBench > 0L) nCommon / nBench else NA_real_
    list(
        benchMask = benchMask, nBench = nBench,
        suppList = suppList, nSupp = nSupp, covFrac = covFrac,
        eligBase = eligBase, lowSuppMask = lowSuppMask,
        compMask = compMask, commonMask = commonMask,
        nCommon = nCommon, commonCov = commonCov,
        commonIds = studyIds[commonMask],
        incompleteIds = ids[eligBase & nSupp < nBench]
    )
}

.warnPartialNormCoverage <- function(covInfo, ids) {
    if (any(covInfo$lowSuppMask)) {
        lowTxt <- paste(
            sprintf(
                "\"%s\" (%d/%d)", ids[covInfo$lowSuppMask],
                covInfo$nSupp[covInfo$lowSuppMask], covInfo$nBench
            ),
            collapse = ", "
        )
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Normalization candidate(s) with fewer than 4",
                        "benchmark-supported study sample(s): %s; ranking",
                        "withheld."
                    ),
                    lowTxt
                )),
                "i" = paste(
                    "Provide benchmark coverage for at least 4 study samples",
                    "per candidate, or exclude incomplete candidates before",
                    "ranking."
                )
            ),
            class = "mastro_warning_assumption"
        )
        return(invisible(NULL))
    }
    if (sum(covInfo$compMask) < 2L || covInfo$nCommon >= covInfo$nBench) {
        return(invisible(NULL))
    }
    pct <- 100 * covInfo$commonCov
    if (covInfo$nCommon < 4L) {
        .mastroWarn(
            c(
                sprintf(
                    paste(
                        "Comparable candidates share only %d/%d",
                        "benchmark-supported study sample(s) (need >= 4);",
                        "ranking withheld."
                    ),
                    covInfo$nCommon, covInfo$nBench
                ),
                "i" = .cliLiteral(sprintf(
                    "Incomplete coverage in: %s.",
                    .formatExamples(covInfo$incompleteIds)
                ))
            ),
            class = "mastro_warning_assumption"
        )
        return(invisible(NULL))
    }
    if (covInfo$commonCov < .minNormCommonCoverage) {
        .mastroWarn(
            c(
                sprintf(
                    paste(
                        "Comparable candidates overlap on only %d/%d (%.0f%%)",
                        "benchmark-supported study samples (< %.0f%%",
                        "required); ranking withheld."
                    ),
                    covInfo$nCommon, covInfo$nBench, pct,
                    100 * .minNormCommonCoverage
                ),
                "i" = .cliLiteral(sprintf(
                    "Incomplete coverage in: %s.",
                    .formatExamples(covInfo$incompleteIds)
                ))
            ),
            class = "mastro_warning_assumption"
        )
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            sprintf(
                paste(
                    "Normalization comparison was restricted to the %d/%d",
                    "(%.0f%%) common benchmark-supported study samples",
                    "normalized by all comparable candidates."
                ),
                covInfo$nCommon, covInfo$nBench, pct
            ),
            "i" = .cliLiteral(sprintf(
                "Incomplete coverage in: %s.",
                .formatExamples(covInfo$incompleteIds)
            ))
        ),
        class = "mastro_warning_assumption"
    )
    invisible(NULL)
}

.scoreOneNormCommonMF <- function(estFac, mfLog2, commonMask, bootIdx) {
    if (is.null(estFac)) {
        return(list(score = NA_real_, boot = rep(NA_real_, ncol(bootIdx))))
    }
    if (sum(commonMask) >= 4L) {
        return(.scoreMeasuredFactorAgreement(
            estFac[commonMask], mfLog2[commonMask], bootIdx
        ))
    }
    .scoreMeasuredFactorAgreement(estFac, mfLog2, bootIdx)
}

.normCoverageRule <- function(
    covInfo, ruleScores, bootScores, rawOuts, meta, elig, selfRef, margin
) {
    if (any(covInfo$lowSuppMask)) {
        suppTxt <- paste(
            sprintf(
                "\"%s\" (%d/%d)", meta$ids[covInfo$eligBase],
                covInfo$nSupp[covInfo$eligBase], covInfo$nBench
            ),
            collapse = ", "
        )
        lowTxt <- paste(
            sprintf(
                "\"%s\" (%d/%d)", meta$ids[covInfo$lowSuppMask],
                covInfo$nSupp[covInfo$lowSuppMask], covInfo$nBench
            ),
            collapse = ", "
        )
        return(.unrankedRuleResult(
            ruleScores,
            sprintf(
                paste(
                    "No suggestion: candidate(s) %s have fewer than 4",
                    "benchmark-supported study sample(s), so comparable",
                    "candidates cannot be ranked on a shared sample set.",
                    "Per-candidate support: %s."
                ),
                lowTxt, suppTxt
            )
        ))
    }
    tooFew <- sum(covInfo$compMask) >= 2L && covInfo$nCommon < 4L
    if (tooFew) {
        suppTxt <- paste(
            sprintf(
                "\"%s\" (%d/%d)", meta$ids[covInfo$compMask],
                covInfo$nSupp[covInfo$compMask], covInfo$nBench
            ),
            collapse = ", "
        )
        return(.unrankedRuleResult(
            ruleScores,
            sprintf(
                paste(
                    "No suggestion: comparable candidates share only %d/%d",
                    "benchmark-supported study sample(s) (need at least 4",
                    "common samples for a paired comparison). Per-candidate",
                    "support: %s."
                ),
                covInfo$nCommon, covInfo$nBench, suppTxt
            )
        ))
    }
    rule <- .nothingComparedRule(
        ruleScores, rawOuts, meta, elig, "whether a normalization helps",
        selfRef
    ) %||% .markTieBreak(.selectWithHalves(
        ruleScores, bootScores, meta$complexity, meta$grades, elig,
        baselineId = meta$noneId, margin = margin, unitLabel = "log2 SD"
    ), ruleScores, "log2 SD")
    lowCov <- sum(covInfo$compMask) >= 2L &&
        covInfo$commonCov < .minNormCommonCoverage
    if (lowCov && isTRUE(rule$ranked)) {
        rule <- .withholdRanking(
            rule,
            sprintf(
                paste(
                    "No suggestion: comparable candidates overlap on only",
                    "%d/%d (%.0f%%) benchmark-supported study samples",
                    "(below the %.0f%% common-coverage minimum; incomplete",
                    "coverage in %s). Scores shown were computed on the %d",
                    "shared samples."
                ),
                covInfo$nCommon, covInfo$nBench, 100 * covInfo$commonCov,
                100 * .minNormCommonCoverage,
                .formatExamples(covInfo$incompleteIds), covInfo$nCommon
            )
        )
    }
    rule
}

.scoreNormOutputs <- function(
    candSpecs, rawOuts, rawLog2, studyPos, qcPos, dilPos,
    sampleCtx, mfLog2, measuredFactor, symProf, nBoot, margin,
    ionModes = NULL
) {
    meta <- .candidateMetaVectors(candSpecs)
    studyIds <- colnames(rawLog2)[studyPos]
    selfRef <- vapply(candSpecs, function(cs) {
        .usesBenchmarkFactor(
            cs$spec$id, cs$args$factorColumn, measuredFactor,
            factorFeature = cs$args$factorFeature,
            alreadyApplied = isTRUE(cs$args$alreadyApplied)
        )
    }, logical(1))
    elig <- stats::setNames(
        .okStatusMask(rawOuts) & !meta$usesLabels & !meta$baselineOnly &
            !selfRef,
        meta$ids
    )
    bootDummy <- matrix(1L, nrow = 1L, ncol = as.integer(nBoot))
    perCand <- lapply(seq_along(candSpecs), function(i) {
        .scoreOneNormOut(
            rawOuts[[i]], meta$ids[i], rawLog2, studyPos, qcPos, dilPos,
            sampleCtx, NULL, bootDummy
        )
    })
    covInfo <- NULL
    if (!is.null(mfLog2)) {
        covInfo <- .normCommonSupportInfo(
            lapply(perCand, `[[`, "estFac"), mfLog2, studyIds, unname(elig),
            meta$ids
        )
        if (any(covInfo$lowSuppMask)) {
            for (i in which(covInfo$lowSuppMask)) {
                rawOuts[[i]]$status <- "excluded"
                rawOuts[[i]]$reason <- sprintf(
                    paste(
                        "insufficient benchmark support (%d/%d study",
                        "sample(s); need >= 4)"
                    ),
                    covInfo$nSupp[i], covInfo$nBench
                )
            }
            elig[covInfo$lowSuppMask] <- FALSE
        }
        .warnPartialNormCoverage(covInfo, meta$ids)
        nBootPool <- if (covInfo$nCommon >= 4L) {
            covInfo$nCommon
        } else {
            length(studyPos)
        }
        mfBoot <- .stratifiedBootIndices(rep("1", nBootPool), nBoot)
        for (i in seq_along(perCand)) {
            ag <- .scoreOneNormCommonMF(
                perCand[[i]]$estFac, mfLog2, covInfo$commonMask, mfBoot
            )
            perCand[[i]]$prim <- ag$score
            perCand[[i]]$boot <- ag$boot
        }
    }
    primScores <- stats::setNames(
        vapply(perCand, `[[`, numeric(1), "prim"), meta$ids
    )
    bootScores <- do.call(rbind, lapply(perCand, `[[`, "boot"))
    rownames(bootScores) <- meta$ids
    facList <- Filter(
        Negate(is.null),
        stats::setNames(lapply(perCand, `[[`, "estFac"), meta$ids)
    )
    disag <- .computeFactorDisagreement(facList)
    ## A candidate that uses the benchmark factor itself is scored on its own
    ## reference, so it has no valid score for the interval rule.
    ruleScores <- primScores
    ruleScores[selfRef] <- NA_real_
    rule <- if (!is.null(mfLog2)) {
        .normCoverageRule(
            covInfo, ruleScores, bootScores, rawOuts, meta, elig, selfRef,
            margin
        )
    } else {
        .unrankedRuleResult(
            primScores,
            sprintf(
                paste(
                    "No `measuredFactor` supplied: normalization is unranked.",
                    "Symmetry factor flagged %d/%d study sample(s); median",
                    "method disagreement = %.1f%%."
                ),
                symProf$nOutside, length(studyPos),
                ifelse(is.na(disag$medianPct), 0, disag$medianPct)
            )
        )
    }
    baseDf <- .candidateBaseTable(
        meta, rawOuts,
        if (!is.null(mfLog2)) ruleScores else rep(NA_real_, length(meta$ids)),
        rule, elig
    )
    extraCols <- data.frame(
        measuredFactorAgreement = unname(primScores),
        qcRSD = vapply(perCand, `[[`, numeric(1), "qcRSD"),
        studyRLEOffset = vapply(perCand, `[[`, numeric(1), "stRLE"),
        dilutionSeriesError = vapply(perCand, `[[`, numeric(1), "dilErr"),
        stringsAsFactors = FALSE
    )
    if (!is.null(covInfo)) {
        extraCols$nSupportedSamples <- covInfo$nSupp
        extraCols$coverageFrac <- covInfo$covFrac
    }
    extraCols$reason <- .candidateNotes(candSpecs, rawOuts, selfRef = selfRef)
    tbl <- cbind(baseDf, extraCols)
    studyGrpById <- if (is.null(sampleCtx$groupVec)) {
        NULL
    } else {
        stats::setNames(
            as.character(sampleCtx$groupVec[studyPos]),
            colnames(rawLog2)[studyPos]
        )
    }
    .buildNormResultList(
        rule, mfLog2, nBoot, tbl, measuredFactor, symProf, disag, perCand,
        meta, covInfo = covInfo,
        symGroup = .assessSymmetryByGroup(
            symProf, rawLog2, ionModes, sampleCtx, colnames(rawLog2), studyPos
        ),
        studyGroups = studyGrpById
    )
}

## A normalization by the benchmark measured factor itself (alone or inside a
## composite multi-column factor): scored on its own reference, it has no valid
## score for the interval rule. The one test for both normalization and joint
## checks.
.usesBenchmarkFactor <- function(
    method, factorColumn, measuredFactor,
    factorFeature = NULL, alreadyApplied = FALSE
) {
    if (is.null(measuredFactor) || !identical(method, "measuredFactor")) {
        return(FALSE)
    }
    if (!is.null(factorFeature) || isTRUE(alreadyApplied)) {
        return(FALSE)
    }
    is.null(factorColumn) ||
        any(as.character(factorColumn) %in% as.character(measuredFactor))
}

.buildNormResultList <- function(
    rule, mfLog2, nBoot, tbl, measuredFactor, symProf, disag, perCand, meta,
    covInfo = NULL, symGroup = list(result = NULL, summaryText = ""),
    studyGroups = NULL
) {
    rleList <- Filter(Negate(is.null), lapply(perCand, `[[`, "rle"))
    rsdList <- Filter(
        Negate(is.null),
        stats::setNames(lapply(perCand, `[[`, "rsdCurve"), meta$ids)
    )
    disagDf <- if (length(disag$perSamplePct) > 0L) {
        data.frame(
            sampleId = names(disag$perSamplePct),
            disagreementPct = as.numeric(disag$perSamplePct),
            stringsAsFactors = FALSE
        )
    } else {
        NULL
    }
    covDiag <- if (!is.null(covInfo)) {
        list(measuredFactorCoverage = list(
            nBenchmarkSamples = covInfo$nBench,
            nCommonSamples = covInfo$nCommon,
            commonCoverageFrac = covInfo$commonCov,
            minRequiredCoverage = .minNormCommonCoverage,
            commonSampleIds = covInfo$commonIds,
            perCandidateSupported = stats::setNames(covInfo$nSupp, meta$ids)
        ))
    }
    c(list(
        ranked = rule$ranked,
        primaryCriterion = if (!is.null(mfLog2)) {
            "measuredFactorAgreement"
        } else {
            "none (unranked without measuredFactor)"
        },
        primaryUnit = if (!is.null(mfLog2)) "log2 SD" else "",
        suggested = rule$suggested,
        topGroup = rule$topGroup,
        marginAbs = rule$marginAbs,
        nResamples = if (!is.null(mfLog2)) as.integer(nBoot) else 0L
    ), .agreementFields(rule), .tieBreakFields(rule), list(
        summary = paste0(rule$summary, symGroup$summaryText),
        table = tbl,
        diagnostics = c(
            list(
                measuredFactor = measuredFactor,
                symmetry = symProf,
                symmetryByGroup = symGroup$result,
                methodDisagreement = disag
            ),
            if (!is.null(rule$nValidBoot)) {
                list(nValidBoot = rule$nValidBoot)
            },
            covDiag,
            if (identical(measuredFactor, "specificGravity")) {
                list(specificGravityTransform = "SG - 1")
            }
        ),
        plotData = list(
            rleSummary = if (length(rleList) > 0L) {
                do.call(rbind, rleList)
            } else {
                NULL
            },
            rsdCurves = rsdList,
            symmetryData = data.frame(
                sampleId = names(symProf$symmetryFactor),
                symmetryFactor = as.numeric(symProf$symmetryFactor),
                nFeatures = as.integer(symProf$nFeatures),
                expectedLogSE = as.numeric(symProf$expectedLogSE),
                expectedLower = as.numeric(symProf$expectedLower),
                expectedUpper = as.numeric(symProf$expectedUpper),
                outside = as.logical(symProf$outside),
                ionMode = as.character(symProf$ionMode),
                group = if (!is.null(studyGroups)) {
                    unname(as.character(studyGroups[names(
                        symProf$symmetryFactor
                    )]))
                } else {
                    rep(NA_character_, length(symProf$symmetryFactor))
                },
                stringsAsFactors = FALSE
            ),
            disagreementData = disagDf
        )
    ))
}

## Picks the strongest mode-level `.symmetryByGroup()` result for top-level
## reporting when an object carries multiple ion modes.
.pickStrongestSymmetryMode <- function(modeRes) {
    nms <- names(modeRes)
    isStrong <- vapply(modeRes, function(r) isTRUE(r$strong), logical(1))
    isComp <- vapply(modeRes, function(r) isTRUE(r$computed), logical(1))
    pool <- if (any(isStrong)) {
        nms[isStrong]
    } else if (any(isComp)) {
        nms[isComp]
    } else {
        nms[1L]
    }
    etas <- vapply(modeRes[pool], function(r) {
        if (isTRUE(r$computed) && is.finite(r$etaSquared)) r$etaSquared else -1
    }, numeric(1))
    pool[which.max(etas)]
}

## Runs `.detectBimodalGroupShift()` per ion mode (when multiple modes exist)
## or once across all active features, returning the strongest mode result.
.assessBimodalByMode <- function(rawLog2, ionModes, studyPos, groupVec) {
    studyMat <- rawLog2[, studyPos, drop = FALSE]
    modes <- if (!is.null(ionModes) && length(ionModes) == nrow(rawLog2)) {
        unique(as.character(ionModes))
    } else {
        character()
    }
    if (length(modes) <= 1L) {
        bim <- .detectBimodalGroupShift(studyMat, groupVec)
        bim$mode <- if (length(modes) == 1L) modes[1L] else ""
        return(bim)
    }
    byM <- stats::setNames(lapply(modes, function(m) {
        keep <- as.character(ionModes) == m
        .detectBimodalGroupShift(studyMat[keep, , drop = FALSE], groupVec)
    }), modes)
    det <- vapply(byM, function(b) isTRUE(b$detected), logical(1))
    comp <- vapply(byM, function(b) isTRUE(b$computed), logical(1))
    pool <- if (any(det)) {
        modes[det]
    } else if (any(comp)) {
        modes[comp]
    } else {
        modes[1L]
    }
    gaps <- vapply(byM[pool], function(b) {
        if (isTRUE(b$computed) && is.finite(b$peakGapLog2)) {
            b$peakGapLog2
        } else {
            -1
        }
    }, numeric(1))
    bestName <- pool[which.max(gaps)]
    out <- byM[[bestName]]
    out$detected <- any(det)
    out$mode <- bestName
    out$byMode <- byM
    out
}

.symmetryModeSuffix <- function(mode) {
    if (length(mode) == 1L && nzchar(mode)) sprintf(" (%s mode)", mode) else ""
}

.symmetryByGroupSummaryText <- function(res, bim, groupColName) {
    if (isTRUE(res$strong)) {
        modeTxt <- .symmetryModeSuffix(res$mode)
        return(paste(
            "", .symmetryByGroupHeadline(res, groupColName, modeTxt),
            "One-sided change in a group can bias factors that assume",
            "balanced change; this label-using diagnostic does not enter",
            "the ranking."
        ))
    }
    if (isTRUE(bim$detected)) {
        bModeTxt <- .symmetryModeSuffix(bim$mode)
        return(paste(
            "", .bimodalShiftHeadline(bim, groupColName, bModeTxt),
            "A large part of the features shifting together can bias factors",
            "that assume balanced change while leaving sample symmetry factors",
            "near 1.0; this label-using diagnostic does not enter the ranking."
        ))
    }
    if (isTRUE(res$computed) && isTRUE(res$underpowered)) {
        return(sprintf(
            paste(
                " Group-symmetry check on `%s` is underpowered for these",
                "group sizes (minimum achievable Kruskal-Wallis p = %.2g >=",
                "0.01), so silence does not confirm balanced change."
            ),
            groupColName, res$minAchievableP
        ))
    }
    ""
}

.runSymmetryByGroupModes <- function(symProf, byId) {
    if (is.null(symProf$byMode) || length(symProf$byMode) <= 1L) {
        sf <- symProf$symmetryFactor
        grp <- if (is.null(byId)) NULL else unname(byId[names(sf)])
        res <- .symmetryByGroup(sf, grp)
        res$mode <- ""
        return(res)
    }
    modeRes <- lapply(symProf$byMode, function(mSym) {
        grpM <- if (is.null(byId)) NULL else unname(byId[names(mSym$sf)])
        .symmetryByGroup(mSym$sf, grpM)
    })
    bestName <- .pickStrongestSymmetryMode(modeRes)
    res <- modeRes[[bestName]]
    res$strong <- any(vapply(
        modeRes, function(r) isTRUE(r$strong), logical(1)
    ))
    res$mode <- bestName
    res$byMode <- modeRes
    res
}

## The symmetry factors of the study samples against the study groups
## (`.symmetryByGroup()`), for the normalization assessment. In multi-mode
## objects the check runs separately per ion mode (matching `normalizeSamples`)
## so a shift in one mode is not masked by another. Also runs the
## dilution-invariant bimodal group-shift check. Both diagnostics read group
## labels and take no part in ranking.
.assessSymmetryByGroup <- function(
    symProf, rawLog2, ionModes, sampleCtx, sampleIds, studyPos
) {
    byId <- if (is.null(sampleCtx$groupVec)) {
        NULL
    } else {
        stats::setNames(
            as.character(sampleCtx$groupVec[studyPos]), sampleIds[studyPos]
        )
    }
    res <- .runSymmetryByGroupModes(symProf, byId)
    res$groupColumn <- sampleCtx$groupColName
    grpStudy <- if (is.null(sampleCtx$groupVec)) {
        NULL
    } else {
        as.character(sampleCtx$groupVec[studyPos])
    }
    bim <- .assessBimodalByMode(rawLog2, ionModes, studyPos, grpStudy)
    res$bimodalShift <- bim
    txt <- .symmetryByGroupSummaryText(res, bim, sampleCtx$groupColName)
    list(result = res, summaryText = txt)
}

.assessTransformStep <- function(
    candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcPos,
    qcSamples, sampleCtx, goal, nBoot, margin, seed, BPPARAM
) {
    rawSub <- as.matrix(SummarizedExperiment::assay(x, layerRow$name))[
        actFeat, actSamp, drop = FALSE
    ]
    hasQCs <- length(qcPos) >= 3L
    decileBin <- if (hasQCs) {
        rawQCMean <- MatrixGenerics::rowMeans2(
            .toLinearMatrix(
                rawSub[, qcPos, drop = FALSE], .rowScaleSpec(layerRow)
            ),
            na.rm = TRUE
        )
        nBins <- min(10L, max(3L, floor(sum(is.finite(rawQCMean)) / 5L)))
        cut(
            rank(rawQCMean, ties.method = "first", na.last = "keep"),
            breaks = nBins, labels = FALSE
        )
    } else {
        NULL
    }
    qcBootMat <- if (hasQCs) {
        .stratifiedBootIndices(sampleCtx$batchVec[qcPos], nBoot)
    } else {
        NULL
    }

    rawOuts <- BiocParallel::bplapply(seq_along(candSpecs), function(i) {
        cand <- candSpecs[[i]]
        cSeed <- .candidateSeed(seed, paste0("transformation:", cand$candId))
        elig <- .checkCandidateEligibility(x, cand$spec, layerRow, qcSamples)
        if (!isTRUE(elig$ok)) {
            return(list(status = elig$status, reason = elig$reason))
        }
        wInfo <- .resolveCandidateWorker(cand$spec, layerRow$scale)
        nonBlankPos <- .nonBlankActivePos(x, actSamp)
        fullFit <- if (identical(cand$spec$id, "glog")) {
            if (hasQCs) qcPos else studyPos
        } else if (identical(cand$spec$fitOn, "study")) {
            studyPos
        } else {
            nonBlankPos
        }
        ran <- tryCatch(
            .withLocalSeed(cSeed, .evalQuietly({
                fullRes <- .runCandidateOnActive(
                    x, cand$spec, wInfo$worker, layerRow$name, actFeat, actSamp,
                    fullFit, cand$args, sampleCtx
                )
                hoMat <- if (hasQCs) {
                    .crossFitTransformQCs(
                        cand, x, wInfo$worker, layerRow$name, actFeat, actSamp,
                        studyPos, qcPos, sampleCtx, fullRes$values
                    )
                } else {
                    NULL
                }
                list(full = fullRes$values, ho = hoMat)
            })),
            error = function(e) e
        )
        if (inherits(ran, "error")) {
            return(list(status = "failed", reason = conditionMessage(ran)))
        }
        list(
            status = "ok", reason = "",
            fullValues = ran$value$full, hoQCValues = ran$value$ho
        )
    }, BPPARAM = BPPARAM)

    .scoreTransformOutputs(
        candSpecs, rawOuts, studyPos, hasQCs, decileBin, qcBootMat, goal,
        nBoot, margin
    )
}

.crossFitTransformQCs <- function(
    cand, x, worker, layerName, actFeat, actSamp,
    studyPos, qcPos, sampleCtx, fullValues
) {
    spec <- cand$spec
    if (!isTRUE(spec$fitted) || identical(spec$fitOn, "study")) {
        return(fullValues[, qcPos, drop = FALSE])
    }
    nonBlankPos <- .nonBlankActivePos(x, actSamp)
    cols <- lapply(qcPos, function(leftCol) {
        fitSub <- if (identical(spec$id, "glog")) {
            setdiff(qcPos, leftCol)
        } else {
            setdiff(nonBlankPos, leftCol)
        }
        res <- .runCandidateOnActive(
            x, spec, worker, layerName, actFeat, actSamp,
            fitSub, cand$args, sampleCtx
        )
        res$values[, leftCol]
    })
    do.call(cbind, cols)
}

.scoreOneTransformOut <- function(
    ro, cId, studyPos, hasQCs, decileBin, qcBootMat, nBCol
) {
    empty <- list(
        prim = NA_real_, boot = rep(NA_real_, nBCol), dRatio = NA_real_,
        rho = NA_real_, skew = NA_real_, prof = NULL
    )
    if (!identical(ro$status, "ok")) {
        return(empty)
    }
    stSub <- ro$fullValues[, studyPos, drop = FALSE]
    if (!hasQCs || is.null(ro$hoQCValues)) {
        empty$skew <- .featureSkewnessAbs(stSub)
        return(empty)
    }
    mRes <- .scoreTransformationMetrics(
        ro$hoQCValues, stSub, decileBin, qcBootMat
    )
    prof <- mRes$decileProfile
    prof$method <- cId
    list(
        prim = mRes$decileSDCV, boot = mRes$boot,
        dRatio = mRes$medianDRatio, rho = mRes$spearmanAbsRho,
        skew = mRes$studySkewness, prof = prof
    )
}

## Explains why the transformation check reports diagnostic metrics without
## naming a method, for both values of `goal`.
.transformNumbersOnlyReason <- paste(
    "The transformation check shows numbers only and names no method: the",
    "spread-against-level diagnostic (decile SD CV) describes the data, but",
    "it does not show which transformation detects true differences best. Log",
    "is the usual default; you choose the transformation."
)

## What `goal = "foldChange"` marks: the candidates that drop log
## fold-change units, as not compatible with fold changes.
.foldChangeIncompatibleNote <- function(ids, fcOk) {
    if (all(fcOk)) {
        return(character())
    }
    sprintf(
        paste(
            "Not compatible with fold changes (goal = \"foldChange\"): %s,",
            "which %s log fold-change units."
        ),
        paste0("\"", ids[!fcOk], "\"", collapse = ", "),
        if (sum(!fcOk) == 1L) "drops" else "drop"
    )
}

.scoreTransformOutputs <- function(
    candSpecs, rawOuts, studyPos, hasQCs, decileBin, qcBootMat, goal,
    nBoot, margin
) {
    meta <- .candidateMetaVectors(candSpecs)
    nBCol <- if (!is.null(qcBootMat)) ncol(qcBootMat) else 1L
    perCand <- lapply(seq_along(candSpecs), function(i) {
        .scoreOneTransformOut(
            rawOuts[[i]], meta$ids[i], studyPos, hasQCs,
            decileBin, qcBootMat, nBCol
        )
    })
    primScores <- stats::setNames(
        vapply(perCand, `[[`, numeric(1), "prim"), meta$ids
    )
    presFC <- vapply(
        candSpecs, function(cs) cs$spec$preservesFoldChange, logical(1)
    )
    fcOk <- identical(goal, "association") | presFC
    elig <- stats::setNames(
        .okStatusMask(rawOuts) & !meta$usesLabels & !meta$baselineOnly & fcOk,
        meta$ids
    )
    rule <- .unrankedRuleResult(primScores, c(
        .transformNumbersOnlyReason,
        .foldChangeIncompatibleNote(meta$ids, fcOk),
        if (!hasQCs) {
            paste(
                "Fewer than 3 pooled QCs available: transformation is",
                "unranked; reporting study skewness."
            )
        }
    ))
    tbl <- cbind(
        .candidateBaseTable(meta, rawOuts, primScores, rule, elig),
        data.frame(
            decileSDCV = unname(primScores),
            medianDRatio = vapply(perCand, `[[`, numeric(1), "dRatio"),
            spearmanAbsRho = vapply(perCand, `[[`, numeric(1), "rho"),
            studySkewness = vapply(perCand, `[[`, numeric(1), "skew"),
            preservesFoldChange = presFC,
            reason = .candidateNotes(candSpecs, rawOuts, goal = goal),
            stringsAsFactors = FALSE
        )
    )
    profs <- Filter(Negate(is.null), lapply(perCand, `[[`, "prof"))
    list(
        ranked = rule$ranked,
        primaryCriterion = "decileSDCV",
        primaryUnit = "CV",
        suggested = rule$suggested,
        topGroup = rule$topGroup,
        marginAbs = rule$marginAbs,
        nResamples = 0L,
        summary = rule$summary,
        table = tbl,
        diagnostics = list(goal = goal, numbersOnly = TRUE),
        plotData = list(
            decileProfiles = if (length(profs) > 0L) {
                do.call(rbind, profs)
            } else {
                NULL
            }
        )
    )
}

.informCandidateStart <- function(step, candId, idx, total, verbose) {
    if (!isTRUE(verbose) || !step %in% c("drift", "imputation")) {
        return(invisible(NULL))
    }
    .mastroInform(
        .cliLiteral(sprintf(
            "Assessing %s candidate %d/%d: \"%s\".",
            step, as.integer(idx), as.integer(total), candId
        )),
        verbose = TRUE
    )
}

.assessImputeStep <- function(
    candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcSamples,
    nRepeats, maskFraction, nBoot, margin, seed, BPPARAM, verbose = FALSE
) {
    rawSub <- as.matrix(SummarizedExperiment::assay(x, layerRow$name))[
        actFeat, actSamp, drop = FALSE
    ]
    studyMat <- rawSub[, studyPos, drop = FALSE]
    scaleSpec <- .rowScaleSpec(layerRow)
    linStudy <- .toLinearMatrix(studyMat, scaleSpec)
    posVals <- linStudy[is.finite(linStudy) & linStudy > 0]
    zFloor <- if (length(posVals) > 0L) 0.5 * min(posVals) else 1e-6
    trueLog2 <- .toLog2Matrix(studyMat, scaleSpec, zeroFloor = zFloor)
    maskable <- is.finite(.toLog2Matrix(studyMat, scaleSpec))
    status <- as.matrix(.valueStatusOf(x))[actFeat, actSamp, drop = FALSE]
    studyStatus <- status[, studyPos, drop = FALSE]
    aboveLimit <- studyStatus == "aboveLOQ" & is.na(studyMat)
    belowLimitCells <- sum(
        studyStatus == "belowLOD" | studyStatus == "belowLOQ", na.rm = TRUE
    )

    maskInfo <- .withLocalSeed(
        seed,
        .generateImputationMasks(
            studyMat, trueLog2, nRepeats, maskFraction, maskable, aboveLimit
        )
    )
    if (belowLimitCells > 0L) {
        maskInfo$mechanism$belowLimitCells <- as.integer(belowLimitCells)
    }
    masks <- maskInfo$masks
    hasMasks <- length(masks) >= 2L

    nCand <- length(candSpecs)
    rawOuts <- BiocParallel::bplapply(seq_along(candSpecs), function(i) {
        .informCandidateStart(
            "imputation", candSpecs[[i]]$candId, i, nCand, verbose
        )
        cSeed <- .candidateSeed(
            seed, paste0("imputation:", candSpecs[[i]]$candId)
        )
        .evalImputeCandidate(
            candSpecs[[i]], x, layerRow, qcSamples, studyMat, trueLog2,
            masks, zFloor, cSeed, aboveLimit
        )
    }, BPPARAM = BPPARAM)

    .withLocalSeed(
        seed,
        .scoreImputeOutputs(
            candSpecs, rawOuts, maskInfo, hasMasks, nRepeats, nBoot, margin,
            seed
        )
    )
}

## The base a log-form imputer works in: the base the assessed layer records
## (`layers(x)$logBase`), passed to every worker whose formals include
## `logBase`, as `.applyStep()` does. `NULL` for a worker that does not ask;
## a condition when it asks and the layer records no base.
.imputeCandidateBase <- function(x, layerRow, worker) {
    tryCatch(
        .workerLogBase(x, layerRow$name, worker),
        error = function(e) e
    )
}

## One imputer run on a study matrix, as the assessment runs it.
.runImputeCandidate <- function(
    wInfo, values, args, logBase, halfMinSpec = NULL
) {
    .invokeWorker(
        wInfo$worker, values, seq_len(ncol(values)), args,
        ctx = list(logBase = logBase, halfMinSpec = halfMinSpec)
    )$values
}

.runOneImputationMask <- function(
    studyMat, maskMat, aboveLimit, allEmptyRows, standIn, hasAbove,
    wInfo, args, base, hmSpec, zFloor, trueLog2
) {
    yM <- studyMat
    yM[maskMat] <- NA_real_
    if (standIn) {
        yM <- .aboveLimitStandIn(yM, aboveLimit)
    }
    if (any(allEmptyRows)) {
        keep <- !allEmptyRows
        impRaw <- yM
        if (any(keep)) {
            subArgs <- args
            if (!is.null(subArgs$randna)) {
                subArgs$randna <- .subsetImputeRandna(
                    subArgs$randna, keep, nrow(yM)
                )
            }
            impRaw[keep, ] <- .runImputeCandidate(
                wInfo, yM[keep, , drop = FALSE], subArgs, base, hmSpec
            )
        }
        impL <- .toLog2Matrix(impRaw, wInfo$outScale, zeroFloor = zFloor)
        impL[allEmptyRows, ] <- NA_real_
    } else {
        impL <- .toLog2Matrix(
            .runImputeCandidate(wInfo, yM, args, base, hmSpec),
            wInfo$outScale, zeroFloor = zFloor
        )
    }
    if (hasAbove) {
        impL[aboveLimit] <- NA_real_
    }
    .scoreOneImputationMask(impL, trueLog2, maskMat)
}

.evalImputeCandidate <- function(
    cand, x, layerRow, qcSamples, studyMat, trueLog2, masks, zFloor, cSeed,
    aboveLimit = NULL
) {
    elig <- .checkCandidateEligibility(x, cand$spec, layerRow, qcSamples)
    if (!isTRUE(elig$ok)) {
        return(list(status = elig$status, reason = elig$reason))
    }
    if (ncol(studyMat) < cand$spec$minSamples) {
        return(list(
            status = "excluded",
            reason = sprintf(
                "needs >= %d study samples (found %d).",
                cand$spec$minSamples, ncol(studyMat)
            )
        ))
    }
    wInfo <- .resolveCandidateWorker(
        cand$spec, layerRow$scale, .rowScaleSpec(layerRow)
    )
    base <- .imputeCandidateBase(x, layerRow, wInfo$worker)
    if (inherits(base, "condition")) {
        return(list(
            status = "excluded",
            reason = gsub("\\s+", " ", conditionMessage(base))
        ))
    }
    hmSpec <- if ("halfMinSpec" %in% names(formals(wInfo$worker))) {
        .resolveHalfMinSpec(x, layerRow$name)
    } else {
        NULL
    }
    if (length(masks) < 2L) {
        return(list(status = "ok", reason = "", metricsMat = NULL))
    }
    ## QRILC reads a stand-in for each above-limit gap, as in the verb.
    hasAbove <- isTRUE(any(aboveLimit))
    allEmptyRows <- rowSums(!is.na(studyMat)) == 0L
    standIn <- hasAbove && .usesQRILC(cand$spec, cand$args)
    ran <- tryCatch(
        .withLocalSeed(cSeed, .evalQuietly({
            vapply(seq_along(masks), function(r) {
                .runOneImputationMask(
                    studyMat, masks[[r]], aboveLimit, allEmptyRows, standIn,
                    hasAbove, wInfo, cand$args, base, hmSpec, zFloor, trueLog2
                )
            }, numeric(3))
        })),
        error = function(e) e
    )
    if (inherits(ran, "error")) {
        return(list(status = "failed", reason = conditionMessage(ran)))
    }
    list(status = "ok", reason = "", metricsMat = ran$value)
}

## Collects the per-mask metrics of every candidate: the score is the mean
## over masks, with bias and correlation error alongside.
.collectImputeMetrics <- function(rawOuts, ids, nRep) {
    nC <- length(ids)
    perMask <- matrix(
        NA_real_, nrow = nC, ncol = nRep, dimnames = list(ids, NULL)
    )
    biasVec <- rep(NA_real_, nC)
    corVec <- rep(NA_real_, nC)
    for (i in seq_len(nC)) {
        ro <- rawOuts[[i]]
        if (!identical(ro$status, "ok") || is.null(ro$metricsMat)) next
        perMask[i, ] <- ro$metricsMat["rmse", ]
        biasVec[i] <- mean(ro$metricsMat["bias", ], na.rm = TRUE)
        corVec[i] <- mean(ro$metricsMat["corErr", ], na.rm = TRUE)
    }
    prim <- rowMeans(perMask, na.rm = TRUE)
    prim[!is.finite(prim)] <- NA_real_
    list(perMask = perMask, prim = prim, bias = biasVec, corErr = corVec)
}

.scoreImputeOutputs <- function(
    candSpecs, rawOuts, maskInfo, hasMasks, nRepeats, nBoot, margin,
    seed = NULL
) {
    meta <- .candidateMetaVectors(candSpecs)
    nRep <- max(1L, length(maskInfo$masks))
    met <- .collectImputeMetrics(rawOuts, meta$ids, nRep)
    primScores <- stats::setNames(met$prim, meta$ids)
    nB <- max(1L, as.integer(nBoot))
    idxMat <- matrix(
        sample.int(nRep, nRep * nB, replace = TRUE), nrow = nRep
    )
    bootScores <- .resampleMaskMeans(met$perMask, idxMat)
    elig <- stats::setNames(
        .okStatusMask(rawOuts) & !meta$usesLabels & !meta$baselineOnly,
        meta$ids
    )
    rule <- .imputationRule(
        primScores, bootScores, met$perMask, meta, elig, rawOuts,
        maskInfo$mechanism, hasMasks, nRepeats, nBoot, margin, seed
    )
    tbl <- cbind(
        .candidateBaseTable(meta, rawOuts, primScores, rule, elig),
        data.frame(
            medianFeatureLog2RMSE = unname(primScores),
            medianSignedLog2Bias = met$bias,
            correlationError = met$corErr,
            reason = .candidateNotes(candSpecs, rawOuts),
            stringsAsFactors = FALSE
        )
    )
    scoredRows <- rowSums(is.finite(met$perMask)) > 0L
    c(list(
        ranked = rule$ranked,
        primaryCriterion = "medianFeatureLog2RMSE",
        primaryUnit = "log2 RMSE",
        suggested = rule$suggested,
        topGroup = rule$topGroup,
        marginAbs = rule$marginAbs,
        nResamples = if (hasMasks) nB else 0L
    ), .agreementFields(rule), .tieBreakFields(rule), list(
        summary = rule$summary,
        table = tbl,
        diagnostics = list(
            mechanism = maskInfo$mechanism,
            nRepeats = length(maskInfo$masks),
            perMaskScores = met$perMask[scoredRows, , drop = FALSE]
        ),
        plotData = list()
    ))
}

## The imputation check's selection: nothing compared (fewer than two
## scored), the rule on all masks, or no masks at all; then the ranking
## withheld when the missingness calls for it; else a single method only
## when the two halves of the masks name the same one as all masks
## (`.imputationHalves()`; not with a requested `nBoot` below four, where
## the summary says so).
.imputationRule <- function(
    primScores, bootScores, perMask, meta, elig, rawOuts, mechanism,
    hasMasks, nRepeats, nBoot, margin, seed
) {
    nothing <- if (hasMasks) {
        .nothingComparedRule(
            primScores, rawOuts, meta, elig, "which imputer is better"
        )
    }
    rule <- if (!is.null(nothing)) {
        nothing
    } else if (hasMasks) {
        .applySelectionRule(
            primScores, bootScores, meta$complexity, meta$grades, elig,
            baselineId = .simplestScoredImputer(
                meta, primScores, elig, wMNAR = mechanism$wMNAR
            ),
            margin = margin, unitLabel = "log2 RMSE", baselineIsNone = FALSE
        )
    } else {
        .unrankedRuleResult(
            primScores,
            "Insufficient observed study features to generate validation masks."
        )
    }
    withheld <- .imputationRankingWithheld(mechanism, nRepeats)
    appendCaveat <- function(r) {
        if (hasMasks && isTRUE(mechanism$overallMissing > 0)) {
            r$summary <- paste(r$summary, .analyteSpecificLodCaveat)
        }
        r
    }
    if (length(withheld) > 0L) {
        rule <- .withholdRanking(rule, withheld)
        ## Nothing compared and the ranking withheld: both reasons.
        if (!is.null(nothing)) {
            rule$summary <- paste(c(rule$summary, withheld), collapse = " ")
        }
        return(appendCaveat(rule))
    }
    if (!isTRUE(rule$ranked)) {
        return(appendCaveat(rule))
    }
    fmt <- list(unitLabel = "log2 RMSE", conclude = TRUE, noneId = NULL)
    rule <- if (as.integer(nBoot) < 4L) {
        .notCheckedOnHalves(rule, max(1L, as.integer(nBoot)), fmt)
    } else {
        h <- .imputationHalves(
            perMask, meta, elig, as.integer(nBoot), seed, margin,
            wMNAR = mechanism$wMNAR
        )
        .agreeOnHalves(
            rule, h$halves, h$nResamples, fmt, nMasks = h$nMasks
        )
    }
    rule <- .markTieBreak(rule, primScores, "log2 RMSE")
    appendCaveat(rule)
}

## The two halves of the imputation check are halves of the masks: masks 1-50
## and 51-100 of 100, the first half taking the extra mask when their number
## is odd. Each half has its own scores (the mean over its masks), its own
## reference (`.simplestScoredImputer()`) and its own resamples of its masks,
## half of `nB` each, drawn under the seeds derived from `seed` for
## "repeat:6" and "repeat:7".
.imputationHalves <- function(
    perMask, meta, elig, nB, seed, margin, wMNAR = 0
) {
    maskCols <- .resampleHalves(ncol(perMask))
    resN <- lengths(.resampleHalves(nB))
    halfSeed <- list(
        .candidateSeed(seed, "repeat:6"), .candidateSeed(seed, "repeat:7")
    )
    halves <- lapply(seq_len(2L), function(h) {
        pm <- perMask[, maskCols[[h]], drop = FALSE]
        nRep <- ncol(pm)
        prim <- stats::setNames(rowMeans(pm, na.rm = TRUE), meta$ids)
        prim[!is.finite(prim)] <- NA_real_
        idx <- .withLocalSeed(halfSeed[[h]], matrix(
            sample.int(nRep, nRep * resN[[h]], replace = TRUE), nrow = nRep
        ))
        .applySelectionRule(
            prim, .resampleMaskMeans(pm, idx), meta$complexity, meta$grades,
            elig,
            baselineId = .simplestScoredImputer(
                meta, prim, elig, wMNAR = wMNAR
            ),
            margin = margin, unitLabel = "log2 RMSE", baselineIsNone = FALSE
        )
    })
    list(halves = halves, nResamples = resN, nMasks = lengths(maskCols))
}

## Reference for the imputation margin (because "none" cannot be scored,
## the margin is measured over the simplest method): the scored candidate of
## the lowest complexity tier that may itself be suggested, so not the
## baseline-only `"zero"`. Ties within a tier break by evidence grade, then
## simple-imputer order (`"median"`, `"mean"`, `"min"`, `"halfMin"` when
## `wMNAR == 0`, and `"min"`, `"halfMin"`, `"median"`, `"mean"` when
## `wMNAR > 0`), then alphabetically.
.simplestScoredImputer <- function(meta, primScores, elig, wMNAR = 0) {
    ids <- meta$ids[elig & is.finite(primScores)]
    if (length(ids) == 0L) {
        return(NULL)
    }
    hasMnarWeight <- is.numeric(wMNAR) && length(wMNAR) == 1L &&
        is.finite(wMNAR) && wMNAR > 0
    prefOrder <- if (hasMnarWeight) {
        c("min", "halfMin", "median", "mean")
    } else {
        c("median", "mean", "min", "halfMin")
    }
    pref <- match(meta$methods[match(ids, meta$ids)], prefOrder)
    ids[order(
        meta$complexity[ids], .gradeOrderValue(meta$grades[ids]),
        pref, ids, na.last = TRUE
    )][1L]
}

.analyteSpecificLodCaveat <- paste(
    "The masking score measures recovery of observed values and is optimistic",
    "under analyte-specific detection limits: limits that produce similar",
    "missing rates across features can yield near-zero correlation between",
    "feature abundance and missingness, so absence of an across-feature trend",
    "does not establish missingness at random; check sensitivity to",
    "left-censored imputers in `assessRobustness()` if analyte-specific LOD",
    "censoring is plausible."
)

.belowLimitMarkedReason <- function(mechanism) {
    belowCells <- mechanism$belowLimitCells
    if (!.isScalarFinite(belowCells) || belowCells <= 0) {
        return(character())
    }
    sprintf(
        paste(
            "Imputation is unranked: %d active study cell(s) are recorded",
            "below a detection or quantification limit (\"belowLOD\" or",
            "\"belowLOQ\" in `valueStatus`), and the masking criterion is not",
            "validated for censored missingness (it hides observed values,",
            "which lie above the limit). %s"
        ),
        as.integer(belowCells), .imputationCensoredGuidance
    )
}

.imputationCensoredGuidance <- paste(
    "Scores, intervals and bias are shown as evidence only.",
    "For univariate linear models, keep values unimputed",
    "(`method = \"none\"`); for multivariate analyses, compare",
    "left-censored (`\"qrilc\"`, `\"halfMin\"`) and `\"hybrid\"` imputers",
    "in `assessRobustness()`."
)

.isScalarFinite <- function(val) {
    is.numeric(val) && length(val) == 1L && is.finite(val)
}

.formatLodEvidence <- function(mechanism) {
    if (!.isScalarFinite(mechanism$rhoIntensity)) {
        return("")
    }
    if (!.isScalarFinite(mechanism$pValue)) {
        return("")
    }
    sprintf(
        " (Spearman rho = %.2f, p = %.3g)",
        mechanism$rhoIntensity, mechanism$pValue
    )
}

.aboveLimitOnlyReason <- function(mechanism) {
    aboveCells <- mechanism$aboveLimitCells
    hasAbove <- .isScalarFinite(aboveCells) && aboveCells > 0
    onlyAbove <- identical(
        mechanism$calibratedFrom, "aboveLimitOnlyNoFillableGaps"
    ) || (!isTRUE(mechanism$overallMissing > 0) && hasAbove)
    if (!onlyAbove) {
        return(character())
    }
    nTxt <- if (hasAbove) {
        sprintf(
            "all %d non-measured active study cell(s) are",
            as.integer(aboveCells)
        )
    } else {
        "all non-measured active study cells are"
    }
    sprintf(
        paste(
            "Imputation is unranked: %s recorded above the upper limit of",
            "quantification (\"aboveLOQ\"), which MastroLab never fills,",
            "leaving 0 fillable missing cells to impute. No imputation is",
            "needed (`method = \"none\"`); scores on masked observed values",
            "are shown as evidence only."
        ),
        nTxt
    )
}

## Reasons why the masking criterion may not rank imputers on these data. The
## criterion hides observed values, which lie above the detection limit;
## values lost below the limit are lower than anything observed, so the
## criterion penalizes imputers that correctly place them at or below the
## limit. It ranks only when the shared one-sided Spearman test
## (`.lodIntensityTest()`) finds no statistically significant detection-limit
## censoring (`significantMNAR == FALSE` and `wMNAR == 0`). Data with no
## missing value at all have no missingness to attribute (the masks then use
## the default even mixture), so the rule does not apply to them; when every
## non-measured active study cell is recorded `"aboveLOQ"` (leaving 0
## fillable missing cells), no imputation is needed and the ranking is
## withheld. A ranking also needs at least 20 repeats of the masking.
.imputationRankingWithheld <- function(mechanism, nRepeats = 20L) {
    reasons <- character()
    if (nRepeats < 20L) {
        reasons <- c(reasons, sprintf(
            paste(
                "Imputation is unranked: a ranking needs at least 20 repeats",
                "of the masking and %d were run. Scores are shown as evidence",
                "only; use `nRepeats = 20L` or more for a ranking."
            ),
            as.integer(nRepeats)
        ))
    }
    reasons <- c(reasons, .aboveLimitOnlyReason(mechanism))
    belowReason <- .belowLimitMarkedReason(mechanism)
    wMNAR <- mechanism$wMNAR
    hasMissing <- isTRUE(mechanism$overallMissing > 0)
    lodEv <- .formatLodEvidence(mechanism)
    if (length(belowReason) > 0L) {
        reasons <- c(reasons, belowReason)
    } else if (hasMissing && is.finite(wMNAR) && wMNAR > 0) {
        reasons <- c(reasons, sprintf(
            paste(
                "Imputation is unranked: missingness is associated with low",
                "intensity (calibration weight %.0f%%%s), which is consistent",
                "with left-censoring below the detection limit but does not",
                "establish the underlying cause; the masking criterion is not",
                "validated for censored missingness (it hides observed values,",
                "which lie above the limit). %s"
            ),
            100 * wMNAR, lodEv, .imputationCensoredGuidance
        ))
    } else if (hasMissing && isTRUE(mechanism$significantMNAR)) {
        reasons <- c(reasons, sprintf(
            paste(
                "Imputation is unranked: missingness increases significantly",
                "at low abundance%s, and the masking criterion is not",
                "validated for censored missingness (it hides observed",
                "values, which lie above the limit). %s"
            ),
            lodEv, .imputationCensoredGuidance
        ))
    }
    reasons
}

.pickScalingReferenceDist <- function(cIds, rawOuts) {
    okMask <- vapply(rawOuts, function(r) identical(r$status, "ok"), logical(1))
    refIdx <- which((cIds == "auto") & okMask)
    if (length(refIdx) == 0L) {
        refIdx <- which(okMask)
    }
    if (length(refIdx) > 0L) rawOuts[[refIdx[1L]]]$sc$distVec else NULL
}

.assessScalingStep <- function(
    candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcSamples,
    sampleCtx, seed, BPPARAM
) {
    rawOuts <- BiocParallel::bplapply(seq_along(candSpecs), function(i) {
        cand <- candSpecs[[i]]
        cSeed <- .candidateSeed(seed, paste0("scaling:", cand$candId))
        elig <- .checkCandidateEligibility(x, cand$spec, layerRow, qcSamples)
        if (!isTRUE(elig$ok)) {
            return(list(status = elig$status, reason = elig$reason))
        }
        wInfo <- .resolveCandidateWorker(cand$spec, layerRow$scale)
        ran <- tryCatch(
            .withLocalSeed(cSeed, .evalQuietly(.runCandidateOnActive(
                x, cand$spec, wInfo$worker, layerRow$name, actFeat, actSamp,
                studyPos, cand$args, sampleCtx
            ))),
            error = function(e) e
        )
        if (inherits(ran, "error")) {
            return(list(status = "failed", reason = conditionMessage(ran)))
        }
        scRes <- .scoreScalingCandidate(
            ran$value$values[, studyPos, drop = FALSE]
        )
        list(status = "ok", reason = "", sc = scRes)
    }, BPPARAM = BPPARAM)

    meta <- .candidateMetaVectors(candSpecs)
    refDist <- .pickScalingReferenceDist(meta$ids, rawOuts)
    pc12 <- vapply(rawOuts, function(ro) {
        if (identical(ro$status, "ok")) ro$sc$pc12VarPct else NA_real_
    }, numeric(1))
    gini <- vapply(rawOuts, function(ro) {
        if (identical(ro$status, "ok")) ro$sc$loadingGini else NA_real_
    }, numeric(1))
    dCor <- vapply(rawOuts, function(ro) {
        if (!identical(ro$status, "ok") || is.null(ro$sc$distVec)) {
            return(NA_real_)
        }
        .safeDistanceSpearman(ro$sc$distVec, refDist)
    }, numeric(1))

    naScores <- stats::setNames(rep(NA_real_, length(meta$ids)), meta$ids)
    rule <- .unrankedRuleResult(
        naScores,
        paste(
            "Feature scaling changes multivariate feature weights rather than",
            "measurement error and is not ranked."
        )
    )
    notes <- vapply(rawOuts, function(ro) {
        if (identical(ro$status, "ok")) "" else ro$reason
    }, character(1))
    elig <- .okStatusMask(rawOuts) & !meta$usesLabels & !meta$baselineOnly
    tbl <- cbind(
        .candidateBaseTable(meta, rawOuts, naScores, rule, elig),
        data.frame(
            pc12VarPct = pc12,
            loadingGini = gini,
            sampleDistCor = dCor,
            reason = notes,
            stringsAsFactors = FALSE
        )
    )
    list(
        ranked = FALSE,
        primaryCriterion = "none (multivariate weighting trade-off)",
        primaryUnit = "",
        suggested = NA_character_,
        topGroup = character(),
        marginAbs = NA_real_,
        nResamples = 0L,
        summary = rule$summary,
        table = tbl,
        diagnostics = list(),
        plotData = list()
    )
}

#' Benchmark candidate processing methods for one step without modifying layers
#'
#' Evaluates candidate methods for one processing step on an input layer of
#' `x` using label-free criteria, paired bootstrap confidence intervals, and
#' a parsimony selection rule. Supported steps are
#' `"drift"`, `"batch"`, `"normalization"`, `"transformation"`, `"imputation"`,
#' and `"scaling"`. Assay layers are never
#' modified. Every candidate's status (`"ok"`, `"excluded"`, or `"failed"`) is
#' recorded in `results(x, name)`.
#'
#' The `"batch"` and `"transformation"` steps show their numbers only: they
#' are always reported unranked, name no method (`suggested()` returns `NA`),
#' and say why. For both, `results(x, name)$diagnostics$numbersOnly` is `TRUE`
#' (see `assessBatch()` and `assessTransformation()`).
#'
#' A step that ranks (drift, normalization with a `measuredFactor`, or
#' imputation) names a method only when the selection rule gives the same
#' answer on all resamples and on each half of them, so that a single noisy
#' resample split cannot pick a method on its own. Specifically, the rule is
#' evaluated on all resamples and on the first and the second half of the
#' resamples (for imputation, the two halves of the masks, each with its own
#' resamples). On borderline datasets where the halves nearly disagree, whether
#' a method is named or withheld (`NA`) can still depend on `seed`, and the
#' result can also depend on which samples were measured (a repeat run of the
#' same design can lead to a different suggestion). When the halves disagree,
#' the step stays ranked, `suggested()` returns `NA`, and the summary states
#' what the halves and all resamples named. The result keeps them in
#' `agreement` (`agreed`, each half's suggestion and top group, `whole`, and
#' the resample and mask counts) and the methods named in `candidateSet`. The
#' top group, the margin, and the intervals always come from all resamples. The
#' top group retains candidates whose paired bootstrap
#' difference from the best candidate has its one-sided 2.5% percentile within
#' `margin` (10% of the best candidate's improvement over the reference `"none"`
#' or simplest scored imputer), requiring at least 50% finite bootstrap draws
#' (never substituting a point difference for missing bootstrap intervals).
#' Ties inside the top group break by complexity tier, then evidence grade. With
#' fewer than 4 resamples (2 in each half) no halves are formed: the check stays
#' ranked and keeps its score table and top group, but withholds a suggestion
#' (`suggested()` returns `NA`) and the summary says that checking agreement
#' on two halves needs at least 4 resamples. This is why a step that ranks
#' draws 10000 resamples by default, 5000 in each half. `suggested()` also
#' returns `NA` for a step that does not rank; `results(x, name)$ranked` tells
#' the two apart. When the suggested method is not the best-scoring one, the
#' summary says that it is suggested because it is the simplest method in the
#' top group and names the best-scoring one with both scores; `bestId` and
#' `wonByTieBreak` record it. For drift and normalization (with a measured
#' factor), when the `"none"` baseline stays inside the top group even though
#' the best eligible candidate improves the score by more than 10% of `"none"`'s
#' score, the check returns no suggestion (`suggested()` returns `NA`,
#' `cannotTell` is `TRUE`) and states that the comparison cannot tell with
#' these data. For drift, `table$improvedFeatureShare` (and
#' `diagnostics$improvedFeatureShare`) also records the share of features whose
#' held-out QC RSD drops by more than `margin` relative to `"none"`; when the
#' median stays flat while at least 15% of features and the held-out RMS RSD
#' improve by more than `margin`, the summary flags that minority-feature
#' drift. Candidate IDs in explicit specification lists must
#' be unique (`"none"` is reserved for the no-operation baseline); parsed
#' candidate specifications are stored in `candidateSpecs` (alongside
#' `suggestedSpec`) on the returned `mastroAssessment` object.
#'
#' @inheritParams mastroParams
#' @param from Character string naming the input layer to read, or `NULL` (the
#'     default) to use the newest unscaled layer.
#' @param step Character string naming the processing step: `"drift"`,
#'     `"batch"`, `"normalization"`, `"transformation"`, `"imputation"`, or
#'     `"scaling"`.
#' @param candidates Optional character vector of method IDs or list of
#'     candidate specifications (`list(method = ..., ...)`). When `NULL`
#'     (default), evaluates every registered method for `step`; for
#'     `"drift"`, every method except `"tGAM"` (see `assessDrift()`).
#' @param measuredFactor Optional character string naming a positive numeric
#'     dilution column in `colData(x)` (for example `"osmolality"` or
#'     `"specificGravity"`) used to rank `normalization` candidates. When
#'     `measuredFactor = "specificGravity"`, refractometer readings in
#'     `(1.000, 1.100]` are transformed internally to solute excess `SG - 1`
#'     before taking `log2` (values equal to `1.000` are excluded from the
#'     benchmark with a warning; values `< 1.000` or
#'     `> 1.100` stop with an error).
#' @param goal Character string for `step = "transformation"`: `"foldChange"`
#'     (default; transforms that drop `log` fold-change units are marked as
#'     not compatible with fold changes) or `"association"` (none is
#'     marked). The transformation step names no method for either goal.
#' @param nBoot Integer number of paired bootstrap resamples, or `NULL`
#'     (default). The default is 10000 for step-level checks that rank
#'     (`"drift"`, `"imputation"`, and `"normalization"` with a
#'     `measuredFactor`), and 1000 for unranked steps (`"batch"`,
#'     `"transformation"`, `"scaling"`, and `"normalization"` without a
#'     measured factor). A number given here is used as given, for every step.
#'     For `step = "imputation"`, `nBoot` is the number of resamples of the
#'     masks.
#' @param nRepeats Integer number of independent physical threshold + MAR masks
#'     for `step = "imputation"` (`100L` by default). With fewer than 20 the
#'     imputation step is reported unranked.
#' @param maskFraction Numeric fraction of observed entries in well-observed
#'     study features masked per repeat (`0.10` by default).
#' @param margin Numeric relative-improvement share defining the top group
#'     (`0.10` = 10% by default).
#' @param name Optional character string naming the stored assessment result in
#'     `results(x)`. When `NULL` (default), prefixes `"assess"` to the
#'     capitalized `step` name. Examples are `"assessDrift"` and
#'     `"assessImputation"`.
#'
#' @return `x` (`MastroExperiment`) with a `mastroAssessment` object stored in
#'     `results(x, name)` and one provenance entry; assay layers are unchanged.
#'
#' @section What it needs:
#' A `MastroExperiment` or `SummarizedExperiment` whose input layer (`from`, or
#' newest unscaled layer) matches the candidate step. Methods whose metadata or
#' optional package requirements are unmet are recorded as `"excluded"` with
#' their reason rather than aborting.
#'
#' @references
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' Low B, Wang Y, Zhao T, Yu H, Huan T (2024) Closing the knowledge gap of
#' post-acquisition sample normalization in untargeted metabolomics. *ACS
#' Meas Sci Au* 4(6):702-711. \doi{10.1021/acsmeasuresciau.4c00047}
#'
#' Wiesenfarth M et al. (2021) Methods and open-source toolkit for analyzing and
#' visualizing challenge results. *Sci Rep* 11(1):2369.
#' \doi{10.1038/s41598-021-82017-6}
#'
#' @family assessment
#' @seealso `assessDrift()`, `assessBatch()`, `assessNormalization()`,
#'     `assessTransformation()`, `assessImputation()`, `assessScaling()`,
#'     `assessPipelines()`, `suggested()`, `plotAssessmentSummary()`,
#'     `plotAssessmentDifferences()`, `reportAssessment()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessStep(
#'     exampleData(),
#'     step = "drift",
#'     candidates = c("none", "linear"),
#'     nBoot = 40L,
#'     verbose = FALSE
#' )
#' results(ex, "assessDrift")$table[, c("candidate", "inTopGroup")]
assessStep <- function(
    x,
    step = c(
        "drift", "batch", "normalization",
        "transformation", "imputation", "scaling"
    ),
    candidates = NULL,
    from = NULL,
    group = NULL,
    batch = "batch",
    qcSamples = NULL,
    measuredFactor = NULL,
    goal = c("foldChange", "association"),
    nBoot = NULL,
    nRepeats = 100L,
    maskFraction = 0.10,
    margin = 0.10,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = NULL,
    verbose = TRUE
) {
    step <- match.arg(step)
    goal <- match.arg(goal)
    nBoot <- .validateNBoot(.defaultResamples(nBoot, step, measuredFactor))
    if (!is.numeric(margin) || length(margin) != 1L || margin < 0) {
        .mastroAbort("{.arg margin} must be a non-negative number.")
    }
    x <- .asMastro(x)
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    layerRow <- .pickTargetLayerRow(x, tbl, from = from, stepBackScaled = TRUE)
    .checkProcessedCoverage(x, layerRow$name)
    candSpecs <- .ensureNoneCandidate(
        step, .parseCandidateSpecs(step, candidates), verbose
    )

    outName <- if (!is.null(name)) {
        name
    } else {
        paste0("assess", toupper(substring(step, 1L, 1L)), substring(step, 2L))
    }
    stepOut <- .dispatchStepAssessment(
        step = step, candSpecs = candSpecs, x = x, layerRow = layerRow,
        group = group, batch = batch, qcSamples = qcSamples,
        measuredFactor = measuredFactor, goal = goal,
        nBoot = as.integer(nBoot), nRepeats = as.integer(nRepeats),
        maskFraction = as.double(maskFraction), margin = as.double(margin),
        seed = seed, BPPARAM = BPPARAM, verbose = verbose
    )
    specInfo <- .buildCandidateSpecInfo(candSpecs, stepOut$suggested)
    assessObj <- structure(
        c(
            list(
                name = outName,
                step = step,
                layer = layerRow$name,
                layerScale = layerRow$scale,
                margin = as.double(margin),
                candidateSpecs = specInfo$candidateSpecs,
                suggestedSpec = specInfo$suggestedSpec
            ),
            stepOut
        ),
        class = "mastroAssessment"
    )
    x <- .storeWholeResult(x, outName, assessObj, outName, layerRow$name)
    .mastroInform(
        paste(
            "Assessed {step} on layer",
            "{.val {layerRow$name}}: {assessObj$summary}"
        ),
        verbose = verbose
    )
    .logStep(
        x = x, verb = outName, step = "assessment", method = step,
        from = layerRow$name, output = outName,
        parameters = list(
            step = step,
            candidates = vapply(candSpecs, `[[`, character(1), "candId"),
            measuredFactor = measuredFactor,
            goal = goal,
            margin = margin,
            nBoot = as.integer(nBoot),
            nRepeats = as.integer(nRepeats)
        ),
        seed = seed,
        diagnostics = list(
            ranked = assessObj$ranked,
            suggested = assessObj$suggested,
            topGroup = assessObj$topGroup
        )
    )
}

.buildCandidateSpecInfo <- function(candSpecs, suggestedId) {
    specMap <- stats::setNames(
        lapply(candSpecs, function(cs) {
            list(candidate = cs$candId, method = cs$method, args = cs$args)
        }),
        vapply(candSpecs, `[[`, character(1), "candId")
    )
    hasSug <- .isSingleString(suggestedId) && suggestedId %in% names(specMap)
    list(
        candidateSpecs = specMap,
        suggestedSpec = if (hasSug) specMap[[suggestedId]] else NULL
    )
}
## Default resample count: 10000 for a ranked step (5000 per split half) and
## 1000 for an unranked diagnostic step (batch, transformation, scaling,
## normalization without a measured factor). It is decided by the step alone,
## before anything is scored; a number given is used as given.
.defaultResamples <- function(nBoot, step, measuredFactor = NULL) {
    if (!is.null(nBoot)) {
        return(nBoot)
    }
    ranks <- step %in% c("drift", "imputation") ||
        (identical(step, "normalization") && !is.null(measuredFactor))
    if (ranks) 10000L else 1000L
}

.isPositiveWhole <- function(val) {
    if (!is.numeric(val) || length(val) != 1L) {
        return(FALSE)
    }
    if (!is.finite(val) || val < 1) {
        return(FALSE)
    }
    val <= .Machine$integer.max && val == trunc(val)
}

## Validates `nBoot`: a single finite whole number >= 1 (rejects 0, negative,
## NA, non-numeric, non-scalar, non-finite, or fractional values with
## `mastro_error_input`).
.validateNBoot <- function(nBoot) {
    if (!.isPositiveWhole(nBoot)) {
        .mastroAbort(
            "{.arg nBoot} must be a single positive integer (>= 1).",
            class = "mastro_error_input"
        )
    }
    as.integer(nBoot)
}

## Smallest number of fitting QCs per batch that a QC-fitted candidate
## needs: its registered `minPooledQC` (the drift methods carry their
## workers' real per-batch minimums there; 3 when an entry sets none) or its
## `minQC` / `minFit` (the candidate's own argument, else the worker's
## default), whichever is larger. 0 when the candidate is not fitted on QCs.
.candidateMinFitQCs <- function(cand) {
    if (!identical(cand$spec$fitOn, "pooledQC")) {
        return(0L)
    }
    as.integer(max(
        .minPooledQC(cand$spec), .workerMinFitQCs(cand), na.rm = TRUE
    ))
}

.workerMinFitQCs <- function(cand) {
    wFormals <- formals(cand$spec$worker)
    for (nm in c("minQC", "minFit")) {
        if (!is.null(cand$args[[nm]])) {
            return(as.integer(cand$args[[nm]]))
        }
        if (nm %in% names(wFormals)) {
            return(as.integer(eval(wFormals[[nm]])))
        }
    }
    NA_integer_
}

## Explains why held-out QC scoring is not possible: no pooled QCs at all, or
## fewer than 3 QCs that can be held out. The drift check uses it only
## without pooled QCs; when QCs exist but too few can be held out to compare
## corrections, `.describeTooFewHeldOutQCs()` says why. The batch check and
## the joint check (`lead`) also call this helper.
.describeHoldoutShortfall <- function(
    step, qcPos, batchVec, nEval, needed, neededBy, lead = "Drift is unranked"
) {
    if (length(qcPos) == 0L) {
        return(paste(
            "No pooled QCs are available, so held-out QC scoring is not",
            "possible; reporting unranked secondary diagnostics."
        ))
    }
    if (!identical(step, "drift")) {
        return(sprintf(
            paste(
                "Only %d pooled QC(s) available; held-out scoring needs at",
                "least 3. Reporting unranked secondary diagnostics."
            ),
            length(qcPos)
        ))
    }
    sprintf(
        paste0(
            "%s: only %d QC(s) can be held out, and held-out ",
            "scoring needs at least 3. Pooled QCs: %s. The first and last QC ",
            "of a batch always stay in the fit%s, so a batch contributes ",
            "held-out QCs only with at least %d QCs."
        ),
        lead, nEval, .qcCountsPhrase(qcPos, batchVec),
        .fitMinimumPhrase(needed, neededBy), max(3L, needed + 1L)
    )
}

## "batch B1 has 4, batch B2 has 0": the pooled QCs of every batch in
## `batchVec` (preserving batch order, including batches with 0 pooled QCs).
.qcCountsPhrase <- function(qcPos, batchVec) {
    batches <- if (is.factor(batchVec)) {
        levels(droplevels(batchVec))
    } else {
        unique(as.character(batchVec[!is.na(batchVec)]))
    }
    qcPerBatch <- table(factor(
        as.character(batchVec[qcPos]), levels = batches
    ))
    paste(
        sprintf("batch %s has %d", names(qcPerBatch), as.integer(qcPerBatch)),
        collapse = ", "
    )
}

## The QCs the most demanding candidates need left in the fit, or "". With
## `excluded`, every candidate that too few pooled QCs exclude here, so that a
## reader sees all candidates the table shows as excluded for low QC counts.
.fitMinimumPhrase <- function(needed, neededBy, excluded = character()) {
    if (needed <= 0L) {
        return("")
    }
    out <- sprintf(
        "; with one more left out, %s %s at least %d QCs left to fit",
        paste0("\"", neededBy, "\"", collapse = ", "),
        if (length(neededBy) > 1L) "need" else "needs", needed
    )
    if (length(excluded) == 0L) {
        return(out)
    }
    several <- length(excluded) > 1L
    paste0(out, sprintf(
        " (%s %s excluded here, because a batch has fewer pooled QCs than %s)",
        paste0("\"", excluded, "\"", collapse = ", "),
        if (several) "are" else "is", if (several) "each needs" else "it needs"
    ))
}

## The pooled QCs per batch that would be enough, the same number in every
## batch (sufficient, not necessary: other designs can be enough too); or,
## when fewer than two candidates could be scored whatever the QCs, that no
## number is.
.perBatchAdviceSentence <- function(nBatches, needed, comparable = TRUE) {
    if (!isTRUE(comparable)) {
        return(paste(
            "More pooled QCs alone would not let the candidates be compared:",
            "fewer than two of them can be scored on these data, whatever the",
            "number of QCs"
        ))
    }
    sprintf(
        paste(
            "With %d pooled QCs or more in %s, enough QCs could be held out",
            "to compare these candidates"
        ),
        .qcsPerBatchNeeded(nBatches, needed),
        if (nBatches == 1L) {
            "the batch"
        } else {
            sprintf("each of the %d batches", nBatches)
        }
    )
}

## Why the drift check gives no suggestion when too few QCs can be held out
## (`.enoughHeldOutQCs()`): how many can be held out, how many the
## comparison needs, and how many pooled QCs per batch would be enough for
## these candidates (`.qcsPerBatchNeeded()`), naming the candidates that set
## that number as well as those excluded by too few pooled QCs (`excluded`).
.describeTooFewHeldOutQCs <- function(
    qcPos, batchVec, nEval, needed, neededBy, excluded = character(),
    comparable = TRUE
) {
    sprintf(
        paste0(
            "No suggestion: too few pooled QCs can be held out to compare ",
            "drift corrections, so this check cannot tell whether a ",
            "correction helps. %d QC(s) can be held out; the comparison ",
            "needs at least %d. Pooled QCs: %s. The first and last QC of a ",
            "batch always stay in the fit%s. %s."
        ),
        nEval, .minHeldOutQCs(), .qcCountsPhrase(qcPos, batchVec),
        .fitMinimumPhrase(needed, neededBy, excluded),
        .perBatchAdviceSentence(length(unique(batchVec)), needed, comparable)
    )
}

## What the drift result records about its held-out QCs (diagnostics):
## whether too few could be held out to compare corrections, the minimum
## (`.minHeldOutQCs()`), and the pooled QCs per batch that would be enough
## (`NA` when no number would be, `comparable` FALSE).
.heldOutRecord <- function(evalQCs, batchVec, needed, comparable = TRUE) {
    list(
        tooFewHeldOutQCs = !.enoughHeldOutQCs(evalQCs),
        minHeldOutQCs = .minHeldOutQCs(),
        qcsPerBatchNeeded = if (isTRUE(comparable)) {
            .qcsPerBatchNeeded(length(unique(batchVec)), needed)
        } else {
            NA_integer_
        }
    )
}

## The needs of a candidate that count pooled QCs (`.reqPooledQC()`,
## `.reqPooledQCPerBatch()`): more pooled QCs meet them.
.pooledQCCountNeeds <- c("pooledQC", "pooledQCPerBatch")

## Where a drift candidate stands on these data: "eligible"; "fewQCs" when
## only its pooled-QC counts exclude it (its eligibility, checked again
## without those needs, holds), so that more pooled QCs bring it back; or
## "excluded" for a reason that more QCs do not cure (a missing package, an
## order violation, a missing batch column, ...).
.candidateQCStanding <- function(
    cand, x, layerRow, qcSamples, groupCol, batchCol = "batch"
) {
    if (identical(cand$spec$step, "drift") &&
            !is.na(.heldOutRefusal(cand$spec$step, cand$spec, cand$args))) {
        return("excluded")
    }
    check <- function(spec) {
        isTRUE(.checkCandidateEligibility(
            x, spec, layerRow, qcSamples, groupCol, batchCol = batchCol
        )$ok)
    }
    if (check(cand$spec)) {
        return("eligible")
    }
    spec <- cand$spec
    spec$requires <- setdiff(spec$requires, .pooledQCCountNeeds)
    if (check(spec)) "fewQCs" else "excluded"
}

## The fit minimum that sets the pooled QCs per batch the refusal advises:
## that of every candidate that is eligible or that more pooled QCs bring
## back (a design with that many QCs in every batch brings it back, so it
## must be counted), with the candidates that set that maximum (`by`) and
## every candidate excluded by too few pooled QCs here (`excluded`);
## `comparable` is FALSE when fewer than two candidates could be scored
## whatever the number of QCs.
.heldOutAdvice <- function(ids, standing, fitMin) {
    counts <- standing != "excluded"
    needs <- ifelse(counts, fitMin, 0L)
    needed <- max(0L, needs)
    by <- ids[counts & needs == needed]
    list(
        needed = needed, by = by,
        excluded = ids[standing == "fewQCs"],
        comparable = sum(counts) >= 2L
    )
}

## Chooses the held-out QCs. Every candidate is scored on the same held-out
## QCs, so a batch contributes only when the most demanding eligible
## candidate can still be fitted with one QC left out. For drift, `enough`
## says whether they are enough to compare corrections
## (`.enoughHeldOutQCs()`); when they are not, `note` says why and how many
## pooled QCs per batch would be enough (`.heldOutAdvice()`).
.planHoldoutQCs <- function(
    step, candSpecs, x, layerRow, qcPos, qcSamples, sampleCtx
) {
    if (!identical(step, "drift")) {
        return(list(
            evalQCs = qcPos,
            note = .describeHoldoutShortfall(
                step, qcPos, sampleCtx$batchVec, length(qcPos), 0L, character()
            )
        ))
    }
    ids <- vapply(candSpecs, `[[`, character(1), "candId")
    standing <- vapply(
        candSpecs, .candidateQCStanding, character(1), x = x,
        layerRow = layerRow, qcSamples = qcSamples,
        groupCol = sampleCtx$groupColName,
        batchCol = .orDefault(sampleCtx$batchColName, "batch")
    )
    fitMin <- vapply(seq_along(candSpecs), function(i) {
        if (identical(standing[[i]], "excluded")) {
            return(0L)
        }
        .candidateMinFitQCs(candSpecs[[i]])
    }, integer(1))
    needs <- ifelse(standing == "eligible", fitMin, 0L)
    needed <- max(0L, needs, na.rm = TRUE)
    evalQCs <- .selectEvaluatedQCs(
        qcPos, sampleCtx$batchVec, sampleCtx$injectionOrder, needed
    )
    neededBy <- ids[!is.na(needs) & needs == needed]
    advice <- .heldOutAdvice(ids, standing, fitMin)
    enough <- .enoughHeldOutQCs(evalQCs)
    note <- if (length(qcPos) > 0L && !enough) {
        .describeTooFewHeldOutQCs(
            qcPos, sampleCtx$batchVec, length(evalQCs), advice$needed,
            advice$by, advice$excluded, advice$comparable
        )
    } else {
        .describeHoldoutShortfall(
            step, qcPos, sampleCtx$batchVec, length(evalQCs), needed, neededBy
        )
    }
    list(
        evalQCs = evalQCs, note = note, enough = enough,
        standing = stats::setNames(standing, ids),
        record = .heldOutRecord(
            evalQCs, sampleCtx$batchVec, advice$needed, advice$comparable
        )
    )
}

## Reads how the assessed layer converts back to linear values, runs the
## step, and withholds the ranking when the step's criteria need linear
## values that the layer cannot give exactly. With `conclude = FALSE` the
## drift check's summary leaves out the conclusion drawn when "none" stays in
## its top group (`.referenceStaysConclusion()`): the joint check asks for it
## so, and draws its own.
.dispatchStepAssessment <- function(
    step, candSpecs, x, layerRow, group, batch, qcSamples,
    measuredFactor, goal, nBoot, nRepeats, maskFraction, margin, seed, BPPARAM,
    conclude = TRUE, loessTracker = NULL, warnUnknownStudyCurve = TRUE,
    driftPrefix = NULL, verbose = FALSE
) {
    scaleSpec <- .layerScaleSpec(
        x, layerRow$name,
        preserveNormalization = !identical(step, "imputation")
    )
    attr(layerRow, "scaleSpec") <- scaleSpec
    out <- .runStepAssessment(
        step, candSpecs, x, layerRow, group, batch, qcSamples,
        measuredFactor, goal, nBoot, nRepeats, maskFraction, margin, seed,
        BPPARAM, conclude, loessTracker = loessTracker,
        warnUnknownStudyCurve = warnUnknownStudyCurve,
        driftPrefix = driftPrefix, verbose = verbose
    )
    if (!is.null(out$prefixHoldoutError)) {
        return(out)
    }
    needsLinear <- step %in% c("drift", "batch", "normalization", "imputation")
    if (needsLinear && is.null(scaleSpec$toLinear)) {
        out$ranked <- FALSE
        out$suggested <- NA_character_
        out$topGroup <- character()
        out$table$inTopGroup <- FALSE
        out$agreement <- NULL
        out$candidateSet <- NULL
        out[names(.tieBreakFields(NULL))] <- .tieBreakFields(NULL)
        out$summary <- paste("This step is unranked:", scaleSpec$reason)
    }
    out
}

.buildDriftPrefixFolds <- function(driftPrefix, actIdx, evalQCs, BPPARAM) {
    prefix <- driftPrefix$prefix
    baseX <- driftPrefix$x
    baseLayer <- driftPrefix$layerRow$name
    baseSeed <- driftPrefix$seed
    runOne <- function(leftName) {
        curX <- baseX
        curLay <- baseLayer
        for (d in seq_len(prefix$n)) {
            outNm <- sprintf(".pStep_%d", d)
            stepSeed <- if (!is.null(baseSeed)) as.integer(baseSeed) + d
            run <- .runCollectingWarnings(.applyHeldOutStep(
                x = curX, verbName = names(prefix$steps)[d],
                stepSettings = prefix$steps[[d]], fromLayer = curLay,
                outName = outNm, allowInvalidOrder = prefix$allowInvalidOrder,
                seed = stepSeed, leftName = leftName
            ))
            if (!is.null(run$error)) {
                return(list(error = conditionMessage(run$error)))
            }
            curX <- run$value
            curLay <- outNm
        }
        tbl <- S4Vectors::metadata(curX)$mastroRecord$layers
        lRow <- .pickTargetLayerRow(curX, tbl, curLay, FALSE)
        list(
            x = curX, layerRow = lRow,
            scaleSpec = .layerScaleSpec(
                curX, curLay, preserveNormalization = TRUE
            )
        )
    }
    leftNames <- colnames(baseX)[actIdx[evalQCs]]
    folds <- BiocParallel::bplapply(leftNames, runOne, BPPARAM = BPPARAM)
    errs <- Filter(function(f) !is.null(f$error), folds)
    if (length(errs) > 0L) {
        return(list(
            ok = FALSE,
            reason = paste(
                "The steps before the drift step could not be cross-fitted",
                "with a held-out QC left out:",
                gsub("\\s+", " ", errs[[1L]]$error),
                "No drift method is gated."
            )
        ))
    }
    list(ok = TRUE, targets = folds)
}

.assessDriftOrBatchStep <- function(
    step, candSpecs, x, layerRow, actFeat, actSamp, actIdx, qcPos,
    sampleCtx, group, batch, qcSamples, nBoot, margin, seed, BPPARAM,
    conclude, loessTracker, warnUnknownStudyCurve, driftPrefix,
    verbose = FALSE
) {
    plan <- .planHoldoutQCs(
        step, candSpecs, x, layerRow, qcPos, qcSamples, sampleCtx
    )
    evalQCs <- plan$evalQCs
    foldTargets <- NULL
    if (identical(step, "drift") && !is.null(driftPrefix) &&
            length(evalQCs) >= 3L) {
        fRes <- .buildDriftPrefixFolds(driftPrefix, actIdx, evalQCs, BPPARAM)
        if (!isTRUE(fRes$ok)) {
            return(list(prefixHoldoutError = fRes$reason))
        }
        foldTargets <- fRes$targets
    }
    nCand <- length(candSpecs)
    rawOuts <- BiocParallel::bplapply(seq_along(candSpecs), function(i) {
        .informCandidateStart(step, candSpecs[[i]]$candId, i, nCand, verbose)
        cSeed <- .candidateSeed(
            seed, paste0(step, ":", candSpecs[[i]]$candId)
        )
        .evalDriftOrBatchCandidate(
            candSpecs[[i]], x, layerRow, actFeat, actSamp,
            qcPos, evalQCs, qcSamples, sampleCtx, cSeed,
            foldTargets = foldTargets
        )
    }, BPPARAM = BPPARAM)
    .withLocalSeed(
        seed,
        .scoreDriftOrBatchTable(
            step, candSpecs, rawOuts, x, layerRow, actSamp, qcPos, evalQCs,
            sampleCtx, group, batch, nBoot, margin, plan, conclude,
            qcSamples = qcSamples, loessTracker = loessTracker,
            warnUnknownStudyCurve = warnUnknownStudyCurve
        )
    )
}

.runStepAssessment <- function(
    step, candSpecs, x, layerRow, group, batch, qcSamples,
    measuredFactor, goal, nBoot, nRepeats, maskFraction, margin, seed, BPPARAM,
    conclude = TRUE, loessTracker = NULL, warnUnknownStudyCurve = TRUE,
    driftPrefix = NULL, verbose = FALSE
) {
    actFeat <- .activeFeatures(x)
    actSamp <- .activeSamples(x)
    actIdx <- which(actSamp)
    studyPos <- which(.selectSampleMask(x, "study", qcSamples = qcSamples)[
        actIdx
    ])
    qcPos <- which(.selectSampleMask(x, "qc", qcSamples = qcSamples)[actIdx])
    dilPos <- which(.selectSampleMask(x, "dilutionQC")[actIdx])
    gCol <- if (!is.null(group)) group else "group"
    sampleCtx <- .buildSampleContext(
        x, actSamp, batch, gCol, qcSamples = qcSamples
    )
    sampleCtx$groupColName <- gCol
    sampleCtx$batchColName <- batch

    if (step %in% c("drift", "batch")) {
        return(.assessDriftOrBatchStep(
            step, candSpecs, x, layerRow, actFeat, actSamp, actIdx, qcPos,
            sampleCtx, group, batch, qcSamples, nBoot, margin, seed, BPPARAM,
            conclude, loessTracker, warnUnknownStudyCurve, driftPrefix,
            verbose = verbose
        ))
    }
    if (identical(step, "normalization")) {
        return(.withLocalSeed(
            seed,
            .assessNormStep(
                candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcPos,
                dilPos, qcSamples, sampleCtx, measuredFactor, nBoot, margin,
                seed, BPPARAM
            )
        ))
    }
    if (identical(step, "transformation")) {
        return(.withLocalSeed(
            seed,
            .assessTransformStep(
                candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcPos,
                qcSamples, sampleCtx, goal, nBoot, margin, seed, BPPARAM
            )
        ))
    }
    if (identical(step, "imputation")) {
        return(.assessImputeStep(
            candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcSamples,
            nRepeats, maskFraction, nBoot, margin, seed, BPPARAM,
            verbose = verbose
        ))
    }
    .assessScalingStep(
        candSpecs, x, layerRow, actFeat, actSamp, studyPos, qcSamples,
        sampleCtx, seed, BPPARAM
    )
}

#' @export
print.mastroAssessment <- function(x, ...) {
    cat(sprintf(
        "mastroAssessment: %s (layer: \"%s\", ranked: %s)\n",
        x$step, x$layer, x$ranked
    ))
    critLine <- if (isTRUE(x$diagnostics$withinBatchRSD)) {
        sprintf(
            paste(
                "%s (within-batch pooled held-out QC RSD;",
                "trainingQCRSD is run-wide)"
            ),
            x$primaryCriterion
        )
    } else if (.isWithinBatchDriftAssessment(x)) {
        sprintf(
            paste(
                "%s (within-batch pooled held-out QC RSD;",
                "heldOutRmsRSD is run-wide)"
            ),
            x$primaryCriterion
        )
    } else {
        x$primaryCriterion
    }
    cat(sprintf("Primary criterion: %s\n", critLine))
    cat(sprintf("Summary: %s\n\n", x$summary))
    showCols <- intersect(
        c(
            "candidate", "status", "complexity", "grade",
            "primaryScore", "ciLower", "ciUpper", "passedStage1",
            "inTopGroup", "reason"
        ),
        colnames(x$table)
    )
    disp <- x$table[, showCols, drop = FALSE]
    for (nm in intersect(c("primaryScore", "ciLower", "ciUpper"), showCols)) {
        disp[[nm]] <- round(disp[[nm]], 4L)
    }
    print(disp, row.names = FALSE)
    invisible(x)
}

#' Assess within-batch signal-drift correction methods on held-out QCs
#'
#' Benchmarks drift-correction candidates on `x` using leave-interior-QC-out
#' within-batch pooled median feature RSD (%) (`heldOutMedianRSD`; Broadhurst
#' et al. 2018), alongside winsorized RMS within-batch held-out QC RSD
#' (`heldOutRmsRSD`), run-wide training QC RSD across all pooled QCs
#' (`trainingQCRSD`), and within-batch residual LOESS trend RSD
#' (`withinBatchTrend`). On single-batch studies, within-batch pooled median
#' feature RSD reduces identically to run-wide feature RSD. The boundary QCs of
#' each batch always stay in `fitOn`. On multi-batch
#' studies, held-out QC RSD is computed within-batch so differences between
#' batches (batch offsets) are not judged by this check. Use `assessBatch()`
#' or the `batch` stage of `assessPipelines()` to evaluate between-batch
#' differences.
#'
#' The first and last QC of each batch always stay in the fit. A batch
#' contributes held-out QCs only when, with one QC left out, enough QCs remain
#' for every candidate to be fitted: the largest per-batch minimum among the
#' candidates (each method's registered `minPooledQC`, or
#' its `minFit` / `minQC` when larger). When fewer than `r .minHeldOutQCs()`
#' QCs can be held out, or a candidate's held-out fit adjusts nothing, the
#' step is reported unranked with the reason and gives no suggestion
#' (section "What it needs").
#'
#' A method is named only when the two halves of the resamples and all of
#' them name the same one; otherwise the check stays ranked and
#' `suggested()` returns `NA` (see `assessStep()`). The restriction on fitting
#' drift curves to study samples needs the group column, either `"group"` in
#' `colData(x)` or the argument `group`; without it, `"tGAM"` is excluded and
#' other curves warn and cannot be suggested.
#'
#' @inheritParams assessStep
#' @param candidates Optional character vector of drift-correction method IDs or
#'     list of candidate specifications (`list(method = ..., ...)`). When `NULL`
#'     (default), evaluates every registered drift method except `"tGAM"`,
#'     which is compared when it is named here (section "Run time and
#'     defaults").
#' @param nBoot Integer number of paired bootstrap resamples (`10000L` by
#'     default, as for every step-level check that ranks; `assessStep()`).
#' @param name Character string naming the stored assessment result in
#'     `results(x)` (`"assessDrift"` by default).
#'
#' @return `x` (`MastroExperiment`) with `mastroAssessment` stored in
#'     `results(x, name)` and assay layers intact. The default result name is
#'     `"assessDrift"`.
#'
#' @section Run time and defaults:
#' With `candidates = NULL` (the default), `assessDrift()` evaluates 8 of the
#' 9 registered drift methods (`"clusterDrift"`, `"linear"`, `"loess"`,
#' `"none"`, `"notameSpline"`, `"qcRFSC"`, `"qcRSC"`, and `"tiger"`, excluding
#' any whose requirements or optional package are absent) using
#' leave-interior-QC-out refits and `nBoot = 10000L` paired bootstrap
#' resamples. `"tGAM"` is not in the default set, because it alone takes most
#' of the run time: every candidate is refitted once per held-out QC, and each
#' `"tGAM"` fit is iterative. It is available via `candidates`, for example
#' `candidates = c("none", "loess", "tGAM")`, and via
#' `correctDrift(method = "tGAM")`. Naming `"tGAM"` is worthwhile when single
#' pooled QCs lie far from the trend, which is the case the method was made
#' for.
#'
#' Run time scales with the feature count, the number of held-out pooled QCs,
#' and the candidate set: `"linear"`, `"loess"`, `"qcRSC"`, and
#' `"notameSpline"` are the fastest per held-out refit, whereas iterative
#' `"tGAM"` and complete-data ensemble candidates (`"qcRFSC"`, `"tiger"`) are
#' substantially slower on cohorts with thousands of features and dozens of
#' QCs. Both `candidates` and `nBoot` control the run time; restrict
#' `candidates` or supply a parallel `BPPARAM` backend to shorten runs. When
#' `verbose = TRUE` under the default serial backend (`SerialParam()`), one
#' progress line is printed as each candidate starts; parallel `BPPARAM`
#' workers may not relay messages to the console.
#'
#' @section What it needs:
#' A `MastroExperiment` with `colData(x)$injectionOrder` and pooled QCs
#' (`colData(x)$sampleType == "pooledQC"` or `qcSamples`) for held-out QC
#' ranking. A batch gives held-out QCs only when every candidate can still be
#' fitted with one QC left out. That needs at least 4 QCs in the batch for
#' `"linear"` and `"loess"` (leaving 3). For `"tGAM"`, `"qcRSC"`, and
#' `"notameSpline"`, it needs 5 (leaving 4). Leave-one-QC-out can penalize
#' flexible smoothing splines when a batch holds few QCs. Comparing the
#' corrections needs at least `r .minHeldOutQCs()` held-out QCs in all, so the
#' built-in methods need
#' `r .qcsPerBatchNeeded(1L, max(.driftMinFitPerBatch))` pooled QCs in a run
#' of one batch. With more batches, how many pooled QCs per batch are enough
#' depends on the batches and on the candidates: the message gives the
#' number for the design at hand. With few held-out QCs, wide intervals can
#' keep `"none"` inside the top group on data with real drift. When the best
#' eligible candidate improves the held-out median QC RSD by more than 10% of
#' `"none"`'s score while `"none"` stays in the top group, the check returns no
#' suggestion (`suggested()` returns `NA`, `cannotTell = TRUE`) and reports
#' that the comparison cannot tell with these data. The table and diagnostics
#' also record `improvedFeatureShare` (the share of features whose held-out QC
#' RSD drops by more than `margin` relative to `"none"`), and the summary flags
#' subsets of drifting features when the median stays flat while at least 15%
#' of features and the held-out RMS RSD improve by more than `margin`. With 4
#' pooled QCs per batch only 2 are held out per batch, so the comparison
#' interval takes few distinct values and can be narrow by construction; 6 or
#' more pooled QCs per batch are advised for the comparison.
#'
#' With fewer than `r .minHeldOutQCs()` held-out QCs the step gives no
#' suggestion (`suggested()` returns `NA`). The message and the stored summary
#' say why, how many QCs could be held out and how many pooled QCs in every
#' batch would be enough to compare the same candidates
#' (`diagnostics$qcsPerBatchNeeded`). That number is enough, not a minimum:
#' other designs, with more QCs in some batches and fewer in others, can be
#' enough too. It counts candidates excluded by too few pooled QCs (which
#' become eligible when more QCs are present) and names the ones that set it.
#' A candidate excluded for another reason (such as a missing package) does
#' not count, and no number is given when fewer than two candidates could be
#' scored whatever the QCs.
#' `results(x, name)$diagnostics$tooFewHeldOutQCs` is `TRUE`. The scores stay
#' in the table, unranked. With so few QCs the check cannot tell whether a
#' correction helps; that is not evidence that none is needed.
#' Without any pooled QC (0 active pooled QCs), the message and summary state
#' that no pooled QCs are available and give no QC count. The count is then in
#' `diagnostics$qcsPerBatchNeeded` only, and eligible QC-free candidates
#' report unranked summaries. With 1 or 2 active pooled QCs, the message and
#' summary still report the held-out shortfall counts above. Whenever fewer
#' than 3 active pooled QCs are present (0, 1, or 2), a label-free descriptive
#' summary of within-batch study-sample run-order association is attached at
#' `results(x, name)$diagnostics$studyDrift`. It
#' runs a Blom rank-normal-score orthogonal polynomial nested F-test on
#' within-batch ranked `injectionOrder` (BH FDR < 0.05, requiring at least 8
#' active study samples per batch). Its `status` is `"described"` or
#' `"notAssessed"`. The step remains unranked (`ranked = FALSE`,
#' `suggested = NA`). It gives no drift verdict and names no correction: an
#' association with run order is drift only if the order was randomized with
#' respect to the groups, and this check cannot establish that. When fewer than
#' two candidates can be scored (for example `"none"` and a method excluded by
#' a batch with too few pooled QCs), nothing is compared. The step gives no
#' suggestion and says which candidate was scored and why the others were not.
#'
#' @references
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' Wiesenfarth M et al. (2021) Methods and open-source toolkit for analyzing and
#' visualizing challenge results. *Sci Rep* 11(1):2369.
#' \doi{10.1038/s41598-021-82017-6}
#'
#' @family assessment
#' @seealso `correctDrift()`, `assessBatch()`, `assessStep()`, `suggested()`,
#'     `plotAssessmentSummary()`, `plotAssessmentRSD()`, and the website
#'     article `r .articleLink("drift-and-batch-correction")`.
#' @export
#' @examples
#' ex <- assessDrift(
#'     exampleData()[1:20, ],
#'     candidates = c("none", "linear", "loess"),
#'     nBoot = 40L,
#'     verbose = FALSE
#' )
#' suggested(ex, "assessDrift")
assessDrift <- function(
    x,
    candidates = NULL,
    from = NULL,
    batch = "batch",
    qcSamples = NULL,
    nBoot = 10000L,
    margin = 0.10,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = "assessDrift",
    verbose = TRUE,
    group = NULL
) {
    assessStep(
        x = x, step = "drift", candidates = candidates, from = from,
        group = group, batch = batch, qcSamples = qcSamples, nBoot = nBoot,
        margin = margin, seed = seed, BPPARAM = BPPARAM, name = name,
        verbose = verbose
    )
}

#' Show held-out QC numbers for inter-batch correction methods
#'
#' Computes, for each batch-correction candidate on `x`, the P99-winsorized
#' RMS held-out QC RSD (%) via leave-one-QC-out (including out-of-sample
#' adjustment for `limmaBatch`, `combat`, and `ruvIS`), together with median
#' held-out and training QC RSD, the share of variance explained by batch, and
#' `checkData()`'s batch x group design check.
#'
#' The check shows these numbers only and names no method: it is always
#' reported unranked, `suggested()` returns `NA`, `diagnostics$numbersOnly` is
#' `TRUE`, and the summary says why. Held-out pooled-QC precision alone can
#' favor a correction whose true error is higher than that of another, because
#' pooled QCs cannot show a correction that also removes biological differences
#' or a design in which batch and group are confounded. The numbers are shown
#' for information, and you choose the batch method.
#'
#' @inheritParams assessStep
#' @param candidates Optional character vector of batch-correction method IDs or
#'     list of candidate specifications (`list(method = ..., ...)`). When `NULL`
#'     (default), evaluates every registered batch method.
#' @param nBoot Integer number of paired bootstrap resamples (`1000L` by
#'     default; the check is reported unranked).
#' @param name Character string naming the stored assessment result in
#'     `results(x)` (`"assessBatch"` by default).
#'
#' @return `x` (`MastroExperiment`) with `mastroAssessment` stored in
#'     `results(x, name)` and assay layers intact. The default result name is
#'     `"assessBatch"`.
#'
#' @section What it needs:
#' A multi-batch `MastroExperiment` (`colData(x)$batch`). The held-out QC
#' numbers need >= 3 pooled QCs (`colData(x)$sampleType == "pooledQC"` or
#' `qcSamples`). Log-scale candidates (`limmaBatch`, `combat`, `eigenMS`,
#' `ruvIS`, `ruvQC`) require a log-transformed layer. Complete data are also
#' required for `combat`, `eigenMS`, `ruvIS`, and `ruvQC` (`ruvIS` requires
#' `altExp(x, "internal_standards")`, and `eigenMS` requires `group`).
#'
#' @family assessment
#' @seealso `correctBatch()`, `assessDrift()`, `checkData()`, `suggested()`,
#'     `plotAssessmentSummary()`, `plotAssessmentRSD()`, and the website
#'     article `r .articleLink("drift-and-batch-correction")`.
#' @export
#' @examples
#' exLog <- transformValues(exampleData(), method = "log", verbose = FALSE)
#' exLog <- assessBatch(
#'     exLog,
#'     candidates = c("none", "batchRatio", "limmaBatch"),
#'     nBoot = 40L,
#'     verbose = FALSE
#' )
#' ## The batch check shows held-out QC numbers only and names no method;
#' ## inspect the numbers and apply a chosen method (here "batchRatio"):
#' results(exLog, "assessBatch")$table[, c("candidate", "heldOutRmsRSD")]
#' exCorr <- correctBatch(exLog, method = "batchRatio", verbose = FALSE)
assessBatch <- function(
    x,
    candidates = NULL,
    from = NULL,
    batch = "batch",
    group = NULL,
    qcSamples = NULL,
    nBoot = 1000L,
    margin = 0.10,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = "assessBatch",
    verbose = TRUE
) {
    assessStep(
        x = x, step = "batch", candidates = candidates, from = from,
        group = group, batch = batch, qcSamples = qcSamples, nBoot = nBoot,
        margin = margin, seed = seed, BPPARAM = BPPARAM, name = name,
        verbose = verbose
    )
}

#' Assess sample normalization methods and compositional symmetry assumptions
#'
#' Evaluates sample normalization candidates on `x`. Ranks methods by agreement
#' with an external physiological dilution measurement (`measuredFactor`) when
#' supplied. When `measuredFactor = NULL`, ranking is intentionally withheld
#' (`suggested = NA_character_`) because QC RSD and study RLE cannot detect
#' compositional bias under asymmetric regulation (Low et al. 2024). Agreement
#' with `measuredFactor` also cannot detect group-linked bias, and normalizing
#' directly by `measuredFactor` itself (including any composite containing that
#' column) is excluded from ranking to avoid circularity. All compared methods
#' are evaluated on the common set of study samples supported by every compared
#' candidate; ranking requires at least 4 common supported samples and at least
#' 50% coverage of valid measured-factor samples (recorded in
#' `diagnostics$measuredFactorCoverage` as `commonCoverageFrac`,
#' `nCommonSamples`, and `nBenchmarkSamples`). Always reports per-sample
#' `symmetryFactor` and cross-method factor disagreement (%). The diagnostic
#' `qcRSD` column is computed in-sample on pooled QCs (not cross-fitted for
#' QC-fitted normalizers) and never ranks candidates; use `assessPipelines()`
#' for held-out QC cross-fitting across preprocessing stages.
#'
#' When the group column (`group`, by default `"group"`) is present, the
#' symmetry factors of the study samples are also compared between the study
#' groups, and the comparison is stored in `diagnostics$symmetryByGroup`:
#' the median symmetry factor of each group (`groups`), the Kruskal-Wallis
#' test on the log symmetry factors (`statistic`, `pValue`) and the rank eta
#' squared (`etaSquared`, the share of the rank variance that lies between
#' the groups). A change that runs mostly in one direction in one group
#' places that group's symmetry factors on one side of the other group's,
#' whereas a difference in dilution between the groups leaves them alike.
#' `strong` is `TRUE` when `pValue < 0.01` and `etaSquared >= 0.14`, and the
#' summary then says so; `normalizeSamples()` gives a warning under the same
#' rule. Groups with fewer than 3 usable samples are left out, and when
#' fewer than two groups remain, or there is no group column, `computed` is
#' `FALSE` and `reason` says why. The element `bimodalShift` holds a second
#' check, described in `normalizeSamples()`: its `detected` is `TRUE` when the
#' median differences of the features between two groups split into two separate
#' modes. This diagnostic reads the group labels
#' (`usesLabels` is `TRUE`): it is shown and takes no part in the ranking or
#' in `suggested()`.
#'
#' With a `measuredFactor`, a method is named only when the two halves of
#' the resamples and all of them name the same one, and `"none"` is not named
#' when the best eligible candidate improves the agreement score by more than
#' 10% of `"none"`'s score; otherwise the check stays ranked and `suggested()`
#' returns `NA` (see `assessStep()`).
#'
#' @inheritParams assessStep
#' @param candidates Optional character vector of normalization method IDs or
#'     list of candidate specifications (`list(method = ..., ...)`). When `NULL`
#'     (default), evaluates every registered normalization method.
#' @param nBoot Integer number of paired bootstrap resamples. By default
#'     10000 with a `measuredFactor`, when the check ranks, and 1000 without
#'     one, when it is reported unranked; a number given here is used as
#'     given.
#' @param name Character string naming the stored assessment result in
#'     `results(x)` (`"assessNormalization"` by default).
#'
#' @return `x` (`MastroExperiment`) with `mastroAssessment` stored in
#'     `results(x, name)` and assay layers intact. The default result name is
#'     `"assessNormalization"`.
#'
#' @section What it needs:
#' A `MastroExperiment` with an unscaled layer (`"linear"` or `"log"`). Supply
#' `measuredFactor` (name of a positive numeric column in `colData(x)`, e.g.
#' `"osmolality"`, or urinary `"specificGravity"` in `(1.000, 1.100]`,
#' transformed internally to `SG - 1`) to rank candidates against an external
#' dilution reference.
#' When fewer than two candidates can be scored against it (for example
#' `"none"` and a method that has too few features to run), nothing is
#' compared. The step gives no suggestion (`suggested()` returns `NA`) and
#' says which candidate was scored and why the others were not.
#'
#' @references
#' Low B, Wang Y, Zhao T, Yu H, Huan T (2024) Closing the knowledge gap of
#' post-acquisition sample normalization in untargeted metabolomics. *ACS Meas
#' Sci Au* 4(6):702-711. \doi{10.1021/acsmeasuresciau.4c00047}
#'
#' Wiesenfarth M et al. (2021) Methods and open-source toolkit for analyzing and
#' visualizing challenge results. *Sci Rep* 11(1):2369.
#' \doi{10.1038/s41598-021-82017-6}
#'
#' @family assessment
#' @seealso `normalizeSamples()`, `assessStep()`, `suggested()`,
#'     `plotAssessmentSummary()`, `plotSymmetry()`, `plotDisagreement()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessNormalization(
#'     exampleData(),
#'     candidates = c("none", "totalSum", "median", "pqn", "mdfc"),
#'     verbose = FALSE
#' )
#' results(ex, "assessNormalization")$diagnostics$methodDisagreement$medianPct
assessNormalization <- function(
    x,
    candidates = NULL,
    measuredFactor = NULL,
    from = NULL,
    group = NULL,
    qcSamples = NULL,
    nBoot = if (is.null(measuredFactor)) 1000L else 10000L,
    margin = 0.10,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = "assessNormalization",
    verbose = TRUE
) {
    assessStep(
        x = x, step = "normalization", candidates = candidates, from = from,
        group = group, qcSamples = qcSamples, measuredFactor = measuredFactor,
        nBoot = nBoot, margin = margin, seed = seed, BPPARAM = BPPARAM,
        name = name, verbose = verbose
    )
}

#' Show the spread-against-level diagnostic of transformations
#'
#' Computes, for each transformation candidate on `x`, the leave-one-QC-out
#' cross-fitted Decile SD CV (`decileSDCV`, `CV = SD / mean` of median
#' held-out QC SD across 10 raw-intensity deciles; Huber et al. 2002;
#' Ahlmann-Eltze & Huber 2023), alongside cross-fitted D-ratio, Spearman
#' `|rho|`, study skewness, and the decile profiles drawn by `plotMeanSD()`.
#'
#' The check shows this diagnostic only and names no method, for both values
#' of `goal`: it is reported unranked, `suggested()` returns `NA`, and the
#' summary says why. The diagnostic summarizes cross-intensity spread on
#' pooled QCs and does not predict differential-testing accuracy. Log is the
#' usual default, and you choose the transformation.
#' `results(x, name)$diagnostics$numbersOnly` is `TRUE`. `goal` selects which
#' candidates are compatible with fold changes. Under
#' `goal = "foldChange"` (default), transforms that drop log fold-change
#' units (`rankINT`, `boxCox`, `yeoJohnson`, `clr`, `alr`) are named in the
#' summary. In the table they are marked `suggestable` `FALSE` with the reason.
#'
#' @inheritParams assessStep
#' @param candidates Optional character vector of transformation method IDs or
#'     list of candidate specifications (`list(method = ..., ...)`). When `NULL`
#'     (default), evaluates every registered transformation method.
#' @param goal Character string: `"foldChange"` (default; transforms that drop
#'     `log` fold-change units are marked as not compatible with fold changes)
#'     or `"association"` (none is marked). The transformation step names no
#'     method for either goal.
#' @param nBoot Integer number of paired bootstrap resamples (`1000L` by
#'     default; the check is reported unranked).
#' @param name Character string naming the stored assessment result in
#'     `results(x)` (`"assessTransformation"` by default).
#'
#' @return `x` (`MastroExperiment`) with `mastroAssessment` stored in
#'     `results(x, name)` and assay layers intact. The default result name is
#'     `"assessTransformation"`.
#'
#' @section What it needs:
#' An untransformed `"linear"` layer on `x`. The decile diagnostic needs
#' `>= 3` pooled QCs (`colData(x)$sampleType == "pooledQC"` or `qcSamples`);
#' without QCs, it reports study skewness.
#'
#' @references
#' Huber W et al. (2002) Variance stabilization applied to microarray data
#' calibration and to the quantification of differential expression.
#' *Bioinformatics* 18(Suppl 1):S96-S104.
#' \doi{10.1093/bioinformatics/18.suppl_1.s96}
#'
#' Ahlmann-Eltze C, Huber W (2023) Comparison of transformations for
#' single-cell RNA-seq data. *Nat Methods* 20(5):665-672.
#' \doi{10.1038/s41592-023-01814-1}
#'
#' @family assessment
#' @seealso `transformValues()`, `assessStep()`, `suggested()`,
#'     `plotAssessmentSummary()`, `plotMeanSD()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessTransformation(
#'     exampleData(),
#'     candidates = c("none", "sqrt", "log", "glog"),
#'     nBoot = 40L,
#'     verbose = FALSE
#' )
#' ## The transformation check shows its diagnostic numbers only and names no
#' ## method; inspect the numbers and apply a chosen method (here "log"):
#' results(ex, "assessTransformation")$table[, c("candidate", "decileSDCV")]
#' exLog <- transformValues(ex, method = "log", verbose = FALSE)
assessTransformation <- function(
    x,
    candidates = NULL,
    goal = c("foldChange", "association"),
    from = NULL,
    qcSamples = NULL,
    nBoot = 1000L,
    margin = 0.10,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = "assessTransformation",
    verbose = TRUE
) {
    goal <- match.arg(goal)
    assessStep(
        x = x, step = "transformation", candidates = candidates, from = from,
        qcSamples = qcSamples, goal = goal, nBoot = nBoot, margin = margin,
        seed = seed, BPPARAM = BPPARAM, name = name, verbose = verbose
    )
}

#' Assess missing-value imputers via dataset-calibrated threshold + MAR masking
#'
#' Benchmarks imputation candidates on study samples of `x` over `nRepeats`
#' (`100L` by default) independent masks combining physical left-tail threshold
#' censoring and uniform MAR dropout (Karpievitch et al. 2012; Lazar et al.
#' 2016; Webel et al. 2024). The threshold weight `w_MNAR` is calibrated from
#' excess missingness above the high-abundance tercile baseline, with MAR
#' weight `1 - w_MNAR`. Each candidate is scored by median per-feature log2
#' RMSE, signed log2 bias, and inter-feature correlation error.
#'
#' The masking criterion ranks imputers only when an across-feature test finds
#' no association between intensity and missingness. Censoring at
#' analyte-specific limits can pass this test. It hides observed values, which
#' lie above the detection limit, so it cannot judge how well an imputer
#' replaces values lost below that limit. It uses the same one-sided Spearman
#' test as [diagnoseMissingness()], correlating per-feature median log2 study
#' intensity with missing rate across all active non-all-NA features (requiring
#' at least 5 partially missing features; thresholds `rho <= -0.15` and
#' `p < 0.05`).
#' Whenever statistically significant detection-limit censoring is detected
#' (`w_MNAR > 0` or `significantMNAR = TRUE`), the step reports scores,
#' intervals, bias, and the estimated mechanism. Ranking is then withheld
#' (`ranked = FALSE` and `suggested()` returns `NA`). Absence of a significant
#' intensity trend does not prove MAR, because analyte-specific detection
#' limits with equal missing fractions across features can yield near-zero
#' rank correlation. A ranked comparison therefore measures recovery of
#' observed values rather than unobserved below-LOD cells and is optimistic
#' under analyte-specific detection limits; this caveat is included in
#' `$summary` and `methodsText()` whenever a dataset with missing values is
#' assessed. Whenever `valueStatus(x)` marks active study
#' cells as `"belowLOD"` or `"belowLOQ"`, ranking is also withheld
#' (`ranked = FALSE`). Then `suggested` is `NA_character_` while computed
#' scores remain in `$table`. The same withholding rule applies with fewer than
#' 20 masking repeats. That minimum applies to the whole call: at
#' `nRepeats = 20` each half of the masks has 10, and the halves are not
#' withheld on their own.
#'
#' A gap recorded above the upper limit of quantification (`"aboveLOQ"` in
#' `valueStatus(x)`) is not a gap to be filled: its value is known only to
#' exceed the limit. So it counts neither as missing nor as present in that
#' test (as in [diagnoseMissingness()]) nor in the mask-calibration shares
#' (`overallMissing`, `highTercileMissing`, `wMNAR`). It is also excluded from
#' the missing rate that chooses well-observed features whose values the masks
#' hide, so that the masks imitate the gaps that are filled. Their number
#' over the active study samples is stored as `aboveLimitCells` in
#' `diagnostics$mechanism` when there are any. Each candidate imputer reads
#' such gaps as gaps, except `"qrilc"` and `"hybrid"` with a QRILC step. Those
#' methods read each such gap as a stand-in equal to the largest value of the
#' feature among the study samples left after masking (a feature with none
#' keeps the gap). Before scoring, those above-limit cells are emptied again,
#' as `imputeMissing()` returns them, so `correlationError` never scores
#' fills of above-limit gaps. When every non-measured active study cell is
#' recorded `"aboveLOQ"` (leaving 0 fillable missing cells), the step reports
#' scores as evidence only, matching [diagnoseMissingness()]. Ranking is
#' withheld (`ranked = FALSE`, `suggested()` returns `NA`).
#'
#' The score of a method is its mean over the masks. Its interval comes from
#' resampling the masks (`nBoot` resamples, the same for every method, so
#' differences stay paired) and taking the mean over each resample. Only
#' observed values that have a log2 value are masked and scored: an observed
#' zero on a linear layer is never used as a masked truth. The margin is
#' measured against the simplest scored method that may itself be suggested
#' (lowest complexity tier, then best evidence grade), not against the
#' baseline-only `"zero"`.
#'
#' A method is named only when the selection on all masks and on each half of
#' them (masks 1 to 50 and 51 to 100 of the default 100) name the same one.
#' Each half uses its own mean scores, its own reference, and half of the
#' resamples. Otherwise the check stays ranked and `suggested()` returns `NA`
#' (see `assessStep()`). With a requested `nBoot` below 4 no halves are
#' formed and `suggested()` returns `NA`.
#'
#' @inheritParams assessStep
#' @param candidates Optional character vector of imputation method IDs or list
#'     of candidate specifications (`list(method = ..., ...)`). When `NULL`
#'     (default), evaluates every registered imputation method.
#' @param nRepeats Integer number of independent physical threshold + MAR
#'     masks (`100L` by default). With fewer than 20 the step is reported
#'     unranked.
#' @param nBoot Integer number of resamples of the masks (`10000L` by
#'     default, as for every step-level check that ranks; `assessStep()`).
#' @param name Character string naming the stored assessment result in
#'     `results(x)` (`"assessImputation"` by default).
#'
#' @return `x` (`MastroExperiment`) with `mastroAssessment` stored in
#'     `results(x, name)` and assay layers intact. The default result name is
#'     `"assessImputation"`.
#'
#' @section Run time and defaults:
#' With `candidates = NULL` (the default), `assessImputation()` scores the 16
#' active imputation methods of the 17 registered (`"bpca"`, `"halfMin"`,
#' `"hybrid"`, `"knnFeature"`, `"knnSample"`, `"mean"`, `"median"`, `"min"`,
#' `"minDet"`, `"minProb"`, `"nipals"`, `"ppca"`, `"qrilc"`, `"rf"`, `"svd"`,
#' and `"zero"`; `"none"` is always excluded, as is any method whose optional
#' package is absent) across `nRepeats = 100L` masking repeats and
#' `nBoot = 10000L` bootstrap resamples. Run time scales with the candidate
#' set, `nRepeats`, and `nBoot`: simple univariate imputers (such as
#' `"halfMin"`, `"min"`, and `"median"`) are much faster than iterative
#' multivariate methods (such as `"rf"`, `"bpca"`, and `"ppca"`). Restrict
#' `candidates` or supply a parallel `BPPARAM` backend to shorten runs
#' (keeping `nRepeats >= 20` when a ranking is needed). When `verbose = TRUE`
#' under the default serial backend (`SerialParam()`), one progress line is
#' printed as each candidate starts; parallel `BPPARAM` workers may not relay
#' messages to the console.
#'
#' @section What it needs:
#' An unimputed layer on `x` with at least 4 active study samples. This is
#' typically `"log"` after `transformValues()` so both `"either"` and `"log"`
#' imputers can be compared together. When fewer than two imputers can be
#' scored (`"none"` never is), nothing is compared: the step gives no
#' suggestion (`suggested()` returns `NA`) and says which imputer was scored
#' and why the others were not.
#'
#' @references
#' Karpievitch YV, Dabney AR, Smith RD (2012) Normalization and missing value
#' imputation for label-free LC-MS analysis. *BMC Bioinformatics*
#' 13(Suppl 16):S5. \doi{10.1186/1471-2105-13-S16-S5}
#'
#' Lazar C et al. (2016) Accounting for the multiple natures of missing values
#' in label-free quantitative proteomics data sets to compare imputation
#' strategies. *J Proteome Res* 15(4):1116-1125.
#' \doi{10.1021/acs.jproteome.5b00981}
#'
#' Webel H et al. (2024) Imputation of label-free quantitative mass
#' spectrometry-based proteomics data using self-supervised deep learning.
#' *Nat Commun* 15(1):5405. \doi{10.1038/s41467-024-48711-5}
#'
#' @family assessment
#' @seealso `imputeMissing()`, `diagnoseMissingness()`, `assessStep()`,
#'     `suggested()`, `plotAssessmentSummary()`, and
#'     `vignette("missing-values", package = "MastroLab")`.
#' @export
#' @examples
#' exLog <- transformValues(exampleData(), method = "log", verbose = FALSE)
#' ## A ranking needs `nRepeats >= 20`; fewer repeats give the scores only.
#' exLog <- assessImputation(
#'     exLog,
#'     candidates = c("halfMin", "min", "median"),
#'     nRepeats = 5L,
#'     nBoot = 40L,
#'     seed = 42L,
#'     verbose = FALSE
#' )
#' results(exLog, "assessImputation")$table[, c("candidate", "primaryScore")]
assessImputation <- function(
    x,
    candidates = NULL,
    from = NULL,
    nRepeats = 100L,
    maskFraction = 0.10,
    nBoot = 10000L,
    margin = 0.10,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = "assessImputation",
    verbose = TRUE
) {
    assessStep(
        x = x, step = "imputation", candidates = candidates, from = from,
        nRepeats = nRepeats, maskFraction = maskFraction, nBoot = nBoot,
        margin = margin, seed = seed, BPPARAM = BPPARAM, name = name,
        verbose = verbose
    )
}

#' Summarize multivariate feature-scaling trade-offs without ranking
#'
#' Evaluates feature-scaling candidates on study samples of `x`, reporting
#' PC1-PC2 variance share (%), PC1 loading Gini concentration, and pairwise
#' sample-distance concordance without ranking (van den Berg et al. 2006).
#' With `candidates = NULL` it evaluates all eight scaling methods: `"none"`,
#' `"center"`, `"pareto"`, `"auto"`, `"range"`, `"vast"`, `"level"`, and
#' `"robust"`.
#'
#' @inheritParams assessStep
#' @param candidates Optional character vector of scaling method IDs or list of
#'     candidate specifications (`list(method = ..., ...)`). When `NULL`
#'     (default), evaluates every registered scaling method.
#' @param name Character string naming the stored assessment result in
#'     `results(x)` (`"assessScaling"` by default).
#'
#' @return `x` (`MastroExperiment`) with `mastroAssessment` stored in
#'     `results(x, name)` and assay layers intact. The default result name is
#'     `"assessScaling"`.
#'
#' @section What it needs:
#' An unscaled layer on `x` with at least 3 active study samples and 2
#' non-constant features.
#'
#' @references
#' van den Berg RA et al. (2006) Centering, scaling, and transformations:
#' improving the biological information content of metabolomics data. *BMC
#' Genomics* 7(1):142. \doi{10.1186/1471-2164-7-142}
#'
#' @family assessment
#' @seealso `scaleFeatures()`, `assessStep()`, `plotAssessmentSummary()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' exLog <- transformValues(exampleData(), method = "log", verbose = FALSE)
#' exLog <- assessScaling(
#'     exLog,
#'     candidates = c("none", "center", "pareto", "auto"),
#'     verbose = FALSE
#' )
#' results(exLog, "assessScaling")$table[, c("candidate", "pc12VarPct")]
assessScaling <- function(
    x,
    candidates = NULL,
    from = NULL,
    qcSamples = NULL,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = "assessScaling",
    verbose = TRUE
) {
    assessStep(
        x = x, step = "scaling", candidates = candidates, from = from,
        qcSamples = qcSamples, seed = seed, BPPARAM = BPPARAM, name = name,
        verbose = verbose
    )
}
