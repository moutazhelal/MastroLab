#' @include assessStep.R
#' @include figureHelpers.R
NULL

## Single-feature intensity vs injection order, before and after drift
## correction, with batch boundaries, fitted QC drift curves, pooled QCs drawn
## last, and strictly held-out (leave-one-QC-out) post-correction QC RSD.

.isSingleRowIndex <- function(val, nRows) {
    if (!is.numeric(val) || length(val) != 1L) {
        return(FALSE)
    }
    is.finite(val) && isTRUE(val >= 1 & val <= nRows & val == floor(val))
}

.matchFeatureId <- function(feature, rNames) {
    if (.isSingleRowIndex(feature, length(rNames))) {
        return(rNames[as.integer(feature)])
    }
    if (.isSingleString(feature) && feature %in% rNames) {
        return(feature)
    }
    .mastroAbort(
        .cliLiteral(sprintf(
            "Requested `feature` (%s) not found in `rownames(x)`.",
            paste(as.character(feature), collapse = ", ")
        )),
        class = "mastro_error_input"
    )
}

.resolveFeatureOrderId <- function(x, feature) {
    rNames <- rownames(x)
    if (!is.null(feature)) {
        return(.matchFeatureId(feature, rNames))
    }
    actIdx <- which(.activeFeatures(x))
    if (length(actIdx) == 0L) {
        .mastroAbort(
            "No active features available for `plotFeatureOrder()`.",
            class = "mastro_error_requirement"
        )
    }
    rd <- SummarizedExperiment::rowData(x)
    if ("qcRSD" %in% colnames(rd)) {
        rsd <- as.numeric(rd$qcRSD[actIdx])
        if (any(is.finite(rsd))) {
            best <- which.max(ifelse(is.finite(rsd), rsd, -Inf))
            return(rNames[actIdx[best]])
        }
    }
    rNames[actIdx[1L]]
}

.driftEntryMatches <- function(entry, after, avail) {
    if (!identical(entry$verb, "correctDrift")) {
        return(FALSE)
    }
    outLay <- entry$output
    if (!is.null(after)) {
        return(identical(outLay, after))
    }
    !is.null(outLay) && outLay %in% avail
}

.findDriftProvenance <- function(x, after) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    prov <- if (is.list(rec)) rec$provenance else NULL
    if (length(prov) == 0L) {
        return(NULL)
    }
    avail <- SummarizedExperiment::assayNames(x)
    for (i in rev(seq_along(prov))) {
        if (.driftEntryMatches(prov[[i]], after, avail)) {
            return(prov[[i]])
        }
    }
    NULL
}

.checkLayerPresent <- function(name, avail) {
    if (is.null(name)) {
        return(invisible(NULL))
    }
    if (!.isSingleString(name)) {
        .mastroAbort(
            "Layer name must be a single non-empty character string.",
            class = "mastro_error_input"
        )
    }
    if (!name %in% avail) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Layer \"%s\" not found in `layers(x)`.", name
            )),
            class = "mastro_error_input"
        )
    }
}

.pickBeforeLayer <- function(x, before, prov, avail) {
    if (!is.null(before)) {
        return(before)
    }
    hasFrom <- !is.null(prov) && !is.null(prov$from) && prov$from %in% avail
    if (hasFrom) {
        return(prov$from)
    }
    if ("raw" %in% avail) {
        return("raw")
    }
    .resolveLayer(x, from = NULL, stepBackScaled = TRUE)$layer
}

.resolveFeatureOrderLayers <- function(x, before, after) {
    avail <- SummarizedExperiment::assayNames(x)
    .checkLayerPresent(before, avail)
    .checkLayerPresent(after, avail)
    prov <- .findDriftProvenance(x, after)
    isNone <- is.null(after) && !is.null(prov) &&
        identical(prov$method, "none")
    afterLay <- if (!is.null(after)) {
        after
    } else if (isNone) {
        NULL
    } else if (!is.null(prov) && prov$output %in% avail) {
        prov$output
    } else if ("driftCorrected" %in% avail && is.null(before)) {
        "driftCorrected"
    }
    beforeLay <- .pickBeforeLayer(x, before, prov, avail)
    if (identical(beforeLay, afterLay)) {
        afterLay <- NULL
    }
    list(before = beforeLay, after = afterLay, prov = prov)
}

.logScaleYLabel <- function(x, layName) {
    full <- .fullLayerTable(x)
    idx <- match(layName, full$name)
    base <- if (!is.na(idx) && "logBase" %in% colnames(full)) {
        as.numeric(full$logBase[idx])
    } else {
        NA_real_
    }
    if (!is.finite(base)) {
        return("Abundance (log scale)")
    }
    if (abs(base - 2) < 1e-9) {
        return("log2 intensity")
    }
    if (abs(base - 10) < 1e-9) {
        return("log10 intensity")
    }
    if (abs(base - exp(1)) < 1e-9) {
        return("ln intensity")
    }
    sprintf("log%s intensity", format(base, digits = 6L))
}

.featureLayerPlotVals <- function(x, layName, featId, actIdx) {
    rawV <- as.numeric(SummarizedExperiment::assay(x, layName)[featId, actIdx])
    layScale <- .resolveLayer(x, from = layName)$scale
    if (identical(layScale, "linear")) {
        logV <- rep(NA_real_, length(rawV))
        pos <- is.finite(rawV) & rawV > 0
        logV[pos] <- log2(rawV[pos])
        return(list(plotVal = logV, linVal = rawV, yLab = "log2 intensity"))
    }
    scaleSpec <- .layerScaleSpec(x, layName)
    linV <- if (!is.null(scaleSpec$toLinear)) {
        mat1 <- matrix(
            rawV, nrow = 1L, dimnames = list(featId, colnames(x)[actIdx])
        )
        as.numeric(.toLinearMatrix(mat1, scaleSpec))
    } else {
        rep(NA_real_, length(rawV))
    }
    yLab <- if (identical(layScale, "log")) {
        .logScaleYLabel(x, layName)
    } else {
        sprintf("Abundance (%s scale)", layScale)
    }
    list(plotVal = rawV, linVal = linV, yLab = yLab)
}

.singleFeatureRSD <- function(linVals) {
    v <- linVals[is.finite(linVals) & linVals > 0]
    if (length(v) < 3L) {
        return(NA_real_)
    }
    mu <- mean(v)
    if (!is.finite(mu) || mu <= 0) {
        return(NA_real_)
    }
    100 * stats::sd(v) / mu
}

.driftProvArgs <- function(prov) {
    params <- if (is.list(prov$parameters)) prov$parameters else list()
    drop <- c("method", "from", "name", "verbose", "x", "qcSamples")
    params[setdiff(names(params), drop)]
}

.runSingleFeatureHoldout <- function(
    x, spec, cand, beforeLay, actFeat, actSamp, qcPos, evalQCs, sampleCtx,
    layRow, scaleSpec, seed = NULL
) {
    withr::local_preserve_seed()
    hasSeed <- !is.null(seed) && is.numeric(seed) && length(seed) == 1L &&
        is.finite(seed)
    if (hasSeed) {
        withr::local_seed(as.integer(seed))
    }
    wInfo <- .resolveCandidateWorker(spec, layRow$scale, scaleSpec)
    ho <- tryCatch(
        .evalQuietly({
            fullRes <- .runCandidateOnActive(
                x, spec, wInfo$worker, beforeLay, actFeat, actSamp,
                qcPos, cand$args, sampleCtx
            )
            .computeHoldoutQCMatrix(
                cand, x, wInfo, layRow, actFeat, actSamp,
                qcPos, evalQCs, sampleCtx, fullRes$values
            )
        })$value,
        error = function(e) NULL
    )
    if (is.null(ho) || is.null(ho$values) || length(ho$unadjusted) > 0L) {
        return(list(rsd = NA_real_, evalQCs = evalQCs, note = "unavailable"))
    }
    linHo <- as.numeric(.toLinearMatrix(ho$values, wInfo$outScale))
    list(rsd = .singleFeatureRSD(linHo), evalQCs = evalQCs, note = NULL)
}

.isCrossFeatureDrift <- function(method) {
    method %in% c("tiger", "clusterDrift", "qcRFSC")
}

.resolveHoldoutSpec <- function(prov) {
    if (is.null(prov) || identical(prov$method, "none")) {
        return(list(skip = TRUE, note = NULL))
    }
    if (.isCrossFeatureDrift(prov$method)) {
        return(list(skip = TRUE, note = "requires all features"))
    }
    spec <- tryCatch(.method("drift", prov$method), error = function(e) NULL)
    if (is.null(spec)) {
        return(list(skip = TRUE, note = "unregistered"))
    }
    candArgs <- .driftProvArgs(prov)
    refusal <- .heldOutRefusal("drift", spec, candArgs)
    if (!is.na(refusal)) {
        return(list(skip = TRUE, note = refusal))
    }
    list(skip = FALSE, spec = spec, candArgs = candArgs)
}

.featureHeldOutRSD <- function(
    x, featId, beforeLay, prov, batchCol, groupCol
) {
    empty <- function(note) {
        list(rsd = NA_real_, evalQCs = integer(), note = note)
    }
    info <- .resolveHoldoutSpec(prov)
    if (isTRUE(info$skip)) {
        return(empty(info$note))
    }
    actSamp <- .activeSamples(x)
    qcSamples <- if (is.list(prov$parameters)) prov$parameters$qcSamples
    qcPos <- which(
        .selectSampleMask(x, "qc", qcSamples = qcSamples)[which(actSamp)]
    )
    if (length(qcPos) < 3L) {
        return(empty("fewer than 3 QCs"))
    }
    sampleCtx <- .buildSampleContext(
        x, actSamp, batchCol, groupCol, qcSamples = qcSamples
    )
    sampleCtx$groupColName <- groupCol
    sampleCtx$batchColName <- batchCol
    recTbl <- S4Vectors::metadata(x)$mastroRecord$layers
    layRow <- .pickTargetLayerRow(x, recTbl, beforeLay, FALSE)
    scaleSpec <- .layerScaleSpec(x, beforeLay)
    attr(layRow, "scaleSpec") <- scaleSpec
    cand <- list(candId = prov$method, spec = info$spec, args = info$candArgs)
    evalQCs <- .planHoldoutQCs(
        "drift", list(cand), x, layRow, qcPos, qcSamples, sampleCtx
    )$evalQCs
    if (length(evalQCs) < 3L) {
        return(empty("too few QCs per batch"))
    }
    .runSingleFeatureHoldout(
        x, info$spec, cand, beforeLay, rownames(x) == featId, actSamp,
        qcPos, evalQCs, sampleCtx, layRow, scaleSpec, seed = prov$seed
    )
}

## Settings of the LOESS curve to draw: those recorded with a LOESS
## correction (a record without `maxNoiseGain` is of a fit made without that
## limit), and the defaults of `correctDrift()` otherwise.
.curveLoessSettings <- function(prov) {
    settings <- list(span = 0.75, degree = 2L, maxNoiseGain = 1)
    if (!identical(prov$method, "loess")) {
        return(settings)
    }
    settings$maxNoiseGain <- Inf
    learned <- prov$learned
    if (length(learned) > 0L && is.list(learned[[1L]])) {
        learned <- learned[[1L]]
    }
    recorded <- c(prov$parameters, learned)
    for (nm in names(settings)) {
        if (!is.null(recorded[[nm]])) {
            settings[[nm]] <- recorded[[nm]]
        }
    }
    settings
}

.batchCurveRows <- function(sub, injectionOrder, value) {
    data.frame(
        injectionOrder = injectionOrder, value = value,
        batch = sub$batch[1L], panel = sub$panel[1L],
        stringsAsFactors = FALSE
    )
}

.linearBatchCurve <- function(sub) {
    if (length(unique(sub$injectionOrder)) < 3L) {
        return(NULL)
    }
    gridX <- seq(
        min(sub$injectionOrder), max(sub$injectionOrder), length.out = 40L
    )
    origin <- mean(sub$injectionOrder)
    fit <- stats::lm(
        value ~ position,
        data = data.frame(
            value = sub$value, position = sub$injectionOrder - origin
        )
    )
    .batchCurveRows(sub, gridX, as.numeric(stats::predict(
        fit, newdata = data.frame(position = gridX - origin)
    )))
}

## LOESS curve of one batch at its injections, from the routine
## `correctDrift()` fits with: same QCs, positions, degree, span and limit on
## the noise gain. `NULL` where that routine removes no trend.
.loessBatchCurve <- function(sub, injections, settings) {
    at <- sort(unique(injections))
    fit <- .fitSingleLoessRow(
        sub$value, sub$injectionOrder, at, settings$span,
        as.integer(settings$degree), maxNoiseGain = settings$maxNoiseGain
    )
    if (is.na(fit$degree)) {
        return(NULL)
    }
    .batchCurveRows(sub, at, fit$dev + stats::median(sub$value))
}

.resolveCurveFitSubset <- function(x, dfBefore, method, params, fitQcIds) {
    isNone <- identical(method, "none")
    fitOn <- if (!isNone && is.list(params)) params$fitOn else NULL
    if (!is.null(fitOn) && !identical(fitOn, "pooledQC")) {
        actIds <- colnames(x)[which(.activeSamples(x))]
        relIdx <- tryCatch(
            .resolveFitOn(x, fitOn = fitOn, qcSamples = params$qcSamples),
            error = function(e) integer()
        )
        lbl <- if (identical(fitOn, "study")) {
            "study samples"
        } else if (identical(fitOn, "all")) {
            "all active samples"
        } else {
            "selected samples"
        }
        return(list(mask = dfBefore$sampleId %in% actIds[relIdx], label = lbl))
    }
    if (!isNone && !is.null(fitQcIds)) {
        return(list(
            mask = dfBefore$sampleId %in% fitQcIds, label = "substitute QCs"
        ))
    }
    list(mask = dfBefore$sampleType == "pooledQC", label = "pooled QCs")
}

## The samples a recorded correction was made with (some may have been
## excluded since), or the active samples when no correction is recorded.
.curveSamples <- function(x, prov) {
    used <- if (.isSingleString(prov$output)) {
        S4Vectors::metadata(x)$mastroRecord$processedSets[[prov$output]]
    }
    idx <- match(used$samples, colnames(x))
    idx <- idx[!is.na(idx)]
    if (length(idx) > 0L) idx else which(.activeSamples(x))
}

## The feature's values in the pre-correction layer for those samples, with
## the batches the correction used.
.curveTable <- function(x, featId, lay, batch, panel) {
    cd <- SummarizedExperiment::colData(x)
    idx <- .curveSamples(x, lay$prov)
    ord <- .featureRunPositions(x, lay$prov, batch)$at[idx]
    batch <- .curveBatchColumn(lay$prov, batch)
    idx <- idx[is.finite(ord)]
    data.frame(
        sampleId = colnames(x)[idx], injectionOrder = ord[is.finite(ord)],
        batch = .featureOrderBatches(cd, batch, idx),
        sampleType = .sampleRoles(x)[idx],
        panel = rep(panel, length(idx)),
        value = .featureLayerPlotVals(x, lay$before, featId, idx)$plotVal,
        stringsAsFactors = FALSE
    )
}

.fitBatchDriftCurve <- function(x, featId, lay, batch, panel) {
    empty <- data.frame(
        injectionOrder = numeric(), value = numeric(),
        batch = character(), panel = factor()
    )
    df <- .curveTable(x, featId, lay, batch, panel)
    method <- .orDefault(lay$prov$method, "loess")
    fitInfo <- .resolveCurveFitSubset(
        x, df, method, lay$prov$parameters,
        .featureOrderFitQcIds(lay$prov, df$sampleId)
    )
    isFit <- fitInfo$mask & is.finite(df$value)
    settings <- .curveLoessSettings(lay$prov)
    rows <- lapply(unique(df$batch[isFit]), function(b) {
        inBatch <- df$batch == b
        sub <- df[isFit & inBatch, , drop = FALSE]
        if (identical(method, "linear")) {
            .linearBatchCurve(sub)
        } else {
            .loessBatchCurve(sub, df$injectionOrder[inBatch], settings)
        }
    })
    rows <- Filter(Negate(is.null), rows)
    list(
        df = if (length(rows) == 0L) empty else do.call(rbind, rows),
        label = fitInfo$label, method = method
    )
}

## Whether one number of the run order stands for samples of several batches.
.sharesNumbers <- function(ord, batch) {
    anyDuplicated(unique(data.frame(ord = ord, batch = batch))$ord) > 0L
}

## The batches in the order of the run, by their first injection. If the run
## order starts again in every batch, the numbers do not tell which batch was
## measured first, and the batches stay as they come in the table: that is so
## when one starts before the middle of the batch that would precede it.
.batchesAlongRun <- function(ord, batch) {
    found <- unique(batch)
    batch <- match(batch, found)
    inRun <- unique(batch[order(ord)])
    if (.sharesNumbers(ord, batch)) {
        first <- vapply(inRun, function(b) min(ord[batch == b]), numeric(1))
        middle <- vapply(
            inRun, function(b) stats::median(ord[batch == b]), numeric(1)
        )
        if (any(first[-1L] < middle[-length(middle)])) {
            inRun <- seq_along(found)
        }
    }
    found[inRun]
}

## The place of every sample along the run in a figure, with the title of the
## axis. If batches share numbers, as when the run order starts again in every
## batch, they are placed one after the other. `shown` (a mask or indices)
## names the samples that decide.
.runPositions <- function(ord, batch, shown = TRUE) {
    ord <- as.numeric(ord)
    counts <- rep(FALSE, length(ord))
    counts[shown] <- TRUE
    counts <- counts & is.finite(ord)
    batch <- match(batch, unique(batch))
    if (!.sharesNumbers(ord[counts], batch[counts])) {
        return(list(at = ord, label = "Injection order"))
    }
    inRun <- .batchesAlongRun(ord[counts], batch[counts])
    ends <- vapply(
        inRun, function(b) range(ord[counts & batch == b]), numeric(2)
    )
    before <- cumsum(c(0, ends[2L, ] - ends[1L, ] + 1))[seq_along(inRun)]
    own <- match(batch, inRun)
    list(
        at = ord - ends[1L, own] + 1 + before[own],
        label = "Injection order (batches one after the other)"
    )
}

## The same for the sample table of an object; `batchCol` may be absent.
.runPositionsOf <- function(cd, batchCol, shown) {
    .runPositions(
        cd$injectionOrder,
        .featureOrderBatches(cd, batchCol, seq_len(nrow(cd))), shown
    )
}

## The places in a figure of a feature: of the active samples and of those the
## correction was made with, whose batches count.
.featureRunPositions <- function(x, prov, batch) {
    .runPositionsOf(
        SummarizedExperiment::colData(x), .curveBatchColumn(prov, batch),
        union(which(.activeSamples(x)), .curveSamples(x, prov))
    )
}

## The batches of a correction, or those of the figure if there is none.
.curveBatchColumn <- function(prov, batch) {
    if (is.null(prov)) batch else .orDefault(prov$parameters$batch, "batch")
}

.batchBoundaries <- function(ord, batchVec) {
    ub <- unique(batchVec[!is.na(batchVec)])
    if (length(ub) < 2L) {
        return(numeric())
    }
    mins <- vapply(ub, function(b) min(ord[batchVec == b], na.rm = TRUE), 0)
    maxs <- vapply(ub, function(b) max(ord[batchVec == b], na.rm = TRUE), 0)
    o <- order(mins)
    mins <- mins[o]
    maxs <- maxs[o]
    0.5 * (maxs[-length(maxs)] + mins[-1L])
}

.featureOrderImputedMask <- function(x, featId, df) {
    if (nrow(df) == 0L) {
        return(logical())
    }
    vs <- .valueStatusOf(x)
    rIdx <- match(featId, rownames(vs))
    if (is.na(rIdx)) {
        return(rep(FALSE, nrow(df)))
    }
    cIdx <- match(df$sampleId, colnames(vs))
    valid <- !is.na(cIdx) & is.finite(df$value)
    out <- rep(FALSE, nrow(df))
    if (any(valid)) {
        st <- vs[cbind(rep(rIdx, sum(valid)), cIdx[valid])]
        out[valid] <- !is.na(st) & st != "measured"
    }
    out
}

## `groups`: the levels of the grouping column in the order every plot
## colors them (.groupLevels()), of which the study samples' are taken.
.featureOrderAppearance <- function(
    df, fo, hasImputed = FALSE, groups = .groupLevels(df$group)
) {
    isStudy <- df$sampleType == "study"
    gVals <- as.character(df$group)
    gLvls <- intersect(groups, gVals[isStudy])
    cls <- ifelse(isStudy & !is.na(gVals), gVals, df$sampleType)
    rLvls <- .roleOrder(setdiff(unique(cls), gLvls))
    gCols <- if (length(gLvls) > 0L) {
        .groupColors(gLvls, fo$spec$palette, fo$opts$colors)
    } else {
        character()
    }
    rApp <- .roleClassAppearance(rLvls, fo$spec$palette, length(gLvls) > 0L)
    rCols <- stats::setNames(rApp$fill, rApp$class)
    grpShapes <- rep(c(21L, 22L, 23L, 25L), length.out = length(gLvls))
    allShapes <- c(
        stats::setNames(grpShapes, gLvls),
        stats::setNames(rApp$shape, rApp$class)
    )
    fills <- c(gCols, rCols)
    lvls <- c(gLvls, rLvls)
    if (isTRUE(hasImputed)) {
        fills <- c(fills, Imputed = .reservedColors[["ink"]])
        allShapes <- c(allShapes, Imputed = 4L)
        lvls <- c(lvls, "Imputed")
    }
    list(
        classVec = cls,
        fills = fills,
        shapes = allShapes,
        levels = lvls
    )
}

.featureOrderPointLayers <- function(
    fo, keep, impMask = NULL, fillCols = NULL
) {
    mkClass <- function(d) {
        isSt <- d$sampleType == "study" & !is.na(d$group)
        ifelse(isSt, as.character(d$group), as.character(d$sampleType))
    }
    hasImp <- !is.null(impMask) && any(impMask)
    pickRole <- function(mode) {
        function(d) {
            impFlag <- if (hasImp) impMask else rep(FALSE, nrow(d))
            d$.imp <- impFlag
            d <- keep(d)
            d <- d[is.finite(d$value), , drop = FALSE]
            isQc <- d$sampleType == "pooledQC"
            isBlk <- d$sampleType %in% c("processBlank", "solventBlank")
            if (identical(mode, "imputed")) {
                d[d$.imp, , drop = FALSE]
            } else if (identical(mode, "blank")) {
                d[isBlk & !d$.imp, , drop = FALSE]
            } else if (identical(mode, "other")) {
                d[!isQc & !isBlk & !d$.imp, , drop = FALSE]
            } else {
                d[isQc & !d$.imp, , drop = FALSE]
            }
        }
    }
    map <- ggplot2::aes(fill = mkClass(.data), shape = mkClass(.data))
    impLayer <- if (hasImp) {
        impAlpha <- fo$opts$pointAlpha %||% 0.9
        impColFn <- function(d) {
            sub <- pickRole("imputed")(d)
            if (nrow(sub) == 0L) {
                return(sub)
            }
            sub$.impLbl <- "Imputed"
            sub
        }
        ggplot2::geom_point(
            data = impColFn,
            mapping = ggplot2::aes(
                x = .data$injectionOrder, y = .data$value,
                shape = .data$.impLbl, fill = .data$.impLbl
            ),
            colour = .reservedColors[["ink"]],
            size = fo$sizes$point * 0.9,
            alpha = impAlpha,
            stroke = max(fo$sizes$line * 1.4, 0.35),
            inherit.aes = FALSE
        )
    }
    layers <- list(
        .geomPoints(
            fo, map, data = pickRole("blank"), shape = NULL,
            sizeScale = 0.85, quiet = "processBlank"
        ),
        .geomPoints(
            fo, map, data = pickRole("other"), shape = NULL,
            sizeScale = 0.85, alpha = fo$opts$pointAlpha %||% 0.8
        )
    )
    if (!is.null(impLayer)) {
        layers <- c(layers, list(impLayer))
    }
    c(layers, list(
        .geomPoints(
            fo, map, data = pickRole("qc"), shape = NULL,
            sizeScale = 1.25, alpha = fo$opts$pointAlpha %||% 1
        )
    ))
}

.featureOrderFitQcIds <- function(prov, sampleIds) {
    if (is.null(prov) || identical(prov$method, "none") ||
            !is.list(prov$parameters)) {
        return(NULL)
    }
    qcSamples <- prov$parameters$qcSamples
    if (is.null(qcSamples)) {
        return(NULL)
    }
    intersect(as.character(qcSamples), sampleIds)
}

.beforeQcMask <- function(hoRes, fitQcIds, sampIds, roles) {
    if (is.finite(hoRes$rsd) && length(hoRes$evalQCs) >= 3L) {
        return(hoRes$evalQCs)
    }
    if (!is.null(fitQcIds)) {
        return(sampIds %in% fitQcIds)
    }
    roles == "pooledQC"
}

.featureOrderBatches <- function(cd, batch, idx) {
    if (.isSingleString(batch) && batch %in% colnames(cd)) {
        as.character(cd[[batch]][idx])
    } else {
        rep("1", length(idx))
    }
}

.featureOrderTable <- function(x, featId, lay, batch, group) {
    cd <- SummarizedExperiment::colData(x)
    actIdx <- which(.activeSamples(x))
    run <- .featureRunPositions(x, lay$prov, batch)
    ord <- run$at[actIdx]
    keepOrd <- is.finite(ord)
    actIdx <- actIdx[keepOrd]
    ord <- ord[keepOrd]
    if (length(actIdx) == 0L) {
        .mastroAbort(
            "No active samples with finite `injectionOrder` found.",
            class = "mastro_error_requirement"
        )
    }
    sampIds <- colnames(x)[actIdx]
    batchVec <- .featureOrderBatches(cd, batch, actIdx)
    grpVec <- if (.isSingleString(group) && group %in% colnames(cd)) {
        as.character(cd[[group]][actIdx])
    } else {
        rep(NA_character_, length(actIdx))
    }
    grpLvls <- if (.isSingleString(group)) .groupLevels(cd[[group]])
    roles <- .sampleRoles(x)[actIdx]
    befVals <- .featureLayerPlotVals(x, lay$before, featId, actIdx)
    fitQcIds <- .featureOrderFitQcIds(lay$prov, sampIds)
    hoRes <- if (!is.null(lay$after)) {
        .featureHeldOutRSD(x, featId, lay$before, lay$prov, batch, group)
    } else {
        list(rsd = NA_real_, evalQCs = integer(), note = NULL)
    }
    befQcMask <- .beforeQcMask(hoRes, fitQcIds, sampIds, roles)
    rsdBefore <- .singleFeatureRSD(befVals$linVal[befQcMask])
    befLbl <- if (is.finite(rsdBefore)) {
        sprintf("Before correction: QC RSD %.1f%%", rsdBefore)
    } else {
        "Before correction"
    }
    baseDf <- data.frame(
        sampleId = sampIds, injectionOrder = ord,
        batch = batchVec, group = grpVec, sampleType = roles,
        panel = befLbl, value = befVals$plotVal, stringsAsFactors = FALSE
    )
    df <- baseDf
    panelLvls <- befLbl
    if (!is.null(lay$after)) {
        aftVals <- .featureLayerPlotVals(x, lay$after, featId, actIdx)
        aftLbl <- if (is.finite(hoRes$rsd)) {
            sprintf(
                "After correction: QC RSD %.1f%% (each QC left out in turn)",
                hoRes$rsd
            )
        } else {
            "After correction (held-out QC RSD unavailable)"
        }
        aftDf <- baseDf
        aftDf$panel <- aftLbl
        aftDf$value <- aftVals$plotVal
        df <- rbind(baseDf, aftDf)
        panelLvls <- c(befLbl, aftLbl)
    }
    df$panel <- factor(df$panel, levels = panelLvls)
    list(
        df = df, befLbl = befLbl, panelLvls = panelLvls,
        xLab = run$label, yLab = befVals$yLab, ord = ord, batchVec = batchVec,
        groupLvls = grpLvls,
        fitQcIds = fitQcIds
    )
}

.featureOrderSubtitle <- function(
    nBatches, hasCurve, curveMethod, fitLabel = "pooled QCs", nImp = 0L
) {
    curveTxt <- if (!hasCurve) {
        NULL
    } else if (identical(curveMethod, "linear")) {
        sprintf("Black line: linear fit fitted to %s of each batch", fitLabel)
    } else if (curveMethod %in% c("loess", "none")) {
        sprintf("Black line: LOESS fitted to %s of each batch", fitLabel)
    } else {
        sprintf(
            "Black line: LOESS trend on %s of each batch (correction: %s)",
            fitLabel, curveMethod
        )
    }
    subParts <- c(
        if (nBatches >= 2L) sprintf("%d batches (dashed lines)", nBatches),
        curveTxt,
        if (nImp > 0L) sprintf("%d imputed value(s) marked x", nImp)
    )
    if (length(subParts) > 0L) paste(subParts, collapse = " | ") else NULL
}

#' Single-feature intensity along injection order before and after correction
#'
#' Draws one metabolite's intensity along `colData(x)$injectionOrder` with
#' vertical dashed batch boundaries, study groups distinguished by color and
#' shape, pooled QCs drawn last as solid dark triangles, and a per-batch drift
#' curve in the pre-correction panel. After `correctDrift(method = "loess")`
#' or `"linear"` this is the curve the correction removed: LOESS is drawn at
#' the injections, with the degree, span and noise-gain limit the correction
#' used. Otherwise it is a LOESS reference trend with the default settings of
#' `correctDrift()`. When a drift-corrected layer is
#' present (or named via `after`), the corrected panel is shown beside it (two
#' columns at widths above 115 mm; stacked vertically at single-column width)
#' on a shared y-axis.
#'
#' To avoid optimistic bias from in-sample fitting, the post-correction QC RSD
#' printed in the After panel header is computed strictly from leave-one-QC-out
#' (held-out) drift predictions on that feature, never from the QCs to which
#' the drift curve was fitted. When `correctDrift()` was run with substitute
#' QCs via `qcSamples`, those recorded substitute QCs are honored automatically
#' for both the fitted drift curve and the held-out QC RSD. When the run order
#' starts again in every batch, the batches are placed one after the other.
#' Values recorded as
#' non-measured in `valueStatus(x)` that have been filled by imputation are
#' marked as `x` and noted in the subtitle and legend, matching `plotFeature()`.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param feature Optional feature ID (character scalar) or integer row index
#'     (`NULL` picks the active feature with the largest stored `qcRSD`, or the
#'     first active feature when `qcMetrics()` has not been run).
#' @param before Optional layer name for the pre-correction panel (`NULL` uses
#'     the recorded input layer of `correctDrift()`, or `"raw"`).
#' @param after Optional layer name for the post-correction panel (`NULL` uses
#'     the latest `correctDrift()` output layer if present, otherwise draws a
#'     single pre-correction panel).
#' @param batch Name of the batch column in `colData(x)` (`"batch"` by default;
#'     ignored when absent or single-batch).
#' @param group Name of the study-group column in `colData(x)` (`"group"` by
#'     default; ignored when absent).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per sample
#'     and panel with `sampleId`, `injectionOrder` (the place along the run),
#'     `batch`, `group`, `sampleType`, `panel`, and `value`.
#'
#' @section What it needs:
#' - A `MastroExperiment` with `colData(x)$injectionOrder`. For a before/after
#'   comparison with held-out QC RSD, run `correctDrift()` first.
#'
#' @family qc
#' @seealso `plotRunOrder()`, `correctDrift()`, `assessDrift()`,
#'     `figureOptions`, and `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- suppressWarnings(correctDrift(
#'     exampleData(), method = "loess", span = 0.75, verbose = FALSE
#' ))
#' plotFeatureOrder(ex, feature = rownames(ex)[1L])
plotFeatureOrder <- function(
    x, feature = NULL, before = NULL, after = NULL,
    batch = "batch", group = "group",
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    samples = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    cd <- SummarizedExperiment::colData(x)
    if (!"injectionOrder" %in% colnames(cd)) {
        .mastroAbort(
            c(
                "`plotFeatureOrder()` requires `colData(x)$injectionOrder`.",
                "i" = "Add injection order metadata before plotting."
            ),
            class = "mastro_error_requirement"
        )
    }
    featId <- .resolveFeatureOrderId(x, feature)
    lay <- .resolveFeatureOrderLayers(x, before, after)
    tbl <- .featureOrderTable(x, featId, lay, batch, group)
    showRoles <- if (is.null(samples)) {
        fitRoles <- if (!is.null(tbl$fitQcIds)) {
            unique(tbl$df$sampleType[tbl$df$sampleId %in% tbl$fitQcIds])
        } else {
            character()
        }
        pref <- intersect(
            unique(c("study", "pooledQC", fitRoles)),
            unique(tbl$df$sampleType)
        )
        if (length(pref) > 0L) pref else NULL
    } else {
        samples
    }
    keep <- .samplesKeep(tbl$df$sampleType, showRoles)
    impMask <- .featureOrderImputedMask(x, featId, tbl$df)
    shownImp <- impMask & .samplesShown(tbl$df$sampleType, showRoles)
    nImpShown <- length(unique(tbl$df$sampleId[shownImp]))
    hasImp <- any(shownImp)
    app <- .featureOrderAppearance(
        keep(tbl$df), fo, hasImputed = hasImp, groups = tbl$groupLvls
    )
    curveRes <- .fitBatchDriftCurve(
        x, featId, lay, batch,
        panel = factor(tbl$befLbl, levels = tbl$panelLvls)
    )
    curveDf <- curveRes$df
    bounds <- .batchBoundaries(tbl$ord, tbl$batchVec)
    nBatches <- length(unique(tbl$batchVec[!is.na(tbl$batchVec)]))
    subTxt <- .featureOrderSubtitle(
        nBatches, nrow(curveDf) > 0L, curveRes$method,
        fitLabel = curveRes$label, nImp = nImpShown
    )
    ncolLay <- if (length(tbl$panelLvls) > 1L && fo$spec$width > 115) 2L else 1L
    rel <- fo$opts$relabel
    p <- ggplot2::ggplot(
        tbl$df, ggplot2::aes(x = .data$injectionOrder, y = .data$value)
    )
    if (length(bounds) > 0L) {
        p <- p + .referenceLines(fo, v = bounds)
    }
    p <- p +
        .featureOrderPointLayers(
            fo, keep, impMask = if (hasImp) impMask else NULL,
            fillCols = app$fills
        ) +
        .scaleGroupColors(
            app$fills, aesthetics = "fill", name = NULL,
            breaks = app$levels, labels = .labelFn(rel)
        ) +
        ggplot2::scale_shape_manual(
            values = app$shapes, name = NULL,
            breaks = app$levels, labels = .labelFn(rel)
        )
    if (nrow(curveDf) > 0L) {
        p <- p + ggplot2::geom_line(
            data = curveDf,
            ggplot2::aes(
                x = .data$injectionOrder, y = .data$value, group = .data$batch
            ),
            colour = .reservedColors[["ink"]], linewidth = fo$sizes$line,
            inherit.aes = FALSE
        )
    }
    p <- p +
        ggplot2::facet_wrap(~panel, ncol = ncolLay) +
        ggplot2::labs(
            title = sprintf("Feature %s over the run", featId),
            subtitle = subTxt, x = tbl$xLab, y = tbl$yLab
        )
    .finishFigure(
        p, fo, "qc",
        defaults = list(legend = .singleClassLegend(app$levels))
    )
}
