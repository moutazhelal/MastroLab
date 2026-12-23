#' @include resolveLayer.R
NULL

## Pre-flight checks of dataset requirements and method assumptions.

.measuredFactorColumns <- c(
    "osmolality", "specificGravity", "creatinine", "hemoglobin",
    "dnaContent", "proteinContent", "cellCount", "sampleWeight",
    "totalLipid"
)

## The least pooled QCs a method needs (registry field `minPooledQC`,
## defaulting to 3 when an entry does not set it): in total for the
## `pooledQC` need, in every batch for `pooledQCPerBatch` (minimum counts
## are checked as part of the need).
.minPooledQC <- function(spec) {
    if (is.null(spec$minPooledQC)) 3L else as.integer(spec$minPooledQC)
}

.reqPooledQC <- function(x, spec, qcSamples) {
    nQC <- sum(.selectSampleMask(x, "qc", qcSamples = qcSamples))
    nMin <- .minPooledQC(spec)
    if (nQC < nMin) {
        return(paste(
            "needs at least", nMin, "pooled QC samples (found", nQC, ");",
            "set colData(x)$sampleType = 'pooledQC' or pass `qcSamples`."
        ))
    }
    NULL
}

## The batch of every active sample: the column the user named, the
## default `batch` column when present, otherwise one batch.
.activeBatches <- function(x, batchCol = "batch") {
    cd <- SummarizedExperiment::colData(x)
    actSamp <- .activeSamples(x)
    .checkNamedColumn(cd, batchCol, "batch", "batch")
    if (!is.null(batchCol) && batchCol %in% colnames(cd)) {
        as.character(cd[[batchCol]][actSamp])
    } else {
        rep("1", sum(actSamp))
    }
}

## Distinct non-empty batch labels among active samples.
.distinctActiveBatches <- function(x, batchCol = "batch") {
    vals <- .activeBatches(x, batchCol)
    vals <- vals[!is.na(vals) & nzchar(trimws(vals))]
    unique(vals)
}

.reqPooledQCPerBatch <- function(x, spec, qcSamples, batchCol = "batch") {
    actSamp <- .activeSamples(x)
    qcMask <- .selectSampleMask(x, "qc", qcSamples = qcSamples)
    batches <- .activeBatches(x, batchCol)
    counts <- tapply(qcMask[actSamp], batches, sum)
    nMin <- .minPooledQC(spec)
    low <- names(counts)[counts < nMin]
    if (length(low) > 0L) {
        allowStudy <- identical(spec$step, "drift") &&
            .driftAllowsStudyFit(spec$id)
        suffix <- if (allowStudy) {
            " (or pass fitOn = 'study' for randomized QC-free runs)"
        } else {
            ""
        }
        return(sprintf(
            "needs >= %d pooled QCs per batch; batch(es) %s have fewer%s.",
            nMin, .formatExamples(low), suffix
        ))
    }
    NULL
}

.reqDilutionSeries <- function(x, spec, qcSamples) {
    if (sum(.selectSampleMask(x, "dilutionQC")) < 3L) {
        return("needs >= 3 dilutionQC samples in colData(x)$sampleType.")
    }
    NULL
}

.reqBlanks <- function(x, spec, qcSamples) {
    if (sum(.selectSampleMask(x, "blank")) < 1L) {
        return(paste(
            "needs blank samples ('processBlank' or 'solventBlank')",
            "in colData(x)$sampleType."
        ))
    }
    NULL
}

.digitsBeforePoint <- function(vals) nchar(sprintf("%.0f", floor(vals)))

## The dates with which all numbers of a run order start, or NULL: year (four
## digits or two, as `form` says), month and day, with anything after them.
.leadingDates <- function(vals, form) {
    size <- if (identical(form, "%Y%m%d")) 8L else 6L
    day <- substr(sprintf("%.0f", floor(vals)), 1L, size)
    date <- as.Date(day, form)
    isDate <- .digitsBeforePoint(vals) >= size & !is.na(date) &
        date >= as.Date("1990-01-01") & date <= as.Date("2090-12-31")
    if (all(isDate)) day
}

## Whether the run order of one batch starts with dates and does not say how
## far apart two injections are. The numbers jump where the date changes. Two
## comparisons let running numbers pass that only look like dates (20250128,
## 20250129, ...): most steps lie within a date, and they are much smaller.
## Numbers of different lengths, from a counter without leading zeros, do not
## even keep the order of the run.
.numbersHoldDates <- function(vals) {
    vals <- sort(vals)
    step <- diff(vals)
    any(vapply(c("%Y%m%d", "%y%m%d"), function(form) {
        day <- .leadingDates(vals, form)
        if (is.null(day)) {
            return(FALSE)
        }
        changes <- day[-1L] != day[-length(day)]
        jumps <- any(changes) && mean(changes) < 0.5 &&
            stats::median(step[changes]) > 10 * stats::median(step[!changes])
        jumps || length(unique(.digitsBeforePoint(vals))) > 1L
    }, logical(1)))
}

## The run order of the first batch in which it holds dates, or NULL.
.datedRunOrder <- function(x, batchCol = "batch") {
    vals <- SummarizedExperiment::colData(x)$injectionOrder
    vals <- vals[.activeSamples(x)]
    if (!is.numeric(vals) || length(vals) == 0L || any(!is.finite(vals))) {
        return(NULL)
    }
    batches <- .activeBatches(x, batchCol)
    dated <- Filter(
        .numbersHoldDates, split(vals, factor(batches, unique(batches)))
    )
    if (length(dated) > 0L) dated[[1L]]
}

.orderHoldsDates <- function(x, batchCol = "batch") {
    !is.null(.datedRunOrder(x, batchCol))
}

.reqInjectionOrder <- function(x, spec, qcSamples, batchCol = "batch") {
    vals <- SummarizedExperiment::colData(x)$injectionOrder
    if (is.null(vals)) {
        return("needs `injectionOrder` in colData(x).")
    }
    dated <- .datedRunOrder(x, batchCol)
    if (!is.null(dated)) {
        return(sprintf(
            paste(
                "needs positions in the run (1, 2, 3, ...), but",
                "`injectionOrder` holds dates (for example %.0f)."
            ),
            dated[1L]
        ))
    }
    NULL
}

.reqBatch <- function(x, spec, qcSamples, batchCol = "batch") {
    colName <- if (is.null(batchCol)) "batch" else batchCol
    if (length(.distinctActiveBatches(x, batchCol)) < 2L) {
        return(sprintf(
            "needs `%s` in colData(x) with at least 2 batches.", colName
        ))
    }
    NULL
}

.reqLipidClass <- function(x, spec, qcSamples) {
    rd <- SummarizedExperiment::rowData(x)
    actFeat <- .activeFeatures(x)
    if (!"lipidClass" %in% colnames(rd) || anyNA(rd$lipidClass[actFeat])) {
        return("needs `lipidClass` in rowData(x) for every active feature.")
    }
    NULL
}

.reqMeasuredFactor <- function(x, spec, qcSamples) {
    cd <- SummarizedExperiment::colData(x)
    if (length(intersect(.measuredFactorColumns, colnames(cd))) == 0L) {
        return(paste(
            "needs a measured sample factor in colData(x) (e.g.",
            "osmolality, specificGravity, proteinContent, sampleWeight)."
        ))
    }
    NULL
}

.reqPlatformNMR <- function(x, spec, qcSamples) {
    plat <- S4Vectors::metadata(x)$mastroRecord$platform
    if (!identical(plat, "NMR")) {
        return("applies only to NMR datasets (platform = 'NMR').")
    }
    NULL
}

.reqGroupLabels <- function(x, spec, groupCol = "group", qcSamples = NULL) {
    cd <- SummarizedExperiment::colData(x)
    colName <- if (!is.null(groupCol) && nzchar(groupCol)) groupCol else "group"
    if (!colName %in% colnames(cd)) {
        return(sprintf("needs grouping column `%s` in colData(x).", colName))
    }
    studyMask <- .selectSampleMask(x, "study", qcSamples = qcSamples)
    vals <- as.character(cd[[colName]][studyMask])
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (length(unique(vals)) < 2L) {
        return(sprintf(
            "needs >= 2 study groups in colData(x)$%s.", colName
        ))
    }
    NULL
}

.reqInternalStandards <- function(x, spec, qcSamples) {
    if (!.hasInternalStandards(x)) {
        return(paste(
            "needs internal standards in altExp(x, 'internal_standards')",
            "(none present)."
        ))
    }
    isExp <- .internalStandardsOf(x)
    if (nrow(isExp) == 0L) {
        return("altExp(x, 'internal_standards') contains 0 standards.")
    }
    .checkISModesCoverage(x, isExp, spec)
}

.isUncoveredModesFatal <- function(spec, uncovered, analyteModes) {
    if (length(uncovered) == 0L) {
        return(FALSE)
    }
    allUncovered <- length(uncovered) == length(analyteModes)
    needsAllModes <- !is.null(spec$outputScale) &&
        identical(spec$isMode, "source")
    allUncovered || needsAllModes
}

.checkISModesCoverage <- function(x, isExp, spec) {
    rd <- SummarizedExperiment::rowData(x)
    if (!isTRUE(spec$perIonMode) || !"ionMode" %in% colnames(rd)) {
        return(NULL)
    }
    actFeat <- .activeFeatures(x)
    analyteModes <- unique(as.character(rd$ionMode[actFeat]))
    isRd <- SummarizedExperiment::rowData(isExp)
    if (!"ionMode" %in% colnames(isRd)) {
        if (length(analyteModes) > 1L) {
            return(paste(
                "analytes span positive and negative ionMode, but",
                "internal standards lack `ionMode` in rowData."
            ))
        }
        return(NULL)
    }
    uncovered <- setdiff(analyteModes, unique(as.character(isRd$ionMode)))
    if (.isUncoveredModesFatal(spec, uncovered, analyteModes)) {
        return(sprintf(
            "has no internal standards measured in %s mode.",
            paste(uncovered, collapse = "/")
        ))
    }
    NULL
}

## The ion modes of the active analytes when the method works per ion mode
## and keeps the standards in step, and `x` has standards; none otherwise.
## The standards themselves are read only when this finds two modes.
.perModeAnalyteModes <- function(x, spec) {
    perMode <- isTRUE(spec$perIonMode) &&
        isTRUE(spec$isMode %in% c("sameFactors", "apply"))
    rd <- SummarizedExperiment::rowData(x)
    hasModes <- "ionMode" %in% colnames(rd)
    if (!perMode || !hasModes || !.hasInternalStandards(x)) {
        return(character())
    }
    unique(as.character(rd$ionMode[.activeFeatures(x)]))
}

## Per-mode factors or settings cannot be matched to internal standards
## whose ion mode is unknown; applying nothing (or one mode's values to all
## standards) would leave them out of step without warning.
.isModesUnknownReason <- function(x, spec, isExp = NULL) {
    modes <- .perModeAnalyteModes(x, spec)
    if (length(modes) < 2L) {
        return(NULL)
    }
    if (is.null(isExp)) {
        isExp <- .internalStandardsOf(x)
    }
    isRd <- SummarizedExperiment::rowData(isExp)
    if (nrow(isExp) == 0L || "ionMode" %in% colnames(isRd)) {
        return(NULL)
    }
    paste(
        "is computed separately for the", paste(modes, collapse = " and "),
        "ion modes, but the internal standards have no `ionMode`; set",
        "`rowData(altExp(x, \"internal_standards\"))$ionMode`."
    )
}

.abortIfISModesUnknown <- function(x, spec, isExp = NULL) {
    reason <- .isModesUnknownReason(x, spec, isExp)
    if (is.null(reason)) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            "Can't keep the internal standards in step with {spec$label}.",
            "x" = "{spec$label} {reason}",
            "i" = paste(
                "Give each standard its mode, {.val positive} or",
                "{.val negative}, in the order of the standards' rows."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.checkSingleRequirement <- function(
    x, req, spec, qcSamples, groupCol = "group", batchCol = "batch"
) {
    switch(
        req,
        pooledQC = .reqPooledQC(x, spec, qcSamples),
        pooledQCPerBatch = .reqPooledQCPerBatch(
            x, spec, qcSamples, batchCol
        ),
        dilutionSeries = .reqDilutionSeries(x, spec, qcSamples),
        blanks = .reqBlanks(x, spec, qcSamples),
        injectionOrder = .reqInjectionOrder(x, spec, qcSamples, batchCol),
        batch = .reqBatch(x, spec, qcSamples, batchCol),
        internalStandards = .reqInternalStandards(x, spec, qcSamples),
        lipidClass = .reqLipidClass(x, spec, qcSamples),
        measuredFactor = .reqMeasuredFactor(x, spec, qcSamples),
        platformNMR = .reqPlatformNMR(x, spec, qcSamples),
        groupLabels = .reqGroupLabels(x, spec, groupCol, qcSamples),
        NULL
    )
}

.layerScaleForMatrixCheck <- function(x, from) {
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    if (from %in% tbl$name) {
        tbl$scale[match(from, tbl$name)]
    } else {
        "linear"
    }
}

.aboveLimitMatrixReason <- function(above, mat, from) {
    info <- .summarizeAboveLimit(above, mat)
    layerTxt <- .publicLayerPhrase(from, cap = FALSE)
    msg <- if (info$otherCells == 0L) {
        sprintf(
            paste(
                "needs complete values; %s has %s (%s),",
                "which MastroLab never fills."
            ),
            layerTxt, .aboveLimitCountText(info), .formatExamples(info$features)
        )
    } else {
        sprintf(
            paste(
                "needs complete values; %s has %d missing value(s), including",
                "%s (%s), which MastroLab never fills."
            ),
            layerTxt, sum(is.na(mat)), .aboveLimitCountText(info),
            .formatExamples(info$features)
        )
    }
    structure(msg, aboveInfo = info)
}

.checkMatrixValues <- function(x, spec, from) {
    if (is.null(from) || !from %in% SummarizedExperiment::assayNames(x)) {
        return(NULL)
    }
    actFeat <- .activeFeatures(x)
    actSamp <- .activeSamples(x)
    mat <- SummarizedExperiment::assay(x, from)[actFeat, actSamp, drop = FALSE]
    if (!isTRUE(spec$allowsNA) && anyNA(mat)) {
        above <- .aboveLimitMask(x, from, actFeat, actSamp)
        if (!is.null(above)) {
            return(.aboveLimitMatrixReason(above, mat, from))
        }
        return(sprintf(
            "needs imputed values (layer '%s' has %d missing).",
            from, sum(is.na(mat))
        ))
    }
    needsPos <- "positiveValues" %in% spec$requires &&
        identical(.layerScaleForMatrixCheck(x, from), "linear")
    nNonPos <- if (needsPos) sum(mat[!is.na(mat)] <= 0) else 0L
    if (nNonPos > 0L) {
        return(sprintf(
            "needs positive values (layer '%s' has %d zero or negative).",
            from, nNonPos
        ))
    }
    NULL
}

.driftFitReqRefusal <- function(x, spec, qcSamples, groupCol, batchCol) {
    reason <- .driftQCCurveRefusalReason(
        x, spec, qcSamples = qcSamples, groupCol = groupCol
    )
    if (is.null(reason)) {
        reason <- .driftQCLinearConfoundedReason(
            x, spec, qcSamples = qcSamples, groupCol = groupCol,
            batchCol = batchCol
        )
    }
    if (is.null(reason)) {
        return(NULL)
    }
    errCls <- attr(reason, "errorClass")
    list(
        ok = FALSE,
        reason = as.character(reason),
        errorClass = if (is.null(errCls)) "mastro_error_assumption" else errCls
    )
}

.checkMethodRequirements <- function(
    x, spec, qcSamples = NULL, groupCol = "group", batchCol = "batch"
) {
    fitRefusal <- .driftFitReqRefusal(x, spec, qcSamples, groupCol, batchCol)
    if (!is.null(fitRefusal)) {
        return(fitRefusal)
    }
    for (req in spec$requires) {
        reason <- .checkSingleRequirement(
            x, req, spec, qcSamples, groupCol, batchCol
        )
        if (!is.null(reason)) {
            return(list(
                ok = FALSE,
                reason = reason,
                errorClass = "mastro_error_requirement"
            ))
        }
    }
    NULL
}

## The part of a too-few-features reason that says how many features are
## excluded and where their reasons are recorded; empty when none is. A step
## that stops for too few features is most often reached after a filter, and
## the count alone does not say so.
.excludedFeaturesNote <- function(actFeat) {
    nExcluded <- sum(!actFeat)
    if (nExcluded == 0L) {
        return("")
    }
    sprintf(
        "; %d of %d features are excluded, see `rowData(x)$excludedReason`",
        nExcluded, length(actFeat)
    )
}

.checkMinFeatureCount <- function(x, spec) {
    actFeat <- .activeFeatures(x)
    nFeat <- sum(actFeat)
    note <- .excludedFeaturesNote(actFeat)
    rd <- SummarizedExperiment::rowData(x)
    splitModes <- isTRUE(spec$perIonMode) &&
        "ionMode" %in% colnames(rd) &&
        nFeat > 0L
    if (!splitModes) {
        if (nFeat < spec$minFeatures) {
            return(sprintf(
                "needs at least %d active features (dataset has %d%s).",
                spec$minFeatures, nFeat, note
            ))
        }
        return(NULL)
    }
    modes <- as.character(rd$ionMode[actFeat])
    counts <- table(modes)
    low <- counts[counts < spec$minFeatures]
    if (length(low) == 0L) {
        return(NULL)
    }
    if (length(counts) == 1L) {
        return(sprintf(
            "needs at least %d active features (dataset has %d%s).",
            spec$minFeatures, as.integer(low[[1L]]), note
        ))
    }
    shown <- paste(
        sprintf("%d %s-mode", as.integer(low), names(low)),
        collapse = ", "
    )
    sprintf(
        "needs at least %d active features per ion mode (found %s features%s).",
        spec$minFeatures, shown, note
    )
}

.evaluateMethodAvailability <- function(
    x, spec, from = NULL, qcSamples = NULL, groupCol = "group",
    batchCol = "batch"
) {
    featReason <- .checkMinFeatureCount(x, spec)
    if (!is.null(featReason)) {
        return(list(
            ok = FALSE,
            reason = featReason,
            errorClass = "mastro_error_requirement"
        ))
    }
    nSamp <- sum(.activeSamples(x))
    if (nSamp < spec$minSamples) {
        return(list(
            ok = FALSE,
            reason = sprintf(
                "needs at least %d active samples (dataset has %d).",
                spec$minSamples, nSamp
            ),
            errorClass = "mastro_error_requirement"
        ))
    }
    reqFail <- .checkMethodRequirements(
        x, spec, qcSamples = qcSamples, groupCol = groupCol, batchCol = batchCol
    )
    if (!is.null(reqFail)) {
        return(reqFail)
    }
    isReason <- .isModesUnknownReason(x, spec)
    if (!is.null(isReason)) {
        return(list(
            ok = FALSE,
            reason = isReason,
            errorClass = "mastro_error_requirement"
        ))
    }
    valReason <- .checkMatrixValues(x, spec, from)
    if (!is.null(valReason)) {
        return(list(
            ok = FALSE,
            reason = as.character(valReason),
            aboveInfo = attr(valReason, "aboveInfo"),
            errorClass = "mastro_error_assumption"
        ))
    }
    list(ok = TRUE, reason = "", errorClass = NULL)
}

.preflightAboveLimitAbort <- function(x, spec, from, status) {
    info <- status$aboveInfo
    headTxt <- if (startsWith(from, ".pStep_")) {
        sprintf("Can't run %s (\"%s\").", spec$label, spec$id)
    } else {
        sprintf("Can't run %s (\"%s\") on layer \"%s\".",
                spec$label, spec$id, from)
    }
    canDrop <- (sum(.activeFeatures(x)) - info$nFeatures) >= spec$minFeatures
    advice <- if (canDrop && info$otherOutsideFeatures == 0L) {
        sprintf(
            paste(
                "Exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)`, or call",
                "`listMethods(\"%s\", x)` for an NA-tolerant method."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x),
            spec$step
        )
    } else if (canDrop) {
        sprintf(
            paste(
                "Exclude those feature(s) with `filterFeatures(x,",
                "useQCFlags = FALSE, exclude = %s)` and run `imputeMissing(x)`",
                "for the other %d missing value(s), or call",
                "`listMethods(\"%s\", x)` for an NA-tolerant method."
            ),
            .excludeAdviceArg(info$features, axis = "features", x = x),
            info$otherOutsideFeatures, spec$step
        )
    } else {
        sprintf(
            paste(
                "Excluding those feature(s) would leave fewer than %d active",
                "features; these cells stay empty. Call",
                "`listMethods(\"%s\", x)` for an NA-tolerant method."
            ),
            spec$minFeatures, spec$step
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(headTxt),
            "x" = .cliLiteral(sprintf("%s %s", spec$label, status$reason)),
            "i" = .cliLiteral(advice)
        ),
        class = status$errorClass
    )
}

## The advice for a run order that holds dates, with the call that makes
## positions of the numbers: over the whole run, or within each batch if the
## batches were measured side by side. No call can do so for samples that share
## a number or have no batch, or for numbers of different lengths, which do not
## follow the run.
.positionsAdvice <- function(x, batchCol = "batch") {
    ord <- SummarizedExperiment::colData(x)$injectionOrder[.activeSamples(x)]
    batches <- .activeBatches(x, batchCol)
    noOrder <- if (anyNA(batches)) {
        sprintf("Some samples have no value in `x[[\"%s\"]]`.", batchCol)
    } else if (any(tapply(ord, batches, anyDuplicated) > 0L)) {
        "Several samples share such a number."
    } else if (length(unique(.digitsBeforePoint(ord))) > 1L) {
        "Such numbers follow the run only if all of them have the same length."
    }
    if (!is.null(noOrder)) {
        return(paste(
            noOrder, "Give the position of each sample in the run",
            "(1, 2, 3, ...) in `x$injectionOrder`."
        ))
    }
    sideBySide <- anyDuplicated(rle(batches[order(ord)])$values) > 0L
    call <- if (sideBySide) {
        sprintf("ave(x$injectionOrder, x[[\"%s\"]], FUN = rank)", batchCol)
    } else {
        "rank(x$injectionOrder)"
    }
    sprintf(
        paste(
            "Such numbers jump where the date changes. Give positions%s",
            "instead: `x$injectionOrder <- %s`."
        ),
        if (sideBySide) " within each batch" else " in the run", call
    )
}

## What a named call needs when the batches are not in the column `batch`.
.batchArgument <- function(batchCol) {
    if (identical(batchCol, "batch")) {
        return("")
    }
    name <- if (is.null(batchCol)) "NULL" else dQuote(batchCol, FALSE)
    paste(", batch =", name)
}

## A drift method was requested on a table without an injection order, or with
## one that holds dates: the message names the way forward. NULL in every other
## case, which drops the bullet.
.injectionOrderHint <- function(x, spec, from, batchCol = "batch") {
    if (!identical(spec$step, "drift") ||
            !"injectionOrder" %in% spec$requires) {
        return(NULL)
    }
    if ("injectionOrder" %in% colnames(SummarizedExperiment::colData(x))) {
        if (!.orderHoldsDates(x, batchCol)) {
            return(NULL)
        }
        return(.cliLiteral(.positionsAdvice(x, batchCol)))
    }
    .cliLiteral(sprintf(
        paste(
            "Without an injection order no drift correction can run: add",
            "`colData(x)$injectionOrder`, or leave this step out and continue",
            "from layer \"%s\"."
        ),
        from
    ))
}

## A batch method that needs two batches was requested on a study whose batch
## column declares a single batch: the message names the way forward. NULL in
## every other case (also when the batch column is absent, where the study
## may have several batches), which drops the bullet.
.singleBatchHint <- function(x, spec, from, batchCol = "batch") {
    colName <- if (is.null(batchCol)) "batch" else batchCol
    isSingle <- identical(spec$step, "batch") &&
        "batch" %in% spec$requires &&
        colName %in% colnames(SummarizedExperiment::colData(x)) &&
        length(.distinctActiveBatches(x, batchCol)) == 1L
    if (!isSingle) {
        return(NULL)
    }
    .cliLiteral(sprintf(
        paste(
            "A single batch needs no batch correction: leave this step out",
            "and continue from layer \"%s\"."
        ),
        from
    ))
}

.preflight <- function(
    x, spec, from, qcSamples = NULL, groupCol = "group", batchCol = "batch"
) {
    status <- .evaluateMethodAvailability(
        x = x, spec = spec, from = from, qcSamples = qcSamples,
        groupCol = groupCol, batchCol = batchCol
    )
    if (!isTRUE(status$ok)) {
        if (!is.null(status$aboveInfo)) {
            .preflightAboveLimitAbort(x, spec, from, status)
        }
        .mastroAbort(
            c(
                paste(
                    "Can't run {spec$label} ({.val {spec$id}})",
                    "on layer {.val {from}}."
                ),
                "x" = "{spec$label} {status$reason}",
                "i" = .singleBatchHint(x, spec, from, batchCol),
                "i" = .injectionOrderHint(x, spec, from, batchCol),
                "i" = paste0(
                    "Call {.code listMethods(\"{spec$step}\", x",
                    .cliLiteral(.batchArgument(batchCol)), ")} to see ",
                    "supported methods, or {.code methodInfo(\"{spec$id}\")}."
                )
            ),
            class = status$errorClass
        )
    }
    invisible(TRUE)
}
