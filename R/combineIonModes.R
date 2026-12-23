#' @include MastroExperiment.R provenance.R layers.R
NULL

## Combine positive- and negative-mode MastroExperiment objects into one
## container (Brix et al. 2024; Klåvus et al. 2020). Supports both
## polarity-switching raw runs (shared injection order and batches; per-mode
## workers stay isolated via `perIonMode = TRUE`) and separate-run
## post-pretreatment combining.

.sampleModeQCCols <- c(
    "sampleDetectionRate", "sampleTotalSignal", "sampleMedianLogIntensity",
    "sampleRLAMedian", "sampleRLAIQR", "sampleISDeviation",
    "sampleISWorstMode", "sampleOutlierDistance", "sampleOutlierPValue",
    "flagSampleDetection", "flagSampleOutlier", "flagSampleIS",
    "qcSampleFlagged", "qcSampleFlagReason", "qcSampleNote"
)

.emptyStringMetaCols <- c(
    "excludedReason", "keptReason", "qcFeatureFlagReason",
    "qcSampleFlagReason", "qcSampleNote"
)

.isModeQCCol <- function(cols) {
    cols %in% .sampleModeQCCols | startsWith(cols, "sampleISDeviation")
}

.modeTag <- function(modes) {
    m <- as.character(modes)
    out <- tolower(gsub("[^A-Za-z0-9]+", "", m))
    out[m == "positive"] <- "pos"
    out[m == "negative"] <- "neg"
    out
}

.checkCombineInputs <- function(x, y) {
    x <- .asMastro(x, requireRecord = TRUE)
    y <- .asMastro(y, requireRecord = TRUE)
    rdX <- SummarizedExperiment::rowData(x)
    rdY <- SummarizedExperiment::rowData(y)
    if (!"ionMode" %in% colnames(rdX) || !"ionMode" %in% colnames(rdY)) {
        .mastroAbort(
            c(
                "Both objects must record {.code rowData(x)$ionMode}.",
                "x" = "MastroLab never guesses ion mode from feature names.",
                "i" = paste(
                    "Pass {.code ionMode = \"positive\"} or",
                    "{.code \"negative\"} at import or set",
                    "{.code rowData(x)$ionMode} before combining."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    mX <- unique(as.character(rdX$ionMode))
    mY <- unique(as.character(rdY$ionMode))
    overlap <- intersect(mX, mY)
    if (length(overlap) > 0L) {
        .mastroAbort(
            c(
                paste(
                    "Objects passed to {.fn combineIonModes} must hold",
                    "disjoint ion modes."
                ),
                "x" = .cliLiteral(sprintf(
                    "Shared mode(s) found in both objects: %s.",
                    .formatExamples(overlap)
                )),
                "i" = paste(
                    "Supply one {.val positive} object and one",
                    "{.val negative} object."
                )
            ),
            class = "mastro_error_input"
        )
    }
    list(x = x, y = y, modeX = mX, modeY = mY)
}

.scalingMethodOfLayer <- function(tbl, layerName) {
    rows <- tbl[match(.lineageNames(tbl, layerName), tbl$name), , drop = FALSE]
    isSc <- rows$step %in% "scaling" & !rows$method %in% "none"
    if (any(isSc)) {
        return(as.character(rows$method[which(isSc)[1L]]))
    }
    NA_character_
}

.scalingExponentOfLayer <- function(obj, tbl, layerName) {
    rows <- tbl[match(.lineageNames(tbl, layerName), tbl$name), , drop = FALSE]
    isSc <- rows$step %in% "scaling" & rows$method %in% "pareto"
    if (!any(isSc)) {
        return(NULL)
    }
    scName <- rows$name[which(isSc)[1L]]
    prov <- provenance(obj)
    hits <- which(prov$output == scName & prov$step == "scaling")
    if (length(hits) == 0L) {
        return(0.5)
    }
    entries <- S4Vectors::metadata(obj)$mastroRecord$provenance
    expVal <- entries[[hits[length(hits)]]]$parameters$exponent
    if (is.numeric(expVal) && length(expVal) == 1L) expVal else 0.5
}

.trimLearnedSamples <- function(learned, shared) {
    hasGeo <- is.list(learned) && !is.null(learned$logGeoMean) &&
        !is.null(names(learned$logGeoMean))
    if (hasGeo) {
        keep <- intersect(names(learned$logGeoMean), shared)
        learned$logGeoMean <- learned$logGeoMean[keep]
    }
    learned
}

.extractSetterLearned <- function(obj, full, layerName, modes, shared) {
    sRow <- .findScaleSettingRow(full, layerName)
    if (!is.data.frame(sRow)) {
        return(list())
    }
    raw <- .learnedOfLayer(obj, sRow$name)
    if (length(raw) == 0L) {
        return(list())
    }
    if (all(modes %in% names(raw)) &&
            all(vapply(raw[modes], is.list, logical(1)))) {
        return(lapply(raw[modes], .trimLearnedSamples, shared = shared))
    }
    if (length(modes) == 1L) {
        return(stats::setNames(list(.trimLearnedSamples(raw, shared)), modes))
    }
    list()
}

.summarizeSourceHistory <- function(obj, full, layerName) {
    linNames <- rev(.lineageNames(full, layerName))
    rows <- full[match(linNames, full$name), , drop = FALSE]
    lineage <- sprintf("%s:%s(%s)", rows$step, rows$method, rows$name)
    provList <- S4Vectors::metadata(obj)$mastroRecord$provenance
    verbs <- vapply(provList, function(e) as.character(e$verb), character(1))
    row <- full[match(layerName, full$name), , drop = FALSE]
    list(
        sourceLayer = layerName,
        steps = .splitSteps(row$steps),
        lineage = lineage,
        verbs = verbs,
        nProvenanceEntries = length(provList),
        labelFilters = .labelUsingFilters(obj)
    )
}

.pickCombineLayerName <- function(obj, argName, label) {
    full <- .fullLayerTable(obj)
    kept <- full[!full$dropped, , drop = FALSE]
    nm <- if (is.null(argName)) {
        kept$name[which.max(kept$sequence)]
    } else {
        argName
    }
    if (!nm %in% SummarizedExperiment::assayNames(obj) || !nm %in% kept$name) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Layer \"%s\" was not found in `%s`.", nm, label
                )),
                "i" = .cliLiteral(sprintf(
                    "Available layers on `%s`: %s.",
                    label, .formatExamples(kept$name)
                ))
            ),
            class = "mastro_error_input"
        )
    }
    row <- kept[match(nm, kept$name), , drop = FALSE]
    sVec <- .splitSteps(row$steps)
    list(
        name = nm,
        row = row,
        full = full,
        stepsVec = sVec,
        setter = .scaleSettingMethod(full, nm),
        scaled = "scaled" %in% sVec,
        normalized = "normalized" %in% sVec,
        scalingMethod = .scalingMethodOfLayer(full, nm),
        scalingExponent = .scalingExponentOfLayer(obj, full, nm)
    )
}

.checkScaleBaseSetter <- function(lX, lY) {
    if (!identical(lX$row$scale, lY$row$scale)) {
        .mastroAbort(
            c(
                "Cannot combine layers on different value scales.",
                "x" = .cliLiteral(sprintf(
                    "`x` layer \"%s\" is \"%s\"; `y` layer \"%s\" is \"%s\".",
                    lX$name, lX$row$scale, lY$name, lY$row$scale
                )),
                "i" = paste(
                    "Apply the same transformation to both modes before",
                    "combining, or combine their raw layers."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    bX <- lX$row$logBase
    bY <- lY$row$logBase
    sameBase <- (is.na(bX) && is.na(bY)) ||
        (!is.na(bX) && !is.na(bY) && isTRUE(all.equal(bX, bY)))
    if (!sameBase) {
        .mastroAbort(
            c(
                "Cannot combine log layers with different bases.",
                "x" = .cliLiteral(sprintf(
                    "`x` has logBase = %s; `y` has logBase = %s.",
                    as.character(bX), as.character(bY)
                )),
                "i" = "Transform both modes with the same logarithm base."
            ),
            class = "mastro_error_assumption"
        )
    }
    if (!identical(lX$setter, lY$setter)) {
        .mastroAbort(
            c(
                "Cannot combine layers created by different transformations.",
                "x" = .cliLiteral(sprintf(
                    "`x` was transformed with %s; `y` was transformed with %s.",
                    if (is.na(lX$setter)) "none" else lX$setter,
                    if (is.na(lY$setter)) "none" else lY$setter
                )),
                "i" = "Use the same transformation method on both modes."
            ),
            class = "mastro_error_assumption"
        )
    }
}

.checkProcessingCompatibility <- function(lX, lY) {
    if (!identical(lX$scaled, lY$scaled)) {
        .mastroAbort(
            c(
                "Cannot combine a feature-scaled layer with an unscaled layer.",
                "x" = .cliLiteral(sprintf(
                    "`x` layer \"%s\" is %s; `y` layer \"%s\" is %s.",
                    lX$name, if (lX$scaled) "scaled" else "unscaled",
                    lY$name, if (lY$scaled) "scaled" else "unscaled"
                )),
                "i" = paste(
                    "Combine both modes before scaling, or apply the same",
                    "scaling method to both modes."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    sameScaleMethod <- identical(lX$scalingMethod, lY$scalingMethod) &&
        identical(lX$scalingExponent, lY$scalingExponent)
    if (lX$scaled && !sameScaleMethod) {
        mX <- if (is.na(lX$scalingMethod)) "unknown" else lX$scalingMethod
        mY <- if (is.na(lY$scalingMethod)) "unknown" else lY$scalingMethod
        .mastroAbort(
            c(
                "Cannot combine layers scaled with different methods.",
                "x" = .cliLiteral(sprintf(
                    "`x` scaling is %s; `y` scaling is %s.", mX, mY
                )),
                "i" = "Apply the same feature scaling to both modes."
            ),
            class = "mastro_error_assumption"
        )
    }
    if (!identical(lX$normalized, lY$normalized)) {
        nX <- if (lX$normalized) "normalized" else "unnormalized"
        nY <- if (lY$normalized) "normalized" else "unnormalized"
        .mastroAbort(
            c(
                "Cannot combine a normalized layer with an unnormalized layer.",
                "x" = .cliLiteral(sprintf(
                    "`x` layer \"%s\" is %s; `y` layer \"%s\" is %s.",
                    lX$name, nX, lY$name, nY
                )),
                "i" = paste(
                    "Normalize both modes before combining, or combine both",
                    "modes on their raw layers."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
}

## One mode drift-corrected and the other not is refused, as mixed
## normalization and scaling are: the combined layer would record no drift
## step.
.checkDriftCompatibility <- function(lX, lY) {
    dX <- "driftCorrected" %in% lX$stepsVec
    dY <- "driftCorrected" %in% lY$stepsVec
    if (identical(dX, dY)) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            "Cannot combine a drift-corrected layer with an uncorrected layer.",
            "x" = .cliLiteral(sprintf(
                "`x` layer \"%s\" is %s; `y` layer \"%s\" is %s.",
                lX$name, if (dX) "drift-corrected" else "not drift-corrected",
                lY$name, if (dY) "drift-corrected" else "not drift-corrected"
            )),
            "i" = paste(
                "Correct drift in both modes before combining, or combine",
                "layers from before the drift correction."
            )
        ),
        class = "mastro_error_assumption"
    )
}

## Refuses combining two layers when only one carries step flag `flag`.
.checkStepState <- function(lX, lY, flag, label, headline, advice) {
    sX <- flag %in% lX$stepsVec
    sY <- flag %in% lY$stepsVec
    if (identical(sX, sY)) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            headline,
            "x" = .cliLiteral(sprintf(
                "`x` layer \"%s\" is %s; `y` layer \"%s\" is %s.",
                lX$name, if (sX) label else paste("not", label),
                lY$name, if (sY) label else paste("not", label)
            )),
            "i" = advice
        ),
        class = "mastro_error_assumption"
    )
}

## Checks layer scale, processing steps, drift, batch, and imputation match.
## One mode batch-corrected or imputed and the other not is refused too, as
## drift correction is: the combined layer would record neither step. The
## step may lie earlier in the lineage. Modes normalized by different methods
## are accepted.
.checkLayerCompatibility <- function(lX, lY) {
    .checkScaleBaseSetter(lX, lY)
    .checkProcessingCompatibility(lX, lY)
    .checkDriftCompatibility(lX, lY)
    .checkStepState(
        lX, lY, "batchCorrected", "batch-corrected",
        "Cannot combine a batch-corrected layer with an uncorrected layer.",
        paste(
            "Correct batch effects in both modes before combining, or",
            "combine layers from before the batch correction."
        )
    )
    .checkStepState(
        lX, lY, "imputed", "imputed",
        "Cannot combine an imputed layer with a layer that is not imputed.",
        paste(
            "Impute both modes before combining, or combine layers from",
            "before the imputation."
        )
    )
}

.checkLayerArg <- function(layer) {
    if (is.null(layer)) {
        return(c(NA_character_, NA_character_))
    }
    ok <- is.character(layer) && length(layer) %in% c(1L, 2L) &&
        !anyNA(layer) && all(nzchar(layer))
    if (!ok) {
        .mastroAbort(
            "{.arg layer} must be NULL or 1 or 2 non-empty layer names.",
            class = "mastro_error_input"
        )
    }
    c(layer[1L], layer[length(layer)])
}

.resolveCombineLayers <- function(x, y, layer) {
    nms <- .checkLayerArg(layer)
    lX <- .pickCombineLayerName(x, if (is.na(nms[1L])) NULL else nms[1L], "x")
    lY <- .pickCombineLayerName(y, if (is.na(nms[2L])) NULL else nms[2L], "y")
    .checkLayerCompatibility(lX, lY)
    procFlags <- c(
        "driftCorrected", "batchCorrected", "normalized",
        "transformed", "imputed", "scaled"
    )
    isRaw <- identical(lX$row$step, "import") &&
        identical(lY$row$step, "import") &&
        !any(procFlags %in% c(lX$stepsVec, lY$stepsVec))
    bX <- lX$row$logBase
    list(
        x = lX, y = lY,
        outName = if (identical(lX$name, lY$name)) lX$name else "combined",
        scale = as.character(lX$row$scale),
        logBase = if (is.na(bX)) NULL else as.numeric(bX),
        setter = lX$setter,
        steps = intersect(lX$stepsVec, lY$stepsVec),
        usesLabels = isTRUE(lX$row$usesLabels) || isTRUE(lY$row$usesLabels),
        invalidOrder = isTRUE(lX$row$invalidOrder) ||
            isTRUE(lY$row$invalidOrder),
        isRaw = isRaw
    )
}

.importedRootStatus <- function(obj) {
    full <- .fullLayerTable(obj)
    kept <- full[!full$dropped, , drop = FALSE]
    an <- .dataAssayNames(obj)
    roots <- kept[
        is.na(kept$parent) &
            as.character(kept$step) == "import" &
            kept$name %in% an,
        ,
        drop = FALSE
    ]
    if (nrow(roots) == 0L) {
        return(list(
            ok = FALSE,
            name = NA_character_,
            keptNames = kept$name,
            undeclared = setdiff(an, kept$name)
        ))
    }
    roots <- roots[order(roots$sequence), , drop = FALSE]
    list(
        ok = TRUE,
        name = as.character(roots$name[1L]),
        keptNames = kept$name,
        undeclared = setdiff(an, kept$name)
    )
}

.missingRawAdvice <- function(st, label) {
    if (length(st$undeclared) > 0L) {
        return(sprintf(
            paste(
                "Available layer(s) on `%s`: %s (undeclared assay(s): %s).",
                "Import each mode with `MastroExperiment()`,",
                "`asMastro(..., scale = ...)`, or a reader so it keeps an",
                "imported root layer (step \"import\")."
            ),
            label, .formatExamples(st$keptNames),
            .formatExamples(st$undeclared)
        ))
    }
    sprintf(
        paste(
            "Available layer(s) on `%s`: %s. Keep each mode's imported root",
            "layer (step \"import\") before preprocessing and combining."
        ),
        label, .formatExamples(st$keptNames)
    )
}

.abortMissingRaw <- function(stX, stY) {
    lead <- if (!stX$ok && !stY$ok) {
        "Both `x` and `y` must carry a registered imported root layer."
    } else if (!stX$ok) {
        "`x` lacks a registered imported root layer."
    } else {
        "`y` lacks a registered imported root layer."
    }
    hints <- character()
    if (!stX$ok) {
        hints <- c(hints, "i" = .cliLiteral(.missingRawAdvice(stX, "x")))
    }
    if (!stY$ok) {
        hints <- c(hints, "i" = .cliLiteral(.missingRawAdvice(stY, "y")))
    }
    .mastroAbort(
        c(
            lead,
            "x" = paste(
                "{.fn combineIonModes} locates each mode's imported root",
                "layer by its registry role (`step == \"import\"`) and carries",
                "it with `valueStatus` alongside processed layers so",
                "{.fn testDetection} preserves original detection status."
            ),
            hints
        ),
        class = "mastro_error_input"
    )
}

.carriedRootName <- function(rawNameX, rawNameY, outName) {
    base <- if (identical(rawNameX, rawNameY)) rawNameX else "raw"
    .nextFreeLayerName(base, c(outName, .valueStatusName))
}

.checkRawScaleAndBase <- function(rawX, rawY) {
    if (!identical(rawX$row$scale, rawY$row$scale)) {
        .mastroAbort(
            c(
                "Cannot carry imported root layers on different value scales.",
                "x" = .cliLiteral(sprintf(
                    "`x` layer \"%s\" is \"%s\"; `y` layer \"%s\" is \"%s\".",
                    rawX$name, rawX$row$scale, rawY$name, rawY$row$scale
                )),
                "i" = paste(
                    "Import both modes on the same value scale so",
                    "{.fn combineIonModes} can carry a valid imported root",
                    "layer for detection."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    bX <- rawX$row$logBase
    bY <- rawY$row$logBase
    sameBase <- (is.na(bX) && is.na(bY)) ||
        (!is.na(bX) && !is.na(bY) && isTRUE(all.equal(bX, bY)))
    if (!sameBase) {
        .mastroAbort(
            c(
                paste(
                    "Cannot carry log-scale imported root layers with",
                    "different bases."
                ),
                "x" = .cliLiteral(sprintf(
                    paste(
                        "`x` layer \"%s\" has logBase = %s;",
                        "`y` layer \"%s\" has logBase = %s."
                    ),
                    rawX$name, as.character(bX), rawY$name, as.character(bY)
                )),
                "i" = paste(
                    "Import both modes with the same logarithm base on their",
                    "imported root layers."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    if (!identical(rawX$setter, rawY$setter)) {
        .mastroAbort(
            c(
                paste(
                    "Cannot carry imported root layers created by different",
                    "transformations."
                ),
                "x" = .cliLiteral(sprintf(
                    "`x` layer \"%s\" used %s; `y` layer \"%s\" used %s.",
                    rawX$name,
                    if (is.na(rawX$setter)) "none" else rawX$setter,
                    rawY$name,
                    if (is.na(rawY$setter)) "none" else rawY$setter
                )),
                "i" = "Import both modes in the same root scale state."
            ),
            class = "mastro_error_assumption"
        )
    }
}

.checkRawStepsCompatibility <- function(rawX, rawY) {
    if (!setequal(rawX$stepsVec, rawY$stepsVec)) {
        fmt <- function(s) {
            if (length(s) == 0L) "none" else paste(s, collapse = ";")
        }
        .mastroAbort(
            c(
                paste(
                    "Cannot carry imported root layers with different",
                    "declared steps."
                ),
                "x" = .cliLiteral(sprintf(
                    paste(
                        "`x` layer \"%s\" declares steps %s;",
                        "`y` layer \"%s\" declares steps %s."
                    ),
                    rawX$name, fmt(rawX$stepsVec),
                    rawY$name, fmt(rawY$stepsVec)
                )),
                "i" = paste(
                    "Ensure both modes' imported root layers were imported in",
                    "the same upstream state before combining."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    sameScaleMethod <- identical(rawX$scalingMethod, rawY$scalingMethod) &&
        identical(rawX$scalingExponent, rawY$scalingExponent)
    if (rawX$scaled && !sameScaleMethod) {
        .mastroAbort(
            c(
                paste(
                    "Cannot carry imported root layers scaled with different",
                    "methods."
                ),
                "i" = "Import both modes in the same root scaling state."
            ),
            class = "mastro_error_assumption"
        )
    }
}

## Locate each mode's imported root by registry role (step == "import"), not
## by literal name "raw". Plain combines of the two imported roots return
## NULL (nothing carried); combining a derived/non-root layer carries the
## stacked imported roots alongside the target layer so testDetection() reads
## original detection status.
.resolveCombineRaw <- function(x, y, lInfo) {
    stX <- .importedRootStatus(x)
    stY <- .importedRootStatus(y)
    if (!stX$ok || !stY$ok) {
        .abortMissingRaw(stX, stY)
    }
    if (identical(lInfo$x$name, stX$name) &&
            identical(lInfo$y$name, stY$name)) {
        return(NULL)
    }
    rawX <- .pickCombineLayerName(x, stX$name, "x")
    rawY <- .pickCombineLayerName(y, stY$name, "y")
    .checkRawScaleAndBase(rawX, rawY)
    .checkRawStepsCompatibility(rawX, rawY)
    bX <- rawX$row$logBase
    list(
        x = rawX, y = rawY,
        outName = .carriedRootName(rawX$name, rawY$name, lInfo$outName),
        scale = as.character(rawX$row$scale),
        logBase = if (is.na(bX)) NULL else as.numeric(bX),
        setter = rawX$setter,
        steps = rawX$stepsVec,
        usesLabels = isTRUE(rawX$row$usesLabels) ||
            isTRUE(rawY$row$usesLabels),
        invalidOrder = isTRUE(rawX$row$invalidOrder) ||
            isTRUE(rawY$row$invalidOrder)
    )
}

.alignCombineSamples <- function(x, y, samples) {
    okMode <- is.character(samples) && length(samples) == 1L &&
        samples %in% c("exact", "intersect")
    if (!okMode) {
        .mastroAbort(
            "{.arg samples} must be {.val exact} or {.val intersect}.",
            class = "mastro_error_input"
        )
    }
    sX <- colnames(x)
    sY <- colnames(y)
    onlyX <- setdiff(sX, sY)
    onlyY <- setdiff(sY, sX)
    hasDiff <- length(onlyX) > 0L || length(onlyY) > 0L
    if (identical(samples, "exact") && hasDiff) {
        .mastroAbort(
            c(
                "Sample IDs differ between `x` and `y`.",
                "x" = .cliLiteral(sprintf(
                    "Only in `x`: %s. Only in `y`: %s.",
                    if (length(onlyX)) .formatExamples(onlyX) else "none",
                    if (length(onlyY)) .formatExamples(onlyY) else "none"
                )),
                "i" = paste(
                    "Align sample IDs or pass {.code samples = \"intersect\"}",
                    "to keep only samples present in both modes."
                )
            ),
            class = "mastro_error_input"
        )
    }
    shared <- intersect(sX, sY)
    if (length(shared) < 2L) {
        .mastroAbort(
            "At least 2 shared samples are required to combine ion modes.",
            class = "mastro_error_input"
        )
    }
    list(shared = shared, onlyX = onlyX, onlyY = onlyY)
}

## Exact equality across modes (including numeric identifiers such as large
## integer subject IDs, which relative-tolerance comparison would conflate).
.colsEqual <- function(a, b) {
    if (is.numeric(a) && is.numeric(b)) {
        naA <- is.na(a)
        naB <- is.na(b)
        if (!identical(naA, naB) || !identical(is.nan(a), is.nan(b))) {
            return(FALSE)
        }
        return(all(a[!naA] == b[!naB]))
    }
    if (is.logical(a) && is.logical(b)) {
        return(identical(a, b))
    }
    identical(as.character(a), as.character(b))
}

.checkBioColData <- function(cdX, cdY, sharedCols) {
    for (col in sharedCols) {
        if (!.colsEqual(cdX[[col]], cdY[[col]])) {
            .mastroAbort(
                c(
                    .cliLiteral(sprintf(
                        "Sample metadata column `%s` disagrees between modes.",
                        col
                    )),
                    "i" = paste(
                        "Ensure biological metadata (`sampleType`, `group`,",
                        "covariates) match for every shared sample."
                    )
                ),
                class = "mastro_error_input"
            )
        }
    }
}

.abortRawRunMismatch <- function(rc, oneSided) {
    lead <- if (oneSided) {
        sprintf("Raw objects record `%s` in only one ion mode.", rc)
    } else {
        sprintf("Raw objects have different `%s` across ion modes.", rc)
    }
    .mastroAbort(
        c(
            lead,
            "x" = paste(
                "Separate or partially annotated LC-MS runs may have",
                "independent drift and batch profiles."
            ),
            "i" = paste(
                "Record identical run metadata for polarity-switching runs,",
                "or preprocess each mode separately before calling",
                "{.fn combineIonModes}."
            )
        ),
        class = "mastro_error_assumption"
    )
}

.checkSeparateRunCols <- function(cdX, cdY, allRunCols, isRaw) {
    dropped <- character()
    for (rc in allRunCols) {
        inX <- rc %in% colnames(cdX)
        inY <- rc %in% colnames(cdY)
        matched <- inX && inY && .colsEqual(cdX[[rc]], cdY[[rc]])
        if (!matched) {
            if (isRaw) {
                .abortRawRunMismatch(rc, oneSided = xor(inX, inY))
            }
            dropped <- c(dropped, rc)
        }
    }
    dropped
}

.attachAttributedCols <- function(out, cdX, cdY, cols, tagX, tagY) {
    for (col in cols) {
        if (col %in% colnames(cdX)) {
            out[[paste0(col, "_", tagX)]] <- cdX[[col]]
        }
        if (col %in% colnames(cdY)) {
            out[[paste0(col, "_", tagY)]] <- cdY[[col]]
        }
    }
    out
}

## The per-mode names `.attachAttributedCols()` writes for `cols`: one for
## each mode in which a column exists.
.attributedColNames <- function(cdX, cdY, cols, tagX, tagY) {
    c(
        sprintf("%s_%s", intersect(cols, colnames(cdX)), tagX),
        sprintf("%s_%s", intersect(cols, colnames(cdY)), tagY)
    )
}

## A per-mode column is never written over a column of the user's sample
## metadata. `existing` holds every column name of both inputs: a user's
## column named like a generated IS-deviation column
## (`sampleISDeviation_pos`) is itself taken for a QC column and so is
## absent from the shared columns.
.checkAttributedCollisions <- function(existing, generated) {
    clash <- intersect(generated, existing)
    if (length(clash) == 0L) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "Sample metadata already has column(s) %s.",
                .formatExamples(clash, length(clash))
            )),
            "x" = paste(
                "{.fn combineIonModes} keeps QC columns and exclusion reasons",
                "once per mode in every case, and run columns",
                "(`injectionOrder`, `batch`) once per mode when they differ",
                "between the modes, under these names; it would overwrite",
                "the existing values."
            ),
            "i" = paste(
                "Rename these columns in the objects before combining",
                "them."
            )
        ),
        class = "mastro_error_input"
    )
}

.combineReasonVec <- function(rX, rY, tagX, tagY) {
    n <- length(rX)
    out <- rep("", n)
    hasX <- !is.na(rX) & nzchar(rX)
    hasY <- !is.na(rY) & nzchar(rY)
    both <- hasX & hasY
    onlyX <- hasX & !hasY
    onlyY <- !hasX & hasY
    out[onlyX] <- paste0(tagX, ": ", rX[onlyX])
    out[onlyY] <- paste0(tagY, ": ", rY[onlyY])
    out[both] <- paste0(tagX, ": ", rX[both], "; ", tagY, ": ", rY[both])
    out
}

.reconcileExcludedCols <- function(out, cdX, cdY, n, tagX, tagY) {
    allCols <- union(colnames(cdX), colnames(cdY))
    if ("excluded" %in% allCols) {
        exX <- if ("excluded" %in% colnames(cdX)) {
            as.logical(cdX$excluded)
        } else {
            rep(FALSE, n)
        }
        exY <- if ("excluded" %in% colnames(cdY)) {
            as.logical(cdY$excluded)
        } else {
            rep(FALSE, n)
        }
        exX[is.na(exX)] <- FALSE
        exY[is.na(exY)] <- FALSE
        out$excluded <- exX | exY
    }
    for (rc in c("excludedReason", "keptReason")) {
        if (rc %in% allCols) {
            rX <- if (rc %in% colnames(cdX)) {
                as.character(cdX[[rc]])
            } else {
                rep("", n)
            }
            rY <- if (rc %in% colnames(cdY)) {
                as.character(cdY[[rc]])
            } else {
                rep("", n)
            }
            out[[rc]] <- .combineReasonVec(rX, rY, tagX, tagY)
            out <- .attachAttributedCols(out, cdX, cdY, rc, tagX, tagY)
        }
    }
    out
}

.reconcileCombineColData <- function(x, y, shared, isRaw, tagX, tagY, verbose) {
    cdX <- SummarizedExperiment::colData(x)[shared, , drop = FALSE]
    cdY <- SummarizedExperiment::colData(y)[shared, , drop = FALSE]
    runCols <- c("injectionOrder", "batch")
    exCols <- c("excluded", "excludedReason", "keptReason")
    allCols <- union(colnames(cdX), colnames(cdY))
    qcCols <- allCols[.isModeQCCol(allCols)]
    bioCommon <- setdiff(
        intersect(colnames(cdX), colnames(cdY)),
        c(runCols, exCols, qcCols)
    )
    .checkBioColData(cdX, cdY, bioCommon)
    droppedRun <- .checkSeparateRunCols(
        cdX, cdY, intersect(runCols, allCols), isRaw
    )
    skipCols <- c(droppedRun, exCols, qcCols)
    out <- cdX[, setdiff(colnames(cdX), skipCols), drop = FALSE]
    for (col in setdiff(colnames(cdY), c(colnames(cdX), skipCols))) {
        out[[col]] <- cdY[[col]]
    }
    perMode <- c(
        droppedRun, qcCols,
        intersect(c("excludedReason", "keptReason"), allCols)
    )
    .checkAttributedCollisions(
        union(colnames(out), allCols),
        .attributedColNames(cdX, cdY, perMode, tagX, tagY)
    )
    out <- .attachAttributedCols(
        out, cdX, cdY, c(droppedRun, qcCols), tagX, tagY
    )
    out <- .reconcileExcludedCols(out, cdX, cdY, length(shared), tagX, tagY)
    if (length(droppedRun) > 0L) {
        .mastroInform(
            c("i" = .cliLiteral(sprintf(
                paste(
                    "Separate-run column(s) %s differed across modes; the",
                    "shared name was omitted and per-mode columns were kept."
                ),
                .formatExamples(droppedRun)
            ))),
            verbose = verbose
        )
    }
    list(colData = out, droppedRun = droppedRun)
}

.typedEmptyTabular <- function(tmplCol, n, asS4) {
    if (ncol(tmplCol) == 0L) {
        if (asS4) {
            return(S4Vectors::make_zero_col_DFrame(n))
        }
        return(data.frame(row.names = seq_len(n)))
    }
    cols <- lapply(colnames(tmplCol), function(cn) {
        .typedEmptyColumn(tmplCol[[cn]], n, cn)
    })
    names(cols) <- colnames(tmplCol)
    if (asS4) {
        return(do.call(S4Vectors::DataFrame, cols))
    }
    as.data.frame(cols, stringsAsFactors = FALSE, check.names = FALSE)
}

.typedEmptyColumn <- function(tmplCol, n, colName = "") {
    if (identical(colName, "excluded")) {
        return(rep(FALSE, n))
    }
    if (colName %in% .emptyStringMetaCols) {
        return(rep("", n))
    }
    if (methods::is(tmplCol, "DataFrame")) {
        return(.typedEmptyTabular(tmplCol, n, asS4 = TRUE))
    }
    if (is.data.frame(tmplCol)) {
        return(.typedEmptyTabular(tmplCol, n, asS4 = FALSE))
    }
    if (is.matrix(tmplCol)) {
        m <- matrix(tmplCol[NA_integer_], nrow = n, ncol = ncol(tmplCol))
        colnames(m) <- colnames(tmplCol)
        return(m)
    }
    if (is.list(tmplCol)) {
        return(vector("list", n))
    }
    if (is.raw(tmplCol)) {
        return(raw(n))
    }
    tmplCol[rep(NA_integer_, n)]
}

.padMissingCols <- function(df, allCols, template) {
    n <- nrow(df)
    for (col in setdiff(allCols, colnames(df))) {
        df[[col]] <- .typedEmptyColumn(template[[col]], n, col)
    }
    df[, allCols, drop = FALSE]
}

## `rowData$originalFeatureId` holds the IDs a prefix replaces. An existing
## column is kept when it already holds them, and stops the call otherwise:
## the original IDs would be stored nowhere.
.setOriginalIds <- function(rd, ids, label) {
    if (!"originalFeatureId" %in% colnames(rd)) {
        rd$originalFeatureId <- ids
        return(rd)
    }
    if (identical(as.character(rd$originalFeatureId), as.character(ids))) {
        return(rd)
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "The %s metadata already has a column",
                    "`originalFeatureId` that does not hold the %s IDs."
                ),
                label, label
            )),
            "x" = paste(
                "{.fn combineIonModes} prefixes the IDs with the ion mode",
                "and keeps the original IDs in this column; it would",
                "overwrite the existing values."
            ),
            "i" = "Rename the column in the objects before combining them."
        ),
        class = "mastro_error_input"
    )
}

.applyModePrefix <- function(rdX, rdY, idX, idY, label, nOverlap, verbose) {
    rdX <- .setOriginalIds(rdX, idX, label)
    rdY <- .setOriginalIds(rdY, idY, label)
    idX <- paste0(.modeTag(rdX$ionMode), "_", idX)
    idY <- paste0(.modeTag(rdY$ionMode), "_", idY)
    if (anyDuplicated(c(idX, idY))) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Prefixed %s IDs are still not unique.", label
            )),
            class = "mastro_error_input"
        )
    }
    .mastroInform(
        c("i" = .cliLiteral(sprintf(
            paste(
                "Prefixed %s IDs with `pos_`/`neg_` (%d colliding IDs;",
                "original IDs kept in `rowData$originalFeatureId`)."
            ),
            label, nOverlap
        ))),
        verbose = verbose
    )
    list(rdX = rdX, rdY = rdY, idX = idX, idY = idY)
}

.applySingleModePrefix <- function(sl, label, verbose) {
    rd <- .setOriginalIds(sl$rd, sl$ids, label)
    ids <- paste0(.modeTag(rd$ionMode), "_", sl$ids)
    rownames(sl$mat) <- ids
    if (!is.null(sl$rawMat)) {
        rownames(sl$rawMat) <- ids
    }
    rownames(rd) <- ids
    .mastroInform(
        c("i" = .cliLiteral(sprintf(
            paste(
                "Prefixed single-mode %s IDs with `pos_`/`neg_`",
                "(original IDs kept in `rowData$originalFeatureId`)."
            ),
            label
        ))),
        verbose = verbose
    )
    list(mat = sl$mat, rawMat = sl$rawMat, rd = rd, ids = ids)
}

.bindFeatureMeta <- function(rdX, rdY, idX, idY, prefix, label, verbose) {
    rdX <- rdX[, setdiff(colnames(rdX), "mastroResults"), drop = FALSE]
    rdY <- rdY[, setdiff(colnames(rdY), "mastroResults"), drop = FALSE]
    origX <- idX
    origY <- idY
    overlap <- intersect(idX, idY)
    if (isFALSE(prefix) && length(overlap) > 0L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Duplicate %s IDs across modes (%d shared, e.g. %s).",
                    label, length(overlap), .formatExamples(overlap)
                )),
                "i" = paste(
                    "Use {.code prefix = NULL} (auto-prefix on collision)",
                    "or {.code prefix = TRUE}."
                )
            ),
            class = "mastro_error_input"
        )
    }
    doPrefix <- isTRUE(prefix) || (is.null(prefix) && length(overlap) > 0L)
    if (doPrefix) {
        p <- .applyModePrefix(
            rdX, rdY, idX, idY, label, length(overlap), verbose
        )
        rdX <- p$rdX
        rdY <- p$rdY
        idX <- p$idX
        idY <- p$idY
    }
    allCols <- union(colnames(rdX), colnames(rdY))
    rdX <- .padMissingCols(rdX, allCols, rdY)
    rdY <- .padMissingCols(rdY, allCols, rdX)
    rd <- rbind(rdX, rdY)
    rownames(rd) <- c(idX, idY)
    list(
        rowData = rd,
        ids = c(idX, idY),
        prefixed = doPrefix,
        idMapX = stats::setNames(idX, origX),
        idMapY = stats::setNames(idY, origY)
    )
}

.filterISByMode <- function(isExp, modeFallback, label, verbose) {
    rd <- SummarizedExperiment::rowData(isExp)
    if (!"ionMode" %in% colnames(rd)) {
        if (length(modeFallback) == 1L) {
            rd$ionMode <- rep(modeFallback, nrow(rd))
        }
        return(list(keep = seq_len(nrow(isExp)), rd = rd))
    }
    isModes <- as.character(rd$ionMode)
    if (all(is.na(isModes)) && length(modeFallback) == 1L) {
        rd$ionMode <- rep(modeFallback, nrow(rd))
        return(list(keep = seq_len(nrow(isExp)), rd = rd))
    }
    if (!any(is.na(isModes) | !isModes %in% modeFallback)) {
        return(list(keep = seq_len(nrow(isExp)), rd = rd))
    }
    keep <- which(!is.na(isModes) & isModes %in% modeFallback)
    .mastroInform(
        c("i" = .cliLiteral(sprintf(
            "Filtered %d standard(s) on `%s` outside mode %s (%d retained).",
            nrow(isExp) - length(keep), label,
            paste(modeFallback, collapse = "/"), length(keep)
        ))),
        verbose = verbose
    )
    if (length(keep) == 0L) {
        return(NULL)
    }
    list(keep = keep, rd = rd[keep, , drop = FALSE])
}

.sliceOneIS <- function(
    isExp, layNm, shared, modeFallback, label, verbose, rawNm = NULL
) {
    an <- SummarizedExperiment::assayNames(isExp)
    needRaw <- !is.null(rawNm)
    req <- if (needRaw) unique(c(rawNm, layNm)) else layNm
    miss <- setdiff(req, an)
    if (length(miss) > 0L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Internal standards on `%s` lack assay \"%s\".",
                    label, miss[1L]
                )),
                "x" = paste(
                    "Copying another internal-standard assay would mix",
                    "incompatible units under the combined layer name."
                ),
                "i" = .cliLiteral(sprintf(
                    paste(
                        "Available internal-standard assay(s) on `%s`: %s.",
                        "Provide the matching layer or drop `altExp` first."
                    ),
                    label, .formatExamples(an)
                ))
            ),
            class = "mastro_error_input"
        )
    }
    flt <- .filterISByMode(isExp, modeFallback, label, verbose)
    if (is.null(flt)) {
        return(NULL)
    }
    mat <- as.matrix(SummarizedExperiment::assay(isExp, layNm))[
        flt$keep, shared, drop = FALSE
    ]
    rawMat <- if (needRaw) {
        as.matrix(SummarizedExperiment::assay(isExp, rawNm))[
            flt$keep, shared, drop = FALSE
        ]
    } else {
        NULL
    }
    list(mat = mat, rawMat = rawMat, rd = flt$rd, ids = rownames(mat))
}

.buildISAssays <- function(mat, rawMat, outName, rawOutName = NULL) {
    if (!is.null(rawOutName)) {
        return(stats::setNames(list(rawMat, mat), c(rawOutName, outName)))
    }
    stats::setNames(list(mat), outName)
}

.maybeSliceIS <- function(
    isExp, layNm, shared, modeFallback, label, verbose, rawNm
) {
    if (is.null(isExp)) {
        return(NULL)
    }
    .sliceOneIS(isExp, layNm, shared, modeFallback, label, verbose, rawNm)
}

.singleModeISResult <- function(sl, missingMode, outName, rawOut, prefix,
                                verbose) {
    if (isTRUE(prefix)) {
        sl <- .applySingleModePrefix(sl, "internal standard", verbose)
    }
    .mastroInform(
        c("i" = .cliLiteral(sprintf(
            paste(
                "Internal standards are present for one mode only;",
                "%s-mode features have no internal standards."
            ),
            paste(missingMode, collapse = "/")
        ))),
        verbose = verbose
    )
    SummarizedExperiment::SummarizedExperiment(
        assays = .buildISAssays(sl$mat, sl$rawMat, outName, rawOut),
        rowData = sl$rd
    )
}

.combineInternalStandards <- function(
    x, y, lInfo, rawInfo, shared, modeX, modeY, prefix, verbose
) {
    rawNmX <- if (!is.null(rawInfo)) rawInfo$x$name else NULL
    rawNmY <- if (!is.null(rawInfo)) rawInfo$y$name else NULL
    rawOut <- if (!is.null(rawInfo)) rawInfo$outName else NULL
    slX <- .maybeSliceIS(
        .internalStandardsOf(x), lInfo$x$name, shared, modeX, "x", verbose,
        rawNmX
    )
    slY <- .maybeSliceIS(
        .internalStandardsOf(y), lInfo$y$name, shared, modeY, "y", verbose,
        rawNmY
    )
    if (is.null(slX) && is.null(slY)) {
        return(NULL)
    }
    if (is.null(slX) || is.null(slY)) {
        sl <- if (!is.null(slX)) slX else slY
        missingMode <- if (!is.null(slX)) modeY else modeX
        return(.singleModeISResult(
            sl, missingMode, lInfo$outName, rawOut, prefix, verbose
        ))
    }
    meta <- .bindFeatureMeta(
        slX$rd, slY$rd, slX$ids, slY$ids, prefix, "internal standard", verbose
    )
    mat <- rbind(slX$mat, slY$mat)
    rownames(mat) <- meta$ids
    rawMat <- if (!is.null(rawOut)) {
        rmat <- rbind(slX$rawMat, slY$rawMat)
        rownames(rmat) <- meta$ids
        rmat
    } else {
        NULL
    }
    SummarizedExperiment::SummarizedExperiment(
        assays = .buildISAssays(mat, rawMat, lInfo$outName, rawOut),
        rowData = meta$rowData
    )
}

.checkPrefixArg <- function(prefix) {
    isFlag <- is.logical(prefix) && length(prefix) == 1L && !is.na(prefix)
    if (!is.null(prefix) && !isFlag) {
        .mastroAbort(
            "{.arg prefix} must be NULL, TRUE, or FALSE.",
            class = "mastro_error_input"
        )
    }
}

.combinedPlatform <- function(x, y) {
    pX <- S4Vectors::metadata(x)$mastroRecord$platform
    pY <- S4Vectors::metadata(y)$mastroRecord$platform
    if (is.null(pX)) return(pY)
    if (is.null(pY)) return(pX)
    if (identical(pX, pY)) pX else NULL
}

.combinedProcessedSets <- function(x, y, layX, layY, featMeta, shared) {
    psX <- S4Vectors::metadata(x)$mastroRecord$processedSets[[layX]]
    psY <- S4Vectors::metadata(y)$mastroRecord$processedSets[[layY]]
    fX <- if (is.null(psX$features)) {
        names(featMeta$idMapX)
    } else {
        intersect(as.character(psX$features), names(featMeta$idMapX))
    }
    fY <- if (is.null(psY$features)) {
        names(featMeta$idMapY)
    } else {
        intersect(as.character(psY$features), names(featMeta$idMapY))
    }
    sX <- if (is.null(psX$samples)) colnames(x) else as.character(psX$samples)
    sY <- if (is.null(psY$samples)) colnames(y) else as.character(psY$samples)
    list(
        features = c(
            unname(featMeta$idMapX[fX]),
            unname(featMeta$idMapY[fY])
        ),
        samples = intersect(shared, intersect(sX, sY))
    )
}

.combinedNamedExclusions <- function(x, y, featMeta) {
    exX <- intersect(.setAsideByName(x), names(featMeta$idMapX))
    exY <- intersect(.setAsideByName(y), names(featMeta$idMapY))
    unique(c(
        unname(featMeta$idMapX[exX]),
        unname(featMeta$idMapY[exY])
    ))
}

.populateCombineProvenance <- function(
    rec, x, y, chk, lInfo, rawInfo, sInfo, cdInfo, featMeta, nX, nY, samples
) {
    mNames <- c(
        paste(chk$modeX, collapse = "/"),
        paste(chk$modeY, collapse = "/")
    )
    histX <- .summarizeSourceHistory(x, lInfo$x$full, lInfo$x$name)
    histY <- .summarizeSourceHistory(y, lInfo$y$full, lInfo$y$name)
    inhFilters <- c(
        if (length(histX$labelFilters) > 0L) {
            paste0(mNames[1L], ": ", histX$labelFilters)
        },
        if (length(histY$labelFilters) > 0L) {
            paste0(mNames[2L], ": ", histY$labelFilters)
        }
    )
    inhNamedEx <- .combinedNamedExclusions(x, y, featMeta)
    rec$provenance[[1L]]$parameters <- list(
        modes = c(chk$modeX, chk$modeY),
        sourceLayers = stats::setNames(c(lInfo$x$name, lInfo$y$name), mNames),
        samples = samples,
        prefixed = featMeta$prefixed,
        stage = if (lInfo$isRaw) "raw" else "postPretreatment",
        scaleSetter = lInfo$setter,
        carriedRaw = !is.null(rawInfo)
    )
    rec$provenance[[1L]]$learned <- c(
        .extractSetterLearned(
            x, lInfo$x$full, lInfo$x$name, chk$modeX, sInfo$shared
        ),
        .extractSetterLearned(
            y, lInfo$y$full, lInfo$y$name, chk$modeY, sInfo$shared
        )
    )
    rec$provenance[[1L]]$diagnostics <- list(
        nFeaturesByMode = stats::setNames(c(nX, nY), mNames),
        nSharedSamples = length(sInfo$shared),
        droppedSamplesX = sInfo$onlyX,
        droppedSamplesY = sInfo$onlyY,
        droppedRunCols = cdInfo$droppedRun,
        inheritedLabelFilters = inhFilters,
        inheritedNamedExclusions = inhNamedEx,
        sourceHistories = stats::setNames(list(histX, histY), mNames)
    )
    rec
}

.buildCombineLayersTable <- function(outRow, lInfo, rawInfo) {
    outRow$usesLabels <- lInfo$usesLabels
    outRow$invalidOrder <- lInfo$invalidOrder
    outRow$scaleSetter <- lInfo$setter
    if (is.null(rawInfo)) {
        return(outRow)
    }
    rawBase <- if (is.null(rawInfo$logBase)) {
        NA_real_
    } else {
        as.numeric(rawInfo$logBase)
    }
    rawRow <- data.frame(
        name = rawInfo$outName,
        parent = NA_character_,
        sequence = 1L,
        step = "import",
        method = "imported",
        scale = rawInfo$scale,
        steps = paste(unique(as.character(rawInfo$steps)), collapse = ";"),
        usesLabels = rawInfo$usesLabels,
        invalidOrder = rawInfo$invalidOrder,
        logBase = rawBase,
        scaleSetter = rawInfo$setter,
        stringsAsFactors = FALSE
    )
    outRow$sequence <- 2L
    tbl <- rbind(rawRow, outRow)
    rownames(tbl) <- NULL
    tbl
}

.buildCombineAssays <- function(
    x, y, lInfo, rawInfo, combMat, shared, featIds
) {
    valStatus <- .stackValueStatus(x, y, shared, featIds)
    if (is.null(rawInfo)) {
        return(stats::setNames(
            list(combMat, valStatus),
            c(lInfo$outName, .valueStatusName)
        ))
    }
    rawX <- as.matrix(SummarizedExperiment::assay(x, rawInfo$x$name))[
        , shared, drop = FALSE
    ]
    rawY <- as.matrix(SummarizedExperiment::assay(y, rawInfo$y$name))[
        , shared, drop = FALSE
    ]
    combRaw <- rbind(rawX, rawY)
    rownames(combRaw) <- featIds
    stats::setNames(
        list(combRaw, combMat, valStatus),
        c(rawInfo$outName, lInfo$outName, .valueStatusName)
    )
}

.combinedQCOwnedColumns <- function(x, y, out, chk) {
    ownX <- .qcOwnedColumns(x)
    ownY <- .qcOwnedColumns(y)
    rdCols <- colnames(SummarizedExperiment::rowData(out))
    cdCols <- colnames(SummarizedExperiment::colData(out))
    userFeatX <- setdiff(
        colnames(SummarizedExperiment::rowData(x)), ownX$features
    )
    userFeatY <- setdiff(
        colnames(SummarizedExperiment::rowData(y)), ownY$features
    )
    featOwned <- setdiff(
        intersect(union(ownX$features, ownY$features), rdCols),
        union(userFeatX, userFeatY)
    )
    tagX <- paste(.modeTag(chk$modeX), collapse = "_")
    tagY <- paste(.modeTag(chk$modeY), collapse = "_")
    mapSample <- function(cols, tag) {
        if (length(cols) == 0L) {
            return(character())
        }
        ifelse(.isModeQCCol(cols), paste0(cols, "_", tag), cols)
    }
    userSampX <- mapSample(
        setdiff(colnames(SummarizedExperiment::colData(x)), ownX$samples),
        tagX
    )
    userSampY <- mapSample(
        setdiff(colnames(SummarizedExperiment::colData(y)), ownY$samples),
        tagY
    )
    sampOwned <- setdiff(
        intersect(
            union(mapSample(ownX$samples, tagX), mapSample(ownY$samples, tagY)),
            cdCols
        ),
        union(userSampX, userSampY)
    )
    if (length(featOwned) == 0L && length(sampOwned) == 0L) {
        return(NULL)
    }
    list(features = featOwned, samples = sampOwned)
}

.combinedQCUsedGroupLabels <- function(x, y) {
    hasGrp <- function(obj) {
        rec <- S4Vectors::metadata(obj)$mastroRecord
        isTRUE(rec$results$qcMetrics$value$usedGroupLabels) ||
            isTRUE(rec$qcUsedGroupLabels)
    }
    hasGrp(x) || hasGrp(y)
}

.finalizeCombineRecord <- function(
    out, x, y, chk, lInfo, rawInfo, sInfo, cdInfo, featMeta, nX, nY, samples
) {
    missEnc <- S4Vectors::metadata(x)$mastroRecord$missingEncoding
    if (is.null(missEnc)) {
        missEnc <- "NA"
    }
    out <- .initializeMastroRecord(
        out,
        layerNames = lInfo$outName,
        scale = lInfo$scale,
        steps = lInfo$steps,
        missingAs = missEnc,
        platform = .combinedPlatform(x, y),
        verb = "combineIonModes",
        logBase = lInfo$logBase
    )
    rec <- S4Vectors::metadata(out)$mastroRecord
    rec$layers <- .buildCombineLayersTable(rec$layers, lInfo, rawInfo)
    outPS <- .combinedProcessedSets(
        x, y, lInfo$x$name, lInfo$y$name, featMeta, sInfo$shared
    )
    rec$processedSets <- if (!is.null(rawInfo)) {
        rawPS <- .combinedProcessedSets(
            x, y, rawInfo$x$name, rawInfo$y$name, featMeta, sInfo$shared
        )
        stats::setNames(
            list(rawPS, outPS), c(rawInfo$outName, lInfo$outName)
        )
    } else {
        stats::setNames(list(outPS), lInfo$outName)
    }
    rec <- .populateCombineProvenance(
        rec, x, y, chk, lInfo, rawInfo, sInfo, cdInfo, featMeta, nX, nY,
        samples
    )
    qcOwned <- .combinedQCOwnedColumns(x, y, out, chk)
    if (!is.null(qcOwned)) {
        rec$qcOwnedColumns <- qcOwned
    }
    if (.combinedQCUsedGroupLabels(x, y)) {
        rec$qcUsedGroupLabels <- TRUE
    }
    S4Vectors::metadata(out)$mastroRecord <- rec
    out
}

#' Combine positive- and negative-mode MastroExperiment objects
#'
#' Combines two `MastroExperiment` objects from opposite ion modes
#' (`"positive"` and `"negative"`) into one object with a clean provenance
#' record and aligned sample metadata. Internal standards are combined in
#' `altExp(x, "internal_standards")`.
#'
#' Two workflows are supported (Brix et al. 2024; Klåvus et al. 2020).
#' - Polarity-switching (same injection): combine raw imports when both
#'   modes share identical `injectionOrder` and `batch`. Downstream
#'   pretreatment steps compute per-sample factors separately for each
#'   `ionMode`. This covers `correctDrift()`, `correctBatch()`,
#'   `normalizeSamples()`, `transformValues()`, and internal-standard
#'   methods.
#' - Separate LC-MS runs (different injection orders or batches): run QC,
#'   drift/batch correction, and normalization independently on each mode's
#'   object, then call `combineIonModes()` on the compatible processed
#'   layers before downstream statistics, multivariate models, or robustness
#'   analysis. Raw objects with mismatched or one-sided `injectionOrder` or
#'   `batch` are refused so separate-run drift/batch profiles are never
#'   mixed.
#'
#' Each mode's imported root layer is identified by its role in the layer
#' registry (`step == "import"`, `parent = NA`) rather than by the literal
#' name `"raw"`. Assays imported under custom names (such as `"intensity"`
#' or `"values"`) therefore work without renaming. Combining the two
#' imported root layers requires no extra carried layer. When combining a
#' processed (non-root) layer, `combineIonModes()` also carries each mode's
#' imported root layer (and matching internal-standard assay when present)
#' alongside the stacked `valueStatus()` cell record so `testDetection()`
#' reads original detection status on the combined object. When both modes
#' share the same imported root layer name, the carried layer keeps that
#' name. When the two names differ, the carried layer is named `"raw"` (or
#' the next free suffixed name such as `"raw2"` if that name collides with
#' the combined target layer name). The combined target layer stays the
#' newest (active) layer for downstream verbs such as `testContrast()` and
#' `fitPCA()`. If either mode lacks an imported root layer
#' (`step == "import"`) or their imported root layers are incompatible (for
#' example, `"linear"` vs `"log"` scale, mismatched `logBase`, or different
#' upstream steps), the
#' call stops rather than silently dropping detection metadata.
#'
#' @param x,y Two `MastroExperiment` objects holding disjoint `rowData$ionMode`
#'     values (`"positive"` and `"negative"`).
#' @param layer Optional character vector of length 1 (same layer name in both
#'     objects) or length 2 (`c(layerX, layerY)`). `NULL` (default) selects the
#'     newest kept layer of each object. Both layers must share the same value
#'     scale, logarithm base, scale-setting transformation, normalization
#'     state, drift-correction state, batch-correction state, imputation
#'     state, and feature-scaling state/method, whether the step made the
#'     layer or an earlier one. Layers normalized by different methods are
#'     accepted. A layer that went through `correctDrift(method = "none")`
#'     counts as drift-corrected.
#' @param samples Character scalar: `"exact"` (default; requires identical
#'     sample ID sets in both objects, reordering `y` to match `x`) or
#'     `"intersect"` (keeps only shared samples, reporting dropped IDs).
#' @param prefix Optional logical scalar controlling `pos_`/`neg_` feature-ID
#'     prefixing. `NULL` (default) prefixes only when feature IDs collide
#'     across modes (storing original IDs in `rowData$originalFeatureId`).
#'     `TRUE` always prefixes (including single-mode internal standards), and
#'     `FALSE` refuses colliding feature IDs. An existing `originalFeatureId`
#'     column is kept when it holds the IDs being prefixed; any other such
#'     column stops the call.
#' @inheritParams mastroParams
#'
#' @return A validated `MastroExperiment` with combined features, a stacked
#'     `valueStatus()` cell record, reconciled sample metadata, combined
#'     internal standards (when present), preserved transformation metadata
#'     and per-mode learned parameters, inherited label-aware filtering
#'     provenance, and a `"combineIonModes"` provenance entry. When combining a
#'     processed layer, both the imported root layer and the combined target
#'     layer are carried, with the combined target layer as the newest active
#'     layer. Mode-specific QC metrics and differing run-order columns are
#'     attributed per mode via `_pos` and `_neg`. Per-mode statistical
#'     results (`results(x)`, `rowData(x)$mastroResults`) are not carried
#'     forward so multiple-testing adjustments are always recomputed jointly
#'     on the combined feature set. A metabolite seen in both ion modes enters
#'     the combined table twice; count discoveries by metabolite rather than by
#'     feature when reporting.
#'
#' @section What it needs:
#' - Two validated `MastroExperiment` objects with `rowData$ionMode` recorded
#'   and disjoint across `x` and `y`.
#' - Compatible layer scales, bases, transformations, normalization state
#'   (the methods may differ), drift-correction state (`method = "none"`
#'   counts as corrected), batch-correction state, imputation state, and
#'   scaling state, plus exact matches on biological `colData` across shared
#'   samples.
#' - A registered imported root layer (`step == "import"`) on both `x` and
#'   `y`. When combining a non-root layer, both imported root layers must
#'   have compatible value scale, logarithm base, scale-setting
#'   transformation, and declared upstream steps (and matching
#'   imported-root internal-standard assays when internal standards are
#'   present).
#' - No `colData` column may already share a per-mode output name that the
#'   call writes. Examples include `batch_pos`, `sampleDetectionRate_neg`,
#'   `excludedReason_pos`, and `sampleISDeviation_pos`; any collision stops
#'   the call, which never overwrites a column. QC columns and exclusion
#'   reasons are written once per mode in every case, run columns
#'   (`injectionOrder`, `batch`) only when they differ between the modes.
#'
#' @references
#' Brix F et al. (2024) Evaluating the effect of data merging and
#' postacquisition normalization on statistical analysis of untargeted
#' high-resolution mass spectrometry based urinary metabolomics data.
#' *Anal Chem* 96(1):33-40. \doi{10.1021/acs.analchem.3c01380}
#'
#' Klåvus A et al. (2020) "notame": workflow for non-targeted LC-MS metabolic
#' profiling. *Metabolites* 10(4):135. \doi{10.3390/metabo10040135}
#'
#' @family object
#' @seealso `MastroExperiment()`, `readMsdial()`, `readMzmine()`,
#'     `readMetaboanalyst()`, `checkData()`, `normalizeSamples()`,
#'     `testDetection()`, `valueStatus()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData(includeIS = FALSE)
#' rd <- SummarizedExperiment::rowData(ex)
#' pos <- ex[rd$ionMode == "positive", ]
#' neg <- ex[rd$ionMode == "negative", ]
#' combined <- combineIonModes(pos, neg, verbose = FALSE)
#' table(SummarizedExperiment::rowData(combined)$ionMode)
combineIonModes <- function(
    x,
    y,
    layer = NULL,
    samples = "exact",
    prefix = NULL,
    verbose = TRUE
) {
    .checkPrefixArg(prefix)
    chk <- .checkCombineInputs(x, y)
    x <- chk$x
    y <- chk$y
    lInfo <- .resolveCombineLayers(x, y, layer)
    rawInfo <- .resolveCombineRaw(x, y, lInfo)
    sInfo <- .alignCombineSamples(x, y, samples)
    tagX <- paste(.modeTag(chk$modeX), collapse = "_")
    tagY <- paste(.modeTag(chk$modeY), collapse = "_")
    cdInfo <- .reconcileCombineColData(
        x, y, sInfo$shared, lInfo$isRaw, tagX, tagY, verbose
    )

    matX <- as.matrix(SummarizedExperiment::assay(x, lInfo$x$name))[
        , sInfo$shared, drop = FALSE
    ]
    matY <- as.matrix(SummarizedExperiment::assay(y, lInfo$y$name))[
        , sInfo$shared, drop = FALSE
    ]
    featMeta <- .bindFeatureMeta(
        SummarizedExperiment::rowData(x), SummarizedExperiment::rowData(y),
        rownames(matX), rownames(matY), prefix, "feature", verbose
    )
    combMat <- rbind(matX, matY)
    rownames(combMat) <- featMeta$ids

    isExp <- .combineInternalStandards(
        x, y, lInfo, rawInfo, sInfo$shared, chk$modeX, chk$modeY, prefix,
        verbose
    )
    assayList <- .buildCombineAssays(
        x, y, lInfo, rawInfo, combMat, sInfo$shared, featMeta$ids
    )
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = assayList,
        rowData = featMeta$rowData,
        colData = cdInfo$colData
    )
    if (!is.null(isExp)) {
        SingleCellExperiment::altExp(sce, "internal_standards") <- isExp
    }
    .validateMastro(sce)
    out <- .finalizeCombineRecord(
        methods::new("MastroExperiment", sce), x, y, chk, lInfo, rawInfo,
        sInfo, cdInfo, featMeta, nrow(matX), nrow(matY), samples
    )
    .mastroInform(
        c("v" = .cliLiteral(sprintf(
            paste(
                "Combined %d (%s) and %d (%s) features into %d features x",
                "%d samples (layer \"%s\", scale \"%s\")."
            ),
            nrow(matX), paste(chk$modeX, collapse = "/"),
            nrow(matY), paste(chk$modeY, collapse = "/"),
            nrow(combMat), ncol(combMat), lInfo$outName, lInfo$scale
        ))),
        verbose = verbose
    )
    out
}
