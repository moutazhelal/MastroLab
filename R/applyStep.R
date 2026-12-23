#' @include preflight.R
#' @include registry.R
NULL

## Shared execution helper (.applyStep) running pure workers on active slices,
## handling per-ion-mode calculations, keeping internal standards in step
## across all five IS modes, and recording layer state and provenance.

## Runs `expr` with a local seed and leaves the caller's random-number state
## as it was (and removes `.Random.seed` again when none existed before).
.withLocalSeed <- function(seed, expr) {
    if (is.null(seed)) {
        return(force(expr))
    }
    withr::with_seed(as.integer(seed), expr)
}

## A column the user names must exist: falling back to another column, or to
## "one batch", would change what was asked without saying so. The default
## names may be absent.
.checkNamedColumn <- function(cd, colName, argName, defaultName) {
    if (is.null(colName) || identical(colName, defaultName)) {
        return(invisible(NULL))
    }
    isName <- is.character(colName) && length(colName) == 1L &&
        !is.na(colName)
    if (!isName || !colName %in% colnames(cd)) {
        .mastroAbort(c(
            "{.arg {argName}} names a column missing from {.code colData(x)}.",
            "x" = "Column {.val {colName}} was not found.",
            "i" = "Columns in {.code colData(x)}: {.val {colnames(cd)}}."
        ))
    }
    invisible(NULL)
}

.buildSampleContext <- function(
    x, actSamp, batchCol = "batch", groupCol = NULL, qcSamples = NULL
) {
    cd <- SummarizedExperiment::colData(x)
    nAct <- sum(actSamp)
    .checkNamedColumn(cd, batchCol, "batch", "batch")
    .checkNamedColumn(cd, groupCol, "group", "group")
    inj <- if ("injectionOrder" %in% colnames(cd)) {
        as.numeric(cd$injectionOrder[actSamp])
    } else {
        NULL
    }
    bat <- if (!is.null(batchCol) && batchCol %in% colnames(cd)) {
        as.character(cd[[batchCol]][actSamp])
    } else {
        rep("1", nAct)
    }
    grp <- if (!is.null(groupCol) && groupCol %in% colnames(cd)) {
        as.character(cd[[groupCol]][actSamp])
    } else {
        NULL
    }
    list(
        injectionOrder = inj,
        batchVec = bat,
        groupVec = grp,
        sampleRoles = .sampleRoles(x)[actSamp],
        studyMask = .selectSampleMask(
            x, "study", qcSamples = qcSamples
        )[actSamp]
    )
}

## TRUE when the log-scale form of `spec` gives the same values in every
## log base (registry field `logFormBase`): it runs on a layer whose base is
## not recorded and skips only the diagnostics that need the base. A caller
## that does not say which method runs (`spec = NULL`) counts as needing it.
.isBaseFreeLogForm <- function(spec) {
    identical(spec$logFormBase, "free")
}

## TRUE when `worker` would be given the log base of layer `from` (a `logBase`
## formal, on a log or log-ratio layer), the layer records none, and the
## method's values depend on it. The verb then refuses (`.workerLogBase()`,
## `.checkImputeLogBase()`) and `listMethods()` lists the method as
## unavailable (`.listingAvailability()`): one rule for both.
.needsUnrecordedLogBase <- function(full, from, worker, spec = NULL) {
    if (!"logBase" %in% names(formals(worker))) {
        return(FALSE)
    }
    idx <- match(from, full$name)
    if (is.na(idx) || !full$scale[idx] %in% .logLikeScales) {
        return(FALSE)
    }
    is.na(full$logBase[idx]) && !.isBaseFreeLogForm(spec)
}

## The log base of layer `from`, for a worker that asks for it (a `logBase`
## formal). NULL when the worker does not ask or the layer is not on a log
## scale; `NA` when the base is not recorded and `spec`'s log-scale values do
## not depend on it. Stops when they do: the refusal comes before the worker
## runs because the workers do not all refuse an unknown base (several return
## all-NA values).
.workerLogBase <- function(x, from, worker, spec = NULL) {
    if (!"logBase" %in% names(formals(worker))) {
        return(NULL)
    }
    full <- .fullLayerTable(x)
    idx <- match(from, full$name)
    if (is.na(idx) || !full$scale[idx] %in% .logLikeScales) {
        return(NULL)
    }
    if (.needsUnrecordedLogBase(full, from, worker, spec)) {
        .abortUnrecordedLogBase(full, from)
    }
    full$logBase[idx]
}

## Said once, in a message and in the step's log record, when a base-free
## log form ran on a layer whose base is not recorded (`NA` from
## `.workerLogBase()`); NULL otherwise.
.unknownBaseNote <- function(x, spec, resolved, workerRes) {
    base <- workerRes$logBase
    if (length(base) != 1L || !is.na(base)) {
        return(NULL)
    }
    full <- .fullLayerTable(x)
    note <- paste(
        sprintf("%s is not recorded.", .baseLayerPhrase(resolved$layer)),
        sprintf(
            paste(
                "The log-scale form of %s gives the same values in every",
                "base, so it ran; the diagnostics that need the base",
                "(symmetry factors) were not computed."
            ),
            spec$label
        )
    )
    origin <- .logOriginRow(full, resolved$layer)
    if (!origin$step %in% .validSteps) {
        note <- paste(note, .logBaseAdvice(origin)$fix)
    }
    note
}

## "The log base of layer ...", never naming a multiverse's internal layer.
.baseLayerPhrase <- function(from) {
    if (startsWith(from, ".pStep_")) {
        return("The log base of the layer this step reads")
    }
    sprintf("The log base of layer \"%s\"", from)
}

## Why the base is unknown and what to do, from the layer where the log scale
## began (`.logOriginRow()`). A layer the user imported or declared: declare
## its base (`.logBaseAdvice()`; the layers made from it take it over). A log
## scale a MastroLab step made without one base (VSN): that step records
## none, so run this step before it or choose a method that does not need the
## base; `declareLayer()` is never offered on a layer the package made (inside
## a multiverse it is an internal ".pStep_n" layer, which is not named).
.unrecordedLogBaseAdvice <- function(origin, from) {
    if (!origin$step %in% .validSteps) {
        advice <- .logBaseAdvice(origin)
        if (!identical(origin$name, from)) {
            advice$why <- sprintf(
                paste(
                    "Its log scale comes from layer \"%s\", whose base was",
                    "not given when it was declared or imported."
                ),
                origin$name
            )
        }
        return(advice)
    }
    verbName <- unname(.stepToVerbMap[origin$step])
    list(
        why = sprintf(
            paste(
                "Its values come from `%s(method = \"%s\")`, which records",
                "no log base."
            ),
            verbName, origin$method
        ),
        fix = sprintf(
            paste(
                "Run this step on a layer made before `%s()`, or choose a",
                "method that does not need the base."
            ),
            verbName
        )
    )
}

.abortUnrecordedLogBase <- function(full, from) {
    advice <- .unrecordedLogBaseAdvice(.logOriginRow(full, from), from)
    .mastroAbort(
        c(
            .cliLiteral(paste(.baseLayerPhrase(from), "is not recorded.")),
            "x" = paste(
                "This method's log-scale form needs to know whether the",
                "values are log2, log10 or natural logs.",
                .cliLiteral(advice$why)
            ),
            "i" = .cliLiteral(advice$fix)
        ),
        class = "mastro_error_requirement"
    )
}

.invokeWorker <- function(
    worker, values, fitOn, args, isValues = NULL, ctx = list()
) {
    wFormals <- names(formals(worker))
    callArgs <- c(list(values = values, fitOn = fitOn), args)
    ctxAll <- c(list(isValues = isValues), ctx)
    for (nm in names(ctxAll)) {
        shouldAdd <- !is.null(ctxAll[[nm]]) &&
            nm %in% wFormals &&
            !nm %in% names(callArgs)
        if (shouldAdd) {
            callArgs[[nm]] <- ctxAll[[nm]]
        }
    }
    res <- do.call(worker, callArgs)
    if (is.matrix(res)) {
        return(list(values = res, factors = NULL, learned = list()))
    }
    if (is.null(res$learned)) {
        res$learned <- list()
    }
    res
}

## TRUE when `x` holds internal standards. `SingleCellExperiment::
## altExpNames()` and `altExp()` run `updateObject()`, and with it the full
## validity check, on every call. Reading the names from `int_colData()`
## avoids repeating that check on an object the verb has validated on entry
## (`.asMastro()`).
.hasInternalStandards <- function(x) {
    "internal_standards" %in%
        colnames(SingleCellExperiment::int_colData(x)$altExps)
}

## The internal standards of `x` (NULL when it has none), read once per step
## and passed down to the helpers below. The read runs SingleCellExperiment's
## checks but not MastroLab's validity method again (which reads the
## standards once more): the verb validated `x` when it received it
## (`.asMastro()`), and the setter that stores the step's standards
## (`.syncInternalStandards()`) validates the object in full.
.internalStandardsOf <- function(x) {
    if (!.hasInternalStandards(x)) {
        return(NULL)
    }
    .readStandardsUnchecked(x)
}

.extractModeIS <- function(
    x, from, sampMask, mode = NULL, isExp = .internalStandardsOf(x)
) {
    if (is.null(isExp)) {
        return(NULL)
    }
    isMat <- SummarizedExperiment::assay(isExp, from)[, sampMask, drop = FALSE]
    isRd <- SummarizedExperiment::rowData(isExp)
    if (!is.null(mode) && "ionMode" %in% colnames(isRd)) {
        keep <- as.character(isRd$ionMode) == mode
        isMat <- isMat[keep, , drop = FALSE]
    }
    isMat
}

.extractModeISClasses <- function(
    x, mode = NULL, isExp = .internalStandardsOf(x)
) {
    if (is.null(isExp)) {
        return(NULL)
    }
    isRd <- SummarizedExperiment::rowData(isExp)
    if (!"lipidClass" %in% colnames(isRd)) {
        return(NULL)
    }
    cls <- as.character(isRd$lipidClass)
    if (!is.null(mode) && "ionMode" %in% colnames(isRd)) {
        cls <- cls[as.character(isRd$ionMode) == mode]
    }
    cls
}

.runSingleModeSlice <- function(
    x, worker, from, subMat, rd, actFeat, actSamp, fitOnIdx, args,
    sampleCtx, modeVal, isExp = .internalStandardsOf(x)
) {
    isSub <- .extractModeIS(x, from, actSamp, modeVal, isExp)
    lipCls <- if ("lipidClass" %in% colnames(rd)) {
        as.character(rd$lipidClass[actFeat])
    } else {
        NULL
    }
    ctx <- c(
        sampleCtx,
        list(
            lipidClass = lipCls,
            isLipidClass = .extractModeISClasses(x, modeVal, isExp),
            ionMode = modeVal
        )
    )
    out <- .invokeWorker(worker, subMat, fitOnIdx, args, isSub, ctx = ctx)
    out$factorsByMode <- if (!is.null(out$factors) && !is.null(modeVal)) {
        stats::setNames(list(out$factors), modeVal)
    } else {
        NULL
    }
    out$learnedByMode <- if (!is.null(modeVal)) {
        stats::setNames(list(out$learned), modeVal)
    } else {
        NULL
    }
    out
}

.runWorkerByIonMode <- function(
    x, worker, spec, from, actFeat, actSamp, fitOnIdx, args, sampleCtx,
    verbose, isExp = .internalStandardsOf(x)
) {
    sampleCtx$logBase <- .workerLogBase(x, from, worker, spec)
    if ("halfMinSpec" %in% names(formals(worker))) {
        sampleCtx$halfMinSpec <- .resolveHalfMinSpec(x, from)
    }
    if ("aboveLimit" %in% names(formals(worker))) {
        sampleCtx$aboveLimit <- .aboveLimitMask(x, from, actFeat, actSamp)
    }
    fullMat <- SummarizedExperiment::assay(x, from)
    subMat <- fullMat[actFeat, actSamp, drop = FALSE]
    rd <- SummarizedExperiment::rowData(x)
    hasModes <- isTRUE(spec$perIonMode) && "ionMode" %in% colnames(rd)
    modes <- if (hasModes) {
        unique(as.character(rd$ionMode[actFeat]))
    } else {
        character()
    }
    res <- if (length(modes) <= 1L) {
        .runSingleModeSlice(
            x, worker, from, subMat, rd, actFeat, actSamp, fitOnIdx, args,
            sampleCtx, if (length(modes) == 1L) modes[1L] else NULL, isExp
        )
    } else {
        .runMultiModeLoop(
            x, worker, spec, from, subMat, rd, actFeat, actSamp, fitOnIdx,
            args, sampleCtx, modes, verbose, isExp
        )
    }
    ## The base the worker was given, for the same worker's pass on the
    ## internal standards (`.applyWorkerToIS()`).
    res$logBase <- sampleCtx$logBase
    res
}

## The worker on the features of one ion mode, with that mode's standards;
## NULL (with a classed warning) when a method that needs standards finds
## none in the mode.
.runOneIonMode <- function(
    x, worker, spec, from, subMat, mRows, m, actSamp, fitOnIdx, args,
    sampleCtx, allLip, isExp
) {
    isSub <- .extractModeIS(x, from, actSamp, m, isExp)
    needsSourceIS <- identical(spec$isMode, "source") &&
        (is.null(isSub) || nrow(isSub) == 0L)
    if (needsSourceIS) {
        if (!is.null(spec$outputScale)) {
            .mastroAbort(
                c(
                    paste(
                        "Cannot run {spec$label} ({.val {spec$id}}): no",
                        "internal standards measured in {.val {m}} mode",
                        "({sum(mRows)} features)."
                    ),
                    "x" = paste(
                        "Leaving that ion mode untransformed would mix raw",
                        "and {.val {spec$outputScale}} values in one layer."
                    ),
                    "i" = paste(
                        "Add internal standards for every active ion mode,",
                        "or pass an explicit {.arg referenceFeature}."
                    )
                ),
                class = "mastro_error_requirement"
            )
        }
        .mastroWarn(
            paste(
                "No internal standards measured in {.val {m}} mode;",
                "{sum(mRows)} {m}-mode features were left unchanged."
            ),
            class = "mastro_warning_requirement"
        )
        return(NULL)
    }
    modeCtx <- sampleCtx
    if (!is.null(modeCtx$aboveLimit)) {
        abSub <- modeCtx$aboveLimit[mRows, , drop = FALSE]
        modeCtx$aboveLimit <- if (any(abSub)) abSub else NULL
    }
    ctx <- c(
        modeCtx,
        list(
            lipidClass = if (!is.null(allLip)) allLip[mRows] else NULL,
            isLipidClass = .extractModeISClasses(x, m, isExp),
            ionMode = m
        )
    )
    .invokeWorker(
        worker, subMat[mRows, , drop = FALSE], fitOnIdx, args, isSub,
        ctx = ctx
    )
}

.runMultiModeLoop <- function(
    x, worker, spec, from, subMat, rd, actFeat, actSamp, fitOnIdx,
    args, sampleCtx, modes, verbose, isExp = .internalStandardsOf(x)
) {
    featModes <- as.character(rd$ionMode[actFeat])
    allLip <- if ("lipidClass" %in% colnames(rd)) {
        as.character(rd$lipidClass[actFeat])
    } else {
        NULL
    }
    out <- list(values = subMat, factorsByMode = list(), learned = list())
    diagByMode <- list()
    modeCounts <- character()
    for (m in modes) {
        mRows <- featModes == m
        mRes <- .runOneIonMode(
            x, worker, spec, from, subMat, mRows, m, actSamp, fitOnIdx,
            args, sampleCtx, allLip, isExp
        )
        if (is.null(mRes)) {
            next
        }
        out$values[mRows, ] <- mRes$values
        out$factorsByMode[[m]] <- mRes$factors
        out$learned[[m]] <- mRes$learned
        diagByMode[[m]] <- mRes$diagnostics
        modeCounts <- c(modeCounts, sprintf("%s (%d features)", m, sum(mRows)))
    }
    .mastroInform(
        .cliLiteral(sprintf(
            "%s computed separately per ion mode: %s.",
            spec$label, paste(modeCounts, collapse = ", ")
        )),
        verbose = verbose
    )
    byMode <- out$factorsByMode
    c(out, list(
        factors = if (length(byMode) == 1L) byMode[[1L]] else NULL,
        learnedByMode = out$learned, diagnosticsByMode = diagByMode
    ))
}

## Applies the analytes' per-sample factors to the internal standards the
## way the worker applied them: subtracted when its log-scale form ran,
## divided otherwise. Without `usedLogForm` (`NULL`), a log layer is
## subtracted for callers that do not say which form ran.
.scaleWithFactors <- function(mat, factors, scale, usedLogForm = NULL) {
    subtract <- if (is.null(usedLogForm)) {
        identical(scale, "log")
    } else {
        isTRUE(usedLogForm)
    }
    sweep(mat, 2L, factors, if (subtract) "-" else "/")
}

.applySameFactorsToIS <- function(
    isExp, isAct, workerRes, scale, usedLogForm = NULL
) {
    isRd <- SummarizedExperiment::rowData(isExp)
    byMode <- workerRes$factorsByMode
    hasModeFactors <- !is.null(byMode) && length(byMode) > 0L &&
        "ionMode" %in% colnames(isRd)
    if (hasModeFactors) {
        ## Standards of a mode without analyte factors are not processed.
        out <- isAct
        out[] <- NA_real_
        for (m in intersect(names(byMode), as.character(isRd$ionMode))) {
            mRows <- as.character(isRd$ionMode) == m
            out[mRows, ] <- .scaleWithFactors(
                isAct[mRows, , drop = FALSE], byMode[[m]], scale, usedLogForm
            )
        }
        return(out)
    }
    if (!is.null(workerRes$factors)) {
        return(.scaleWithFactors(
            isAct, workerRes$factors, scale, usedLogForm
        ))
    }
    isAct
}

.applyOneISSlice <- function(
    notes, isSlice, worker, fitOnIdx, args, ctx, modeLabel = NULL
) {
    blank <- isSlice
    blank[] <- NA_real_
    tryCatch(
        withCallingHandlers(
            .invokeWorker(worker, isSlice, fitOnIdx, args, ctx = ctx)$values,
            warning = function(w) {
                notes$warnings <- c(notes$warnings, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ),
        error = function(e) {
            msg <- conditionMessage(e)
            if (is.null(modeLabel)) {
                notes$failure <- msg
            } else {
                notes$failedModes[[modeLabel]] <- msg
            }
            blank
        }
    )
}

.applyWorkerToIS <- function(
    isExp, isAct, worker, fitOnIdx, args, sampleCtx, workerRes,
    notes = new.env(parent = emptyenv()), spec = NULL
) {
    if (is.null(sampleCtx$logBase)) {
        sampleCtx$logBase <- workerRes$logBase
    }
    isRd <- SummarizedExperiment::rowData(isExp)
    byMode <- workerRes$learnedByMode
    perMode <- !is.null(spec) && isTRUE(spec$perIonMode)
    hasModes <- "ionMode" %in% colnames(isRd) &&
        ((!is.null(byMode) && length(byMode) > 0L) || perMode)
    if (hasModes) {
        out <- isAct
        isModes <- as.character(isRd$ionMode)
        for (m in unique(isModes)) {
            mRows <- isModes == m
            mLearned <- if (!is.null(byMode)) byMode[[m]] else NULL
            ctx <- c(sampleCtx, list(learned = mLearned))
            out[mRows, ] <- .applyOneISSlice(
                notes, isAct[mRows, , drop = FALSE], worker, fitOnIdx,
                args, ctx, modeLabel = m
            )
        }
        return(out)
    }
    ctx <- c(sampleCtx, list(learned = workerRes$learned))
    .applyOneISSlice(notes, isAct, worker, fitOnIdx, args, ctx)
}

## Internal-standard modes for which the analytes gave no per-mode factors.
.uncoveredISModes <- function(isExp, workerRes) {
    isRd <- SummarizedExperiment::rowData(isExp)
    byMode <- workerRes$factorsByMode
    if (length(byMode) == 0L || !"ionMode" %in% colnames(isRd)) {
        return(character())
    }
    setdiff(unique(as.character(isRd$ionMode)), names(byMode))
}

## Re-runs the method on the internal standards (`apply` mode). Warnings are
## collected in `notes` instead of being lost; a failure on one mode's
## standards leaves only that mode unprocessed (NA) while keeping other modes
## and the analyte result intact.
.applyToISCollecting <- function(
    notes, isExp, isAct, worker, fitOnIdx, args, sampleCtx, workerRes, spec
) {
    logBefore <- .warningLog$messages
    on.exit(.warningLog$messages <- logBefore, add = TRUE)
    .applyWorkerToIS(
        isExp, isAct, worker, fitOnIdx, args, sampleCtx, workerRes,
        notes = notes, spec = spec
    )
}

.syncInternalStandards <- function(
    x, spec, resolved, from, name, actSamp, fitOnIdx, args, sampleCtx,
    workerRes, notes = new.env(parent = emptyenv()),
    isExp = .internalStandardsOf(x)
) {
    if (is.null(isExp)) {
        return(x)
    }
    isRaw <- SummarizedExperiment::assay(isExp, from)
    isOut <- matrix(
        NA_real_, nrow = nrow(isRaw), ncol = ncol(isRaw),
        dimnames = dimnames(isRaw)
    )
    isAct <- isRaw[, actSamp, drop = FALSE]
    mode <- spec$isMode
    if (mode %in% c("skip", "source", "none") || nrow(isExp) == 0L) {
        isOut[, actSamp] <- isAct
    } else if (identical(mode, "sameFactors")) {
        isOut[, actSamp] <- .applySameFactorsToIS(
            isExp, isAct, workerRes, resolved$scale,
            usedLogForm = isTRUE(resolved$usedLogForm)
        )
        notes$uncovered <- .uncoveredISModes(isExp, workerRes)
    } else if (identical(mode, "apply")) {
        sampleCtx$logBase <- .workerLogBase(x, from, resolved$worker, spec)
        isOut[, actSamp] <- .applyToISCollecting(
            notes, isExp, isAct, resolved$worker, fitOnIdx, args,
            sampleCtx, workerRes, spec
        )
    }
    SummarizedExperiment::assay(isExp, name, withDimnames = FALSE) <- isOut
    SingleCellExperiment::altExp(x, "internal_standards") <- isExp
    x
}

## What happened to the internal standards, as lines for the log record.
.isNoteLines <- function(notes, spec, name) {
    lines <- character()
    if (length(notes$uncovered) > 0L) {
        lines <- c(lines, sprintf(
            paste(
                "Internal standards: no analytes in %s mode, so the %s-mode",
                "standards were not processed (NA in layer \"%s\")."
            ),
            paste(notes$uncovered, collapse = "/"),
            paste(notes$uncovered, collapse = "/"), name
        ))
    }
    if (length(notes$failedModes) > 0L) {
        for (m in names(notes$failedModes)) {
            lines <- c(lines, sprintf(
                paste(
                    "Internal standards (%s mode): %s could not be applied,",
                    "so %s-mode standards were left NA in layer \"%s\": %s"
                ),
                m, spec$label, m, name, notes$failedModes[[m]]
            ))
        }
    }
    if (!is.null(notes$failure)) {
        lines <- c(lines, sprintf(
            paste(
                "Internal standards: %s could not be applied to them, so",
                "they were not processed (NA in layer \"%s\"): %s"
            ),
            spec$label, name, notes$failure
        ))
    }
    c(lines, sprintf("Internal standards: %s", unique(notes$warnings)))
}

## Shows, once, what the log record says about the internal standards.
.raiseISNotes <- function(notes, spec, name) {
    lines <- .isNoteLines(notes, spec, name)
    isGap <- length(notes$uncovered) > 0L ||
        length(notes$failedModes) > 0L ||
        !is.null(notes$failure)
    if (length(lines) == 0L) {
        return(invisible(NULL))
    }
    logBefore <- .warningLog$messages
    on.exit(.warningLog$messages <- logBefore, add = TRUE)
    bullets <- stats::setNames(.cliLiteral(lines), rep("!", length(lines)))
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "%s: the internal standards need attention.", spec$label
            )),
            bullets
        ),
        class = if (isGap) {
            "mastro_warning_requirement"
        } else {
            "mastro_warning_internalStandards"
        }
    )
}

## The settings a step logs: the method, what the user typed, the verb-level
## choices, the QC-role samples by name, and the order override when used.
.loggedStepParameters <- function(
    x, spec, resolved, args, extraParams, qcSamples
) {
    userArgs <- args[setdiff(names(args), .internalWorkerArgs)]
    params <- c(
        list(method = spec$id), userArgs, Filter(Negate(is.null), extraParams)
    )
    if (!is.null(qcSamples)) {
        params$qcSamples <- colnames(x)[.resolveSubstituteQCs(x, qcSamples)]
    }
    if (isTRUE(resolved$forcedInvalid)) {
        params$allowInvalidOrder <- TRUE
    }
    params
}

.stepDiagnostics <- function(workerRes, resolved, baseNote = NULL) {
    diagOut <- list()
    if (!is.null(workerRes$factors)) {
        diagOut$factors <- workerRes$factors
    }
    if (!is.null(workerRes$factorsByMode)) {
        diagOut$factorsByMode <- workerRes$factorsByMode
    }
    if (isTRUE(resolved$usedLogForm)) {
        diagOut$usedLogForm <- TRUE
    }
    if (.isApproximateLogForm(resolved)) {
        diagOut$approximateLogForm <- resolved$approxLogForm
    }
    if (!is.null(baseNote)) {
        diagOut$logBaseUnknown <- baseNote
    }
    ## Whatever else a worker reports for the log (`diagnostics`, a named
    ## list; one per ion mode when modes ran separately).
    extra <- workerRes$diagnostics
    if (is.list(extra) && length(extra) > 0L) {
        diagOut <- c(diagOut, extra[setdiff(names(extra), names(diagOut))])
    }
    if (length(workerRes$diagnosticsByMode) > 0L) {
        diagOut$diagnosticsByMode <- workerRes$diagnosticsByMode
    }
    diagOut
}

.writeStepLayer <- function(x, from, name, actFeat, actSamp, values) {
    inMat <- SummarizedExperiment::assay(x, from)
    outMat <- matrix(
        NA_real_, nrow = nrow(inMat), ncol = ncol(inMat),
        dimnames = dimnames(inMat)
    )
    outMat[actFeat, actSamp] <- values
    SummarizedExperiment::assay(x, name) <- outMat
    x
}

## TRUE when a log-scale form ran on values that are not a plain logarithm
## (`resolved$approxLogForm` names the transformation that made them).
.isApproximateLogForm <- function(resolved) {
    approx <- resolved$approxLogForm
    length(approx) == 1L && !is.na(approx)
}

.announceStep <- function(spec, resolved, name, verbose, baseNote = NULL) {
    .mastroInform(
        paste(
            "Applied {spec$label} ({.val {spec$id}}) to layer",
            "{.val {resolved$layer}} -> {.val {name}}."
        ),
        verbose = verbose
    )
    if (isTRUE(resolved$usedLogForm) && !.isApproximateLogForm(resolved)) {
        ## Announce when running the method's log-scale form on a plain log
        ## layer. On values that are not a plain logarithm it is not the same
        ## method: `.warnApproximateLogForm()` has said so instead.
        .mastroInform(
            c("i" = paste(
                "Layer {.val {resolved$layer}} holds {resolved$scale}",
                "values, so the log-scale form of {spec$label} ran: the",
                "same method, written for log values."
            )),
            verbose = verbose
        )
    }
    if (!is.null(baseNote)) {
        .mastroInform(c("i" = .cliLiteral(baseNote)), verbose = verbose)
    }
}

## Runs the worker on the active samples and features (per ion mode when the
## method asks), with the step's seed, and collects the warnings it shows.
.runStepWorker <- function(
    x, spec, resolved, args, fitOn, qcSamples, batchCol, groupCol, seed,
    verbose, isExp = .internalStandardsOf(x), checkDriftFit = TRUE,
    isolateFitMask = FALSE
) {
    actSamp <- .activeSamples(x)
    fitTarget <- if (is.null(fitOn)) spec$fitOn else fitOn
    fitOnIdx <- .resolveFitOn(x, fitOn = fitTarget, qcSamples = qcSamples)
    if (isTRUE(checkDriftFit) && identical(spec$step, "drift")) {
        viaQc <- !is.null(qcSamples) &&
            (is.null(fitOn) || identical(fitOn, "pooledQC"))
        .checkDriftFitSet(
            x, spec, fitOnIdx, group = groupCol, viaQcSamples = viaQc,
            batch = batchCol
        )
    }
    sCtx <- .buildSampleContext(
        x, actSamp, batchCol, groupCol, qcSamples = qcSamples
    )
    sCtx$stepWarnOnce <- new.env(parent = emptyenv())
    if (isTRUE(isolateFitMask)) {
        sCtx$isolateFitMask <- TRUE
    }
    run <- list(
        actFeat = .activeFeatures(x), actSamp = actSamp,
        fitOnIdx = fitOnIdx,
        sampleCtx = sCtx
    )
    warnState <- new.env(parent = emptyenv())
    warnState$messages <- character()
    run$workerRes <- withCallingHandlers(
        .withLocalSeed(seed, .runWorkerByIonMode(
            x = x, worker = resolved$worker, spec = spec,
            from = resolved$layer, actFeat = run$actFeat,
            actSamp = actSamp, fitOnIdx = run$fitOnIdx, args = args,
            sampleCtx = run$sampleCtx, verbose = verbose, isExp = isExp
        )),
        warning = function(w) {
            warnState$messages <- c(warnState$messages, conditionMessage(w))
        }
    )
    run$warnings <- warnState$messages
    run
}

## The step's log record: its settings, every warning shown since the verb
## started (the standards' with their prefix), diagnostics and what the
## worker learned.
.logAppliedStep <- function(
    x, verb, step, spec, resolved, name, params, seed, run, isNotes,
    baseNote
) {
    shown <- unique(c(
        .warningLog$messages, run$warnings, .isNoteLines(isNotes, spec, name)
    ))
    .resetWarningLog()
    .logStep(
        x = x, verb = verb, step = step, method = spec$id,
        from = resolved$layer, output = name, parameters = params,
        seed = seed, warnings = shown,
        diagnostics = .stepDiagnostics(run$workerRes, resolved, baseNote),
        learned = run$workerRes$learned
    )
}

.applyStep <- function(
    x, step, spec, resolved, name, args = list(), extraParams = list(),
    fitOn = NULL, qcSamples = NULL, batchCol = "batch", groupCol = NULL,
    usesLabels = NULL, seed = NULL, verb = step, verbose = TRUE,
    extraLearned = NULL, checkDriftFit = TRUE, isolateFitMask = FALSE
) {
    .checkNewLayerName(x, name)
    if (length(spec$package) > 0L) {
        .requireBackend(spec$package, spec$id, spec$step)
    }
    ## The standards are read once for the whole step.
    isExp <- .internalStandardsOf(x)
    .abortIfISModesUnknown(x, spec, isExp)
    ## Gaps above the upper limit and empty features stay empty (imputation).
    lim <- .prepareAboveLimit(
        x, step, spec, resolved, args, fitOn = fitOn, qcSamples = qcSamples
    )
    if (!is.null(lim)) {
        resolved$worker <- lim$worker
    }
    run <- .runStepWorker(
        x, spec, resolved, args, fitOn, qcSamples, batchCol, groupCol, seed,
        verbose, isExp, checkDriftFit = checkDriftFit,
        isolateFitMask = isolateFitMask
    )
    if (length(extraLearned) > 0L) {
        if (is.null(run$workerRes$learned)) {
            run$workerRes$learned <- list()
        }
        run$workerRes$learned <- c(run$workerRes$learned, extraLearned)
    }
    run <- .emptyAboveLimitCells(run, lim, rownames(x))
    params <- .loggedStepParameters(
        x, spec, resolved, args, extraParams, qcSamples
    )
    baseNote <- .unknownBaseNote(x, spec, resolved, run$workerRes)
    x <- .writeStepLayer(
        x, resolved$layer, name, run$actFeat, run$actSamp,
        run$workerRes$values
    )
    isNotes <- new.env(parent = emptyenv())
    x <- .syncInternalStandards(
        x = x, spec = spec, resolved = resolved, from = resolved$layer,
        name = name, actSamp = run$actSamp, fitOnIdx = run$fitOnIdx,
        args = args, sampleCtx = run$sampleCtx, workerRes = run$workerRes,
        notes = isNotes, isExp = isExp
    )
    ## A warning the analytes already raised is not repeated for the
    ## standards.
    isNotes$warnings <- setdiff(isNotes$warnings, run$warnings)
    x <- .recordStepState(
        x, step, spec, resolved, name, usesLabels, run$actFeat, run$actSamp,
        run$workerRes, args
    )
    x <- .logAppliedStep(
        x, verb, step, spec, resolved, name, params, seed, run, isNotes,
        baseNote
    )
    .announceStep(spec, resolved, name, verbose, baseNote)
    .raiseISNotes(isNotes, spec, name)
    x
}

.recordStepState <- function(
    x, step, spec, resolved, name, usesLabels, actFeat, actSamp, workerRes,
    args = list()
) {
    outScale <- if (!is.null(spec$outputScale)) {
        spec$outputScale
    } else {
        resolved$scale
    }
    labelFlag <- if (is.null(usesLabels)) spec$usesLabels else usesLabels
    ## A layer that stays on its parent's log (or log-ratio) scale inherits
    ## its base; one a transformation puts there takes the base the worker
    ## reports (or, when it reports none, the `base` setting the user typed).
    madeLog <- outScale %in% .logLikeScales &&
        !identical(resolved$scale, outScale)
    newBase <- if (madeLog) {
        .learnedLogBase(workerRes$learned, args$base)
    } else {
        NULL
    }
    .addLayerState(
        x = x, name = name, parent = resolved$layer, step = step,
        method = spec$id, scale = outScale, addedSteps = spec$sets,
        usesLabels = isTRUE(labelFlag), invalidOrder = resolved$forcedInvalid,
        processedFeatures = rownames(x)[actFeat],
        processedSamples = colnames(x)[actSamp], logBase = newBase
    )
}
