#' @include assessStep.R
NULL

## Joint multi-step pipeline assessment (`assessPipelines`) executing a
## shared-prefix step tree and returning the passing pipeline set (gated by
## the drift check) for `assessRobustness()`.

## Stage order of a factorial grid: QC-based drift and batch correction on
## linear data, sample normalization, the transformation, optional
## model-based batch adjustment, imputation, scaling. A batch method sits
## where its registered input scale puts it: one defined on log values
## (`scale = "log"`, e.g. limmaBatch, ComBat, RUV) after the transformation;
## one that reads linear values (e.g. batchRatio) with drift correction,
## before normalization.
.factorialStageOrder <- function(batchStep) {
    logBatch <- !is.null(batchStep) &&
        identical(.method("batch", batchStep$method)$scale, "log")
    if (logBatch) {
        return(c(
            "correctDrift", "normalizeSamples", "transformValues",
            "correctBatch", "imputeMissing", "scaleFeatures"
        ))
    }
    c(
        "correctDrift", "correctBatch", "normalizeSamples", "transformValues",
        "imputeMissing", "scaleFeatures"
    )
}

.factorialEntry <- function(pId, stepArgs, inputScale) {
    ord <- .factorialStageOrder(stepArgs$correctBatch)
    stepArgs <- stepArgs[intersect(ord, names(stepArgs))]
    pTry <- tryCatch(
        do.call(mastroPipeline, c(stepArgs, list(inputScale = inputScale))),
        error = function(e) e
    )
    if (inherits(pTry, "error")) {
        return(list(
            id = pId, pipeline = NULL, stepArgs = stepArgs,
            validOrder = FALSE, reason = conditionMessage(pTry)
        ))
    }
    list(
        id = pId, pipeline = pTry, stepArgs = stepArgs,
        validOrder = TRUE, reason = ""
    )
}

## `batchCol` becomes the `batch` setting of every drift and batch step (a grid
## cannot carry verb settings, so the steps would otherwise correct "batch"
## whatever `batchCol` named); the default leaves the steps as they were.
.expandFactorialPipelines <- function(
    drift, batch, normalization, transformation, imputation, scaling,
    inputScale, batchCol = "batch"
) {
    stages <- list(
        correctDrift = drift,
        correctBatch = batch,
        normalizeSamples = normalization,
        transformValues = transformation,
        imputeMissing = imputation,
        scaleFeatures = scaling
    )
    activeStages <- Filter(Negate(is.null), stages)
    if (length(activeStages) == 0L) {
        .mastroAbort(c(
            paste(
                "Supply {.arg pipelines} or at least one stage candidate",
                "vector to {.fn assessPipelines}."
            ),
            "i" = paste(
                "Example: {.code assessPipelines(x,",
                "normalization = c(\"pqn\", \"mdfc\"),",
                "transformation = c(\"log\", \"glog\"))}."
            )
        ))
    }
    batchArg <- if (!identical(batchCol, "batch")) list(batch = batchCol)
    normLists <- lapply(names(activeStages), function(vName) {
        stName <- unname(.verbToStepMap[[vName]])
        parsed <- .parseCandidateSpecs(stName, activeStages[[vName]])
        onBatch <- vName %in% c("correctDrift", "correctBatch")
        lapply(parsed, function(p) {
            c(list(method = p$method), p$args, if (onBatch) batchArg)
        })
    })
    names(normLists) <- names(activeStages)
    idxGrid <- do.call(
        expand.grid,
        c(lapply(normLists, seq_along), list(KEEP.OUT.ATTRS = FALSE))
    )
    lapply(seq_len(nrow(idxGrid)), function(r) {
        stepArgs <- lapply(seq_along(normLists), function(k) {
            normLists[[k]][[idxGrid[r, k]]]
        })
        names(stepArgs) <- names(normLists)
        .factorialEntry(sprintf("P%02d", r), stepArgs, inputScale)
    })
}

.resolvePipelineIds <- function(pipelines) {
    n <- length(pipelines)
    nms <- names(pipelines)
    if (is.null(nms)) {
        return(sprintf("P%02d", seq_len(n)))
    }
    hasName <- !is.na(nms) & nzchar(nms)
    explicit <- nms[hasName]
    if (any(!nzchar(trimws(explicit)))) {
        .mastroAbort(c(
            "Pipeline names in {.arg pipelines} cannot be blank whitespace.",
            "i" = paste(
                "Give each named pipeline a non-blank name, or leave its",
                "name empty for automatic `P##` numbering."
            )
        ))
    }
    if (any(trimws(explicit) == ".reference")) {
        .mastroAbort(c(
            "Pipeline name {.val .reference} in {.arg pipelines} is reserved.",
            "i" = paste(
                "`.reference` is reserved for the internal baseline pipeline;",
                "choose another name."
            )
        ))
    }
    dups <- unique(explicit[duplicated(explicit)])
    if (length(dups) > 0L) {
        .mastroAbort(c(
            "Duplicate pipeline name(s) in {.arg pipelines}: {.val {dups}}.",
            "i" = "Give every named pipeline a distinct name."
        ))
    }
    ids <- character(n)
    ids[hasName] <- explicit
    used <- explicit
    for (i in which(!hasName)) {
        cand <- sprintf("P%02d", i)
        if (cand %in% used) {
            k <- 1L
            while (sprintf("P%02d", k) %in% used) {
                k <- k + 1L
            }
            cand <- sprintf("P%02d", k)
        }
        ids[i] <- cand
        used <- c(used, cand)
    }
    ids
}

.normalizePipelineList <- function(pipelines, inputScale) {
    if (!is.list(pipelines) || length(pipelines) == 0L) {
        .mastroAbort(paste(
            "{.arg pipelines} must be a non-empty list of",
            "{.cls mastroPipeline}."
        ))
    }
    ids <- .resolvePipelineIds(pipelines)
    lapply(seq_along(pipelines), function(i) {
        p <- pipelines[[i]]
        if (!inherits(p, "mastroPipeline")) {
            .mastroAbort(paste(
                "Every element of {.arg pipelines} must be a",
                "{.cls mastroPipeline}."
            ))
        }
        pId <- ids[i]
        scaleOk <- identical(p$inputScale, inputScale)
        list(
            id = pId,
            pipeline = if (scaleOk) p else NULL,
            stepArgs = p$steps,
            validOrder = scaleOk,
            reason = if (scaleOk) {
                ""
            } else {
                sprintf(
                    "pipeline expects '%s' input, layer is '%s'.",
                    p$inputScale, inputScale
                )
            }
        )
    })
}

.pipelineStepKey <- function(verbName, stepSettings) {
    ord <- order(names(stepSettings), method = "radix")
    s <- stepSettings[ord]
    pairs <- paste0(
        names(s), "=", vapply(s, .formatPipelineValue, character(1)),
        collapse = ";"
    )
    paste0(verbName, ":", pairs)
}

## Evaluates `expr` with messages muffled, collecting its warnings even when
## it then fails: `list(value, warnings, error)`, `error` NULL on success.
.runCollectingWarnings <- function(expr) {
    wEnv <- new.env(parent = emptyenv())
    wEnv$messages <- character()
    val <- tryCatch(
        withCallingHandlers(
            expr,
            message = function(m) invokeRestart("muffleMessage"),
            warning = function(w) {
                wEnv$messages <- c(wEnv$messages, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        ),
        error = function(e) e
    )
    if (inherits(val, "error")) {
        return(list(value = NULL, warnings = wEnv$messages, error = val))
    }
    list(value = val, warnings = wEnv$messages, error = NULL)
}

## Runs one shared step for a group of pipelines and recurses. Every leaf
## result gets `stepWarnings`: the warnings its steps raised, from the first
## step down (also on a leaf whose step failed). `stepRunner` runs a step as
## `.dispatchPipelineStep()` does (the verb), or with a held-out QC left out
## of every fit (`.heldOutStepRunner()`).
.runPrefixBranch <- function(
    curX, curLayer, grp, depth, leafCallback, seed,
    stepRunner = .dispatchPipelineStep
) {
    proto <- grp[[1L]]$pipeline$steps[[depth]]
    vNm <- names(grp[[1L]]$pipeline$steps)[depth]
    outNm <- sprintf(".pStep_%d", depth)
    stSeed <- if (!is.null(seed)) as.integer(seed) + depth else NULL
    stepRun <- .runCollectingWarnings(stepRunner(
        x = curX, verbName = vNm, stepSettings = proto,
        fromLayer = curLayer, outName = outNm,
        allowInvalidOrder = grp[[1L]]$pipeline$allowInvalidOrder,
        seed = stSeed, verbose = FALSE
    ))
    if (!is.null(stepRun$error)) {
        failed <- list(
            status = "failed", reason = conditionMessage(stepRun$error),
            failedVerb = vNm, stepWarnings = stepRun$warnings
        )
        failedOuts <- stats::setNames(
            replicate(length(grp), failed, simplify = FALSE),
            vapply(grp, `[[`, character(1), "id")
        )
        return(list(results = failedOuts, uniqueRuns = 1L))
    }
    subRes <- .executePrefixTree(
        stepRun$value, outNm, grp, depth + 1L, leafCallback, seed, stepRunner
    )
    withWarn <- lapply(subRes$results, function(r) {
        r$stepWarnings <- c(stepRun$warnings, as.character(r$stepWarnings))
        r
    })
    list(results = withWarn, uniqueRuns = 1L + subRes$uniqueRuns)
}

## Depth-first shared-prefix step tree executor: computes each shared upstream
## step once on `curX` and discards intermediate objects when branches finish.
.executePrefixTree <- function(
    curX, curLayer, entries, depth, leafCallback, seed,
    stepRunner = .dispatchPipelineStep
) {
    leafHits <- vapply(entries, function(e) {
        length(e$pipeline$steps) < depth
    }, logical(1))
    leafOuts <- list()
    for (e in entries[leafHits]) {
        out <- leafCallback(curX, curLayer, e)
        out$stepWarnings <- as.character(out$stepWarnings)
        leafOuts[[e$id]] <- out
    }
    rem <- entries[!leafHits]
    if (length(rem) == 0L) {
        return(list(results = leafOuts, uniqueRuns = 0L))
    }
    keys <- vapply(rem, function(e) {
        vNm <- names(e$pipeline$steps)[depth]
        .pipelineStepKey(vNm, e$pipeline$steps[[depth]])
    }, character(1))
    uniqueRuns <- 0L
    for (k in unique(keys)) {
        bRes <- .runPrefixBranch(
            curX, curLayer, rem[keys == k], depth, leafCallback, seed,
            stepRunner
        )
        uniqueRuns <- uniqueRuns + bRes$uniqueRuns
        leafOuts[names(bRes$results)] <- bRes$results
    }
    list(results = leafOuts, uniqueRuns = uniqueRuns)
}

## ---- Held-out QC runs ------------------------------------------------------

## A held-out QC plays no part in any fit and is adjusted out of sample;
## every worker learns from the samples in `fitOn` and applies what it
## learned to every sample. A held-out run therefore runs each step as its
## verb runs it (`.applyStep()`), with the samples the verb would fit on,
## minus the held-out QC, as `fitOn`. The QC keeps its role.

## Batch methods whose workers fit on every sample they are given (they do
## not read `fitOn`). In a held-out run they are fitted on the other samples
## and adjust the held-out QC out of sample, as step mode does
## (`.predictAllSampleBatchHoldout()`).
.allSampleBatchMethods <- c("limmaBatch", "combat", "ruvIS")

## Methods whose backend uses every sample it corrects, not only `fitOn`, to
## set the level it corrects to: a held-out QC would enter its own
## correction, so their pipelines are not scored on held-out QCs. Every
## registered drift method learns from `fitOn` only (EigenMS refuses a subset
## itself), so `.heldOutRefusals` is empty.
.heldOutRefusals <- stats::setNames(character(), character())

## Why a step cannot be scored on a held-out QC (NA when it can): the
## methods of `.heldOutRefusals`, ComBat with a protected group, and
## compositional log-ratios with `zeroMethod = "cmultRepl"`. For ComBat, the
## held-out QC is adjusted out of sample by matching the mean and SD of its
## batch's other samples (`.predictCombatOrLimmaHoldout()`), which reproduces
## ComBat's adjustment only when no covariate term is present.
.heldOutRefusal <- function(stName, spec, settings) {
    hit <- .heldOutRefusals[paste(stName, spec$id, sep = ":")]
    if (!is.na(hit)) {
        return(sprintf("%s, so a held-out QC would enter its own fit.", hit))
    }
    if (identical(spec$id, "combat") && !is.null(settings$group)) {
        return(paste(
            "ComBat with a protected group adjusts each sample through its",
            "group's term, which the out-of-sample adjustment of a held-out",
            "QC (matching its batch's mean and SD) does not reproduce."
        ))
    }
    if (identical(stName, "transformation") &&
            spec$id %in% c("clr", "alr") &&
            identical(settings$zeroMethod, "cmultRepl")) {
        return(paste(
            "zeroMethod = \"cmultRepl\" estimates zero replacements jointly",
            "across all samples, so a held-out QC would enter its own fit."
        ))
    }
    NA_character_
}

## Per-sample arguments of a worker, cut to the samples `idx`.
.sliceSampleArgs <- function(argList, idx) {
    perSample <- c(
        "batchVec", "groupVec", "injectionOrder", "sampleRoles", "studyMask"
    )
    for (nm in intersect(perSample, names(argList))) {
        if (!is.null(argList[[nm]])) argList[[nm]] <- argList[[nm]][idx]
    }
    for (nm in intersect(c("values", "isValues"), names(argList))) {
        if (!is.null(argList[[nm]])) {
            argList[[nm]] <- argList[[nm]][, idx, drop = FALSE]
        }
    }
    argList$fitOn <- seq_along(idx)
    argList
}

## A worker of `.allSampleBatchMethods` made to keep the `fitOn` contract:
## it is fitted on the `fitOn` samples only, and each other sample is
## adjusted from that fit alone (step mode's out-of-sample prediction).
.outOfSampleBatchWorker <- function(methodId, worker) {
    wrapped <- function() {
        a <- as.list(environment())
        allCols <- seq_len(ncol(a$values))
        trRes <- do.call(worker, .sliceSampleArgs(a, a$fitOn))
        out <- a$values
        out[, a$fitOn] <- trRes$values
        for (left in setdiff(allCols, a$fitOn)) {
            cols <- c(a$fitOn, left)
            isSub <- if (!is.null(a$isValues)) a$isValues[, cols, drop = FALSE]
            out[, left] <- .predictAllSampleBatchHoldout(
                methodId, a$values[, cols, drop = FALSE], isSub,
                length(cols), function(trCols) trRes, a$batchVec[cols]
            )
        }
        trRes$values <- out
        trRes
    }
    formals(wrapped) <- formals(worker)
    wrapped
}

## The samples a step learns from, named, as its verb resolves them: the
## step's own `fitOn` or `reference`, else the registry's `fitOn`.
.heldOutFitNames <- function(x, verbName, settings, spec) {
    actNames <- colnames(x)[.activeSamples(x)]
    if (spec$id %in% .allSampleBatchMethods) {
        return(actNames)
    }
    own <- switch(
        verbName,
        correctBatch = .batchFitTarget(x, settings$fitOn),
        normalizeSamples = .resolveNormReference(
            x, settings$reference, settings$group, settings$qcSamples,
            specFitOn = spec$fitOn
        )$fitOn,
        transformValues = .transformFitTarget(x, spec, settings$qcSamples),
        settings$fitOn
    )
    target <- if (is.null(own)) spec$fitOn else own
    actNames[.resolveFitOn(x, fitOn = target, qcSamples = settings$qcSamples)]
}

## Everything else a verb passes to `.applyStep()`, as it passes it.
.heldOutStepCall <- function(x, verbName, settings, spec, resolved) {
    wArgs <- settings[setdiff(names(settings), c("method", .verbLevelArgs))]
    out <- c(
        list(spec = spec, args = do.call(
            .methodArgs, c(list(spec = spec), wArgs)
        )),
        .heldOutColumnArgs(verbName, settings, spec)
    )
    refFeat <- wArgs$referenceFeature
    customAlr <- identical(spec$id, "alr") && length(refFeat) == 1L &&
        is.null(names(refFeat))
    if (customAlr) {
        out$spec$perIonMode <- FALSE
    }
    if (identical(verbName, "normalizeSamples")) {
        out <- .heldOutNormArgs(x, settings, spec, resolved, out)
    }
    out
}

## The batch and group columns and the label flag, as each verb sets them.
.heldOutColumnArgs <- function(verbName, settings, spec) {
    out <- list(batchCol = "batch", groupCol = NULL, usesLabels = NULL)
    gCol <- if (is.null(settings$group)) "group" else settings$group
    if (verbName %in% c("correctDrift", "correctBatch")) {
        out$batchCol <- if (is.null(settings$batch)) "batch" else settings$batch
    }
    if (verbName %in% c("correctBatch", "normalizeSamples")) {
        out$groupCol <- if (spec$usesLabels) gCol else settings$group
    }
    if (identical(verbName, "correctBatch")) {
        out$usesLabels <- .batchStepUsesLabels(spec, settings$group)
    }
    out
}

.heldOutNormArgs <- function(x, settings, spec, resolved, out) {
    refInfo <- .resolveNormReference(
        x, settings$reference, settings$group, settings$qcSamples,
        specFitOn = spec$fitOn
    )
    out$usesLabels <- spec$usesLabels || refInfo$usesLabels
    out$args$featureMask <- .checkedFeatureMask(
        x, spec, resolved$layer, settings$featureSubset
    )
    if (identical(spec$id, "measuredFactor")) {
        out$args <- .addMeasuredFactorArgs(
            x, resolved$layer, out$args, verbose = FALSE,
            qcSamples = settings$qcSamples
        )
    }
    out
}

## Runs one pipeline step with `leftName` (the held-out QC) left out of the
## samples it learns from; the worker applies the fit to that QC.
.applyHeldOutStep <- function(
    x, verbName, stepSettings, fromLayer, outName, allowInvalidOrder, seed,
    leftName
) {
    stName <- unname(.verbToStepMap[[verbName]])
    spec <- .method(stName, stepSettings$method)
    refusal <- .heldOutRefusal(stName, spec, stepSettings)
    if (!is.na(refusal)) {
        .mastroAbort(refusal, class = "mastro_error_assumption")
    }
    resolved <- .resolveLayer(
        x, from = fromLayer, spec = spec, allowInvalidOrder = allowInvalidOrder
    )
    cl <- .heldOutStepCall(x, verbName, stepSettings, spec, resolved)
    fitNames <- setdiff(
        .heldOutFitNames(x, verbName, stepSettings, spec), leftName
    )
    viaQc <- .isViaQcSamples(stepSettings$fitOn, stepSettings$qcSamples)
    if (identical(stName, "drift") && !identical(spec$id, "none")) {
        fitIdx <- .resolveFitOn(
            x, fitOn = fitNames, qcSamples = stepSettings$qcSamples
        )
        .checkDriftFitSet(
            x, spec, fitIdx, group = stepSettings$group, viaQcSamples = viaQc,
            batch = cl$batchCol
        )
    }
    if (spec$id %in% .allSampleBatchMethods) {
        resolved$worker <- .outOfSampleBatchWorker(spec$id, resolved$worker)
    }
    .applyStep(
        x = x, step = stName, spec = cl$spec, resolved = resolved,
        name = outName, args = cl$args, fitOn = fitNames,
        qcSamples = stepSettings$qcSamples, batchCol = cl$batchCol,
        groupCol = cl$groupCol, usesLabels = cl$usesLabels, seed = seed,
        verb = verbName, verbose = FALSE, checkDriftFit = FALSE,
        isolateFitMask = TRUE
    )
}

## A step runner for `.executePrefixTree()` that holds `leftName` out.
.heldOutStepRunner <- function(leftName) {
    function(
        x, verbName, stepSettings, fromLayer, outName, allowInvalidOrder,
        seed, verbose = FALSE
    ) {
        .applyHeldOutStep(
            x, verbName, stepSettings, fromLayer, outName,
            allowInvalidOrder, seed, leftName
        )
    }
}

## TRUE when some step of the pipeline learns from one of `qcNames`, so its
## in-sample values of those QCs are not out of sample. "none" learns
## nothing; a step whose fit set cannot be resolved counts as learning. Only
## the fit set is asked for, so MastroLab's warnings on it are not shown.
.pipelineLearnsFrom <- function(entry, x, qcNames) {
    steps <- entry$pipeline$steps
    any(vapply(seq_along(steps), function(i) {
        vNm <- names(steps)[i]
        spec <- .method(unname(.verbToStepMap[[vNm]]), steps[[i]]$method)
        if (identical(spec$id, "none")) {
            return(FALSE)
        }
        fit <- tryCatch(
            suppressWarnings(
                .heldOutFitNames(x, vNm, steps[[i]], spec),
                classes = "mastro_warning"
            ),
            error = function(e) qcNames
        )
        any(qcNames %in% fit)
    }, logical(1)))
}

## Whether a step uses the group labels, by the rule its verb applies to the
## layer it makes (label-aware processing is flagged and never suggested):
## the method's registry flag; limmaBatch or ComBat given `group`
## (`.batchStepUsesLabels()`); a normalization whose `reference` is a group
## (`.resolveNormReference()`, which needs `x`).
.stepUsesLabels <- function(x, verbName, settings, spec) {
    switch(
        verbName,
        correctBatch = .batchStepUsesLabels(spec, settings$group),
        normalizeSamples = isTRUE(spec$usesLabels) ||
            (!is.null(x) && .normReferenceUsesLabels(x, settings)),
        isTRUE(spec$usesLabels)
    )
}

## Only the answer is asked for: a pipeline that uses labels is marked in the
## result. An unknown reference stops the step when it runs.
.normReferenceUsesLabels <- function(x, settings) {
    ref <- tryCatch(
        suppressWarnings(.resolveNormReference(
            x, settings$reference, settings$group, settings$qcSamples
        ), classes = "mastro_warning"),
        error = function(e) NULL
    )
    isTRUE(ref$usesLabels)
}

## `x` (optional) resolves a normalization's group reference.
.pipelineMetaFlags <- function(stepArgs, x = NULL) {
    comp <- 0L
    usesLbl <- FALSE
    baseOnly <- FALSE
    presFC <- TRUE
    for (i in seq_along(stepArgs)) {
        vNm <- names(stepArgs)[i]
        stNm <- unname(.verbToStepMap[[vNm]])
        sp <- .method(stNm, stepArgs[[i]]$method)
        comp <- comp + sp$complexity
        usesLbl <- usesLbl || .stepUsesLabels(x, vNm, stepArgs[[i]], sp)
        baseOnly <- baseOnly || isTRUE(sp$baselineOnly)
        presFC <- presFC && isTRUE(sp$preservesFoldChange)
    }
    list(
        complexity = as.integer(comp),
        usesLabels = usesLbl,
        baselineOnly = baseOnly,
        preservesFoldChange = presFC
    )
}

## Evidence grades of a pipeline's own steps, in step order: shown as
## e.g. "A/C/B"; where the selection rule needs one grade for the pipeline,
## the weakest of them (see `assessPipelines()`).
.pipelineGrades <- function(stepArgs) {
    gr <- vapply(seq_along(stepArgs), function(i) {
        stNm <- unname(.verbToStepMap[[names(stepArgs)[i]]])
        .method(stNm, stepArgs[[i]]$method)$evidence$grade
    }, character(1))
    weakest <- if (length(gr) == 0L) "none" else gr[which.max(
        .gradeOrderValue(gr)
    )]
    list(shown = paste(gr, collapse = "/"), weakest = weakest)
}

.formatPipelineShortLabel <- function(stepArgs) {
    mIds <- vapply(stepArgs, function(s) as.character(s$method), character(1))
    paste(mIds, collapse = " -> ")
}

## A stage that a pipeline leaves out is the same as "none".
.stageSignature <- function(entry, verbName) {
    st <- entry$stepArgs[[verbName]]
    if (is.null(st)) {
        st <- list(method = "none")
    }
    .pipelineStepKey(verbName, st[c("method", setdiff(names(st), "method"))])
}

.variedVerbs <- function(entries) {
    if (length(entries) <= 1L) {
        return(character())
    }
    allVerbs <- unique(unlist(lapply(entries, function(e) names(e$stepArgs))))
    allVerbs[vapply(allVerbs, function(vNm) {
        sigs <- vapply(entries, .stageSignature, character(1), vNm)
        length(unique(sigs)) > 1L
    }, logical(1))]
}

.variedStagesInPipelines <- function(entries, okMask) {
    unname(.verbToStepMap[.variedVerbs(entries[okMask])])
}

.checkPipelineIdentifiability <- function(
    variedStages, hasQCs, hasMeasuredFactor, qcNote = ""
) {
    if ("scaling" %in% variedStages) {
        return(list(
            canRank = FALSE,
            reason = paste(
                "Candidate pipelines vary feature scaling, which alters",
                "multivariate weights rather than error (unranked)."
            )
        ))
    }
    needsQCs <- "drift" %in% variedStages
    reasons <- c(
        if ("normalization" %in% variedStages && !hasMeasuredFactor) {
            .normalizationUngatedReason
        },
        if ("imputation" %in% variedStages) .imputationUngatedReason,
        if ("batch" %in% variedStages) .batchUngatedReason,
        if ("transformation" %in% variedStages) .transformUngatedReason,
        if (needsQCs && !hasQCs) qcNote
    )
    list(
        canRank = length(reasons) == 0L,
        reason = paste(reasons, collapse = " ")
    )
}

.normalizationUngatedReason <- paste(
    "Candidate pipelines vary sample normalization without",
    "`measuredFactor`. QC criteria cannot see normalization",
    "errors caused by composition, so normalization is not",
    "gated: every valid normalization is carried into the",
    "passing set for `assessRobustness()` as a source of",
    "sensitivity."
)

## The imputation criterion is the error on masked values; held-out QC RSD
## skips missing cells, so it favors imputing less.
.imputationUngatedReason <- paste(
    "Candidate pipelines vary imputation. Held-out QC RSD is not a",
    "criterion for imputation: it skips missing cells, so a pipeline that",
    "leaves values missing looks better (the criterion is the error on",
    "masked values; use `assessImputation()`). Imputation is not gated:",
    "pipelines that differ only in their imputation pass together,",
    "unimputed pipelines are not compared with imputed ones, and the",
    "margin's reference imputes with the grid's simplest imputer."
)

## The batch check and the transformation check report numbers without
## naming a method, so neither stage gates the joint check.
.batchUngatedReason <- paste(
    "Candidate pipelines vary the batch correction. Held-out pooled-QC",
    "precision cannot tell which batch correction is better: pooled QCs",
    "cannot show a correction that also removes biological differences, nor",
    "batches mixed up with groups. The batch correction is not gated:",
    "pipelines that differ only in it pass together, and it is carried into",
    "`assessRobustness()` as a source of sensitivity."
)

.transformUngatedReason <- paste(
    "Candidate pipelines vary the transformation. Its spread-against-level",
    "diagnostic describes the data, but it does not show which transformation",
    "detects true differences best. The transformation is not gated:",
    "pipelines that differ only in it pass together, and it is carried into",
    "`assessRobustness()` as a source of sensitivity."
)

## ---- The reference of the joint margin ------------------------------------

## The margin is 10% of the best method's improvement over "none", which is
## a baseline in every assessment. In joint mode the reference is the
## pipeline that applies "none" at every stage the candidates vary and keeps
## the stages they share. A candidate that is that pipeline is the reference;
## otherwise the reference is built and scored alongside, but is not a
## candidate: it never enters the table, the passing set or the suggestion.
## Imputation is the exception (where "none" cannot be scored, the margin is
## measured over the simplest method): when it varies, the reference keeps
## the grid's simplest imputer (`refImputer`, a step setting) instead of
## "none".
.isReferenceEntry <- function(entry, verbs, refImputer = NULL) {
    all(vapply(verbs, function(vNm) {
        if (identical(vNm, "imputeMissing") && !is.null(refImputer)) {
            return(identical(
                .stageSignature(entry, vNm),
                .pipelineStepKey(vNm, refImputer)
            ))
        }
        st <- entry$stepArgs[[vNm]]
        is.null(st) || identical(as.character(st$method), "none")
    }, logical(1)))
}

## The grid's simplest imputer, ordered as the imputation margin's baseline
## of step mode (`.simplestScoredImputer()`): lowest complexity tier, then
## evidence grade, then median, mean, min, halfMin. Never "none" or a
## baseline-only imputer. `NULL` when imputation does not vary or no
## pipeline imputes.
.referenceImputer <- function(validEntries, verbs) {
    if (!"imputeMissing" %in% verbs) {
        return(NULL)
    }
    imps <- Filter(function(st) {
        !is.null(st) && !identical(st$method, "none") &&
            !isTRUE(.method("imputation", st$method)$baselineOnly)
    }, lapply(validEntries, function(e) e$stepArgs$imputeMissing))
    if (length(imps) == 0L) {
        return(NULL)
    }
    keys <- vapply(imps, function(st) {
        .pipelineStepKey("imputeMissing", st)
    }, character(1))
    imps <- imps[!duplicated(keys)]
    keys <- keys[!duplicated(keys)]
    specs <- lapply(imps, function(st) .method("imputation", st$method))
    meta <- list(
        ids = keys, methods = vapply(imps, `[[`, character(1), "method"),
        complexity = stats::setNames(
            vapply(specs, `[[`, integer(1), "complexity"), keys
        ),
        grades = stats::setNames(vapply(specs, function(sp) {
            sp$evidence$grade
        }, character(1)), keys)
    )
    pick <- .simplestScoredImputer(
        meta, stats::setNames(rep(0, length(keys)), keys),
        rep(TRUE, length(keys))
    )
    imps[[match(pick, keys)]]
}

## Built from the first valid candidate (with imputation varied, the first
## that imputes with the reference's imputer), in that candidate's own step
## order and with its `allowInvalidOrder` setting.
.buildReferenceEntry <- function(validEntries, verbs, refImputer = NULL) {
    if (!is.null(refImputer)) {
        validEntries <- Filter(function(e) {
            identical(
                .stageSignature(e, "imputeMissing"),
                .pipelineStepKey("imputeMissing", refImputer)
            )
        }, validEntries)
    }
    base <- validEntries[[1L]]$pipeline
    steps <- base$steps
    keep <- if (!is.null(refImputer)) "imputeMissing"
    for (vNm in setdiff(intersect(verbs, names(steps)), keep)) {
        steps[[vNm]] <- list(method = "none")
    }
    pTry <- tryCatch(
        do.call(mastroPipeline, c(steps, list(
            inputScale = base$inputScale,
            allowInvalidOrder = isTRUE(base$allowInvalidOrder)
        ))),
        error = function(e) e
    )
    built <- !inherits(pTry, "error")
    list(
        id = ".reference", pipeline = if (built) pTry, stepArgs = steps,
        validOrder = built, reason = if (built) "" else .referenceBuildProblem(
            steps, base$inputScale, setdiff(verbs, keep), pTry
        )
    )
}

## Why the reference cannot be built, in words: the first of its steps that
## the "none" put at the varied stages leaves on a scale or in an order it
## cannot run in (e.g. a log-only imputer after transformation "none"). No
## substitute reference is invented for this case: the reason is reported
## instead.
.referenceBuildProblem <- function(steps, inputScale, noneVerbs, err) {
    curScale <- inputScale
    prior <- character()
    for (i in seq_along(steps)) {
        vNm <- names(steps)[i]
        spec <- .method(unname(.verbToStepMap[[vNm]]), steps[[i]]$method)
        hit <- .detectOrderViolation(spec, vNm, curScale, prior)
        if (!is.null(hit)) {
            nonePrior <- intersect(names(steps)[seq_len(i - 1L)], noneVerbs)
            return(paste0(
                sprintf("it would run \"%s\" on %s values", spec$id, curScale),
                if (length(nonePrior) > 0L) {
                    sprintf(
                        " (it applies \"none\" at the %s)",
                        paste(.verbToStepMap[nonePrior], collapse = ", ")
                    )
                },
                ", and ", sub("[.]$", "", gsub("\\s+", " ", hit[["x"]]))
            ))
        }
        if (!is.null(spec$outputScale)) {
            curScale <- spec$outputScale
        }
        prior <- unique(c(prior, spec$sets))
    }
    gsub("\\s+", " ", conditionMessage(err))
}

.resolvePipelineReference <- function(entries) {
    valid <- Filter(function(e) isTRUE(e$validOrder), entries)
    if (length(valid) == 0L) {
        return(NULL)
    }
    verbs <- .variedVerbs(valid)
    refImp <- .referenceImputer(valid, verbs)
    hit <- Filter(function(e) .isReferenceEntry(e, verbs, refImp), valid)
    if (length(hit) > 0L) {
        return(list(id = hit[[1L]]$id, hidden = FALSE, entry = hit[[1L]]))
    }
    list(
        id = ".reference", hidden = TRUE,
        entry = .buildReferenceEntry(valid, verbs, refImp)
    )
}

## ---- Scoring context and per-leaf scores ------------------------------------

## Drift spec as `correctDrift()` checks it: `"linear"` with explicit
## non-pooledQC `fitOn` needs no pooled QCs (`.preflightDrift()`).
.effectiveDriftSpec <- function(spec, fitOn = NULL) {
    if (.driftAllowsStudyFit(spec$id) && !is.null(fitOn) &&
            !identical(fitOn, "pooledQC")) {
        spec$requires <- setdiff(spec$requires, .pooledQCCountNeeds)
    }
    spec
}

## TRUE when `st` (a `correctDrift` step setting) fails pooled-QC count
## requirements (`pooledQC` or `pooledQCPerBatch`) on `x`. Uses `"batch"`
## when `st$batch` is omitted (matching `correctDrift()`'s formal default).
.driftStepFailsQCCounts <- function(st, x, qcSamples) {
    spec <- .effectiveDriftSpec(.method("drift", st$method), st$fitOn)
    bCol <- if (is.null(st$batch)) "batch" else st$batch
    reqs <- intersect(spec$requires, .pooledQCCountNeeds)
    any(vapply(reqs, function(req) {
        !is.null(tryCatch(
            .checkSingleRequirement(x, req, spec, qcSamples, batchCol = bCol),
            error = function(e) NULL
        ))
    }, logical(1)))
}

## Drift method IDs in `driftSteps` excluded by pooled-QC counts
## (`pooledQC` or `pooledQCPerBatch`), preserving grid order.
.excludedByQCCounts <- function(driftSteps, x, qcSamples) {
    if (is.null(x) || length(driftSteps) == 0L) {
        return(character())
    }
    isExcl <- vapply(
        driftSteps, .driftStepFailsQCCounts, logical(1),
        x = x, qcSamples = qcSamples
    )
    unique(vapply(driftSteps[isExcl], `[[`, character(1), "method"))
}

## Fitting-QC minimum for one `correctDrift` step (0 when `"linear"` fits on
## explicit non-pooledQC samples).
.driftStepMinFitQCs <- function(st) {
    if (.driftAllowsStudyFit(st$method) && !is.null(st$fitOn) &&
            !identical(st$fitOn, "pooledQC")) {
        return(0L)
    }
    .candidateMinFitQCs(list(
        spec = .method("drift", st$method),
        args = st[setdiff(names(st), "method")]
    ))
}

## Non-"none", non-refused `correctDrift` steps among valid grid entries.
.holdoutDriftSteps <- function(entries) {
    Filter(Negate(is.null), lapply(entries, function(e) {
        st <- if (isTRUE(e$validOrder)) e$stepArgs$correctDrift
        refused <- !is.null(st) &&
            paste0("drift:", st$method) %in% names(.heldOutRefusals)
        if (is.null(st) || identical(st$method, "none") || refused) NULL else st
    }))
}

## Held-out QCs of the joint mode. With a drift step in any pipeline, the
## first and last QC of each batch stay in the fit and a batch contributes
## only when, with one QC left out, the most demanding drift method can still
## be fitted (as in `assessDrift()`). Otherwise every QC is held out in turn,
## as in `assessBatch()`. A drift method that cannot hold a QC out
## (`.heldOutRefusals`) is never scored on held-out QCs, so its fit minimum
## does not count.
.planPipelineHoldoutQCs <- function(entries, qcPos, sampleCtx, x = NULL,
                                    qcSamples = NULL, batchCol = "batch") {
    driftSteps <- .holdoutDriftSteps(entries)
    if (length(driftSteps) == 0L) {
        return(list(evalQCs = qcPos, note = .describeHoldoutShortfall(
            "batch", qcPos, sampleCtx$batchVec, length(qcPos), 0L, character()
        )))
    }
    needs <- vapply(driftSteps, .driftStepMinFitQCs, integer(1))
    needed <- max(0L, needs, na.rm = TRUE)
    evalQCs <- .selectEvaluatedQCs(
        qcPos, sampleCtx$batchVec, sampleCtx$injectionOrder, needed
    )
    neededBy <- unique(vapply(driftSteps, `[[`, character(1), "method")[
        !is.na(needs) & needs == needed
    ])
    excluded <- intersect(
        neededBy, .excludedByQCCounts(driftSteps, x, qcSamples)
    )
    ## Whether enough QCs can be held out to compare drift corrections
    ## (`.enoughHeldOutQCs()`), why not, and the record of the drift check.
    enough <- .enoughHeldOutQCs(evalQCs)
    list(
        evalQCs = evalQCs, note = .describeHoldoutShortfall(
            "drift", qcPos, sampleCtx$batchVec, length(evalQCs), needed,
            neededBy, lead = "The pipelines are unranked"
        ),
        enough = enough,
        tooFewNote = if (length(qcPos) > 0L && !enough) {
            .describeTooFewHeldOutQCs(
                qcPos, sampleCtx$batchVec, length(evalQCs), needed, neededBy,
                excluded
            )
        } else {
            .describeHoldoutShortfall(
                "drift", qcPos, sampleCtx$batchVec, length(evalQCs), needed,
                neededBy
            )
        },
        record = .heldOutRecord(evalQCs, sampleCtx$batchVec, needed)
    )
}

.rawDecileBins <- function(rawSub, qcPos, layerSpec) {
    rawQCMean <- MatrixGenerics::rowMeans2(
        .toLinearMatrix(rawSub[, qcPos, drop = FALSE], layerSpec),
        na.rm = TRUE
    )
    if (!any(is.finite(rawQCMean))) {
        rawQCMean <- MatrixGenerics::rowMeans2(
            rawSub[, qcPos, drop = FALSE], na.rm = TRUE
        )
    }
    nBins <- min(10L, max(3L, floor(sum(is.finite(rawQCMean)) / 5L)))
    cut(
        rank(rawQCMean, ties.method = "first", na.last = "keep"),
        breaks = nBins, labels = FALSE
    )
}

## Criteria that use batch labels are evaluated only together with the
## batch x group design check. Whenever a batch method is in the grid, joint
## mode runs the check of `assessBatch()` (group column "group") on the
## column each batch step corrects (its `batch` setting, `batchCol` in a
## grid), one check per column, named by it, and warns when a batch or drift
## step works on another column than `batchCol` (which the held-out QCs and
## the resamples follow; drift-step columns enter only the warning, not the
## check). NULL without a batch method.
.pipelineDesignCheck <- function(x, entries, batchCol, qcSamples = NULL) {
    cols <- .pipelineStepColumns(entries, "correctBatch")
    .warnBatchColumnsDiffer(
        cols, batchCol, .pipelineStepColumns(entries, "correctDrift")
    )
    if (length(cols) == 0L) {
        return(NULL)
    }
    studyMask <- .selectSampleMask(x, "study", qcSamples = qcSamples)
    stats::setNames(lapply(cols, function(cl) {
        .evaluateDesignConfounding(x, "group", cl, studyMask)
    }), cols)
}

## The columns the `verbName` steps of the valid pipelines work on (their
## `batch` setting, "batch" by default); "none" steps are left out.
.pipelineStepColumns <- function(entries, verbName) {
    unique(unlist(lapply(entries, function(e) {
        st <- e$stepArgs[[verbName]]
        used <- isTRUE(e$validOrder) && !is.null(st) &&
            !identical(as.character(st$method), "none")
        if (used) (if (is.null(st$batch)) "batch" else st$batch)
    })))
}

## One warning for the batch and drift steps whose column is not
## `batchCol`, saying for each kind of step what that means.
.warnBatchColumnsDiffer <- function(cols, batchCol, driftCols = NULL) {
    other <- setdiff(cols, batchCol)
    otherDrift <- setdiff(driftCols, batchCol)
    if (length(other) + length(otherDrift) == 0L) {
        return(invisible(NULL))
    }
    heads <- c(
        .columnsNotBatchCol("Batch steps correct", other, batchCol),
        .columnsNotBatchCol(
            "Drift steps take their batches from", otherDrift, batchCol
        )
    )
    .mastroWarn(
        c(
            .cliLiteral(paste(heads, collapse = " ")),
            "i" = if (length(other) > 0L) {
                paste(
                    "The held-out QCs and the resamples follow `batchCol`;",
                    "the batch x group check is run on every column a batch",
                    "step corrects."
                )
            },
            "i" = if (length(otherDrift) > 0L) {
                paste(
                    "The held-out QCs are chosen within the batches of",
                    "`batchCol`; a drift step that fits batch by batch uses",
                    "the batches of its own column, so the first and last QC",
                    "of those batches (never held out by `assessDrift()`) can",
                    "be held out."
                )
            },
            "i" = paste(
                "Set `batchCol` to the column the steps correct, or give",
                "the steps `batch = batchCol`."
            )
        ),
        class = "mastro_warning_input"
    )
}

.columnsNotBatchCol <- function(lead, cols, batchCol) {
    if (length(cols) == 0L) {
        return(NULL)
    }
    sprintf(
        "%s column(s) %s, not `batchCol` (\"%s\").", lead,
        .formatExamples(cols), batchCol
    )
}

## The design checks in the summary, one sentence per column; stored as one
## check when every batch step corrects one column (as step mode stores it),
## else as a list of checks named by column.
.designCheckSentences <- function(checks) {
    vapply(names(checks), function(cl) {
        .designCheckSentence("batch", checks[[cl]], cl)
    }, character(1))
}

.storedDesignCheck <- function(checks) {
    if (length(checks) == 1L) checks[[1L]] else checks
}

.collectEntryFactorCols <- function(entries) {
    out <- list()
    for (e in entries) {
        st <- e$stepArgs$normalizeSamples
        isMf <- !is.null(st) &&
            identical(as.character(st$method)[1L], "measuredFactor") &&
            is.null(st$factorFeature) &&
            !isTRUE(st$alreadyApplied)
        if (isMf) {
            out[[length(out) + 1L]] <- st$factorColumn
        }
    }
    out
}

## Everything the leaves are scored against, computed once (and the
## resamples drawn once, so every pipeline is scored on the same ones).
.pipelineScoringContext <- function(
    x, layerRow, entries, qcSamples, batchCol, measuredFactor, nBoot
) {
    actFeat <- .activeFeatures(x)
    actSamp <- .activeSamples(x)
    actIdx <- which(actSamp)
    studyPos <- which(.selectSampleMask(x, "study", qcSamples = qcSamples)[
        actIdx
    ])
    qcPos <- which(.selectSampleMask(x, "qc", qcSamples = qcSamples)[actIdx])
    sampleCtx <- .buildSampleContext(
        x, actSamp, batchCol, NULL, qcSamples = qcSamples
    )
    plan <- .planPipelineHoldoutQCs(
        entries, qcPos, sampleCtx, x, qcSamples, batchCol
    )
    layerSpec <- .layerScaleSpec(
        x, layerRow$name, preserveNormalization = TRUE
    )
    rawSub <- as.matrix(SummarizedExperiment::assay(x, layerRow$name))[
        actFeat, actSamp, drop = FALSE
    ]
    hasQCs <- length(plan$evalQCs) >= 3L
    hasUpstreamStages <- any(vapply(entries, function(e) {
        isTRUE(e$validOrder) && any(names(e$stepArgs) != "scaleFeatures")
    }, logical(1)))
    warnedEnv <- new.env(parent = emptyenv())
    warnedEnv$sgLikeCols <- character()
    mfLog2 <- .extractMeasuredBenchmarkLog2(
        x, measuredFactor, actSamp, studyPos, warnedEnv = warnedEnv
    )
    .warnMeasuredFactorColumns(
        x, .collectEntryFactorCols(entries), actSamp, studyPos, warnedEnv
    )
    list(
        actFeat = actFeat, actSamp = actSamp, studyPos = studyPos,
        qcPos = qcPos, evalQCPos = plan$evalQCs, qcNote = plan$note,
        batchVec = sampleCtx$batchVec, layerName = layerRow$name,
        hasUpstreamStages = hasUpstreamStages,
        qcSamples = qcSamples, batchCol = batchCol,
        driftPlan = plan[intersect(
            c("enough", "tooFewNote", "record"), names(plan)
        )],
        hasQCs = hasQCs, nB = max(1L, as.integer(nBoot)),
        measuredFactor = measuredFactor,
        designCheck = .pipelineDesignCheck(
            x, entries, batchCol, qcSamples = qcSamples
        ),
        rawLog2 = .toLog2Matrix(rawSub, layerSpec),
        mfLog2 = mfLog2,
        decileBin = if (hasQCs) .rawDecileBins(rawSub, qcPos, layerSpec),
        qcBoot = if (hasQCs) {
            .stratifiedBootIndices(
                sampleCtx$batchVec[plan$evalQCs], as.integer(nBoot)
            )
        },
        stBoot = .stratifiedBootIndices(
            rep("1", length(studyPos)), as.integer(nBoot)
        )
    )
}

.emptyLeafScores <- function(nB) {
    list(
        rms = NA_real_, med = NA_real_, dec = NA_real_, mf = NA_real_,
        stRLE = NA_real_, bRms = rep(NA_real_, nB),
        bDec = rep(NA_real_, nB), bMf = rep(NA_real_, nB)
    )
}

## Pair `(preLayer, postLayer)` spanning the normalizing step(s) between
## `rootLayer` and `targetLayer`: `preLayer` is the parent of the earliest
## normalizing step (`step == "normalization"` or `vsn`/`clr`/`alr`), and
## `postLayer` is the latest normalizing step. Returns `NULL` when the lineage
## has no normalizing step (implied normalization factor is zero).
.normalizationSpan <- function(x, targetLayer, rootLayer) {
    tbl <- .fullLayerTable(x)
    chain <- character()
    cur <- as.character(targetLayer)
    repeat {
        if (is.na(cur) || identical(cur, as.character(rootLayer))) {
            break
        }
        if (!cur %in% tbl$name) {
            break
        }
        chain <- c(cur, chain)
        cur <- as.character(tbl$parent[match(cur, tbl$name)])
    }
    if (length(chain) == 0L) {
        return(NULL)
    }
    rows <- tbl[match(chain, tbl$name), , drop = FALSE]
    isNormTrans <- as.character(rows$step) == "transformation" &
        as.character(rows$method) %in% c("vsn", "clr", "alr")
    isNormStep <- as.character(rows$step) == "normalization" &
        as.character(rows$method) != "none"
    isNorm <- isNormStep | isNormTrans
    hits <- which(isNorm)
    if (length(hits) == 0L) {
        return(NULL)
    }
    have <- SummarizedExperiment::assayNames(x)
    preLay <- as.character(rows$parent[hits[1L]])
    postLay <- as.character(rows$name[hits[length(hits)]])
    if (!all(c(preLay, postLay) %in% have)) {
        return(list(missing = TRUE))
    }
    list(preLayer = preLay, postLayer = postLay)
}

.leafStudyLog2 <- function(
    curObj, layerName, ctx, fallbackMat = NULL, fallbackSpec = NULL
) {
    if (identical(layerName, ctx$layerName)) {
        return(ctx$rawLog2[, ctx$studyPos, drop = FALSE])
    }
    if (!is.null(fallbackMat) && !is.null(fallbackSpec)) {
        return(.toLog2Matrix(fallbackMat, fallbackSpec))
    }
    sp <- .layerScaleSpec(curObj, layerName, preserveNormalization = TRUE)
    if (is.null(sp$toLinear)) {
        return(NULL)
    }
    stAbs <- which(ctx$actSamp)[ctx$studyPos]
    mat <- as.matrix(SummarizedExperiment::assay(curObj, layerName))[
        ctx$actFeat, stAbs, drop = FALSE
    ]
    .toLog2Matrix(mat, sp)
}

## Study-sample criteria of one leaf, on log2 of its linear values (one
## shared scale for scoring). Without an exact inverse they stay NA.
## Measured-factor agreement compares the pre-normalization layer against the
## post-normalization layer so upstream drift or downstream batch removal is
## not counted as sample normalization.
.scoreLeafStudy <- function(
    mat, spec, ctx, out, curObj = NULL, targetLayer = NULL
) {
    if (is.null(spec$toLinear)) {
        return(out)
    }
    stMat <- mat[, ctx$studyPos, drop = FALSE]
    stL2 <- .toLog2Matrix(stMat, spec)
    rle <- stL2 - MatrixGenerics::rowMedians(stL2, na.rm = TRUE)
    out$stRLE <- stats::sd(
        MatrixGenerics::colMedians(rle, na.rm = TRUE), na.rm = TRUE
    )
    if (!is.null(ctx$mfLog2)) {
        estF <- NULL
        if (!is.null(curObj) && !is.null(targetLayer)) {
            span <- .normalizationSpan(curObj, targetLayer, ctx$layerName)
            if (is.null(span)) {
                hasFin <- colSums(is.finite(stL2)) > 0L
                estF <- ifelse(hasFin, 0, NA_real_)
                names(estF) <- colnames(stL2)
            } else if (!isTRUE(span$missing)) {
                preL2 <- .leafStudyLog2(curObj, span$preLayer, ctx)
                postL2 <- if (identical(span$postLayer, targetLayer)) {
                    stL2
                } else {
                    .leafStudyLog2(curObj, span$postLayer, ctx)
                }
                if (!is.null(preL2) && !is.null(postL2)) {
                    estF <- MatrixGenerics::colMedians(
                        preL2 - postL2, na.rm = TRUE
                    )
                }
            }
        } else {
            estF <- MatrixGenerics::colMedians(
                ctx$rawLog2[, ctx$studyPos, drop = FALSE] - stL2, na.rm = TRUE
            )
        }
        if (!is.null(estF)) {
            ag <- .scoreMeasuredFactorAgreement(estF, ctx$mfLog2, ctx$stBoot)
            out$mf <- ag$score
            out$bMf <- ag$boot
            out$estF <- estF
        }
    }
    out
}

## Held-out QC criteria: QC RSD on linear values (NA without an inverse) and
## the decile SD dispersion on the pipeline's own output scale (it measures
## the variance stabilization of that scale).
.scoreHeldOutQCs <- function(hoValues, hoLinear, ctx, out) {
    if (any(is.finite(hoLinear))) {
        rVec <- .featureRSDPercent(hoLinear)
        out$rms <- .winsorizedRMS(rVec)
        out$med <- stats::median(rVec, na.rm = TRUE)
        out$bRms <- vapply(seq_len(ncol(ctx$qcBoot)), function(b) {
            .winsorizedRMS(.featureRSDPercent(
                hoLinear[, ctx$qcBoot[, b], drop = FALSE]
            ))
        }, numeric(1))
    }
    out$dec <- .decileSDProfile(hoValues, ctx$decileBin)$cv
    out$bDec <- .decileSDCVBoot(hoValues, ctx$decileBin, ctx$qcBoot)
    out
}

## TRUE when a terminal scaling step scores through its unscaled parent layer.
.canUnwrapScalingStep <- function(
    row, inputLayer, hasUpstreamStages, validOrder
) {
    if (!identical(as.character(row$step), "scaling")) {
        return(FALSE)
    }
    if (identical(as.character(row$method), "none")) {
        return(TRUE)
    }
    hasUpstream <- is.null(inputLayer) ||
        !identical(as.character(row$parent), as.character(inputLayer))
    isTRUE(validOrder) && (hasUpstream || isTRUE(hasUpstreamStages))
}

## Scoring layer and scale spec of a pipeline leaf in joint mode. Feature
## scaling (`scaleFeatures()`) is a terminal step that alters multivariate
## weights rather than upstream technical error. An identity scaling step
## (`"none"`) scores through its parent layer; a valid-order non-identity
## terminal scaling step likewise scores on its unscaled parent layer
## whenever it follows upstream steps or another valid-order pipeline in the
## grid has upstream steps (`hasUpstreamStages`, so an explicit baseline
## omitting `normalizeSamples = "none"` scores identically to explicit `"none"`
## and keeps the measured-factor gate active). In a pure scaling-only grid
## (`hasUpstreamStages = FALSE`), non-identity scaling pipelines keep their
## `"scaled"` layer with no exact back-conversion.
.pipelineScoringTarget <- function(
    x, layerName, inputLayer = NULL, hasUpstreamStages = FALSE,
    validOrder = TRUE
) {
    tbl <- .fullLayerTable(x)
    cur <- layerName
    repeat {
        if (!is.null(inputLayer) && identical(cur, as.character(inputLayer))) {
            break
        }
        row <- tbl[match(cur, tbl$name), , drop = FALSE]
        hasParent <- isTRUE(row$parent %in% tbl$name)
        if (!hasParent || !.canUnwrapScalingStep(
            row, inputLayer, hasUpstreamStages, validOrder
        )) {
            break
        }
        cur <- as.character(row$parent)
    }
    list(
        layer = cur,
        spec = .layerScaleSpec(x, cur, preserveNormalization = TRUE)
    )
}

## Leaf callback of the joint mode (memory grows with the number of
## steps, not of pipelines): each leaf is scored when it is reached and only
## its scores are kept, never its matrix. A pipeline whose steps learn from
## no evaluated QC is scored on those QCs here (its values of them are
## already out of sample); every other one is scored on held-out runs
## afterwards (`needsHoldout`).
.makePipelineLeafScorer <- function(ctx) {
    function(curObj, curLay, entry) {
        target <- .pipelineScoringTarget(
            curObj, curLay, ctx$layerName, ctx$hasUpstreamStages,
            validOrder = isTRUE(entry$validOrder)
        )
        mat <- as.matrix(SummarizedExperiment::assay(curObj, target$layer))[
            ctx$actFeat, ctx$actSamp, drop = FALSE
        ]
        out <- .scoreLeafStudy(
            mat, target$spec, ctx, .emptyLeafScores(ctx$nB),
            curObj = curObj, targetLayer = target$layer
        )
        evalNames <- colnames(curObj)[which(ctx$actSamp)[ctx$evalQCPos]]
        needsHoldout <- ctx$hasQCs &&
            .pipelineLearnsFrom(entry, curObj, evalNames)
        if (ctx$hasQCs && !needsHoldout) {
            ho <- mat[, ctx$evalQCPos, drop = FALSE]
            out <- .scoreHeldOutQCs(
                ho, .toLinearMatrix(ho, target$spec), ctx, out
            )
        }
        c(
            list(
                status = "ok", reason = "", scaleNote = target$spec$reason,
                needsHoldout = needsHoldout
            ),
            out
        )
    }
}

## Leaf callback of a held-out run: the held-out QC's column, on the
## pipeline's scoring scale and as linear values (each run converts back
## with what its own transformation learned).
.makeHeldOutLeafReader <- function(ctx, qAbs) {
    function(curObj, curLay, entry) {
        target <- .pipelineScoringTarget(
            curObj, curLay, ctx$layerName, ctx$hasUpstreamStages,
            validOrder = isTRUE(entry$validOrder)
        )
        col <- as.matrix(SummarizedExperiment::assay(curObj, target$layer))[
            ctx$actFeat, qAbs, drop = FALSE
        ]
        list(
            status = "ok", values = col,
            linear = .toLinearMatrix(col, target$spec)
        )
    }
}

## One held-out run of every pipeline in `entries` (one walk of the shared
## step tree), with the evaluated QC at active position `qPos` left out of
## every fit.
.runHeldOutTree <- function(x, layerName, entries, ctx, qPos, seed) {
    qAbs <- which(ctx$actSamp)[qPos]
    .executePrefixTree(
        x, layerName, entries, 1L, .makeHeldOutLeafReader(ctx, qAbs), seed,
        stepRunner = .heldOutStepRunner(colnames(x)[qAbs])
    )$results
}

## Scores of one pipeline from its held-out runs (one per evaluated QC).
## A run that failed (a step that cannot be fitted without that QC, or
## cannot apply its fit to it) leaves the pipeline without held-out scores,
## with the reason, rather than scoring it on a QC inside its own fit.
.heldOutScoresOf <- function(id, runs, ctx) {
    cols <- lapply(runs, `[[`, id)
    bad <- Filter(function(r) !identical(r$status, "ok"), cols)
    if (length(bad) > 0L) {
        return(list(
            holdoutNote = sprintf(
                paste(
                    "not scored on held-out QCs: a step could not be fitted",
                    "without %s"
                ),
                paste("a held-out QC and applied to it:", bad[[1L]]$reason)
            ),
            holdoutFailedVerb = bad[[1L]]$failedVerb
        ))
    }
    allWarns <- unique(unlist(lapply(cols, `[[`, "stepWarnings")))
    sparseWarns <- grep(
        "fewer than 5 values", allWarns, fixed = TRUE, value = TRUE
    )
    out <- .scoreHeldOutQCs(
        do.call(cbind, lapply(cols, `[[`, "values")),
        do.call(cbind, lapply(cols, `[[`, "linear")), ctx, list()
    )
    if (length(sparseWarns) > 0L) {
        cleanWarns <- unique(vapply(
            sparseWarns,
            function(w) {
                headPart <- sub(
                    "(?s)\n\\s*([\u2716\u2139\u2714\u2022]|[xvi!*] ).*$",
                    "", w, perl = TRUE
                )
                .sanitizeMethodsReason(gsub("\\s+", " ", headPart))
            },
            character(1)
        ))
        out$holdoutWarnings <- sparseWarns
        out$holdoutWarnNote <- paste(cleanWarns, collapse = "; ")
    }
    out
}

## Scores every pipeline in the shared-prefix tree. `NULL` records for
## entries that are not valid.
.scoreFullTree <- function(entries, x, layerName, ctx, seed) {
    valid <- Filter(function(e) isTRUE(e$validOrder), entries)
    treeRes <- if (length(valid) > 0L) {
        .executePrefixTree(
            x, layerName, valid, 1L, .makePipelineLeafScorer(ctx), seed
        )
    } else {
        list(results = list(), uniqueRuns = 0L)
    }
    recs <- lapply(entries, function(e) {
        if (!isTRUE(e$validOrder)) {
            return(list(status = "excluded", reason = e$reason))
        }
        treeRes$results[[e$id]]
    })
    names(recs) <- vapply(entries, `[[`, character(1), "id")
    list(records = recs, uniqueRuns = treeRes$uniqueRuns)
}

## Adds the held-out scores of the pipelines that learn from an evaluated
## QC: one held-out walk of their shared tree per evaluated QC (in
## parallel). The seeds depend only on the step's depth, so results do not
## depend on the pipelines' order or on the backend.
.addHeldOutScores <- function(
    recs, entries, x, layerName, ctx, seed, BPPARAM
) {
    todo <- names(recs)[vapply(recs, function(r) {
        isTRUE(r$needsHoldout)
    }, logical(1))]
    if (length(todo) == 0L) {
        return(recs)
    }
    todoEntries <- entries[match(todo, names(recs))]
    runs <- BiocParallel::bplapply(ctx$evalQCPos, function(qPos) {
        .runHeldOutTree(x, layerName, todoEntries, ctx, qPos, seed)
    }, BPPARAM = BPPARAM)
    emitted <- character()
    for (id in todo) {
        hoSc <- .heldOutScoresOf(id, runs, ctx)
        if (length(hoSc$holdoutWarnings) > 0L) {
            emitted <- unique(c(emitted, hoSc$holdoutWarnings))
        }
        recs[[id]][names(hoSc)] <- hoSc
    }
    for (w in emitted) {
        .mastroWarn(
            .cliLiteral(w),
            class = "mastro_warning_requirement"
        )
    }
    recs
}

## ---- The drift gate --------------------------------------------------------

## Held-out pooled QCs gate the pipelines by their drift method only. The
## gate is the drift check itself, run once on the drift settings of the
## grid with the joint check's seed, resamples, margin, batch column and
## pooled QCs, as `assessDrift()` runs it, on the layer the drift step reads:
## the input layer, or the output of the steps every pipeline runs before
## its drift step (their shared upstream prefix). The drift methods whose
## pipelines pass are the drift check's top group; a method passes or fails
## as the drift check judges it. With too few held-out QCs (fewer than
## `.minHeldOutQCs()`) the drift check declines (`.enoughHeldOutQCs()`), and
## nothing is gated. When the steps before the drift step differ between
## pipelines, there is no layer to judge the drift corrections on, and
## nothing is gated. Where the normalization varies with a measured factor,
## the combined criterion of the held-out QCs and the factor is kept
## (`.rulePipelineAxes()`).

## A pipeline's drift step as the drift check runs it: without the settings
## of the verb (`.verbLevelArgs`: the batch column, the pooled QCs and the
## fit set are the joint check's); "none" when the pipeline has none.
.driftCheckSettings <- function(entry) {
    st <- entry$stepArgs$correctDrift
    if (is.null(st)) {
        st <- list(method = "none")
    }
    st <- st[setdiff(names(st), .verbLevelArgs)]
    st[c("method", setdiff(names(st), "method"))]
}

.driftCheckKey <- function(settings) {
    .pipelineStepKey("correctDrift", settings)
}

## Distinct drift settings of the valid grid entries, in first-seen order.
.gridOwnDriftMethods <- function(valid) {
    sets <- lapply(valid, .driftCheckSettings)
    keys <- vapply(sets, .driftCheckKey, "")
    keep <- !duplicated(keys)
    sets <- sets[keep]
    keys <- keys[keep]
    ids <- vapply(sets, function(st) as.character(st$method), "")
    clash <- ids %in% ids[duplicated(ids)]
    ids[clash] <- sub("^correctDrift:", "", keys[clash])
    list(sets = sets, keys = keys, ids = ids)
}

## One drift candidate per distinct drift setting of the valid pipelines,
## named by its method (by its settings when one method comes with several),
## with "none" added as `assessDrift()` adds it; `gridIds` are the grid's own.
.gridDriftCandidates <- function(valid) {
    dm <- .gridOwnDriftMethods(valid)
    specs <- lapply(seq_along(dm$sets), function(i) {
        .parseSingleCandidateItem("drift", dm$sets[[i]], dm$ids[i])
    })
    list(
        specs = .ensureNoneCandidate("drift", specs, verbose = FALSE),
        gridIds = dm$ids
    )
}

## The keys of a pipeline's steps before its drift step (`NULL` when it has
## no drift step).
.stepsBeforeDrift <- function(entry) {
    steps <- entry$pipeline$steps
    at <- match("correctDrift", names(steps))
    if (is.na(at)) {
        return(NULL)
    }
    vapply(seq_len(at - 1L), function(i) {
        .pipelineStepKey(names(steps)[i], steps[[i]])
    }, "")
}

## The steps every pipeline runs before its drift step. A pipeline without
## a drift step applies "none", which changes nothing, so it agrees when its
## first steps are those. `ok` is FALSE, with the reason, when the steps
## before the drift step differ between pipelines.
.sharedDriftPrefix <- function(valid) {
    pre <- lapply(valid, .stepsBeforeDrift)
    has <- !vapply(pre, is.null, logical(1))
    keys <- unique(vapply(pre[has], paste, "", collapse = " | "))
    shared <- if (length(keys) == 1L) pre[has][[1L]] else NULL
    agrees <- length(keys) == 1L && all(vapply(valid[!has], function(e) {
        steps <- e$pipeline$steps
        n <- length(shared)
        length(steps) >= n && identical(vapply(seq_len(n), function(i) {
            .pipelineStepKey(names(steps)[i], steps[[i]])
        }, ""), shared)
    }, logical(1)))
    if (!agrees) {
        return(list(ok = FALSE, reason = paste(
            "The steps before the drift step differ between the pipelines,",
            "and the drift check judges drift corrections on the layer it is",
            "given, which here differs between pipelines: no drift method is",
            "gated."
        )))
    }
    first <- valid[has][[1L]]$pipeline
    list(
        ok = TRUE, n = length(shared),
        steps = first$steps[seq_along(shared)],
        allowInvalidOrder = isTRUE(first$allowInvalidOrder)
    )
}

## The layer the drift step reads: the input layer, or the output of the
## shared steps before it, run as the pipelines run them (the step at depth
## d with `seed + d`, the layers named as in the step tree).
.driftCheckTarget <- function(x, layerRow, prefix, seed) {
    if (prefix$n == 0L) {
        return(list(x = x, layerRow = layerRow))
    }
    cur <- layerRow$name
    for (d in seq_len(prefix$n)) {
        outNm <- sprintf(".pStep_%d", d)
        run <- .runCollectingWarnings(.dispatchPipelineStep(
            x = x, verbName = names(prefix$steps)[d],
            stepSettings = prefix$steps[[d]], fromLayer = cur,
            outName = outNm, allowInvalidOrder = prefix$allowInvalidOrder,
            seed = if (!is.null(seed)) as.integer(seed) + d, verbose = FALSE
        ))
        if (!is.null(run$error)) {
            return(list(error = paste(
                "The steps before the drift step could not be run for the",
                "drift check:", gsub("\\s+", " ", conditionMessage(run$error)),
                "No drift method is gated."
            )))
        }
        x <- run$value
        cur <- outNm
    }
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    list(x = x, layerRow = .pickTargetLayerRow(x, tbl, cur, FALSE))
}

## Default number of resamples of the joint check when `nBoot` is `NULL`:
## 5000 when the grid can rank, predicted from the grid as
## `.pipelineDriftCheck()` predicts its route (the drift step varies: the
## drift check's gate; the normalization varies with a measured factor: the
## measured-factor route); 500 for a grid that cannot rank. What only scoring
## reveals (a failed pipeline, too few held-out QCs, another stage varying as
## well) does not lower it. A number given is used as given.
.pipelineResamples <- function(nBoot, entries, measuredFactor) {
    if (!is.null(nBoot)) {
        return(nBoot)
    }
    verbs <- .variedVerbs(Filter(function(e) isTRUE(e$validOrder), entries))
    ranks <- "correctDrift" %in% verbs ||
        (!is.null(measuredFactor) && "normalizeSamples" %in% verbs)
    if (ranks) 5000L else 500L
}

## Reason shared upstream steps before drift cannot hold a QC out, or NULL.
.prefixHoldoutProblem <- function(prefix) {
    if (!isTRUE(prefix$ok) || prefix$n == 0L) {
        return(NULL)
    }
    for (d in seq_len(prefix$n)) {
        vNm <- names(prefix$steps)[d]
        stNm <- unname(.verbToStepMap[[vNm]])
        stSet <- prefix$steps[[d]]
        spec <- .method(stNm, stSet$method)
        refusal <- .heldOutRefusal(stNm, spec, stSet)
        if (!is.na(refusal)) {
            return(paste(
                "The steps before the drift step cannot be cross-fitted",
                "without leaking held-out QCs:", refusal,
                "No drift method is gated."
            ))
        }
    }
    NULL
}

## The drift check of the grid (its result, the key of each candidate's
## settings, the grid's own drift methods and its sentence), or, when the
## steps before the drift step differ or fail, the reason there is none.
## NULL when the drift step does not vary or the normalization varies with
## a measured factor.
.pipelineDriftCheck <- function(x, layerRow, entries, qcSamples, batchCol,
                                measuredFactor, nBoot, margin, seed,
                                BPPARAM, loessTracker = NULL) {
    valid <- Filter(function(e) isTRUE(e$validOrder), entries)
    verbs <- .variedVerbs(valid)
    mfPath <- !is.null(measuredFactor) && "normalizeSamples" %in% verbs
    if (!"correctDrift" %in% verbs || mfPath) {
        return(NULL)
    }
    prefix <- .sharedDriftPrefix(valid)
    preProb <- .prefixHoldoutProblem(prefix)
    if (!is.null(preProb)) {
        return(list(check = NULL, reason = preProb))
    }
    target <- if (isTRUE(prefix$ok)) {
        .driftCheckTarget(x, layerRow, prefix, seed)
    } else {
        list(error = prefix$reason)
    }
    if (!is.null(target$error)) {
        return(list(check = NULL, reason = target$error))
    }
    driftPrefix <- if (prefix$n > 0L) {
        list(x = x, layerRow = layerRow, prefix = prefix, seed = seed)
    } else {
        NULL
    }
    cands <- .gridDriftCandidates(valid)
    dc <- .dispatchStepAssessment(
        step = "drift", candSpecs = cands$specs, x = target$x,
        layerRow = target$layerRow, group = NULL, batch = batchCol,
        qcSamples = qcSamples, measuredFactor = NULL, goal = "foldChange",
        nBoot = as.integer(nBoot), nRepeats = 20L, maskFraction = 0.10,
        margin = as.double(margin), seed = seed, BPPARAM = BPPARAM,
        conclude = FALSE, loessTracker = loessTracker,
        warnUnknownStudyCurve = FALSE, driftPrefix = driftPrefix
    )
    if (!is.null(dc$prefixHoldoutError)) {
        return(list(check = NULL, reason = dc$prefixHoldoutError))
    }
    dc$plotData <- NULL
    dc$layer <- target$layerRow$name
    list(
        check = dc,
        keys = vapply(cands$specs, function(cs) {
            .driftCheckKey(c(list(method = cs$method), cs$args))
        }, ""),
        gridIds = cands$gridIds,
        ruleSummary = .driftRuleSummary(dc, batchCol)
    )
}

## The drift check's own sentence, without the batch x group sentence that
## step mode adds (the joint check states its own checks). It has no
## conclusion when "none" stays in its top group: the joint check asks the
## drift check for its summary without it (`conclude = FALSE`) and draws
## the conclusion itself, only when nothing else varies but drift
## (`.pipelineSummary()`). Where the drift check's halves disagreed, its
## sentence on `suggested()` is left out: the joint check says its own
## (`.driftGateAgreement()`).
.driftRuleSummary <- function(dc, batchCol) {
    tail <- paste0(" ", .designCheckSentence(
        "drift", dc$diagnostics$designConfounding, batchCol
    ))
    s <- dc$summary
    if (endsWith(s, tail)) {
        s <- substr(s, 1L, nchar(s) - nchar(tail))
    }
    s <- sub(paste0(" ", .halvesStoredSentence), "", s, fixed = TRUE)
    sub(paste0(" ", .notCheckedReturnSentence), "", s, fixed = TRUE)
}

## The drift check's own status of each pipeline's drift method when it
## could not score it (excluded or failed, or scored on no held-out QC),
## with its reason; "" otherwise.
.driftCheckNotes <- function(tbl, pos) {
    st <- tbl$status[pos]
    why <- tbl$reason[pos]
    isUnk <- st == "ok" & why == .curveStudyUnknownGroupsReason
    out <- ifelse(
        is.na(pos) | (st == "ok" & !nzchar(why)) | isUnk, "",
        sprintf("drift check: \"%s\" %s: %s", tbl$candidate[pos], st, why)
    )
    out[is.na(out)] <- ""
    out
}

## The selection of the joint check from the drift check: each pipeline
## takes the drift check's numbers for its drift step; the pipelines whose
## drift method is in the drift check's top group are the top group, in the
## drift check's order, then the simplest pipeline first. Without a drift
## check, or without its ranking, there is no rule, so no gate. Pipelines
## left unimputed while others impute (`unimputed`) are not ruled on, as
## with the other criteria; their imputed twins carry them.
.driftGateSelection <- function(gate, allEntries, allIds, elig, comp,
                                margin, varied, unimputed) {
    naV <- stats::setNames(rep(NA_real_, length(allIds)), allIds)
    out <- list(
        rule = NULL, label = "heldOutMedianRSD (drift check)",
        unit = "% RSD", score = naV, gateNote = NULL,
        note = paste(gate$reason, .noQCGateSentence)
    )
    dc <- gate$check
    if (is.null(dc)) {
        return(out)
    }
    pos <- match(vapply(allEntries, function(e) {
        .driftCheckKey(.driftCheckSettings(e))
    }, ""), gate$keys)
    tbl <- dc$table
    out$driftNotes <- stats::setNames(.driftCheckNotes(tbl, pos), allIds)
    pos[unimputed] <- NA_integer_
    pick <- function(col) stats::setNames(tbl[[col]][pos], allIds)
    qcKind <- if (isTRUE(dc$diagnostics$withinBatchRSD)) {
        "within-batch held-out pooled QCs"
    } else {
        "held-out pooled QCs"
    }
    lead <- sprintf(
        paste(
            "The pipelines are gated by the drift check only (%s, computed",
            "as `assessDrift()` computes it on the drift methods of the",
            "grid): %s"
        ),
        qcKind, gate$ruleSummary
    )
    out$score <- pick("primaryScore")
    out$note <- paste(lead, .noQCGateSentence)
    if (!isTRUE(dc$ranked)) {
        return(out)
    }
    drift <- tbl$candidate[pos]
    inTop <- stats::setNames(drift %in% dc$topGroup, allIds)
    out$driftNotes <- stats::setNames(.joinNotes(
        out$driftNotes, .outsideTopNotes(allEntries, gate, dc$topGroup, elig)
    ), allIds)
    topIds <- allIds[inTop & elig]
    topIds <- topIds[order(
        match(drift[match(topIds, allIds)], .driftCheckOrder(dc)),
        comp[topIds], topIds
    )]
    topDrift <- drift[match(topIds, allIds)]
    agree <- .driftGateAgreement(dc, topIds, topDrift, gate$gridIds)
    noneNote <- .noneOutsideGridNote(dc$topGroup, gate$gridIds)
    sugId <- if (agree$split) NA_character_ else topIds[1L]
    bestId <- .driftGateBestId(topIds, topDrift, dc$bestId, out$score, comp)
    out$note <- ""
    out$rule <- c(list(
        ranked = length(topIds) > 0L,
        bestId = bestId,
        wonByTieBreak = !agree$split && !is.na(sugId) && !is.na(bestId) &&
            !identical(sugId, bestId),
        suggested = sugId,
        topGroup = topIds, marginAbs = dc$marginAbs,
        diffFromBest = pick("diffFromBest"), ciLower = pick("ciLower"),
        ciUpper = pick("ciUpper"), inTopGroup = inTop,
        notCheckedOnHalves = isTRUE(agree$notChecked),
        summary = paste(c(lead, noneNote, if (agree$split) {
            agree$sentence
        } else if (length(topIds) > 0L) {
            .formatSelectionSummary(
                topIds[1L], topIds, comp, margin, dc$marginAbs, "% RSD",
                noneId = NULL
            )
        }), collapse = " ")
    ), agree$fields)
    out$gateNote <- paste(c(
        lead, noneNote,
        .driftGateNote(intersect(dc$topGroup, gate$gridIds), varied)
    ), collapse = " ")
    out
}

## Best-scoring eligible pipeline under the drift check's gate: the
## simplest top-group pipeline whose drift method scored best in the drift
## check, or, when that drift method is absent from the grid (e.g. "none"),
## the lowest-scoring eligible pipeline in `topIds` (ties by complexity,
## then ID).
.driftGateBestId <- function(topIds, topDrift, dcBestId, scores, comp) {
    if (length(topIds) == 0L) {
        return(NA_character_)
    }
    hits <- topIds[topDrift %in% dcBestId]
    if (length(hits) > 0L) {
        return(hits[1L])
    }
    topIds[order(scores[topIds], comp[topIds], topIds)][1L]
}

## The drift check's order of its drift methods: its suggestion first (the
## method both halves named), then its top group.
.driftCheckOrder <- function(dc) {
    unique(c(if (!is.na(dc$suggested)) dc$suggested, dc$topGroup))
}

## TRUE when both halves agreed on a drift method outside `gridIds`.
.isOutsideGridAgreement <- function(ag, gridIds) {
    !is.null(gridIds) && isTRUE(ag$agreed) &&
        length(ag$whole) == 1L && !is.na(ag$whole) &&
        !(ag$whole %in% gridIds)
}

.driftGateNotChecked <- function(dc, topIds) {
    notChecked <- isTRUE(dc$ranked) && is.na(dc$suggested) &&
        length(dc$nResamples) == 1L && is.finite(dc$nResamples) &&
        dc$nResamples < 4L
    if (!notChecked) {
        return(list(
            split = FALSE, notChecked = FALSE, fields = list(),
            sentence = NULL
        ))
    }
    split <- length(topIds) > 0L
    list(
        split = split,
        notChecked = TRUE,
        fields = list(),
        sentence = if (split) {
            sprintf(
                paste(
                    "No single pipeline is suggested: the drift check's",
                    "halves were not checked (< 4 resamples). Passing-set",
                    "narrowing is also withheld (< 4 resamples), so all",
                    "eligible pipelines pass. %s"
                ),
                .jointNotCheckedReturnSentence
            )
        }
    )
}

## The joint check names a pipeline under the drift check's gate only when
## the drift check names a drift method, i.e. both resample halves and all
## resamples together name the same one. `split` is TRUE when it names none;
## the sentence names the drift methods the halves named, also one without a
## pipeline in the grid; `fields` carries the drift check's `agreement`
## (marking `outsideGrid = TRUE` when its agreed drift method is not in
## `gridIds`) and, as `candidateSet`, the simplest passing pipeline of each
## drift method it named. `topDrift` is the drift method of each pipeline of
## `topIds`.
.driftGateAgreement <- function(dc, topIds, topDrift, gridIds = NULL) {
    if (isTRUE(dc$cannotTell)) {
        split <- length(topIds) > 0L
        return(list(
            split = split,
            notChecked = FALSE,
            fields = list(
                cannotTell = TRUE,
                candidateSet = topIds
            ),
            sentence = if (split) {
                sprintf(
                    paste(
                        "No single pipeline is suggested: the drift",
                        "comparison cannot tell with these data. Pipelines",
                        "that pass the drift check's gate: %s.",
                        "`suggested()` returns NULL."
                    ),
                    paste(topIds, collapse = ", ")
                )
            }
        ))
    }
    ag <- dc$agreement
    if (is.null(ag)) {
        return(.driftGateNotChecked(dc, topIds))
    }
    if (.isOutsideGridAgreement(ag, gridIds)) {
        ag$outsideGrid <- TRUE
    }
    named <- topIds[match(dc$candidateSet, topDrift)]
    split <- !isTRUE(ag$agreed) && length(topIds) > 0L
    list(
        split = split,
        fields = list(agreement = ag, candidateSet = named[!is.na(named)]),
        sentence = if (split) {
            sprintf(
                paste(
                    "No single pipeline is suggested: %s.",
                    "Pipelines that pass the drift check's gate: %s.",
                    "`suggested()` returns NULL; the drift check's two halves",
                    "are stored in the result's `agreement`."
                ),
                .gateHalvesNamed(ag), paste(topIds, collapse = ", ")
            )
        }
    )
}

## What the drift check's halves named when it names no drift method: the
## two drift methods, or the one both halves named and the one of all its
## resamples.
.gateHalvesNamed <- function(ag) {
    sug <- ag$suggested
    named <- ifelse(is.na(sug), "no method", sprintf("\"%s\"", sug))
    if (!anyNA(sug) && identical(sug[[1L]], sug[[2L]])) {
        return(sprintf(
            paste(
                "both halves of the drift check's resamples named %s, but all",
                "of them together name \"%s\""
            ),
            named[[1L]], ag$whole
        ))
    }
    sprintf(
        "the two halves of the drift check's resamples named %s and %s",
        named[[1L]], named[[2L]]
    )
}

## Why an eligible pipeline did not pass the drift check's gate: its drift
## method is not in the drift check's top group.
.outsideTopNotes <- function(allEntries, gate, topGroup, elig) {
    drift <- gate$check$table$candidate[match(vapply(allEntries, function(e) {
        .driftCheckKey(.driftCheckSettings(e))
    }, ""), gate$keys)]
    ifelse(
        !is.na(drift) & !drift %in% topGroup & unname(elig),
        sprintf(
            paste(
                "not passing: its drift method \"%s\" is not in the drift",
                "check's top group"
            ),
            drift
        ),
        ""
    )
}

## Two vectors of notes joined element by element ("; " between two).
.joinNotes <- function(a, b) {
    a <- unname(a)
    b <- unname(b)
    out <- ifelse(nzchar(a), a, b)
    both <- nzchar(a) & nzchar(b)
    out[both] <- paste(a[both], b[both], sep = "; ")
    out
}

## "none" in the drift check's top group while no pipeline of the grid
## applies it: information only; it excludes nothing.
.noneOutsideGridNote <- function(topGroup, gridIds) {
    if (!"none" %in% topGroup || "none" %in% gridIds) {
        return(NULL)
    }
    paste(
        "The pooled QCs could not show that the grid's drift corrections",
        "improve precision over no correction (\"none\", which no pipeline",
        "of the grid applies, is in the drift check's top group)."
    )
}

## Which drift methods of the grid pass, and that the other varied stages
## are the user's choice.
.driftGateNote <- function(topDrift, varied) {
    others <- setdiff(varied, "drift")
    paste0(
        "Drift methods passing: ",
        if (length(topDrift) > 0L) {
            paste0("\"", topDrift, "\"", collapse = ", ")
        } else {
            "none of the grid's"
        },
        ".",
        if (length(others) > 0L) {
            sprintf(
                paste(
                    " The other varied stages (%s) are not gated: their",
                    "methods are your choice."
                ),
                paste(others, collapse = ", ")
            )
        }
    )
}

## ---- Selection -------------------------------------------------------------

## TRUE when finite scores of eligible pipelines vary along an axis.
.axisDiffers <- function(vec, elig) {
    v <- vec[elig & is.finite(vec)]
    length(v) >= 1L && diff(range(v)) > 1e-12 * max(1, abs(v))
}

## Criterion axes of the joint mode. An axis enters only where it can tell
## the candidates apart:
## - held-out QC RSD, when drift varies (on linear values it cannot see the
##   transformation; it cannot evaluate compositional normalization, and it
##   is not the imputation criterion because it skips missing cells);
## - agreement with the measured factor, when the normalization varies;
## and never an axis whose values are the same for every candidate. When both
## criteria are active, pipelines are judged in two stages: first held-out QC
## RSD, then measured-factor agreement restricted to stage-1 survivors (with
## the reference pipeline kept as the margin baseline for both stages). Batch
## correction and transformation are not ranked: their numbers, the decile SD
## dispersion among them, are shown, not used. Where the drift step varies
## without the measured factor's axis, the drift check itself gates
## (`.driftGateSelection()`), not these axes.
.collectActivePipelineAxes <- function(sc, elig, varied, hasQCs, hasMF) {
    want <- c(
        heldOutRmsRSD = hasQCs &&
            (length(varied) == 0L || "drift" %in% varied),
        measuredFactorAgreement = hasMF && "normalization" %in% varied
    )
    vecs <- list(
        heldOutRmsRSD = list(sc$rms, sc$bRms, "% RSD"),
        measuredFactorAgreement = list(sc$mf, sc$bMf, "log2 SD")
    )
    keep <- names(want)[want & vapply(names(want), function(nm) {
        .axisDiffers(vecs[[nm]][[1L]], elig)
    }, logical(1))]
    vecs[keep]
}

## Said whenever no selection rule was applied, whatever else blocks the
## ranking: nothing filtered the passing set.
.noQCGateSentence <- paste(
    "No QC gate was applied, so the passing set is every eligible pipeline."
)

.pipelineReferenceNote <- function(refRec, refSteps = NULL) {
    why <- if (is.null(refRec)) {
        "no such pipeline could be built from the candidates"
    } else if (identical(refRec$status, "excluded")) {
        refRec$reason
    } else if (!identical(refRec$status, "ok")) {
        sprintf("it %s: %s", refRec$status, gsub("\\s+", " ", refRec$reason))
    } else {
        "it has no score on the active criteria"
    }
    sprintf(
        paste(
            "Unranked: the margin is 10%% of the best pipeline's improvement",
            "over the reference pipeline, which applies \"none\" at every",
            "varied stage but imputation, where it keeps the grid's simplest",
            "imputer, and the reference%s could not be scored: %s. %s"
        ),
        if (is.null(refSteps)) "" else sprintf(" (%s)", refSteps),
        sub("[.[:space:]]+$", "", why), .noQCGateSentence
    )
}

.stagedOrderLead <- function(rQ, margin) {
    sprintf(
        paste(
            "Pipelines were judged in two stages (first the QC criterion,",
            "then the measured factor): %d passed stage 1 on held-out QC",
            "RSD (within %d%% margin = %.3g %% RSD: %s)."
        ),
        length(rQ$topGroup), round(100 * margin), rQ$marginAbs,
        paste(rQ$topGroup, collapse = ", ")
    )
}

.withholdHiddenRefSummary <- function(
    rule, margin, unitLabel, staged = FALSE
) {
    uTxt <- if (nzchar(unitLabel)) paste0(" ", unitLabel) else ""
    notCheckedClause <- if (isTRUE(rule$notCheckedOnHalves)) {
        paste(
            "Passing-set narrowing is also withheld (< 4 resamples), so all",
            "eligible pipelines pass."
        )
    }
    stageLead <- if (isTRUE(staged) && !is.null(rule$stage1)) {
        .stagedOrderLead(rule$stage1, margin)
    }
    refClause <- if (isTRUE(staged)) {
        sprintf(
            paste(
                "No pipeline is suggested: the reference pipeline (\"none\" at",
                "every varied stage, outside the grid) stays inside both the",
                "stage-1 and stage-2 top groups (stage-2 margin = %d%% =",
                "%.3g%s)."
            ),
            round(100 * margin), rule$marginAbs, uTxt
        )
    } else {
        sprintf(
            paste(
                "No pipeline is suggested: the reference pipeline (\"none\" at",
                "every varied stage, outside the grid) stays inside the top",
                "group (margin = %d%% = %.3g%s)."
            ),
            round(100 * margin), rule$marginAbs, uTxt
        )
    }
    paste(c(
        stageLead,
        refClause,
        .referenceStaysConclusion("pipeline", "the reference"),
        sprintf(
            "Top group among grid pipelines: %s.",
            paste(rule$topGroup, collapse = ", ")
        ),
        notCheckedClause,
        .jointNotCheckedReturnSentence
    ), collapse = " ")
}

.withholdHiddenRefRule <- function(
    rule, refId, margin, unitLabel, halves = NULL, cols = NULL, staged = FALSE
) {
    rule$suggested <- NA_character_
    rule$referenceOutsideGrid <- TRUE
    if (!is.null(halves) && !is.null(cols)) {
        halfSugs <- vapply(halves, function(h) {
            if (isTRUE(h$ranked)) h$suggested else NA_character_
        }, character(1))
        rule$agreement <- list(
            agreed = FALSE,
            suggested = halfSugs,
            whole = NA_character_,
            topGroup = lapply(halves, `[[`, "topGroup"),
            nResamples = as.integer(lengths(cols)),
            nMasks = NULL,
            outsideGrid = TRUE,
            referenceInTopGroup = TRUE
        )
        rule$candidateSet <- character()
    }
    rule$summary <- .withholdHiddenRefSummary(
        rule, margin, unitLabel, staged = staged
    )
    rule
}

.applyPipelineAxisOnce <- function(
    scores, boot, complexity, grades, eligible, refId, margin, unitLabel,
    hiddenRef, checkCT = TRUE
) {
    r <- .applySelectionRule(
        scores, boot, complexity, grades, eligible, baselineId = refId,
        margin = margin, unitLabel = unitLabel, baselineIsNone = FALSE,
        cannotTellBaseline = isTRUE(checkCT) && !isTRUE(hiddenRef)
    )
    if (hiddenRef && isTRUE(r$ranked) && isTRUE(r$inTopGroup[[refId]])) {
        r$suggested <- NA_character_
        r$referenceOutsideGrid <- TRUE
    }
    r
}

.finishPipelineNoHalves <- function(rule, refId, margin, unitLabel) {
    if (isTRUE(rule$referenceOutsideGrid)) {
        return(.withholdHiddenRefRule(rule, refId, margin, unitLabel))
    }
    rule
}

.selectPipelineAxes <- function(
    scores, bootScores, complexity, grades, eligible, refId, margin,
    unitLabel, mfWanted, hiddenRef
) {
    one <- function(boot, checkCT = TRUE) {
        .applyPipelineAxisOnce(
            scores, boot, complexity, grades, eligible, refId, margin,
            unitLabel, hiddenRef, checkCT = checkCT
        )
    }
    rule <- one(bootScores, checkCT = TRUE)
    if (!mfWanted || !isTRUE(rule$ranked)) {
        return(.finishPipelineNoHalves(rule, refId, margin, unitLabel))
    }
    nCol <- if (is.matrix(bootScores)) ncol(bootScores) else 0L
    cols <- .resampleHalves(nCol)
    fmt <- list(unitLabel = unitLabel, conclude = TRUE, noneId = NULL)
    if (is.null(cols)) {
        rule <- .notCheckedOnHalves(rule, nCol, fmt)
        return(.finishPipelineNoHalves(rule, refId, margin, unitLabel))
    }
    if (isTRUE(rule$cannotTell)) {
        rule$candidateSet <- rule$topGroup
        return(rule)
    }
    halves <- lapply(cols, function(cc) {
        one(bootScores[, cc, drop = FALSE], checkCT = FALSE)
    })
    if (isTRUE(rule$referenceOutsideGrid)) {
        return(.withholdHiddenRefRule(
            rule, refId, margin, unitLabel, halves = halves, cols = cols
        ))
    }
    .agreeOnHalves(rule, halves, lengths(cols), fmt)
}

.singleStage1Summary <- function(
    sug, complexity, mf, refId, hiddenRef, nStage1
) {
    lead <- if (nStage1 == 1L) {
        sprintf(
            paste(
                "\"%s\" (complexity %d) was the only pipeline left after",
                "stage 1, so no stage-2 comparison among alternatives took",
                "place."
            ),
            sug, complexity[[sug]]
        )
    } else {
        sprintf(
            paste(
                "\"%s\" (complexity %d) was the only stage-1 survivor scored",
                "on the measured factor, so no stage-2 comparison among",
                "alternatives took place."
            ),
            sug, complexity[[sug]]
        )
    }
    if (identical(sug, refId) || !is.finite(mf[[refId]]) ||
            !is.finite(mf[[sug]])) {
        return(lead)
    }
    refLabel <- if (isTRUE(hiddenRef)) {
        paste(
            "the reference pipeline (\"none\" at every varied stage,",
            "outside the grid)"
        )
    } else {
        sprintf("the reference pipeline (\"%s\")", refId)
    }
    if (mf[[refId]] < mf[[sug]]) {
        return(paste(lead, sprintf(
            paste(
                "However, %s scored better on the measured factor",
                "(%.3g against %.3g log2 SD)."
            ),
            refLabel, mf[[refId]], mf[[sug]]
        )))
    }
    if (mf[[refId]] > mf[[sug]]) {
        return(paste(lead, sprintf(
            paste(
                "Its measured-factor score was %.3g log2 SD",
                "(against %.3g log2 SD for %s)."
            ),
            mf[[sug]], mf[[refId]], refLabel
        )))
    }
    paste(lead, sprintf(
        "It matched %s on the measured factor (%.3g log2 SD).",
        refLabel, mf[[sug]]
    ))
}

## Two-stage selection when both held-out QC RSD and measured-factor agreement
## are active: Stage 1 selects the top group on held-out QC RSD against `refId`;
## Stage 2 runs the same selection rule on measured-factor agreement with
## eligibility restricted to Stage-1 survivors while keeping `refId` as the
## margin baseline even when `refId` did not pass Stage 1.
.applyStagedAxesOnce <- function(
    rms, bRms, mf, bMf, complexity, grades, eligible, refId, margin,
    hiddenRef, checkCT = TRUE
) {
    ids <- names(rms)
    ctBase <- isTRUE(checkCT) && !isTRUE(hiddenRef)
    rQ <- .applySelectionRule(
        rms, bRms, complexity, grades, eligible, baselineId = refId,
        margin = margin, unitLabel = "% RSD", baselineIsNone = FALSE,
        cannotTellBaseline = ctBase
    )
    if (!isTRUE(rQ$ranked)) {
        rQ$stage1 <- rQ
        return(rQ)
    }
    s1 <- stats::setNames(rQ$inTopGroup[ids] & eligible[ids], ids)
    rM <- .applySelectionRule(
        mf, bMf, complexity, grades, s1, baselineId = refId,
        margin = margin, unitLabel = "log2 SD", baselineIsNone = FALSE,
        cannotTellBaseline = ctBase
    )
    rM$stage1 <- rQ
    if (!isTRUE(rM$ranked)) {
        return(rM)
    }
    if (sum(s1 & is.finite(mf)) == 1L) {
        rM$summary <- .singleStage1Summary(
            rM$suggested, complexity, mf, refId, hiddenRef,
            length(rQ$topGroup)
        )
    }
    passed1 <- stats::setNames(as.logical(rQ$inTopGroup[ids]), ids)
    rM$passedStage1 <- passed1
    rM$inTopGroup <- stats::setNames(passed1 & rM$inTopGroup[ids], ids)
    rM$diffFromBest[!passed1] <- NA_real_
    rM$ciLower[!passed1] <- NA_real_
    rM$ciUpper[!passed1] <- NA_real_
    if (isTRUE(rQ$cannotTell) && identical(rM$suggested, refId)) {
        rM$suggested <- NA_character_
        rM$cannotTell <- TRUE
        rM$summary <- sprintf(
            paste(
                "Top group within %d%% margin (%.3g log2 SD): %s.",
                "No single pipeline is suggested: the Stage-1 QC comparison",
                "cannot tell with these data (`suggested()` returns NULL)."
            ),
            round(100 * rM$margin), rM$marginAbs,
            paste(rM$topGroup, collapse = ", ")
        )
    }
    if (hiddenRef && isTRUE(rM$inTopGroup[[refId]])) {
        rM$suggested <- NA_character_
        rM$referenceOutsideGrid <- TRUE
    }
    rM
}

.stagedResampleCount <- function(bRms, bMf) {
    if (is.matrix(bRms) && is.matrix(bMf)) {
        return(min(ncol(bRms), ncol(bMf)))
    }
    0L
}

.prependStagedLead <- function(rule, margin, stage2Prefix = FALSE) {
    prefix <- if (isTRUE(stage2Prefix)) "Stage 2 (measured factor): " else ""
    rule$summary <- paste(
        .stagedOrderLead(rule$stage1, margin),
        paste0(prefix, rule$summary)
    )
    rule
}

.stagedBootSlice <- function(bMat, cols) {
    if (is.null(cols)) bMat else bMat[, cols, drop = FALSE]
}

.finishStagedNoHalves <- function(rule, refId, margin, stage2Prefix = FALSE) {
    if (isTRUE(rule$referenceOutsideGrid)) {
        return(.withholdHiddenRefRule(
            rule, refId, margin, "log2 SD", staged = TRUE
        ))
    }
    if (isTRUE(rule$ranked)) {
        return(.prependStagedLead(rule, margin, stage2Prefix = stage2Prefix))
    }
    rule
}

.selectStagedPipelineAxes <- function(
    rms, bRms, mf, bMf, complexity, grades, eligible, refId, margin,
    mfWanted, hiddenRef
) {
    one <- function(cols, checkCT = TRUE) {
        .applyStagedAxesOnce(
            rms, .stagedBootSlice(bRms, cols), mf, .stagedBootSlice(bMf, cols),
            complexity, grades, eligible, refId, margin, hiddenRef,
            checkCT = checkCT
        )
    }
    rule <- one(NULL, checkCT = TRUE)
    if (!mfWanted || !isTRUE(rule$ranked)) {
        return(.finishStagedNoHalves(rule, refId, margin, stage2Prefix = TRUE))
    }
    nCol <- .stagedResampleCount(bRms, bMf)
    cols <- .resampleHalves(nCol)
    fmt <- list(unitLabel = "log2 SD", conclude = TRUE, noneId = NULL)
    if (is.null(cols)) {
        rule <- .notCheckedOnHalves(rule, nCol, fmt)
        return(.finishStagedNoHalves(rule, refId, margin))
    }
    if (isTRUE(rule$cannotTell)) {
        rule$candidateSet <- rule$topGroup
        return(.prependStagedLead(rule, margin, stage2Prefix = TRUE))
    }
    halves <- lapply(cols, one, checkCT = FALSE)
    if (isTRUE(rule$referenceOutsideGrid)) {
        return(.withholdHiddenRefRule(
            rule, refId, margin, "log2 SD", halves = halves, cols = cols,
            staged = TRUE
        ))
    }
    rule <- .agreeOnHalves(rule, halves, lengths(cols), fmt)
    .prependStagedLead(
        rule, margin, stage2Prefix = isTRUE(rule$agreement$agreed)
    )
}

.finalizeAxisRule <- function(rule, score, unit) {
    rule <- .markTieBreak(rule, score, unit)
    rule$summary <- sub(
        .halvesStoredSentence, .jointHalvesStoredSentence, rule$summary,
        fixed = TRUE
    )
    retRepl <- if (isTRUE(rule$notCheckedOnHalves)) {
        paste(
            "Passing-set narrowing is also withheld (< 4 resamples), so all",
            "eligible pipelines pass.", .jointNotCheckedReturnSentence
        )
    } else {
        .jointNotCheckedReturnSentence
    }
    rule$summary <- sub(
        .notCheckedReturnSentence, retRepl, rule$summary, fixed = TRUE
    )
    rule
}

.ruleSinglePipelineAxis <- function(
    axName, ax, elig, comp, grades, flags, margin, mfWanted
) {
    out <- list(
        rule = NULL, label = axName, unit = ax[[3L]], score = ax[[1L]],
        note = ""
    )
    nothing <- if (mfWanted) .pipelinesNothingCompared(ax[[1L]], elig, flags)
    if (!is.null(nothing)) {
        out$note <- paste(nothing, .noQCGateSentence)
        return(out)
    }
    refId <- flags$refId
    if (is.null(refId) || !is.finite(ax[[1L]][[refId]])) {
        out$note <- .pipelineReferenceNote(flags$refRec, flags$refSteps)
        return(out)
    }
    ## On the measured-factor route a pipeline is named only when both halves
    ## of the resamples and all resamples agree, including when only the
    ## held-out QC axis can tell the pipelines apart.
    hiddenRef <- isTRUE(flags$refHidden) && !"imputation" %in% flags$varied
    out$rule <- .finalizeAxisRule(
        .selectPipelineAxes(
            ax[[1L]], ax[[2L]], comp, grades, elig, refId = refId,
            margin = margin, unitLabel = ax[[3L]], mfWanted = mfWanted,
            hiddenRef = hiddenRef
        ),
        ax[[1L]], ax[[3L]]
    )
    out
}

.ruleStagedPipelineAxes <- function(
    axes, ids, elig, comp, grades, flags, margin, mfWanted
) {
    qcAx <- axes[["heldOutRmsRSD"]]
    mfAx <- axes[["measuredFactorAgreement"]]
    out <- list(
        rule = NULL,
        label = "heldOutRmsRSD -> measuredFactorAgreement",
        unit = "log2 SD",
        score = mfAx[[1L]],
        note = "",
        staged = TRUE
    )
    bothFinite <- stats::setNames(
        ifelse(
            is.finite(qcAx[[1L]]) & is.finite(mfAx[[1L]]),
            mfAx[[1L]], NA_real_
        ),
        ids
    )
    nothing <- if (mfWanted) .pipelinesNothingCompared(bothFinite, elig, flags)
    if (!is.null(nothing)) {
        out$note <- paste(nothing, .noQCGateSentence)
        return(out)
    }
    refId <- flags$refId
    refBad <- is.null(refId) || !is.finite(qcAx[[1L]][[refId]]) ||
        !is.finite(mfAx[[1L]][[refId]])
    if (refBad) {
        out$note <- .pipelineReferenceNote(flags$refRec, flags$refSteps)
        return(out)
    }
    hiddenRef <- isTRUE(flags$refHidden) && !"imputation" %in% flags$varied
    rule <- .selectStagedPipelineAxes(
        qcAx[[1L]], qcAx[[2L]], mfAx[[1L]], mfAx[[2L]], comp, grades, elig,
        refId = refId, margin = margin, mfWanted = mfWanted,
        hiddenRef = hiddenRef
    )
    out$rule <- .finalizeAxisRule(rule, mfAx[[1L]], "log2 SD")
    if (isTRUE(out$rule$ranked) && !is.null(out$rule$stage1)) {
        out$gateNote <- .stagedOrderLead(out$rule$stage1, margin)
    }
    out
}

## The interval rule on the active axes, with the reference as the margin's
## baseline. `rule` is NULL when there is no axis or no scored reference.
.rulePipelineAxes <- function(sc, ids, elig, comp, grades, flags, margin) {
    naV <- stats::setNames(rep(NA_real_, length(ids)), ids)
    mfWanted <- .onMeasuredFactorRoute("axes", flags)
    nothing <- if (mfWanted) .pipelinesNothingCompared(sc$mf, elig, flags)
    if (!is.null(nothing)) {
        return(list(
            rule = NULL, label = "measuredFactorAgreement", unit = "log2 SD",
            score = sc$mf, note = paste(nothing, .noQCGateSentence)
        ))
    }
    axes <- .collectActivePipelineAxes(
        sc, elig, flags$varied, flags$hasQCs, flags$hasMF
    )
    if (length(axes) == 0L) {
        return(list(
            rule = NULL, label = "none (no active technical criterion)",
            unit = "", score = naV, note = paste(
                "No held-out QC or measured-factor criterion can tell these",
                "pipelines apart.", .noQCGateSentence
            )
        ))
    }
    if (length(axes) == 1L) {
        return(.ruleSinglePipelineAxis(
            names(axes)[[1L]], axes[[1L]], elig, comp, grades, flags, margin,
            mfWanted
        ))
    }
    .ruleStagedPipelineAxes(
        axes, ids, elig, comp, grades, flags, margin, mfWanted
    )
}

## A pipeline whose normalization is the benchmark measured factor itself is
## not scored on its agreement with that factor (`.usesBenchmarkFactor()`,
## matching `assessNormalization()`).
.pipelinesUsingBenchmark <- function(entries, measuredFactor, ids) {
    stats::setNames(vapply(entries, function(e) {
        st <- e$stepArgs$normalizeSamples
        !is.null(st) && .usesBenchmarkFactor(
            as.character(st$method)[1L], st$factorColumn, measuredFactor,
            factorFeature = st$factorFeature,
            alreadyApplied = isTRUE(st$alreadyApplied)
        )
    }, logical(1)), ids)
}

## The measured-factor route: the joint check ranks on the criterion axes
## and the normalization varies with a measured factor, so its agreement
## with the factor is a criterion. Only there does a pipeline normalized by
## the factor itself lose its rank; under the drift check's gate and when
## the joint check declines, nothing is scored against the factor.
.onMeasuredFactorRoute <- function(route, flags) {
    identical(route, "axes") && isTRUE(flags$hasMF) &&
        "normalization" %in% flags$varied
}

## The score vectors with the measured-factor agreement of `mask` taken out.
## The masked pipelines are also not eligible on the route (see
## `.assemblePipelineAssessment()`), so they leave the rule as a whole
## and the passing set; the table still shows their other numbers.
.maskBenchmarkScores <- function(sc, mask) {
    if (!any(mask)) {
        return(sc)
    }
    sc$mf[mask] <- NA_real_
    sc$bMf[mask, ] <- NA_real_
    sc
}

## The measured-factor route compares nothing when fewer than two of the
## candidate pipelines could be scored: no pipeline is named, with the step
## check's reason (`.describeNothingCompared()`). NULL when at least two
## were scored.
.pipelinesNothingCompared <- function(score, elig, flags) {
    cp <- flags$compared
    scored <- unname(elig[cp$ids] & is.finite(score[cp$ids]))
    if (sum(scored) >= 2L) {
        return(NULL)
    }
    meta <- list(
        ids = cp$ids,
        usesLabels = vapply(cp$metas, `[[`, logical(1), "usesLabels"),
        baselineOnly = vapply(cp$metas, `[[`, logical(1), "baselineOnly")
    )
    .describeNothingCompared(
        cp$recs, meta, scored, "which pipeline is better",
        unname(flags$selfRef[cp$ids])
    )
}

## Where the joint check keeps the two halves when it names no pipeline: its
## `suggested()` returns a pipeline, so NULL here.
.jointHalvesStoredSentence <- paste(
    "`suggested()` returns NULL; the two halves are stored in the result's",
    "`agreement`."
)
.jointNotCheckedReturnSentence <- "`suggested()` returns NULL."

## QC criteria cannot see normalization errors caused by composition. Without
## a measured factor, a pipeline's normalization therefore never decides
## whether it passes: pipelines that differ only in their normalization pass
## together when any of them passes the QC gate on its other stages.
## Imputation, which QC RSD cannot judge either (it skips missing cells), is
## spanned the same way.
.spanStages <- function(passing, entries, elig, verbs) {
    allVerbs <- unique(unlist(lapply(entries, function(e) names(e$stepArgs))))
    rest <- setdiff(allVerbs, verbs)
    ## The prefix keeps a key non-empty when every stage is spanned: an
    ## empty name never matches when the groups are looked up.
    keys <- vapply(entries, function(e) {
        paste0("stages:", paste(
            vapply(rest, .stageSignature, character(1), entry = e),
            collapse = "|"
        ))
    }, character(1))
    groupPass <- tapply(passing, keys, any)
    as.vector(groupPass[keys]) & unname(elig)
}

## Pipelines that leave values missing while others impute (imputation
## varied, its stage "none"): held-out QC RSD skips their missing cells, so
## they are never scored against imputed pipelines.
.unimputedMask <- function(entries, varied) {
    ids <- vapply(entries, `[[`, character(1), "id")
    hit <- "imputation" %in% varied & vapply(entries, function(e) {
        st <- e$stepArgs$imputeMissing
        is.null(st) || identical(as.character(st$method), "none")
    }, logical(1))
    stats::setNames(hit, ids)
}

## The score vectors with the pipelines in `mask` taken out of the rule.
.maskScoreVectors <- function(sc, mask) {
    for (f in c("rms", "med", "dec", "mf")) {
        sc[[f]][mask] <- NA_real_
    }
    for (f in c("bRms", "bDec", "bMf")) {
        sc[[f]][mask, ] <- NA_real_
    }
    sc
}

## Whether the reference pipeline stays inside the top group, so that the
## summary says that the comparison does not show any pipeline improving on
## it beyond the margin. Not with imputation varied, and not under the drift
## check's gate when no pipeline of the grid is the reference ("none" not in
## the grid; `.noneOutsideGridNote()` says what that shows).
.referenceBlocked <- function(sel, flags) {
    if (is.null(flags$refId) || "imputation" %in% flags$varied) {
        return(TRUE)
    }
    if (isTRUE(flags$refHidden) && !is.null(flags$driftGate)) {
        return(TRUE)
    }
    isTRUE(sel$rule$referenceOutsideGrid) || isTRUE(sel$rule$cannotTell)
}

.referenceStaysIn <- function(sel, flags) {
    if (.referenceBlocked(sel, flags)) {
        return(FALSE)
    }
    isTRUE(sel$rule$inTopGroup[[flags$refId]])
}

.pipelineSummary <- function(sel, ident, ranked, passIds, flags) {
    if (ranked) {
        refIn <- .referenceStaysIn(sel, flags)
        return(paste0(sel$rule$summary, if (refIn) {
            paste(
                " The reference pipeline (\"none\" at every varied stage)",
                "stays inside the top group.",
                .referenceStaysConclusion("pipeline", "the reference")
            )
        }))
    }
    ## Without a rule, its note (why, and that no QC gate was applied) is
    ## given after any reason the stages cannot be ranked; with the
    ## drift check's gate, which drift methods pass.
    why <- c(
        if (!isTRUE(ident$canRank)) ident$reason,
        if (isTRUE(ident$canRank) || is.null(sel$rule)) sel$note,
        if (!isTRUE(ident$canRank) && !is.null(flags$mfWithhold)) {
            flags$mfWithhold
        },
        if (!is.null(sel$rule)) sel$gateNote
    )
    why <- why[nzchar(why)]
    sprintf(
        "%s Passing pipelines (%d): %s.", paste(why, collapse = " "),
        length(passIds),
        if (length(passIds) > 0L) paste(passIds, collapse = ", ") else "none"
    )
}

.pipelineNotes <- function(
    recs, metas, goal, unimputed = rep(FALSE, length(recs)),
    selfRef = rep(FALSE, length(recs)),
    unknownStudyCurve = rep(FALSE, length(recs))
) {
    vapply(seq_along(recs), function(i) {
        hr <- recs[[i]]
        if (!identical(hr$status, "ok")) return(as.character(hr$reason))
        m <- metas[[i]]
        notes <- c(
            if (isTRUE(unknownStudyCurve[i])) .curveStudyUnknownGroupsReason,
            if (isTRUE(unimputed[i])) {
                paste(
                    "not compared with imputed pipelines: held-out QC RSD",
                    "skips missing cells"
                )
            },
            if (isTRUE(selfRef[i])) "uses the benchmark measuredFactor itself",
            if (m$usesLabels) "excluded: uses group labels",
            if (m$baselineOnly) "baseline reference only",
            if (!m$preservesFoldChange && identical(goal, "foldChange")) {
                "excluded: drops logFC units"
            },
            c(hr$holdoutNote, hr$holdoutWarnNote),
            if (length(hr$scaleNote) == 1L && nzchar(hr$scaleNote)) {
                hr$scaleNote
            }
        )
        paste(notes, collapse = "; ")
    }, character(1))
}

.pipelineScoreVectors <- function(recs, ids, nB) {
    one <- function(f) {
        stats::setNames(vapply(recs, function(r) {
            if (is.null(r[[f]])) NA_real_ else as.numeric(r[[f]])
        }, numeric(1)), ids)
    }
    boot <- function(f) {
        m <- do.call(rbind, lapply(recs, function(r) {
            if (is.null(r[[f]])) rep(NA_real_, nB) else as.numeric(r[[f]])
        }))
        rownames(m) <- ids
        m
    }
    list(
        rms = one("rms"), med = one("med"), dec = one("dec"), mf = one("mf"),
        stRLE = one("stRLE"), bRms = boot("bRms"), bDec = boot("bDec"),
        bMf = boot("bMf")
    )
}

.pipelineEligibility <- function(metas, ok, goal) {
    fcOk <- identical(goal, "association") |
        vapply(metas, `[[`, logical(1), "preservesFoldChange")
    ok & !vapply(metas, `[[`, logical(1), "usesLabels") &
        !vapply(metas, `[[`, logical(1), "baselineOnly") & fcOk
}

## Candidates plus, when it is not one of them, the hidden reference.
.withReference <- function(entries, recs, ref, refRec) {
    if (is.null(ref) || !isTRUE(ref$hidden)) {
        return(list(entries = entries, recs = recs))
    }
    list(
        entries = c(entries, list(ref$entry)),
        recs = c(recs, stats::setNames(list(refRec), ref$id))
    )
}

## Decline route when both drift and measured-factor normalization vary.
.mfDriftDeclineRoute <- function(ctx, flags) {
    mfDrift <- isTRUE(flags$hasMF) &&
        all(c("drift", "normalization") %in% flags$validVaried)
    if (!mfDrift) {
        return(NULL)
    }
    if (isFALSE(ctx$driftPlan$enough)) {
        return("decline")
    }
    if (isTRUE(flags$driftStatus$uncomparable)) {
        return("declineDrift")
    }
    NULL
}

## How the joint check selects: through the drift check (`driftGate`, the
## drift step varies without a measured factor's criterion), not at all
## (`decline`: the drift step and the normalization vary with a measured
## factor, and too few QCs can be held out, `.enoughHeldOutQCs()`;
## `declineDrift`: fewer than two drift methods survived), or on the
## criterion axes (`axes`).
.pipelineSelectionRoute <- function(ctx, flags) {
    if (!is.null(ctx$driftGate)) {
        unrankedDrift <- !isTRUE(ctx$driftGate$check$ranked)
        if ("drift" %in% flags$varied || unrankedDrift) {
            return("driftGate")
        }
    }
    declineRoute <- .mfDriftDeclineRoute(ctx, flags)
    if (!is.null(declineRoute)) {
        return(declineRoute)
    }
    "axes"
}

## "Not compared: ..." sentence for excluded / held-out-refused drift methods.
.notComparedDriftSentence <- function(ds) {
    if (!isTRUE(ds$uncomparable) || length(ds$excluded) == 0L) {
        return(NULL)
    }
    notComp <- paste(
        sprintf(
            "\"%s\" (%s: %s)", ds$excluded, unname(ds$statuses),
            unname(ds$reasons)
        ),
        collapse = "; "
    )
    sprintf("Not compared: %s.", notComp)
}

## The joint check declines as a whole when too few QCs can be held out: no
## gate, no suggestion, the drift check's reason, any uncomparable drift
## exclusions/refusals, and how to judge normalization separately.
.tooFewQCsSelection <- function(ctx, allIds, driftStatus = NULL) {
    baseNote <- ctx$driftPlan$tooFewNote
    notComp <- .notComparedDriftSentence(driftStatus)
    showCounts <- isTRUE(driftStatus$uncomparable) &&
        nzchar(driftStatus$qcCounts) &&
        !grepl(driftStatus$qcCounts, baseNote, fixed = TRUE)
    qcLine <- if (showCounts) {
        sprintf("Pooled QCs: %s.", driftStatus$qcCounts)
    }
    list(
        rule = NULL,
        label = "none (too few held-out QCs to compare drift corrections)",
        unit = "",
        score = stats::setNames(rep(NA_real_, length(allIds)), allIds),
        note = paste(
            c(
                baseNote,
                notComp,
                qcLine,
                paste(
                    "The normalization can still be judged by its measured",
                    "factor: run `assessPipelines()` with the drift method",
                    "fixed (one drift method in the grid)."
                ),
                .noQCGateSentence
            ),
            collapse = " "
        )
    )
}

## Pooled QC counts by batch, preserving batch order (including 0-QC batches).
.qcCountsTable <- function(qcPos, batchVec) {
    batches <- if (is.factor(batchVec)) {
        levels(droplevels(batchVec))
    } else {
        unique(as.character(batchVec[!is.na(batchVec)]))
    }
    table(factor(as.character(batchVec[qcPos]), levels = batches))
}

## Batch vector for a drift step's `batch` column, preserving factor order
## when present in `colData(x)` and matching `.activeBatches()` when absent.
.driftBatchVec <- function(x, ctx, bCol) {
    cd <- SummarizedExperiment::colData(x)
    if (!is.null(bCol) && bCol %in% colnames(cd)) {
        return(cd[[bCol]][ctx$actSamp])
    }
    if (identical(bCol, "batch")) {
        return(rep("1", sum(ctx$actSamp)))
    }
    ctx$batchVec
}

## Distinct full `correctDrift` specifications among valid entries (preserving
## verb-level `fitOn` and `batch` settings), in first-seen order.
.pipelineDriftSpecs <- function(valid) {
    keys <- vapply(valid, .stageSignature, character(1), "correctDrift")
    keep <- !duplicated(keys)
    keys <- keys[keep]
    sets <- lapply(valid[keep], function(e) {
        st <- e$stepArgs$correctDrift
        if (is.null(st)) list(method = "none") else st
    })
    ids <- vapply(sets, function(st) as.character(st$method), character(1))
    clash <- ids %in% ids[duplicated(ids)]
    ids[clash] <- sub("^correctDrift:", "", keys[clash])
    list(sets = sets, keys = keys, ids = ids)
}

## TRUE when `avail$reason` came specifically from a pooled-QC count
## requirement (`pooledQC` or `pooledQCPerBatch`), not an earlier failure
## such as missing `injectionOrder` or too few features.
.availFailedQCCounts <- function(avail, spec, x, qcSamples, bCol) {
    for (req in intersect(spec$requires, .pooledQCCountNeeds)) {
        r <- tryCatch(
            .checkSingleRequirement(
                x, req, spec, qcSamples, batchCol = bCol
            ),
            error = function(e) NULL
        )
        sameReason <- !is.null(r) &&
            identical(as.character(r), as.character(avail$reason))
        if (sameReason) {
            return(TRUE)
        }
    }
    FALSE
}

## Clean reason for a drift candidate refused on held-out QCs.
.holdoutRefusalInfo <- function(spec, st, mRecs, bCol) {
    refusal <- .heldOutRefusal("drift", spec, st)
    reason <- if (!is.na(refusal)) {
        .sanitizeMethodsReason(refusal)
    } else {
        bad <- Filter(function(r) {
            identical(r$status, "ok") && !is.null(r$holdoutNote) &&
                identical(r$holdoutFailedVerb, "correctDrift")
        }, mRecs)
        raw <- if (length(bad) > 0L) bad[[1L]]$holdoutNote else "not scored"
        .sanitizeMethodsReason(
            sub("^not scored on held-out QCs:\\s*", "", raw)
        )
    }
    list(
        status = "not scored on held-out QCs", reason = reason,
        qcShort = FALSE, holdoutRefused = TRUE,
        batchCol = bCol, lowBatches = character()
    )
}

.resolvePipelineDriftFitIdx <- function(x, st, spec, qcUse) {
    fitTarget <- if (is.null(st$fitOn)) spec$fitOn else st$fitOn
    if (identical(fitTarget, "pooledQC") &&
            sum(.selectSampleMask(x, "qc", qcSamples = qcUse)) == 0L) {
        return(NULL)
    }
    tryCatch(
        .resolveFitOn(x, fitOn = fitTarget, qcSamples = qcUse),
        error = function(e) NULL
    )
}

.pipelineHasUnknownStudyCurve <- function(x, entry, topQcSamples = NULL) {
    st <- entry$stepArgs$correctDrift
    if (!isTRUE(entry$validOrder) || is.null(st)) {
        return(FALSE)
    }
    spec <- .method("drift", st$method)
    if (spec$id %in% c("none", "linear", "tGAM")) {
        return(FALSE)
    }
    qcUse <- if (!is.null(st$qcSamples)) st$qcSamples else topQcSamples
    fitIdx <- .resolvePipelineDriftFitIdx(x, st, spec, qcUse)
    if (is.null(fitIdx)) {
        return(FALSE)
    }
    .isCurveStudyUnknownGroups(
        x, spec, fitIdx, group = st$group,
        viaQcSamples = .isViaQcSamples(st$fitOn, qcUse)
    )
}

.pipelineHasDriftCurveRefusal <- function(x, entry, topQcSamples = NULL) {
    st <- entry$stepArgs$correctDrift
    if (!isTRUE(entry$validOrder) || is.null(st)) {
        return(FALSE)
    }
    spec <- .method("drift", st$method)
    !is.null(.driftStepCurveRefusal(
        st, spec, x, list(qcSamples = topQcSamples)
    ))
}

.driftStepCurveRefusal <- function(st, spec, x, ctx) {
    fitTarget <- if (is.null(st$fitOn)) spec$fitOn else st$fitOn
    qcUse <- if (!is.null(st$qcSamples)) st$qcSamples else ctx$qcSamples
    viaQc <- !is.null(qcUse) &&
        (is.null(st$fitOn) || identical(st$fitOn, "pooledQC"))
    tryCatch({
        if (identical(fitTarget, "pooledQC") &&
                sum(.selectSampleMask(x, "qc", qcSamples = qcUse)) == 0L) {
            NULL
        } else {
            fIdx <- .resolveFitOn(x, fitOn = fitTarget, qcSamples = qcUse)
            .driftCurveRefusalReason(
                x, spec, fIdx, group = st$group, viaQcSamples = viaQc
            )
        }
    }, error = function(e) NULL)
}

.driftStepPreflightQc <- function(st, ctx) {
    if (!is.null(st$fitOn) && !identical(st$fitOn, "pooledQC")) {
        return(NULL)
    }
    .orDefault(st$qcSamples, ctx$qcSamples)
}

## Why one drift candidate failed/was excluded at `correctDrift` or could not
## be scored on held-out QCs. Uses the step's own `batch` column (`"batch"`
## by default) and mirrors `.preflightDrift()` for `"linear"` with explicit
## non-pooledQC `fitOn`.
.driftMethodExclusionInfo <- function(st, mRecs, x, ctx, isHoldoutRefused) {
    spec <- .effectiveDriftSpec(.method("drift", st$method), st$fitOn)
    bCol <- if (is.null(st$batch)) "batch" else st$batch
    if (isTRUE(isHoldoutRefused)) {
        return(.holdoutRefusalInfo(spec, st, mRecs, bCol))
    }
    curveRefuse <- .driftStepCurveRefusal(st, spec, x, ctx)
    if (!is.null(curveRefuse)) {
        return(list(
            status = "failed",
            reason = .sanitizeMethodsReason(curveRefuse),
            qcShort = FALSE, holdoutRefused = FALSE,
            batchCol = bCol, lowBatches = character()
        ))
    }
    avail <- tryCatch(
        .evaluateMethodAvailability(
            x = x, spec = spec, from = ctx$layerName,
            qcSamples = .driftStepPreflightQc(st, ctx),
            groupCol = .orDefault(st$group, "group"), batchCol = bCol
        ),
        error = function(e) list(ok = FALSE, reason = conditionMessage(e))
    )
    if (!isTRUE(avail$ok)) {
        qcShort <- .availFailedQCCounts(avail, spec, x, ctx$qcSamples, bCol)
        low <- if (qcShort) {
            qb <- .qcCountsTable(ctx$qcPos, .driftBatchVec(x, ctx, bCol))
            names(qb)[as.integer(qb) < .minPooledQC(spec)]
        } else {
            character()
        }
        return(list(
            status = "excluded",
            reason = .sanitizeMethodsReason(avail$reason),
            qcShort = qcShort, holdoutRefused = FALSE,
            batchCol = bCol, lowBatches = low
        ))
    }
    bad <- Filter(function(r) {
        identical(r$status, "failed") && identical(r$failedVerb, "correctDrift")
    }, mRecs)
    rawWhy <- if (length(bad) > 0L) bad[[1L]]$reason else "not scored"
    list(
        status = "failed",
        reason = .sanitizeMethodsReason(rawWhy),
        qcShort = FALSE, holdoutRefused = FALSE,
        batchCol = bCol, lowBatches = character()
    )
}

## TRUE when every pipeline of a drift key failed specifically at
## `correctDrift` (downstream stage failures never count as drift failures).
.driftKeyFailedAtDrift <- function(mRecs) {
    all(vapply(mRecs, function(r) {
        identical(r$status, "failed") && identical(r$failedVerb, "correctDrift")
    }, logical(1)))
}

## TRUE when a drift key survived `correctDrift` in the full tree but its own
## `correctDrift` step cannot be scored on held-out QCs (either a registered
## `.heldOutRefusals` drift method or held-out replay failing specifically at
## `correctDrift`). Never blames `"none"` or downstream holdout refusals.
.driftKeyHoldoutRefused <- function(st, mRecs, failedAtDrift) {
    if (isTRUE(failedAtDrift) || identical(st$method, "none")) {
        return(FALSE)
    }
    spec <- .method("drift", st$method)
    if (!is.na(.heldOutRefusal("drift", spec, st))) {
        return(TRUE)
    }
    okRecs <- Filter(function(r) identical(r$status, "ok"), mRecs)
    length(okRecs) > 0L && all(vapply(okRecs, function(r) {
        !is.null(r$holdoutNote) &&
            identical(r$holdoutFailedVerb, "correctDrift")
    }, logical(1)))
}

## Short batches (in batch order) and pooled-QC count phrase across the batch
## column(s) of any QC-excluded drift methods.
.summarizeShortBatches <- function(infos, x, ctx) {
    qcInfos <- Filter(function(inf) isTRUE(inf$qcShort), infos)
    if (length(qcInfos) == 0L) {
        return(list(shortBatches = character(), qcCounts = ""))
    }
    bCols <- unique(vapply(qcInfos, `[[`, character(1), "batchCol"))
    allLow <- unique(unlist(lapply(qcInfos, `[[`, "lowBatches")))
    if (length(bCols) == 1L) {
        bVec <- .driftBatchVec(x, ctx, bCols[[1L]])
        qb <- .qcCountsTable(ctx$qcPos, bVec)
        return(list(
            shortBatches = names(qb)[names(qb) %in% allLow],
            qcCounts = .qcCountsPhrase(ctx$qcPos, bVec)
        ))
    }
    phrases <- vapply(bCols, function(bc) {
        sprintf("%s: %s", bc, .qcCountsPhrase(
            ctx$qcPos, .driftBatchVec(x, ctx, bc)
        ))
    }, character(1))
    list(shortBatches = allLow, qcCounts = paste(phrases, collapse = "; "))
}

## Whether a drift-varying grid had at least one drift candidate fail or be
## excluded at `correctDrift` and left fewer than two comparable drift
## methods on held-out QCs.
## Downstream stage failures, non-invertible scales, and downstream holdout
## refusals never count as drift failures, and full-QC cohorts with zero
## `correctDrift` failures return `uncomparable = FALSE`.
.pipelineDriftStatus <- function(
    x, entries, recs, ok, pIds, validMask, validVaried, ctx
) {
    if (!"drift" %in% validVaried) {
        return(NULL)
    }
    dm <- .pipelineDriftSpecs(entries[validMask])
    eKeys <- rep(NA_character_, length(entries))
    eKeys[validMask] <- vapply(
        entries[validMask], .stageSignature, character(1), "correctDrift"
    )
    recsByKey <- lapply(dm$keys, function(k) {
        recs[pIds[validMask & eKeys == k]]
    })
    failedAtDrift <- vapply(recsByKey, .driftKeyFailedAtDrift, logical(1))
    if (!any(failedAtDrift)) {
        return(list(uncomparable = FALSE))
    }
    holdoutRef <- vapply(seq_along(dm$keys), function(j) {
        .driftKeyHoldoutRefused(dm$sets[[j]], recsByKey[[j]], failedAtDrift[j])
    }, logical(1))
    comparable <- !(failedAtDrift | holdoutRef)
    if (sum(comparable) >= 2L) {
        return(list(uncomparable = FALSE))
    }
    exclIdx <- which(failedAtDrift | holdoutRef)
    infos <- lapply(exclIdx, function(j) {
        .driftMethodExclusionInfo(
            dm$sets[[j]], recsByKey[[j]], x, ctx, holdoutRef[j]
        )
    })
    exclIds <- dm$ids[exclIdx]
    qcShortVec <- vapply(infos, `[[`, logical(1), "qcShort")
    hoVec <- vapply(infos, `[[`, logical(1), "holdoutRefused")
    sb <- .summarizeShortBatches(infos, x, ctx)
    list(
        uncomparable = TRUE, scored = dm$ids[comparable],
        excluded = exclIds,
        statuses = stats::setNames(
            vapply(infos, `[[`, character(1), "status"), exclIds
        ),
        reasons = stats::setNames(
            vapply(infos, `[[`, character(1), "reason"), exclIds
        ),
        qcExcluded = exclIds[qcShortVec],
        holdoutRefused = exclIds[hoVec],
        shortBatches = sb$shortBatches,
        qcCounts = sb$qcCounts
    )
}

## The joint check declines as a whole on the measured-factor route when
## drift varies in the grid but fewer than two drift methods survived.
.uncomparableDriftSelection <- function(flags, allIds) {
    ds <- flags$driftStatus
    lead <- if (length(ds$scored) == 1L) {
        sprintf(
            paste(
                "No suggestion: only one drift method could be scored",
                "(\"%s\"), so drift corrections could not be compared."
            ),
            ds$scored[[1L]]
        )
    } else {
        paste(
            "No suggestion: no drift method could be scored, so drift",
            "corrections could not be compared."
        )
    }
    qcLine <- if (nzchar(ds$qcCounts)) {
        sprintf("Pooled QCs: %s.", ds$qcCounts)
    }
    list(
        rule = NULL,
        label = "none (drift corrections could not be compared)",
        unit = "",
        score = stats::setNames(rep(NA_real_, length(allIds)), allIds),
        note = paste(
            c(
                lead,
                .notComparedDriftSentence(ds),
                qcLine,
                paste(
                    "The normalization can still be judged by its measured",
                    "factor: run `assessPipelines()` with the drift method",
                    "fixed (one drift method in the grid)."
                ),
                .noQCGateSentence
            ),
            collapse = " "
        )
    )
}

## Number of distinct normalization specifications among `entries[mask]`.
.nDistinctNormMethods <- function(entries, mask) {
    sub <- entries[mask]
    if (length(sub) == 0L) {
        return(0L)
    }
    length(unique(vapply(
        sub, .stageSignature, character(1), verbName = "normalizeSamples"
    )))
}

.rerouteToDriftGate <- function(entries, mask, elig, flags, ctx, selfRef,
                                varied) {
    elig[selfRef] <- FALSE
    flags$selfRef <- selfRef
    flags$varied <- varied
    if (is.null(ctx$driftGate) && is.function(ctx$runDriftCheck)) {
        ctx$driftGate <- ctx$runDriftCheck(entries[mask])
    }
    route <- if (!is.null(ctx$driftGate)) "driftGate" else "axes"
    list(route = route, elig = elig, flags = flags, ctx = ctx)
}

.resolveCollapsedMF <- function(entries, pIds, elig, flags, ctx, rawSelfRef,
                                remElig) {
    remVaried <- .variedStagesInPipelines(entries, remElig)
    if ("drift" %in% remVaried) {
        return(.rerouteToDriftGate(
            entries, !rawSelfRef[pIds], elig, flags, ctx,
            rawSelfRef, remVaried
        ))
    }
    elig[rawSelfRef] <- FALSE
    if (sum(remElig) >= 2L) {
        flags$varied <- remVaried
    }
    flags$selfRef <- rawSelfRef
    list(route = "axes", elig = elig, flags = flags, ctx = ctx)
}

## Resolves self-referential `measuredFactor` exclusions and the selection
## route. When `measuredFactor` is set and fewer than two distinct
## normalization methods remain among eligible non-self-referential
## pipelines, `measuredFactorAgreement` is dropped as an active ranking axis:
## drift-varying grids route through `driftGate`, while non-drift grids with
## fewer than two eligible pipelines keep `.pipelinesNothingCompared()`.
.resolveRouteAndSelfRef <- function(entries, allEntries, allIds, pIds,
                                    elig, flags, ctx) {
    mfActive <- isTRUE(flags$hasMF) && "normalization" %in% flags$varied
    rawSelfRef <- if (mfActive) {
        .pipelinesUsingBenchmark(allEntries, ctx$measuredFactor, allIds)
    } else {
        stats::setNames(rep(FALSE, length(allIds)), allIds)
    }
    remElig <- (elig & !rawSelfRef)[pIds]
    collapsed <- mfActive && any(rawSelfRef[pIds]) &&
        .nDistinctNormMethods(entries, remElig) < 2L
    if (collapsed) {
        return(.resolveCollapsedMF(
            entries, pIds, elig, flags, ctx, rawSelfRef, remElig
        ))
    }
    needsDrift <- !mfActive && is.null(ctx$driftGate) &&
        "drift" %in% flags$varied
    if (needsDrift && is.function(ctx$runDriftCheck)) {
        ctx$driftGate <- ctx$runDriftCheck(entries)
    }
    route <- .pipelineSelectionRoute(ctx, flags)
    flags$selfRef <- rawSelfRef & .onMeasuredFactorRoute(route, flags)
    elig[flags$selfRef] <- FALSE
    list(route = route, elig = elig, flags = flags, ctx = ctx)
}

.lowSupportMFWithhold <- function(covInfo, allIds) {
    suppTxt <- paste(
        sprintf(
            "\"%s\" (%d/%d)", allIds[covInfo$eligBase],
            covInfo$nSupp[covInfo$eligBase], covInfo$nBench
        ),
        collapse = ", "
    )
    lowTxt <- paste(
        sprintf(
            "\"%s\" (%d/%d)", allIds[covInfo$lowSuppMask],
            covInfo$nSupp[covInfo$lowSuppMask], covInfo$nBench
        ),
        collapse = ", "
    )
    sprintf(
        paste(
            "No suggestion: pipeline(s) %s have fewer than 4",
            "benchmark-supported study sample(s), so comparable",
            "pipelines cannot be ranked on a shared sample set.",
            "Per-pipeline support: %s."
        ),
        lowTxt, suppTxt
    )
}

.alignPipelineCommonMF <- function(sc, recs, allIds, elig, flags, ctx) {
    if (is.null(ctx$mfLog2)) {
        return(list(sc = sc, cov = NULL, withhold = NULL))
    }
    studyIds <- colnames(ctx$rawLog2)[ctx$studyPos]
    estList <- lapply(allIds, function(id) recs[[id]]$estF)
    hasEst <- vapply(estList, function(ef) !is.null(ef), logical(1))
    eligBase <- unname(
        elig[allIds] & !flags$unimputed & !flags$selfRef & hasEst
    )
    covInfo <- .normCommonSupportInfo(
        estList, ctx$mfLog2, studyIds, eligBase, allIds
    )
    .warnPartialNormCoverage(covInfo, allIds)
    if (any(covInfo$lowSuppMask)) {
        return(list(
            sc = sc, cov = covInfo,
            withhold = .lowSupportMFWithhold(covInfo, allIds)
        ))
    }
    if (sum(covInfo$compMask) < 2L) {
        return(list(sc = sc, cov = covInfo, withhold = NULL))
    }
    if (covInfo$nCommon < 4L) {
        return(list(
            sc = sc, cov = covInfo,
            withhold = sprintf(
                paste(
                    "No suggestion: comparable pipelines share only %d/%d",
                    "benchmark-supported study sample(s) (need at least 4)."
                ),
                covInfo$nCommon, covInfo$nBench
            )
        ))
    }
    if (covInfo$nCommon < covInfo$nBench) {
        mfBoot <- .stratifiedBootIndices(rep("1", covInfo$nCommon), ctx$nB)
        for (i in seq_along(allIds)) {
            ag <- .scoreOneNormCommonMF(
                estList[[i]], ctx$mfLog2, covInfo$commonMask, mfBoot
            )
            sc$mf[allIds[i]] <- ag$score
            sc$bMf[allIds[i], ] <- ag$boot
        }
    }
    withhold <- if (covInfo$commonCov < .minNormCommonCoverage) {
        sprintf(
            paste(
                "No suggestion: comparable pipelines overlap on only %d/%d",
                "(%.0f%%) benchmark-supported study samples (< %.0f%%",
                "minimum)."
            ),
            covInfo$nCommon, covInfo$nBench, 100 * covInfo$commonCov,
            100 * .minNormCommonCoverage
        )
    }
    list(sc = sc, cov = covInfo, withhold = withhold)
}

.maybeAlignPipelineMF <- function(sc, route, flags, recs, allIds, elig, ctx) {
    if (!.onMeasuredFactorRoute(route, flags)) {
        return(list(sc = sc, cov = NULL, withhold = NULL))
    }
    .alignPipelineCommonMF(sc, recs, allIds, elig, flags, ctx)
}

.applyMFWithhold <- function(sel, withhold) {
    if (!is.null(withhold) && !is.null(sel$rule)) {
        sel$rule <- .withholdRanking(sel$rule, withhold)
        sel$note <- withhold
    }
    sel
}

.assemblePipelineAssessment <- function(
    x, entries, scored, ref, ctx, goal, margin, nBoot
) {
    pIds <- vapply(entries, `[[`, character(1), "id")
    refRec <- if (is.null(ref)) {
        NULL
    } else if (isTRUE(ref$hidden)) {
        scored$refRecord
    } else {
        scored$records[[ref$id]]
    }
    all <- .withReference(entries, scored$records, ref, refRec)
    allIds <- names(all$recs)
    metas <- lapply(all$entries, function(e) .pipelineMetaFlags(e$stepArgs, x))
    ok <- vapply(all$recs, function(r) identical(r$status, "ok"), logical(1))
    unkCurve <- stats::setNames(vapply(
        all$entries, .pipelineHasUnknownStudyCurve, logical(1),
        x = x, topQcSamples = ctx$qcSamples
    ), allIds)
    curveRef <- stats::setNames(vapply(
        all$entries, .pipelineHasDriftCurveRefusal, logical(1),
        x = x, topQcSamples = ctx$qcSamples
    ), allIds)
    elig <- stats::setNames(
        .pipelineEligibility(metas, ok, goal) & !unkCurve & !curveRef,
        allIds
    )
    elig[setdiff(allIds, pIds)] <- FALSE
    for (nm in allIds[unkCurve]) {
        all$recs[[nm]]$unknownStudyCurve <- TRUE
    }
    grades <- lapply(all$entries, function(e) .pipelineGrades(e$stepArgs))
    comp <- stats::setNames(
        vapply(metas, `[[`, integer(1), "complexity"), allIds
    )
    validMask <- vapply(entries, function(e) isTRUE(e$validOrder), logical(1))
    validVaried <- .variedStagesInPipelines(entries, validMask)
    flags <- list(
        varied = .variedStagesInPipelines(entries, (ok & elig)[pIds]),
        validVaried = validVaried,
        hasQCs = ctx$hasQCs, hasMF = !is.null(ctx$mfLog2),
        measuredFactor = ctx$measuredFactor,
        refId = if (!is.null(refRec)) ref$id, refRec = refRec,
        refSteps = if (!is.null(ref)) {
            .formatPipelineShortLabel(ref$entry$stepArgs)
        },
        nEval = length(ctx$evalQCPos), designCheck = ctx$designCheck
    )
    flags$driftStatus <- .pipelineDriftStatus(
        x, entries, all$recs, ok, pIds, validMask, validVaried, ctx
    )
    flags$unknownStudyCurve <- unkCurve
    flags$refHidden <- !is.null(ref) && isTRUE(ref$hidden)
    flags$compared <- list(
        recs = all$recs[pIds], metas = metas[match(pIds, allIds)], ids = pIds
    )
    resolved <- .resolveRouteAndSelfRef(
        entries, all$entries, allIds, pIds, elig, flags, ctx
    )
    route <- resolved$route
    elig <- resolved$elig
    flags <- resolved$flags
    ctx <- resolved$ctx
    flags$unimputed <- .unimputedMask(all$entries, flags$varied)
    ## Under the drift check's gate, or when the joint check declines for
    ## too few held-out QCs, the reason is given once, by that route.
    ident <- .checkPipelineIdentifiability(
        flags$varied, ctx$hasQCs || route != "axes", flags$hasMF, ctx$qcNote
    )
    sc <- .pipelineScoreVectors(all$recs, allIds, ctx$nB)
    mfAlign <- .maybeAlignPipelineMF(
        sc, route, flags, all$recs, allIds, elig, ctx
    )
    sc <- mfAlign$sc
    sel <- switch(
        route,
        driftGate = .driftGateSelection(
            ctx$driftGate, all$entries, allIds, elig, comp, margin,
            flags$varied, flags$unimputed | flags$selfRef
        ),
        decline = .tooFewQCsSelection(ctx, allIds, flags$driftStatus),
        declineDrift = .uncomparableDriftSelection(flags, allIds),
        .rulePipelineAxes(
            .maskBenchmarkScores(
                .maskScoreVectors(sc, flags$unimputed), flags$selfRef
            ),
            allIds, elig, comp,
            stats::setNames(
                vapply(grades, `[[`, character(1), "weakest"), allIds
            ),
            flags, margin
        )
    )
    sel <- .applyMFWithhold(sel, mfAlign$withhold)
    flags$mfWithhold <- mfAlign$withhold
    if (!is.null(mfAlign$cov)) {
        flags$mfCoverage <- c(mfAlign$cov, list(ids = allIds))
    }
    flags$driftGate <- if (identical(route, "driftGate")) ctx$driftGate
    flags$heldOutRecord <- if (route %in% c("decline", "declineDrift")) {
        ctx$driftPlan$record
    }
    driftUncompared <- isTRUE(flags$driftStatus$uncomparable) &&
        !(identical(route, "driftGate") && isTRUE(ctx$driftGate$check$ranked))
    flags$driftExclusion <- if (driftUncompared) {
        flags$driftStatus[c(
            "scored", "excluded", "statuses", "reasons",
            "qcExcluded", "holdoutRefused", "shortBatches", "qcCounts"
        )]
    }
    gate <- .pipelineGate(sel, ident, elig, all$entries, flags)
    .buildPipelineResultList(
        entries, scored, metas[seq_along(pIds)], grades[seq_along(pIds)], sc,
        sel, gate, flags, ident, ref, goal, nBoot, elig[pIds]
    )
}

## TRUE when no ranked, half-checked selection rule narrows the passing set.
.isPipelineGateWithheld <- function(rule) {
    is.null(rule) || isTRUE(rule$notCheckedOnHalves) || !isTRUE(rule$ranked)
}

## Passing set for `assessRobustness()`: the eligible pipelines inside the
## interval rule's top group (every eligible pipeline when no rule could be
## computed), spanning every normalization when it could not be gated, every
## imputation, batch correction, transformation, and feature scaling when
## those stages vary.
.pipelineGate <- function(sel, ident, elig, allEntries, flags) {
    gateWithheld <- .isPipelineGateWithheld(sel$rule)
    passing <- if (gateWithheld) elig else sel$rule$inTopGroup & elig
    normUngated <- "normalization" %in% flags$varied && !flags$hasMF
    impUngated <- "imputation" %in% flags$varied
    batchUngated <- "batch" %in% flags$varied
    transUngated <- "transformation" %in% flags$varied
    scaleUngated <- "scaling" %in% flags$varied
    spanned <- c(
        if (normUngated) "normalizeSamples", if (impUngated) "imputeMissing",
        if (batchUngated) "correctBatch", if (transUngated) "transformValues",
        if (scaleUngated) "scaleFeatures"
    )
    if (length(spanned) > 0L) {
        passing <- stats::setNames(
            .spanStages(passing, allEntries, elig, spanned), names(elig)
        )
    }
    ranked <- !is.null(sel$rule) && isTRUE(ident$canRank) &&
        isTRUE(sel$rule$ranked)
    list(
        passing = passing, ranked = ranked,
        normalizationGated = !normUngated, imputationGated = !impUngated,
        batchGated = !batchUngated, transformationGated = !transUngated,
        scalingGated = !scaleUngated,
        qcGateApplied = !is.null(sel$rule) && !gateWithheld,
        unimputed = flags$unimputed,
        selfRef = flags$selfRef,
        unknownStudyCurve = flags$unknownStudyCurve
    )
}

.pipelineRuleColumns <- function(sel, pIds) {
    naV <- rep(NA_real_, length(pIds))
    r <- sel$rule
    pick <- function(v) if (is.null(r)) naV else unname(v[pIds])
    list(
        primaryScore = unname(sel$score[pIds]),
        diffFromBest = pick(r$diffFromBest),
        ciLower = pick(r$ciLower),
        ciUpper = pick(r$ciUpper),
        passedStage1 = if (!is.null(r) && !is.null(r$passedStage1)) {
            unname(r$passedStage1[pIds])
        },
        inTopGroup = if (is.null(r)) {
            rep(FALSE, length(pIds))
        } else {
            unname(r$inTopGroup[pIds])
        }
    )
}

.pipelineTable <- function(
    entries, scored, metas, grades, sc, sel, gate, goal, suggestable
) {
    pIds <- vapply(entries, `[[`, character(1), "id")
    recs <- scored$records[pIds]
    rc <- .pipelineRuleColumns(sel, pIds)
    tbl <- data.frame(
        candidate = pIds,
        steps = vapply(entries, function(e) {
            .formatPipelineShortLabel(e$stepArgs)
        }, character(1)),
        status = vapply(recs, function(r) as.character(r$status), ""),
        complexity = vapply(metas, `[[`, integer(1), "complexity"),
        grade = vapply(grades, `[[`, character(1), "shown"),
        usesLabels = vapply(metas, `[[`, logical(1), "usesLabels"),
        baselineOnly = vapply(metas, `[[`, logical(1), "baselineOnly"),
        primaryScore = rc$primaryScore, diffFromBest = rc$diffFromBest,
        ciLower = rc$ciLower, ciUpper = rc$ciUpper,
        inTopGroup = rc$inTopGroup,
        suggestable = unname(suggestable),
        passing = unname(gate$passing[pIds]),
        heldOutRmsRSD = unname(sc$rms[pIds]),
        heldOutMedianRSD = unname(sc$med[pIds]),
        decileSDCV = unname(sc$dec[pIds]),
        measuredFactorAgreement = unname(sc$mf[pIds]),
        studyRLEOffset = unname(sc$stRLE[pIds]),
        hash = vapply(entries, function(e) {
            if (is.null(e$pipeline)) NA_character_ else e$pipeline$hash
        }, character(1)),
        reason = .withDriftCheckNotes(
            .pipelineNotes(
                recs, metas, goal, unname(gate$unimputed[pIds]),
                unname(gate$selfRef[pIds]),
                unname(gate$unknownStudyCurve[pIds])
            ),
            sel$driftNotes[pIds]
        ),
        row.names = NULL, stringsAsFactors = FALSE
    )
    if (!is.null(rc$passedStage1)) {
        pos <- match("inTopGroup", colnames(tbl))
        tbl <- cbind(
            tbl[, seq_len(pos - 1L), drop = FALSE],
            passedStage1 = rc$passedStage1,
            tbl[, seq(pos, ncol(tbl)), drop = FALSE]
        )
        row.names(tbl) <- NULL
    }
    tbl
}

## The drift check's own status of a pipeline's drift method, after the
## pipeline's other notes (nothing to add without the drift check's gate).
.withDriftCheckNotes <- function(notes, driftNotes) {
    if (is.null(driftNotes)) {
        return(notes)
    }
    .joinNotes(notes, driftNotes)
}

.buildPipelineResultList <- function(
    entries, scored, metas, grades, sc, sel, gate, flags, ident, ref, goal,
    nBoot, suggestable
) {
    tbl <- .pipelineTable(
        entries, scored, metas, grades, sc, sel, gate, goal, suggestable
    )
    passIds <- tbl$candidate[tbl$passing]
    sugId <- if (gate$ranked) sel$rule$suggested else NA_character_
    c(list(
        ranked = gate$ranked,
        primaryCriterion = sel$label,
        primaryUnit = sel$unit,
        suggested = sugId,
        suggestedPipeline = if (!is.na(sugId)) {
            entries[[match(sugId, tbl$candidate)]]$pipeline
        },
        topGroup = if (gate$ranked) sel$rule$topGroup else character(),
        passingPipelines = stats::setNames(lapply(passIds, function(id) {
            entries[[match(id, tbl$candidate)]]$pipeline
        }), passIds),
        marginAbs = if (is.null(sel$rule)) NA_real_ else sel$rule$marginAbs,
        nResamples = as.integer(nBoot)
    ), if (gate$ranked) .agreementFields(sel$rule),
    .tieBreakFields(if (gate$ranked) sel$rule), list(
        summary = paste(c(
            .pipelineSummary(sel, ident, gate$ranked, passIds, flags),
            .designCheckSentences(flags$designCheck)
        ), collapse = " "),
        table = tbl,
        diagnostics = .pipelineDiagnostics(
            entries, scored, flags, ident, ref, gate, tbl, sel = sel
        ),
        plotData = list()
    ))
}

.stagedCriteriaDiagnostics <- function(sel) {
    if (!isTRUE(sel$staged) || is.null(sel$rule) ||
            is.null(sel$rule$stage1) || !isTRUE(sel$rule$ranked)) {
        return(NULL)
    }
    rQ <- sel$rule$stage1
    list(stagedCriteria = list(
        applied = TRUE,
        order = c("heldOutRmsRSD", "measuredFactorAgreement"),
        stage1 = list(
            criterion = "heldOutRmsRSD",
            unit = "% RSD",
            bestId = rQ$bestId,
            marginAbs = rQ$marginAbs,
            topGroup = rQ$topGroup
        ),
        stage2 = list(
            criterion = "measuredFactorAgreement",
            unit = "log2 SD",
            bestId = sel$rule$bestId,
            marginAbs = sel$rule$marginAbs,
            topGroup = sel$rule$topGroup
        )
    ))
}

.pipelineDiagnostics <- function(
    entries, scored, flags, ident, ref, gate, tbl, sel = NULL
) {
    okMask <- tbl$status == "ok"
    totalSteps <- sum(vapply(entries[okMask], function(e) {
        length(e$pipeline$steps)
    }, integer(1)))
    c(
        list(
            variedStages = flags$varied,
            identifiable = ident$canRank,
            normalizationGated = gate$normalizationGated,
            imputationGated = gate$imputationGated,
            batchGated = gate$batchGated,
            transformationGated = gate$transformationGated,
            scalingGated = gate$scalingGated,
            qcGateApplied = gate$qcGateApplied,
            nEvaluatedQCs = flags$nEval,
            designConfounding = .storedDesignCheck(flags$designCheck),
            reference = .referenceDiagnostics(ref, flags$refRec),
            prefixTree = list(
                totalStepsRequested = totalSteps,
                uniqueStepExecutions = scored$uniqueRuns,
                stepsSaved = max(0L, totalSteps - scored$uniqueRuns)
            )
        ),
        if (identical(flags$measuredFactor, "specificGravity")) {
            list(specificGravityTransform = "SG - 1")
        },
        if (!is.null(flags[["mfCoverage"]])) {
            cov <- flags[["mfCoverage"]]
            list(measuredFactorCoverage = list(
                nBenchmarkSamples = cov$nBench,
                nCommonSamples = cov$nCommon,
                commonCoverageFrac = cov$commonCov,
                minRequiredCoverage = .minNormCommonCoverage,
                commonSampleIds = cov$commonIds,
                perCandidateSupported = stats::setNames(cov$nSupp, cov$ids)
            ))
        },
        .stagedCriteriaDiagnostics(sel),
        .driftGateDiagnostics(
            flags$driftGate, flags$heldOutRecord, flags$driftExclusion
        ),
        if (any(flags$unknownStudyCurve) ||
                isTRUE(flags$driftGate$check$diagnostics$unknownStudyCurve)) {
            list(unknownStudyCurve = TRUE)
        }
    )
}

## The drift check that gated the pipelines, as stored, and its record of
## the held-out QCs (`tooFewHeldOutQCs` and the numbers); why there is no
## drift check (`driftGateReason`); or, when the joint check declined for
## too few held-out QCs or uncomparable drift methods, that record and any
## `driftExclusion` details for `methodsText()`. Nothing on other routes.
.driftGateDiagnostics <- function(
    driftGate, heldOutRecord = NULL, driftExclusion = NULL
) {
    excl <- if (!is.null(driftExclusion)) {
        list(driftExclusion = driftExclusion)
    }
    if (is.null(driftGate)) {
        return(c(as.list(heldOutRecord), excl))
    }
    dc <- driftGate$check
    if (is.null(dc)) {
        return(c(list(driftGateReason = driftGate$reason), excl))
    }
    rec <- dc$diagnostics[intersect(
        c("tooFewHeldOutQCs", "minHeldOutQCs", "qcsPerBatchNeeded"),
        names(dc$diagnostics)
    )]
    c(list(driftCheck = dc), rec, excl)
}

## The margin's reference as stored: its steps, whether it was scored and,
## when it was not, why.
.referenceDiagnostics <- function(ref, refRec) {
    list(
        id = if (is.null(ref)) NA_character_ else ref$id,
        hidden = !is.null(ref) && isTRUE(ref$hidden),
        steps = if (!is.null(ref)) {
            .formatPipelineShortLabel(ref$entry$stepArgs)
        } else {
            NA_character_
        },
        status = if (is.null(refRec)) {
            "not scored"
        } else {
            as.character(refRec$status)
        },
        reason = if (is.null(refRec)) {
            NA_character_
        } else {
            gsub("\\s+", " ", paste(refRec$reason, collapse = " "))
        }
    )
}

## Scores the candidates and, when it is not one of them, the reference
## (in its own tree, so the prefix-tree counts describe the candidates; its
## held-out runs share the candidates' tree).
.scorePipelineGrid <- function(
    entries, ref, x, layerRow, ctx, seed, BPPARAM
) {
    scored <- .scoreFullTree(entries, x, layerRow$name, ctx, seed)
    allEntries <- entries
    recs <- scored$records
    hidden <- !is.null(ref) && isTRUE(ref$hidden)
    if (hidden) {
        refScored <- .scoreFullTree(
            list(ref$entry), x, layerRow$name, ctx, seed
        )
        allEntries <- c(entries, list(ref$entry))
        recs <- c(recs, refScored$records)
    }
    recs <- .addHeldOutScores(
        recs, allEntries, x, layerRow$name, ctx, seed, BPPARAM
    )
    scored$records <- recs[seq_along(entries)]
    if (hidden) {
        scored$refRecord <- recs[[length(recs)]]
    }
    scored
}

## Stores the assessment and logs it.
.storePipelineAssessment <- function(
    x, name, layerRow, scored, nPipes, params, seed, verbose
) {
    assessObj <- structure(
        c(
            list(
                name = name, step = "pipelines", layer = layerRow$name,
                layerScale = layerRow$scale, margin = params$margin
            ),
            scored
        ),
        class = "mastroAssessment"
    )
    x <- .storeWholeResult(x, name, assessObj, "assessPipelines", layerRow$name)
    .mastroInform(
        paste(
            "Assessed {nPipes} pipeline(s) on layer",
            "{.val {layerRow$name}}: {assessObj$summary}"
        ),
        verbose = verbose
    )
    .logStep(
        x = x, verb = "assessPipelines", step = "assessment",
        method = "sharedPrefixGrid", from = layerRow$name, output = name,
        parameters = c(list(nPipelines = nPipes), params),
        seed = seed,
        diagnostics = list(
            ranked = assessObj$ranked,
            suggested = assessObj$suggested,
            passingPipelines = names(assessObj$passingPipelines),
            prefixTree = assessObj$diagnostics$prefixTree
        )
    )
}

#' Benchmark multi-step processing pipelines on a shared-prefix step tree
#'
#' Evaluates a factorial grid of processing steps or an explicit list of
#' `mastroPipeline` objects on `x`, computing each shared upstream prefix once
#' in memory and keeping only each pipeline's scores. Shows label-free
#' technical numbers for every pipeline: winsorized RMS and median held-out QC
#' RSD, cross-fitted Decile SD CV, study RLE offset, and
#' `measuredFactorAgreement` when `measuredFactor` is provided. Retains the
#' passing pipeline set (`$passingPipelines`) for `assessRobustness()`, and
#' names a single `suggested()` pipeline only when every stage that is not
#' gated has one value in the grid.
#'
#' The gate is the drift check: the drift methods whose pipelines pass are the
#' top group of `assessDrift()` run on the grid's drift methods with the same
#' seed, resamples, margin, batch column, and pooled QCs. Any shared steps
#' preceding the drift stage are cross-fitted inside each held-out QC fold so
#' no held-out QC enters its own upstream prefix. On multi-batch studies, this
#' drift gate scores held-out QC RSD within-batch (while the pipeline table's
#' `heldOutRmsRSD` and `heldOutMedianRSD` columns remain run-wide), so
#' differences between batches (batch offsets) are not judged by the drift
#' gate. Use `assessBatch()` or vary `batch` in `assessPipelines()` to
#' evaluate between-batch differences. The batch correction and the
#' transformation are not gated: like the normalization without a measured
#' factor and the imputation, they vary as sources of sensitivity, and
#' pipelines that differ only in them pass or fail together. With fewer than
#' `r .minHeldOutQCs()` held-out pooled QCs, or when the steps before the
#' drift step differ between pipelines, nothing is gated and nothing is
#' suggested, and the summary and the diagnostics say why
#' (`diagnostics$tooFewHeldOutQCs`, `diagnostics$driftGateReason`). The
#' drift check is stored in `diagnostics$driftCheck`, and a pipeline's row
#' shows the drift check's own status of its drift method when the check
#' could not score it.
#'
#' Every pipeline is scored on log2 of its linear values: each output is
#' converted back exactly from what its transformation learned (a log's base
#' and offset, a glog's lambda, a power's exponent, a VSN calibration).
#' Where no exact inverse exists (e.g. rank or Box-Cox scores, or scaled
#' values), the criteria that compare across scales are `NA` for that
#' pipeline, with the reason. A `"none"` scaling stage and any valid-order
#' terminal `scaleFeatures()` stage after upstream pipeline steps are scored
#' on their unscaled parent layer, so upstream technical criteria are
#' unaffected by feature scaling. The same applies in a grid where other
#' valid-order pipelines include upstream steps, so a baseline pipeline
#' omitting `"none"` scores identically to an explicit `"none"` upstream
#' stage. In a scaling-only grid (no pipeline has upstream steps),
#' non-identity scaling pipelines have no exact back-conversion.
#'
#' Held-out QCs take no part in any fit. Each evaluated QC is scored from a run
#' of the pipeline in which every step learns from the samples it usually learns
#' from minus that QC, and applies what it learned to it (`fitOn`).
#' `limmaBatch`, `combat` and `ruvIS`, whose
#' fits use every sample they are given, are fitted without the QC and adjust
#' it out of sample as `assessBatch()` does. A pipeline with a step that
#' cannot score out of sample is not scored on held-out QCs, and its row of
#' the table says why. This applies to `eigenMS`, to `clr` and `alr` with
#' `zeroMethod = "cmultRepl"` (which estimates zero replacements jointly across
#' all samples), and to `combat` with a protected `group` (whose adjustment of
#' a sample depends on its group). `notameSpline` evaluates its D-ratio gate on
#' study samples excluding held-out QCs, blanks, and dilution QCs, and `tiger`
#' trains its stacked random-forest ensemble on the fitting QCs alone before
#' predicting each held-out QC, so both are scored out of sample.
#'
#' Under the drift check's gate and on the measured-factor route (the
#' normalization varies with `measuredFactor`), a pipeline is named only
#' when the two halves of the resamples and all of them name the same one,
#' as `assessStep()` describes. Otherwise `suggested()` returns `NULL` while
#' the check stays ranked, and the result keeps the halves in `agreement`
#' and the methods or pipelines named in `candidateSet`. On the
#' measured-factor route, a pipeline whose normalization is the measured
#' factor itself (or a composite containing it) is not ranked, as in
#' `assessNormalization()`. When common supported study-sample coverage across
#' compared pipelines falls below 50% or 4 samples, ranking is withheld
#' (`ranked = FALSE`, `suggested = NA_character_`, recorded in
#' `diagnostics$measuredFactorCoverage`) while every eligible pipeline stays in
#' `$passingPipelines`.
#'
#' A factorial grid places each step in its method-compatible default order:
#' drift correction, then batch methods that read linear values, normalization,
#' the transformation, batch methods defined on log values (`limmaBatch`,
#' `combat`, RUV), imputation, scaling.
#'
#' Where the normalization varies with `measuredFactor`, the selection uses
#' the rules described below (held-out QC RSD when the drift step varies,
#' agreement with the factor). However, when the drift step varies and drift
#' corrections cannot be compared, the joint check declines as a whole. That
#' happens when fewer than `r .minHeldOutQCs()` pooled QCs can be held out, or
#' when drift-method failures or exclusions leave fewer than two comparable
#' drift methods on held-out QCs (for example when a batch has too few pooled
#' QCs).
#' In that case there is no gate and no suggestion; the summary
#' and `methodsText()` report excluded drift methods, per-batch pooled-QC
#' counts, and advice to judge the normalization with the drift method fixed.
#' The joint assessment applies these rules:
#' \itemize{
#'   \item The margin is a fraction (`margin`, `0.10` = 10% by default) of the
#'     best pipeline's improvement over the reference pipeline: the one that
#'     applies `"none"` at every stage the candidates vary and keeps the stages
#'     they share. When imputation
#'     varies, the reference keeps the grid's simplest imputer instead (as
#'     `assessImputation()` does: `"none"` leaves cells missing). When no
#'     candidate is that pipeline, it is built and scored alongside but is
#'     not a candidate. When that hidden reference stays inside the active top
#'     group (for two-criterion assessments, both the stage-1 and stage-2 top
#'     groups), `assessPipelines()` returns `suggested = NA_character_`
#'     (`suggested()` returns `NULL`) without adding a reference row to
#'     `$table`. If it cannot be built or scored (for example a log-only
#'     imputer after the reference's transformation `"none"`), nothing is
#'     ranked or gated.
#'   \item Whenever no selection rule could be applied (no criterion can tell
#'     the pipelines apart, or the reference could not be scored), no QC gate
#'     filters the passing set: it is every eligible pipeline. The summary
#'     then says so and why (with the reference's own reason), whatever else
#'     blocks the ranking; `diagnostics$qcGateApplied` is `FALSE` and
#'     `diagnostics$reference$reason` holds the reason, and
#'     `assessRobustness()` calls a set taken from such an assessment
#'     "ungated".
#'   \item A criterion is active only where it can tell the candidates apart:
#'     held-out QC RSD (`heldOutRmsRSD`) when the drift step varies, and
#'     agreement with the measured factor (`measuredFactorAgreement`) when the
#'     normalization varies. Decile SD CV is shown, never used. When only one
#'     of these two criteria is active, that single criterion ranks the
#'     pipelines. When both criteria are active, pipelines are judged in two
#'     stages, first the QC criterion, then the measured factor. Stage 1 forms
#'     the top group on `heldOutRmsRSD` with the improvement margin (`margin`,
#'     10% by default) against the reference pipeline. Stage 2 runs the same
#'     selection rule on `measuredFactorAgreement` with eligibility restricted
#'     to the stage-1 survivors while keeping the reference pipeline as the
#'     margin baseline even when the reference did not pass stage 1. The
#'     suggestion is the simplest member of the stage-2 top group (lowest
#'     complexity tier, then best weakest evidence grade — A before B before C —
#'     then lowest stage-2 score). The two-halves resample
#'     check runs the full two-stage rule on all resamples and on each half,
#'     naming a pipeline only when all three agree. In `$table`, both
#'     `heldOutRmsRSD` and `measuredFactorAgreement` are kept for every
#'     pipeline. `passedStage1` reports whether each pipeline is in the stage-1
#'     QC top group, and `inTopGroup` reports whether it is in both the stage-1
#'     and stage-2 top groups. Stage-2 difference intervals (`diffFromBest`,
#'     `ciLower`, `ciUpper`) are reported for stage-1 survivors and `NA` for
#'     pipelines outside stage 1. On data that need no correction, this staged
#'     rule can still name a correction that lowers the held-out QC spread,
#'     even when it does not improve biological fold-change accuracy.
#'   \item A pipeline's evidence grade is shown as the grades of its own
#'     steps (e.g. `"A/C/B"`); where the rule needs one grade, the weakest of
#'     them is used.
#'   \item The passing set holds the pipelines inside the top group that may
#'     be suggested (never baseline-only or label-aware ones). A pipeline is
#'     label-aware (column `usesLabels`) when one of its steps uses the group
#'     labels, as its verb records it on the layer. This includes a label-aware
#'     method, `limmaBatch` or `combat` given `group`, or a normalization whose
#'     `reference` is a group. When the
#'     normalization varies without `measuredFactor`, QC criteria cannot judge
#'     it: pipelines that differ only in their normalization pass together, and
#'     normalization is carried into `assessRobustness()` as a source of
#'     sensitivity.
#'   \item Held-out QC RSD is not a criterion for imputation (it skips
#'     missing cells; the criterion is the error on masked values of
#'     `assessImputation()`). When imputation varies, nothing is ranked,
#'     pipelines that differ only in their imputation pass together, and
#'     pipelines that leave values missing are not compared with imputed ones
#'     (their scores are shown, not ruled on).
#'   \item When a batch method is in the grid, the batch x group design check
#'     of `assessBatch()` (group column `"group"`) is run on the column the
#'     batch steps correct. It is reported in the summary and in
#'     `diagnostics$designConfounding`, as in `assessBatch()`. When the steps of
#'     an explicit list correct several columns, each is checked and reported,
#'     and `designConfounding` is a list of checks named by column.
#' }
#'
#' @inheritParams assessStep
#' @param goal Character string for the transformation stage: `"foldChange"`
#'     (default; transforms that drop `log` fold-change units are marked as
#'     not compatible with fold changes) or `"association"` (none is marked).
#' @param drift,batch,normalization,transformation,imputation,scaling Optional
#'     character vectors or lists of candidate specifications for each pipeline
#'     stage when building a factorial pipeline grid.
#' @param pipelines Optional explicit list of `mastroPipeline` objects (used
#'     instead of the stage candidate vectors when supplied).
#' @param batchCol Character string naming a batch column in `colData(x)`
#'     (`"batch"` by default). It is the `batch` setting of every drift and
#'     batch step a factorial grid builds, and the batches by which QCs are
#'     held out and resampled. Steps of an explicit pipeline list keep their
#'     own `batch` setting; when it names another column, a warning says so.
#' @param nBoot Integer number of paired bootstrap resamples, or `NULL`
#'     (default). The default is 5000 when the grid can rank (when its drift
#'     step varies or its normalization varies with `measuredFactor`), and 500
#'     for a grid that cannot rank. This is decided from the grid before
#'     anything is scored: such a grid uses 5000 resamples by default even
#'     when a failed pipeline, too few held-out QCs, or another varied stage
#'     leaves it unranked. A number given here is used as given.
#' @param name Character string naming the stored assessment result in
#'     `results(x)` (`"assessPipelines"` by default).
#'
#' @return `x` (`MastroExperiment`) with a `mastroAssessment` object stored in
#'     `results(x, name)` (including `$passingPipelines` and `$table`) and assay
#'     layers unchanged.
#'
#' @section What it needs:
#' A `MastroExperiment` or `SummarizedExperiment` with `pipelines` or one or
#' more stage candidate vectors. Stage candidate vectors are `drift`, `batch`,
#' `normalization`, `transformation`, `imputation`, and `scaling`. Held-out QC
#' numbers need at least 3 pooled QCs that can be held
#' out. With a drift step, the first and last QC of each batch always stay in
#' the fit, and the drift gate needs at least `r .minHeldOutQCs()` held-out
#' QCs (as in `assessDrift()`). With few held-out QCs the check can keep
#' `"none"` on data with real drift; more held-out QCs make it more
#' sensitive. With 4 pooled
#' QCs per batch only 2 are held out per batch, so the
#' comparison interval takes few distinct values and can be narrow by
#' construction; 6 or more pooled QCs per batch are advised for the comparison.
#'
#' @references
#' Cole MB et al. (2019) Performance assessment and selection of normalization
#' procedures for single-cell RNA-seq. *Cell Syst* 8(4):315-328.e8.
#' \doi{10.1016/j.cels.2019.03.010}
#'
#' Steegen S et al. (2016) Increasing transparency through a multiverse
#' analysis. *Perspect Psychol Sci* 11(5):702-712.
#' \doi{10.1177/1745691616658637}
#'
#' @family assessment
#' @seealso `mastroPipeline()`, `pretreat()`, `assessStep()`, `suggested()`,
#'     `plotAssessmentSummary()`, `plotAssessmentDifferences()`,
#'     `reportAssessment()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ## Every pipeline is refitted once per held-out QC, so a small cohort
#' ## (60 features, one batch with 3 pooled QCs) keeps this example short.
#' sim <- simulateMetabolomics(
#'     nFeatures = 60L, nSamplesPerGroup = 6L, nBatches = 1L,
#'     nInternalStandards = 0L, includeBlanks = FALSE,
#'     includeDilutionSeries = FALSE
#' )
#' ex <- assessPipelines(
#'     sim,
#'     normalization = c("pqn", "mdfc"),
#'     transformation = "log",
#'     nBoot = 50L,
#'     verbose = FALSE
#' )
#' names(results(ex, "assessPipelines")$passingPipelines)
assessPipelines <- function(
    x,
    drift = NULL,
    batch = NULL,
    normalization = NULL,
    transformation = NULL,
    imputation = NULL,
    scaling = NULL,
    pipelines = NULL,
    measuredFactor = NULL,
    goal = c("foldChange", "association"),
    from = NULL,
    batchCol = "batch",
    qcSamples = NULL,
    nBoot = NULL,
    margin = 0.10,
    seed = NULL,
    BPPARAM = BiocParallel::SerialParam(),
    name = "assessPipelines",
    verbose = TRUE
) {
    goal <- match.arg(goal)
    if (!is.null(nBoot)) {
        nBoot <- .validateNBoot(nBoot)
    }
    x <- .asMastro(x)
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    layerRow <- .pickTargetLayerRow(x, tbl, from = from, stepBackScaled = TRUE)
    .checkProcessedCoverage(x, layerRow$name)
    entries <- if (!is.null(pipelines)) {
        .normalizePipelineList(pipelines, layerRow$scale)
    } else {
        .expandFactorialPipelines(
            drift, batch, normalization, transformation, imputation, scaling,
            layerRow$scale, batchCol
        )
    }
    nBoot <- .pipelineResamples(nBoot, entries, measuredFactor)
    ctx <- .withLocalSeed(seed, .pipelineScoringContext(
        x, layerRow, entries, qcSamples, batchCol, measuredFactor, nBoot
    ))
    ref <- .resolvePipelineReference(entries)
    scored <- .scorePipelineGrid(entries, ref, x, layerRow, ctx, seed, BPPARAM)
    loessTracker <- .newLoessWarnTracker()
    ctx$driftGate <- .pipelineDriftCheck(
        x, layerRow, entries, qcSamples, batchCol, measuredFactor, nBoot,
        margin, seed, BPPARAM, loessTracker = loessTracker
    )
    ctx$runDriftCheck <- function(subEntries) {
        .pipelineDriftCheck(
            x, layerRow, subEntries, qcSamples, batchCol,
            measuredFactor = NULL, nBoot = nBoot, margin = margin,
            seed = seed, BPPARAM = BPPARAM, loessTracker = loessTracker
        )
    }
    result <- .assemblePipelineAssessment(
        x, entries, scored, ref, ctx, goal, as.double(margin),
        as.integer(nBoot)
    )
    .emitLoessWarningSummary(loessTracker)
    if (isTRUE(result$diagnostics$unknownStudyCurve)) {
        .warnCurveStudyUnknownGroups()
    }
    params <- list(
        measuredFactor = measuredFactor, goal = goal,
        margin = as.double(margin), nBoot = as.integer(nBoot)
    )
    .storePipelineAssessment(
        x, name, layerRow, result, length(entries), params, seed, verbose
    )
}
