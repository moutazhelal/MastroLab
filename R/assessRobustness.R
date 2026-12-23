#' @include assessPipelines.R
#' @include testANOVA.R
#' @include fitOPLSDA.R
NULL

## Cross-pipeline multiverse robustness and sensitivity analysis
## (`assessRobustness`): evaluates declared contrasts, omnibus ANOVA, and
## optional PCA/PLS-DA stability across passing `mastroPipeline` paths
## using a shared-prefix step tree, similarity-based pipeline weights, Janus
## flags, partial-conjunction p-values, and stage-wise variance attribution.

.extractAssessmentPipelines <- function(x, assessmentName, inputScale) {
    rec <- S4Vectors::metadata(x)$mastroRecord$results
    if (is.null(rec) || !assessmentName %in% names(rec)) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Stored pipeline assessment \"%s\" not found in `x`.",
                    assessmentName
                )),
                "i" = paste(
                    "Run `x <- assessPipelines(x, ...)` first, or supply",
                    "`pipelines` or stage candidate vectors directly."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    aObj <- rec[[assessmentName]]$value
    pipes <- aObj$passingPipelines
    if (is.null(pipes) || length(pipes) < 2L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Assessment \"%s\" has %d passing pipeline(s);",
                        ">= 2 required."
                    ),
                    assessmentName, length(pipes)
                )),
                "i" = paste(
                    "Supply candidate stage vectors or a list of >= 2",
                    "`mastroPipeline` objects to `assessRobustness()`."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    list(
        entries = .normalizePipelineList(pipes, inputScale),
        suggested = aObj$suggested,
        ## No QC gate filtered the set; a result stored without the field is
        ## not called ungated.
        ungated = isFALSE(aObj$diagnostics$qcGateApplied),
        pipelineSet = .assessmentPipelineSet(aObj)
    )
}

## What filtered an assessment's passing set (drift check or measured-factor
## assessment criteria): `gatedBy` ("drift check", "assessment criteria" or
## "none"), the varied stages that were not gated (sources of sensitivity),
## and the pipelines that did not pass, with the reason the assessment gives
## (or its criterion).
.assessmentPipelineSet <- function(aObj) {
    d <- aObj$diagnostics
    gatedBy <- if (isFALSE(d$qcGateApplied)) {
        "none"
    } else if (!is.null(d$driftCheck)) {
        "drift check"
    } else {
        "assessment criteria"
    }
    flagOf <- c(
        batch = "batchGated", normalization = "normalizationGated",
        transformation = "transformationGated", imputation = "imputationGated",
        scaling = "scalingGated"
    )
    notGated <- names(flagOf)[vapply(flagOf, function(f) {
        isFALSE(d[[f]])
    }, logical(1))]
    tbl <- aObj$table
    out <- if (is.null(tbl$passing)) tbl[0L, ] else tbl[!tbl$passing, ]
    why <- as.character(out$reason)
    why[!nzchar(why)] <- sprintf(
        "outside the top group of the assessment's criterion (%s)",
        aObj$primaryCriterion
    )
    list(
        gatedBy = gatedBy,
        notGated = intersect(notGated, as.character(d$variedStages)),
        excluded = data.frame(
            pipeline = as.character(out$candidate),
            steps = as.character(out$steps), reason = why,
            stringsAsFactors = FALSE
        )
    )
}

## Fewer than two pipelines can start from the layer: the error says which
## layer, why each pipeline cannot start there (at most five, then "and n
## more") and what to do: start from another layer when some candidate was
## invalid there, otherwise supply more candidates.
.requireTwoValid <- function(entries, valid, layer) {
    if (length(valid) >= 2L) {
        return(invisible(NULL))
    }
    bad <- Filter(function(e) !isTRUE(e$validOrder), entries)
    why <- character()
    todo <- paste(
        "Supply at least two candidate pipelines (`pipelines` or the",
        "stage vectors)."
    )
    if (length(bad) > 0L) {
        why <- .cliLiteral(.formatFailureReasons(data.frame(
            pipeline = vapply(bad, `[[`, character(1), "id"),
            reason = vapply(bad, function(e) as.character(e$reason)[1L], ""),
            stringsAsFactors = FALSE
        )))
        todo <- paste(
            "Choose the layer the pipelines start from with `from`",
            "(for example `from = \"raw\"`; see `layers(x)`)."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%d of %d pipeline(s) can start from layer \"%s\" (%s",
                    "scale); robustness needs at least 2."
                ),
                length(valid), length(entries), layer$name, layer$scale
            )),
            stats::setNames(why, rep("x", length(why))),
            "i" = todo
        ),
        class = "mastro_error_requirement"
    )
}

.resolveRobustnessPipelines <- function(
    x, layer, pipelines, drift, batch, normalization, transformation,
    imputation, scaling, assessment
) {
    layerScale <- layer$scale
    hasGrid <- any(!vapply(
        list(drift, batch, normalization, transformation, imputation, scaling),
        is.null, logical(1)
    ))
    suggestedId <- NA_character_
    source <- "assessment"
    ungated <- FALSE
    pipelineSet <- NULL
    if (!is.null(pipelines)) {
        entries <- .normalizePipelineList(pipelines, layerScale)
        source <- "pipelines"
    } else if (hasGrid) {
        entries <- .expandFactorialPipelines(
            drift, batch, normalization, transformation, imputation, scaling,
            layerScale
        )
        source <- "grid"
    } else {
        ext <- .extractAssessmentPipelines(x, assessment, layerScale)
        entries <- ext$entries
        suggestedId <- ext$suggested
        ungated <- ext$ungated
        pipelineSet <- ext$pipelineSet
    }
    valid <- Filter(function(e) isTRUE(e$validOrder), entries)
    .requireTwoValid(entries, valid, layer)
    warns <- .checkRobustnessPipelineFlags(entries, valid, x)
    list(
        allEntries = entries, validEntries = valid,
        suggestedId = suggestedId, warnings = warns, source = source,
        ungated = ungated, pipelineSet = pipelineSet
    )
}

## Literal text inside a cli message: braces are doubled so that text taken
## from other conditions is never interpreted as a cli expression, and line
## breaks are collapsed so that one condition stays one bullet.
.cliLiteral <- function(txt) {
    txt <- gsub("[[:space:]]*\n[[:space:]]*", " ", as.character(txt))
    gsub("}", "}}", gsub("{", "{{", txt, fixed = TRUE), fixed = TRUE)
}

## TRUE when the pipeline was built with `allowInvalidOrder = TRUE` and its
## step order is in fact invalid.
.pipelineForcesInvalidOrder <- function(pipe) {
    if (is.null(pipe) || !isTRUE(pipe$allowInvalidOrder)) {
        return(FALSE)
    }
    chk <- tryCatch(
        .validatePipelineOrder(
            pipe$steps, inputScale = pipe$inputScale,
            allowInvalidOrder = FALSE
        ),
        error = function(e) e
    )
    inherits(chk, "error")
}

.warnFlaggedPipelines <- function(ids, what, why, todo, class) {
    if (length(ids) == 0L) {
        return(character())
    }
    msg <- sprintf("%s: %s.", what, .formatExamples(ids))
    .mastroWarn(
        c(.cliLiteral(msg), "x" = why, "i" = todo), class = class
    )
    msg
}

.checkRobustnessPipelineFlags <- function(allEntries, validEntries, x = NULL) {
    warns <- character()
    nInvalid <- length(allEntries) - length(validEntries)
    if (nInvalid > 0L) {
        wInv <- sprintf(
            "Skipped %d incompatible pipeline combination(s) before running.",
            nInvalid
        )
        .mastroWarn(wInv, class = "mastro_warning_input")
        warns <- c(warns, wInv)
    }
    ids <- vapply(validEntries, `[[`, character(1), "id")
    fl <- lapply(validEntries, function(e) .pipelineMetaFlags(e$stepArgs, x))
    isLbl <- vapply(fl, function(f) isTRUE(f$usesLabels), logical(1))
    isBase <- vapply(fl, function(f) isTRUE(f$baselineOnly), logical(1))
    isForced <- vapply(validEntries, function(e) {
        .pipelineForcesInvalidOrder(e$pipeline)
    }, logical(1))
    c(
        warns,
        .warnFlaggedPipelines(
            ids[isLbl],
            "Pipeline(s) using biological group labels included",
            paste(
                "Processing that sees the group labels can make p-values",
                "anti-conservative (Nygaard et al. 2016); the result is",
                "flagged `usesLabels`."
            ),
            "Remove these pipelines to assess label-free pipelines only.",
            "mastro_warning_assumption"
        ),
        .warnFlaggedPipelines(
            ids[isForced],
            "Pipeline(s) forced past an invalid step order included",
            paste(
                "Robustness is meant to be reported over valid pipelines;",
                "the result is flagged `invalidOrder`."
            ),
            paste(
                "Remove these pipelines unless reproducing a published",
                "pipeline is the aim."
            ),
            "mastro_warning_order"
        ),
        .warnFlaggedPipelines(
            ids[isBase],
            "Baseline-only pipeline(s) included in multiverse",
            "Baseline methods are references, not recommended choices.",
            "Remove these pipelines if they are not meant as a reference.",
            "mastro_warning_assumption"
        )
    )
}

.resolveUnivariateLeafLayer <- function(curObj, curLay) {
    lTbl <- layers(curObj)
    row <- lTbl[match(curLay, lTbl$name), , drop = FALSE]
    while (nrow(row) == 1L && "scaled" %in% .splitSteps(row$steps)) {
        if (is.na(row$parent) || !row$parent %in% lTbl$name) {
            break
        }
        row <- lTbl[match(row$parent, lTbl$name), , drop = FALSE]
    }
    as.character(row$name)
}

.callLeafTest <- function(curObj, statLayer, cfg) {
    if (identical(cfg$analysis, "contrast")) {
        return(testContrast(
            curObj, group = cfg$group, contrast = cfg$contrast,
            method = cfg$method, covariates = cfg$covariates,
            block = cfg$block, from = statLayer, name = ".robStat",
            samples = cfg$samples, trend = cfg$trend, robust = cfg$robust,
            adjustMethod = cfg$adjustMethod, alpha = cfg$alpha,
            verbose = FALSE
        ))
    }
    testANOVA(
        curObj, group = cfg$group, method = cfg$method,
        covariates = cfg$covariates, block = cfg$block,
        from = statLayer, name = ".robStat", samples = cfg$samples,
        trend = cfg$trend, robust = cfg$robust,
        adjustMethod = cfg$adjustMethod, alpha = cfg$alpha,
        verbose = FALSE
    )
}

## Nearest plain `"log"` transformation layer in `layerName`'s lineage, or NA.
.findLogLayerInLineage <- function(layerName, tbl) {
    cur <- layerName
    while (!is.na(cur) && cur %in% tbl$name) {
        row <- tbl[match(cur, tbl$name), , drop = FALSE]
        if (identical(as.character(row$step), "transformation") &&
                identical(as.character(row$method), "log")) {
            return(cur)
        }
        cur <- as.character(row$parent)
    }
    NA_character_
}

.logOffsetKindSuffix <- function(x, layerName, tbl) {
    logLayer <- .findLogLayerInLineage(layerName, tbl)
    if (is.na(logLayer)) {
        return("")
    }
    prov <- S4Vectors::metadata(x)$mastroRecord$provenance
    hits <- Filter(function(e) {
        identical(e$output, logLayer) &&
            identical(e$step, "transformation") &&
            identical(e$method, "log")
    }, prov)
    if (length(hits) == 0L) {
        return("")
    }
    offs <- .extractLogOffsets(hits[[length(hits)]]$learned)$offsets
    if (length(offs) == 0L) {
        return("")
    }
    if (all(is.finite(offs) & offs == 0)) {
        return("|offset=0")
    }
    if (is.null(names(offs))) {
        return(sprintf(
            "|offset=%s", format(signif(offs[1L], 6L), trim = TRUE)
        ))
    }
    ord <- order(names(offs))
    parts <- sprintf(
        "%s=%s", names(offs)[ord],
        format(signif(offs[ord], 6L), trim = TRUE)
    )
    paste0("|offset=", paste(parts, collapse = ","))
}

## The kind of values a test ran on, beyond its recorded scale: the
## transformation that set the scale and the recorded log base, as
## "method|base" ("log|2", "log|10", "glog|2"; "NA|NA" for an imported or
## linear layer). A log10 and a glog layer are both recorded as scale "log".
.testedLayerKind <- function(x, layerName) {
    tbl <- layers(x)
    base <- tbl$logBase[match(layerName, tbl$name)]
    meth <- .scaleSettingMethod(tbl, layerName)
    offTxt <- if (identical(meth, "log")) {
        .logOffsetKindSuffix(x, layerName, tbl)
    } else {
        ""
    }
    paste0(paste(meth, format(base), sep = "|"), offTxt)
}

## Runs the declared test on one pipeline's output. Messages are silenced;
## warnings are collected and returned (`verbose = FALSE` never silences
## warnings).
.runLeafUnivariate <- function(curObj, statLayer, cfg) {
    ev <- .evalQuietly(.callLeafTest(curObj, statLayer, cfg))
    tbl <- SummarizedExperiment::rowData(ev$value)$mastroResults[[".robStat"]]
    meta <- S4Vectors::metadata(tbl)
    effCol <- if (identical(cfg$analysis, "contrast")) {
        meta$effectColumn
    } else {
        "maxGroupDiff"
    }
    list(
        tbl = tbl, meta = meta, effCol = effCol,
        kind = .testedLayerKind(curObj, statLayer), warnings = ev$warnings
    )
}

.tryLeafPCA <- function(curObj, curLay, cfg) {
    res <- tryCatch(
        .evalQuietly(fitPCA(
            curObj, nComp = 2L, from = curLay, name = ".robPCA",
            samples = cfg$samples, projectQC = FALSE, verbose = FALSE
        )),
        error = function(e) e
    )
    if (inherits(res, "error")) {
        return(list(scores = NULL, load1 = NULL, warnings = sprintf(
            "PCA stability could not be computed: %s", conditionMessage(res)
        )))
    }
    emb <- SingleCellExperiment::reducedDim(res$value, ".robPCA")
    fl <- SingleCellExperiment::featureLoadings(emb)
    list(
        scores = as.matrix(emb), load1 = abs(as.numeric(fl[, 1L])),
        warnings = res$warnings
    )
}

## Scaling used for one pipeline's PLS-DA stability fit: the pipeline's own
## `scaleFeatures` method, learned inside the model code on the unscaled
## layer (as `fitPLSDA()` does). A pipeline without a scaling step uses the
## default of `fitPLSDA()`; a scaling method the model code does not offer is
## not replaced by another one: the fit is skipped and the reason recorded.
.resolveLeafPLSDAScaling <- function(stepArgs) {
    offered <- eval(formals(fitPLSDA)$scaling)
    own <- stepArgs$scaleFeatures$method
    if (is.null(own)) {
        return(list(
            scaling = offered[1L],
            source = "fitPLSDA() default (pipeline has no scaling step)"
        ))
    }
    own <- as.character(own)
    if (!own %in% offered) {
        return(list(
            scaling = NA_character_,
            source = sprintf(
                "pipeline scaling \"%s\" is not offered by the PLS-DA code",
                own
            )
        ))
    }
    list(scaling = own, source = "pipeline scaling step")
}

.fitLeafPLSDA <- function(curObj, statLayer, cfg, scaling) {
    prep <- .extractSupervisedInputs(
        curObj, statLayer, cfg$group,
        if (identical(cfg$analysis, "contrast")) cfg$contrast else NULL,
        FALSE
    )
    mod <- .fitFullRoplsModel(prep$mat, prep$yFac, 2L, 0L, scaling, "PLSDA")
    scFull <- matrix(
        NA_real_, nrow = ncol(curObj), ncol = ncol(mod$scorePred)
    )
    scFull[which(prep$mask), ] <- mod$scorePred
    vipFull <- rep(NA_real_, nrow(curObj))
    actRows <- which(prep$actF)
    vipFull[actRows[prep$keepFeat]] <- mod$vip
    list(scores = scFull, vip = vipFull)
}

.tryLeafFastPLSDA <- function(curObj, statLayer, cfg, stepArgs) {
    sc <- .resolveLeafPLSDAScaling(stepArgs)
    out <- list(
        scores = NULL, vip = NULL, scaling = sc$scaling,
        scalingSource = sc$source, warnings = character()
    )
    if (is.na(sc$scaling)) {
        out$warnings <- sprintf("PLS-DA stability skipped: %s.", sc$source)
        return(out)
    }
    res <- tryCatch(
        .evalQuietly(.fitLeafPLSDA(curObj, statLayer, cfg, sc$scaling)),
        error = function(e) e
    )
    if (inherits(res, "error")) {
        out$warnings <- sprintf(
            "PLS-DA stability could not be computed: %s", conditionMessage(res)
        )
        return(out)
    }
    out$scores <- res$value$scores
    out$vip <- res$value$vip
    out$warnings <- res$warnings
    out
}

.runLeafMultivariate <- function(curObj, curLay, statLayer, cfg, stepArgs) {
    out <- list(
        pcaScores = NULL, pcaLoad1 = NULL, plsScores = NULL, vip = NULL,
        plsdaScaling = NA_character_, plsdaScalingSource = NA_character_,
        warnings = character()
    )
    if (identical(cfg$includeMultivariate, "none")) {
        return(out)
    }
    if (cfg$includeMultivariate %in% c("pca", "both")) {
        pca <- .tryLeafPCA(curObj, curLay, cfg)
        out$pcaScores <- pca$scores
        out$pcaLoad1 <- pca$load1
        out$warnings <- c(out$warnings, pca$warnings)
    }
    if (cfg$includeMultivariate %in% c("plsda", "both") &&
            requireNamespace("ropls", quietly = TRUE)) {
        pls <- .tryLeafFastPLSDA(curObj, statLayer, cfg, stepArgs)
        out$plsScores <- pls$scores
        out$vip <- pls$vip
        out$plsdaScaling <- pls$scaling
        out$plsdaScalingSource <- pls$scalingSource
        out$warnings <- c(out$warnings, pls$warnings)
    }
    out
}

## What the pipeline's own steps recorded in the provenance of the object
## that reached the leaf: one row per step with the method, the seed the
## step actually used and the package version. `nProvStart` is the length of
## the provenance log before the run. The steps' warnings are not read from
## the log (a step may raise one it does not log): the step tree hands each
## leaf the warnings its steps raised (`stepWarnings`).
.leafStepRecords <- function(curObj, nProvStart) {
    prov <- provenance(curObj, asList = TRUE)
    added <- prov[seq_along(prov) > nProvStart]
    tbl <- data.frame(
        depth = seq_along(added),
        verb = vapply(added, function(e) as.character(e$verb), ""),
        method = vapply(added, function(e) as.character(e$method), ""),
        seed = vapply(added, function(e) as.integer(e$seed)[1L], integer(1)),
        packageVersion = vapply(
            added, function(e) as.character(e$packageVersion), ""
        ),
        stringsAsFactors = FALSE
    )
    outputs <- vapply(added, function(e) {
        out <- as.character(e$output)[1L]
        if (length(out) == 0L || is.na(out)) "" else out
    }, character(1))
    list(table = tbl, outputs = outputs)
}

## A leaf is label-using when a step of its lineage used the group labels or
## when a filter chose the object's features with them (`.labelUsingFilters()`,
## sticky for every layer).
.leafLayerFlags <- function(curObj, curLay) {
    lTbl <- layers(curObj)
    row <- lTbl[match(curLay, lTbl$name), , drop = FALSE]
    list(
        usesLabels = isTRUE(row$usesLabels) ||
            length(.labelUsingFilters(curObj)) > 0L,
        invalidOrder = isTRUE(row$invalidOrder)
    )
}

## Integer column indices of the samples that actually enter the univariate
## test for `cfg`: `.selectSampleMask(curObj, samples = cfg$samples)` for
## limma contrasts and all omnibus ANOVA methods, narrowed to the contrast's
## two groups (and complete pairs when blocked) for row-wise Welch/Wilcoxon
## contrasts.
.robustnessTestedSamples <- function(curObj, cfg) {
    mask <- .selectSampleMask(curObj, samples = cfg$samples)
    isRowwise <- identical(cfg$analysis, "contrast") &&
        cfg$method %in% c("welch", "wilcoxon")
    if (!isRowwise) {
        return(which(mask))
    }
    idx <- which(mask)
    cdSub <- SummarizedExperiment::colData(curObj)[idx, , drop = FALSE]
    grp <- as.character(cdSub[[cfg$group]])
    if (is.null(cfg$block)) {
        return(idx[grp %in% cfg$contrast])
    }
    pIdx <- .resolvePairedIndices(
        grp, as.character(cdSub[[cfg$block]]),
        cfg$contrast[1L], cfg$contrast[2L]
    )
    idx[sort(unique(c(pIdx$numCols, pIdx$denCols)))]
}

## SHA-256 of the numeric matrix reaching the univariate test: active features
## in `testedS` (defaults to active samples when called without `testedS`).
## Canonicalizes -0 to +0 and NaN to NA_real_ so IEEE-754 payload quirks never
## split bit-equivalent test inputs.
.testedMatrixHash <- function(curObj, statLay, testedS = NULL) {
    actF <- .activeFeatures(curObj)
    if (is.null(testedS)) {
        testedS <- which(.activeSamples(curObj))
    }
    mat <- as.matrix(
        SummarizedExperiment::assay(curObj, statLay)[
            actF, testedS, drop = FALSE
        ]
    )
    dimnames(mat) <- NULL
    storage.mode(mat) <- "double"
    zeroMask <- is.finite(mat) & mat == 0
    if (any(zeroMask)) {
        mat[zeroMask] <- 0
    }
    nanMask <- is.nan(mat)
    if (any(nanMask)) {
        mat[nanMask] <- NA_real_
    }
    unname(tools::sha256sum(bytes = serialize(mat, NULL)))
}

## TRUE when `pMat` holds at least one non-`"aboveLOQ"` missing cell.
.hasFillableNA <- function(curObj, pMat, actF, useS) {
    naMask <- is.na(pMat)
    if (!any(naMask)) {
        return(FALSE)
    }
    vs <- as.matrix(.valueStatusOf(curObj))[actF, useS, drop = FALSE]
    any(naMask & (vs != "aboveLOQ"))
}

## TRUE when an imputation layer in `curObj` is a mathematical no-op on
## `samples` (default: all active samples): method == "none", or the parent
## layer entering it has zero fillable missing cells (0 NAs, or only "aboveLOQ"
## gaps left empty by MastroLab) and the layer equals its parent.
.isNoOpImputationLayer <- function(
    curObj, layRow, samples = .activeSamples(curObj)
) {
    if (!identical(as.character(layRow$step), "imputation")) {
        return(FALSE)
    }
    if (identical(as.character(layRow$method), "none")) {
        return(TRUE)
    }
    parentLay <- as.character(layRow$parent)
    curLayNm <- as.character(layRow$name)
    anames <- SummarizedExperiment::assayNames(curObj)
    if (is.na(parentLay) || !all(c(parentLay, curLayNm) %in% anames)) {
        return(FALSE)
    }
    actF <- .activeFeatures(curObj)
    pMat <- as.matrix(
        SummarizedExperiment::assay(curObj, parentLay)[
            actF, samples, drop = FALSE
        ]
    )
    if (.hasFillableNA(curObj, pMat, actF, samples)) {
        return(FALSE)
    }
    oMat <- as.matrix(
        SummarizedExperiment::assay(curObj, curLayNm)[
            actF, samples, drop = FALSE
        ]
    )
    identical(unname(oMat), unname(pMat))
}

## TRUE when every `imputeMissing()` step in the leaf had no effect on what
## reached the univariate test (either unchanged on all active samples, or the
## final step of `statLay` and unchanged on `testedS`). Used to record
## `imputeMissing = "none"` in `stageDesign` so no-op imputers never fabricate
## spurious stage variance or collinearity.
.isLeafNoOpImputation <- function(
    curObj, statLay, stepTable, stepOutputs, testedS
) {
    impIdx <- which(stepTable$verb == "imputeMissing")
    if (length(impIdx) == 0L) {
        return(FALSE)
    }
    tbl <- .fullLayerTable(curObj)
    impOuts <- stepOutputs[impIdx]
    all(vapply(impOuts, function(layNm) {
        row <- tbl[match(layNm, tbl$name), , drop = FALSE]
        if (nrow(row) != 1L) {
            return(FALSE)
        }
        if (.isNoOpImputationLayer(curObj, row)) {
            return(TRUE)
        }
        identical(as.character(row$name), statLay) &&
            .isNoOpImputationLayer(curObj, row, samples = testedS)
    }, logical(1)))
}

## Canonical semantic identity of the univariate analysis actually executed at
## `statLay`: encodes the exact matrix reaching the statistical test (active
## features in tested samples), active feature and tested sample IDs, and the
## tested layer's scale/transformation kind and effect definition. Pipelines
## whose test inputs are identical (e.g. differing only in `scaleFeatures` or
## in an `imputeMissing` step that leaves the tested values unchanged even when
## QC, blank or dilution samples had gaps) share one key; any downstream step
## that reads filled non-study cells and alters the tested values produces a
## distinct key.
.univariateSemanticKey <- function(
    curObj, statLay, lock = NULL, testedS = NULL, effCol = NULL,
    effScale = NULL
) {
    matHash <- .testedMatrixHash(curObj, statLay, testedS)
    fHash <- if (!is.null(lock$featureHash)) {
        lock$featureHash
    } else {
        .hashIdentifierVector(rownames(curObj)[.activeFeatures(curObj)])
    }
    sHash <- if (!is.null(testedS)) {
        .hashIdentifierVector(colnames(curObj)[testedS])
    } else if (!is.null(lock$sampleHash)) {
        lock$sampleHash
    } else {
        .hashIdentifierVector(colnames(curObj)[.activeSamples(curObj)])
    }
    kind <- .testedLayerKind(curObj, statLay)
    effSig <- paste(
        if (is.null(effCol)) "" else as.character(effCol)[1L],
        if (is.null(effScale)) "" else as.character(effScale)[1L],
        sep = ":"
    )
    txt <- paste(matHash, fHash, sHash, kind, effSig, sep = "|")
    unname(tools::sha256sum(bytes = charToRaw(txt)))
}

.makeRobustnessLeafCallback <- function(cfg) {
    function(curObj, curLay, entryItem) {
        statLay <- .resolveUnivariateLeafLayer(curObj, curLay)
        steps <- .leafStepRecords(curObj, cfg$nProvStart)
        flags <- .leafLayerFlags(curObj, curLay)
        uTry <- tryCatch(
            .runLeafUnivariate(curObj, statLay, cfg),
            error = function(e) e
        )
        if (inherits(uTry, "error")) {
            return(list(
                status = "failed", reason = conditionMessage(uTry),
                steps = steps$table, flags = flags, warnings = character()
            ))
        }
        testedS <- .robustnessTestedSamples(curObj, cfg)
        uKey <- .univariateSemanticKey(
            curObj, statLay, uTry$meta$lock,
            testedS = testedS, effCol = uTry$effCol,
            effScale = uTry$meta$scale
        )
        noOpImp <- .isLeafNoOpImputation(
            curObj, statLay, steps$table, steps$outputs, testedS
        )
        measSup <- .leafMeasuredSupport(curObj, statLay, cfg, testedS)
        mvOut <- .runLeafMultivariate(
            curObj, curLay, statLay, cfg, entryItem$stepArgs
        )
        list(
            status = "ok", reason = "",
            tbl = uTry$tbl, meta = uTry$meta, effCol = uTry$effCol,
            kind = uTry$kind, univariateKey = uKey,
            noOpImputation = noOpImp, measSupport = measSup,
            mv = mvOut, steps = steps$table, flags = flags,
            warnings = c(uTry$warnings, mvOut$warnings)
        )
    }
}

## Inverse non-negative Spearman similarity weights across pipelines:
## rawW_k = 1 / sum_{k'} max(R_{k, k'}, 0), w_k = rawW_k / sum(rawW), and
## bounded effective count K_eff = sum(rawW) = sum(1 / rowSums(S)) in [1, K].
## Descriptive similarity diagnostic only (not an inferential effective K).
.computePipelineWeights <- function(scoreMat) {
    k <- ncol(scoreMat)
    nms <- colnames(scoreMat)
    if (k < 2L) {
        rMat <- matrix(1, nrow = k, ncol = k, dimnames = list(nms, nms))
        return(list(
            weights = stats::setNames(rep(1, k), nms),
            kEffective = as.numeric(k),
            rankCorMatrix = rMat
        ))
    }
    ## A constant column has no rank correlation: NA, set below.
    rMat <- suppressWarnings(stats::cor(
        scoreMat, use = "pairwise.complete.obs", method = "spearman"
    ))
    if (!is.matrix(rMat)) {
        rMat <- matrix(NA_real_, nrow = k, ncol = k)
    }
    rMat[!is.finite(rMat)] <- NA_real_
    diag(rMat) <- 1
    colnames(rMat) <- nms
    rownames(rMat) <- nms
    simMat <- rMat
    simMat[!is.finite(simMat)] <- 0
    simMat <- pmax(simMat, 0)
    denom <- rowSums(simMat)
    rawW <- ifelse(denom > 0, 1 / denom, 1)
    wNorm <- rawW / sum(rawW)
    names(wNorm) <- nms
    list(
        weights = wNorm,
        kEffective = sum(rawW),
        rankCorMatrix = rMat
    )
}

.computeJaccardMatrix <- function(adjPMat, statMat, alpha, isContrast) {
    k <- ncol(adjPMat)
    nms <- colnames(adjPMat)
    jMat <- diag(1, nrow = k, ncol = k)
    dimnames(jMat) <- list(nms, nms)
    if (k < 2L) {
        return(jMat)
    }
    codes <- lapply(seq_len(k), function(j) {
        ok <- !is.na(adjPMat[, j]) & (adjPMat[, j] < alpha)
        if (!isContrast) {
            return(which(ok))
        }
        sgn <- ifelse(statMat[ok, j] >= 0, "+", "-")
        paste0(which(ok), sgn)
    })
    for (a in seq_len(k - 1L)) {
        for (b in (a + 1L):k) {
            uLen <- length(union(codes[[a]], codes[[b]]))
            val <- if (uLen == 0L) {
                1.0
            } else {
                length(intersect(codes[[a]], codes[[b]])) / uLen
            }
            jMat[a, b] <- val
            jMat[b, a] <- val
        }
    }
    jMat
}

## Median pairwise agreement of the pipelines that ran, read from the stored
## matrices: the Spearman rank correlation of their per-feature statistics
## and the Jaccard index of their significant sets. `NA` with fewer than two
## pipelines. Undefined pairwise correlations are stored as `NA` and ignored
## in the median (`na.rm = TRUE`).
.pipelineAgreement <- function(rankCorMatrix, jaccardMatrix = NULL) {
    medOff <- function(m) {
        if (!is.matrix(m) || ncol(m) < 2L) {
            return(NA_real_)
        }
        stats::median(m[upper.tri(m)], na.rm = TRUE)
    }
    list(
        medianRankCor = medOff(rankCorMatrix),
        medianJaccard = medOff(jaccardMatrix)
    )
}

## The agreement of the pipelines as text for `print()` and the plot
## subtitles ("median rank correlation 0.97"); "" when it is undefined.
.rankAgreementText <- function(robObj, prefix = "median rank correlation") {
    agr <- .pipelineAgreement(robObj$rankCorMatrix)$medianRankCor
    if (!is.finite(agr)) {
        return("")
    }
    sprintf("%s %.2f", prefix, agr)
}

## Bonferroni partial-conjunction p-value of Benjamini & Heller (2008,
## Biometrics 64:1215-1222, doi:10.1111/j.1541-0420.2007.00984.x) for the null
## "fewer than u of the K eligible pipelines carry an effect":
## p = min(1, (K - u + 1) * p_(u)), with p_(u) the u-th smallest p-value.
## K is the fixed eligible pipeline denominator `length(pVec)` and
## u = ceiling(minProp * K); pipelines in which a feature could not be tested
## (non-finite p-value or statistic) receive p = 1 in both directions rather
## than shrinking K. For a contrast the bound is formed separately for each
## direction from one-sided p-values (p / 2 on the side of the statistic,
## 1 - p / 2 on the other, 1 when untestable) and combined as 2 * min(up, down).
## Assumptions: valid per-pipeline p-values; no assumption on the dependence
## between pipelines (the Bonferroni form holds under arbitrary dependence).
.rowPartialConjunctionP <- function(pVec, statVec, minProp, isContrast) {
    ok <- is.finite(pVec) & (!isContrast | is.finite(statVec))
    if (!any(ok)) {
        return(NA_real_)
    }
    kAll <- length(pVec)
    u <- max(1L, min(kAll, as.integer(ceiling(minProp * kAll))))
    mult <- kAll - u + 1L
    if (!isContrast) {
        pAll <- rep(1, kAll)
        pAll[ok] <- pmin(pmax(pVec[ok], 0), 1)
        return(min(1, mult * sort(pAll)[u]))
    }
    pPlus <- rep(1, kAll)
    pMinus <- rep(1, kAll)
    pSub <- pmin(pmax(pVec[ok], 0), 1)
    sSub <- statVec[ok]
    pPlus[ok] <- ifelse(sSub >= 0, pSub / 2, 1 - pSub / 2)
    pMinus[ok] <- ifelse(sSub <= 0, pSub / 2, 1 - pSub / 2)
    pcPlus <- min(1, mult * sort(pPlus)[u])
    pcMinus <- min(1, mult * sort(pMinus)[u])
    min(1, 2 * min(pcPlus, pcMinus))
}

.collectLeafMatrices <- function(x, okIds, leafRes, isContrast) {
    nF <- nrow(x)
    k <- length(okIds)
    fNames <- rownames(x)
    mk <- function() {
        matrix(NA_real_, nrow = nF, ncol = k, dimnames = list(fNames, okIds))
    }
    estMat <- mk()
    ciLowMat <- mk()
    ciHighMat <- mk()
    statMat <- mk()
    pMat <- mk()
    qMat <- mk()
    effCols <- stats::setNames(character(k), okIds)
    effScales <- stats::setNames(rep(NA_character_, k), okIds)
    effKinds <- effScales

    for (j in seq_len(k)) {
        id <- okIds[j]
        one <- leafRes[[id]]
        tbl <- one$tbl
        eCol <- one$effCol
        effCols[j] <- eCol
        if (!is.null(one$meta$scale)) {
            effScales[j] <- as.character(one$meta$scale)
        }
        if (!is.null(one$kind)) {
            effKinds[j] <- one$kind
        }
        estMat[, j] <- as.numeric(tbl[[eCol]])
        statMat[, j] <- as.numeric(tbl$statistic)
        pMat[, j] <- as.numeric(tbl$pValue)
        qMat[, j] <- as.numeric(tbl$adjPValue)
        if (isContrast) {
            ciLowMat[, j] <- as.numeric(tbl$ciLow)
            ciHighMat[, j] <- as.numeric(tbl$ciHigh)
        }
    }
    list(
        estimate = estMat, ciLow = ciLowMat, ciHigh = ciHighMat,
        statistic = statMat, pValue = pMat, adjPValue = qMat,
        effectColumns = effCols, effectScales = effScales,
        effectKinds = effKinds
    )
}

## TRUE for a difference of plain logarithms, read from what each test
## result recorded: its effect column is one of the names `testContrast()`
## gives such a difference (`.mapLogEffectCol()`: "log<base>FC" for a
## recorded base, "lnFC" for natural logs, "logDiff" when the base is not
## recorded) and its layer scale is "log". The scale alone is not enough: a
## glog layer is also recorded as "log" (its effect is "glogDiff").
.isLogEffectColumn <- function(effCols, effScales) {
    isName <- grepl("^log[0-9.]+FC$|^lnFC$|^logDiff$", effCols)
    isName & effScales %in% "log"
}

## Pipelines whose effect estimates can share one axis and one summary: same
## effect column, same scale of the layer the test ran on (read from each
## stored test result's metadata) and same kind of values (`effKinds`, from
## `.testedLayerKind()`: the transformation that set the scale and the
## recorded log base). The effect column alone is not enough: a
## Hodges-Lehmann shift is called "hlShift" on every scale; nor is the
## scale: log2, log10 and glog layers are all recorded as "log", and their
## shifts are in different units.
## The pooled set is the reference pipeline's, unless some pipeline reports a
## log-scale difference and the reference does not; then the set of the
## first pipeline with a log-scale difference is used ("log2FC" first when
## present).
.commensurateEffectSet <- function(
    effCols, effScales, refId, effKinds = NULL
) {
    keys <- paste(effCols, effScales, sep = "|")
    if (!is.null(effKinds)) {
        keys <- paste(keys, effKinds[names(effCols)], sep = "|")
    }
    names(keys) <- names(effCols)
    refKey <- keys[[refId]]
    isLog <- stats::setNames(
        .isLogEffectColumn(effCols, effScales), names(effCols)
    )
    if (any(isLog) && !isLog[[refId]]) {
        pick <- which(isLog)
        isFc2 <- effCols[pick] == "log2FC"
        refKey <- keys[[if (any(isFc2)) pick[isFc2][1L] else pick[1L]]]
    }
    ids <- names(keys)[keys == refKey]
    first <- ids[1L]
    list(
        ids = ids, effectColumn = unname(effCols[[first]]),
        effectScale = unname(effScales[[first]])
    )
}

## Per-feature significance shares across pipelines (robust = significant
## with a consistent sign in >= 90% of pipelines).
## The denominator is every pipeline that ran (all columns): a pipeline in
## which the feature could not be tested (non-finite q or statistic) counts as
## not significant. `nUsed` is the number of pipelines in which the feature
## was testable. The weighted share uses the same denominator: the weights of
## all pipelines that ran, summing to 1. Sign consistency is the larger share
## of positive or negative estimates among the pipelines with an estimate.
## Janus rule: significant (q < alpha) with a positive statistic in at least
## one pipeline and significant with a negative statistic in at least one
## other pipeline.
.summarizeContrastDirections <- function(
    qMat, statMat, estMat, weights, alpha
) {
    nF <- nrow(qMat)
    kAll <- ncol(qMat)
    wAll <- weights / sum(weights)
    propSig <- rep(NA_real_, nF)
    wPropSig <- rep(NA_real_, nF)
    signCons <- rep(NA_real_, nF)
    janus <- rep(FALSE, nF)
    nUsed <- integer(nF)

    for (i in seq_len(nF)) {
        ok <- is.finite(qMat[i, ]) & is.finite(statMat[i, ])
        nUsed[i] <- sum(ok)
        if (nUsed[i] == 0L) next
        hitPos <- ok & (qMat[i, ] < alpha) & (statMat[i, ] > 0)
        hitNeg <- ok & (qMat[i, ] < alpha) & (statMat[i, ] < 0)
        nPos <- sum(hitPos)
        nNeg <- sum(hitNeg)
        propSig[i] <- max(nPos, nNeg) / kAll
        wPropSig[i] <- max(sum(wAll[hitPos]), sum(wAll[hitNeg]))
        janus[i] <- (nPos > 0L) && (nNeg > 0L)
        eSub <- estMat[i, ok]
        signCons[i] <- max(mean(eSub > 0), mean(eSub < 0))
    }
    list(
        nUsed = nUsed, propSig = propSig, weightedPropSig = wPropSig,
        signConsistency = signCons, janusFlag = janus
    )
}

## Omnibus counterpart of `.summarizeContrastDirections()`: share of all
## pipelines that ran in which the feature is significant (q < alpha); a
## pipeline in which it could not be tested counts as not significant.
.summarizeOmnibusHits <- function(qMat, weights, alpha) {
    nF <- nrow(qMat)
    kAll <- ncol(qMat)
    wAll <- weights / sum(weights)
    propSig <- rep(NA_real_, nF)
    wPropSig <- rep(NA_real_, nF)
    nUsed <- integer(nF)
    for (i in seq_len(nF)) {
        ok <- is.finite(qMat[i, ])
        nUsed[i] <- sum(ok)
        if (nUsed[i] == 0L) next
        hits <- ok & (qMat[i, ] < alpha)
        propSig[i] <- sum(hits) / kAll
        wPropSig[i] <- sum(wAll[hits])
    }
    list(
        nUsed = nUsed, propSig = propSig, weightedPropSig = wPropSig,
        signConsistency = rep(NA_real_, nF), janusFlag = rep(FALSE, nF)
    )
}

.computeRowSpreadSummary <- function(mat) {
    med <- MatrixGenerics::rowMedians(mat, na.rm = TRUE)
    iqr <- MatrixGenerics::rowIQRs(mat, na.rm = TRUE)
    mn <- MatrixGenerics::rowMins(mat, na.rm = TRUE)
    mx <- MatrixGenerics::rowMaxs(mat, na.rm = TRUE)
    noObs <- MatrixGenerics::rowSums2(is.finite(mat)) == 0L
    med[noObs] <- NA_real_
    iqr[noObs] <- NA_real_
    mn[noObs] <- NA_real_
    mx[noObs] <- NA_real_
    list(median = med, iqr = iqr, min = mn, max = mx)
}

.computeNormalizedRankMat <- function(pMat) {
    rMat <- matrix(NA_real_, nrow = nrow(pMat), ncol = ncol(pMat))
    dimnames(rMat) <- dimnames(pMat)
    for (j in seq_len(ncol(pMat))) {
        ok <- is.finite(pMat[, j])
        if (any(ok)) {
            rMat[ok, j] <- rank(pMat[ok, j], ties.method = "average") / sum(ok)
        }
    }
    rMat
}

.classifyRobustnessRows <- function(actF, dirSum, minProp, useWeights) {
    nF <- length(actF)
    cls <- rep("excluded", nF)
    st <- rep("excluded", nF)
    scoreUse <- if (isTRUE(useWeights)) {
        dirSum$weightedPropSig
    } else {
        dirSum$propSig
    }
    hasObs <- actF & (dirSum$nUsed > 0L)
    noObs <- actF & (dirSum$nUsed == 0L)
    cls[noObs] <- "insufficientN"
    st[noObs] <- "insufficientN"
    st[hasObs] <- "ok"
    cls[hasObs] <- "nonSignificant"
    anySig <- hasObs & is.finite(dirSum$propSig) & (dirSum$propSig > 0)
    cls[anySig] <- "pipelineSensitive"
    isRob <- hasObs & is.finite(scoreUse) & (scoreUse >= minProp)
    cls[isRob] <- "robust"
    isJan <- hasObs & dirSum$janusFlag
    cls[isJan] <- "janus"
    list(classification = cls, status = st)
}

.leafMeasuredSupport <- function(curObj, statLayer, cfg, testedIdx) {
    impInfo <- .imputedLayerLineage(curObj, statLayer)
    isImp <- !is.null(impInfo)
    vs <- as.matrix(.valueStatusOf(curObj))[, testedIdx, drop = FALSE]
    baseLay <- .detectionLayer(curObj)
    baseM <- as.matrix(
        SummarizedExperiment::assay(curObj, baseLay)
    )[, testedIdx, drop = FALSE]
    curM <- as.matrix(
        SummarizedExperiment::assay(curObj, statLayer)
    )[, testedIdx, drop = FALSE]
    meas <- !is.na(vs) & vs == "measured" & is.finite(baseM) & is.finite(curM)
    if (isImp && !is.null(impInfo$preLayer)) {
        preM <- as.matrix(
            SummarizedExperiment::assay(curObj, impInfo$preLayer)
        )[, testedIdx, drop = FALSE]
        meas <- meas & is.finite(preM)
    }
    dim(meas) <- dim(vs)
    .summarizeMeasuredByGroup(curObj, meas, curM, vs, testedIdx, cfg, isImp)
}

.summarizeMeasuredByGroup <- function(
    curObj, meas, curM, vs, testedIdx, cfg, isImp
) {
    grp <- as.character(SummarizedExperiment::colData(curObj)[[cfg$group]][
        testedIdx
    ])
    ndStates <- c("notDetected", "belowLOD", "missing")
    if (identical(cfg$analysis, "contrast")) {
        numCols <- !is.na(grp) & grp == cfg$contrast[1L]
        denCols <- !is.na(grp) & grp == cfg$contrast[2L]
        cmpCols <- numCols | denCols
        nNum <- as.integer(rowSums(meas[, numCols, drop = FALSE]))
        nDen <- as.integer(rowSums(meas[, denCols, drop = FALSE]))
        out <- list(nNum = nNum, nDen = nDen, minArm = pmin(nNum, nDen))
    } else {
        uGrp <- unique(grp[!is.na(grp) & nzchar(trimws(grp))])
        cmpCols <- !is.na(grp) & grp %in% uGrp
        if (length(uGrp) == 0L) {
            zeroN <- integer(nrow(curObj))
            out <- list(
                nGroupsMeasured = zeroN, minGroupMeasured = zeroN,
                minArm = zeroN
            )
        } else {
            perG <- vapply(uGrp, function(lv) {
                cols <- !is.na(grp) & grp == lv
                as.integer(rowSums(meas[, cols, drop = FALSE]))
            }, integer(nrow(curObj)))
            if (!is.matrix(perG)) {
                perG <- matrix(perG, nrow = nrow(curObj))
            }
            nGrpMeas <- as.integer(rowSums(perG > 0L))
            minGrpMeas <- as.integer(apply(perG, 1L, min))
            out <- list(
                nGroupsMeasured = nGrpMeas, minGroupMeasured = minGrpMeas,
                minArm = minGrpMeas
            )
        }
    }
    vsCmp <- vs[, cmpCols, drop = FALSE]
    out$isImputed <- isImp
    out$featImputed <- if (isImp) {
        rowSums(
            !meas[, cmpCols, drop = FALSE] &
                is.finite(curM[, cmpCols, drop = FALSE])
        ) > 0L
    } else {
        rep(FALSE, nrow(curObj))
    }
    out$hasBelowLOQ <- rowSums(!is.na(vsCmp) & vsCmp == "belowLOQ") > 0L
    out$hasNonDetect <- rowSums(!is.na(vsCmp) & vsCmp %in% ndStates) > 0L
    out
}

.aggregateMeasuredSupport <- function(x, okIds, leafRes, cfg) {
    supList <- lapply(okIds, function(id) leafRes[[id]]$measSupport)
    minArm <- do.call(pmin, lapply(supList, `[[`, "minArm"))
    anyImp <- Reduce(`|`, lapply(supList, `[[`, "featImputed"))
    hasLoq <- Reduce(`|`, lapply(supList, `[[`, "hasBelowLOQ"))
    hasNd <- Reduce(`|`, lapply(supList, `[[`, "hasNonDetect"))
    cols <- if (identical(cfg$analysis, "contrast")) {
        data.frame(
            nMeasuredNumerator = do.call(pmin, lapply(supList, `[[`, "nNum")),
            nMeasuredDenominator = do.call(pmin, lapply(supList, `[[`, "nDen")),
            stringsAsFactors = FALSE
        )
    } else {
        data.frame(
            nGroupsMeasured = do.call(
                pmin, lapply(supList, `[[`, "nGroupsMeasured")
            ),
            minGroupMeasured = do.call(
                pmin, lapply(supList, `[[`, "minGroupMeasured")
            ),
            stringsAsFactors = FALSE
        )
    }
    list(
        minArm = minArm, anyImputed = anyImp, hasBelowLOQ = hasLoq,
        hasNonDetect = hasNd, cols = cols
    )
}

.lowMeasuredWarnHeadline <- function(ids, nZero, nOne, isContrast) {
    grpTxt <- if (isContrast) "contrasted group" else "tested group"
    nTot <- nZero + nOne
    if (nOne == 0L) {
        return(.cliLiteral(sprintf(
            paste(
                "%d active feature(s) have zero original measured",
                "observations in at least one %s (%s): abundance robustness",
                "was withheld (`classification = \"unassessable\"`,",
                "`status = \"noMeasuredGroup\"`, `pcAdjPValue = NA`)."
            ),
            nZero, grpTxt, .formatExamples(ids)
        )))
    }
    if (nZero == 0L) {
        return(.cliLiteral(sprintf(
            paste(
                "%d active feature(s) have only 1 original measured",
                "observation (< 2 required) in at least one %s (%s):",
                "abundance robustness was withheld",
                "(`classification = \"unassessable\"`,",
                "`status = \"insufficientMeasuredSupport\"`,",
                "`pcAdjPValue = NA`)."
            ),
            nOne, grpTxt, .formatExamples(ids)
        )))
    }
    .cliLiteral(sprintf(
        paste(
            "%d active feature(s) have fewer than 2 original measured",
            "observations in at least one %s (%d with zero original measured,",
            "%d with 1; %s): abundance robustness was withheld",
            "(`classification = \"unassessable\"`,",
            "`status = \"noMeasuredGroup\"` or",
            "`\"insufficientMeasuredSupport\"`, `pcAdjPValue = NA`)."
        ),
        nTot, grpTxt, nZero, nOne, .formatExamples(ids)
    ))
}

.lowMeasuredWarnDetail <- function(origSupport, lowMeas) {
    anyImp <- any(origSupport$anyImputed[lowMeas])
    anyLoq <- any(origSupport$hasBelowLOQ[lowMeas])
    anyNd <- any(origSupport$hasNonDetect[lowMeas])
    causeTxt <- if (anyImp) {
        paste(
            "Abundance robustness requires at least 2 original measured values",
            "per group in every contributing pipeline; agreement across",
            "imputation pipelines cannot establish a measured abundance",
            "difference from fewer than 2 measured observations."
        )
    } else if (anyLoq) {
        paste(
            "Abundance robustness requires at least 2 values with",
            "`valueStatus == \"measured\"` per group in every contributing",
            "pipeline; values flagged `belowLOQ` are not counted as",
            "quantified measurements."
        )
    } else {
        paste(
            "Abundance robustness requires at least 2 original measured",
            "observations per group in every contributing pipeline."
        )
    }
    nextTxt <- if (anyNd && !anyLoq) {
        paste(
            "Use `testDetection()` to test presence/absence or detection",
            "differences separately from measured abundance."
        )
    } else if (anyLoq && !anyNd) {
        paste(
            "Values flagged `belowLOQ` count as detected by default in",
            "`testDetection()`; assess censored quantification differences",
            "separately and inspect the measured-count columns."
        )
    } else {
        paste(
            "Use `testDetection()` for non-detects (`notDetected`, `belowLOD`,",
            "`missing`); note that `belowLOQ` cells count as detected by",
            "default in `testDetection()`."
        )
    }
    c("x" = causeTxt, "i" = nextTxt)
}

.warnLowMeasuredRobustness <- function(
    x, zeroArm, oneArm, origSupport, isContrast
) {
    lowMeas <- zeroArm | oneArm
    nZero <- sum(zeroArm)
    nOne <- sum(oneArm)
    if (nZero + nOne == 0L) {
        return(invisible(NULL))
    }
    ids <- rownames(x)[which(lowMeas)]
    .mastroWarn(
        c(
            .lowMeasuredWarnHeadline(ids, nZero, nOne, isContrast),
            .lowMeasuredWarnDetail(origSupport, lowMeas)
        ),
        class = "mastro_warning_assumption"
    )
    invisible(NULL)
}

.applyLowMeasuredWithholding <- function(df, zeroArm, oneArm) {
    lowMeas <- zeroArm | oneArm
    if (!any(lowMeas)) {
        return(df)
    }
    for (col in c(
        "propSig", "weightedPropSig", "signConsistency", "pcPValue",
        "pcAdjPValue", "vibrationRatio"
    )) {
        if (col %in% names(df)) {
            df[[col]][lowMeas] <- NA_real_
        }
    }
    df$janusFlag[lowMeas] <- NA
    df$classification[lowMeas] <- "unassessable"
    df$status[zeroArm] <- "noMeasuredGroup"
    df$status[oneArm] <- "insufficientMeasuredSupport"
    df
}

.computeVibrationRatio <- function(
    actF, lowMeas, isContrast, comm, mats, estComm, effSp
) {
    vibRatio <- rep(NA_real_, length(actF))
    hasCi <- isTRUE(isContrast) && length(comm$ids) >= 2L &&
        !is.null(mats$ciLow) && !is.null(mats$ciHigh)
    if (!hasCi) {
        return(vibRatio)
    }
    nCommFin <- MatrixGenerics::rowSums2(is.finite(estComm))
    ciW <- mats$ciHigh[, comm$ids, drop = FALSE] -
        mats$ciLow[, comm$ids, drop = FALSE]
    ciW[!is.finite(ciW) | ciW <= 0] <- NA_real_
    medCiW <- MatrixGenerics::rowMedians(ciW, na.rm = TRUE)
    effRng <- effSp$max - effSp$min
    okVib <- actF & !lowMeas & (nCommFin >= 2L) &
        is.finite(effRng) & is.finite(medCiW) & (medCiW > 0)
    vibRatio[okVib] <- effRng[okVib] / medCiW[okVib]
    vibRatio
}

.buildRobustnessFeatureTable <- function(
    x, mats, weights, refId, minProp, useWeights, alpha, adjustMethod,
    isContrast, nAttempted = ncol(mats$adjPValue), origSupport = NULL
) {
    actF <- .activeFeatures(x)
    dirSum <- if (isContrast) {
        .summarizeContrastDirections(
            mats$adjPValue, mats$statistic, mats$estimate, weights, alpha
        )
    } else {
        .summarizeOmnibusHits(mats$adjPValue, weights, alpha)
    }
    lowMeas <- if (!is.null(origSupport)) {
        actF & (origSupport$minArm < 2L) & (dirSum$nUsed > 0L)
    } else {
        rep(FALSE, nrow(x))
    }
    zeroArm <- lowMeas & if (!is.null(origSupport)) {
        origSupport$minArm == 0L
    } else {
        rep(FALSE, nrow(x))
    }
    oneArm <- lowMeas & !zeroArm
    comm <- .commensurateEffectSet(
        mats$effectColumns, mats$effectScales, refId, mats$effectKinds
    )
    estComm <- mats$estimate[, comm$ids, drop = FALSE]
    effSp <- .computeRowSpreadSummary(estComm)
    vibRatio <- .computeVibrationRatio(
        actF, lowMeas, isContrast, comm, mats, estComm, effSp
    )
    statSp <- .computeRowSpreadSummary(mats$statistic)
    pForRank <- mats$pValue
    if (any(lowMeas)) {
        pForRank[lowMeas, ] <- NA_real_
    }
    rkSp <- .computeRowSpreadSummary(.computeNormalizedRankMat(pForRank))

    pcP <- vapply(seq_len(nrow(x)), function(i) {
        if (!actF[i] || lowMeas[i]) return(NA_real_)
        .rowPartialConjunctionP(
            mats$pValue[i, ], mats$statistic[i, ], minProp, isContrast
        )
    }, numeric(1))
    pcAdj <- rep(NA_real_, nrow(x))
    okPc <- actF & !lowMeas & is.finite(pcP)
    if (any(okPc)) {
        pcAdj[okPc] <- stats::p.adjust(pcP[okPc], method = adjustMethod)
    }
    cl <- .classifyRobustnessRows(actF, dirSum, minProp, useWeights)
    df <- data.frame(
        propSig = dirSum$propSig, weightedPropSig = dirSum$weightedPropSig,
        signConsistency = dirSum$signConsistency, janusFlag = dirSum$janusFlag,
        pcPValue = pcP, pcAdjPValue = pcAdj,
        medianEffect = effSp$median, iqrEffect = effSp$iqr,
        minEffect = effSp$min, maxEffect = effSp$max,
        vibrationRatio = vibRatio,
        medianStat = statSp$median, iqrStat = statSp$iqr,
        minStat = statSp$min, maxStat = statSp$max,
        medianRank = rkSp$median, iqrRank = rkSp$iqr,
        nPipelines = rep(as.integer(ncol(mats$adjPValue)), nrow(x)),
        nPipelinesAttempted = rep(as.integer(nAttempted), nrow(x)),
        nTestable = dirSum$nUsed, classification = cl$classification,
        status = cl$status, row.names = rownames(x), stringsAsFactors = FALSE
    )
    if (!is.null(origSupport)) {
        for (nm in colnames(origSupport$cols)) {
            df[[nm]] <- origSupport$cols[[nm]]
        }
        df <- .applyLowMeasuredWithholding(df, zeroArm, oneArm)
        .warnLowMeasuredRobustness(x, zeroArm, oneArm, origSupport, isContrast)
    }
    list(df = df, commensurate = comm, lowMeas = lowMeas)
}

.computeLeaveOneOutSummary <- function(
    mats, scoreMat, actF, minProp, useWeights, alpha, isContrast, fullRobIdx
) {
    okIds <- colnames(mats$adjPValue)
    k <- length(okIds)
    if (k < 3L) {
        return(data.frame(
            droppedPipeline = okIds, nRobustWithout = NA_integer_,
            retainedFromFull = NA_integer_, jaccardWithFull = NA_real_,
            stringsAsFactors = FALSE
        ))
    }
    rows <- lapply(seq_len(k), function(dropIdx) {
        keep <- setdiff(seq_len(k), dropIdx)
        wSub <- .computePipelineWeights(scoreMat[, keep, drop = FALSE])$weights
        dSub <- if (isContrast) {
            .summarizeContrastDirections(
                mats$adjPValue[, keep, drop = FALSE],
                mats$statistic[, keep, drop = FALSE],
                mats$estimate[, keep, drop = FALSE], wSub, alpha
            )
        } else {
            .summarizeOmnibusHits(
                mats$adjPValue[, keep, drop = FALSE], wSub, alpha
            )
        }
        clSub <- .classifyRobustnessRows(actF, dSub, minProp, useWeights)
        robSub <- which(clSub$classification == "robust")
        uLen <- length(union(fullRobIdx, robSub))
        jac <- if (uLen == 0L) {
            1
        } else {
            length(intersect(fullRobIdx, robSub)) / uLen
        }
        data.frame(
            droppedPipeline = okIds[dropIdx], nRobustWithout = length(robSub),
            retainedFromFull = length(intersect(fullRobIdx, robSub)),
            jaccardWithFull = jac, stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

.extractPipelineStageMatrix <- function(validEntries, okIds, leafRes = NULL) {
    stageNames <- c(
        "correctDrift", "correctBatch", "normalizeSamples",
        "transformValues", "imputeMissing", "scaleFeatures"
    )
    eMap <- stats::setNames(validEntries, vapply(validEntries, `[[`, "", "id"))
    mat <- matrix(
        "none", nrow = length(okIds), ncol = length(stageNames),
        dimnames = list(okIds, stageNames)
    )
    uniStages <- setdiff(stageNames, "scaleFeatures")
    for (i in seq_along(okIds)) {
        id <- okIds[i]
        st <- eMap[[id]]$stepArgs
        for (sNm in intersect(names(st), uniStages)) {
            mat[i, sNm] <- as.character(st[[sNm]]$method)
        }
        if (!is.null(leafRes) && isTRUE(leafRes[[id]]$noOpImputation)) {
            mat[i, "imputeMissing"] <- "none"
        }
    }
    as.data.frame(mat, stringsAsFactors = FALSE)
}

.fitStageMarginalSS <- function(stageDf, varied, yMat) {
    facDf <- as.data.frame(lapply(stageDf[varied], factor))
    fFull <- stats::as.formula(paste("~", paste(varied, collapse = " + ")))
    xFull <- stats::model.matrix(fFull, data = facDf)
    fitFull <- stats::lm.fit(xFull, yMat)
    rssFull <- sum(fitFull$residuals^2)
    rankFull <- fitFull$rank
    dfResid <- nrow(xFull) - rankFull
    nLvls <- vapply(varied, function(v) nlevels(facDf[[v]]), integer(1))
    perStage <- lapply(seq_along(varied), function(i) {
        st <- varied[i]
        others <- setdiff(varied, st)
        xRed <- if (length(others) == 0L) {
            matrix(1, nrow = nrow(facDf), ncol = 1L)
        } else {
            fStr <- paste("~", paste(others, collapse = " + "))
            stats::model.matrix(stats::as.formula(fStr), data = facDf)
        }
        fitRed <- stats::lm.fit(xRed, yMat)
        dfStage <- rankFull - fitRed$rank
        aliased <- dfStage < (nLvls[i] - 1L)
        ssVal <- if (aliased) {
            NA_real_
        } else {
            max(0, sum(fitRed$residuals^2) - rssFull)
        }
        list(ss = ssVal, aliased = aliased)
    })
    ssStage <- vapply(perStage, `[[`, numeric(1), "ss")
    names(ssStage) <- varied
    aliased <- vapply(perStage, `[[`, logical(1), "aliased")
    names(aliased) <- varied
    list(
        ssStage = ssStage, rssFull = rssFull, nLvls = nLvls,
        rankFull = rankFull, nColsFull = ncol(xFull), dfResid = dfResid,
        aliased = aliased
    )
}

## Vectorized marginal (Type-II) stage variance decomposition across pipelines
## (Simonsohn et al. 2020; Kristanto et al. 2024). When stages are collinear
## or partially aliased (`rankFull < ncol(xFull)` / `dfStage < nLevels - 1`),
## non-identifiable stage shares (and `residualInteraction` when `dfResid == 0`)
## are set to `NA_real_` and tagged via `collinear` / `collinearStages`.
.computeStageVariance <- function(stageDf, scoreMat) {
    varied <- Filter(function(col) {
        length(unique(stageDf[[col]])) >= 2L
    }, colnames(stageDf))
    if (length(varied) == 0L) {
        return(data.frame(
            stage = character(), nLevels = integer(),
            eta2Percent = numeric(), stringsAsFactors = FALSE
        ))
    }
    completeRows <- MatrixGenerics::rowSums2(!is.finite(scoreMat)) == 0L
    if (!any(completeRows)) {
        nLv <- vapply(varied, function(v) {
            length(unique(stageDf[[v]]))
        }, integer(1))
        return(data.frame(
            stage = varied, nLevels = nLv,
            eta2Percent = NA_real_, stringsAsFactors = FALSE
        ))
    }
    yMat <- t(scoreMat[completeRows, , drop = FALSE])
    yCent <- sweep(yMat, 2L, colMeans(yMat), "-")
    ssTot <- sum(yCent^2)
    if (ssTot <= 1e-15) {
        nLv <- vapply(varied, function(v) {
            length(unique(stageDf[[v]]))
        }, integer(1))
        return(data.frame(
            stage = varied, nLevels = unname(nLv),
            eta2Percent = rep(0, length(varied)), stringsAsFactors = FALSE
        ))
    }
    fitSs <- .fitStageMarginalSS(stageDf, varied, yMat)
    isCollinear <- (fitSs$rankFull < fitSs$nColsFull) || any(fitSs$aliased)
    collinearStages <- varied[fitSs$aliased]
    stageShares <- ifelse(
        fitSs$aliased, NA_real_, 100 * fitSs$ssStage / ssTot
    )
    residShare <- if (length(varied) >= 2L && fitSs$dfResid <= 0L) {
        NA_real_
    } else {
        100 * max(0, fitSs$rssFull) / ssTot
    }
    out <- data.frame(
        stage = c(varied, "residualInteraction"),
        nLevels = c(fitSs$nLvls, NA_integer_),
        eta2Percent = c(unname(stageShares), residShare),
        stringsAsFactors = FALSE
    )
    rownames(out) <- NULL
    attr(out, "dfResid") <- as.integer(fitSs$dfResid)
    if (isCollinear) {
        attr(out, "collinear") <- TRUE
        attr(out, "collinearStages") <- collinearStages
    }
    out
}

.stageCollinearityRecord <- function(stepVar) {
    if (!isTRUE(attr(stepVar, "collinear"))) {
        return(NULL)
    }
    list(
        collinear = TRUE,
        collinearStages = as.character(attr(stepVar, "collinearStages"))
    )
}

## Symmetric orthogonal Procrustes similarity r in [0, 1] (Gower 1975,
## doi:10.1007/BF02291478; Peres-Neto & Jackson 2001).
.procrustesPairR <- function(aMat, bMat) {
    if (is.null(aMat) || is.null(bMat)) return(NA_real_)
    ok <- MatrixGenerics::rowSums2(!is.finite(aMat)) == 0L &
        MatrixGenerics::rowSums2(!is.finite(bMat)) == 0L
    if (sum(ok) < 3L) return(NA_real_)
    kCol <- min(ncol(aMat), ncol(bMat))
    aSub <- scale(
        aMat[ok, seq_len(kCol), drop = FALSE], center = TRUE, scale = FALSE
    )
    bSub <- scale(
        bMat[ok, seq_len(kCol), drop = FALSE], center = TRUE, scale = FALSE
    )
    nA <- sqrt(sum(aSub^2))
    nB <- sqrt(sum(bSub^2))
    if (nA <= 1e-12 || nB <= 1e-12) return(NA_real_)
    sv <- svd(crossprod(aSub / nA, bSub / nB))$d
    min(1, max(0, sum(sv)))
}

.kendallConcordanceW <- function(mat) {
    if (is.null(mat)) return(NA_real_)
    ok <- MatrixGenerics::rowSums2(!is.finite(mat)) == 0L
    m <- sum(ok)
    k <- ncol(mat)
    if (m < 2L || k < 2L) return(NA_real_)
    rMat <- apply(mat[ok, , drop = FALSE], 2L, rank, ties.method = "average")
    rSum <- rowSums(rMat)
    sVal <- sum((rSum - mean(rSum))^2)
    min(1, max(0, 12 * sVal / (k^2 * (m^3 - m))))
}

.pairProcrustesMatrix <- function(okIds, leafRes, slotNm) {
    k <- length(okIds)
    m <- diag(1, nrow = k, ncol = k)
    dimnames(m) <- list(okIds, okIds)
    for (a in seq_len(k - 1L)) {
        for (b in (a + 1L):k) {
            rVal <- .procrustesPairR(
                leafRes[[okIds[a]]]$mv[[slotNm]],
                leafRes[[okIds[b]]]$mv[[slotNm]]
            )
            m[a, b] <- rVal
            m[b, a] <- rVal
        }
    }
    m
}

.summarizeMultivariate <- function(okIds, leafRes, mode) {
    if (identical(mode, "none")) return(NULL)
    vecMat <- function(slotNm) {
        cols <- lapply(okIds, function(id) leafRes[[id]]$mv[[slotNm]])
        if (any(vapply(cols, is.null, logical(1)))) return(NULL)
        mat <- do.call(cbind, cols)
        colnames(mat) <- okIds
        mat
    }
    vecCor <- function(mat) {
        if (is.null(mat)) return(NULL)
        ## A constant column has no rank correlation: NA.
        suppressWarnings(stats::cor(
            mat, use = "pairwise.complete.obs", method = "spearman"
        ))
    }
    out <- list()
    if (mode %in% c("pca", "both")) {
        pMat <- vecMat("pcaLoad1")
        out$pcaProcrustes <- .pairProcrustesMatrix(okIds, leafRes, "pcaScores")
        out$pcaLoadingCor <- vecCor(pMat)
        out$pcaLoadingKendallW <- .kendallConcordanceW(pMat)
    }
    if (mode %in% c("plsda", "both")) {
        vMat <- vecMat("vip")
        out$plsdaProcrustes <- .pairProcrustesMatrix(
            okIds, leafRes, "plsScores"
        )
        out$vipRankCor <- vecCor(vMat)
        out$vipKendallW <- .kendallConcordanceW(vMat)
        out$plsdaScaling <- data.frame(
            pipeline = okIds,
            scaling = vapply(okIds, function(id) {
                leafRes[[id]]$mv$plsdaScaling
            }, character(1)),
            source = vapply(okIds, function(id) {
                leafRes[[id]]$mv$plsdaScalingSource
            }, character(1)),
            row.names = NULL, stringsAsFactors = FALSE
        )
    }
    out
}

.pipelineEntryFlags <- function(e, lr) {
    if (!isTRUE(e$validOrder)) {
        return(list(usesLabels = NA, invalidOrder = NA))
    }
    declared <- .pipelineMetaFlags(e$stepArgs)
    list(
        usesLabels = isTRUE(declared$usesLabels) ||
            isTRUE(lr$flags$usesLabels),
        invalidOrder = .pipelineForcesInvalidOrder(e$pipeline) ||
            isTRUE(lr$flags$invalidOrder)
    )
}

.deduplicateUnivariateLeaves <- function(allOkIds, leafRes, refId) {
    keys <- vapply(allOkIds, function(id) {
        as.character(leafRes[[id]]$univariateKey)[1L]
    }, character(1))
    uKeys <- unique(keys)
    uniIds <- character(length(uKeys))
    repMap <- stats::setNames(character(length(allOkIds)), allOkIds)
    for (i in seq_along(uKeys)) {
        grp <- allOkIds[keys == uKeys[i]]
        repId <- if (!is.null(refId) && refId %in% grp) refId else grp[1L]
        uniIds[i] <- repId
        repMap[grp] <- repId
    }
    list(
        uniIds = uniIds, allOkIds = allOkIds, repMap = repMap,
        collapsedIds = setdiff(allOkIds, uniIds), keys = keys
    )
}

.resolveRowRepId <- function(id, isOk, repMap) {
    if (!isOk) {
        return(NA_character_)
    }
    if (!is.null(repMap) && id %in% names(repMap)) {
        return(unname(repMap[[id]]))
    }
    id
}

.robustnessRowReason <- function(e, lr, isOk, unkCurveIds) {
    if (!isTRUE(e$validOrder)) {
        return(e$reason)
    }
    if (is.null(lr)) {
        return("not run")
    }
    if (isOk && e$id %in% unkCurveIds) {
        if (nzchar(lr$reason)) {
            return(paste(
                lr$reason, .curveStudyUnknownGroupsReason, sep = "; "
            ))
        }
        return(.curveStudyUnknownGroupsReason)
    }
    lr$reason
}

.pipelineSummaryRow <- function(
    e, lr, mats, weights, alpha, repMap = NULL, unkCurveIds = character()
) {
    id <- e$id
    isOk <- isTRUE(e$validOrder) && identical(lr$status, "ok")
    status <- if (!isTRUE(e$validOrder)) {
        "invalidOrder"
    } else if (isOk) {
        "ok"
    } else {
        "failed"
    }
    reason <- .robustnessRowReason(e, lr, isOk, unkCurveIds)
    fl <- .pipelineEntryFlags(e, lr)
    repId <- .resolveRowRepId(id, isOk, repMap)
    inUni <- isOk && identical(repId, id)
    nSig <- if (isOk) {
        sum(mats$adjPValue[, repId] < alpha, na.rm = TRUE)
    } else {
        NA_integer_
    }
    naChr <- NA_character_
    data.frame(
        pipeline = id, label = .formatPipelineShortLabel(e$stepArgs),
        hash = if (is.null(e$pipeline)) naChr else e$pipeline$hash,
        status = status,
        inUnivariateConsensus = inUni,
        univariateRepresentative = repId,
        weight = if (inUni) unname(weights[[id]]) else NA_real_,
        nSignificant = as.integer(nSig),
        effectColumn = if (isOk) unname(mats$effectColumns[[repId]]) else naChr,
        effectScale = if (isOk) unname(mats$effectScales[[repId]]) else naChr,
        usesLabels = fl$usesLabels, invalidOrder = fl$invalidOrder,
        reason = reason, stringsAsFactors = FALSE
    )
}

.buildPipelineSummaryTable <- function(
    allEntries, treeRes, mats, weights, alpha, repMap = NULL,
    unkCurveIds = character()
) {
    rows <- lapply(allEntries, function(e) {
        .pipelineSummaryRow(
            e, treeRes$results[[e$id]], mats, weights, alpha, repMap,
            unkCurveIds = unkCurveIds
        )
    })
    do.call(rbind, rows)
}

## Splits the pipelines that were run into those that produced a test result
## and those that failed, keeping each failure's reason so the number of
## pipelines considered is always reported.
.splitPipelineOutcomes <- function(validEntries, treeRes) {
    ids <- vapply(validEntries, `[[`, character(1), "id")
    isOk <- vapply(ids, function(id) {
        identical(treeRes$results[[id]]$status, "ok")
    }, logical(1))
    reasons <- vapply(ids[!isOk], function(id) {
        lr <- treeRes$results[[id]]
        if (is.null(lr)) "not run" else as.character(lr$reason)[1L]
    }, character(1))
    list(
        okIds = unname(ids[isOk]),
        failed = data.frame(
            pipeline = unname(ids[!isOk]), reason = unname(reasons),
            stringsAsFactors = FALSE
        ),
        nAttempted = length(ids)
    )
}

## Format at most five failed pipelines with their reasons, then "and n more".
.formatFailureReasons <- function(failed, maxItems = 5L) {
    shown <- utils::head(failed, maxItems)
    out <- sprintf(
        "\"%s\": %s", shown$pipeline,
        gsub("[[:space:]]*\n[[:space:]]*", " ", shown$reason)
    )
    if (nrow(failed) > maxItems) {
        out <- c(out, sprintf("and %d more", nrow(failed) - maxItems))
    }
    out
}

.requireTwoSucceeded <- function(outc) {
    if (length(outc$okIds) >= 2L) {
        return(invisible(NULL))
    }
    why <- .cliLiteral(.formatFailureReasons(outc$failed))
    .mastroAbort(
        c(
            sprintf(
                paste(
                    "Only %d of %d pipeline(s) ran; robustness needs at",
                    "least 2."
                ),
                length(outc$okIds), outc$nAttempted
            ),
            stats::setNames(why, rep("x", length(why))),
            "i" = paste(
                "Fix or remove the failing pipelines, or supply other",
                "candidates in `pipelines` or the stage vectors."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.failedPipelinesText <- function(outc) {
    if (nrow(outc$failed) == 0L) {
        return(character())
    }
    sprintf(
        "%d of %d pipeline(s) failed and are not in the result: %s.",
        nrow(outc$failed), outc$nAttempted,
        paste(.formatFailureReasons(outc$failed), collapse = "; ")
    )
}

.warnFailedPipelines <- function(outc, name) {
    if (nrow(outc$failed) == 0L) {
        return(invisible(NULL))
    }
    why <- .cliLiteral(.formatFailureReasons(outc$failed))
    .mastroWarn(
        c(
            sprintf(
                "%d of %d pipeline(s) failed and are not in the result.",
                nrow(outc$failed), outc$nAttempted
            ),
            stats::setNames(why, rep("x", length(why))),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Shares and classifications are over the %d pipeline(s)",
                    "that ran; see `results(x, \"%s\")$pipelineTable`."
                ),
                length(outc$okIds), name
            ))
        ),
        class = "mastro_warning_requirement"
    )
}

## One row per distinct warning raised inside the pipelines' own steps (as
## raised, `stepWarnings`, also on a leaf whose step failed) or the
## per-pipeline tests and models (`warnings`), with the pipelines it came
## from.
.aggregatePipelineWarnings <- function(leafRes) {
    ids <- names(leafRes)
    msgs <- lapply(leafRes, function(lr) {
        unique(as.character(c(lr$stepWarnings, lr$warnings)))
    })
    allMsg <- unique(unlist(msgs, use.names = FALSE))
    if (length(allMsg) == 0L) {
        return(data.frame(
            message = character(), pipelines = character(),
            nPipelines = integer(), stringsAsFactors = FALSE
        ))
    }
    from <- lapply(allMsg, function(m) {
        ids[vapply(msgs, function(v) m %in% v, logical(1))]
    })
    data.frame(
        message = allMsg,
        pipelines = vapply(from, paste, character(1), collapse = ", "),
        nPipelines = lengths(from), stringsAsFactors = FALSE
    )
}

.pipelineWarningsText <- function(wDf) {
    if (nrow(wDf) == 0L) {
        return(character())
    }
    sprintf(
        "%s [raised in %d pipeline(s): %s]",
        gsub("[[:space:]]*\n[[:space:]]*", " ", wDf$message),
        wDf$nPipelines, wDf$pipelines
    )
}

.raisePipelineWarnings <- function(wDf) {
    for (i in seq_len(nrow(wDf))) {
        ids <- strsplit(wDf$pipelines[i], ", ", fixed = TRUE)[[1L]]
        .mastroWarn(
            c(
                .cliLiteral(wDf$message[i]),
                "i" = .cliLiteral(sprintf(
                    "Raised inside %d pipeline(s): %s.",
                    length(ids), .formatExamples(ids)
                ))
            ),
            class = "mastro_warning_assumption"
        )
    }
    invisible(NULL)
}

## The warnings on log offsets learned from the data (`wDf`: their rows of
## the pipeline warnings), raised once for the call: as they were when every
## pipeline learned the same offset, otherwise as one warning that names the
## pipelines and where each offset is listed.
.raiseLogOffsetWarnings <- function(wDf, name) {
    if (nrow(wDf) <= 1L) {
        return(.raisePipelineWarnings(wDf))
    }
    ids <- unique(unlist(strsplit(wDf$pipelines, ", ", fixed = TRUE)))
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "%s from the data inside %d pipeline(s): %s.",
                .logOffsetWarningHead, length(ids), .formatExamples(ids)
            )),
            "!" = "Fold changes for intensities near an offset are attenuated.",
            "i" = .cliLiteral(sprintf(
                paste(
                    "The offset and base of each pipeline, and the number of",
                    "zero or negative values behind the offset, are listed in",
                    "`results(x, \"%s\")$pipelineWarnings`."
                ),
                name
            ))
        ),
        class = "mastro_warning_assumption"
    )
}

## Locked records of the per-pipeline tests: each pipeline's pipeline hash as
## locked by its test, and the hash of the features and of the samples that
## were tested, which must be the same in every pipeline.
.collectRobustnessLock <- function(okIds, leafRes, validEntries) {
    locks <- lapply(okIds, function(id) leafRes[[id]]$meta$lock)
    getOne <- function(nm) {
        vapply(locks, function(l) {
            if (is.null(l[[nm]])) NA_character_ else as.character(l[[nm]])
        }, character(1))
    }
    fHash <- unique(getOne("featureHash"))
    sHash <- unique(getOne("sampleHash"))
    if (length(fHash) != 1L || length(sHash) != 1L || anyNA(c(fHash, sHash))) {
        .mastroAbort(
            c(
                paste(
                    "The pipelines were not tested on one set of features",
                    "and samples."
                ),
                "x" = paste(
                    "A robustness result compares the same tests across",
                    "pipelines, so the locked feature and sample hashes",
                    "must be identical in every pipeline."
                ),
                "i" = paste(
                    "Check that no pipeline step changes which features or",
                    "samples are active."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    eMap <- stats::setNames(
        validEntries, vapply(validEntries, `[[`, character(1), "id")
    )
    list(
        featureHash = fHash, sampleHash = sHash,
        pipelines = data.frame(
            pipeline = okIds,
            declaredHash = vapply(okIds, function(id) {
                eMap[[id]]$pipeline$hash
            }, character(1)),
            testedLayerHash = getOne("pipelineHash"),
            row.names = NULL, stringsAsFactors = FALSE
        )
    )
}

.collectStepSeeds <- function(leafRes) {
    rows <- lapply(names(leafRes), function(id) {
        st <- leafRes[[id]]$steps
        if (is.null(st) || nrow(st) == 0L) {
            return(NULL)
        }
        cbind(pipeline = id, st, stringsAsFactors = FALSE)
    })
    out <- do.call(rbind, rows)
    if (is.null(out)) {
        out <- data.frame(
            pipeline = character(), depth = integer(), verb = character(),
            method = character(), seed = integer(),
            packageVersion = character(), stringsAsFactors = FALSE
        )
    }
    rownames(out) <- NULL
    out
}

## `ungated`: the pipelines are an assessment's passing set that no QC gate
## filtered (`diagnostics$qcGateApplied` FALSE).
.collectRobustnessFlags <- function(pTbl, ungated = FALSE) {
    ran <- pTbl[pTbl$status == "ok", , drop = FALSE]
    lbl <- ran$pipeline[ran$usesLabels %in% TRUE]
    inv <- ran$pipeline[ran$invalidOrder %in% TRUE]
    list(
        usesLabels = length(lbl) > 0L, invalidOrder = length(inv) > 0L,
        labelPipelines = lbl, invalidOrderPipelines = inv,
        ungated = isTRUE(ungated)
    )
}

.formatRobustnessFlagText <- function(flags) {
    parts <- character()
    if (isTRUE(flags$ungated)) {
        parts <- c(parts, paste(
            "the assessment applied no QC gate, so the pipelines are every",
            "eligible pipeline it assessed, not a quality-filtered set"
        ))
    }
    if (flags$usesLabels) {
        parts <- c(parts, sprintf(
            "pipeline(s) %s used the group labels during processing",
            .formatExamples(flags$labelPipelines)
        ))
    }
    if (flags$invalidOrder) {
        parts <- c(parts, sprintf(
            "pipeline(s) %s were forced past an invalid step order",
            .formatExamples(flags$invalidOrderPipelines)
        ))
    }
    if (length(parts) == 0L) {
        return("")
    }
    sprintf(" Flagged: %s.", paste(parts, collapse = "; "))
}

## The word for the set of pipelines: from an assessment's passing set,
## "drift-gated" when the drift check filtered it, "quality-passing" when
## another criterion did (a normalization with a measured factor), and
## "ungated" when nothing did; a list or grid given by the user is
## "user-specified".
.robustnessSetWord <- function(pipeInfo, flags) {
    if (!identical(pipeInfo$source, "assessment")) {
        "user-specified"
    } else if (isTRUE(flags$ungated)) {
        "ungated"
    } else if (identical(pipeInfo$pipelineSet$gatedBy, "drift check")) {
        "drift-gated"
    } else {
        "quality-passing"
    }
}

## "a", "a and b", "a, b and c".
.joinWithAnd <- function(words) {
    if (length(words) <= 1L) {
        return(paste(words, collapse = ""))
    }
    paste(
        paste(words[-length(words)], collapse = ", "), "and",
        words[length(words)]
    )
}

.capitalFirst <- function(txt) {
    paste0(toupper(substring(txt, 1L, 1L)), substring(txt, 2L))
}

## What the stored sentence says of an assessment's set: what filtered it,
## the stages that vary as sources of sensitivity, and how many pipelines
## the assessment excluded (`pipelineSet$excluded`). "" for a user's set.
.robustnessSetText <- function(pipeInfo) {
    set <- pipeInfo$pipelineSet
    if (is.null(set)) {
        return("")
    }
    stageWords <- c(
        batch = "the batch correction", normalization = "the normalization",
        transformation = "the transformation", imputation = "the imputation",
        scaling = "the feature scaling"
    )
    nOut <- nrow(set$excluded)
    paste0(
        if (identical(set$gatedBy, "drift check")) {
            " The set was filtered by the drift check only."
        },
        if (length(set$notGated) > 0L) {
            words <- unname(stageWords[set$notGated])
            one <- length(words) == 1L
            sprintf(
                " %s %s not gated: %s as %s of sensitivity.",
                .capitalFirst(.joinWithAnd(words)),
                if (one) "was" else "were", if (one) "it varies" else
                    "they vary", if (one) "a source" else "sources"
            )
        },
        if (nOut > 0L) {
            sprintf(
                paste(
                    " %d pipeline(s) of the assessment did not pass (listed,",
                    "with the reason, in `pipelineSet$excluded`)."
                ),
                nOut
            )
        }
    )
}

.robustnessSkipText <- function(pipeInfo) {
    nSkip <- length(pipeInfo$allEntries) - length(pipeInfo$validEntries)
    if (nSkip > 0L) {
        sprintf("; %d incompatible combination(s) were not run", nSkip)
    } else {
        ""
    }
}

## The stored sentence when fewer than two distinct analyses ran: how many
## pipelines ran, how many distinct analyses they gave, and that robustness
## was not assessed (no feature is classified).
.formatNotAssessedSentence <- function(cr, pipeInfo, flags) {
    nColl <- length(cr$dedup$collapsedIds)
    paste0(
        sprintf(
            paste0(
                "%d of %d %s pipeline(s) ran%s%s. Only one distinct analysis ",
                "ran, so robustness was not assessed: a robustness call needs ",
                "at least two different analyses, and pipelines that differ ",
                "only in steps that cannot change the univariate test (such ",
                "as feature scaling or no-op imputation) give the same ",
                "analysis. No feature is classified."
            ),
            length(cr$allOkIds), cr$outcomes$nAttempted,
            .robustnessSetWord(pipeInfo, flags), .robustnessSkipText(pipeInfo),
            if (nColl > 0L) {
                sprintf(
                    "; %d duplicate univariate pipeline(s) collapsed to %d",
                    nColl, length(cr$okIds)
                )
            } else {
                ""
            }
        ),
        .robustnessSetText(pipeInfo),
        .formatRobustnessFlagText(flags)
    )
}

.collinearStageSentenceText <- function(stageCollinearity) {
    if (is.null(stageCollinearity) || !isTRUE(stageCollinearity$collinear) ||
            length(stageCollinearity$collinearStages) == 0L) {
        return("")
    }
    sprintf(
        paste(
            " Stage variance note: %s vary together (collinear), so their",
            "marginal Type-II eta^2 shares are not identifiable (NA)."
        ),
        .joinWithAnd(stageCollinearity$collinearStages)
    )
}

.lowMeasuredSentenceText <- function(featDf) {
    nZero <- sum(featDf$status == "noMeasuredGroup", na.rm = TRUE)
    nOne <- sum(featDf$status == "insufficientMeasuredSupport", na.rm = TRUE)
    nLow <- nZero + nOne
    if (nLow == 0L) {
        return("")
    }
    if (nOne == 0L) {
        return(sprintf(
            paste(
                " %d feature(s) had zero measured observations in at least",
                "one tested group and were withheld as unassessable."
            ),
            nZero
        ))
    }
    if (nZero == 0L) {
        return(sprintf(
            paste(
                " %d feature(s) had only 1 measured observation (< 2 required)",
                "in at least one tested group and were withheld as",
                "unassessable."
            ),
            nOne
        ))
    }
    sprintf(
        paste(
            " %d feature(s) had fewer than 2 measured observations in at least",
            "one tested group (%d with 0, %d with 1) and were withheld as",
            "unassessable."
        ),
        nLow, nZero, nOne
    )
}

## The agreement of the pipelines inside the stored sentence.
.sentenceAgreementText <- function(rankCorMatrix) {
    agr <- .pipelineAgreement(rankCorMatrix)$medianRankCor
    if (!is.finite(agr)) {
        return("pairwise rank correlation not defined")
    }
    sprintf("median pairwise rank correlation of their statistics = %.2f", agr)
}

## The stored summary sentence. It reports how many of the attempted
## pipelines ran, with the word of `.robustnessSetWord()` for the set.
.formatRobustnessSentence <- function(
    cr, pipeInfo, flags, minProp, alpha, stageCollinearity = NULL,
    useWeights = FALSE
) {
    if (isTRUE(cr$notAssessed)) {
        return(.formatNotAssessedSentence(cr, pipeInfo, flags))
    }
    featDf <- cr$featRes$df
    nRob <- sum(featDf$classification == "robust", na.rm = TRUE)
    nJanus <- sum(featDf$classification == "janus", na.rm = TRUE)
    isUnass <- featDf$classification == "unassessable"
    isUnass[is.na(isUnass)] <- FALSE
    refQ <- cr$mats$adjPValue[, cr$refId]
    refSig <- which(!isUnass & !is.na(refQ) & refQ < alpha)
    nRef <- length(refSig)
    nRefRob <- sum(featDf$classification[refSig] == "robust", na.rm = TRUE)
    pctRef <- if (nRef > 0L) sprintf(" (%.1f%%)", 100 * nRefRob / nRef) else ""
    wTxt <- if (isTRUE(useWeights)) "similarity-weighted shares, " else ""
    janTxt <- if (cr$isContrast) {
        sprintf(", %d Janus sign reversal(s)", nJanus)
    } else {
        ""
    }
    setTxt <- .robustnessSetWord(pipeInfo, flags)
    skipTxt <- .robustnessSkipText(pipeInfo)
    nColl <- length(cr$dedup$collapsedIds)
    collTxt <- if (nColl > 0L) {
        sprintf(
            "; %d duplicate univariate pipeline(s) collapsed to %d distinct",
            nColl, length(cr$okIds)
        )
    } else {
        ""
    }
    paste0(
        sprintf(
            paste(
                "%d of %d %s pipeline(s) ran (%s%s%s). Across these,",
                "%d feature(s) were robust (%sthreshold >= %.0f%%%s); of %d",
                "feature(s) significant under reference pipeline \"%s\", %d%s",
                "remained robust. Robust means agreement across these",
                "pipelines on the same samples, not replication in other",
                "samples."
            ),
            length(cr$allOkIds), cr$outcomes$nAttempted, setTxt,
            .sentenceAgreementText(cr$wInfo$rankCorMatrix), skipTxt, collTxt,
            nRob, wTxt, 100 * minProp,
            janTxt, nRef, cr$refId, nRefRob, pctRef
        ),
        .lowMeasuredSentenceText(featDf),
        .robustnessSetText(pipeInfo),
        .collinearStageSentenceText(stageCollinearity),
        .formatRobustnessFlagText(flags)
    )
}

.formatStageVarianceLines <- function(x) {
    if (nrow(x$stepVariance) == 0L) {
        return(character())
    }
    sv <- x$stepVariance
    topSt <- sv[sv$stage != "residualInteraction", , drop = FALSE]
    if (nrow(topSt) == 0L) {
        return(character())
    }
    sc <- x$stageCollinearity
    aliased <- if (!is.null(sc) && isTRUE(sc$collinear)) {
        topSt$stage %in% sc$collinearStages
    } else {
        rep(FALSE, nrow(topSt))
    }
    parts <- ifelse(
        is.finite(topSt$eta2Percent),
        sprintf("%s (%.1f%%)", topSt$stage, topSt$eta2Percent),
        ifelse(
            aliased,
            sprintf("%s (NA; collinear)", topSt$stage),
            sprintf("%s (NA)", topSt$stage)
        )
    )
    lines <- paste("  Stage variance (eta^2):", paste(parts, collapse = ", "))
    if (!is.null(sc) && isTRUE(sc$collinear)) {
        lines <- c(lines, sprintf(
            "  Stage collinearity: %s are aliased (marginal eta^2 is NA)",
            paste(sc$collinearStages, collapse = ", ")
        ))
    }
    lines
}

.formatPrintPipelineCount <- function(x, nFail) {
    nDist <- length(x$okPipelines)
    if (nFail <= 0L) {
        return(sprintf("%d pipelines", nDist))
    }
    nAtt <- if (is.null(x$nPipelinesAttempted)) {
        nDist + nFail
    } else {
        as.integer(x$nPipelinesAttempted)
    }
    nSucc <- if (!is.null(x$allSucceededPipelines)) {
        length(x$allSucceededPipelines)
    } else {
        nDist
    }
    if (nDist < nSucc) {
        sprintf("%d of %d pipelines (%d distinct)", nSucc, nAtt, nDist)
    } else {
        sprintf("%d of %d pipelines", nSucc, nAtt)
    }
}

.formatPcPValueLine <- function(x) {
    if (!is.null(x$notAssessed) || !identical(x$analysis, "contrast")) {
        return(character())
    }
    kAll <- length(x$okPipelines)
    uReq <- max(1L, min(kAll, as.integer(ceiling(x$minProp * kAll))))
    sprintf(
        paste(
            "  pcAdjPValue tests an effect in the same direction in at least",
            "u of K pipelines (u = %d, K = %d); a \"janus\" feature has at",
            "least one significant pipeline in the opposite direction, so",
            "filter on classification == \"robust\"."
        ),
        uReq, kAll
    )
}

## The line of `print()` on how far the pipelines agree; empty when fewer
## than two distinct pipelines ran.
.formatPipelineAgreementLine <- function(x) {
    agr <- .pipelineAgreement(x$rankCorMatrix, x$jaccardMatrix)
    if (!is.finite(agr$medianRankCor)) {
        return(character())
    }
    zeroSigAll <- !is.null(x$matrices$adjPValue) &&
        all(colSums(
            !is.na(x$matrices$adjPValue) & x$matrices$adjPValue < x$alpha
        ) == 0L)
    jacTxt <- if (is.finite(agr$medianJaccard)) {
        zeroNote <- if (isTRUE(zeroSigAll)) {
            " (0 significant in all pipelines)"
        } else {
            ""
        }
        sprintf(
            " | Jaccard of significant sets %.2f%s",
            agr$medianJaccard, zeroNote
        )
    } else {
        ""
    }
    sprintf(
        paste0(
            "  Agreement between pipelines (median over pairs): ",
            "rank correlation %.2f%s"
        ),
        agr$medianRankCor, jacTxt
    )
}

.formatVibrationLine <- function(x) {
    if (!is.null(x$notAssessed) ||
            !"vibrationRatio" %in% names(x$featureSummary)) {
        return(character())
    }
    vr <- x$featureSummary$vibrationRatio
    vr <- vr[is.finite(vr)]
    if (length(vr) == 0L) {
        return(character())
    }
    sprintf(
        "  Effect vibration / CI width (median across features): %.2f",
        stats::median(vr)
    )
}

#' @export
print.mastroRobustness <- function(x, ...) {
    clsTab <- table(factor(
        x$featureSummary$classification,
        levels = c(
            "robust", "pipelineSensitive", "janus", "nonSignificant",
            "unassessable"
        )
    ))
    nFail <- if (is.null(x$failedPipelines)) 0L else nrow(x$failedPipelines)
    pipeTxt <- .formatPrintPipelineCount(x, nFail)
    lines <- sprintf(
        "mastroRobustness: %s (%s via %s, %s)",
        x$name, x$analysis, x$method, pipeTxt
    )
    lines <- c(lines, .formatPipelineAgreementLine(x))
    if (!is.null(x$notAssessed)) {
        lines <- c(
            lines,
            paste(
                "  Robustness not assessed: one distinct analysis ran",
                "(see `$notAssessed`)."
            )
        )
    } else {
        unassTxt <- if (clsTab[["unassessable"]] > 0L) {
            sprintf(" | Unassessable: %d", clsTab[["unassessable"]])
        } else {
            ""
        }
        lines <- c(
            lines,
            sprintf(
                paste0(
                    "  Robust: %d | Pipeline-sensitive: %d | Janus: %d | ",
                    "Non-sig: %d%s"
                ),
                clsTab[["robust"]], clsTab[["pipelineSensitive"]],
                clsTab[["janus"]], clsTab[["nonSignificant"]], unassTxt
            ),
            .formatVibrationLine(x),
            .formatPcPValueLine(x)
        )
    }
    lines <- c(lines, .formatStageVarianceLines(x))
    if (nFail > 0L) {
        lines <- c(lines, sprintf(
            "  Failed pipelines: %d (see `$failedPipelines`)", nFail
        ))
    }
    nWarn <- if (is.null(x$pipelineWarnings)) 0L else nrow(x$pipelineWarnings)
    if (nWarn > 0L) {
        lines <- c(lines, sprintf(
            "  Warnings inside pipelines: %d (see `$pipelineWarnings`)",
            nWarn
        ))
    }
    lines <- c(lines, paste("  Summary:", x$sentence))
    cat(paste0(lines, "\n"), sep = "")
    invisible(x)
}

.validateRobustnessContrast <- function(analysis, contrast) {
    if (!identical(analysis, "contrast")) {
        return(invisible(NULL))
    }
    if (is.null(contrast)) {
        .mastroAbort(
            c(
                "`contrast = c(numerator, denominator)` is required when",
                "`analysis = \"contrast\"`.",
                "i" = paste(
                    "For multi-group omnibus sensitivity, set",
                    "`analysis = \"anova\"`."
                )
            ),
            class = "mastro_error_input"
        )
    }
    if (!is.character(contrast) || length(contrast) != 2L) {
        .mastroAbort(paste(
            "`contrast` in `assessRobustness()` must be",
            "`c(numerator, denominator)`."
        ))
    }
}

.validateMinProp <- function(minProp) {
    ok <- is.numeric(minProp) && length(minProp) == 1L &&
        is.finite(minProp) && minProp > 0 && minProp <= 1
    if (!ok) {
        .mastroAbort("`minProp` must be a number in (0, 1] (default 0.90).")
    }
}

.validateRobustnessArgs <- function(
    analysis, contrast, minProp, alpha, adjustMethod, name
) {
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        .mastroAbort("`name` must be a single non-empty character string.")
    }
    .validateMinProp(minProp)
    .validateStatsThresholds(adjustMethod, alpha)
    .validateRobustnessContrast(analysis, contrast)
}

.abortNoEligibleReference <- function(okIds) {
    .mastroAbort(
        c(
            paste(
                "No succeeded pipeline is eligible as an automatic",
                "robustness reference."
            ),
            "x" = .cliLiteral(sprintf(
                paste(
                    "All %d succeeded pipeline(s) (%s) fit a drift curve on",
                    "study samples without checking biological groups."
                ),
                length(okIds), .formatExamples(sort(okIds))
            )),
            "i" = paste(
                "Provide a `group` column or pass `group =` to the drift",
                "step, include an eligible pipeline (pooled QCs, \"linear\",",
                "or \"none\"), or pass `reference =` explicitly."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.resolveReferencePipelineId <- function(
    reference, suggestedId, okIds, ineligibleIds = character()
) {
    if (!is.null(reference)) {
        if (!reference %in% okIds) {
            .mastroAbort(c(
                .cliLiteral(sprintf(
                    paste(
                        "Reference pipeline \"%s\" is not among succeeded",
                        "pipelines."
                    ),
                    reference
                )),
                "i" = .cliLiteral(sprintf(
                    "Succeeded pipelines: %s.", .formatExamples(okIds)
                ))
            ))
        }
        return(reference)
    }
    if (!is.na(suggestedId) && suggestedId %in% okIds &&
            !(suggestedId %in% ineligibleIds)) {
        return(suggestedId)
    }
    eligOk <- setdiff(okIds, ineligibleIds)
    if (length(eligOk) == 0L) {
        .abortNoEligibleReference(okIds)
    }
    eligOk[1L]
}

.lowMeasuredRowMask <- function(actF, mats, origSupport, isContrast) {
    if (is.null(origSupport)) {
        return(rep(FALSE, length(actF)))
    }
    used <- if (isContrast) {
        is.finite(mats$adjPValue) & is.finite(mats$statistic)
    } else {
        is.finite(mats$adjPValue)
    }
    actF & (origSupport$minArm < 2L) & (rowSums(used) > 0L)
}

.maskRobustnessMatrices <- function(mats, dropRows) {
    if (!any(dropRows)) {
        return(mats)
    }
    out <- mats
    for (nm in c(
        "estimate", "ciLow", "ciHigh", "statistic", "pValue", "adjPValue"
    )) {
        if (!is.null(out[[nm]])) {
            out[[nm]][dropRows, ] <- NA_real_
        }
    }
    out
}

.computeRobustnessCore <- function(x, cfg, pipeInfo, treeRes) {
    outc <- .splitPipelineOutcomes(pipeInfo$validEntries, treeRes)
    .requireTwoSucceeded(outc)
    allOkIds <- outc$okIds
    isContrast <- identical(cfg$analysis, "contrast")
    unkCurveIds <- vapply(pipeInfo$allEntries, function(e) {
        if (.pipelineHasUnknownStudyCurve(x, e)) e$id else NA_character_
    }, character(1))
    unkCurveIds <- unkCurveIds[!is.na(unkCurveIds)]
    lock <- .collectRobustnessLock(
        allOkIds, treeRes$results, pipeInfo$validEntries
    )
    refId <- .resolveReferencePipelineId(
        cfg$reference, pipeInfo$suggestedId, allOkIds,
        ineligibleIds = unkCurveIds
    )
    dedup <- .deduplicateUnivariateLeaves(allOkIds, treeRes$results, refId)
    okIds <- dedup$uniIds
    matsRaw <- .collectLeafMatrices(x, okIds, treeRes$results, isContrast)
    origSupport <- .aggregateMeasuredSupport(x, okIds, treeRes$results, cfg)
    lowMeasRows <- .lowMeasuredRowMask(
        .activeFeatures(x), matsRaw, origSupport, isContrast
    )
    mats <- .maskRobustnessMatrices(matsRaw, lowMeasRows)
    scoreForCor <- if (isContrast) {
        mats$statistic
    } else {
        -log10(pmax(mats$pValue, 1e-300))
    }
    wInfo <- .computePipelineWeights(scoreForCor)
    featRes <- .buildRobustnessFeatureTable(
        x, matsRaw, wInfo$weights, refId, cfg$minProp, cfg$useWeights,
        cfg$alpha, cfg$adjustMethod, isContrast,
        nAttempted = outc$nAttempted, origSupport = origSupport
    )
    notAssessed <- length(okIds) < 2L
    if (notAssessed) {
        featRes$df <- .withoutRobustnessCall(featRes$df)
    }
    list(
        okIds = okIds, allOkIds = allOkIds, dedup = dedup, outcomes = outc,
        lock = lock, isContrast = isContrast, mats = mats,
        scoreForCor = scoreForCor, wInfo = wInfo, refId = refId,
        featRes = featRes, notAssessed = notAssessed,
        unkCurveIds = unkCurveIds
    )
}

## Do not make a robustness call from fewer than two distinct analyses. After
## duplicate univariate pipelines are collapsed, one analysis remains when
## the pipelines differ only in steps that cannot change the test (such as
## feature scaling): the classification is unavailable (NA), and no share of
## pipelines, sign agreement or partial-conjunction p-value is shown as if it
## were evidence. The effects and statistics of the one analysis stay.
.withoutRobustnessCall <- function(df) {
    for (col in c(
        "propSig", "weightedPropSig", "signConsistency", "pcPValue",
        "pcAdjPValue", "vibrationRatio"
    )) {
        if (col %in% names(df)) {
            df[[col]] <- NA_real_
        }
    }
    df$janusFlag <- NA
    df$classification <- NA_character_
    df
}

## What a program reads when robustness was not assessed (`notAssessed` of
## the stored result).
.robustnessNotAssessedRecord <- function(cr) {
    list(
        reason = "fewerThanTwoDistinctAnalyses",
        nDistinctAnalyses = length(cr$okIds)
    )
}

.robustnessRunRecord <- function(
    cr, cfg, pipeInfo, treeRes, stageCollinearity = NULL
) {
    pTbl <- .buildPipelineSummaryTable(
        pipeInfo$allEntries, treeRes, cr$mats, cr$wInfo$weights, cfg$alpha,
        repMap = cr$dedup$repMap, unkCurveIds = cr$unkCurveIds
    )
    flags <- .collectRobustnessFlags(pTbl, pipeInfo$ungated)
    list(
        pipelineTable = pTbl, flags = flags,
        pipelineSource = pipeInfo$source,
        nPipelinesDeclared = length(pipeInfo$allEntries),
        nPipelinesAttempted = cr$outcomes$nAttempted,
        allSucceededPipelines = cr$allOkIds,
        nUnivariateCollapsed = length(cr$dedup$collapsedIds),
        failedPipelines = cr$outcomes$failed,
        pipelineWarnings = .aggregatePipelineWarnings(treeRes$results),
        stepSeeds = .collectStepSeeds(treeRes$results),
        lock = cr$lock, seed = cfg$seed,
        sentence = .formatRobustnessSentence(
            cr, pipeInfo, flags, cfg$minProp, cfg$alpha,
            stageCollinearity = stageCollinearity,
            useWeights = cfg$useWeights
        )
    )
}

.assembleRobustnessObject <- function(x, cfg, pipeInfo, treeRes) {
    cr <- .computeRobustnessCore(x, cfg, pipeInfo, treeRes)
    stageDf <- .extractPipelineStageMatrix(
        pipeInfo$validEntries, cr$okIds, treeRes$results
    )
    stepVar <- .computeStageVariance(stageDf, cr$scoreForCor)
    stageCol <- .stageCollinearityRecord(stepVar)
    robIdx <- which(cr$featRes$df$classification == "robust")
    comm <- cr$featRes$commensurate
    jacMat <- .computeJaccardMatrix(
        cr$mats$adjPValue, cr$mats$statistic, cfg$alpha, cr$isContrast
    )
    agr <- .pipelineAgreement(cr$wInfo$rankCorMatrix, jacMat)
    core <- list(
        name = cfg$name, analysis = cfg$analysis, method = cfg$method,
        group = cfg$group, contrast = cfg$contrast,
        covariates = cfg$covariates, block = cfg$block,
        layer = cfg$layerName, referencePipeline = cr$refId,
        effectColumn = comm$effectColumn, effectScale = comm$effectScale,
        commensuratePipelines = comm$ids,
        nCommensuratePipelines = length(comm$ids),
        minProp = cfg$minProp, useWeights = cfg$useWeights,
        alpha = cfg$alpha, adjustMethod = cfg$adjustMethod,
        okPipelines = cr$okIds, weights = cr$wInfo$weights,
        kEffective = cr$wInfo$kEffective, stageDesign = stageDf,
        stepVariance = stepVar,
        jaccardMatrix = jacMat,
        rankCorMatrix = cr$wInfo$rankCorMatrix,
        medianRankCor = agr$medianRankCor,
        medianJaccard = agr$medianJaccard,
        leaveOneOut = .computeLeaveOneOutSummary(
            cr$mats, cr$scoreForCor,
            .activeFeatures(x) & !cr$featRes$lowMeas,
            cfg$minProp, cfg$useWeights, cfg$alpha, cr$isContrast, robIdx
        ),
        matrices = cr$mats, featureSummary = cr$featRes$df,
        multivariate = .summarizeMultivariate(
            cr$allOkIds, treeRes$results, cfg$includeMultivariate
        )
    )
    structure(
        c(
            core,
            .robustnessRunRecord(
                cr, cfg, pipeInfo, treeRes, stageCollinearity = stageCol
            ),
            if (isTRUE(cr$notAssessed)) {
                list(notAssessed = .robustnessNotAssessedRecord(cr))
            },
            if (!is.null(pipeInfo$pipelineSet)) {
                list(pipelineSet = pipeInfo$pipelineSet)
            },
            if (!is.null(stageCol)) {
                list(stageCollinearity = stageCol)
            }
        ),
        class = "mastroRobustness"
    )
}

## `notAssessed` (the reason) only when robustness was not assessed.
.robustnessFeatureMeta <- function(robObj, cfg) {
    c(
        list(
            verb = "assessRobustness", parentResult = cfg$name,
            analysis = cfg$analysis, method = cfg$method, group = cfg$group,
            contrast = cfg$contrast, effectColumn = robObj$effectColumn,
            effectScale = robObj$effectScale, minProp = cfg$minProp,
            useWeights = cfg$useWeights, alpha = cfg$alpha,
            adjustMethod = cfg$adjustMethod,
            kPipelines = length(robObj$okPipelines),
            kPipelinesAttempted = robObj$nPipelinesAttempted,
            kEffective = robObj$kEffective,
            usesLabels = robObj$flags$usesLabels,
            invalidOrder = robObj$flags$invalidOrder,
            lock = robObj$lock
        ),
        if (!is.null(robObj$notAssessed)) {
            list(notAssessed = robObj$notAssessed$reason)
        }
    )
}

.collinearStagesLogText <- function(sc) {
    if (is.null(sc) || !isTRUE(sc$collinear)) {
        return(character())
    }
    sprintf(
        paste(
            "Collinear preprocessing stages in stepVariance (%s):",
            "marginal Type-II eta^2 shares are not identifiable (NA)."
        ),
        paste(sc$collinearStages, collapse = ", ")
    )
}

.warnCollinearStages <- function(robObj) {
    sc <- robObj$stageCollinearity
    if (is.null(sc) || !isTRUE(sc$collinear)) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Collinear preprocessing stages in `stepVariance`: %s",
                    "vary together, so their marginal Type-II variance",
                    "shares are not identifiable (`NA`)."
                ),
                .formatExamples(sc$collinearStages)
            )),
            "i" = paste(
                "Vary those stages independently across pipelines (for",
                "example as a factorial grid) to separate their variance",
                "shares."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

## The number of robust features is not counted when robustness was not
## assessed (NA, not 0).
.logRobustnessStep <- function(x, robObj, cfg, pipeInfo) {
    nRob <- if (is.null(robObj$notAssessed)) {
        sum(robObj$featureSummary$classification == "robust", na.rm = TRUE)
    } else {
        NA_integer_
    }
    outc <- list(
        failed = robObj$failedPipelines,
        nAttempted = robObj$nPipelinesAttempted
    )
    .logStep(
        x = x, verb = "assessRobustness", step = "robustness",
        method = cfg$method, from = cfg$layerName, output = cfg$name,
        seed = cfg$seed,
        parameters = list(
            analysis = cfg$analysis, group = cfg$group,
            contrast = cfg$contrast, covariates = cfg$covariates,
            block = cfg$block, minProp = cfg$minProp,
            useWeights = cfg$useWeights, alpha = cfg$alpha,
            adjustMethod = cfg$adjustMethod,
            nPipelines = length(robObj$okPipelines),
            nPipelinesAttempted = robObj$nPipelinesAttempted,
            pipelineSource = robObj$pipelineSource,
            includeMultivariate = cfg$includeMultivariate
        ),
        warnings = c(
            pipeInfo$warnings, .failedPipelinesText(outc),
            .pipelineWarningsText(robObj$pipelineWarnings),
            .collinearStagesLogText(robObj$stageCollinearity)
        ),
        diagnostics = list(
            kEffective = robObj$kEffective, nRobust = nRob,
            referencePipeline = robObj$referencePipeline,
            usesLabels = robObj$flags$usesLabels,
            invalidOrder = robObj$flags$invalidOrder,
            featureHash = robObj$lock$featureHash,
            sampleHash = robObj$lock$sampleHash,
            sentence = robObj$sentence
        )
    )
}

.warnCollapsedUnivariate <- function(robObj) {
    nColl <- as.integer(robObj$nUnivariateCollapsed)
    if (is.na(nColl) || nColl < 1L) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            sprintf(
                paste(
                    "Collapsed %d duplicate univariate pipeline(s) to %d",
                    "distinct univariate analysis/analyses for consensus."
                ),
                nColl, length(robObj$okPipelines)
            ),
            "i" = paste(
                "Pipelines that differ only in scaling or no-op imputation",
                "(on complete or above-LOQ-only data) produce identical",
                "univariate tests; all succeeded pipelines remain in",
                "`multivariate` and `pipelineTable`."
            )
        ),
        class = "mastro_warning_input"
    )
}

## Stores the result, logs the step, and only then raises the warnings about
## failed pipelines and the warnings collected inside the pipelines, so that
## the provenance record is complete whatever the caller does with them.
.finalizeRobustnessOutputs <- function(x, cfg, pipeInfo, treeRes) {
    robObj <- .assembleRobustnessObject(x, cfg, pipeInfo, treeRes)
    x <- .storeFeatureResult(
        x, paste0(cfg$name, "_features"), robObj$featureSummary,
        .robustnessFeatureMeta(robObj, cfg)
    )
    x <- .storeWholeResult(
        x, cfg$name, robObj, verb = "assessRobustness", layer = cfg$layerName
    )
    .mastroInform(.cliLiteral(robObj$sentence), verbose = cfg$verbose)
    if (length(cfg$covariates) > 0L) {
        inModel <- .selectSampleMask(x, samples = cfg$samples)
        covs <- SummarizedExperiment::colData(x)[
            inModel, cfg$covariates, drop = FALSE
        ]
        .informCovariates(as.data.frame(covs, optional = TRUE), cfg$verbose)
    }
    x <- .logRobustnessStep(x, robObj, cfg, pipeInfo)
    .warnCollapsedUnivariate(robObj)
    .warnCollinearStages(robObj)
    .warnFailedPipelines(
        list(
            okIds = robObj$okPipelines, failed = robObj$failedPipelines,
            nAttempted = robObj$nPipelinesAttempted
        ),
        cfg$name
    )
    wDf <- robObj$pipelineWarnings
    isCurveUnk <- startsWith(wDf$message, .curveStudyUnknownGroupsText)
    isLogOffset <- .isLogOffsetWarning(wDf$message)
    .raisePipelineWarnings(wDf[!isCurveUnk & !isLogOffset, , drop = FALSE])
    if (any(isCurveUnk)) {
        .warnCurveStudyUnknownGroups()
    }
    .raiseLogOffsetWarnings(wDf[isLogOffset, , drop = FALSE], cfg$name)
    x
}

#' Evaluate cross-pipeline robustness and multiverse sensitivity of findings
#'
#' Reruns a declared contrast (`testContrast()`) or multi-group omnibus test
#' (`testANOVA()`) across passing preprocessing pipelines from
#' `assessPipelines()`, an explicit pipeline list, or a factorial grid on a
#' shared-prefix step tree without altering existing assay layers. It
#' quantifies per-feature discovery share (`propSig` and similarity-weighted
#' `weightedPropSig`), Janus flags, Bonferroni partial-conjunction *p*-values
#' (Benjamini & Heller 2008), scale-commensurate effect dispersion,
#' preprocessing-stage variance shares (`eta^2`), and optional PCA/PLS-DA score
#' Procrustes and VIP rank concordance.
#'
#' @details
#' Per-feature columns in `results(x, paste0(name, "_features"))`.
#' - `classification` and `status`: each feature is classed as `"robust"`
#'   (significant with the same sign in at least `minProp` of pipelines; see
#'   "What a robust call means" below),
#'   `"pipelineSensitive"` (significant in at least one pipeline but fewer than
#'   `minProp`), `"janus"` (significant with opposite signs in different
#'   pipelines), `"nonSignificant"` (significant in none), `"unassessable"`
#'   (with `status = "noMeasuredGroup"` when a compared group has zero original
#'   measured values, or `status = "insufficientMeasuredSupport"` when a
#'   compared group has only 1 original measured value in at least one
#'   contributing pipeline, because abundance robustness requires at least 2
#'   original measured values per group in every contributing pipeline;
#'   withheld from the partial-conjunction family), `"insufficientN"`
#'   (`status = "insufficientN"`, untestable in every pipeline), or `"excluded"`
#'   (`status = "excluded"`). Original measured support counts (minimum across
#'   contributing pipelines) are recorded in `nMeasuredNumerator` and
#'   `nMeasuredDenominator` (contrasts) or `nGroupsMeasured` and
#'   `minGroupMeasured` (omnibus ANOVA).
#' - `propSig`: share of all pipelines that ran in which the feature is
#'   significant (`adjPValue < alpha`) with one sign (the larger of the "up"
#'   and "down" shares). A pipeline in which the feature could not be tested
#'   counts as not significant. `weightedPropSig` is the same share with each
#'   pipeline counted by its weight.
#' - `nPipelines`: number of distinct pipelines that ran (the consensus
#'   denominator). `nPipelinesAttempted` is the number of valid-order
#'   candidate pipelines attempted (differs from `nPipelines` when pipelines
#'   fail or collapse as univariate duplicates). `nTestable` is the number of
#'   `nPipelines` in which the feature could be tested.
#' - `janusFlag`: `TRUE` when the feature is significant (`adjPValue < alpha`)
#'   with a positive statistic in at least one pipeline and significant
#'   with a negative statistic in at least one other pipeline. This is
#'   stricter than the "Janus effect" of Patel, Burford & Ioannidis (2015).
#'   Their definition uses effect estimates pointing in opposite directions
#'   across specifications (1st and 99th percentiles with opposite signs) and
#'   does not require significance in both directions.
#' - `pcPValue`: partial-conjunction *p*-value testing an effect in at least
#'   `u = ceiling(minProp * K)` of the `K` distinct eligible pipelines
#'   (`nPipelines`). It equals `min(1, (K - u + 1) * p_(u))`, where `p_(u)` is
#'   the `u`-th smallest *p*-value. Untestable pipelines receive `p = 1` in
#'   both directions rather than shrinking `K`. For a contrast it is formed
#'   for each direction from one-sided *p*-values and combined as
#'   `2 * min(up, down)`. `pcAdjPValue` adjusts it across features with
#'   `adjustMethod`. For a contrast, `pcAdjPValue` tests an effect in the same
#'   direction in at least `u` of `K` pipelines. A feature classified as
#'   `"janus"` has at least one significant pipeline in the opposite
#'   direction, so filter on `classification == "robust"`. Because the
#'   Bonferroni multiplier `K - u + 1` grows linearly with `K` at fixed
#'   `minProp`, adding many correlated pipelines makes `pcPValue` more
#'   conservative even when the proportion of significant pipelines stays
#'   unchanged.
#' - Effect summaries (`medianEffect`, `iqrEffect`, `minEffect`, `maxEffect`,
#'   `vibrationRatio`) cover pipelines on one scale. Those pipelines are listed
#'   in `results(x, name)$commensuratePipelines`. Commensurate pipelines share
#'   the same effect column, tested layer scale, transformation, recorded
#'   log base, and log offset as the reference pipeline. If the effect of the
#'   reference is not a difference of plain logarithms (for example after a
#'   glog or cube-root transformation) but that of another pipeline is, they
#'   share those of the first such pipeline instead (`"log2FC"` before other
#'   log bases). Effects on different scales or different log offsets are never
#'   pooled: for example Hodges-Lehmann shifts (`hlShift`) of log2, log10 and
#'   glog layers, or log2 layers with distinct offsets, stay apart. For
#'   contrasts with at least two commensurate pipelines, `vibrationRatio`
#'   divides the cross-pipeline effect range (`maxEffect - minEffect`) by the
#'   median per-pipeline 95% confidence-interval width, measuring specification
#'   uncertainty directly against within-pipeline sampling uncertainty (smaller
#'   than 1 means analytical variation is narrower than a typical confidence
#'   interval).
#'
#' What a robust call means. A `"robust"` call states that the pipelines
#' that ran agree on a feature. Every pipeline is run on the same samples, so
#' the call is a sensitivity analysis of the processing choices (Steegen et
#' al. 2016): it shows whether a finding depends on one of them. It does not
#' measure sampling variation and is therefore no statement that the finding
#' would be seen again in other samples, or on how likely it is to be true.
#' A feature whose adjusted *p*-values lie close to `alpha` can change class
#' between `"robust"` and `"pipelineSensitive"` although the pipelines rank
#' it alike.
#'
#' Run-level outputs recorded in `results(x, name)`.
#' - `rankCorMatrix`, `jaccardMatrix`, `medianRankCor`, and `medianJaccard`:
#'   how far the pipelines that ran agree, pair by pair. `rankCorMatrix` holds
#'   the Spearman rank correlation of their per-feature statistics (`NA` when
#'   a pair's correlation is undefined), `jaccardMatrix` holds the Jaccard
#'   index of their significant sets (features with their direction for a
#'   contrast; `1.0` when both sets are empty), and `medianRankCor` /
#'   `medianJaccard` store their off-diagonal medians. `print()` displays both
#'   medians (noting when every pipeline had zero discoveries), and the stored
#'   sentence reports the median rank correlation. The two can differ:
#'   pipelines that rank the features alike can still return different lists,
#'   because features near `alpha` fall on either side of it.
#' - `pipelineTable`: one row per pipeline with `status` and `reason`.
#'   Inherited provenance flags appear in `usesLabels` and `invalidOrder`. Every
#'   pipeline is label-using when a filter chose the object's features with
#'   group labels (for example `filterFeatures(group = )`).
#' - `failedPipelines` and `pipelineWarnings`: failed pipelines and each
#'   distinct warning raised inside the pipelines' steps or their tests, as
#'   it was raised, with the pipelines it came from.
#' - `flags`, `stepSeeds`, and `lock`: run flags, per-step seeds, and the hash
#'   lock. Step depth `d` runs with `seed + d`, and `lock` stores each
#'   pipeline's hash plus the shared hash of tested features and samples.
#'
#' Pipelines that fail are reported in a warning and are not part of the
#' shares; the stored sentence states how many of the attempted pipelines ran.
#' Marginal Type-II `eta2Percent` shares in `stepVariance` are exact orthogonal
#' decompositions on balanced factorial grids; on unbalanced custom pipeline
#' sets the stage shares and `residualInteraction` need not sum to 100%.
#' When custom pipelines vary two or more stages in lockstep (rank-deficient
#' stage design), non-identifiable marginal Type-II shares in `stepVariance`
#' are reported as `NA`, including `residualInteraction` when residual
#' degrees of freedom are zero. Then `stageCollinearity` records
#' `collinear = TRUE` and `collinearStages`. A warning plus notes in
#' `print()`, `$sentence`, and `plotStageVariance()` report the aliasing.
#'
#' When given an `assessPipelines()` result, its passing set is filtered by the
#' drift check only: the batch correction and the transformation, like the
#' normalization without a measured factor and the imputation, are not gated and
#' vary as sources of sensitivity. The sentence calls the pipelines
#' "drift-gated" when the drift check filtered them, "quality-passing" when
#' another criterion did (normalization with a measured factor), and "ungated"
#' when the assessment applied no gate. For an ungated set, the upstream
#' assessment's `diagnostics$qcGateApplied` is `FALSE`, every eligible pipeline
#' passes, and `flags$ungated` is `TRUE`; the sentence names the ungated stages
#' and how many pipelines were excluded or failed. The `pipelineSet` entry of
#' `results(x, name)` records what gated the set (`gatedBy`: `"drift check"`,
#' `"assessment criteria"`, or `"none"`), the stages not gated (`notGated`),
#' and pipelines excluded by the assessment with their reasons (`excluded`). A
#' list or grid given to `assessRobustness()` itself is "user-specified" and
#' has no `pipelineSet`.
#'
#' When fewer than two distinct analyses remain, robustness is not assessed.
#' Two pipelines represent the same
#' univariate analysis and are collapsed to one when what reaches the
#' statistical test (the active feature matrix in tested samples, the tested
#' layer scale, and the effect definition) is identical. Examples are
#' pipelines differing only in feature scaling, or an `imputeMissing()` step
#' that changes no tested values because tested samples have zero fillable
#' gaps (complete or `"aboveLOQ"`-only study data, even if QC, blank, or
#' dilution samples have gaps). If a downstream step reads filled non-study
#' cells and alters the tested values, the pipelines stay distinct. When fewer
#' than two distinct analyses remain, no robustness call is made and
#' `classification`, `propSig`, `weightedPropSig`, `signConsistency`,
#' `janusFlag`, `pcPValue`, and `pcAdjPValue` are `NA` for every feature
#' (neither robust nor pipeline-sensitive). The sentence states that one
#' distinct analysis ran and
#' robustness was not assessed, and `results(x, name)$notAssessed` records
#' `"fewerThanTwoDistinctAnalyses"` with the count of distinct analyses.
#' The robustness plots refuse such a result. With two or more distinct
#' analyses, full consensus statistics are reported.
#'
#' @inheritParams mastroParams
#' @param from Character string naming the input layer to read, or `NULL` (the
#'     default) to use the newest unscaled layer.
#' @param group Character string naming the study grouping column in
#'     `colData(x)` (`"group"` by default).
#' @param contrast Length-2 character vector `c(numerator, denominator)` for a
#'     declared two-group comparison (required when `analysis = "contrast"`).
#' @param analysis Downstream statistical family: `"contrast"` (default when
#'     `contrast` is supplied) or `"anova"` (multi-group omnibus test).
#' @param method Inferential engine: `"limma"` (default) or `"welch"`. For
#'     rank-based tests, use `"wilcoxon"` (for `"contrast"`) or `"kruskal"`
#'     (for `"anova"`).
#' @param covariates Optional character vector of covariate columns in
#'     `colData(x)` adjusted jointly when `method = "limma"`. Include `"batch"`
#'     when the samples come from several batches. Numbers, dates and text enter
#'     the model as described in `?testContrast`.
#' @param block Optional subject/blocking column in `colData(x)`.
#' @param pipelines Optional list of `>= 2` `mastroPipeline` objects. When
#'     `NULL` and no stage candidate vectors are given, reads
#'     `results(x, assessment)$passingPipelines`.
#' @param drift,batch,normalization,transformation,imputation,scaling Optional
#'     candidate method vectors expanding a factorial pipeline grid on the fly.
#' @param assessment Character string naming a stored `assessPipelines()` result
#'     in `results(x)` (`"assessPipelines"` by default).
#' @param reference Optional pipeline ID used as the single-pipeline reference
#'     in summary reporting (`NULL` uses `suggested()` when eligible, else the
#'     first eligible succeeded pipeline). When `reference` is `NULL` and every
#'     succeeded pipeline is ineligible as a reference, `assessRobustness()`
#'     stops with an explanation.
#' @param minProp Numeric minimum consensus proportion in `(0, 1]` required for
#'     `"robust"` classification (`0.90` by default).
#' @param useWeights Logical scalar (`FALSE` by default). When `FALSE`,
#'     `"robust"` classification uses equal-weighted `propSig` across
#'     semantically distinct univariate pipelines (after collapsing duplicates).
#'     When `TRUE`, it classifies on `weightedPropSig`. Similarity weights and
#'     the bounded effective pipeline count `kEffective` are always computed as
#'     descriptive diagnostics, not an inferential effective sample size. The
#'     weights are `rawW = 1 / rowSums(S)` normalized to
#'     `w = rawW / sum(rawW)`, where `S = pmax(R, 0)` has unit diagonal over
#'     the Spearman rank correlation matrix `R` of per-pipeline statistics.
#'     `kEffective = sum(1 / rowSums(S))` lies in `[1, K]`: it equals 1 for
#'     identical clones and `G` for `G` uncorrelated clone blocks. It equals
#'     `K` when all off-diagonal sample correlations are <= 0 (the
#'     large-feature limit for independent pipelines, whereas positive
#'     finite-sample correlation noise yields values below `K`). With `K`
#'     pipelines of mean pairwise similarity `s` it is about
#'     `K / (1 + (K - 1) * s)`, which stays close to 1 whenever the pipelines
#'     rank the features alike (1.04 for 48 pipelines at a similarity of
#'     0.96). It is
#'     stored with the weights and is not a summary of how much the pipelines
#'     differ; read `rankCorMatrix` and `jaccardMatrix` for that. Because
#'     inverse-similarity weights down-weight clusters of concordant pipelines,
#'     a single aberrant or poorly calibrated pipeline that disagrees with the
#'     rest receives the largest weight; keep `useWeights = FALSE` as the
#'     primary summary and inspect `weights` and `rankCorMatrix` whenever
#'     enabling `useWeights = TRUE`.
#' @param trend,robust Logical scalars forwarded to `limma::eBayes()` (`TRUE` by
#'     default).
#' @param adjustMethod Multiple-testing procedure (`"BH"` by default).
#' @param alpha Numeric FDR cutoff (`0.05` by default).
#' @param includeMultivariate Optional multivariate stability check across
#'     pipelines: `"none"` (default), `"pca"`, `"plsda"`, or `"both"`. The
#'     PLS-DA fit of a pipeline uses that pipeline's own `scaleFeatures`
#'     method, learned inside the model code on the unscaled layer. A pipeline
#'     without a scaling step uses the default of `fitPLSDA()`, and a scaling
#'     method that `fitPLSDA()` does not offer is not replaced (that pipeline's
#'     PLS-DA fit is skipped). The scaling used is listed in
#'     `results(x, name)$multivariate$plsdaScaling`.
#' @param name Character string naming the whole-dataset `mastroRobustness`
#'     result in `results(x)` (`"robustness"` by default; per-feature table is
#'     stored under `paste0(name, "_features")`).
#' @param seed Optional integer local RNG seed. The step at depth `d` of a
#'     pipeline runs with `seed + d`; the seeds used are stored in
#'     `results(x, name)$stepSeeds`.
#'
#' @return The updated `MastroExperiment` with a `mastroRobustness` object in
#'     `results(x, name)` and one provenance entry. Per-feature summaries are
#'     stored as a row-aligned `DataFrame` in
#'     `results(x, paste0(name, "_features"))`.
#'
#' @section What it needs:
#' - A `MastroExperiment` or `SummarizedExperiment` with active study groups
#'   and at least 2 valid candidate `mastroPipeline` specifications. Supply
#'   them via a stored `assessPipelines()` result, `pipelines`, or stage
#'   candidate vectors.
#'
#' @references
#' Steegen S, Tuerlinckx F, Gelman A, Vanpaemel W (2016) Increasing transparency
#' through a multiverse analysis. *Perspect Psychol Sci* 11(5):702-712.
#' \doi{10.1177/1745691616658637}
#'
#' Simonsohn U, Simmons JP, Nelson LD (2020) Specification curve analysis.
#' *Nat Hum Behav* 4(11):1208-1214. \doi{10.1038/s41562-020-0912-z}
#'
#' Patel CJ, Burford B, Ioannidis JPA (2015) Assessment of vibration of effects
#' due to model specification can demonstrate the instability of observational
#' associations. *J Clin Epidemiol* 68(9):1046-1058.
#' \doi{10.1016/j.jclinepi.2015.05.029}
#'
#' Benjamini Y, Heller R (2008) Screening for partial conjunction hypotheses.
#' *Biometrics* 64(4):1215-1222. \doi{10.1111/j.1541-0420.2007.00984.x}
#'
#' @family robustness
#' @seealso `plotSpecCurve()`, `plotRobustnessVolcano()`,
#'     `plotRobustnessHeatmap()`, `plotPipelineOverlap()`,
#'     `plotStageVariance()`, `assessPipelines()`, `testContrast()`,
#'     `testANOVA()`, `results()`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- assessRobustness(
#'     ex,
#'     group = "group",
#'     contrast = c("treated", "control"),
#'     covariates = "batch",
#'     normalization = c("pqn", "mdfc"),
#'     transformation = c("log", "glog"),
#'     verbose = FALSE
#' )
#' results(ex, "robustness")
assessRobustness <- function(
    x, group = "group", contrast = NULL,
    analysis = if (!is.null(contrast)) "contrast" else "anova",
    method = "limma", covariates = NULL, block = NULL,
    pipelines = NULL, drift = NULL, batch = NULL, normalization = NULL,
    transformation = NULL, imputation = NULL, scaling = NULL,
    assessment = "assessPipelines", reference = NULL, from = NULL,
    samples = "study", minProp = 0.90, useWeights = FALSE,
    trend = TRUE, robust = TRUE, adjustMethod = "BH", alpha = 0.05,
    includeMultivariate = c("none", "pca", "plsda", "both"),
    name = "robustness", seed = NULL, verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    analysis <- match.arg(analysis, c("contrast", "anova"))
    includeMultivariate <- match.arg(includeMultivariate)
    .validateRobustnessArgs(
        analysis, contrast, minProp, alpha, adjustMethod, name
    )
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    layerRow <- .pickTargetLayerRow(x, tbl, from = from, stepBackScaled = TRUE)
    .checkProcessedCoverage(x, layerRow$name)
    pipeInfo <- .resolveRobustnessPipelines(
        x, layerRow, pipelines, drift, batch, normalization,
        transformation, imputation, scaling, assessment
    )
    cfg <- list(
        analysis = analysis, group = group, contrast = contrast,
        method = method, covariates = covariates, block = block,
        samples = samples, trend = trend, robust = robust,
        adjustMethod = adjustMethod, alpha = alpha,
        includeMultivariate = includeMultivariate, name = name,
        layerName = layerRow$name, minProp = minProp,
        useWeights = useWeights, reference = reference, seed = seed,
        verbose = verbose,
        nProvStart = length(S4Vectors::metadata(x)$mastroRecord$provenance)
    )
    leafCb <- .makeRobustnessLeafCallback(cfg)
    treeRes <- .withLocalSeed(
        seed,
        .executePrefixTree(
            x, layerRow$name, pipeInfo$validEntries, 1L, leafCb, seed
        )
    )
    ids <- colnames(x)[.selectSampleMask(x, samples = samples)]
    grp <- as.character(SummarizedExperiment::colData(x)[ids, group])
    compared <- if (is.null(contrast)) ids else ids[grp %in% unlist(contrast)]
    .informBatchLeftOut(
        x, ids, grp, compared, group, covariates, block, method, verbose
    )
    .finalizeRobustnessOutputs(x, cfg, pipeInfo, treeRes)
}
