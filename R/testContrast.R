#' @include pipeline.R
#' @include results.R
NULL

## Declared-contrast univariate inference engine (`limma`, Welch t, Wilcoxon
## with Hodges-Lehmann shift), covariate/batch adjustment, subject blocking,
## scale-aware effect sizes, and upstream pipeline locking.

## Confidence level requested for every contrast interval. Exact Wilcoxon
## intervals cannot always achieve it; the level each feature actually achieved
## is stored in the `ciLevel` column.
.contrastConfLevel <- 0.95

.storeFeatureResult <- function(x, name, tbl, metaList = list()) {
    tbl <- S4Vectors::DataFrame(tbl, row.names = rownames(x))
    S4Vectors::metadata(tbl) <- metaList
    rd <- SummarizedExperiment::rowData(x)
    hasContainer <- "mastroResults" %in% colnames(rd) &&
        methods::is(rd$mastroResults, "DataFrame")
    mr <- if (hasContainer) {
        rd$mastroResults
    } else {
        S4Vectors::DataFrame(row.names = rownames(x))
    }
    mr[[name]] <- tbl
    rd$mastroResults <- mr
    SummarizedExperiment::rowData(x) <- rd
    x
}

.extractCompleteBatch <- function(x, sampIds) {
    if (length(sampIds) == 0L) {
        return(NULL)
    }
    idx <- match(sampIds, colnames(x))
    if (anyNA(idx)) {
        return(NULL)
    }
    vals <- SummarizedExperiment::colData(x)[["batch"]][idx]
    if (anyNA(vals) || length(unique(vals)) < 2L) {
        return(NULL)
    }
    vals
}

.isBatchDesignFullRank <- function(grpVec, bAll) {
    gFac <- factor(as.character(grpVec))
    bFac <- factor(as.character(bAll))
    if (nlevels(gFac) < 2L || nlevels(bFac) < 2L) {
        return(FALSE)
    }
    des <- stats::model.matrix(~ 0 + gFac + bFac)
    qr(des)$rank == ncol(des) && nrow(des) > ncol(des)
}

.canAdjustForBatch <- function(
    x, sampIds, comparedIds = sampIds, groupCol = NULL, grpVec = NULL
) {
    cd <- SummarizedExperiment::colData(x)
    if (!("batch" %in% colnames(cd)) || identical(groupCol, "batch")) {
        return(FALSE)
    }
    bAll <- .extractCompleteBatch(x, sampIds)
    bComp <- .extractCompleteBatch(x, comparedIds)
    if (is.null(bAll) || is.null(bComp)) {
        return(FALSE)
    }
    if (!is.null(grpVec) && length(grpVec) == length(sampIds)) {
        return(.isBatchDesignFullRank(grpVec, bAll))
    }
    TRUE
}

## Samples from several batches compared without batch in the model. A batch
## correction aligns the samples it is fitted to; a difference that stays
## between the others counts as a group difference where the groups are uneven
## over the batches. A message, not a refusal: with even groups the test stands.
.informBatchLeftOut <- function(
    x, sampIds, grpVec, comparedIds, group, covariates, block, method, verbose
) {
    stated <- identical(group, "batch") || "batch" %in% c(covariates, block)
    if (!isTRUE(verbose) || stated) {
        return(invisible(NULL))
    }
    batch <- .extractCompleteBatch(x, comparedIds)
    if (is.null(batch)) {
        return(invisible(NULL))
    }
    adjustable <- .canAdjustForBatch(
        x, sampIds, comparedIds = comparedIds, groupCol = group,
        grpVec = grpVec
    )
    separable <- .isBatchDesignFullRank(
        grpVec[match(comparedIds, sampIds)], batch
    )
    advice <- if (adjustable) {
        c("i" = paste0(
            "Add ", if (!identical(method, "limma")) {
                "{.code method = \"limma\"} and "
            }, "{.code covariates = \"batch\"} to compare the groups within ",
            "the batches."
        ))
    } else if (!separable) {
        c("!" = paste(
            "Batch and group cannot be separated in these samples: the",
            "difference between the groups can be a difference between batches."
        ))
    }
    .mastroInform(
        c(
            "i" = sprintf(
                paste(
                    "The compared samples come from %d batches, and batch is",
                    "not in the model. A difference that remains between the",
                    "batches counts as a group difference where the groups are",
                    "uneven over the batches."
                ),
                length(unique(batch))
            ),
            advice
        ),
        verbose = verbose, class = "mastro_message_batch"
    )
}

.warnLayerStickyFlags <- function(
    layerName, usesLab, invOrd, hasBatch = TRUE
) {
    warns <- character()
    if (usesLab) {
        msg <- sprintf(
            paste(
                "Layer \"%s\" used biological group labels during upstream",
                "processing (Nygaard et al. 2016); p-values may be",
                "anti-conservative."
            ),
            layerName
        )
        hint <- if (isTRUE(hasBatch)) {
            paste(
                "Prefer adjusting for batch inside `testContrast(...,",
                "covariates = \"batch\")` on a label-free layer."
            )
        } else {
            paste(
                "Re-run upstream steps without biological group labels",
                "and test on a label-free layer."
            )
        }
        .mastroWarn(
            c(.cliLiteral(msg), "i" = hint),
            class = "mastro_warning_assumption"
        )
        warns <- c(warns, msg)
    }
    if (invOrd) {
        msgOrd <- sprintf(
            "Layer \"%s\" carries `invalidOrder = TRUE`.", layerName
        )
        .mastroWarn(.cliLiteral(msgOrd), class = "mastro_warning_order")
        warns <- c(warns, msgOrd)
    }
    warns
}

## Hash of the pipeline that made `row`'s layer, which a result is locked to.
## A layer made by MastroLab steps has its pipeline rebuilt by pipelineOf(),
## through dropped layers too; if that fails the record is damaged, and the
## result is not locked to a stand-in. A root layer (imported, or declared
## with declareLayer()) has no recorded pipeline: its values came from
## processing MastroLab did not see, so the hash is NA (unknown), which
## readers never take for a pipeline hash.
.lockPipelineHash <- function(x, row) {
    if (is.na(row$parent)) {
        return(NA_character_)
    }
    tryCatch(
        pipelineOf(x, row$name)$hash,
        error = function(e) {
            .mastroAbort(
                c(
                    sprintf(
                        paste(
                            "The pipeline that made layer \"%s\" cannot be",
                            "rebuilt from the record of {.arg x}, so a result",
                            "computed on it cannot be locked to it."
                        ),
                        .cliLiteral(row$name)
                    ),
                    "i" = paste(
                        "Rebuild the layer with the processing verbs, or",
                        "declare it with {.fn declareLayer} if it was made",
                        "outside MastroLab."
                    )
                ),
                class = "mastro_error_requirement", parent = e
            )
        }
    )
}

## Features chosen with the group labels (a label-using filter) make every
## later test and model label-using, whatever layer it reads.
.warnLabelFilters <- function(filters) {
    if (length(filters) == 0L) {
        return(character())
    }
    msg <- sprintf(
        paste(
            "The features were chosen using the biological group labels",
            "(modified 80%% rule, %s); p-values may be anti-conservative."
        ),
        paste(filters, collapse = "; ")
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "i" = paste(
                "The result is flagged as label-using. Re-including the",
                "features does not undo the choice; filter without `group`",
                "to keep the feature selection label-free."
            )
        ),
        class = "mastro_warning_assumption"
    )
    msg
}

.lockInferenceContext <- function(
    x, layerName, featIds, sampIds,
    comparedIds = sampIds, groupCol = NULL, grpVec = NULL
) {
    tbl <- layers(x)
    row <- tbl[match(layerName, tbl$name), , drop = FALSE]
    pipeHash <- .lockPipelineHash(x, row)
    filters <- .labelUsingFilters(x)
    usesLab <- isTRUE(row$usesLabels) || length(filters) > 0L
    invOrd <- isTRUE(row$invalidOrder)
    hasBatch <- .canAdjustForBatch(
        x, sampIds, comparedIds = comparedIds,
        groupCol = groupCol, grpVec = grpVec
    )
    warns <- c(
        .warnLayerStickyFlags(
            layerName, isTRUE(row$usesLabels), invOrd, hasBatch = hasBatch
        ),
        .warnLabelFilters(filters)
    )
    list(
        pipelineHash = pipeHash,
        featureHash = .hashIdentifierVector(featIds),
        sampleHash = .hashIdentifierVector(sampIds),
        usesLabels = usesLab,
        invalidOrder = invOrd,
        warnings = warns
    )
}

.abortDroppedPreImputeLayer <- function(targetName, imputedLayer, verb) {
    fixKeep <- sprintf(
        "x <- pretreat(x, pipelineOf(x, \"%s\"), keepLayers = \"all\")",
        imputedLayer
    )
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "The values of layer \"%s\" were dropped from `x`.",
                targetName
            )),
            "x" = .cliLiteral(sprintf(
                paste(
                    "`%s()` with `from = NULL` steps back past imputation in",
                    "layer \"%s\" to read measured values from \"%s\"."
                ),
                verb, imputedLayer, targetName
            )),
            "i" = .cliLiteral(sprintf(
                "Rerun keeping intermediate layers: `%s`.", fixKeep
            )),
            "i" = .cliLiteral(sprintf(
                "Or test imputed values directly: `%s(..., from = \"%s\")`.",
                verb, imputedLayer
            ))
        ),
        class = "mastro_error_requirement"
    )
}

.resolveSteppedBackImpute <- function(x, res, rows, topIdx, verb) {
    imputedLayer <- rows$name[topIdx]
    k <- topIdx
    while (k < nrow(rows)) {
        isImpOrNone <- identical(rows$step[k], "imputation") ||
            identical(rows$method[k], "none")
        if (!isImpOrNone) {
            break
        }
        k <- k + 1L
    }
    targetRow <- rows[k, , drop = FALSE]
    if (isTRUE(targetRow$dropped)) {
        .abortDroppedPreImputeLayer(targetRow$name, imputedLayer, verb)
    }
    .checkProcessedCoverage(x, targetRow$name)
    res$layer <- targetRow$name
    res$scale <- targetRow$scale
    res$imputationInfo <- list(
        mode = "steppedBack",
        layer = targetRow$name,
        imputedLayer = imputedLayer
    )
    res
}

.keptAfterImputeInfo <- function(layerName, rows, realIdx, impInReal) {
    if (length(impInReal) > 0L) {
        impRowIdx <- impInReal[1L]
        imputedLayer <- rows$name[impRowIdx]
        laterIdx <- realIdx[realIdx < impRowIdx]
        preRow <- rows[impRowIdx + 1L, , drop = FALSE]
        preLayer <- if (!isTRUE(preRow$dropped)) preRow$name else NULL
    } else {
        imputedLayer <- rows$name[nrow(rows)]
        laterIdx <- realIdx
        preLayer <- NULL
    }
    list(
        mode = "keptAfterLaterStep",
        layer = layerName,
        imputedLayer = imputedLayer,
        laterSteps = unique(rev(rows$step[laterIdx])),
        preImputeLayer = preLayer
    )
}

.stepBackPastImputation <- function(x, res, verb) {
    full <- .fullLayerTable(x)
    rows <- full[
        match(.lineageNames(full, res$layer), full$name), , drop = FALSE
    ]
    realIdx <- which(rows$method != "none" & !is.na(rows$parent))
    impInReal <- realIdx[rows$step[realIdx] == "imputation"]
    rootImp <- "imputed" %in% .splitSteps(rows$steps[nrow(rows)])
    if (length(impInReal) == 0L && !rootImp) {
        res$imputationInfo <- NULL
        return(res)
    }
    lastIsImp <- length(realIdx) > 0L &&
        identical(rows$step[realIdx[1L]], "imputation")
    if (lastIsImp) {
        return(.resolveSteppedBackImpute(x, res, rows, realIdx[1L], verb))
    }
    if (length(impInReal) > 0L || (rootImp && length(realIdx) > 0L)) {
        res$imputationInfo <- .keptAfterImputeInfo(
            res$layer, rows, realIdx, impInReal
        )
        return(res)
    }
    res$imputationInfo <- list(
        mode = "rootImputed", layer = res$layer, imputedLayer = res$layer
    )
    res
}

.formatUntestedOneTable <- function(tb, isDetection = FALSE) {
    nNoP <- as.integer(sum(is.na(tb$pValue)))
    if (isTRUE(isDetection)) {
        nNotTested <- as.integer(sum(!tb$tested))
        nEmpty <- as.integer(nNoP - nNotTested)
        if (nNotTested == 0L) {
            return(sprintf(
                paste(
                    "%d feature(s) had no p-value because too few measured",
                    "values remain in a group."
                ),
                nNoP
            ))
        }
        return(sprintf(
            paste(
                "%d feature row(s) had no p-value (%d tested with no",
                "non-missing cells in a group; %d excluded for a",
                "non-detection reason)."
            ),
            nNoP, nEmpty, nNotTested
        ))
    }
    st <- as.character(tb$status)
    nExcl <- as.integer(sum(is.na(tb$pValue) & st == "excluded"))
    nInsuff <- as.integer(sum(is.na(tb$pValue) & st == "insufficientN"))
    nOther <- as.integer(nNoP - nExcl - nInsuff)
    if (nExcl == 0L && nOther == 0L) {
        return(sprintf(
            paste(
                "%d feature(s) had no p-value because too few measured values",
                "remain in a group."
            ),
            nNoP
        ))
    }
    parts <- sprintf(
        "%d active with too few measured values in a group", nInsuff
    )
    if (nOther > 0L) {
        parts <- c(parts, sprintf(
            "%d with zero variance or non-estimable design", nOther
        ))
    }
    if (nExcl > 0L) {
        parts <- c(parts, sprintf("%d excluded by earlier filtering", nExcl))
    }
    sprintf(
        "%d feature row(s) had no p-value (%s).",
        nNoP, paste(parts, collapse = "; ")
    )
}

.formatUntestedLine <- function(tables, isDetection = FALSE) {
    if (length(tables) == 1L) {
        return(.formatUntestedOneTable(tables[[1L]], isDetection = isDetection))
    }
    perPair <- vapply(names(tables), function(nm) {
        sprintf("\"%s\": %d", nm, as.integer(sum(is.na(tables[[nm]]$pValue))))
    }, character(1))
    sprintf(
        "Feature rows without a p-value per contrast: %s.",
        paste(perPair, collapse = ", ")
    )
}

.keptAfterStepHint <- function(info) {
    if (!is.null(info$preImputeLayer)) {
        return(sprintf(
            paste(
                "Pass `from = \"%s\"` to name this layer explicitly, or rerun",
                "the steps after imputation from \"%s\"."
            ),
            info$layer, info$preImputeLayer
        ))
    }
    sprintf("Pass `from = \"%s\"` to name this layer explicitly.", info$layer)
}

.inferenceImputationLines <- function(
    info, verb, untested, isDetection = FALSE
) {
    if (identical(info$mode, "steppedBack")) {
        hint <- if (isTRUE(isDetection)) {
            paste(
                "The two-part test reads measured values and the detection",
                "pattern by design, so cells filled by imputation are never",
                "used."
            )
        } else {
            sprintf(
                "To test the imputed values instead, pass `from = \"%s\"`.",
                info$imputedLayer
            )
        }
        return(c(
            .cliLiteral(sprintf(
                paste(
                    "`%s()` read measured values from layer \"%s\"; cells",
                    "filled by imputation in layer \"%s\" were not used."
                ),
                verb, info$layer, info$imputedLayer
            )),
            "i" = .cliLiteral(untested),
            "i" = .cliLiteral(hint)
        ))
    }
    if (identical(info$mode, "keptAfterLaterStep")) {
        stepTxt <- paste(info$laterSteps, collapse = ", ")
        return(c(
            .cliLiteral(sprintf(
                paste(
                    "`%s()` read layer \"%s\" (which includes values filled",
                    "by imputation in layer \"%s\") because %s followed",
                    "imputation; stepping back would lose that step."
                ),
                verb, info$layer, info$imputedLayer, stepTxt
            )),
            "i" = .cliLiteral(untested),
            "i" = .cliLiteral(.keptAfterStepHint(info))
        ))
    }
    c(
        .cliLiteral(sprintf(
            paste(
                "`%s()` read layer \"%s\", which was imported or declared as",
                "already imputed and has no unimputed parent layer."
            ),
            verb, info$layer
        )),
        "i" = .cliLiteral(untested),
        "i" = .cliLiteral(sprintf(
            "Pass `from = \"%s\"` to name this layer explicitly.", info$layer
        ))
    )
}

.informInferenceImputation <- function(
    resLayer, verb, tables, verbose, isDetection = FALSE
) {
    info <- resLayer$imputationInfo
    if (is.null(info)) {
        return(invisible(NULL))
    }
    if (identical(info$mode, "keptAfterLaterStep") && !isTRUE(isDetection)) {
        stepTxt <- paste(info$laterSteps, collapse = ", ")
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "`%s()` evaluated layer \"%s\", which carries",
                        "imputed values from \"%s\" because %s ran after",
                        "imputation."
                    ),
                    verb, info$layer, info$imputedLayer, stepTxt
                )),
                "!" = paste(
                    "Default step-back to measured values did not apply",
                    "because stepping back would lose the later step."
                ),
                "i" = .cliLiteral(.keptAfterStepHint(info))
            ),
            class = "mastro_warning_assumption"
        )
    }
    if (!isTRUE(verbose)) {
        return(invisible(NULL))
    }
    untested <- .formatUntestedLine(tables, isDetection = isDetection)
    lines <- .inferenceImputationLines(
        info, verb, untested, isDetection = isDetection
    )
    .mastroInform(lines, verbose = verbose, class = "mastro_message_layer")
}

## Layer for univariate inference. `from = NULL` steps back past feature
## scaling and, when imputation was the last non-scaling step, steps back
## once more to the layer imputation read; an explicitly scaled layer is
## refused because a mean difference of scaled values is in SD units
## (log2FC / SD after autoscaling), not the fold change the column reports.
.resolveInferenceLayer <- function(x, from, verb) {
    res <- .resolveLayer(x, from = from, stepBackScaled = is.null(from))
    tbl <- layers(x)
    row <- tbl[match(res$layer, tbl$name), , drop = FALSE]
    if ("scaled" %in% .splitSteps(row$steps)) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Layer \"%s\" has been scaled across samples.", res$layer
                )),
                "x" = paste(
                    "A group difference of scaled values is in feature-SD",
                    "units, not a fold change, so effect sizes and their",
                    "thresholds would be mislabeled."
                ),
                "i" = .cliLiteral(sprintf(
                    paste(
                        "Omit `from` so `%s()` steps back to the unscaled",
                        "layer, or name the unscaled layer (see `layers(x)`)."
                    ),
                    verb
                ))
            ),
            class = "mastro_error_order"
        )
    }
    if (!is.null(from)) {
        res$imputationInfo <- NULL
        return(res)
    }
    .stepBackPastImputation(x, res, verb)
}

## Effects are named by estimand and scale. The scale and the base
## of a log scale are the layer's own (`layers(x)$logBase`: reported by the
## transformation, recorded at import or by declareLayer(), inherited by
## the layers made from it); the transformation that set the scale (nearest
## one in the lineage) supplies the estimand.
.detectEffectScaleInfo <- function(x, layerName, layerScale, method) {
    if (identical(method, "wilcoxon")) {
        return(list(
            col = "hlShift",
            label = sprintf("Hodges-Lehmann shift (%s scale)", layerScale),
            warnings = character()
        ))
    }
    tbl <- layers(x)
    txMethod <- .scaleSettingMethod(tbl, layerName)
    txBase <- as.numeric(tbl$logBase[match(layerName, tbl$name)])
    .mapScaleToEffectCol(layerName, layerScale, txMethod, txBase, method)
}

## A log-scale effect is a fold change only for a plain logarithm (made by
## `transformValues("log")`, or imported or declared on a log scale) whose
## base is recorded: `log2FC` for base 2, the base carried in the name
## otherwise (`log10FC`, `lnFC`, `log5FC`). An unrecorded base gives
## `logDiff`; glog, VSN, CLR and ALR values (base 2 recorded, but not a
## logarithm of the measurement) are named by their transformation.
.mapLogEffectCol <- function(txMethod, txBase) {
    direct <- list(
        clr = list(col = "logRatioDiff", label = "log-ratio difference"),
        alr = list(col = "logRatioDiff", label = "log-ratio difference"),
        glog = list(col = "glogDiff", label = "glog difference"),
        vsn = list(col = "vsnDiff", label = "VSN difference")
    )
    if (!is.na(txMethod) && txMethod %in% names(direct)) {
        return(direct[[txMethod]])
    }
    plainLog <- is.na(txMethod) || identical(txMethod, "log")
    if (!plainLog || length(txBase) != 1L || !is.finite(txBase)) {
        return(list(
            col = "logDiff",
            label = "log-scale difference (base not recorded)"
        ))
    }
    if (abs(txBase - exp(1)) < 1e-6) {
        return(list(col = "lnFC", label = "natural-log fold change"))
    }
    baseTxt <- format(txBase, digits = 6L)
    list(
        col = sprintf("log%sFC", baseTxt),
        label = sprintf("log%s fold change", baseTxt)
    )
}

.warnLimmaOnLinear <- function(layerName, method) {
    if (!identical(method, "limma")) {
        return(character())
    }
    msg <- sprintf(
        paste(
            "Running `limma` on linear-scale layer \"%s\"; empirical",
            "Bayes moderation assumes approximate log-scale symmetry."
        ),
        layerName
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "i" = "Run `transformValues(x, \"log\")` before testing."
        ),
        class = "mastro_warning_assumption"
    )
    msg
}

.mapScaleToEffectCol <- function(
    layerName, layerScale, txMethod, txBase, method
) {
    if (identical(layerScale, "linear")) {
        return(list(
            col = "diffLinear", label = "Linear mean difference",
            warnings = .warnLimmaOnLinear(layerName, method)
        ))
    }
    if (identical(layerScale, "log")) {
        res <- .mapLogEffectCol(txMethod, txBase)
        res$warnings <- character()
        return(res)
    }
    if (identical(layerScale, "logRatio")) {
        return(list(
            col = "logRatioDiff", label = "log-ratio difference",
            warnings = character()
        ))
    }
    list(
        col = "diffTransformed",
        label = sprintf(
            "%s difference", if (is.na(txMethod)) layerScale else txMethod
        ),
        warnings = character()
    )
}

.abortMissingLevel <- function(lvl, grpLevels, groupCol) {
    ciHit <- grpLevels[tolower(grpLevels) == tolower(lvl)]
    hint <- if (length(ciHit) > 0L) {
        sprintf(
            "Did you mean \"%s\"? Level matching is exact and case-sensitive.",
            ciHit[1L]
        )
    } else {
        sprintf(
            "Available levels in `%s`: %s.",
            groupCol, .formatExamples(grpLevels)
        )
    }
    .mastroAbort(c(
        .cliLiteral(sprintf(
            "Contrast level \"%s\" not found in `colData(x)$%s`.",
            lvl, groupCol
        )),
        "i" = .cliLiteral(hint)
    ))
}

.parseOneContrastPair <- function(pair, defaultName, grpLevels, groupCol) {
    badPair <- !is.character(pair) ||
        length(pair) != 2L ||
        anyNA(pair) ||
        any(!nzchar(pair))
    if (badPair) {
        .mastroAbort(c(
            "`contrast` must be `c(numerator, denominator)` of length 2.",
            "i" = "Example: `contrast = c(\"Treated\", \"Control\")`."
        ))
    }
    num <- pair[1L]
    den <- pair[2L]
    if (identical(num, den)) {
        .mastroAbort(
            "Contrast `numerator` and `denominator` must be distinct groups."
        )
    }
    if (!num %in% grpLevels) {
        .abortMissingLevel(num, grpLevels, groupCol)
    }
    if (!den %in% grpLevels) {
        .abortMissingLevel(den, grpLevels, groupCol)
    }
    useDef <- !is.null(defaultName) && nzchar(defaultName)
    outNm <- if (useDef) defaultName else paste0(num, "_vs_", den)
    list(num = num, den = den, outName = outNm)
}

.parseContrastList <- function(contrast, name, grpLevels, groupCol) {
    listNames <- names(contrast)
    out <- lapply(seq_along(contrast), function(i) {
        hasItemNm <- !is.null(listNames) && nzchar(listNames[i])
        nmUse <- if (hasItemNm) {
            listNames[i]
        } else if (length(contrast) == 1L) {
            name
        } else {
            NULL
        }
        .parseOneContrastPair(contrast[[i]], nmUse, grpLevels, groupCol)
    })
    outNames <- vapply(out, `[[`, character(1), "outName")
    if (anyDuplicated(outNames)) {
        .mastroAbort("Duplicate contrast names supplied in `contrast`.")
    }
    out
}

.parseContrastsArg <- function(contrast, name, grpLevels, groupCol) {
    if (missing(contrast) || is.null(contrast)) {
        .mastroAbort(c(
            "`contrast` is required: MastroLab never guesses reference groups.",
            "i" = .cliLiteral(sprintf(
                "Pass `contrast = c(numerator, denominator)` using `%s`: %s.",
                groupCol, .formatExamples(grpLevels)
            ))
        ))
    }
    if (is.character(contrast)) {
        return(list(.parseOneContrastPair(
            contrast, name, grpLevels, groupCol
        )))
    }
    if (is.list(contrast) && length(contrast) > 0L) {
        return(.parseContrastList(contrast, name, grpLevels, groupCol))
    }
    .mastroAbort(
        "`contrast` must be `c(num, den)` or a list of length-2 vectors."
    )
}

## A numeric covariate, a date or a time enters the model with mean 0 and
## standard deviation 1. If the mean lies far above the spread, as in a date
## given as a number, the fit loses digits or takes the covariate for a
## constant. The difference between the groups depends neither on the origin
## nor on the unit of a covariate. Values that differ by rounding error only
## become 0, so that the covariate still counts as constant.
.isNumberLike <- function(vals) {
    is.numeric(vals) || inherits(vals, c("Date", "POSIXt", "difftime"))
}

## A class whose package is not loaded, such as the labeled columns of haven,
## may refuse the conversion. Its numbers are those below the class.
.covariateNumbers <- function(vals) {
    tryCatch(as.numeric(vals), error = function(e) as.numeric(unclass(vals)))
}

.standardizedCovariate <- function(vals) {
    if (!.isNumberLike(vals)) {
        return(vals)
    }
    vals <- .covariateNumbers(vals)
    centered <- vals - mean(vals)
    spread <- stats::sd(centered)
    if (spread > 1e-12 * max(abs(vals))) centered / spread else 0 * centered
}

## Batches are labels, also when they are numbered.
.entersAsTrend <- function(vals, name) {
    .isNumberLike(vals) && !identical(name, "batch")
}

## Says how each covariate entered the model, because categories with a number,
## such as plates 1, 2, and 3, enter as one trend until they are a factor.
.informCovariates <- function(covDf, verbose) {
    if (is.null(covDf)) {
        return(invisible(NULL))
    }
    how <- vapply(seq_along(covDf), function(i) {
        if (.entersAsTrend(covDf[[i]], names(covDf)[i])) {
            "linear trend"
        } else {
            sprintf("%d categories", nlevels(factor(covDf[[i]])))
        }
    }, character(1L))
    .mastroInform(
        .cliLiteral(sprintf(
            "Covariates in the model: %s.",
            paste0("`", names(covDf), "` (", how, ")", collapse = ", ")
        )),
        verbose = verbose
    )
}

## For the message of a model that cannot be fitted: a column `batch` may hold
## another number, such as the position in the run.
.numberedBatchNote <- function(covDf) {
    vals <- covDf[["batch"]]
    if (is.null(vals) || !.isNumberLike(vals)) {
        return(NULL)
    }
    c("i" = sprintf(
        "The numbers in `batch` count as %d categories.",
        nlevels(factor(vals))
    ))
}

.checkFiniteCovariate <- function(vals, cv, sampleIds) {
    if (!.isNumberLike(vals)) {
        return(invisible(NULL))
    }
    nums <- matrix(.covariateNumbers(vals), nrow = length(sampleIds))
    isInf <- rowSums(is.infinite(nums)) > 0
    if (any(isInf)) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Covariate `%s` has infinite values in: %s.",
                cv, .formatExamples(sampleIds[isInf])
            )),
            "i" = "Correct these values or exclude the samples before testing."
        ))
    }
    invisible(NULL)
}

.checkCovariateColumns <- function(cdSub, sampleIds, covariates, groupCol) {
    if (!is.character(covariates) || any(covariates == groupCol)) {
        .mastroAbort(
            "`covariates` must be column names distinct from `group`."
        )
    }
    missCov <- setdiff(covariates, colnames(cdSub))
    if (length(missCov) > 0L) {
        .mastroAbort(
            "Covariate column(s) missing in `colData(x)`: {.val {missCov}}."
        )
    }
    for (cv in covariates) {
        vals <- cdSub[[cv]]
        if (anyNA(vals)) {
            badS <- sampleIds[is.na(vals)]
            .mastroAbort(c(
                .cliLiteral(sprintf(
                    "Covariate `%s` has missing values in: %s.",
                    cv, .formatExamples(badS)
                )),
                "i" = "Exclude or fill missing covariates before testing."
            ))
        }
        .checkFiniteCovariate(vals, cv, sampleIds)
        if (length(unique(.standardizedCovariate(vals))) < 2L) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "Covariate `%s` is constant across samples.", cv
                )),
                class = "mastro_error_assumption"
            )
        }
    }
}

.validateCovariatesAndBlock <- function(
    cdSub, sampleIds, covariates, block, method, groupCol
) {
    if (!is.null(covariates) && length(covariates) > 0L) {
        if (!identical(method, "limma")) {
            .mastroAbort(c(
                .cliLiteral(sprintf(
                    "Method \"%s\" does not adjust for covariates.",
                    method
                )),
                "i" = "Use `method = \"limma\"` to adjust for covariates."
            ))
        }
        .checkCovariateColumns(cdSub, sampleIds, covariates, groupCol)
    }
    if (!is.null(block)) {
        validBlk <- is.character(block) &&
            length(block) == 1L &&
            block %in% colnames(cdSub) &&
            !identical(block, groupCol)
        if (!validBlk) {
            .mastroAbort(
                "`block` must name one non-group column in `colData(x)`."
            )
        }
        if (anyNA(cdSub[[block]])) {
            .mastroAbort(.cliLiteral(sprintf(
                "Blocking column `%s` contains missing values.", block
            )))
        }
    }
}

.checkGroupVector <- function(grpRaw, sIds, group) {
    if (anyNA(grpRaw) || any(!nzchar(as.character(grpRaw)))) {
        badS <- sIds[is.na(grpRaw) | !nzchar(as.character(grpRaw))]
        .mastroAbort(.cliLiteral(sprintf(
            "`colData(x)$%s` has missing/empty labels in: %s.",
            group, .formatExamples(badS)
        )))
    }
    grpChr <- as.character(grpRaw)
    grpLvls <- if (is.factor(grpRaw)) {
        intersect(levels(grpRaw), unique(grpChr))
    } else {
        unique(grpChr)
    }
    if (length(grpLvls) < 2L) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "`colData(x)$%s` has fewer than 2 active groups.", group
            )),
            class = "mastro_error_requirement"
        )
    }
    list(grp = grpChr, grpLevels = grpLvls)
}

.extractInferenceSamples <- function(
    x, group, covariates, block, samples, method
) {
    cd <- SummarizedExperiment::colData(x)
    badGrp <- !is.character(group) ||
        length(group) != 1L ||
        !group %in% colnames(cd)
    if (badGrp) {
        .mastroAbort(c(
            "Grouping column {.val {group}} not found in {.code colData(x)}.",
            "i" = "Available columns: {.val {colnames(cd)}}."
        ))
    }
    mask <- .selectSampleMask(x, samples = samples)
    if (sum(mask) < 3L) {
        .mastroAbort(
            "At least 3 active samples are required for statistical testing.",
            class = "mastro_error_requirement"
        )
    }
    cdSub <- cd[mask, , drop = FALSE]
    sIds <- colnames(x)[mask]
    gInfo <- .checkGroupVector(cdSub[[group]], sIds, group)
    .validateCovariatesAndBlock(
        cdSub, sIds, covariates, block, method, group
    )
    covDf <- if (!is.null(covariates) && length(covariates) > 0L) {
        as.data.frame(cdSub[, covariates, drop = FALSE], optional = TRUE)
    } else {
        NULL
    }
    blkVec <- if (!is.null(block)) as.character(cdSub[[block]]) else NULL
    list(
        mask = mask, sampleIds = sIds, grp = gInfo$grp,
        grpLevels = gInfo$grpLevels, covDf = covDf, blockVec = blkVec
    )
}

## Says why the model cannot be fitted. The comparison of the groups exists if
## the groups add their full rank to the covariates. The fault then lies among
## the covariates: from the last one to the first, each one that the remaining
## ones cover can go, such as the day when every batch was measured on one day.
.abortRankDeficient <- function(design, covDf) {
    covNames <- names(covDf)
    term <- attr(design, "assign") - 1L
    rankOf <- function(covs) {
        qr(cbind(1, design[, term %in% covs, drop = FALSE]))$rank
    }
    covs <- needed <- seq_along(covNames)
    for (i in rev(covs)) {
        rest <- setdiff(needed, i)
        needed <- if (rankOf(rest) == rankOf(covs)) rest else needed
    }
    covered <- setdiff(covs, needed)
    hasGroups <- qr(design)$rank == sum(term == 0L) - 1L + rankOf(covs)
    msg <- if (!hasGroups) {
        c(
            "Design matrix is rank-deficient (collinear with `group`).",
            "x" = "At least one covariate is confounded with `group`.",
            .numberedBatchNote(covDf),
            "i" = "Drop the collinear covariate or check `checkData(x)`."
        )
    } else if (length(covered) > 0L) {
        named <- paste0("`", covNames[covered], "`", collapse = ", ")
        c(
            .cliLiteral(sprintf(
                "Already covered by the other covariates: %s.", named
            )),
            "i" = .cliLiteral(sprintf(
                "Leave out %s. The comparison of the groups stays the same.",
                named
            ))
        )
    } else {
        ownRank <- vapply(covs, function(i) {
            rankOf(covs) - rankOf(setdiff(covs, i))
        }, numeric(1L))
        shared <- ownRank < tabulate(term, length(covs))
        c(
            .cliLiteral(sprintf(
                "Covariates %s overlap: their effects cannot be told apart.",
                paste0("`", covNames[shared], "`", collapse = ", ")
            )),
            "i" = "Leave one of them out."
        )
    }
    .mastroAbort(msg, class = "mastro_error_assumption")
}

.buildLimmaDesign <- function(grp, grpLevels, covDf) {
    safeLvls <- paste0("grpLvl", seq_along(grpLevels))
    names(safeLvls) <- grpLevels
    grpFac <- factor(safeLvls[grp], levels = unname(safeLvls))
    df <- data.frame(grpFac = grpFac, stringsAsFactors = FALSE)
    formTxt <- "~ 0 + grpFac"
    if (!is.null(covDf) && ncol(covDf) > 0L) {
        for (i in seq_len(ncol(covDf))) {
            colVal <- covDf[[i]]
            cName <- paste0("covTerm", i)
            df[[cName]] <- if (is.factor(colVal)) {
                droplevels(colVal)
            } else if (.entersAsTrend(colVal, names(covDf)[i])) {
                .standardizedCovariate(colVal)
            } else {
                factor(colVal)
            }
            formTxt <- paste(formTxt, "+", cName)
        }
    }
    des <- stats::model.matrix(stats::as.formula(formTxt), data = df)
    nGrp <- length(grpLevels)
    colnames(des)[seq_len(nGrp)] <- unname(safeLvls)
    if (ncol(des) > nGrp) {
        colnames(des)[(nGrp + 1L):ncol(des)] <- paste0(
            "covCol", seq_len(ncol(des) - nGrp)
        )
    }
    if (qr(des)$rank < ncol(des)) {
        .abortRankDeficient(des, covDf)
    }
    if (nrow(des) <= ncol(des)) {
        .mastroAbort(
            c(
                "Zero residual degrees of freedom remain in the linear design.",
                .numberedBatchNote(covDf)
            ),
            class = "mastro_error_requirement"
        )
    }
    list(design = des, safeMap = safeLvls)
}

.limmaRowEligibility <- function(matActive, design) {
    nObs <- MatrixGenerics::rowSums2(!is.na(matActive))
    rowSds <- MatrixGenerics::rowSds(matActive, na.rm = TRUE)
    rowMeansVal <- MatrixGenerics::rowMeans2(matActive, na.rm = TRUE)
    okPrelim <- nObs >= 4L & is.finite(rowSds) &
        rowSds > 1e-12 & is.finite(rowMeansVal)
    list(okPrelim = okPrelim, rowSds = rowSds)
}

## `trend = TRUE` was asked for but cannot be honored: say so, never change
## what was asked silently.
.warnTrendSwitchedOff <- function(nEstimable) {
    msg <- sprintf(
        paste(
            "Only %d estimable feature(s): `trend = TRUE` was replaced by",
            "`trend = FALSE` in `limma::eBayes()`."
        ),
        nEstimable
    )
    .mastroWarn(
        c(
            msg,
            "x" = paste(
                "An intensity trend in the prior variance cannot be",
                "estimated from fewer than 10 features."
            ),
            "i" = "Pass `trend = FALSE` to make this choice explicit."
        ),
        class = "mastro_warning_input"
    )
    msg
}

.warnUninformativeBlock <- function() {
    msg <- paste(
        "Every active sample has a unique `block` value (1 sample per",
        "block); fitting without repeated-measures correlation."
    )
    .mastroWarn(
        c(msg, "i" = "Check `colData(x)[[block]]` for repeated units."),
        class = "mastro_warning_assumption"
    )
    msg
}

.checkBlockIdentifiability <- function(design, blockVec) {
    nUniq <- length(unique(blockVec))
    rankX <- qr(design)$rank
    rankXZ <- if (nUniq <= 1L) {
        rankX
    } else {
        zBlk <- stats::model.matrix(~ 0 + factor(blockVec))
        qr(cbind(design, zBlk))$rank
    }
    if (nUniq <= 1L || rankXZ <= rankX) {
        .mastroAbort(
            c(
                paste(
                    "Cannot fit blocked model: `block` is completely spanned",
                    "by the model design (no independent biological",
                    "replication across blocks)."
                ),
                "x" = sprintf(
                    paste(
                        "Found %d distinct block(s) across %d sample(s), with",
                        "design rank %d and combined [design, block] rank %d."
                    ),
                    nUniq, length(blockVec), rankX, rankXZ
                ),
                "i" = paste(
                    "Repeated measurements from one biological unit per group",
                    "cannot support biological inference across groups.",
                    "Check `block` for independent subjects, aggregate",
                    "technical replicates per subject, or omit `block` only",
                    "when samples are independent."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    list(
        nUniq = nUniq, rankX = rankX, rankXZ = rankXZ,
        dfBetween = as.integer(rankXZ - rankX)
    )
}

.warnNestedLowBetweenDf <- function(blockVec, grpVec, blkId) {
    if (is.null(grpVec) || blkId$dfBetween >= 5L) {
        return(character())
    }
    grpChr <- as.character(grpVec)
    blkChr <- as.character(blockVec)
    grpsPerBlk <- tapply(grpChr, blkChr, function(g) length(unique(g)))
    if (any(grpsPerBlk > 1L)) {
        return(character())
    }
    blksPerGrp <- tapply(blkChr, grpChr, function(b) length(unique(b)))
    singleGrps <- names(blksPerGrp)[blksPerGrp == 1L]
    singleNote <- if (length(singleGrps) > 0L) {
        sprintf(
            " Group(s) with only 1 nested block: %s.",
            .formatExamples(singleGrps)
        )
    } else {
        ""
    }
    msg <- sprintf(
        paste0(
            "Nested blocked design has only %d between-subject residual",
            " degree(s) of freedom (%d blocks across %d groups); p-values",
            " from `limma::duplicateCorrelation()` are anti-conservative.%s"
        ),
        blkId$dfBetween, blkId$nUniq, length(unique(grpChr)), singleNote
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "!" = paste(
                "Sample-level residual degrees of freedom overstate",
                "precision when few independent biological units are nested",
                "within groups, inflating false positives."
            ),
            "i" = paste(
                "Average technical replicates per subject into one summary",
                "per biological unit, or collect more independent subjects."
            )
        ),
        class = "mastro_warning_assumption"
    )
    msg
}

.isSingleExclusiveBlock <- function(inGrp, blkChr) {
    blksIn <- unique(blkChr[inGrp])
    length(blksIn) == 1L && !any(blkChr[!inGrp] == blksIn)
}

.singleBlockNestedTerms <- function(design, blockVec, grpVec = NULL) {
    blkChr <- as.character(blockVec)
    if (!is.null(grpVec)) {
        grpChr <- as.character(grpVec)
        grps <- unique(grpChr)
        keep <- vapply(
            grps, function(g) .isSingleExclusiveBlock(grpChr == g, blkChr),
            logical(1L)
        )
        return(grps[keep])
    }
    cols <- seq_len(ncol(design))
    keep <- vapply(cols, function(j) {
        colVals <- design[, j]
        isInd <- all(colVals %in% c(0, 1)) && !all(colVals == 1)
        isInd && .isSingleExclusiveBlock(colVals == 1, blkChr)
    }, logical(1L))
    colnames(design)[keep]
}

.warnSingleBlockNestedGroup <- function(design, blockVec, grpVec = NULL) {
    singleNested <- .singleBlockNestedTerms(design, blockVec, grpVec)
    if (length(singleNested) == 0L) {
        return(character())
    }
    label <- if (!is.null(grpVec)) "Group(s)" else "Design term(s)"
    msg <- sprintf(
        paste(
            "%s %s contain repeated observations from only 1 nested block",
            "(no within-group biological replication)."
        ),
        label, .formatExamples(singleNested)
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "i" = paste(
                "Variance for that group relies on the global within-block",
                "correlation estimated from other groups."
            )
        ),
        class = "mastro_warning_assumption"
    )
    msg
}

.resolveLimmaBlockCorrelation <- function(
    matFit, design, blockVec, grpVec = NULL
) {
    if (is.null(blockVec)) {
        return(list(
            useBlock = FALSE, corVal = NA_real_, warnings = character()
        ))
    }
    nUniq <- length(unique(blockVec))
    if (nUniq == length(blockVec)) {
        return(list(
            useBlock = FALSE, corVal = NA_real_,
            warnings = .warnUninformativeBlock()
        ))
    }
    blkId <- .checkBlockIdentifiability(design, blockVec)
    warns <- .warnNestedLowBetweenDf(blockVec, grpVec, blkId)
    if (length(warns) == 0L) {
        warns <- .warnSingleBlockNestedGroup(design, blockVec, grpVec)
    }
    dupState <- new.env(parent = emptyenv())
    dupState$warns <- character()
    corFit <- withCallingHandlers(
        limma::duplicateCorrelation(matFit, design, block = blockVec),
        warning = function(w) {
            dupState$warns <- c(dupState$warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    dupWarns <- dupState$warns
    corVal <- as.numeric(corFit$consensus.correlation)
    if (length(corVal) != 1L || !is.finite(corVal)) {
        detail <- if (length(dupWarns) > 0L) {
            c("x" = .cliLiteral(paste(
                "limma::duplicateCorrelation():",
                paste(unique(dupWarns), collapse = "; ")
            )))
        }
        .mastroAbort(
            c(
                paste(
                    "Within-block correlation could not be estimated",
                    "(`consensus.correlation` is non-finite)."
                ),
                detail,
                "x" = paste(
                    "Refusing to substitute `correlation = 0`, which would",
                    "treat repeated measures as independent observations."
                ),
                "i" = paste(
                    "Verify that `block` has sufficient independent units and",
                    "replication for `limma::duplicateCorrelation()`, use",
                    "`method = \"welch\"` with `block` for small paired",
                    "designs, or average technical replicates per subject."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    if (length(dupWarns) > 0L) {
        uWarn <- paste(unique(dupWarns), collapse = "; ")
        msg <- paste("limma::duplicateCorrelation() warning:", uWarn)
        .mastroWarn(.cliLiteral(msg), class = "mastro_warning_backend")
        warns <- c(warns, msg)
    }
    list(useBlock = TRUE, corVal = corVal, warnings = warns)
}

.whitenOneBlock <- function(sub, rho) {
    m <- nrow(sub)
    s1Den <- 1 - rho
    s2Den <- 1 + (m - 1) * rho
    if (m <= 1L || s1Den <= 1e-8 || s2Den <= 1e-8) {
        return(sub)
    }
    mu <- colMeans(sub)
    sweep(
        sweep(sub, 2L, mu, "-") / sqrt(s1Den),
        2L, mu / sqrt(s2Den), "+"
    )
}

## Closed-form compound-symmetry whitening V_b^{-1/2} per block (exact for
## limma's block GLS covariance V_b = (1 - rho) I + rho 1 1^T).
.whitenBlockMatrix <- function(mat, blockVec, rho) {
    if (is.null(blockVec) || !is.finite(rho) || abs(rho) < 1e-15) {
        return(mat)
    }
    out <- as.matrix(mat)
    for (b in unique(blockVec)) {
        idx <- which(blockVec == b)
        if (length(idx) > 1L) {
            out[idx, ] <- .whitenOneBlock(out[idx, , drop = FALSE], rho)
        }
    }
    out
}

## Exact joint contrast quadratic form theta^T Sigma_C^{-1} theta for one row
## whose whitened-design contrast loadings are the columns of `wMat`
## (`W = D_r^{-1} V_r^T C`, so Sigma_C = W^T W and theta = W^T uy). Scaling
## columns of W to unit norm avoids squaring the condition number; when all
## contrasts are estimable and full column rank, ||U_W^T uy||^2 equals the
## exact extra sum of squares / Wald numerator without inverting W^T W.
.rowContrastQForm <- function(wMat, seOut, estOut, uy) {
    nc <- ncol(wMat)
    badSe <- any(!is.finite(seOut) | seOut <= 0)
    if (!all(estOut) || nrow(wMat) < nc || badSe) {
        return(NA_real_)
    }
    wUnit <- sweep(wMat, 2L, seOut, "/")
    svW <- svd(wUnit)
    tolW <- max(dim(wUnit)) * .Machine$double.eps * svW$d[1L]
    if (svW$d[1L] <= 0 || sum(svW$d > tolW) < nc) {
        return(NA_real_)
    }
    sum(crossprod(svW$u[, seq_len(nc), drop = FALSE], uy)^2)
}

## Exact per-row OLS / block-GLS contrast estimation via whitened SVD on the
## observed design X_obs. Verifies each contrast c lies in rowspace(X_obs) so
## batch-confounded missingness never yields a spurious effect or p-value, while
## preserving estimable sibling contrasts and exact block-GLS standard errors.
.solveRowContrastsGLS <- function(yRow, design, cMat, blockVec, corVal) {
    obs <- is.finite(yRow)
    nc <- ncol(cMat)
    naRes <- list(
        coef = rep(NA_real_, nc), se = rep(NA_real_, nc),
        est = rep(FALSE, nc), sigma = NA_real_, df = 0L,
        dfShort = TRUE, qForm = NA_real_
    )
    nObs <- sum(obs)
    if (nObs < 2L) {
        return(naRes)
    }
    blkObs <- if (is.null(blockVec)) NULL else blockVec[obs]
    xw <- .whitenBlockMatrix(design[obs, , drop = FALSE], blkObs, corVal)
    yw <- as.numeric(.whitenBlockMatrix(
        matrix(yRow[obs], ncol = 1L), blkObs, corVal
    ))
    sv <- svd(xw)
    tol <- max(dim(xw)) * .Machine$double.eps * sv$d[1L]
    rk <- sum(sv$d > tol)
    df <- nObs - rk
    if (rk < 1L || df < 1L) {
        return(naRes)
    }
    uR <- sv$u[, seq_len(rk), drop = FALSE]
    vR <- sv$v[, seq_len(rk), drop = FALSE]
    dR <- sv$d[seq_len(rk)]
    uy <- as.numeric(crossprod(uR, yw))
    resid <- yw - as.numeric(uR %*% uy)
    sig <- sqrt(sum(resid^2) / df)
    coefOut <- rep(NA_real_, nc)
    seOut <- rep(NA_real_, nc)
    estOut <- rep(FALSE, nc)
    wMat <- matrix(0, nrow = rk, ncol = nc)
    for (j in seq_len(nc)) {
        cv <- cMat[, j]
        vtc <- as.numeric(crossprod(vR, cv))
        proj <- as.numeric(vR %*% vtc)
        cNorm <- max(1, sqrt(sum(cv^2)))
        if (sqrt(sum((cv - proj)^2)) <= 1e-8 * cNorm) {
            wj <- vtc / dR
            wMat[, j] <- wj
            coefOut[j] <- sum(wj * uy)
            seOut[j] <- sqrt(sum(wj^2))
            estOut[j] <- TRUE
        }
    }
    qForm <- .rowContrastQForm(wMat, seOut, estOut, uy)
    list(
        coef = coefOut, se = seOut, est = estOut,
        sigma = sig, df = as.integer(df), dfShort = FALSE, qForm = qForm
    )
}

.patchMissingLimmaRows <- function(
    subFit, matFit, design, cMat, blockVec, corVal
) {
    nF <- nrow(matFit)
    estMask <- matrix(TRUE, nrow = nF, ncol = ncol(cMat))
    dfShort <- logical(nF)
    qForm <- rep(NA_real_, nF)
    naRows <- which(MatrixGenerics::rowSums2(!is.finite(matFit)) > 0L)
    hasNA <- logical(nF)
    hasNA[naRows] <- TRUE
    for (i in naRows) {
        sol <- .solveRowContrastsGLS(
            matFit[i, ], design, cMat, blockVec, corVal
        )
        subFit$coefficients[i, ] <- sol$coef
        subFit$stdev.unscaled[i, ] <- sol$se
        subFit$sigma[i] <- sol$sigma
        subFit$df.residual[i] <- sol$df
        estMask[i, ] <- sol$est
        dfShort[i] <- sol$dfShort
        qForm[i] <- sol$qForm
    }
    list(
        subFit = subFit, estMask = estMask, dfShort = dfShort,
        qForm = qForm, hasNA = hasNA
    )
}

.limmaValidFitMask <- function(subFit, patched, nContrasts, requireAllEst) {
    estOk <- if (isTRUE(requireAllEst)) {
        (rowSums(patched$estMask) == nContrasts) &
            (!patched$hasNA | is.finite(patched$qForm))
    } else {
        rowSums(patched$estMask) > 0L
    }
    is.finite(subFit$Amean) &
        is.finite(subFit$df.residual) & subFit$df.residual >= 1 &
        is.finite(subFit$sigma) & subFit$sigma > 1e-12 &
        estOk
}

## The moderated fit. A feature without values in some group has missing
## coefficients (limma warns), which `.patchMissingLimmaRows()` handles. Not
## shown from `limma::eBayes()`: a knot of the variance trend moved off tied
## averages, and the default prior of the B statistic, which is not used.
.fitLimmaCore <- function(
    matFit, design, blockVec, cMat, trend, robust, requireAllEst = FALSE,
    grpVec = NULL
) {
    blkInfo <- .resolveLimmaBlockCorrelation(
        matFit, design, blockVec, grpVec = grpVec
    )
    warningsOut <- blkInfo$warnings
    corVal <- blkInfo$corVal
    if (blkInfo$useBlock) {
        fit1 <- .withoutWarning(limma::lmFit(
            matFit, design, block = blockVec, correlation = corVal
        ), "Partial NA coefficients")
    } else {
        fit1 <- .withoutWarning(
            limma::lmFit(matFit, design), "Partial NA coefficients"
        )
    }
    subFit <- limma::contrasts.fit(fit1, cMat)
    patched <- .patchMissingLimmaRows(
        subFit, matFit, design, cMat,
        if (blkInfo$useBlock) blockVec else NULL,
        if (blkInfo$useBlock) corVal else 0
    )
    subFit <- patched$subFit
    estMask <- patched$estMask
    validFit <- .limmaValidFitMask(subFit, patched, ncol(cMat), requireAllEst)
    if (!any(validFit)) {
        return(list(
            validMask = validFit, estMask = estMask,
            dfShort = patched$dfShort, qForm = patched$qForm,
            hasNA = patched$hasNA, eb = NULL,
            trendApplied = FALSE,
            corVal = corVal, warnings = warningsOut
        ))
    }
    useTrend <- isTRUE(trend) && sum(validFit) >= 10L
    if (isTRUE(trend) && !useTrend) {
        warningsOut <- c(warningsOut, .warnTrendSwitchedOff(sum(validFit)))
    }
    eb <- suppressWarnings(
        limma::eBayes(
            subFit[validFit, ], trend = useTrend, robust = isTRUE(robust)
        )
    )
    list(
        validMask = validFit, estMask = estMask,
        dfShort = patched$dfShort, qForm = patched$qForm,
        hasNA = patched$hasNA, eb = eb,
        trendApplied = useTrend,
        corVal = corVal, warnings = warningsOut
    )
}

.pairedSharedBlocks <- function(blkChr, numMask, denMask) {
    blkNum <- blkChr[numMask]
    blkDen <- blkChr[denMask]
    if (anyDuplicated(blkNum) > 0L || anyDuplicated(blkDen) > 0L) {
        return(NULL)
    }
    shared <- intersect(unique(blkNum), unique(blkDen))
    if (length(shared) == 0L) {
        return(NULL)
    }
    nUnshNum <- length(setdiff(unique(blkNum), shared))
    nUnshDen <- length(setdiff(unique(blkDen), shared))
    if (nUnshNum >= 2L && nUnshDen >= 2L) {
        return(NULL)
    }
    shared
}

.countCompletePairs <- function(matActive, grp, pair, blockVec) {
    if (is.null(blockVec)) {
        return(NULL)
    }
    blkChr <- as.character(blockVec)
    numMask <- grp == pair$num
    denMask <- grp == pair$den
    shared <- .pairedSharedBlocks(blkChr, numMask, denMask)
    if (is.null(shared)) {
        return(NULL)
    }
    counts <- integer(nrow(matActive))
    for (b in shared) {
        hasNum <- MatrixGenerics::rowSums2(
            !is.na(matActive[, numMask & blkChr == b, drop = FALSE])
        ) > 0L
        hasDen <- MatrixGenerics::rowSums2(
            !is.na(matActive[, denMask & blkChr == b, drop = FALSE])
        ) > 0L
        counts <- counts + as.integer(hasNum & hasDen)
    }
    counts
}

.extractLimmaPairResult <- function(
    matActive, grp, pair, prelimMask, coreRes, coefIdx, blockVec = NULL
) {
    nAct <- nrow(matActive)
    nNum <- MatrixGenerics::rowSums2(
        !is.na(matActive[, grp == pair$num, drop = FALSE])
    )
    nDen <- MatrixGenerics::rowSums2(
        !is.na(matActive[, grp == pair$den, drop = FALSE])
    )
    nPairs <- .countCompletePairs(matActive, grp, pair, blockVec)
    sdNum <- MatrixGenerics::rowSds(
        matActive[, grp == pair$num, drop = FALSE], na.rm = TRUE
    )
    sdDen <- MatrixGenerics::rowSds(
        matActive[, grp == pair$den, drop = FALSE], na.rm = TRUE
    )
    est <- rep(NA_real_, nAct)
    ciL <- rep(NA_real_, nAct)
    ciR <- rep(NA_real_, nAct)
    stat <- rep(NA_real_, nAct)
    pval <- rep(NA_real_, nAct)
    hasMinN <- (nNum >= 2L) & (nDen >= 2L) &
        (if (is.null(nPairs)) TRUE else nPairs >= 3L)
    status <- ifelse(!hasMinN, "insufficientN", "zeroVariance")

    prelimRows <- which(prelimMask)
    if (length(prelimRows) > 0L && !is.null(coreRes$estMask)) {
        hasN <- hasMinN[prelimRows]
        posVar <- (is.finite(sdNum[prelimRows]) & sdNum[prelimRows] > 1e-12) |
            (is.finite(sdDen[prelimRows]) & sdDen[prelimRows] > 1e-12)
        notEst <- hasN & posVar & !coreRes$dfShort & !coreRes$estMask[, coefIdx]
        shortDf <- hasN & posVar & coreRes$dfShort
        status[prelimRows[notEst]] <- "notEstimable"
        status[prelimRows[shortDf]] <- "insufficientN"
    }

    fitRows <- prelimRows[coreRes$validMask]
    if (length(fitRows) > 0L && !is.null(coreRes$eb)) {
        tt <- limma::topTable(
            coreRes$eb, coef = coefIdx, number = Inf,
            sort.by = "none", confint = .contrastConfLevel
        )
        pairHasN <- hasMinN[fitRows]
        pairPosVar <- (is.finite(sdNum[fitRows]) & sdNum[fitRows] > 1e-12) |
            (is.finite(sdDen[fitRows]) & sdDen[fitRows] > 1e-12)
        pairEst <- coreRes$estMask[coreRes$validMask, coefIdx]
        keep <- pairHasN & pairPosVar & pairEst & is.finite(tt$P.Value)
        useRows <- fitRows[keep]
        est[useRows] <- tt$logFC[keep]
        ciL[useRows] <- tt$CI.L[keep]
        ciR[useRows] <- tt$CI.R[keep]
        stat[useRows] <- tt$t[keep]
        pval[useRows] <- tt$P.Value[keep]
        status[useRows] <- "ok"
    }
    list(
        estimate = est, ciLow = ciL, ciHigh = ciR,
        ciLevel = ifelse(is.finite(ciL), .contrastConfLevel, NA_real_),
        statistic = stat, pValue = pval, nNumerator = as.integer(nNum),
        nDenominator = as.integer(nDen), nCompletePairs = nPairs,
        status = status, pMode = "moderated"
    )
}

.runLimmaContrasts <- function(
    matActive, sInfo, pairs, group, trend, robust
) {
    desInfo <- .buildLimmaDesign(sInfo$grp, sInfo$grpLevels, sInfo$covDf)
    cExprs <- vapply(pairs, function(p) {
        paste0(desInfo$safeMap[[p$num]], " - ", desInfo$safeMap[[p$den]])
    }, character(1))
    cMat <- limma::makeContrasts(contrasts = cExprs, levels = desInfo$design)
    colnames(cMat) <- vapply(pairs, `[[`, character(1), "outName")
    elig <- .limmaRowEligibility(matActive, desInfo$design)
    if (!any(elig$okPrelim)) {
        coreRes <- list(
            validMask = logical(), eb = NULL, trendApplied = FALSE,
            corVal = NA_real_, warnings = character()
        )
    } else {
        coreRes <- .fitLimmaCore(
            matActive[elig$okPrelim, , drop = FALSE], desInfo$design,
            sInfo$blockVec, cMat, trend, robust, grpVec = sInfo$grp
        )
    }
    rawList <- lapply(seq_along(pairs), function(i) {
        .extractLimmaPairResult(
            matActive, sInfo$grp, pairs[[i]], elig$okPrelim, coreRes, i,
            blockVec = sInfo$blockVec
        )
    })
    names(rawList) <- vapply(pairs, `[[`, character(1), "outName")
    list(
        rawList = rawList,
        diagnostics = list(
            designColumns = colnames(desInfo$design),
            consensusCorrelation = coreRes$corVal,
            trendApplied = isTRUE(coreRes$trendApplied)
        ),
        warnings = coreRes$warnings
    )
}

.resolvePairedIndices <- function(grp, blockVec, num, den) {
    idxNum <- which(grp == num)
    idxDen <- which(grp == den)
    bNum <- blockVec[idxNum]
    bDen <- blockVec[idxDen]
    if (anyDuplicated(bNum) || anyDuplicated(bDen)) {
        .mastroAbort(c(
            "Paired `welch`/`wilcoxon` requires at most 1 sample per `block`",
            "within each compared group.",
            "i" = "For repeated measures per subject, use `method = \"limma\"`."
        ))
    }
    shared <- intersect(bNum, bDen)
    dropped <- union(setdiff(bNum, shared), setdiff(bDen, shared))
    if (length(shared) < 3L) {
        .mastroAbort(
            "Fewer than 3 complete subject pairs exist for this contrast.",
            class = "mastro_error_requirement"
        )
    }
    list(
        numCols = idxNum[match(shared, bNum)],
        denCols = idxDen[match(shared, bDen)],
        droppedBlocks = dropped
    )
}

.welchOneFeature <- function(vNum, vDen, paired) {
    if (paired) {
        keep <- !is.na(vNum) & !is.na(vDen)
        d <- vNum[keep] - vDen[keep]
        nUse <- length(d)
        if (nUse < 3L) {
            return(c(rep(NA_real_, 5L), nUse, nUse, 1))
        }
        if (stats::sd(d) <= 1e-12) {
            return(c(mean(d), rep(NA_real_, 4L), nUse, nUse, 2))
        }
        res <- stats::t.test(d, mu = 0, conf.level = .contrastConfLevel)
        return(c(
            unname(res$estimate), res$conf.int[1L], res$conf.int[2L],
            unname(res$statistic), res$p.value, nUse, nUse, 0,
            attr(res$conf.int, "conf.level")
        ))
    }
    x1 <- vNum[!is.na(vNum)]
    x0 <- vDen[!is.na(vDen)]
    n1 <- length(x1)
    n0 <- length(x0)
    if (n1 < 2L || n0 < 2L) {
        return(c(rep(NA_real_, 5L), n1, n0, 1))
    }
    if (stats::sd(x1) <= 1e-12 && stats::sd(x0) <= 1e-12) {
        return(c(mean(x1) - mean(x0), rep(NA_real_, 4L), n1, n0, 2))
    }
    res <- stats::t.test(
        x1, x0, var.equal = FALSE, conf.level = .contrastConfLevel
    )
    est <- mean(x1) - mean(x0)
    c(
        est, res$conf.int[1L], res$conf.int[2L],
        unname(res$statistic), res$p.value, n1, n0, 0,
        attr(res$conf.int, "conf.level")
    )
}

## Hodges-Lehmann location-shift estimate (Hodges & Lehmann 1963,
## doi:10.1214/aoms/1177704172). Two samples: the median of all pairwise
## differences x[i] - y[j]. One sample of paired differences (`y = NULL`): the
## median of the Walsh averages (x[i] + x[j]) / 2, i <= j. Assumes the two
## distributions differ only by a shift (one sample: symmetry about the shift).
.hodgesLehmannShift <- function(x, y = NULL) {
    if (is.null(y)) {
        walsh <- outer(x, x, "+") / 2
        return(stats::median(walsh[upper.tri(walsh, diag = TRUE)]))
    }
    stats::median(outer(x, y, "-"))
}

## Wilcoxon rank-sum / signed-rank test (Wilcoxon 1945, doi:10.2307/3001968):
## p-value and interval from `stats::wilcox.test()`, estimate from
## `.hodgesLehmannShift()`. Under R >= 4.6.0, `stats::wilcox.test(exact = TRUE)`
## computes exact conditional inference in the presence of ties and (paired)
## zero differences (ranking absolute differences before dropping zeros) when
## fewer than 50 observations or pairs are present, so the two estimates agree
## on all exact calls. Whenever the asymptotic test is used (50 or more
## observations or pairs), `wilcox.test()` reports the root of its normal
## approximation instead (computed without continuity correction, which only
## its p-value and interval use): close to the estimator but not equal to it,
## and it changes by more than its sign when the groups are swapped; the
## estimator itself has neither problem.
## When the interval cannot be computed (the backend errors, e.g. two constant
## separated groups with >= 50 observations under `exact = FALSE`) the test is
## repeated without it, so one feature never aborts the run: the p-value is
## kept and `ciOk` is FALSE. R's warnings on an interval that cannot be
## computed, or not at the level asked for, are not shown: the result holds the
## achieved level and the status of the feature.
## The normal approximation of `wilcox.test()` takes the upper tail as 1 - p,
## which loses digits below about 1e-8 and gives 0 below about 1e-16. Such a
## p-value is taken from the test with the groups swapped, whose lower tail
## keeps its digits.
.wilcoxTestSafe <- function(x, y = NULL, exact, testFun = stats::wilcox.test) {
    res <- tryCatch(
        suppressWarnings(testFun(
            x, y, conf.int = TRUE, conf.level = .contrastConfLevel,
            exact = exact
        )),
        error = function(e) NULL
    )
    ciOk <- !is.null(res)
    if (!ciOk) {
        res <- testFun(x, y, exact = exact)
    }
    if (!exact && isTRUE(res$p.value < 1e-8)) {
        swapped <- if (is.null(y)) {
            testFun(-x, exact = FALSE)
        } else {
            testFun(y, x, exact = FALSE)
        }
        if (swapped$statistic < res$statistic) {
            res$p.value <- swapped$p.value
        }
    }
    list(res = res, estimate = .hodgesLehmannShift(x, y), ciOk = ciOk)
}

## Interval bounds and the confidence level actually achieved, from a
## `wilcox.test(conf.int = TRUE)` result. An exact interval exists only at the
## levels the sample sizes allow (Bauer 1972,
## doi:10.1080/01621459.1972.10481279): R reports the achieved level in
## `attr(conf.int, "conf.level")`, returns (-Inf, Inf) when no level below
## 100% exists (for example 3 v 3), and a degenerate 0% interval when the
## asymptotic one cannot be solved. Those are not intervals: bounds and level
## are then NA.
.cleanWilcoxInterval <- function(confInt) {
    bounds <- as.numeric(confInt)[seq_len(2L)]
    level <- attr(confInt, "conf.level")
    usable <- all(is.finite(bounds)) && length(level) == 1L &&
        is.finite(level) && level > 0
    if (usable) c(bounds, level) else rep(NA_real_, 3L)
}

## Result vector of one Wilcoxon feature: estimate, interval, centered
## statistic, p-value, group sizes, status code (0 ok, 3 interval not
## estimable), the exact-p flag and the achieved confidence level.
.wilcoxResultVector <- function(tst, center, n1, n0, useEx) {
    ci <- if (tst$ciOk) {
        .cleanWilcoxInterval(tst$res$conf.int)
    } else {
        rep(NA_real_, 3L)
    }
    c(
        tst$estimate, ci[1L], ci[2L], unname(tst$res$statistic) - center,
        tst$res$p.value, n1, n0, if (tst$ciOk) 0 else 3, as.numeric(useEx),
        ci[3L]
    )
}

.wilcoxPairedFeature <- function(vNum, vDen) {
    keep <- !is.na(vNum) & !is.na(vDen)
    d <- vNum[keep] - vDen[keep]
    nUse <- length(d)
    if (nUse < 3L) {
        return(c(rep(NA_real_, 5L), nUse, nUse, 1, 0))
    }
    if (all(abs(d) <= 1e-12)) {
        return(c(0, NA_real_, NA_real_, 0, NA_real_, nUse, nUse, 2, 0))
    }
    useEx <- nUse < 50L
    tst <- .wilcoxTestSafe(d, NULL, exact = useEx)
    center <- if (useEx) {
        rAll <- rank(abs(d))
        sum(rAll[d != 0]) / 2
    } else {
        nNonZero <- sum(d != 0)
        nNonZero * (nNonZero + 1) / 4
    }
    .wilcoxResultVector(tst, center, nUse, nUse, useEx)
}

.wilcoxOneFeature <- function(vNum, vDen, paired) {
    if (paired) {
        return(.wilcoxPairedFeature(vNum, vDen))
    }
    x1 <- vNum[!is.na(vNum)]
    x0 <- vDen[!is.na(vDen)]
    n1 <- length(x1)
    n0 <- length(x0)
    if (n1 < 2L || n0 < 2L) {
        return(c(rep(NA_real_, 5L), n1, n0, 1, 0))
    }
    comb <- c(x1, x0)
    if (stats::sd(comb) <= 1e-12) {
        return(c(0, NA_real_, NA_real_, 0, NA_real_, n1, n0, 2, 0))
    }
    useEx <- (n1 + n0) < 50L
    tst <- .wilcoxTestSafe(x1, x0, exact = useEx)
    .wilcoxResultVector(tst, (n1 * n0) / 2, n1, n0, useEx)
}

.warnWilcoxFloor <- function(
    nNumVec, nDenVec, paired, mTests, alpha, outName, okMask = NULL
) {
    if (mTests == 0L) {
        return(character())
    }
    idx <- if (is.null(okMask)) seq_along(nNumVec) else which(okMask)
    n1 <- nNumVec[idx]
    n0 <- nDenVec[idx]
    perFeatMin <- if (paired) {
        ifelse(n1 >= 50L, 0, 2 / (2^n1))
    } else {
        tot <- n1 + n0
        ifelse(tot >= 50L, 0, 2 / choose(tot, n1))
    }
    minP <- min(perFeatMin, na.rm = TRUE)
    if (minP > 0 && minP * mTests > alpha) {
        msg <- sprintf(
            paste(
                "Contrast \"%s\": smallest exact Wilcoxon p-value is %.4g",
                "(%d tested features), which exceeds the single-hit BH",
                "threshold %.4g at alpha = %.2f."
            ),
            outName, minP, mTests, alpha / mTests, alpha
        )
        .mastroWarn(
            c(
                .cliLiteral(msg),
                "i" = "For small group sizes, prefer `method = \"limma\"`."
            ),
            class = "mastro_warning_assumption"
        )
        return(msg)
    }
    character()
}

.resolveRowwiseCols <- function(sInfo, pair) {
    if (is.null(sInfo$blockVec)) {
        return(list(
            cNum = which(sInfo$grp == pair$num),
            cDen = which(sInfo$grp == pair$den),
            warnings = character()
        ))
    }
    pIdx <- .resolvePairedIndices(
        sInfo$grp, sInfo$blockVec, pair$num, pair$den
    )
    warns <- character()
    if (length(pIdx$droppedBlocks) > 0L) {
        wDrop <- sprintf(
            "Contrast \"%s\": dropped %d incomplete subject(s): %s.",
            pair$outName, length(pIdx$droppedBlocks),
            .formatExamples(pIdx$droppedBlocks)
        )
        .mastroWarn(.cliLiteral(wDrop), class = "mastro_warning_input")
        warns <- c(warns, wDrop)
    }
    list(cNum = pIdx$numCols, cDen = pIdx$denCols, warnings = warns)
}

## One feature of a row-wise contrast as a fixed-length vector: estimate,
## ciLow, ciHigh, statistic, pValue, nNumerator, nDenominator, status code,
## exact-p flag, ciLevel. Workers that return early (no test possible) return
## the leading elements only; the rest (no exact p, no interval level) is NA/0.
.rowwiseFeatureVector <- function(vNum, vDen, method, paired) {
    if (identical(method, "welch")) {
        v <- .welchOneFeature(vNum, vDen, paired)
        level <- if (length(v) >= 9L) v[9L] else NA_real_
        return(c(v[seq_len(8L)], 0, level))
    }
    v <- .wilcoxOneFeature(vNum, vDen, paired)
    c(v, rep(NA_real_, 10L - length(v)))
}

.runOneRowwisePair <- function(matActive, sInfo, pair, method, alpha) {
    paired <- !is.null(sInfo$blockVec)
    colInfo <- .resolveRowwiseCols(sInfo, pair)
    warns <- colInfo$warnings
    resMat <- vapply(seq_len(nrow(matActive)), function(r) {
        .rowwiseFeatureVector(
            matActive[r, colInfo$cNum], matActive[r, colInfo$cDen],
            method, paired
        )
    }, numeric(10))
    stVec <- c("ok", "insufficientN", "zeroVariance", "ciNotEstimable")[
        as.integer(resMat[8L, ]) + 1L
    ]
    pOk <- stVec %in% c("ok", "ciNotEstimable") & is.finite(resMat[5L, ])
    mTests <- sum(pOk)
    pMode <- .resolveRowwisePMode(method, resMat[9L, pOk])
    if (identical(method, "wilcoxon")) {
        warns <- c(warns, .warnWilcoxFloor(
            resMat[6L, ], resMat[7L, ], paired, mTests, alpha, pair$outName,
            okMask = pOk
        ))
    }
    list(
        raw = list(
            estimate = resMat[1L, ], ciLow = resMat[2L, ],
            ciHigh = resMat[3L, ], ciLevel = resMat[10L, ],
            statistic = resMat[4L, ],
            pValue = resMat[5L, ], nNumerator = as.integer(resMat[6L, ]),
            nDenominator = as.integer(resMat[7L, ]),
            nCompletePairs = if (paired) as.integer(resMat[6L, ]) else NULL,
            status = stVec,
            pMode = pMode
        ),
        warnings = warns
    )
}

.resolveRowwisePMode <- function(method, exFlags) {
    if (identical(method, "welch")) {
        return("welchSatterthwaite")
    }
    if (length(exFlags) == 0L || !any(exFlags == 1)) {
        return("asymptotic")
    }
    if (all(exFlags == 1)) "exact" else "mixed"
}

.runRowwiseContrasts <- function(matActive, sInfo, pairs, method, alpha) {
    rawList <- vector("list", length(pairs))
    names(rawList) <- vapply(pairs, `[[`, character(1), "outName")
    warningsOut <- character()
    for (i in seq_along(pairs)) {
        one <- .runOneRowwisePair(matActive, sInfo, pairs[[i]], method, alpha)
        rawList[[i]] <- one$raw
        warningsOut <- c(warningsOut, one$warnings)
    }
    diag <- list(paired = !is.null(sInfo$blockVec))
    if (identical(method, "wilcoxon")) {
        diag$pMode <- stats::setNames(
            vapply(rawList, `[[`, character(1), "pMode"), names(rawList)
        )
    }
    list(
        rawList = rawList,
        diagnostics = diag,
        warnings = warningsOut
    )
}

.adjustContrastPValues <- function(rawList, adjustMethod, adjustScope) {
    testedIdx <- function(r) {
        which(r$status %in% c("ok", "ciNotEstimable") & is.finite(r$pValue))
    }
    if (identical(adjustScope, "global") && length(rawList) > 1L) {
        allP <- unlist(lapply(rawList, function(r) r$pValue[testedIdx(r)]))
        adjAll <- stats::p.adjust(allP, method = adjustMethod)
        pos <- 0L
        for (i in seq_along(rawList)) {
            okIdx <- testedIdx(rawList[[i]])
            k <- length(okIdx)
            adjVec <- rep(NA_real_, length(rawList[[i]]$pValue))
            if (k > 0L) {
                adjVec[okIdx] <- adjAll[pos + seq_len(k)]
                pos <- pos + k
            }
            rawList[[i]]$adjPValue <- adjVec
            rawList[[i]]$mTests <- length(allP)
        }
        return(rawList)
    }
    for (i in seq_along(rawList)) {
        okIdx <- testedIdx(rawList[[i]])
        adjVec <- rep(NA_real_, length(rawList[[i]]$pValue))
        if (length(okIdx) > 0L) {
            adjVec[okIdx] <- stats::p.adjust(
                rawList[[i]]$pValue[okIdx], method = adjustMethod
            )
        }
        rawList[[i]]$adjPValue <- adjVec
        rawList[[i]]$mTests <- length(okIdx)
    }
    rawList
}

.countAboveLOQByPair <- function(x, actF, sInfo, pairs) {
    statusMat <- as.matrix(.valueStatusOf(x))[actF, sInfo$mask, drop = FALSE]
    isAbove <- !is.na(statusMat) & statusMat == "aboveLOQ"
    dim(isAbove) <- dim(statusMat)
    counts <- lapply(pairs, function(p) {
        cols <- sInfo$grp == p$num | sInfo$grp == p$den
        as.integer(MatrixGenerics::rowSums2(isAbove[, cols, drop = FALSE]))
    })
    comparedCols <- sInfo$grp %in% unique(unlist(lapply(pairs, function(p) {
        c(p$num, p$den)
    })))
    nCells <- as.integer(sum(isAbove[, comparedCols, drop = FALSE]))
    list(counts = counts, nCells = nCells)
}

.attachAboveLOQCounts <- function(adjList, counts) {
    for (i in seq_along(adjList)) {
        adjList[[i]]$nAboveLOQ <- counts[[i]]
    }
    adjList
}

.imputedLayerLineage <- function(x, layerName) {
    full <- .fullLayerTable(x)
    rows <- full[
        match(.lineageNames(full, layerName), full$name), , drop = FALSE
    ]
    realIdx <- which(rows$method != "none" & !is.na(rows$parent))
    impInReal <- realIdx[rows$step[realIdx] == "imputation"]
    rootImp <- "imputed" %in% .splitSteps(rows$steps[nrow(rows)])
    if (length(impInReal) == 0L && !rootImp) {
        return(NULL)
    }
    preLayer <- NULL
    if (length(impInReal) > 0L) {
        preRow <- rows[impInReal[length(impInReal)] + 1L, , drop = FALSE]
        hasPre <- !isTRUE(preRow$dropped) &&
            preRow$name %in% SummarizedExperiment::assayNames(x)
        if (hasPre) {
            preLayer <- as.character(preRow$name)
        }
    }
    list(hasImp = TRUE, preLayer = preLayer)
}

.countMeasuredByPair <- function(x, actF, sInfo, pairs, layerName) {
    impInfo <- .imputedLayerLineage(x, layerName)
    if (is.null(impInfo)) {
        return(NULL)
    }
    vs <- as.matrix(.valueStatusOf(x))[actF, sInfo$mask, drop = FALSE]
    meas <- !is.na(vs) & vs == "measured"
    baseLay <- .detectionLayer(x)
    baseM <- as.matrix(
        SummarizedExperiment::assay(x, baseLay)[actF, sInfo$mask, drop = FALSE]
    )
    testedM <- as.matrix(
        SummarizedExperiment::assay(x, layerName)[
            actF, sInfo$mask, drop = FALSE
        ]
    )
    meas <- meas & is.finite(baseM) & is.finite(testedM)
    if (!is.null(impInfo$preLayer)) {
        preM <- as.matrix(
            SummarizedExperiment::assay(
                x, impInfo$preLayer
            )[actF, sInfo$mask, drop = FALSE]
        )
        meas <- meas & is.finite(preM)
    }
    dim(meas) <- dim(vs)
    counts <- lapply(pairs, function(p) {
        numM <- meas[, sInfo$grp == p$num, drop = FALSE]
        denM <- meas[, sInfo$grp == p$den, drop = FALSE]
        list(
            nMeasuredNumerator = as.integer(MatrixGenerics::rowSums2(numM)),
            nMeasuredDenominator = as.integer(MatrixGenerics::rowSums2(denM))
        )
    })
    list(counts = counts)
}

.attachMeasuredCounts <- function(adjList, measInfo) {
    if (is.null(measInfo)) {
        return(adjList)
    }
    for (i in seq_along(adjList)) {
        adjList[[i]]$nMeasuredNumerator <-
            measInfo$counts[[i]]$nMeasuredNumerator
        adjList[[i]]$nMeasuredDenominator <-
            measInfo$counts[[i]]$nMeasuredDenominator
    }
    adjList
}

.warnContrastImputedSparse <- function(
    x, actF, pairs, adjList, measInfo, layerName
) {
    if (is.null(measInfo)) {
        return(character())
    }
    actNames <- rownames(x)[actF]
    warns <- character()
    for (i in seq_along(pairs)) {
        r <- adjList[[i]]
        sparse <- (r$status %in% c("ok", "ciNotEstimable")) &
            (r$nMeasuredNumerator < 2L | r$nMeasuredDenominator < 2L)
        if (!any(sparse)) {
            next
        }
        p <- pairs[[i]]
        label <- if (startsWith(p$outName, ".")) {
            sprintf("%s vs %s", p$num, p$den)
        } else {
            p$outName
        }
        nZero <- as.integer(sum(
            sparse & (r$nMeasuredNumerator == 0L | r$nMeasuredDenominator == 0L)
        ))
        zeroPart <- if (nZero > 0L) {
            sprintf(" (%d with 0 measured values in a group)", nZero)
        } else {
            ""
        }
        msg <- sprintf(
            paste(
                "Contrast \"%s\": %d tested feature(s) on imputed layer",
                "\"%s\" have fewer than 2 measured values in at least one",
                "contrasted group%s: %s."
            ),
            label, as.integer(sum(sparse)), layerName, zeroPart,
            .formatExamples(actNames[sparse])
        )
        .mastroWarn(
            c(
                .cliLiteral(msg),
                "!" = paste(
                    "`nNumerator` and `nDenominator` include imputed cells;",
                    "testing mostly or wholly imputed arms can produce false",
                    "positives driven by the fill rule."
                ),
                "i" = paste(
                    "Inspect `nMeasuredNumerator` and `nMeasuredDenominator`,",
                    "omit `from` to test measured values, or use",
                    "`testDetection()` for presence/absence differences."
                )
            ),
            class = "mastro_warning_assumption"
        )
        warns <- c(warns, msg)
    }
    warns
}

.warnContrastAboveLOQ <- function(x, actF, aboveInfo) {
    hitFeat <- Reduce(`|`, lapply(aboveInfo$counts, function(v) v > 0L))
    if (!any(hitFeat)) {
        return(character())
    }
    featNames <- rownames(x)[actF][hitFeat]
    msg <- sprintf(
        paste(
            "%d active feature(s) (%d compared cell(s)) have values",
            "recorded above the upper limit of quantification",
            "(\"aboveLOQ\"): %s."
        ),
        length(featNames), aboveInfo$nCells, .formatExamples(featNames)
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "!" = paste(
                "Upper-limit cells are omitted from group comparisons,",
                "which can attenuate effect sizes when saturation differs",
                "between groups."
            ),
            "i" = paste(
                "Inspect the `nAboveLOQ` column in the contrast table to",
                "identify affected features."
            )
        ),
        class = "mastro_warning_assumption"
    )
    msg
}

.buildFullContrastDF <- function(
    x, actF, pair, rawRes, effCol, metaInfo
) {
    nTot <- nrow(x)
    actIdx <- which(actF)
    fillNum <- function(v) {
        out <- rep(NA_real_, nTot)
        out[actIdx] <- v
        out
    }
    fillInt <- function(v) {
        out <- rep(0L, nTot)
        out[actIdx] <- v
        out
    }
    stFull <- rep("excluded", nTot)
    stFull[actIdx] <- rawRes$status

    df <- data.frame(
        numerator = rep(pair$num, nTot),
        denominator = rep(pair$den, nTot),
        effectPlaceholder = fillNum(rawRes$estimate),
        ciLow = fillNum(rawRes$ciLow),
        ciHigh = fillNum(rawRes$ciHigh),
        ciLevel = fillNum(rawRes$ciLevel),
        statistic = fillNum(rawRes$statistic),
        pValue = fillNum(rawRes$pValue),
        adjPValue = fillNum(rawRes$adjPValue),
        nNumerator = fillInt(rawRes$nNumerator),
        nDenominator = fillInt(rawRes$nDenominator),
        nAboveLOQ = fillInt(rawRes$nAboveLOQ),
        status = stFull,
        row.names = rownames(x),
        stringsAsFactors = FALSE
    )
    if (!is.null(rawRes$nCompletePairs)) {
        pos <- match("nDenominator", colnames(df))
        df <- cbind(
            df[, seq_len(pos), drop = FALSE],
            nCompletePairs = fillInt(rawRes$nCompletePairs),
            df[, seq(pos + 1L, ncol(df)), drop = FALSE]
        )
    }
    if (!is.null(rawRes$nMeasuredNumerator)) {
        anchor <- if ("nCompletePairs" %in% colnames(df)) {
            "nCompletePairs"
        } else {
            "nDenominator"
        }
        pos <- match(anchor, colnames(df))
        df <- cbind(
            df[, seq_len(pos), drop = FALSE],
            nMeasuredNumerator = fillInt(rawRes$nMeasuredNumerator),
            nMeasuredDenominator = fillInt(rawRes$nMeasuredDenominator),
            df[, seq(pos + 1L, ncol(df)), drop = FALSE]
        )
    }
    colnames(df)[3L] <- effCol
    .storeFeatureResult(x, pair$outName, df, metaInfo)
}

.storeAllContrastResults <- function(
    x, actF, pairs, adjList, effInfo, baseMeta, alpha, resLayer = NULL
) {
    nOkTotal <- sum(vapply(adjList, function(r) {
        sum(r$status %in% c("ok", "ciNotEstimable") & is.finite(r$pValue))
    }, 0L))
    if (nOkTotal == 0L) {
        stepped <- !is.null(resLayer$imputationInfo) &&
            identical(resLayer$imputationInfo$mode, "steppedBack")
        extra <- if (stepped) {
            c("i" = .cliLiteral(sprintf(
                paste(
                    "`testContrast()` stepped back past imputation in layer",
                    "\"%s\" to measured values in \"%s\"; pass",
                    "`from = \"%s\"` to test imputed values instead."
                ),
                resLayer$imputationInfo$imputedLayer,
                resLayer$imputationInfo$layer,
                resLayer$imputationInfo$imputedLayer
            )))
        }
        hasShortPairs <- any(vapply(adjList, function(r) {
            !is.null(r$nCompletePairs) &&
                any(
                    r$status == "insufficientN" &
                        r$nNumerator >= 2L & r$nDenominator >= 2L &
                        r$nCompletePairs < 3L,
                    na.rm = TRUE
                )
        }, logical(1L)))
        reqLine <- if (hasShortPairs) {
            "Paired contrasts require >= 3 complete subject pairs."
        } else {
            "Each compared group needs >= 2 non-missing values."
        }
        .mastroAbort(
            c(
                "No features had enough observations and variance to test.",
                "i" = reqLine,
                extra
            ),
            class = "mastro_error_requirement"
        )
    }
    for (i in seq_along(pairs)) {
        p <- pairs[[i]]
        r <- adjList[[i]]
        nFail <- sum(!r$status %in% c("ok", "ciNotEstimable", "excluded"))
        if (nFail > 0L) {
            .mastroWarn(
                .cliLiteral(sprintf(
                    "Contrast \"%s\": %d active feature(s) not estimable (%s).",
                    p$outName, nFail, "marked in `status` column"
                )),
                class = "mastro_warning_input"
            )
        }
        metaI <- c(baseMeta, list(
            contrast = c(p$num, p$den), numerator = p$num,
            denominator = p$den, pMode = r$pMode, mTests = r$mTests,
            nSignificant = sum(r$adjPValue < alpha, na.rm = TRUE)
        ))
        x <- .buildFullContrastDF(x, actF, p, r, effInfo$col, metaI)
    }
    x
}

.validateStatsThresholds <- function(adjustMethod, alpha) {
    if (!adjustMethod %in% stats::p.adjust.methods) {
        .mastroAbort("`adjustMethod` must be one of `stats::p.adjust.methods`.")
    }
    if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 1) {
        .mastroAbort("`alpha` must be a single number strictly in (0, 1).")
    }
}

.finalizeContrastLog <- function(
    x, resLayer, method, params, sInfo, pairs, adjList, lock, effInfo,
    engRes, verbose
) {
    outNames <- vapply(pairs, `[[`, character(1), "outName")
    nSig <- vapply(
        adjList,
        function(r) sum(r$adjPValue < params$alpha, na.rm = TRUE),
        integer(1)
    )
    .mastroInform(
        .cliLiteral(sprintf(
            paste(
                "Tested %d contrast(s) on layer \"%s\" with %s (%d %s",
                "samples); significant at %s < %.2f: %s."
            ),
            length(outNames), resLayer$layer, method, length(sInfo$sampleIds),
            .samplesLabel(params$samples),
            params$adjustMethod, params$alpha,
            paste0(outNames, " (", nSig, ")", collapse = ", ")
        )),
        verbose = verbose
    )
    .logStep(
        x = x, verb = "testContrast", step = "statistics", method = method,
        from = resLayer$layer, output = paste(outNames, collapse = ","),
        parameters = params,
        warnings = c(lock$warnings, effInfo$warnings, engRes$warnings),
        diagnostics = c(engRes$diagnostics, list(
            pipelineHash = lock$pipelineHash,
            featureHash = lock$featureHash,
            sampleHash = lock$sampleHash,
            nSignificant = stats::setNames(nSig, outNames)
        ))
    )
}

## How the tested samples are named in messages: "study", "qc", ... or
## "active" for `samples = "all"`.
.samplesLabel <- function(samples) {
    if (identical(samples, "all")) "active" else as.character(samples)
}

.requireActiveFeatures <- function(x) {
    actF <- .activeFeatures(x)
    if (!any(actF)) {
        .mastroAbort(
            "No active features remain in `x`.",
            class = "mastro_error_requirement"
        )
    }
    actF
}

#' Test declared group contrasts with confidence intervals and FDR control
#'
#' Evaluates one or more group comparisons declared in
#' `contrast = c(numerator, denominator)` on active study samples. The
#' reference level comes from `contrast`; it is not guessed from label
#' strings. When `from = NULL`, `testContrast()` steps back past scaling, and
#' past imputation when imputation was the last non-scaling step (see *Which
#' values are tested after imputation*). It records
#' the upstream `mastroPipeline` SHA-256 hash into provenance and result
#' metadata, names the effect-size column from the layer's scale, and stores
#' row-aligned per-feature tables in `rowData(x)$mastroResults[[name]]`. A
#' layer imported or declared with
#' `declareLayer()` has no recorded pipeline: its lock's `pipelineHash` is
#' `NA` (unknown). When a step of the layer's lineage used the group labels,
#' or a filter chose the features with them (`filterFeatures(group = )`), the
#' test warns and its lock records `usesLabels = TRUE`.
#'
#' @section Which values are tested after imputation:
#' When `from = NULL`, `testContrast()` steps back past feature scaling and, if
#' the last non-scaling step is imputation, steps back once more to the layer
#' that `imputeMissing()` read so the test runs on measured values with filled
#' cells treated as missing. If a step other than scaling (normalization,
#' transformation, drift correction, or batch correction) followed imputation,
#' stepping back would lose that step, so the newest unscaled layer is kept and
#' a message reports why. Pass `from = "imputed"` (or the name of the imputed
#' layer from `layers(x)`) to test the imputed values instead.
#' `scaleFeatures()`, `fitPCA()` and the multivariate models do not step back
#' past imputation: they read the imputed values when imputation ran.
#' `fitPLSDA()` and `fitOPLSDA()` need a complete or imputed layer; `fitPCA()`
#' can fit a layer with missing values by NIPALS.
#'
#' Single imputation adds no new information about the tested feature and treats
#' a filled cell like a measured observation in the test. In studies with known
#' truth, no single imputer was reliably better than testing measured values;
#' several increased false positives or fold-change error (Di Guida et al.
#' 2016; Karpievitch et al. 2012; O'Brien et al. 2018; Hughes et al. 2019;
#' Li and Smyth 2023; Mou et al. 2025).
#'
#' Testing measured values has limits. Under a detection limit, the lower
#' group loses more values, so the estimated fold change of a true difference
#' shrinks toward zero (Karpievitch et al. 2012; O'Brien et al. 2018). When
#' the detection limit differs between the compared groups (for example, when
#' groups were measured in different batches or one group has stronger matrix
#' suppression), both the test on measured values and single imputation are
#' anti-conservative and report false positives that increase with sample
#' size. In a censored regression setting, deleting below-limit values
#' produced substantial slope bias under censoring (Uh et al. 2008). A feature
#' absent in one group cannot be tested on measured values and belongs to
#' `testDetection()`. Above about 70% missing values in a feature, the
#' available evidence does not establish that testing measured values stays
#' calibrated, so filter high-missingness features with `filterFeatures()`
#' before testing. A statistical model of the detection limit (censored
#' likelihood or multiple imputation from a censoring model) would address
#' censoring bias and is not implemented in this package.
#'
#' Practice differs across software, and the field does not agree on this point.
#' The test functions of widely used tools such as `limma` fit observed values
#' per feature, whereas documented workflows in metabolomics packages
#' such as `notame` and `statTarget` impute missing values first and then run
#' univariate tests on the filled table. Because both practices are in active
#' use, `testContrast()` leaves the choice to one argument (`from`).
#'
#' One case where filling in yields a valid test is a rank test
#' (`method = "wilcoxon"`) under one common detection limit with a single
#' constant fill below the smallest measured value, which ties all undetected
#' observations at the bottom rank. This does not hold when random missingness
#' is mixed in or when detection limits differ between batches.
#'
#' @section How the effect is named:
#' Effect columns reflect the estimand and layer scale.
#' - `log2FC`: used only on a plain log layer whose base is recorded as 2 in
#'   `layers(x)$logBase`. This covers `transformValues("log")` and layers
#'   imported or declared with `logBase = 2`. When `transformValues("log")`
#'   adds a non-zero offset `c` for non-positive inputs, `log2FC` is the
#'   difference of `log2(x + c)` and can attenuate fold changes near `c`.
#'   Another recorded base appears in the name (`log10FC`, `lnFC`, or for
#'   example `log5FC`).
#' - `logDiff` for a log layer whose base is not recorded (an imported or
#'   declared `scale = "log"` layer without `logBase`): it is a difference of
#'   logs to an unknown base, so no fold-change threshold is applied to it by
#'   default.
#' - `glogDiff`, `vsnDiff`, `logRatioDiff`, `diffTransformed`: other
#'   transformations.
#' - `diffLinear`: any linear layer (with a warning under `method = "limma"`).
#' - `hlShift`: `method = "wilcoxon"`, giving the Hodges--Lehmann estimate,
#'   the median of all differences between the two groups (paired: the median
#'   of the Walsh averages of the differences). Where the test is asymptotic
#'   (50 or more observations or pairs) this is not `wilcox.test()`'s own
#'   estimate, which is then a root of its normal approximation (without
#'   continuity correction).
#'
#' A layer that has been scaled across samples is refused: a difference of
#' scaled values is in feature-SD units. Omit `from` to step back past the
#' scaling.
#'
#' @inheritParams mastroParams
#' @param from Optional layer name in `layers(x)`. When `NULL` (default), steps
#'     back past feature scaling and, when imputation was the last non-scaling
#'     step, steps back once more to the pre-imputation layer to test measured
#'     values; if another step followed imputation, keeps the newest unscaled
#'     layer. Pass `from = "imputed"` (or an explicit layer name) to test
#'     imputed values directly.
#' @param group Character string naming the grouping column in `colData(x)`
#'     (`"group"` by default).
#' @param contrast A length-2 character vector `c(numerator, denominator)` for a
#'     single comparison, or a list of length-2 character vectors for joint
#'     multi-contrast modeling.
#' @param method Character string choosing the inferential engine:
#'     - `"limma"`: empirical Bayes moderated *t* via `limma` (default). Fits
#'       `~ 0 + group` (plus `covariates`) over **all** active study groups and
#'       pools residual variance across every active group, not only the two in
#'       `contrast`. When a non-contrasted group differs markedly in variance,
#'       exclude other groups with `filterSamples()` or use `method = "welch"`.
#'       Only features with `>= 4` observed values and `SD > 1e-12` enter the
#'       linear fit and empirical Bayes prior; `trend` is turned off with a
#'       warning when fewer than 10 estimable features exist; contrast
#'       estimability uses tolerance `1e-8`.
#'     - `"welch"`: unequal-variance Welch *t*-test.
#'     - `"wilcoxon"`: Wilcoxon rank-sum / signed-rank test with
#'       Hodges--Lehmann shift.
#' @param covariates Optional character vector of covariate column names in
#'     `colData(x)` (e.g. `c("batch", "age")`), adjusted jointly when
#'     `method = "limma"`. Include `"batch"` when the samples come from several
#'     batches, also after `correctBatch()`: a difference that remains between
#'     the batches otherwise counts as a group difference where the groups are
#'     uneven over the batches. A message says so when `"batch"` is left out.
#'     The column `batch`, text, factors and logical values enter as
#'     categories, so a date stored as text gets one effect per day. Any other
#'     number, a date (`Date`) or a time (`POSIXct`) enters as one linear trend,
#'     whatever its unit or starting point. Numbered categories, such as plates
#'     1, 2, and 3, therefore need `factor()`. A date written as a number such
#'     as `20250301` jumps at the end of a month: convert it first, with
#'     `as.Date(as.character(x$date), "%Y%m%d")`.
#' @param block Optional character string naming a subject or pairing column in
#'     `colData(x)`. Uses `limma::duplicateCorrelation()` for `"limma"`, and
#'     exact subject-ID pair matching for `"welch"` and `"wilcoxon"`. Refuses
#'     blocks completely spanned by the design (e.g. one subject per group or
#'     a single constant block) and non-finite `duplicateCorrelation()` fits
#'     (for small paired designs, use `method = "welch"` with `block`). When
#'     blocks are nested within groups with fewer than 5 between-subject
#'     residual degrees of freedom (`rank([X, Z]) - rank(X) < 5`), warns
#'     (`mastro_warning_assumption`) that `duplicateCorrelation()` p-values are
#'     anti-conservative and advises averaging technical replicates per subject
#'     first (e.g. `t(rowsum(t(mat), subject) / as.numeric(table(subject)))`).
#'     Paired contrasts require at least 3 complete pairs per feature (features
#'     with `< 3` complete pairs receive `status = "insufficientN"` and
#'     `pValue = NA`, with pair counts stored in `nCompletePairs`). With
#'     `method = "limma"` and at least 2 unpaired subjects in each group, the
#'     unpaired samples support the comparison as well: this rule does not
#'     apply, and the table has no column `nCompletePairs`.
#' @param name Optional result name in `rowData(x)$mastroResults` for a single
#'     contrast (`"<numerator>_vs_<denominator>"` when `NULL`).
#' @param trend Logical scalar (`TRUE` by default): fit an intensity-trended
#'     prior variance in `limma::eBayes()` (Phipson et al. 2016).
#' @param robust Logical scalar (`TRUE` by default): Winsorize outlier feature
#'     variances in `limma::eBayes()` (Phipson et al. 2016).
#' @param adjustMethod Multiple-testing procedure passed to `stats::p.adjust()`
#'     (`"BH"` by default).
#' @param adjustScope Multiplicity family when multiple contrasts are tested:
#'     `"perContrast"` (default) or `"global"` across all tested features and
#'     contrasts simultaneously.
#' @param alpha Numeric FDR significance threshold recorded for downstream plots
#'     and summaries (`0.05` by default).
#'
#' @return The updated `MastroExperiment` with one row-aligned `DataFrame` per
#'     contrast stored in `rowData(x)$mastroResults` (inspectable via
#'     `results(x, name)`) and one provenance entry. Each table holds the
#'     effect, its confidence interval (`ciLow`, `ciHigh`), the confidence
#'     level that interval achieves (`ciLevel`), the statistic, the raw and
#'     adjusted p-values, group sizes (`nNumerator`, `nDenominator`; paired
#'     contrasts add `nCompletePairs`, with the exception named under `block`),
#'     the count of compared cells recorded above the upper limit of
#'     quantification (`nAboveLOQ`), and a `status`.
#'     When the tested layer carries imputed
#'     values, `nNumerator` and `nDenominator` count filled cells alongside the
#'     original measured counts (`nMeasuredNumerator`, `nMeasuredDenominator`),
#'     and `testContrast()` emits a `mastro_warning_assumption` warning naming
#'     how many tested features have fewer than 2 measured values in at least
#'     one contrasted group. When any active
#'     feature has `nAboveLOQ > 0L`, `testContrast()` emits one
#'     `mastro_warning_assumption` warning naming affected features while
#'     omitting those cells from the group comparison.
#'
#' @section Confidence intervals:
#' A 95% interval is requested. `limma` and Welch intervals achieve it. For
#' `method = "wilcoxon"`, inference depends on sample size.
#' - Fewer than 50 observations (unpaired) or fewer than 50 complete pairs
#'   (paired): uses exact conditional inference via
#'   `stats::wilcox.test(..., exact = TRUE)`. In R >= 4.6.0 this applies even
#'   with tied values or paired zero differences (ranking absolute differences
#'   before omitting zeros from the conditional permutation distribution), so
#'   p-values never fall below the exact combinatorial floor.
#' - Features with 50 or more observations or pairs: uses the
#'   continuity-corrected normal approximation with `exact = FALSE`.
#' - Result metadata `pMode` records `"exact"`, `"asymptotic"`, or `"mixed"`.
#'
#' An exact Wilcoxon interval exists
#' only at the levels the group sizes allow, so `ciLevel` stores the level
#' achieved for each feature (for example 97.1% for 4 v 4). When no interval
#' below 100% exists (3 v 3; fewer than 6 pairs) or R returns non-finite
#' bounds, the bounds and `ciLevel` are `NA` while the test itself stays
#' `status = "ok"`. Two constant, separated groups with fewer than 50
#' observations receive their exact conditional p-value (`status = "ok"`);
#' `status = "zeroVariance"` applies only when all observations across both
#' groups are equal (or, paired, all differences are zero). `"notEstimable"`
#' marks a feature whose observed missingness confounds the requested contrast
#' with covariates (linearly non-estimable on its observed design). Neither
#' `"insufficientN"`, `"zeroVariance"`, nor `"notEstimable"` enters the
#' multiple-testing family. `"ciNotEstimable"` marks a feature whose confidence
#' interval failed to compute although its p-value is finite; its bounds and
#' `ciLevel` stay `NA` while its finite p-value still enters multiple-testing
#' adjustment.
#'
#' @section What it needs:
#' - A `MastroExperiment` or `SummarizedExperiment` with `colData(x)[[group]]`
#'   containing both declared contrast levels (`>= 2` non-missing active samples
#'   per group) and at least one estimable active feature.
#'
#' @references
#' Ritchie ME et al. (2015) limma powers differential expression analyses for
#' RNA-sequencing and microarray studies. *Nucleic Acids Res* 43(7):e47.
#' \doi{10.1093/nar/gkv007}
#'
#' Phipson B et al. (2016) Robust hyperparameter estimation protects against
#' hypervariable genes and improves power to detect differential expression.
#' *Ann Appl Stat* 10(2):946-963. \doi{10.1214/16-AOAS920}
#'
#' Delacre M, Lakens D, Leys C (2017) Why psychologists should by default use
#' Welch's *t*-test instead of Student's *t*-test. *Int Rev Soc Psychol*
#' 30(1):92-101. \doi{10.5334/irsp.82}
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
#' @family statistics
#' @seealso `testANOVA()`, `plotVolcano()`, `plotEffects()`, `plotPValues()`,
#'     `results()`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch", verbose = FALSE
#' )
#' head(results(ex, "treated_vs_control"))
testContrast <- function(
    x, group = "group", contrast, method = c("limma", "welch", "wilcoxon"),
    covariates = NULL, block = NULL, from = NULL, name = NULL,
    samples = "study", trend = TRUE, robust = TRUE, adjustMethod = "BH",
    adjustScope = c("perContrast", "global"), alpha = 0.05, verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    method <- match.arg(method)
    adjustScope <- match.arg(adjustScope)
    .validateStatsThresholds(adjustMethod, alpha)
    resLayer <- .resolveInferenceLayer(x, from, "testContrast")
    sInfo <- .extractInferenceSamples(
        x, group, covariates, block, samples, method
    )
    pairs <- .parseContrastsArg(contrast, name, sInfo$grpLevels, group)
    actF <- .requireActiveFeatures(x)
    contrastGroups <- unique(unlist(lapply(pairs, function(p) {
        c(p$num, p$den)
    })))
    comparedIds <- sInfo$sampleIds[sInfo$grp %in% contrastGroups]
    lock <- .lockInferenceContext(
        x, resLayer$layer, rownames(x)[actF], sInfo$sampleIds,
        comparedIds = comparedIds, groupCol = group, grpVec = sInfo$grp
    )
    effInfo <- .detectEffectScaleInfo(x, resLayer$layer, resLayer$scale, method)
    matAct <- as.matrix(SummarizedExperiment::assay(
        x, resLayer$layer
    )[actF, sInfo$mask, drop = FALSE])
    engRes <- if (identical(method, "limma")) {
        .runLimmaContrasts(matAct, sInfo, pairs, group, trend, robust)
    } else {
        .runRowwiseContrasts(matAct, sInfo, pairs, method, alpha)
    }
    adjList <- .adjustContrastPValues(engRes$rawList, adjustMethod, adjustScope)
    aboveInfo <- .countAboveLOQByPair(x, actF, sInfo, pairs)
    adjList <- .attachAboveLOQCounts(adjList, aboveInfo$counts)
    measInfo <- .countMeasuredByPair(x, actF, sInfo, pairs, resLayer$layer)
    adjList <- .attachMeasuredCounts(adjList, measInfo)
    baseMeta <- list(
        verb = "testContrast", method = method, group = group,
        covariates = covariates, block = block, layer = resLayer$layer,
        scale = resLayer$scale, effectColumn = effInfo$col,
        effectLabel = effInfo$label, confLevel = .contrastConfLevel,
        adjustMethod = adjustMethod, adjustScope = adjustScope, alpha = alpha,
        lock = lock
    )
    x <- .storeAllContrastResults(
        x, actF, pairs, adjList, effInfo, baseMeta, alpha, resLayer = resLayer
    )
    outNames <- vapply(pairs, `[[`, character(1), "outName")
    storedTables <- stats::setNames(
        lapply(outNames, function(nm) {
            SummarizedExperiment::rowData(x)$mastroResults[[nm]]
        }),
        outNames
    )
    .informInferenceImputation(resLayer, "testContrast", storedTables, verbose)
    .informBatchLeftOut(
        x, sInfo$sampleIds, sInfo$grp, comparedIds, group, covariates, block,
        method, verbose
    )
    .informCovariates(sInfo$covDf, verbose)
    engRes$warnings <- c(
        engRes$warnings,
        .warnContrastAboveLOQ(x, actF, aboveInfo),
        .warnContrastImputedSparse(
            x, actF, pairs, adjList, measInfo, resLayer$layer
        )
    )
    params <- list(
        group = group, contrast = lapply(pairs, function(p) c(p$num, p$den)),
        covariates = covariates, block = block, samples = samples,
        trend = trend, robust = robust, adjustMethod = adjustMethod,
        adjustScope = adjustScope, alpha = alpha
    )
    .finalizeContrastLog(
        x, resLayer, method, params, sInfo, pairs, adjList, lock, effInfo,
        engRes, verbose
    )
}
