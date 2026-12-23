#' @include fitPCA.R
#' @include testContrast.R
NULL

## Supervised PLS-DA (`fitPLSDA`) with strict in-fold scaling, stratified
## repeated k-fold cross-validation (`Q2`, `DQ2`, `AUROC`, `BER`, out-of-fold
## scores), whole-procedure permutation testing, and fold-wise VIP stability.

.isWholeNumberAtLeast <- function(v, minVal) {
    is.numeric(v) && length(v) == 1L && is.finite(v) &&
        v == round(v) && v >= minVal
}

## Guards for the validation settings of a supervised model (every
## supervised model runs cross-validation and a permutation test of the
## whole procedure). With B permutations the smallest attainable p-value is
## 1 / (B + 1) (Phipson & Smyth 2010, doi:10.2202/1544-6115.1585), so B = 19
## is the fewest that can reach p <= 0.05.
.validateSupervisedCVArgs <- function(nFolds, nRepeats, nPerm) {
    if (!.isWholeNumberAtLeast(nPerm, 19L)) {
        .mastroAbort(c(
            "`nPerm` must be a single whole number >= 19.",
            "x" = paste(
                "A supervised model is stored only with a permutation test",
                "of the whole procedure, and 19 permutations is the fewest",
                "that can reach p <= 0.05 (smallest p = 1 / (nPerm + 1))."
            ),
            "i" = paste(
                "Use far more for results you report: the default is 200,",
                "and `nPerm >= 1000` for publication."
            )
        ))
    }
    if (!.isWholeNumberAtLeast(nFolds, 2L)) {
        .mastroAbort(c(
            "`nFolds` must be a single whole number >= 2.",
            "x" = paste(
                "With fewer than 2 folds no sample is ever held out, so no",
                "cross-validation would run."
            ),
            "i" = "Use `nFolds = 5L` (it is capped at the smallest group size)."
        ))
    }
    if (!.isWholeNumberAtLeast(nRepeats, 1L)) {
        .mastroAbort(c(
            "`nRepeats` must be a single whole number >= 1.",
            "i" = "Use `nRepeats = 5L` to average over 5 random fold splits."
        ))
    }
    invisible(TRUE)
}

.requireRopls <- function(verb) {
    if (!requireNamespace("ropls", quietly = TRUE)) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "`%s()` requires the Bioconductor package `ropls`.",
                    verb
                )),
                "i" = "Install it with `BiocManager::install(\"ropls\")`."
            ),
            class = "mastro_error_requirement"
        )
    }
}

.resolveSupervisedLayer <- function(x, from) {
    if (!is.null(from)) {
        res <- .resolveLayer(x, from = from, stepBackScaled = FALSE)
        row <- layers(x)[match(res$layer, layers(x)$name), , drop = FALSE]
        if ("scaled" %in% .splitSteps(row$steps)) {
            .mastroAbort(
                c(
                    .cliLiteral(sprintf(
                        "Layer \"%s\" is already scaled across samples.",
                        res$layer
                    )),
                    "x" = paste(
                        "Supervised cross-validation must learn scaling",
                        "strictly inside each training fold."
                    ),
                    "i" = "Pass `from = NULL` or an unscaled transformed layer."
                ),
                class = "mastro_error_order"
            )
        }
    } else {
        res <- .resolveLayer(x, from = NULL, stepBackScaled = TRUE)
    }
    warns <- character()
    if (identical(res$scale, "linear")) {
        msg <- sprintf(
            "Layer \"%s\" holds linear intensities; transform before PLS-DA.",
            res$layer
        )
        .mastroWarn(
            c(
                .cliLiteral(msg),
                "i" = "Run `transformValues(x, \"log\")` first."
            ),
            class = "mastro_warning_assumption"
        )
        warns <- c(warns, msg)
    }
    list(layer = res$layer, scale = res$scale, warnings = warns)
}

.classifySupervisedBlock <- function(
    ids, uBlk, grpFac, block, warns, binaryOnly = FALSE, sampleIds = NULL
) {
    clsPerBlk <- vapply(uBlk, function(b) {
        length(unique(grpFac[ids == b]))
    }, integer(1))
    if (all(clsPerBlk == 1L)) {
        uCls <- factor(
            vapply(uBlk, function(b) {
                as.character(grpFac[ids == b][1L])
            }, character(1)),
            levels = levels(grpFac)
        )
        if (min(table(uCls)) < 2L) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    paste(
                        "Each compared study group needs >= 2 distinct",
                        "blocks in `%s` for grouped CV."
                    ),
                    block
                )),
                class = "mastro_error_requirement"
            )
        }
        return(list(
            block = block, ids = ids, design = "betweenSubject",
            nBlocks = length(uBlk), unitLevels = uBlk, unitClass = uCls,
            warnings = warns
        ))
    }
    if (all(clsPerBlk >= 2L)) {
        if (length(uBlk) < 2L) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "At least 2 distinct blocks in `%s` are needed for CV.",
                    block
                )),
                class = "mastro_error_requirement"
            )
        }
        sig <- factor(vapply(uBlk, function(b) {
            paste(sort(unique(as.character(grpFac[ids == b]))), collapse = "|")
        }, character(1)))
        return(list(
            block = block, ids = ids, design = "withinSubject",
            nBlocks = length(uBlk), unitLevels = uBlk, unitClass = sig,
            repeatedCells = .hasRepeatedCells(ids, grpFac), warnings = warns
        ))
    }
    .abortMixedBlockDesign(
        uBlk, clsPerBlk, block, ids, grpFac, binaryOnly, sampleIds = sampleIds
    )
}

## TRUE when a cell (block, class) of a paired or crossover design holds
## more than one row: repeated injections of one specimen.
.hasRepeatedCells <- function(ids, grpFac) {
    anyDuplicated(paste(ids, as.character(grpFac), sep = "\r")) > 0L
}

## TRUE when dropping the single-class blocks leaves a valid paired design
## (>= 2 classes, >= 3 samples per class, >= 2 blocks per class).
.canDropSingleClassBlocks <- function(ids, grpFac, oneCls, binaryOnly) {
    keep <- !ids %in% oneCls
    if (sum(keep) < 6L) {
        return(FALSE)
    }
    remGrp <- droplevels(grpFac[keep])
    nLvls <- nlevels(remGrp)
    if (nLvls < 2L || (isTRUE(binaryOnly) && nLvls != 2L)) {
        return(FALSE)
    }
    if (min(table(remGrp)) < 3L) {
        return(FALSE)
    }
    remIds <- ids[keep]
    length(unique(remIds)) >= 2L && all(vapply(levels(remGrp), function(cl) {
        length(unique(remIds[remGrp == cl])) >= 2L
    }, logical(1)))
}

## A blocking column mixing single-class and multi-class blocks fits neither
## accepted blocked design.
.abortMixedBlockDesign <- function(
    uBlk, clsPerBlk, block, ids = NULL, grpFac = NULL, binaryOnly = FALSE,
    sampleIds = NULL
) {
    oneCls <- uBlk[clsPerBlk == 1L]
    keepPair <- !is.null(ids) && !is.null(grpFac) &&
        .canDropSingleClassBlocks(ids, grpFac, oneCls, binaryOnly)
    dropSamples <- if (keepPair && !is.null(sampleIds)) {
        sampleIds[ids %in% oneCls]
    } else {
        character()
    }
    pairLine <- if (keepPair && length(dropSamples) > 0L) {
        c("i" = .cliLiteral(sprintf(
            paste(
                "To keep the pairing, leave out the block(s) that hold one",
                "class (%s) by excluding their sample(s) with",
                "`filterSamples(x, useQCFlags = FALSE, exclude = %s)`."
            ),
            .formatExamples(oneCls, 3L), .excludeAdviceArg(dropSamples)
        )))
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Blocking column \"%s\" mixes blocks that hold one class",
                    "(%s) with blocks that hold several (%s)."
                ),
                block, .formatExamples(oneCls, 3L),
                .formatExamples(uBlk[clsPerBlk >= 2L], 3L)
            )),
            "x" = paste(
                "Validation accepts two designs: nested, where every block",
                "holds one class (for example the injections of one",
                "specimen), and paired or crossover, where every block holds",
                "several classes (for example one subject measured under each",
                "condition)."
            ),
            pairLine,
            "i" = paste(
                "Name in `block` a column that fits one of the two, or",
                "average the injections of each specimen first (one row per",
                "specimen) and fit without `block`."
            )
        ),
        class = "mastro_error_input"
    )
}

.subjectIdColPattern <- paste0(
    "^id$|",
    "(^|[_.-])(subject|specimen|patient|donor|participant|individual|",
    "animal|mouse|mice|rat|volunteer|person|pair|bio[_.-]?rep|biorep|",
    "block|sample[_.-]?id|subjectid|specimenid|patientid|donorid|",
    "pairid|sampleid)([_.-]?(id|no|num|number|code|key))?s?$"
)

.findRepeatedSubjectCols <- function(cd, mask, group) {
    skipCols <- c(
        group, "sampleType", "batch", "injectionOrder", "dilutionFactor",
        .qcStandardSampleCols
    )
    cand <- setdiff(colnames(cd), skipCols)
    cand <- cand[grepl(.subjectIdColPattern, cand, ignore.case = TRUE)]
    hits <- character()
    for (col in cand) {
        rawVals <- cd[[col]][mask]
        if (!is.atomic(rawVals)) {
            next
        }
        chrVals <- as.character(rawVals)
        ok <- !is.na(chrVals) & nzchar(chrVals)
        if (sum(ok) < 2L) {
            next
        }
        vals <- chrVals[ok]
        if (length(unique(vals)) >= 2L && anyDuplicated(vals) > 0L) {
            hits <- c(hits, col)
        }
    }
    hits
}

.warnUnblockedRepeatedSubjects <- function(cd, mask, group) {
    hits <- .findRepeatedSubjectCols(cd, mask, group)
    if (length(hits) == 0L) {
        return(character())
    }
    nComp <- as.integer(sum(mask))
    colDesc <- vapply(hits, function(col) {
        vals <- as.character(cd[[col]][mask])
        vals <- vals[!is.na(vals) & nzchar(vals)]
        sprintf("\"%s\" (%d distinct values)", col, length(unique(vals)))
    }, character(1L))
    msg <- sprintf(
        paste(
            "Fitted without `block`, while `colData(x)` column(s) %s repeat",
            "across the %d compared study samples."
        ),
        paste(colDesc, collapse = ", "), nComp
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "!" = paste(
                "If the column identifies subjects or repeated measurements,",
                "the cross-validation folds must keep them together so Q2 and",
                "AUROC are not inflated; if it is a design block such as a",
                "preparation day, no action is needed."
            ),
            "i" = .cliLiteral(sprintf(
                "Pass `block = \"%s\"` when rows share subjects or specimens.",
                hits[1L]
            ))
        ),
        class = "mastro_warning_assumption"
    )
    msg
}

.resolveSupervisedBlock <- function(
    cd, mask, group, grpFac, block, binaryOnly = FALSE
) {
    if (is.null(block)) {
        warns <- .warnUnblockedRepeatedSubjects(cd, mask, group)
        return(list(
            block = NULL, ids = NULL, design = "none",
            nBlocks = NA_integer_, unitLevels = NULL, unitClass = NULL,
            warnings = warns
        ))
    }
    badBlk <- !is.character(block) || length(block) != 1L ||
        !nzchar(block) || !block %in% colnames(cd)
    if (badBlk) {
        .mastroAbort(
            "Blocking column {.val {block}} not found in `colData(x)`."
        )
    }
    blkRaw <- cd[[block]][mask]
    if (anyNA(blkRaw) || any(!nzchar(as.character(blkRaw)))) {
        .mastroAbort(.cliLiteral(sprintf(
            "`colData(x)$%s` has missing IDs in active study samples.", block
        )))
    }
    ids <- as.character(blkRaw)
    uBlk <- unique(ids)
    warns <- character()
    if (length(uBlk) == length(ids)) {
        wOne <- sprintf(
            paste(
                "Blocking column \"%s\" has only 1 sample per block;",
                "grouped CV and permutations reduce to sample-level splits."
            ),
            block
        )
        .mastroWarn(.cliLiteral(wOne), class = "mastro_warning_assumption")
        warns <- c(warns, wOne)
    }
    sampleIds <- rownames(cd)[mask]
    .classifySupervisedBlock(
        ids, uBlk, grpFac, block, warns, binaryOnly, sampleIds = sampleIds
    )
}

.extractSupervisedInputs <- function(
    x, layerName, group, contrast, binaryOnly, block = NULL
) {
    cd <- SummarizedExperiment::colData(x)
    badGrp <- !is.character(group) ||
        length(group) != 1L ||
        !group %in% colnames(cd)
    if (badGrp) {
        .mastroAbort(
            "Grouping column {.val {group}} not found in `colData(x)`."
        )
    }
    mask <- .selectSampleMask(x, samples = "study")
    if (sum(mask) < 6L) {
        .mastroAbort(
            "At least 6 active study samples are required for supervised CV.",
            class = "mastro_error_requirement"
        )
    }
    grpRaw <- cd[[group]][mask]
    if (anyNA(grpRaw) || any(!nzchar(as.character(grpRaw)))) {
        .mastroAbort(.cliLiteral(sprintf(
            "`colData(x)$%s` has missing labels in active study samples.", group
        )))
    }
    grpChr <- as.character(grpRaw)
    allLvls <- unique(grpChr)
    if (!is.null(contrast)) {
        pair <- .parseOneContrastPair(contrast, NULL, allLvls, group)
        subKeep <- grpChr %in% c(pair$num, pair$den)
        studyIdx <- which(mask)[subKeep]
        mask <- rep(FALSE, ncol(x))
        mask[studyIdx] <- TRUE
        grpFac <- factor(grpChr[subKeep], levels = c(pair$den, pair$num))
        posClass <- pair$num
    } else {
        lvls <- if (is.factor(grpRaw)) {
            intersect(levels(grpRaw), allLvls)
        } else {
            sort(allLvls)
        }
        grpFac <- factor(grpChr, levels = lvls)
        posClass <- lvls[length(lvls)]
    }
    .validateSupervisedClasses(grpFac, binaryOnly, group)
    blkInfo <- .resolveSupervisedBlock(
        cd, mask, group, grpFac, block, binaryOnly
    )
    out <- .extractCompleteFeatures(
        x, layerName, mask, grpFac, posClass, block = block
    )
    out$blockInfo <- blkInfo
    out$warnings <- c(out$warnings, blkInfo$warnings)
    out
}

.validateSupervisedClasses <- function(grpFac, binaryOnly, group) {
    nLvls <- nlevels(grpFac)
    if (nLvls < 2L) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "`colData(x)$%s` needs >= 2 active study classes.", group
            )),
            class = "mastro_error_requirement"
        )
    }
    if (isTRUE(binaryOnly) && nLvls != 2L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "`fitOPLSDA()` requires 2 classes; `%s` has %d.",
                    group, nLvls
                )),
                "i" = paste(
                    "Pass `contrast = c(num, den)` to subset 2 groups,",
                    "or use `fitPLSDA()` for multi-class discrimination."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    if (min(table(grpFac)) < 3L) {
        .mastroAbort(
            "Each compared study group needs >= 3 active samples for CV.",
            class = "mastro_error_requirement"
        )
    }
}

.hasTwoVariableRows <- function(mat) {
    if (nrow(mat) < 2L) {
        return(FALSE)
    }
    sds <- MatrixGenerics::rowSds(mat)
    sum(is.finite(sds) & sds > 1e-12) >= 2L
}

.canDropAboveFeatures <- function(matRaw, info) {
    remF <- !rownames(matRaw) %in% info$features
    if (sum(remF) < 2L) {
        return(FALSE)
    }
    if (info$otherOutsideFeatures > 0L) {
        return(TRUE)
    }
    .hasTwoVariableRows(matRaw[remF, , drop = FALSE])
}

.canDropAboveSamples <- function(matRaw, info, grpFac, block) {
    remS <- !colnames(matRaw) %in% info$samples
    ok <- is.null(block) && sum(remS) >= 6L && min(table(grpFac[remS])) >= 3L
    if (!ok) {
        return(FALSE)
    }
    if (info$otherOutsideSamples > 0L) {
        return(TRUE)
    }
    .hasTwoVariableRows(matRaw[, remS, drop = FALSE])
}

.remainingMissingClause <- function(nOther) {
    if (nOther == 0L) {
        return("")
    }
    sprintf(
        " and run `imputeMissing(x)` for the other %d missing value(s)",
        nOther
    )
}

.supervisedAboveLimitAdvice <- function(
    matRaw, info, grpFac, block, x = NULL
) {
    canFeat <- .canDropAboveFeatures(matRaw, info)
    canSamp <- .canDropAboveSamples(matRaw, info, grpFac, block)
    fPart <- sprintf(
        paste(
            "those feature(s) with",
            "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`"
        ),
        .excludeAdviceArg(info$features, axis = "features", x = x)
    )
    sPart <- sprintf(
        paste(
            "those sample(s) with",
            "`filterSamples(x, useQCFlags = FALSE, exclude = %s)`"
        ),
        .excludeAdviceArg(info$samples, axis = "samples", x = x)
    )
    fClause <- .remainingMissingClause(info$otherOutsideFeatures)
    sClause <- .remainingMissingClause(info$otherOutsideSamples)
    if (canFeat && canSamp) {
        if (info$otherOutsideFeatures == info$otherOutsideSamples) {
            return(sprintf("Exclude %s or %s%s.", fPart, sPart, fClause))
        }
        return(sprintf(
            "Exclude %s%s, or exclude %s%s.", fPart, fClause, sPart, sClause
        ))
    }
    if (canFeat) {
        return(sprintf("Exclude %s%s.", fPart, fClause))
    }
    if (canSamp) {
        return(sprintf("Exclude %s%s.", sPart, sClause))
    }
    paste(
        "Excluding those feature(s) or sample(s) would leave too few to fit",
        "the model; supervised modeling needs complete values and these",
        "cells stay empty."
    )
}

.abortSupervisedAboveLimit <- function(
    layerName, matRaw, above, grpFac, block, nMiss, x = NULL
) {
    info <- .summarizeAboveLimit(above, matRaw)
    layerTxt <- .publicLayerPhrase(layerName, cap = TRUE)
    headTxt <- if (info$otherCells == 0L) {
        sprintf(
            "%s has %s: %s.", layerTxt, .aboveLimitCountText(info),
            .formatExamples(info$features)
        )
    } else {
        sprintf(
            "%s has missing values in %d feature(s), including %s: %s.",
            layerTxt, nMiss, .aboveLimitCountText(info),
            .formatExamples(info$features)
        )
    }
    whyTxt <- if (info$otherCells == 0L) {
        paste(
            "MastroLab never fills values above the upper limit, so these",
            "cells stay empty even after `imputeMissing()`, and supervised",
            "modeling needs complete values."
        )
    } else {
        sprintf(
            paste(
                "MastroLab never fills values above the upper limit, so",
                "`imputeMissing(x)` fills only the other %d missing value(s)",
                "and leaves the above-limit cell(s) empty; supervised",
                "modeling needs complete values."
            ),
            info$otherCells
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(headTxt),
            "x" = .cliLiteral(whyTxt),
            "i" = .cliLiteral(
                .supervisedAboveLimitAdvice(matRaw, info, grpFac, block, x = x)
            )
        ),
        class = "mastro_error_requirement"
    )
}

.extractCompleteFeatures <- function(
    x, layerName, mask, grpFac, posClass, block = NULL
) {
    actF <- .activeFeatures(x)
    matRaw <- as.matrix(SummarizedExperiment::assay(
        x, layerName
    )[actF, mask, drop = FALSE])
    if (any(!is.finite(matRaw))) {
        nMiss <- sum(MatrixGenerics::rowAnyNAs(matRaw))
        above <- .aboveLimitMask(x, layerName, actF, mask)
        if (!is.null(above)) {
            .abortSupervisedAboveLimit(
                layerName, matRaw, above, grpFac, block, nMiss, x = x
            )
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Layer \"%s\" has missing values in %d feature(s).",
                    layerName, nMiss
                )),
                "i" = "Run `imputeMissing(x)` before supervised modeling."
            ),
            class = "mastro_error_requirement"
        )
    }
    sds <- MatrixGenerics::rowSds(matRaw)
    keepFeat <- is.finite(sds) & (sds > 1e-12)
    if (sum(keepFeat) < 2L) {
        .mastroAbort(
            "At least 2 positive-variance features are required.",
            class = "mastro_error_requirement"
        )
    }
    warns <- character()
    if (!all(keepFeat)) {
        msg <- sprintf(
            "Skipped %d constant feature(s) in supervised model.",
            sum(!keepFeat)
        )
        .mastroWarn(.cliLiteral(msg), class = "mastro_warning_input")
        warns <- c(warns, msg)
    }
    list(
        mat = matRaw[keepFeat, , drop = FALSE],
        actF = actF, keepFeat = keepFeat, mask = mask,
        sampleIds = colnames(x)[mask], yFac = grpFac,
        posClass = posClass, warnings = warns
    )
}

.scaleFoldMatrices <- function(mat, trIdx, teIdx, scaling) {
    trSub <- mat[, trIdx, drop = FALSE]
    teSub <- mat[, teIdx, drop = FALSE]
    cen <- MatrixGenerics::rowMeans2(trSub)
    if (identical(scaling, "none") || identical(scaling, "center")) {
        return(list(tr = t(trSub - cen), te = t(teSub - cen)))
    }
    if (identical(scaling, "range")) {
        sp <- MatrixGenerics::rowMaxs(trSub) - MatrixGenerics::rowMins(trSub)
    } else {
        sds <- MatrixGenerics::rowSds(trSub)
        sp <- if (identical(scaling, "pareto")) sqrt(sds) else sds
    }
    sp[!is.finite(sp) | sp <= 1e-12] <- 1
    list(tr = t((trSub - cen) / sp), te = t((teSub - cen) / sp))
}

.aurocFromScores <- function(y01, score) {
    n1 <- sum(y01 == 1)
    n0 <- sum(y01 == 0)
    if (n1 == 0L || n0 == 0L) {
        return(0.5)
    }
    r <- rank(score, ties.method = "average")
    (sum(r[y01 == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
}

.computeFoldDiagMetrics <- function(yFac, posClass, yHatMat) {
    lvls <- levels(yFac)
    if (length(lvls) == 2L) {
        y01 <- as.numeric(yFac == posClass)
        yhat <- as.numeric(yHatMat[, 1L])
        tss <- sum((y01 - mean(y01))^2)
        q2 <- 1 - sum((y01 - yhat)^2) / tss
        clampedErr <- ifelse(
            (y01 == 1 & yhat > 1) | (y01 == 0 & yhat < 0), 0, y01 - yhat
        )
        dq2 <- 1 - sum(clampedErr^2) / tss
        auc <- .aurocFromScores(y01, yhat)
        predCls <- ifelse(yhat >= 0.5, posClass, setdiff(lvls, posClass)[1L])
        rec1 <- mean(predCls[y01 == 1] == posClass)
        rec0 <- mean(predCls[y01 == 0] != posClass)
        ber <- 1 - 0.5 * (rec1 + rec0)
        return(c(Q2 = q2, DQ2 = dq2, AUROC = auc, BER = ber))
    }
    y01Mat <- vapply(
        lvls, function(lv) as.numeric(yFac == lv), numeric(length(yFac))
    )
    tss <- sum(sweep(y01Mat, 2L, colMeans(y01Mat), "-")^2)
    q2 <- 1 - sum((y01Mat - yHatMat)^2) / tss
    clampErr <- ifelse(
        (y01Mat == 1 & yHatMat > 1) | (y01Mat == 0 & yHatMat < 0),
        0, y01Mat - yHatMat
    )
    dq2 <- 1 - sum(clampErr^2) / tss
    aucs <- vapply(
        seq_along(lvls),
        function(j) .aurocFromScores(y01Mat[, j], yHatMat[, j]),
        numeric(1)
    )
    predCls <- lvls[max.col(yHatMat, ties.method = "first")]
    recalls <- vapply(
        lvls, function(lv) mean(predCls[yFac == lv] == lv), numeric(1)
    )
    c(Q2 = q2, DQ2 = dq2, AUROC = mean(aucs), BER = 1 - mean(recalls))
}

.fastNipalsPred <- function(xTr, xTe, yFac, posClass, predI, orthoI) {
    if (nlevels(yFac) == 2L) {
        ytr <- as.numeric(yFac == posClass)
        if (orthoI >= 1L) {
            return(.fastBinaryOPLS(xTr, xTe, ytr, orthoI))
        }
        return(.fastBinaryPLS(xTr, xTe, ytr, predI))
    }
    .fastMultiPLS2(xTr, xTe, yFac, predI)
}

.canFitFoldPLS <- function(xTr, ys = 1) {
    nrow(xTr) >= 2L && ncol(xTr) >= 1L && is.finite(ys) && ys > 1e-12
}

.fastBinaryPLS <- function(xTr, xTe, ytr, predI) {
    ym <- mean(ytr)
    ys <- stats::sd(ytr)
    if (!.canFitFoldPLS(xTr, ys)) {
        return(list(
            yhat = matrix(ym, nrow(xTe), 1L),
            score1 = rep(0, nrow(xTe)),
            w1 = rep(0, ncol(xTr))
        ))
    }
    yk <- (ytr - ym) / ys
    xK <- xTr
    k <- min(predI, max(1L, nrow(xTr) - 2L), ncol(xTr))
    wMat <- matrix(0, ncol(xTr), k)
    pMat <- matrix(0, ncol(xTr), k)
    cVec <- numeric(k)
    for (h in seq_len(k)) {
        w <- as.numeric(crossprod(xK, yk) / sum(yk^2))
        wn <- sqrt(sum(w^2))
        if (wn <= 1e-14) break
        w <- w / wn
        th <- as.numeric(xK %*% w)
        tt <- sum(th^2)
        if (tt <= 1e-14) break
        ch <- sum(yk * th) / tt
        ph <- as.numeric(crossprod(xK, th) / tt)
        xK <- xK - tcrossprod(th, ph)
        yk <- yk - th * ch
        wMat[, h] <- w
        pMat[, h] <- ph
        cVec[h] <- ch
    }
    wStar <- wMat %*% solve(crossprod(pMat, wMat) + diag(1e-12, k))
    bVec <- as.numeric(wStar %*% cVec) * ys
    list(
        yhat = matrix(as.numeric(ym + xTe %*% bVec), ncol = 1L),
        score1 = as.numeric(xTe %*% wMat[, 1L]),
        w1 = wMat[, 1L]
    )
}

.fastBinaryOPLS <- function(xTr, xTe, ytr, orthoI) {
    ym <- mean(ytr)
    ys <- stats::sd(ytr)
    if (!is.finite(ys) || ys <= 1e-12) {
        return(list(
            yhat = matrix(ym, nrow(xTe), 1L),
            score1 = rep(0, nrow(xTe)),
            w1 = rep(0, ncol(xTr))
        ))
    }
    yk <- (ytr - ym) / ys
    xK <- xTr
    w <- as.numeric(crossprod(xK, yk) / sum(yk^2))
    w <- w / max(1e-14, sqrt(sum(w^2)))
    ko <- min(orthoI, max(1L, nrow(xTr) - 3L), ncol(xTr) - 1L)
    wOrtho <- matrix(0, ncol(xTr), ko)
    pOrtho <- matrix(0, ncol(xTr), ko)
    for (o in seq_len(ko)) {
        th <- as.numeric(xK %*% w)
        ph <- as.numeric(crossprod(xK, th) / max(1e-14, sum(th^2)))
        wo <- ph - sum(w * ph) * w
        won <- sqrt(sum(wo^2))
        if (won <= 1e-14) break
        wo <- wo / won
        to <- as.numeric(xK %*% wo)
        po <- as.numeric(crossprod(xK, to) / max(1e-14, sum(to^2)))
        xK <- xK - tcrossprod(to, po)
        wOrtho[, o] <- wo
        pOrtho[, o] <- po
    }
    tp <- as.numeric(xK %*% w)
    cp <- sum(yk * tp) / max(1e-14, sum(tp^2))
    xKo <- xTe
    for (o in seq_len(ko)) {
        toNew <- as.numeric(xKo %*% wOrtho[, o])
        xKo <- xKo - tcrossprod(toNew, pOrtho[, o])
    }
    tpNew <- as.numeric(xKo %*% w)
    list(yhat = matrix(ym + tpNew * cp * ys, ncol = 1L), score1 = tpNew, w1 = w)
}

## Convergence tolerance of the internal PLS2 NIPALS iteration
## (`.fastMultiPLS2()`), and the numerical tie tolerance derived from it for
## permutation p-value comparisons (`100 * .nipalsConvTol = 1e-5`).
## Class renamings of equal-sized classes in K >= 3 PLS2 agree up to NIPALS
## convergence (empirically up to ~2e-6 in Q2/DQ2); binary PLS/OPLS mirror
## swaps can differ by ~1e-16. Counting permuted statistics within `.permTieTol`
## preserves exact renaming ties across Q2, DQ2, AUROC, and BER alike.
.nipalsConvTol <- 1e-7
.permTieTol <- 100 * .nipalsConvTol

.initMultiPLSU <- function(xK, yK) {
    xy <- crossprod(xK, yK)
    if (sum(xy^2) <= 1e-24) {
        return(yK[, which.max(colSums(yK^2))])
    }
    ev <- eigen(crossprod(xy), symmetric = TRUE)$vectors[, 1L]
    as.numeric(yK %*% ev)
}

.fastMultiPLS2 <- function(xTr, xTe, yFac, predI) {
    lvls <- levels(yFac)
    if (!.canFitFoldPLS(xTr)) {
        ym <- vapply(lvls, function(lv) mean(yFac == lv), numeric(1L))
        ym[!is.finite(ym)] <- 0
        return(list(
            yhat = matrix(
                rep(ym, each = nrow(xTe)),
                nrow = nrow(xTe), ncol = length(lvls)
            ),
            score1 = rep(0, nrow(xTe)),
            w1 = rep(0, ncol(xTr))
        ))
    }
    yTr <- vapply(
        lvls, function(lv) as.numeric(yFac == lv), numeric(length(yFac))
    )
    ym <- colMeans(yTr)
    ys <- apply(yTr, 2L, stats::sd)
    ys[!is.finite(ys) | ys <= 1e-12] <- 1
    yK <- sweep(sweep(yTr, 2L, ym, "-"), 2L, ys, "/")
    xK <- xTr
    k <- min(predI, max(1L, nrow(xTr) - 2L), ncol(xTr))
    wMat <- matrix(0, ncol(xTr), k)
    pMat <- matrix(0, ncol(xTr), k)
    cMat <- matrix(0, length(lvls), k)
    for (h in seq_len(k)) {
        u <- .initMultiPLSU(xK, yK)
        th <- rep(0, nrow(xK))
        for (it in seq_len(40L)) {
            tOld <- th
            w <- as.numeric(crossprod(xK, u) / max(1e-14, sum(u^2)))
            w <- w / max(1e-14, sqrt(sum(w^2)))
            th <- as.numeric(xK %*% w)
            ch <- as.numeric(crossprod(yK, th) / max(1e-14, sum(th^2)))
            u <- as.numeric(yK %*% ch / max(1e-14, sum(ch^2)))
            if (sqrt(sum((th - tOld)^2)) < .nipalsConvTol) break
        }
        ph <- as.numeric(crossprod(xK, th) / max(1e-14, sum(th^2)))
        xK <- xK - tcrossprod(th, ph)
        yK <- yK - tcrossprod(th, ch)
        wMat[, h] <- w
        pMat[, h] <- ph
        cMat[, h] <- ch
    }
    wStar <- wMat %*% solve(crossprod(pMat, wMat) + diag(1e-12, k))
    bMat <- sweep(wStar %*% t(cMat), 2L, ys, "*")
    yHat <- sweep(xTe %*% bMat, 2L, ym, "+")
    list(yhat = yHat, score1 = as.numeric(xTe %*% wMat[, 1L]), w1 = wMat[, 1L])
}

.makeStratifiedFolds <- function(yFac, nFolds) {
    folds <- integer(length(yFac))
    for (lv in levels(yFac)) {
        idx <- which(yFac == lv)
        shuf <- idx[sample.int(length(idx))]
        folds[shuf] <- rep(seq_len(nFolds), length.out = length(idx))
    }
    folds
}

.makeBlockFolds <- function(yFac, nFolds, blockInfo = NULL) {
    if (is.null(blockInfo) || identical(blockInfo$design, "none")) {
        return(.makeStratifiedFolds(yFac, nFolds))
    }
    uBlk <- blockInfo$unitLevels
    if (identical(blockInfo$design, "betweenSubject")) {
        yBlk <- factor(
            vapply(uBlk, function(b) {
                as.character(yFac[blockInfo$ids == b][1L])
            }, character(1)),
            levels = levels(yFac)
        )
        blkFolds <- .makeStratifiedFolds(yBlk, nFolds)
        return(blkFolds[match(blockInfo$ids, uBlk)])
    }
    blkFolds <- .makeWithinBlockFolds(yFac, nFolds, blockInfo)
    blkFolds[match(blockInfo$ids, uBlk)]
}

## Active sample counts per block and class of a within-subject design: an
## integer matrix, blocks (in `blockInfo$unitLevels` order) by classes.
.blockClassCounts <- function(yFac, blockInfo) {
    tab <- table(
        factor(blockInfo$ids, levels = blockInfo$unitLevels), droplevels(yFac)
    )
    unclass(tab)
}

## Classes measured in each block of a within-subject design: a logical
## matrix, blocks (in `blockInfo$unitLevels` order) by the classes present.
.blockClassSupport <- function(yFac, blockInfo) {
    .blockClassCounts(yFac, blockInfo) > 0L
}

## TRUE when each of the `k` folds holds a block and leaving out any one
## fold keeps every class in the training blocks, i.e. the blocks of every
## class lie in at least two folds (avoiding placements such as three
## subjects measured under AB, AC and BC all falling into one fold).
.blockFoldsValid <- function(blkFolds, support, k) {
    if (any(tabulate(blkFolds, k) == 0L)) {
        return(FALSE)
    }
    spread <- apply(support, 2L, function(s) length(unique(blkFolds[s])))
    all(spread >= 2L)
}

## Blocks holding the classes measured in the fewest blocks come first;
## `tie` orders blocks of equal rank.
.rareFirstOrder <- function(support, tie) {
    rare <- colSums(support)
    key <- apply(support, 1L, function(s) min(rare[s]))
    order(key, tie)
}

## TRUE when every class has placed blocks in at least two folds.
.classesSpread <- function(folds, support) {
    all(apply(support, 2L, function(s) {
        f <- folds[s]
        length(unique(f[f > 0L])) >= 2L
    }))
}

## FALSE when the placement so far cannot be completed: a class whose
## blocks are all placed lies in one fold, or more folds are empty than
## blocks are left.
.placementPossible <- function(folds, support, k) {
    if (sum(tabulate(folds, k) == 0L) > sum(folds == 0L)) {
        return(FALSE)
    }
    stuck <- apply(support, 2L, function(s) {
        f <- folds[s]
        all(f > 0L) && length(unique(f)) < 2L
    })
    !any(stuck)
}

## Folds a block may go to: one already used or the next empty one (fold
## labels are interchangeable), the fold with the fewest blocks first.
.candidateFolds <- function(folds, k) {
    cand <- seq_len(min(k, max(folds) + 1L))
    cand[order(tabulate(folds, k)[cand], cand)]
}

## Once every class is spread, the blocks left only have to fill the empty
## folds; the rest go to the fold with the fewest blocks.
.fillRemainingBlocks <- function(pos, ord, k, st) {
    left <- ord[seq_along(ord) >= pos]
    empty <- which(tabulate(st$folds, k) == 0L)
    if (length(empty) > length(left)) {
        return(FALSE)
    }
    for (b in left) {
        sizes <- tabulate(st$folds, k)
        st$folds[b] <- which.min(sizes)
    }
    TRUE
}

.placeNextBlock <- function(pos, ord, support, k, st, maxSteps) {
    if (.classesSpread(st$folds, support)) {
        return(.fillRemainingBlocks(pos, ord, k, st))
    }
    if (pos > length(ord)) {
        return(FALSE)
    }
    st$steps <- st$steps + 1
    if (st$steps > maxSteps) {
        return(NA)
    }
    for (f in .candidateFolds(st$folds, k)) {
        res <- .tryBlockInFold(ord[pos], f, pos, ord, support, k, st, maxSteps)
        if (!isFALSE(res)) {
            return(res)
        }
    }
    st$folds[ord[pos]] <- 0L
    FALSE
}

## Places block `b` in fold `f` and goes on with the next block; FALSE when
## the placement cannot be completed.
.tryBlockInFold <- function(b, f, pos, ord, support, k, st, maxSteps) {
    st$folds[b] <- f
    if (!.placementPossible(st$folds, support, k)) {
        return(FALSE)
    }
    .placeNextBlock(pos + 1L, ord, support, k, st, maxSteps)
}

## Placements the search below tries before it gives up (nothing proven).
.blockFoldSearchSteps <- 200000L

## Exhaustive search for a placement of whole blocks in `k` folds that
## `.blockFoldsValid()` accepts, blocks tried in `ord`. `status` is
## "found" (with `folds`), "none" (no such placement exists) or "limit"
## (more than `maxSteps` placements tried; nothing proven).
.searchBlockFolds <- function(
    support, k, ord, maxSteps = .blockFoldSearchSteps
) {
    st <- new.env(parent = emptyenv())
    st$folds <- integer(nrow(support))
    st$steps <- 0
    res <- .placeNextBlock(1L, ord, support, k, st, maxSteps)
    status <- if (isTRUE(res)) "found" else if (is.na(res)) "limit" else "none"
    list(status = status, folds = if (isTRUE(res)) st$folds)
}

.abortSingleBlockClasses <- function(support, block, counts = NULL) {
    one <- colnames(support)[colSums(support) < 2L]
    where <- vapply(one, function(cl) {
        sprintf("\"%s\" (block \"%s\")", cl, rownames(support)[support[, cl]])
    }, character(1))
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Grouped cross-validation by `%s` needs every class in",
                    "at least 2 blocks."
                ),
                block
            )),
            "x" = .cliLiteral(sprintf(
                paste(
                    "Measured in one block only: %s. With that block held",
                    "out, no sample of the class is left to train on."
                ),
                paste(where, collapse = ", ")
            )),
            .singleBlockAdvice(support, counts)
        ),
        class = "mastro_error_requirement"
    )
}

## Advice for each class measured in only one block, offering only options
## valid for the design: leaving the class out keeps its block when the block
## holds two or more classes measured in other blocks too; leaving the block
## out works only when at least 2 blocks remain in total, every other class
## of the block stays in at least 2 blocks (measured in >= 3), and every
## surviving class keeps at least 3 active study samples. One "i" line per
## class.
.singleBlockAdvice <- function(support, counts = NULL) {
    nBlk <- colSums(support)
    one <- colnames(support)[nBlk < 2L]
    fewBlocks <- nrow(support) <= 2L
    advice <- vapply(one, function(cl) {
        blk <- rownames(support)[support[, cl]]
        kept <- colnames(support)[support[blk, ] & nBlk >= 2L]
        tooSmall <- character()
        if (!is.null(counts) && length(kept) > 0L) {
            rem <- colSums(counts[rownames(counts) != blk, , drop = FALSE])
            tooSmall <- kept[rem[kept] < 3L]
        }
        .singleBlockWayOut(
            cl, blk, kept, kept[nBlk[kept] < 3L], fewBlocks, tooSmall
        )
    }, character(1))
    stats::setNames(advice, rep("i", length(advice)))
}

.leaveBlockReason <- function(thin, fewBlocks, tooSmall) {
    if (fewBlocks) {
        return("fewer than 2 blocks in total")
    }
    if (length(thin) > 0L && identical(thin, tooSmall)) {
        return(sprintf(
            "%s in one block only and with fewer than 3 active samples",
            paste0("\"", thin, "\"", collapse = ", ")
        ))
    }
    parts <- character()
    if (length(thin) > 0L) {
        parts <- c(
            parts,
            sprintf(
                "%s in one block only",
                paste0("\"", thin, "\"", collapse = ", ")
            )
        )
    }
    if (length(tooSmall) > 0L) {
        parts <- c(
            parts,
            sprintf(
                "%s with fewer than 3 active samples",
                paste0("\"", tooSmall, "\"", collapse = ", ")
            )
        )
    }
    paste(parts, collapse = " and ")
}

.singleBlockWayOut <- function(
    cl, blk, kept, thin, fewBlocks = FALSE, tooSmall = character()
) {
    what <- .cliLiteral(sprintf("\"%s\" (block \"%s\"): ", cl, blk))
    blkLit <- .cliLiteral(blk)
    exclude <- "(exclude its samples with {.fn filterSamples})"
    if (length(kept) >= 2L) {
        return(sprintf(
            "%sleave the class out %s or measure it in more blocks.",
            what, exclude
        ))
    }
    if (!fewBlocks && length(thin) == 0L && length(tooSmall) == 0L) {
        return(sprintf(
            paste0(
                "%smeasure the class in more blocks, or leave block \"%s\" ",
                "out %s."
            ),
            what, blkLit, exclude
        ))
    }
    sprintf(
        paste0(
            "%smeasure the class in more blocks; leaving block \"%s\" out ",
            "would leave %s."
        ),
        what, blkLit, .cliLiteral(.leaveBlockReason(thin, fewBlocks, tooSmall))
    )
}

## The headline and the reason of the refusal: "none" when no placement
## exists, "limit" when the search stopped at its step limit without
## finding one, which does not prove no placement exists.
.noPlacementWords <- function(nBlocks, block, k, status) {
    if (identical(status, "none")) {
        return(c(
            head = sprintf(
                paste(
                    "The %d blocks of `%s` cannot be placed in %d folds with",
                    "every class in every training set."
                ),
                nBlocks, block, k
            ),
            why = paste(
                "No placement exists: one fold would hold every block of a",
                "class."
            )
        ))
    }
    c(
        head = sprintf(
            paste(
                "No placement of the %d blocks of `%s` in %d folds with every",
                "class in every training set was found."
            ),
            nBlocks, block, k
        ),
        why = sprintf(
            paste(
                "The search stopped after %d steps without finding one; that",
                "does not show that none exists."
            ),
            .blockFoldSearchSteps
        )
    )
}

.abortNoFoldPlacement <- function(support, k, block, status) {
    nBlk <- sort(colSums(support))
    fewest <- utils::head(nBlk, 3L)
    words <- .noPlacementWords(nrow(support), block, k, status)
    .mastroAbort(
        c(
            .cliLiteral(words[["head"]]),
            "x" = .cliLiteral(sprintf(
                "%s Classes in the fewest blocks: %s.",
                words[["why"]],
                paste(
                    sprintf("\"%s\" (%d)", names(fewest), fewest),
                    collapse = ", "
                )
            )),
            "i" = sprintf(
                paste(
                    "Use `nFolds = %dL` (one block per fold), which keeps",
                    "every class in every training set."
                ),
                nrow(support)
            )
        ),
        class = "mastro_error_requirement"
    )
}

## Refuses, once and before any fold is drawn, a within-subject design whose
## blocks cannot be placed in `k` folds with every class in every training
## set: a class measured in one block only, or no placement in `k` folds.
## Deterministic: draws no random numbers.
.checkWithinBlockFolds <- function(yFac, blockInfo, k) {
    counts <- .blockClassCounts(yFac, blockInfo)
    support <- counts > 0L
    if (any(colSums(support) < 2L)) {
        .abortSingleBlockClasses(support, blockInfo$block, counts)
    }
    if (k >= nrow(support)) {
        return(invisible(NULL))
    }
    ord <- .rareFirstOrder(support, seq_len(nrow(support)))
    res <- .searchBlockFolds(support, k, ord)
    if (!identical(res$status, "found")) {
        .abortNoFoldPlacement(support, k, blockInfo$block, res$status)
    }
    invisible(NULL)
}

## Within-subject folds: the stratified draw is kept when valid; otherwise
## whole blocks are placed by the search, in a random order and with random
## fold labels. `.resolveSupervisedKUse()` has already refused a design with
## no valid placement.
.makeWithinBlockFolds <- function(yFac, nFolds, blockInfo) {
    blkFolds <- .makeStratifiedFolds(blockInfo$unitClass, nFolds)
    support <- .blockClassSupport(yFac, blockInfo)
    if (.blockFoldsValid(blkFolds, support, nFolds)) {
        return(blkFolds)
    }
    ord <- .rareFirstOrder(support, sample.int(nrow(support)))
    res <- .searchBlockFolds(support, nFolds, ord)
    if (!identical(res$status, "found")) {
        .abortNoFoldPlacement(support, nFolds, blockInfo$block, res$status)
    }
    sample.int(nFolds)[res$folds]
}

## Permutations respect the design read from the data, treating the specimen
## as the exchangeable unit. A nested design (every block holds one class,
## e.g. replicate injections of a specimen) permutes one label per block
## across blocks, and every row of a block gets its block's label; a paired
## or crossover design (the class varies inside blocks) shuffles labels
## within each block (only exchangeable units are permuted; Winkler et al.
## 2014, doi:10.1016/j.neuroimage.2014.01.060).
.permuteSupervisedLabels <- function(yFac, blockInfo = NULL) {
    if (is.null(blockInfo) || identical(blockInfo$design, "none")) {
        return(yFac[sample.int(length(yFac))])
    }
    uBlk <- blockInfo$unitLevels
    if (identical(blockInfo$design, "betweenSubject")) {
        yBlkP <- blockInfo$unitClass[sample.int(length(blockInfo$unitClass))]
        return(yBlkP[match(blockInfo$ids, uBlk)])
    }
    if (isTRUE(blockInfo$repeatedCells)) {
        return(.permuteWholeCells(yFac, blockInfo))
    }
    yOut <- yFac
    for (b in uBlk) {
        idx <- which(blockInfo$ids == b)
        yOut[idx] <- yFac[idx[sample.int(length(idx))]]
    }
    yOut
}

## A paired or crossover design with repeated injections: a specimen is one
## cell (block, class). The labels of a block's cells are permuted among its
## cells, and every row of a cell gets its cell's label.
.permuteWholeCells <- function(yFac, blockInfo) {
    yOut <- yFac
    for (b in blockInfo$unitLevels) {
        idx <- which(blockInfo$ids == b)
        cls <- yFac[idx]
        cells <- unique(cls)
        yOut[idx] <- cells[sample.int(length(cells))][match(cls, cells)]
    }
    yOut
}

## TRUE for a nested design (every block holds one class) in which some
## block holds more than one row: replicate injections of a specimen.
.hasRepeatedNestedRows <- function(blockInfo) {
    !is.null(blockInfo) && identical(blockInfo$design, "betweenSubject") &&
        anyDuplicated(blockInfo$ids) > 0L
}

## Number of distinct assignments of the classes to whole blocks, for
## `counts` blocks per class: the multinomial coefficient.
.distinctBlockAssignments <- function(counts) {
    left <- sum(counts)
    m <- 1
    for (n in counts) {
        m <- m * choose(left, n)
        left <- left - n
    }
    m
}

## Assignments that give the observed statistics with the same folds: the
## observed one and every global renaming of classes holding equally many
## blocks/samples (its mirror image for two equal classes, K! for K equal
## classes, or prod(m_s!) where m_s is the multiplicity of each class size).
## Under `.permTieTol`, these class renamings tie the observed Q2, DQ2,
## AUROC, and BER.
.equivalentBlockAssignments <- function(counts) {
    prod(factorial(as.integer(table(counts))))
}

## Number of global class renamings that preserve every block's class set in a
## paired or crossover design: a class permutation maps every block's class set
## onto itself iff it only permutes classes with the same block-presence
## signature (factorial(K) when every block holds all K classes).
.equivalentPairedAssignments <- function(blockInfo, yFac) {
    support <- .blockClassSupport(yFac, blockInfo)
    sigs <- apply(
        support, 2L, function(col) paste(which(col), collapse = ",")
    )
    prod(factorial(as.integer(table(sigs))))
}

## TRUE for any paired or crossover design (`withinSubject`): every block holds
## at least two classes, and permutations move whole cells within their block
## (one row per cell when `repeatedCells` is FALSE).
.isPairedDesign <- function(blockInfo) {
    !is.null(blockInfo) && identical(blockInfo$design, "withinSubject")
}

## Number of distinct arrangements of the cells' classes within the blocks
## of a paired or crossover design: the cells of a block hold distinct
## classes, so a block of c cells has c! arrangements (2^n for two classes
## and n blocks).
.distinctCellArrangements <- function(blockInfo, yFac) {
    nCells <- vapply(blockInfo$unitLevels, function(b) {
        length(unique(as.character(yFac[blockInfo$ids == b])))
    }, integer(1))
    prod(factorial(nCells))
}

## TRUE for an unblocked design (no blocking column supplied): every row is
## an independent sample and permutations shuffle labels across all samples.
.isUnblockedDesign <- function(blockInfo) {
    is.null(blockInfo) || identical(blockInfo$design, "none")
}

## With few samples or blocks, unblocked label permutations, whole-block
## permutations (nested design) or within-block arrangements of cells
## (paired or crossover design, whether one or several rows per cell) give
## few distinct relabelings (M), and k of them give the observed statistics,
## so an exact permutation test over them cannot give a p-value below k / M.
## The stored p-values are estimated from random relabelings, each with its
## own random folds, and can fall below it; that is not more evidence.
## Reported (NULL otherwise) for unblocked designs, nested designs
## (whether one or several rows per block), and paired or crossover designs
## when k / M is above the floor the number of permutations sets,
## 1 / (nPerm + 1). In a paired design
## with two classes every block holds both, so the mirror image (the classes
## swapped in every block) is also one of the arrangements (k = 2).
.permutationLimit <- function(blockInfo, nPerm, yFac) {
    if (nPerm < 1L) {
        return(NULL)
    }
    if (!is.null(blockInfo) && identical(blockInfo$design, "betweenSubject")) {
        counts <- as.integer(table(droplevels(blockInfo$unitClass)))
        m <- .distinctBlockAssignments(counts)
        k <- .equivalentBlockAssignments(counts)
    } else if (.isPairedDesign(blockInfo) && !is.null(yFac)) {
        m <- .distinctCellArrangements(blockInfo, yFac)
        k <- .equivalentPairedAssignments(blockInfo, yFac)
    } else if (.isUnblockedDesign(blockInfo) && !is.null(yFac)) {
        counts <- as.integer(table(droplevels(as.factor(yFac))))
        m <- .distinctBlockAssignments(counts)
        k <- .equivalentBlockAssignments(counts)
    } else {
        return(NULL)
    }
    if (k / m <= 1 / (nPerm + 1)) {
        return(NULL)
    }
    list(nDistinctPermutations = m, nEquivalent = k, minAttainableP = k / m)
}

## Shared sentence on the permutation floor used by messages, warnings, and
## print(): an exact permutation test cannot give a p-value below k / M (it
## can give k / M itself), so none at or below 0.05 when k / M is above 0.05;
## a stored p-value below k / M (`pValues`: pQ2, pDQ2, pAUROC, pBER) is named
## in the same sentence as coming from the random folds. `design`
## "withinSubject" names the arrangements of cells within blocks (paired
## design); "none" names assignments of the classes to the samples (unblocked
## design).
.permutationLimitText <- function(
    lim, block, pValues = NULL, design = NULL
) {
    paired <- identical(design, "withinSubject")
    unblocked <- identical(design, "none")
    nM <- format(lim$nDistinctPermutations, big.mark = ",")
    same <- if (lim$nEquivalent == 2) {
        sprintf(
            paste(
                " and %s of them (the observed one and its mirror image, the",
                "two classes swapped%s) give the observed statistics,"
            ),
            format(lim$nEquivalent), if (paired) " in every block" else ""
        )
    } else if (lim$nEquivalent > 2) {
        sprintf(
            paste(
                " and %s of them (the observed one and the class renamings",
                "that preserve the design%s) give the observed statistics,"
            ),
            format(lim$nEquivalent), if (paired) " in every block" else ""
        )
    } else {
        ","
    }
    at05 <- if (lim$minAttainableP > 0.05) {
        ", and so cannot give a p-value at or below 0.05"
    } else {
        ""
    }
    blkTxt <- if (is.null(block)) "" else sprintf(" of `%s`", block)
    what <- if (paired) {
        "arrangements of the classes among the cells within the blocks"
    } else if (unblocked) {
        "assignments of the classes to the samples"
    } else {
        "assignments of the classes to whole blocks"
    }
    sprintf(
        paste(
            "Only %s distinct %s%s exist%s so an exact permutation test cannot",
            "give a p-value below %.3g (%s / %s)%s%s."
        ),
        nM, what, blkTxt, same, lim$minAttainableP, format(lim$nEquivalent),
        nM, at05, .belowFloorText(lim, pValues)
    )
}

## The clause naming the stored p-values below the floor, as coming from
## the random folds and not evidence at that level; "" when none is.
.belowFloorText <- function(lim, pValues) {
    nms <- c(
        pQ2 = "p(Q2)", pDQ2 = "p(DQ2)", pAUROC = "p(AUROC)", pBER = "p(BER)"
    )
    p <- vapply(names(nms), function(nm) {
        if (nm %in% names(pValues)) {
            as.numeric(pValues[[nm]])[1L]
        } else {
            NA_real_
        }
    }, numeric(1))
    below <- !is.na(p) & p < lim$minAttainableP
    if (!any(below)) {
        return("")
    }
    items <- sprintf("%s = %.3g", nms[below], p[below])
    n <- length(items)
    listed <- if (n == 1L) {
        items
    } else {
        paste(paste(items[-n], collapse = ", "), "and", items[n])
    }
    sprintf(
        "; the stored %s, below it, %s from the random folds and %s not %s",
        listed, if (n == 1L) "comes" else "come", if (n == 1L) "is" else "are",
        "evidence at that level"
    )
}

.evalSupervisedCV <- function(
    mat, yFac, posClass, predI, orthoI, scaling, foldSets,
    wRef = NULL, collectVIP = FALSE
) {
    nS <- ncol(mat)
    nRep <- length(foldSets)
    kCol <- if (nlevels(yFac) == 2L) 1L else nlevels(yFac)
    repMetrics <- matrix(
        0, nrow = nRep, ncol = 4L,
        dimnames = list(NULL, c("Q2", "DQ2", "AUROC", "BER"))
    )
    yhatAcc <- matrix(0, nrow = nS, ncol = kCol)
    scoreAcc <- numeric(nS)
    vipCols <- list()

    for (r in seq_len(nRep)) {
        folds <- foldSets[[r]]
        yhatRep <- matrix(0, nrow = nS, ncol = kCol)
        scoreRep <- numeric(nS)
        for (f in seq_len(max(folds))) {
            te <- which(folds == f)
            tr <- which(folds != f)
            sc <- .scaleFoldMatrices(mat, tr, te, scaling)
            pr <- .fastNipalsPred(
                sc$tr, sc$te, yFac[tr], posClass, predI, orthoI
            )
            yhatRep[te, ] <- pr$yhat
            sgn <- if (!is.null(wRef) && sum(pr$w1 * wRef) < 0) -1 else 1
            scoreRep[te] <- pr$score1 * sgn
            if (isTRUE(collectVIP)) {
                vipCols[[length(vipCols) + 1L]] <- .foldRoplsVIP(
                    sc$tr, yFac[tr], predI, orthoI
                )
            }
        }
        repMetrics[r, ] <- .computeFoldDiagMetrics(yFac, posClass, yhatRep)
        yhatAcc <- yhatAcc + yhatRep / nRep
        scoreAcc <- scoreAcc + scoreRep / nRep
    }
    list(
        meanMetrics = colMeans(repMetrics),
        sdMetrics = apply(repMetrics, 2L, stats::sd),
        yhatMean = yhatAcc, cvScore1 = scoreAcc,
        vipMatrix = if (length(vipCols) > 0L) do.call(cbind, vipCols) else NULL
    )
}

## Places a named ropls result (a vector, or the rows of a matrix) on the full
## feature set by name. ropls drops variables whose variance in the fitted data
## is ~0 and returns shorter results; positions therefore do not identify
## features, names do. Features ropls dropped get `fill`.
.alignToFeatures <- function(values, featNames, fill = NA_real_) {
    if (is.null(values)) {
        return(NULL)
    }
    if (is.matrix(values)) {
        out <- matrix(
            fill, nrow = length(featNames), ncol = ncol(values),
            dimnames = list(featNames, colnames(values))
        )
        out[rownames(values), ] <- values
        return(out)
    }
    out <- stats::setNames(rep(fill, length(featNames)), featNames)
    out[names(values)] <- values
    out
}

## Feature names for a samples x features matrix handed to ropls; positional
## placeholders when the matrix carries none, so results can be aligned by name.
.ensureFeatureNames <- function(xMat) {
    if (is.null(colnames(xMat))) {
        colnames(xMat) <- paste0("feature", seq_len(ncol(xMat)))
    }
    xMat
}

## VIP (Wold et al. 2001, doi:10.1016/S0169-7439(01)00155-1) of one training
## fold from `ropls::opls()`, aligned by feature name: a feature ropls dropped
## because it is constant in this fold gets NA, never a neighbor's value.
.foldRoplsVIP <- function(xTr, yTr, predI, orthoI) {
    xTr <- .ensureFeatureNames(xTr)
    maxComp <- max(1L, nrow(xTr) - 3L)
    pUse <- min(predI, maxComp)
    oUse <- if (orthoI > 0L) min(orthoI, maxComp) else 0L
    fit <- tryCatch(
        .withoutWarning(ropls::opls(
            xTr, yTr, predI = pUse, orthoI = oUse, permI = 0, crossvalI = 1,
            scaleC = "center", fig.pdfC = "none", info.txtC = "none"
        ), "these variables will be removed"),
        error = function(e) NULL
    )
    vip <- if (is.null(fit)) numeric() else ropls::getVipVn(fit, orthoL = FALSE)
    .alignToFeatures(vip, colnames(xTr))
}

## One warning for everything ropls left out of the fold-wise VIP: features it
## dropped as constant in a training fold, and fold fits that failed outright.
.warnFoldVIPGaps <- function(vipMatrix) {
    if (is.null(vipMatrix) || !anyNA(vipMatrix)) {
        return(character())
    }
    failed <- colSums(!is.na(vipMatrix)) == 0L
    okPart <- vipMatrix[, !failed, drop = FALSE]
    msg <- sprintf(
        paste(
            "`ropls` removed a feature that was constant in the training",
            "fold from %d of %d feature-by-fold VIP fits (%d feature(s)",
            "affected); %d of %d fold fit(s) failed entirely."
        ),
        sum(is.na(okPart)), length(okPart),
        sum(MatrixGenerics::rowAnyNAs(okPart)), sum(failed), length(failed)
    )
    .mastroWarn(
        c(
            msg,
            "i" = paste(
                "`vipFoldMedian` and `vipPropAbove1` summarize the folds in",
                "which each feature was fitted."
            )
        ),
        class = "mastro_warning_input"
    )
    msg
}

.labelSimilarity <- function(yTrue, yPerm, posClass) {
    if (nlevels(yTrue) == 2L) {
        v0 <- as.numeric(yTrue == posClass)
        v1 <- as.numeric(yPerm == posClass)
        cVal <- stats::cor(v0, v1)
        return(if (is.finite(cVal)) abs(cVal) else 0)
    }
    mean(yTrue == yPerm)
}

.runSupervisedPermutations <- function(
    mat, yFac, posClass, predI, orthoI, scaling, nFolds, nRepeats, nPerm,
    obsMetrics, BPPARAM, blockInfo = NULL
) {
    if (nPerm < 1L) {
        pNa <- c(
            pQ2 = NA_real_, pDQ2 = NA_real_, pAUROC = NA_real_, pBER = NA_real_
        )
        return(list(pValues = pNa, permTable = data.frame()))
    }
    permInputs <- lapply(seq_len(nPerm), function(b) {
        yP <- .permuteSupervisedLabels(yFac, blockInfo)
        fSets <- replicate(
            nRepeats, .makeBlockFolds(yP, nFolds, blockInfo), simplify = FALSE
        )
        list(yPerm = yP, foldSets = fSets)
    })
    permMatList <- BiocParallel::bplapply(permInputs, function(inp) {
        cvP <- .evalSupervisedCV(
            mat, inp$yPerm, posClass, predI, orthoI, scaling, inp$foldSets
        )
        c(cvP$meanMetrics, simY = .labelSimilarity(yFac, inp$yPerm, posClass))
    }, BPPARAM = BPPARAM)
    permMat <- do.call(rbind, permMatList)
    denom <- nPerm + 1
    tol <- .permTieTol
    pVals <- c(
        pQ2 = (sum(permMat[, "Q2"] >= obsMetrics[["Q2"]] - tol) + 1) / denom,
        pDQ2 = (sum(permMat[, "DQ2"] >= obsMetrics[["DQ2"]] - tol) + 1) / denom,
        pAUROC = (
            sum(permMat[, "AUROC"] >= obsMetrics[["AUROC"]] - tol) + 1
        ) / denom,
        pBER = (sum(permMat[, "BER"] <= obsMetrics[["BER"]] + tol) + 1) / denom
    )
    list(pValues = pVals, permTable = as.data.frame(permMat))
}

## Floors reported permutation p-values at `minAttainableP` so a Monte Carlo
## estimate never falls below the smallest p-value the permutation design can
## give (`max(p, minAttainableP)`).
.floorPermutationPValues <- function(pVals, lim) {
    if (is.null(lim) || !is.finite(lim$minAttainableP)) {
        return(pVals)
    }
    floorP <- lim$minAttainableP
    out <- pVals
    ok <- !is.na(out)
    out[ok] <- pmax(out[ok], floorP)
    out
}

## The full model. `.warnRoplsDroppedFeatures()` reports the features that
## ropls removes.
.callRoplsEngine <- function(xScaled, yFac, pUse, oUse, modelType) {
    tryCatch(
        .withoutWarning(ropls::opls(
            xScaled, yFac, predI = pUse, orthoI = oUse, permI = 0,
            crossvalI = 1, scaleC = "center",
            fig.pdfC = "none", info.txtC = "none"
        ), "these variables will be removed"),
        error = function(e) {
            .mastroAbort(
                c(
                    .cliLiteral(sprintf(
                        "`ropls::opls()` failed while fitting %s.",
                        modelType
                    )),
                    "x" = .cliLiteral(conditionMessage(e))
                ),
                class = "mastro_error_backend", parent = e
            )
        }
    )
}

## Target-projection Selectivity Ratio (Rajalahti et al. 2009,
## doi:10.1016/j.chemolab.2008.08.004): ratio of predictive target-projection
## explained variance to residual variance per feature. For OPLS-DA, pass the
## predictive score `targetMat = scorePred` so orthogonal loadings do not leak
## into the target projection through `xScaled %*% coef`.
.computeSelectivityRatio <- function(xScaled, bMat, targetMat = NULL) {
    yHat <- if (is.null(targetMat)) {
        xScaled %*% bMat
    } else {
        as.matrix(targetMat)
    }
    yHat <- scale(yHat, center = TRUE, scale = FALSE)
    qrY <- qr(yHat)
    rnk <- qrY$rank
    if (rnk < 1L) {
        return(rep(0, ncol(xScaled)))
    }
    qMat <- qr.Q(qrY)[, seq_len(rnk), drop = FALSE]
    xTp <- qMat %*% crossprod(qMat, xScaled)
    ssTp <- colSums(xTp^2)
    ssRes <- colSums((xScaled - xTp)^2)
    sr <- ifelse(ssTp <= 1e-15, 0, ssTp / pmax(ssRes, 1e-12))
    as.numeric(sr)
}

## Closed-form CV-ANOVA significance test on cross-validated PRESS residuals
## (Eriksson, Trygg & Wold 2008, doi:10.1002/cem.1187). One-hot encoded
## K-class PLS-DA satisfies rowSums(Y - yHat) == 0 identically, fixing the
## independent response rank at K - 1 (1 for binary K = 2).
.computeCVAnova <- function(cvQ2, nSamples, predI, orthoI, nClasses) {
    mResp <- max(1L, as.integer(nClasses) - 1L)
    aTot <- as.integer(predI) + as.integer(orthoI)
    dfReg <- 2L * aTot * mResp
    dfRes <- mResp * (as.integer(nSamples) - 1L - 2L * aTot)
    if (dfRes < 1L) {
        dfReg <- aTot * mResp
        dfRes <- mResp * (as.integer(nSamples) - 1L - aTot)
    }
    if (dfRes < 1L || !is.finite(cvQ2)) {
        return(list(
            fStat = NA_real_, pVal = NA_real_, df1 = dfReg, df2 = dfRes
        ))
    }
    if (cvQ2 <= 0) {
        return(list(fStat = 0, pVal = 1, df1 = dfReg, df2 = dfRes))
    }
    msReg <- cvQ2 / dfReg
    msRes <- pmax(1 - cvQ2, 1e-12) / dfRes
    fVal <- msReg / msRes
    pVal <- stats::pf(fVal, df1 = dfReg, df2 = dfRes, lower.tail = FALSE)
    list(fStat = fVal, pVal = pVal, df1 = dfReg, df2 = dfRes)
}

## Why the CV-ANOVA p-value is not computed: a machine-readable code, or
## NULL when it is computed. The test counts every row as an independent
## observation; in a nested design where a block holds several rows
## (injections of one specimen) they are not, and no published derivation
## covers that case. CV-ANOVA is also withheld for every paired or crossover
## design (`"pairedBlocks"` when each `(block, class)` cell holds one row, or
## `"repeatedRowsInBlocks"` when a cell holds several rows).
.cvAnovaWithheldCode <- function(blockInfo) {
    repeated <- .hasRepeatedNestedRows(blockInfo) ||
        isTRUE(blockInfo$repeatedCells)
    if (repeated) {
        return("repeatedRowsInBlocks")
    }
    if (identical(blockInfo$design, "withinSubject")) {
        return("pairedBlocks")
    }
    NULL
}

.withheldCVAnova <- function() {
    list(
        fStat = NA_real_, pVal = NA_real_, df1 = NA_integer_,
        df2 = NA_integer_
    )
}

## The plain sentence that says why, and where to look instead
## (`lead = FALSE` drops its opening clause). `design` is the stored
## `blockDesign`: in a paired design the specimen is a class within a block.
.cvAnovaWithheldText <- function(
    block, lead = TRUE, design = "betweenSubject", code = NULL
) {
    if (identical(code, "pairedBlocks")) {
        why <- sprintf(
            paste(
                "the test counts every row as an independent observation,",
                "and rows sharing a paired `%s` block are correlated; the",
                "within-block permutation p-values test the model instead."
            ),
            block
        )
        return(if (lead) {
            paste("The CV-ANOVA p-value is not reported:", why)
        } else {
            why
        })
    }
    paired <- identical(design, "withinSubject")
    why <- sprintf(
        paste(
            "the test counts every row as an independent observation, and",
            "the several rows of %s (for example injections of one",
            "specimen) are not; the permutation p-values, which permute %s,",
            "test the model instead."
        ),
        if (paired) {
            sprintf("one class within one `%s` block", block)
        } else {
            sprintf("one `%s` block", block)
        },
        if (paired) "these cells whole within each block" else "whole blocks"
    )
    if (lead) paste("The CV-ANOVA p-value is not reported:", why) else why
}

## Scores, loadings, VIP, regression coefficients and first weight vector of
## a fitted ropls model, with every per-feature result aligned to `featNames`
## by name (see `.alignToFeatures()`): a feature ropls dropped as constant has
## NA VIP and loadings and a zero coefficient and weight.
.extractRoplsParts <- function(fit, featNames, isOrtho) {
    scoreOrtho <- NULL
    loadOrtho <- NULL
    vipOrtho <- NULL
    if (isOrtho) {
        scoreOrtho <- ropls::getScoreMN(fit, orthoL = TRUE)
        if (is.null(scoreOrtho) || ncol(scoreOrtho) < 1L) {
            .mastroAbort(
                "OPLS-DA fit produced 0 orthogonal components.",
                class = "mastro_error_backend"
            )
        }
        loadOrtho <- ropls::getLoadingMN(fit, orthoL = TRUE)
        vipOrtho <- ropls::getVipVn(fit, orthoL = TRUE)
    }
    list(
        scorePred = ropls::getScoreMN(fit, orthoL = FALSE),
        loadPred = .alignToFeatures(
            ropls::getLoadingMN(fit, orthoL = FALSE), featNames
        ),
        scoreOrtho = scoreOrtho,
        loadOrtho = .alignToFeatures(loadOrtho, featNames),
        vip = .alignToFeatures(ropls::getVipVn(fit, orthoL = FALSE), featNames),
        orthoVip = .alignToFeatures(vipOrtho, featNames),
        coef = .alignToFeatures(fit@coefficientMN, featNames, fill = 0),
        w1 = .alignToFeatures(fit@weightMN[, 1L], featNames, fill = 0)
    )
}

.warnRoplsDroppedFeatures <- function(vip) {
    dropped <- names(vip)[is.na(vip)]
    if (length(dropped) == 0L) {
        return(character())
    }
    msg <- sprintf(
        "`ropls` removed %d near-constant feature(s) from the full model: %s.",
        length(dropped), .formatExamples(dropped)
    )
    .mastroWarn(
        c(
            .cliLiteral(msg),
            "i" = "They get status \"zeroVariance\" and no VIP."
        ),
        class = "mastro_warning_input"
    )
    msg
}

.fitFullRoplsModel <- function(mat, yFac, predI, orthoI, scaling, modelType) {
    scAll <- .scaleFoldMatrices(
        mat, seq_len(ncol(mat)), seq_len(ncol(mat)), scaling
    )
    xScaled <- .ensureFeatureNames(scAll$tr)
    maxRank <- min(nrow(xScaled) - 2L, ncol(xScaled) - 1L)
    pUse <- min(as.integer(predI), max(1L, maxRank))
    isOrtho <- identical(modelType, "OPLSDA")
    oUse <- if (isOrtho) {
        min(as.integer(orthoI), max(1L, maxRank - 1L))
    } else {
        0L
    }
    fit <- .callRoplsEngine(xScaled, yFac, pUse, oUse, modelType)
    parts <- .extractRoplsParts(fit, colnames(xScaled), isOrtho)
    dropped <- is.na(parts$vip)
    pCorr1 <- as.numeric(stats::cor(xScaled, parts$scorePred[, 1L]))
    pCorr1[!is.finite(pCorr1)] <- 0
    pCorr1[dropped] <- NA_real_
    sr <- .computeSelectivityRatio(
        xScaled, parts$coef,
        targetMat = if (isOrtho) parts$scorePred else NULL
    )
    sr[dropped] <- NA_real_
    c(
        list(fit = fit, xScaled = xScaled), parts,
        list(
            selectivityRatio = sr,
            pCorr1 = pCorr1, predI = ncol(parts$scorePred),
            orthoI = if (isOrtho) ncol(parts$scoreOrtho) else 0L,
            warnings = .warnRoplsDroppedFeatures(parts$vip)
        )
    )
}

.buildSupervisedEmbedding <- function(x, prep, fullMod, cvRes, metaAttr) {
    scoresMat <- cbind(fullMod$scorePred, fullMod$scoreOrtho)
    loadsMat <- cbind(fullMod$loadPred, fullMod$loadOrtho)
    loadsMat[is.na(loadsMat)] <- 0
    compNames <- colnames(scoresMat)
    modDf <- fullMod$fit@modelDF

    r2x <- as.numeric(modDf[compNames, "R2X"])
    r2y <- as.numeric(modDf[compNames, "R2Y"])
    compKind <- ifelse(startsWith(compNames, "o"), "orthogonal", "predictive")

    fullScores <- matrix(
        NA_real_, nrow = ncol(x), ncol = length(compNames),
        dimnames = list(colnames(x), compNames)
    )
    fullScores[which(prep$mask), ] <- scoresMat

    fullLoads <- matrix(
        NA_real_, nrow = nrow(x), ncol = length(compNames),
        dimnames = list(rownames(x), compNames)
    )
    actRows <- which(prep$actF)
    fullLoads[actRows, ] <- 0
    fullLoads[actRows[prep$keepFeat], ] <- loadsMat

    facDf <- S4Vectors::DataFrame(
        componentType = compKind, R2X = r2x, R2Y = r2y,
        percentVar = 100 * r2x, row.names = compNames
    )
    S4Vectors::metadata(facDf) <- metaAttr
    SingleCellExperiment::LinearEmbeddingMatrix(
        sampleFactors = fullScores,
        featureLoadings = fullLoads,
        factorData = facDf
    )
}

.buildSupervisedVIPTable <- function(
    x, prep, fullMod, cvRes, overfitted, metaInfo
) {
    nTot <- nrow(x)
    actRows <- which(prep$actF)
    fitRows <- actRows[prep$keepFeat]

    vipFull <- rep(NA_real_, nTot)
    vipMed <- rep(NA_real_, nTot)
    vipProp <- rep(NA_real_, nTot)
    srFull <- rep(NA_real_, nTot)
    p1Full <- rep(NA_real_, nTot)
    pCorrFull <- rep(NA_real_, nTot)
    stFull <- rep("excluded", nTot)
    stFull[actRows] <- "zeroVariance"

    vipFull[fitRows] <- fullMod$vip
    srFull[fitRows] <- fullMod$selectivityRatio
    p1Full[fitRows] <- as.numeric(fullMod$loadPred[, 1L])
    pCorrFull[fitRows] <- fullMod$pCorr1
    stFull[fitRows] <- ifelse(is.na(fullMod$vip), "zeroVariance", "ok")

    if (!is.null(cvRes$vipMatrix)) {
        vipMed[fitRows] <- MatrixGenerics::rowMedians(
            cvRes$vipMatrix, na.rm = TRUE
        )
        prop <- rowMeans(cvRes$vipMatrix > 1, na.rm = TRUE)
        vipProp[fitRows] <- ifelse(is.finite(prop), prop, NA_real_)
    }
    df <- data.frame(
        vip = vipFull, vipFoldMedian = vipMed, vipPropAbove1 = vipProp,
        selectivityRatio = srFull, p1 = p1Full, pCorr1 = pCorrFull,
        overfitted = rep(overfitted, nTot), status = stFull,
        row.names = rownames(x), stringsAsFactors = FALSE
    )
    if (!is.null(fullMod$orthoVip)) {
        oVip <- rep(NA_real_, nTot)
        oVip[fitRows] <- fullMod$orthoVip
        df$orthoVip <- oVip
    }
    .storeFeatureResult(x, paste0(metaInfo$name, "_VIP"), df, metaInfo)
}

.buildCVPredTable <- function(prep, fullMod, cvRes) {
    lvls <- levels(prep$yFac)
    yhatM <- cvRes$yhatMean
    otherCls <- setdiff(lvls, prep$posClass)[1L]
    predCls <- if (length(lvls) == 2L) {
        ifelse(yhatM[, 1L] >= 0.5, prep$posClass, otherCls)
    } else {
        lvls[max.col(yhatM, ties.method = "first")]
    }
    posCol <- if (length(lvls) == 2L) 1L else match(prep$posClass, lvls)
    data.frame(
        sample = prep$sampleIds, truth = as.character(prep$yFac),
        predictedClass = predCls, yHat = as.numeric(yhatM[, posCol]),
        cvScore1 = cvRes$cvScore1,
        apparentScore1 = as.numeric(fullMod$scorePred[, 1L]),
        stringsAsFactors = FALSE
    )
}

.assembleValidationObject <- function(
    modelType, name, layerName, group, prep, fullMod, scaling, nFolds,
    nRepeats, nPerm, cvRes, permRes, overfitted, lock
) {
    sumDf <- ropls::getSummaryDF(fullMod$fit)
    blk <- prep$blockInfo
    nUnits <- if (!is.null(blk) && identical(blk$design, "betweenSubject")) {
        blk$nBlocks
    } else {
        length(prep$yFac)
    }
    withheld <- .cvAnovaWithheldCode(blk)
    cva <- if (is.null(withheld)) {
        .computeCVAnova(
            cvRes$meanMetrics[["Q2"]], nUnits,
            fullMod$predI, fullMod$orthoI, nlevels(prep$yFac)
        )
    } else {
        .withheldCVAnova()
    }
    summaryRow <- data.frame(
        model = modelType, predI = fullMod$predI, orthoI = fullMod$orthoI,
        apparentR2X = as.numeric(sumDf[["R2X(cum)"]]),
        apparentR2Y = as.numeric(sumDf[["R2Y(cum)"]]),
        cvQ2 = cvRes$meanMetrics[["Q2"]], cvDQ2 = cvRes$meanMetrics[["DQ2"]],
        cvAUROC = cvRes$meanMetrics[["AUROC"]],
        cvBER = cvRes$meanMetrics[["BER"]],
        cvAnovaF = cva$fStat, pCVAnova = cva$pVal,
        cvAnovaDf1 = cva$df1, cvAnovaDf2 = cva$df2,
        pQ2 = permRes$pValues[["pQ2"]], pDQ2 = permRes$pValues[["pDQ2"]],
        pAUROC = permRes$pValues[["pAUROC"]], pBER = permRes$pValues[["pBER"]],
        nFolds = nFolds, nRepeats = nRepeats, nPerm = nPerm,
        block = if (is.null(blk$block)) NA_character_ else blk$block,
        blockDesign = if (is.null(blk$design)) "none" else blk$design,
        nBlocks = if (is.null(blk$nBlocks)) NA_integer_ else blk$nBlocks,
        overfitted = overfitted, stringsAsFactors = FALSE
    )
    out <- list(
        name = name, modelType = modelType, layer = layerName,
        group = group, block = blk$block, blockDesign = blk$design,
        nBlocks = blk$nBlocks, classes = levels(prep$yFac),
        positiveClass = prep$posClass, scaling = scaling,
        summary = summaryRow,
        cvPredictions = .buildCVPredTable(prep, fullMod, cvRes),
        permutations = permRes$permTable, lock = lock
    )
    out$permutationLimit <- .permutationLimit(blk, nPerm, prep$yFac)
    out$cvAnovaWithheld <- withheld
    structure(out, class = "mastroModelValidation")
}

## Notes the fit's message adds about how the design limits its validation
## ("i" bullets, cli-escaped); none for most designs.
.validationNotes <- function(valObj) {
    notes <- character()
    if (!is.null(valObj$permutationLimit)) {
        notes <- c(notes, .permutationLimitText(
            valObj$permutationLimit, valObj$block, valObj$summary,
            valObj$blockDesign
        ))
    }
    if (length(notes) == 0L) {
        return(character())
    }
    stats::setNames(.cliLiteral(notes), rep("i", length(notes)))
}

#' @export
print.mastroModelValidation <- function(x, ...) {
    s <- x$summary
    blkTxt <- if (!is.null(x$block)) {
        sprintf(", block: %s (%d units)", x$block, x$nBlocks)
    } else {
        ""
    }
    cat(sprintf(
        "mastroModelValidation: %s (%s, %d pred + %d ortho, scaling: %s%s)\n",
        x$name, x$modelType, s$predI, s$orthoI, x$scaling, blkTxt
    ))
    cat(sprintf(
        "  Apparent: R2X = %.3f | R2Y = %.3f\n",
        s$apparentR2X, s$apparentR2Y
    ))
    cat(sprintf(
        "  %dx%d CV: Q2 = %.3f | DQ2 = %.3f | AUROC = %.3f | BER = %.3f\n",
        s$nRepeats, s$nFolds, s$cvQ2, s$cvDQ2, s$cvAUROC, s$cvBER
    ))
    if (is.null(x$cvAnovaWithheld)) {
        cat(sprintf(
            "  CV-ANOVA: F(%d, %d) = %.3g (p = %.4g)\n",
            s$cvAnovaDf1, s$cvAnovaDf2, s$cvAnovaF, s$pCVAnova
        ))
    } else {
        why <- .cvAnovaWithheldText(
            x$block, FALSE, x$blockDesign, x$cvAnovaWithheld
        )
        cat(strwrap(
            paste("CV-ANOVA: not reported:", why), width = 78,
            indent = 2L, exdent = 4L
        ), sep = "\n")
    }
    extraLines <- c(
        .formatPermutationLines(x),
        .formatPretreatmentScopeLines(x),
        .formatValidationUnitLines(x)
    )
    if (length(extraLines) > 0L) {
        cat(extraLines, sep = "\n")
    }
    invisible(x)
}

.formatValidationUnitLines <- function(x) {
    if (!is.null(x$block)) {
        return(character())
    }
    strwrap(
        paste0(
            "Validation unit: each row was treated as an independent ",
            "sample; pass `block` if subjects or specimens were ",
            "measured more than once."
        ),
        width = 78, indent = 2L, exdent = 4L
    )
}

.formatPretreatmentScopeLines <- function(x) {
    hasLayer <- is.character(x$layer) &&
        length(x$layer) == 1L &&
        nzchar(x$layer)
    layerPart <- if (hasLayer) sprintf(" (\"%s\"; ", x$layer) else " ("
    strwrap(
        paste0(
            "CV scope: feature scaling is fitted inside each ",
            "cross-validation training fold, while the steps that ",
            "produced the input layer", layerPart,
            "normalization, transformation, imputation) ran on the ",
            "whole matrix before cross-validation."
        ),
        width = 78, indent = 2L, exdent = 4L
    )
}

## The permutation line of print(); when `overfitted` is NA (stored floor
## above 0.05 and CV Q2 > 0) the line says that overfitting cannot be judged,
## with the floor.
.formatPermutationLines <- function(x) {
    s <- x$summary
    lim <- x$permutationLimit
    lines <- if (is.na(s$overfitted)) {
        flTxt <- ""
        if (!is.null(lim)) {
            flTxt <- sprintf(" (floor %.4g)", lim$minAttainableP)
        }
        strwrap(sprintf(
            paste(
                "Perm (%d): p(AUROC) = %.4g | p(Q2) = %.4g | overfitted:",
                "cannot be judged%s"
            ),
            s$nPerm, s$pAUROC, s$pQ2, flTxt
        ), width = 78, indent = 2L, exdent = 4L)
    } else {
        sprintf(
            "  Perm (%d): p(AUROC) = %.4g | p(Q2) = %.4g | overfitted: %s",
            s$nPerm, s$pAUROC, s$pQ2, if (s$overfitted) "YES" else "no"
        )
    }
    if (!is.null(lim)) {
        lines <- c(lines, strwrap(
            paste("Perm floor:", .permutationLimitText(
                lim, x$block, s, x$blockDesign
            )),
            width = 78, indent = 2L, exdent = 4L
        ))
    }
    lines
}

.warnSupervisedOverfit <- function(
    modelType, name, cvRes, permRes, permUse, lim = NULL, block = NULL,
    design = NULL
) {
    ## Overfitting combines cross-validated predictive failure (Q2 <= 0,
    ## independent of the permutation test) and permutation failure
    ## (pAUROC > 0.05, unjudgeable / NA when the stored floor is above 0.05).
    floorHigh <- !is.null(lim) && lim$minAttainableP > 0.05
    cvOverfit <- isTRUE(cvRes$meanMetrics[["Q2"]] <= 0)
    permOverfit <- if (floorHigh) {
        NA
    } else {
        permUse > 0L && isTRUE(permRes$pValues[["pAUROC"]] > 0.05)
    }
    flag <- cvOverfit | permOverfit
    if (isFALSE(flag)) {
        return(list(overfit = FALSE, warnings = character()))
    }
    if (is.na(flag)) {
        wFl <- .permutationFloorWarningText(
            modelType, name, cvRes, permRes, lim, block, design
        )
        .mastroWarn(.cliLiteral(wFl), class = "mastro_warning_assumption")
        return(list(overfit = NA, warnings = wFl))
    }
    if (floorHigh) {
        wOv <- sprintf(
            paste(
                "%s model \"%s\" shows overfitting (CV Q2 = %.3f,",
                "CV AUROC = %.3f; permutation test cannot judge at 0.05,",
                "floor %.4g); treat apparent scores and VIP with caution."
            ),
            modelType, name, cvRes$meanMetrics[["Q2"]],
            cvRes$meanMetrics[["AUROC"]], lim$minAttainableP
        )
    } else {
        wOv <- sprintf(
            paste(
                "%s model \"%s\" shows overfitting (CV Q2 = %.3f,",
                "CV AUROC = %.3f, permutation p = %.3g); treat apparent",
                "scores and VIP with caution."
            ),
            modelType, name, cvRes$meanMetrics[["Q2"]],
            cvRes$meanMetrics[["AUROC"]], permRes$pValues[["pAUROC"]]
        )
    }
    .mastroWarn(.cliLiteral(wOv), class = "mastro_warning_assumption")
    list(overfit = TRUE, warnings = wOv)
}

.permutationFloorWarningText <- function(
    modelType, name, cvRes, permRes, lim, block = NULL, design = NULL
) {
    more <- if (identical(design, "withinSubject")) {
        sprintf(
            paste(
                "Validation needs more %s: with two classes and 6 blocks the",
                "floor is already 2 / 64 = 0.031."
            ),
            if (is.null(block)) "blocks" else sprintf("`%s` blocks", block)
        )
    } else if (identical(design, "none")) {
        paste(
            "Validation needs more samples: with two classes of 4",
            "samples each the floor is already 2 / 70 = 0.029."
        )
    } else {
        paste(
            "Validation needs more specimens: with two classes of 4",
            "specimens each the floor is already 2 / 70 = 0.029."
        )
    }
    sprintf(
        paste(
            "%s model \"%s\": %s Therefore this validation can neither",
            "support nor reject the model (CV Q2 = %.3f, CV AUROC = %.3f,",
            "permutation p = %.3g). %s"
        ),
        modelType, name,
        .permutationLimitText(lim, block, as.list(permRes$pValues), design),
        cvRes$meanMetrics[["Q2"]], cvRes$meanMetrics[["AUROC"]],
        permRes$pValues[["pAUROC"]], more
    )
}

.resolveSupervisedKUse <- function(nFolds, prep) {
    blk <- prep$blockInfo
    if (is.null(blk) || identical(blk$design, "none")) {
        return(min(as.integer(nFolds), min(table(prep$yFac))))
    }
    if (identical(blk$design, "betweenSubject")) {
        return(min(as.integer(nFolds), min(table(blk$unitClass))))
    }
    k <- min(as.integer(nFolds), blk$nBlocks)
    .checkWithinBlockFolds(prep$yFac, blk, k)
    k
}

.executeSupervisedModel <- function(
    x, modelType, group, contrast, predI, orthoI, scaling, nFolds, nRepeats,
    nPerm, block, from, name, seed, BPPARAM, verbose
) {
    verbName <- if (identical(modelType, "OPLSDA")) "fitOPLSDA" else "fitPLSDA"
    .requireRopls(verbName)
    x <- .asMastro(x, requireRecord = TRUE)
    if (!is.null(seed)) {
        withr::local_seed(as.integer(seed))
    }
    layInfo <- .resolveSupervisedLayer(x, from)
    prep <- .extractSupervisedInputs(
        x, layInfo$layer, group, contrast, identical(modelType, "OPLSDA"),
        block = block
    )
    lock <- .lockInferenceContext(
        x, layInfo$layer, rownames(x)[prep$actF], prep$sampleIds,
        comparedIds = prep$sampleIds, groupCol = group,
        grpVec = as.character(prep$yFac)
    )
    kUse <- .resolveSupervisedKUse(nFolds, prep)
    repUse <- as.integer(nRepeats)
    permUse <- as.integer(nPerm)

    fullMod <- .fitFullRoplsModel(
        prep$mat, prep$yFac, predI, orthoI, scaling, modelType
    )
    foldSets <- replicate(
        repUse, .makeBlockFolds(prep$yFac, kUse, prep$blockInfo),
        simplify = FALSE
    )
    cvRes <- .evalSupervisedCV(
        prep$mat, prep$yFac, prep$posClass, fullMod$predI, fullMod$orthoI,
        scaling, foldSets, wRef = fullMod$w1, collectVIP = TRUE
    )
    permRes <- .runSupervisedPermutations(
        prep$mat, prep$yFac, prep$posClass, fullMod$predI, fullMod$orthoI,
        scaling, kUse, repUse, permUse, cvRes$meanMetrics, BPPARAM,
        blockInfo = prep$blockInfo
    )
    permLim <- .permutationLimit(prep$blockInfo, permUse, prep$yFac)
    permRes$pValues <- .floorPermutationPValues(permRes$pValues, permLim)
    ov <- .warnSupervisedOverfit(
        modelType, name, cvRes, permRes, permUse,
        permLim, block, prep$blockInfo$design
    )
    warns <- c(
        layInfo$warnings, prep$warnings, lock$warnings, fullMod$warnings,
        .warnFoldVIPGaps(cvRes$vipMatrix), ov$warnings
    )
    .storeAndLogSupervised(
        x, verbName, modelType, name, layInfo$layer, group, contrast, block,
        scaling, kUse, repUse, permUse, seed, prep, fullMod, cvRes, permRes,
        ov$overfit, lock, warns, verbose
    )
}

.storeAndLogSupervised <- function(
    x, verbName, modelType, name, layerName, group, contrast, block, scaling,
    kUse, repUse, permUse, seed, prep, fullMod, cvRes, permRes, overfit,
    lock, warns, verbose
) {
    valObj <- .assembleValidationObject(
        modelType, name, layerName, group, prep, fullMod, scaling, kUse,
        repUse, permUse, cvRes, permRes, overfit, lock
    )
    metaAttr <- list(
        verb = verbName, modelType = modelType, layer = layerName,
        group = group, block = block, classes = levels(prep$yFac),
        positiveClass = prep$posClass, scaling = scaling,
        summary = valObj$summary, lock = lock
    )
    SingleCellExperiment::reducedDim(x, name) <- .buildSupervisedEmbedding(
        x, prep, fullMod, cvRes, metaAttr
    )
    x <- .buildSupervisedVIPTable(
        x, prep, fullMod, cvRes, overfit, c(metaAttr, list(name = name))
    )
    x <- .storeWholeResult(
        x, paste0(name, "_validation"), valObj,
        verb = verbName, layer = layerName
    )
    s <- valObj$summary
    .mastroInform(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Fitted %s \"%s\" (%dx%d CV: Q2 = %.3f, AUROC = %.3f,",
                    "perm p = %.3g)."
                ),
                modelType, name, repUse, kUse, s$cvQ2, s$cvAUROC, s$pAUROC
            )),
            .validationNotes(valObj)
        ),
        verbose = verbose
    )
    diag <- as.list(s)
    diag$cvAnovaWithheld <- valObj$cvAnovaWithheld
    .logStep(
        x = x, verb = verbName, step = "models", method = modelType,
        from = layerName, output = name, seed = seed,
        parameters = list(
            group = group, contrast = contrast, block = block,
            predI = fullMod$predI, orthoI = fullMod$orthoI, scaling = scaling,
            nFolds = kUse, nRepeats = repUse, nPerm = permUse
        ),
        warnings = warns, diagnostics = diag
    )
}

#' Fit a cross-validated, permutation-tested PLS-DA model
#'
#' Fits a Partial Least Squares Discriminant Analysis model across two or more
#' study groups with strict in-fold feature scaling (`fitOn = trainIdx`),
#' repeated stratified *k*-fold cross-validation, and a whole-procedure
#' permutation test. The full model uses `ropls::opls()` with `orthoI = 0`,
#' while cross-validation and permutations use an internal NIPALS
#' implementation checked against `ropls` (see *How the model is fitted and
#' validated*). Cross-validation reports `Q2`, discriminant `DQ2`, `AUROC`,
#' balanced error rate `BER`, closed-form `CV-ANOVA`, and out-of-fold
#' `cvScore1`. Results are stored in `reducedDim(x, name)`
#' (`LinearEmbeddingMatrix`) and `results(x, paste0(name, "_validation"))`
#' (`mastroModelValidation`). Fold-stabilized `VIP`, target-projection
#' `selectivityRatio`, and the S-plot table go into
#' `rowData(x)$mastroResults[[paste0(name, "_VIP")]]`.
#'
#' @section How the model is fitted and validated:
#' - The stored model (scores, loadings, `VIP`, `R2X`, `R2Y`) is fitted once
#'   on all study samples with `ropls::opls()`. Fold-wise `VIP` stability
#'   refits `ropls::opls()` on each training fold.
#' - Cross-validated predictions, out-of-fold `cvScore1`, and every
#'   permutation refit do not call `ropls`. This covers `Q2`, `DQ2`, `AUROC`,
#'   and `BER`. Instead they use an internal NIPALS implementation (PLS1 for
#'   two classes, PLS2 for more), which is fast enough to refit thousands of
#'   times and matches `ropls::opls()` on identical training folds.
#' - `cvQ2` is therefore this package's repeated stratified *k*-fold `Q2` with
#'   scaling learned inside each training fold, not the `Q2(cum)` that
#'   `ropls` prints from its own cross-validation.
#' - Feature scaling is fitted inside each cross-validation training fold,
#'   while the steps that produced the input layer (normalization,
#'   transformation, imputation) ran on the whole matrix before
#'   cross-validation.
#' - CV-ANOVA counts `2 * A` degrees of freedom for `A` components and has
#'   limited power in small studies; treat the whole-procedure permutation test
#'   as the primary check.
#'
#' @section Repeated injections of one specimen:
#' - The unit of validation is the block that `block` names (a specimen,
#'   subject or other biological unit), not the row: cross-validation holds
#'   out whole blocks. Without `block` every row is treated as independent; if
#'   a `colData(x)` column with a common subject/specimen identifier name (such
#'   as `subject`, `specimen`, `patient`, `donor`, `participant`, `individual`,
#'   `animal`, `mouse`, `rat`, `pair`, `biorep`, or `ID`, with optional `Id`,
#'   `No`, `Num`, `Number`, `Code`, or `Key` suffixes, matched
#'   case-insensitively) contains repeated IDs across compared study samples
#'   while `block = NULL`, `fitPLSDA()` and `fitOPLSDA()` emit a
#'   `mastro_warning_assumption` warning advising `block`. Always pass `block`
#'   explicitly for custom column names.
#' - When the permutation moves whole specimens: in a nested design where
#'   every block holds one class (such as several injections of one specimen),
#'   each permutation assigns one label per block across blocks. Every row of
#'   a block gets its block's label. When the class varies inside blocks (a
#'   paired or crossover design), a specimen is one (block, class) cell. When
#'   any cell holds multiple rows, cell labels are permuted within each block
#'   and every row of a cell gets its cell's label; with one row per cell,
#'   labels are shuffled within each block. A `block` column in which some
#'   blocks hold one class and others several stops, with a message that
#'   names the two accepted designs. The design is read from the data,
#'   never from names.
#' - CV-ANOVA is withheld for blocked designs: in a nested design where a block
#'   holds multiple rows, or a paired/crossover design where a cell holds
#'   multiple rows, CV-ANOVA is withheld and `cvAnovaF`, `pCVAnova`,
#'   `cvAnovaDf1`, and `cvAnovaDf2` are `NA`. The validation result
#'   then holds `cvAnovaWithheld = "repeatedRowsInBlocks"`. In a paired or
#'   crossover design with one row per cell, those four fields are likewise
#'   `NA` and the validation result holds `cvAnovaWithheld = "pairedBlocks"`.
#'   The test counts every row as an independent observation, whereas repeated
#'   injections of one specimen and paired rows from the same subject block
#'   are correlated; `print()`, `methodsText()` and `reportResults()` state
#'   the reason. Read the permutation p-values (`pAUROC`, `pQ2`, ...) instead,
#'   which permute whole specimens or labels within each block.
#' - Few samples or blocks (unblocked, nested, and paired or crossover
#'   designs): only *M* distinct class assignments exist to samples or whole
#'   blocks (paired: class arrangements among cells within each block, 2^*n*
#'   for two classes and *n* blocks). Of these, *k* assignments reproduce the
#'   observed statistics: the observed one plus every design-preserving class
#'   renaming. For two equal classes or any two-class paired design, this
#'   includes the mirror image with classes swapped. For three or more
#'   classes, it includes all permutations of equal-sized classes or classes
#'   sharing the same block-presence pattern (e.g., *K*! when every block
#'   holds all *K* classes). An exact permutation test therefore cannot give a
#'   p-value below *k* / *M*. Permutation p-values count permuted statistics
#'   within a numerical tolerance (`1e-5`, derived from the internal NIPALS
#'   convergence tolerance `1e-7`) of the observed statistic so exact
#'   class-renaming ties are never dropped by rounding. This applies across
#'   `Q2`, `DQ2`, `AUROC`, and `BER`. When *k* / *M* exceeds
#'   1 / (`nPerm` + 1), the result stores *M*, *k*, and *k* / *M*
#'   (`permutationLimit`) and states the floor in the message, `print()`, and
#'   warning. Each permutation p-value is reported as `max(p, minAttainableP)`
#'   so no reported p-value falls below *k* / *M*. This applies to `pQ2`,
#'   `pDQ2`, `pAUROC`, and `pBER`. When *k* / *M* is above 0.05 and
#'   cross-validated `Q2` is positive, overfitting cannot be judged. The
#'   warning states that validation can neither support nor reject the model
#'   and that more samples or specimens (paired: more blocks) are needed. In
#'   that case `overfitted`
#'   is `NA` in the summary and VIP table, `print()` states that it cannot be
#'   judged along with *k* / *M*, and plots add no overfitting mark. When
#'   cross-validated `Q2 <= 0`, predictive failure holds independently of the
#'   permutation test and `overfitted` is `TRUE`. The warning cites `CV Q2`
#'   and `CV AUROC` while noting the permutation floor rather than permutation
#'   *p*, `print()` prints `overfitted: YES` above the `Perm floor:` line, and
#'   plots mark the model as overfitted.
#' - An accepted alternative is to average the injections of each
#'   specimen before the model, so that each specimen is one row, and to fit
#'   without `block`.
#'
#' @inheritParams mastroParams
#' @param from Optional layer name in `layers(x)`. When `NULL` (default), steps
#'     back past feature scaling (`"scaled"`) because scaling is learned inside
#'     each training fold, while keeping the imputed layer if imputation ran.
#' @param group Character string naming the class column in `colData(x)`
#'     (`"group"` by default).
#' @param contrast Optional length-2 vector `c(numerator, denominator)`
#'     restricting study samples to two specific groups (`numerator` becomes the
#'     positive class).
#' @param nComp Positive integer number of predictive PLS components (`2L` by
#'     default).
#' @param scaling Feature scaling learned strictly inside each training fold:
#'     `"pareto"` (default), `"auto"`, `"center"`, or `"range"`. Pass `"none"`
#'     to disable in-fold scaling.
#' @param nFolds Integer number of stratified CV folds (`5L` by default, at
#'     least `2L`, capped at the smallest group size).
#' @param nRepeats Integer number of repeated CV splits (`5L` by default; at
#'     least `1L`).
#' @param nPerm Integer number of whole-procedure label permutations (`200L` by
#'     default; use `>= 1000L` for publication figures). At least `19L`, the
#'     fewest that can reach `p <= 0.05`: no supervised model is stored without
#'     a permutation test.
#' @param block Optional character string naming a subject or biological-unit
#'     blocking column in `colData(x)` (`NULL` by default). When supplied, all
#'     injections from the same block stay together in cross-validation folds
#'     so no subject crosses train/test boundaries. Permutations are restricted
#'     to the exchangeable unit: whole-block label permutations for
#'     between-subject repeated measures, or within-block permutations for
#'     paired or crossover designs (moving whole cells when a class has several
#'     rows in a block). In a paired or crossover design, whole blocks are
#'     spread across folds so every training set holds every class. If a class
#'     occurs in only one block, or no valid allocation is found for `nFolds`
#'     within the step limit, the call stops and names the problem and ways
#'     out. See *Repeated injections of one specimen*.
#' @param name Character string naming the stored embedding (`"PLSDA"` by
#'     default).
#'
#' @return The updated `MastroExperiment` with `reducedDim(x, name)`,
#'     `rowData(x)$mastroResults[[paste0(name, "_VIP")]]`,
#'     `results(x, paste0(name, "_validation"))`, and one provenance entry.
#'
#' @section What it needs:
#' - `ropls` installed (`Suggests`), an unscaled transformed complete/imputed
#'   layer (or `from = NULL`, which steps back past `"scaled"`), and `>= 2`
#'   study classes with `>= 3` active samples each.
#'
#' @references
#' Thévenot EA et al. (2015) Analysis of the human adult urinary metabolome
#' variations with age, body mass index, and gender by implementing a
#' comprehensive workflow for univariate and OPLS statistical analyses.
#' *J Proteome Res* 14(8):3322-3335. \doi{10.1021/acs.jproteome.5b00354}
#'
#' Szymańska E, Saccenti E, Smilde AK, Westerhuis JA (2012) Double-check:
#' validation of diagnostic statistics for PLS-DA models in metabolomics
#' studies. *Metabolomics* 8(Suppl 1):S3-S16. \doi{10.1007/s11306-011-0330-3}
#'
#' Eriksson L, Trygg J, Wold S (2008) CV-ANOVA for significance testing of PLS
#' and OPLS models. *J Chemom* 22(11-12):594-600. \doi{10.1002/cem.1187}
#'
#' Rajalahti T et al. (2009) Biomarker discovery in mass spectral profiles by
#' means of selectivity ratio plot. *Chemom Intell Lab Syst* 95(1):35-48.
#' \doi{10.1016/j.chemolab.2008.08.004}
#'
#' @family models
#' @seealso `fitOPLSDA()`, `fitPCA()`, `plotScores()`, `plotCVScores()`,
#'     `plotVIP()`, `plotPermutation()`, `results()`, and the website article
#'     `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("ropls", quietly = TRUE)) {
#'     ex <- filterFeatures(
#'         qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
#'     )
#'     ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
#'     ex <- fitPLSDA(
#'         ex, group = "group", nComp = 2L, nFolds = 3L, nRepeats = 2L,
#'         nPerm = 19L, seed = 1L, verbose = FALSE
#'     )
#'     results(ex, "PLSDA_validation")
#' }
fitPLSDA <- function(
    x, group = "group", contrast = NULL, nComp = 2L,
    scaling = c("pareto", "auto", "center", "range", "none"),
    nFolds = 5L, nRepeats = 5L, nPerm = 200L, block = NULL,
    from = NULL, name = "PLSDA", seed = NULL,
    BPPARAM = BiocParallel::SerialParam(), verbose = TRUE
) {
    scaling <- match.arg(scaling)
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        .mastroAbort("`name` must be a single non-empty character string.")
    }
    if (!.isWholeNumberAtLeast(nComp, 1L)) {
        .mastroAbort("`nComp` must be a single whole number >= 1.")
    }
    .validateSupervisedCVArgs(nFolds, nRepeats, nPerm)
    .executeSupervisedModel(
        x = x, modelType = "PLSDA", group = group, contrast = contrast,
        predI = as.integer(nComp), orthoI = 0L, scaling = scaling,
        nFolds = nFolds, nRepeats = nRepeats, nPerm = nPerm, block = block,
        from = from, name = name, seed = seed, BPPARAM = BPPARAM,
        verbose = verbose
    )
}
