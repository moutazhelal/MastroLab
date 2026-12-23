#' @include diagnoseMissingness.R
NULL

## Dataset readiness, ion-mode/IS coverage, method availability, and design
## confounding diagnostics (Kirwan et al. 2022,
## doi:10.1007/s11306-022-01926-3).

.computeCramersV <- function(tab) {
    n <- sum(tab)
    nr <- nrow(tab)
    nc <- ncol(tab)
    if (n == 0L || nr < 2L || nc < 2L) {
        return(NA_real_)
    }
    rowTot <- rowSums(tab)
    colTot <- colSums(tab)
    expected <- outer(rowTot, colTot) / n
    valid <- expected > 0
    chi2 <- sum(((tab[valid] - expected[valid])^2) / expected[valid])
    denom <- n * min(nr - 1L, nc - 1L)
    if (denom <= 0) NA_real_ else sqrt(min(1, chi2 / denom))
}

.formatDesignNote <- function(fullRank, isConf, emptyN, cV) {
    if (!fullRank) {
        return("Batch and group are aliased (rank-deficient ~ batch + group).")
    }
    if (isConf) {
        return(sprintf("Severe batch-group imbalance (Cramer's V = %.2f).", cV))
    }
    if (emptyN > 0L) {
        return(sprintf("%d empty batch x group cell(s) detected.", emptyN))
    }
    sprintf("Design is estimable (Cramer's V = %.2f).", cV)
}

.scoreDesignFactors <- function(bFac, gFac) {
    tab <- table(batch = bFac, group = gFac)
    mm <- stats::model.matrix(~ bFac + gFac)
    fullRank <- qr(mm)$rank == ncol(mm)
    cV <- .computeCramersV(unclass(tab))
    emptyN <- sum(tab == 0L)
    singleN <- sum(tab == 1L)
    isConf <- !fullRank || (!is.na(cV) && cV >= 0.80)
    list(
        checked = TRUE,
        table = tab,
        emptyCells = as.integer(emptyN),
        singletonCells = as.integer(singleN),
        cramersV = cV,
        isFullRank = fullRank,
        confounded = isConf,
        note = .formatDesignNote(fullRank, isConf, emptyN, cV)
    )
}

.evaluateDesignConfounding <- function(x, group, batch, studyMask) {
    cd <- SummarizedExperiment::colData(x)
    hasCols <- !is.null(batch) && (batch %in% colnames(cd)) &&
        !is.null(group) && (group %in% colnames(cd))
    if (!hasCols || sum(studyMask) < 2L) {
        return(list(
            checked = FALSE,
            table = NULL,
            emptyCells = NA_integer_,
            singletonCells = NA_integer_,
            cramersV = NA_real_,
            isFullRank = NA,
            confounded = FALSE,
            note = "Need both `batch` and `group` to check design balance."
        ))
    }
    bVec <- as.character(cd[[batch]][studyMask])
    gVec <- as.character(cd[[group]][studyMask])
    keep <- !is.na(bVec) & !is.na(gVec)
    bFac <- factor(bVec[keep])
    gFac <- factor(gVec[keep])
    if (nlevels(bFac) < 2L || nlevels(gFac) < 2L) {
        return(list(
            checked = FALSE,
            table = table(batch = bFac, group = gFac),
            emptyCells = 0L,
            singletonCells = 0L,
            cramersV = NA_real_,
            isFullRank = TRUE,
            confounded = FALSE,
            note = "Single batch or single group; no batch-group confounding."
        ))
    }
    .scoreDesignFactors(bFac, gFac)
}

.uncheckedRunOrder <- function(note) {
    list(
        checked = FALSE,
        pooledRankR2 = NA_real_,
        pooledPValue = NA_real_,
        worstBatchRankR2 = NA_real_,
        worstBatchAdjP = NA_real_,
        worstBatch = NA_character_,
        nBatchesChecked = 0L,
        confounded = FALSE,
        imbalanced = FALSE,
        note = note
    )
}

.rankGroupR2 <- function(u, gFac) {
    ssTot <- sum((u - mean(u))^2)
    if (!is.finite(ssTot) || ssTot <= 0) {
        return(0)
    }
    grpMeans <- tapply(u, gFac, mean)
    grpN <- as.numeric(table(gFac))
    ssBet <- sum(grpN * (as.numeric(grpMeans) - mean(u))^2)
    min(1, max(0, ssBet / ssTot))
}

.safeKruskalP <- function(xVals, gFac) {
    if (length(unique(xVals)) < 2L) {
        return(1)
    }
    pVal <- stats::kruskal.test(xVals ~ gFac)$p.value
    if (is.finite(pVal)) pVal else 1
}

.scoreRunOrderBatch <- function(ordB, gB) {
    gFac <- factor(gB)
    if (length(ordB) < 4L || nlevels(gFac) < 2L) {
        return(NULL)
    }
    uB <- (rank(ordB) - 0.5) / length(ordB)
    list(
        u = uB,
        g = as.character(gFac),
        r2 = .rankGroupR2(uB, gFac),
        p = .safeKruskalP(ordB, gFac),
        n = length(ordB)
    )
}

.exceedsOrderCut <- function(r2, pVal, minR2, maxP) {
    is.finite(r2) && is.finite(pVal) && r2 >= minR2 && pVal < maxP
}

.classifyRunOrderBatches <- function(
    batchR2, batchAdjP, batchN, batchP = NULL
) {
    finR2 <- is.finite(batchR2)
    finBoth <- finR2 & is.finite(batchAdjP)
    elig <- batchN >= 6L & finR2
    rawComplete <- elig & batchR2 >= 0.75
    nElig <- sum(elig)
    if (nElig <= 1L) {
        completeSep <- rawComplete
    } else {
        pUse <- if (is.null(batchP)) batchAdjP else batchP
        finP <- pUse[is.finite(pUse)]
        fisherP <- if (length(finP) > 0L) {
            stats::pchisq(
                -2 * sum(log(pmax(finP, 1e-300))),
                df = 2L * length(finP), lower.tail = FALSE
            )
        } else {
            1
        }
        nRaw <- sum(rawComplete)
        binomP <- if (nRaw > 0L) {
            stats::pbinom(nRaw - 1L, nElig, 0.10, lower.tail = FALSE)
        } else {
            1
        }
        completeSep <- rawComplete & (
            (finBoth & batchAdjP < 0.05) | (fisherP < 0.01) |
                (binomP <= 0.01 + 1e-12)
        )
    }
    batchConf <- completeSep |
        (finBoth & batchR2 >= 0.35 & batchAdjP < 0.01)
    batchImb <- !batchConf & finBoth & batchR2 >= 0.25 & batchAdjP < 0.05
    list(conf = batchConf, imb = batchImb)
}

.pickWorstRunOrderBatch <- function(batchR2, batchAdjP, batchConf, batchImb) {
    pool <- if (any(batchConf)) {
        which(batchConf)
    } else if (any(batchImb)) {
        which(batchImb)
    } else {
        seq_along(batchR2)
    }
    ord <- order(-batchR2[pool], batchAdjP[pool])
    pool[ord[1L]]
}

.formatRunOrderNote <- function(
    confounded, imbalanced, pooledR2, pooledP, worstBatch, worstR2, worstAdjP
) {
    prefix <- if (isTRUE(confounded)) {
        "Severe injectionOrder x group confounding"
    } else if (isTRUE(imbalanced)) {
        "Moderate injectionOrder x group imbalance"
    } else {
        "Run order is balanced across groups"
    }
    sprintf(
        paste(
            "%s (pooled rank R^2 = %.2f, p = %.3g;",
            "worst batch %s: R^2 = %.2f, adj. p = %.3g)."
        ),
        prefix, pooledR2, pooledP, worstBatch, worstR2, worstAdjP
    )
}

.summarizeRunOrderBatches <- function(batchStats) {
    batchR2 <- vapply(batchStats, `[[`, numeric(1), "r2")
    batchP <- vapply(batchStats, `[[`, numeric(1), "p")
    batchN <- vapply(batchStats, `[[`, integer(1), "n")
    batchAdjP <- pmin(1, length(batchP) * batchP)
    uAll <- unlist(lapply(batchStats, `[[`, "u"), use.names = FALSE)
    gAll <- factor(unlist(lapply(batchStats, `[[`, "g"), use.names = FALSE))
    pooledR2 <- .rankGroupR2(uAll, gAll)
    pooledP <- .safeKruskalP(uAll, gAll)
    flags <- .classifyRunOrderBatches(
        batchR2, batchAdjP, batchN, batchP = batchP
    )
    confounded <- any(flags$conf) ||
        .exceedsOrderCut(pooledR2, pooledP, 0.25, 0.01)
    imbalanced <- !confounded && (
        any(flags$imb) || .exceedsOrderCut(pooledR2, pooledP, 0.15, 0.05)
    )
    worstIdx <- .pickWorstRunOrderBatch(
        batchR2, batchAdjP, flags$conf, flags$imb
    )
    worstR2 <- unname(batchR2[worstIdx])
    worstBatch <- names(batchR2)[worstIdx]
    worstAdjP <- unname(batchAdjP[worstIdx])
    list(
        checked = TRUE,
        pooledRankR2 = pooledR2,
        pooledPValue = pooledP,
        worstBatchRankR2 = worstR2,
        worstBatchAdjP = worstAdjP,
        worstBatch = worstBatch,
        nBatchesChecked = length(batchStats),
        confounded = confounded,
        imbalanced = imbalanced,
        note = .formatRunOrderNote(
            confounded, imbalanced, pooledR2, pooledP,
            worstBatch, worstR2, worstAdjP
        )
    )
}

.evaluateRunOrderBalance <- function(x, group, batch, studyMask) {
    cd <- SummarizedExperiment::colData(x)
    if (!"injectionOrder" %in% colnames(cd)) {
        return(.uncheckedRunOrder(
            "Need `injectionOrder` in colData(x) to check run-order balance."
        ))
    }
    if (is.null(group) || !group %in% colnames(cd)) {
        return(.uncheckedRunOrder(
            "Need `group` to check injectionOrder x group run-order balance."
        ))
    }
    ordVec <- as.numeric(cd$injectionOrder[studyMask])
    gVec <- as.character(cd[[group]][studyMask])
    hasBatch <- !is.null(batch) && batch %in% colnames(cd)
    bVec <- if (hasBatch) {
        as.character(cd[[batch]][studyMask])
    } else {
        rep("1", sum(studyMask))
    }
    keep <- is.finite(ordVec) & !is.na(gVec) & nzchar(gVec) & !is.na(bVec)
    ordVec <- ordVec[keep]
    gVec <- gVec[keep]
    bVec <- bVec[keep]
    batchStats <- list()
    for (b in unique(bVec)) {
        idx <- which(bVec == b)
        stat <- .scoreRunOrderBatch(ordVec[idx], gVec[idx])
        if (!is.null(stat)) {
            batchStats[[b]] <- stat
        }
    }
    if (length(batchStats) == 0L) {
        return(.uncheckedRunOrder(paste(
            "Need >= 4 study samples spanning >= 2 groups in at least one",
            "batch to check run-order balance."
        )))
    }
    .summarizeRunOrderBatches(batchStats)
}

.studyDriftMinBatchN <- 8L

.studyDriftFixedCaveat <- paste(
    "An association with run order is drift only if the order was randomized",
    "with respect to the groups, and this check cannot establish that."
)

.emptyBatchSummary <- function() {
    data.frame(
        batch = character(),
        nSamples = integer(),
        status = character(),
        nTested = integer(),
        nAssociated = integer(),
        fractionAssociated = numeric(),
        medianR2 = numeric(),
        reason = character(),
        stringsAsFactors = FALSE
    )
}

.emptyStudyDrift <- function(note, batchSummary = .emptyBatchSummary()) {
    list(
        checked = FALSE,
        status = "notAssessed",
        nTested = 0L,
        nAssociated = NA_integer_,
        fractionAssociated = NA_real_,
        medianDriftR2 = NA_real_,
        medianAbsSpearman = NA_real_,
        batchSummary = batchSummary,
        featureTable = NULL,
        note = note
    )
}

.studyDriftLayerName <- function(x, from = NULL) {
    aNames <- SummarizedExperiment::assayNames(x)
    if (length(aNames) == 0L) {
        return(NULL)
    }
    if (!is.null(from)) {
        return(if (from %in% aNames) from else NULL)
    }
    rec <- S4Vectors::metadata(x)$mastroRecord
    layers <- if (!is.null(rec)) rec$layers else NULL
    if (!is.null(layers) && nrow(layers) > 0L) {
        row <- tryCatch(
            .pickTargetLayerRow(x, layers, from = NULL, stepBackScaled = TRUE),
            error = function(e) NULL
        )
        if (!is.null(row) && row$name %in% aNames) {
            return(row$name)
        }
    }
    aNames[1L]
}

.studyDriftPolyDesign <- function(xb, nb, nUniq) {
    u <- (rank(xb, ties.method = "average") - 0.5) / nb - 0.5
    if (nb >= 6L && nUniq >= 4L) {
        cbind(u, u^2 - mean(u^2))
    } else {
        matrix(u, ncol = 1L)
    }
}

.studyDriftRankNormal <- function(yb, nb) {
    zn <- stats::qnorm(
        (rank(yb, ties.method = "average") - 0.375) / (nb + 0.25)
    )
    zn - mean(zn)
}

.studyDriftBatchSpearman <- function(xb, yb) {
    if (stats::sd(xb) > 0 && stats::sd(yb) > 0) {
        stats::cor(xb, yb, method = "spearman")
    } else {
        NA_real_
    }
}

.studyDriftBatchValid <- function(xb, yb, nb, nUniq) {
    if (nb < .studyDriftMinBatchN || nUniq < 3L || length(unique(yb)) < 2L) {
        return(FALSE)
    }
    scaleRef <- max(1e-300, max(abs(yb)))
    stats::sd(yb) > 1e-12 * scaleRef
}

.studyDriftBatchFit <- function(xb, yb) {
    nb <- length(xb)
    nUniq <- length(unique(xb))
    if (!.studyDriftBatchValid(xb, yb, nb, nUniq)) {
        return(NULL)
    }
    yc <- .studyDriftRankNormal(yb, nb)
    s0 <- sum(yc^2)
    if (!is.finite(s0) || s0 <= 1e-24) {
        return(NULL)
    }
    qrX <- qr(.studyDriftPolyDesign(xb, nb, nUniq))
    rk <- qrX$rank
    if (rk == 0L || nb - 1L - rk < 1L) {
        return(NULL)
    }
    list(
        s0 = s0,
        s1 = sum(qr.resid(qrX, yc)^2),
        dfD = rk,
        dfR = nb - 1L - rk,
        rho = .studyDriftBatchSpearman(xb, yc),
        w = nb
    )
}

.studyDriftPFromRSS <- function(rss0, rss1, dfD, dfR) {
    if (rss1 <= 1e-24) {
        return(0)
    }
    fStat <- max(0, (rss0 - rss1) / dfD) / (rss1 / dfR)
    stats::pf(fStat, df1 = dfD, df2 = dfR, lower.tail = FALSE)
}

.scoreStudyDriftFeature <- function(y, ordVec, bVec, batches) {
    rss0 <- 0
    rss1 <- 0
    dfD <- 0L
    dfR <- 0L
    nBat <- 0L
    rhos <- numeric()
    ws <- numeric()
    for (b in batches) {
        idx <- which(bVec == b & is.finite(y) & is.finite(ordVec))
        fit <- .studyDriftBatchFit(ordVec[idx], y[idx])
        if (is.null(fit)) {
            next
        }
        rss0 <- rss0 + fit$s0
        rss1 <- rss1 + fit$s1
        dfD <- dfD + fit$dfD
        dfR <- dfR + fit$dfR
        nBat <- nBat + 1L
        rhos <- c(rhos, fit$rho)
        ws <- c(ws, fit$w)
    }
    if (dfD < 1L || dfR < 2L || rss0 <= 0) {
        return(list(
            nBatches = 0L, driftR2 = NA_real_,
            spearmanRho = NA_real_, pValue = NA_real_
        ))
    }
    r2 <- max(0, min(1, 1 - rss1 / rss0))
    pVal <- .studyDriftPFromRSS(rss0, rss1, dfD, dfR)
    okRho <- is.finite(rhos)
    rhoVal <- if (any(okRho)) {
        sum(rhos[okRho] * ws[okRho]) / sum(ws[okRho])
    } else {
        NA_real_
    }
    list(nBatches = nBat, driftR2 = r2, spearmanRho = rhoVal, pValue = pVal)
}

.summarizeOneStudyDriftBatch <- function(mat, ordVec, bVec, b, nSamp) {
    if (nSamp < .studyDriftMinBatchN) {
        return(data.frame(
            batch = b, nSamples = as.integer(nSamp),
            status = "notAssessed", nTested = 0L, nAssociated = NA_integer_,
            fractionAssociated = NA_real_, medianR2 = NA_real_,
            reason = sprintf(
                "fewer than %d active study samples with finite injectionOrder",
                .studyDriftMinBatchN
            ),
            stringsAsFactors = FALSE
        ))
    }
    nF <- nrow(mat)
    pVals <- rep(NA_real_, nF)
    r2Vals <- rep(NA_real_, nF)
    bIdx <- which(bVec == b & is.finite(ordVec))
    for (i in seq_len(nF)) {
        idx <- bIdx[is.finite(mat[i, bIdx])]
        fit <- .studyDriftBatchFit(ordVec[idx], mat[i, idx])
        if (is.null(fit)) {
            next
        }
        r2Vals[i] <- max(0, min(1, 1 - fit$s1 / fit$s0))
        pVals[i] <- .studyDriftPFromRSS(fit$s0, fit$s1, fit$dfD, fit$dfR)
    }
    tested <- is.finite(pVals)
    nTested <- sum(tested)
    if (nTested == 0L) {
        return(data.frame(
            batch = b, nSamples = as.integer(nSamp),
            status = "notAssessed", nTested = 0L, nAssociated = NA_integer_,
            fractionAssociated = NA_real_, medianR2 = NA_real_,
            reason = sprintf(
                paste(
                    "no active feature had >= %d finite non-constant study",
                    "values across >= 3 distinct injection orders"
                ),
                .studyDriftMinBatchN
            ),
            stringsAsFactors = FALSE
        ))
    }
    adjP <- stats::p.adjust(pVals[tested], method = "BH")
    nAssoc <- as.integer(sum(adjP < 0.05))
    data.frame(
        batch = b, nSamples = as.integer(nSamp),
        status = "described", nTested = as.integer(nTested),
        nAssociated = nAssoc, fractionAssociated = nAssoc / nTested,
        medianR2 = stats::median(r2Vals[tested], na.rm = TRUE),
        reason = "",
        stringsAsFactors = FALSE
    )
}

.buildStudyDriftBatchSummary <- function(mat, ordVec, bVec, allBatches, bCnts) {
    rows <- lapply(allBatches, function(b) {
        nS <- if (b %in% names(bCnts)) as.integer(bCnts[[b]]) else 0L
        .summarizeOneStudyDriftBatch(mat, ordVec, bVec, b, nS)
    })
    out <- do.call(rbind, rows)
    rownames(out) <- NULL
    out
}

.formatBatchShareClause <- function(batchSummary) {
    parts <- vapply(seq_len(nrow(batchSummary)), function(i) {
        r <- batchSummary[i, , drop = FALSE]
        if (identical(r$status, "described")) {
            sprintf(
                "%s %d/%d (%.1f%%)",
                r$batch, r$nAssociated, r$nTested, 100 * r$fractionAssociated
            )
        } else {
            sprintf("%s not assessed (%s)", r$batch, r$reason)
        }
    }, character(1))
    paste(parts, collapse = ", ")
}

.formatStudyDriftNote <- function(
    batchSummary, nAssoc, nTested, frac, medR2
) {
    batchTxt <- .formatBatchShareClause(batchSummary)
    sprintf(
        paste(
            "Study-sample run-order association (unranked, BH FDR < 0.05):",
            "%s; pooled %d/%d (%.1f%%, median R^2 = %.2f). %s"
        ),
        batchTxt, nAssoc, nTested, 100 * frac, medR2, .studyDriftFixedCaveat
    )
}

.buildStudyDriftTable <- function(mat, ordVec, bVec, batches) {
    nF <- nrow(mat)
    statsList <- lapply(seq_len(nF), function(i) {
        .scoreStudyDriftFeature(mat[i, ], ordVec, bVec, batches)
    })
    nBat <- vapply(statsList, `[[`, integer(1), "nBatches")
    r2Vals <- vapply(statsList, `[[`, numeric(1), "driftR2")
    rhoVals <- vapply(statsList, `[[`, numeric(1), "spearmanRho")
    pVals <- vapply(statsList, `[[`, numeric(1), "pValue")
    tested <- is.finite(pVals)
    adjP <- rep(NA_real_, nF)
    if (any(tested)) {
        adjP[tested] <- stats::p.adjust(pVals[tested], method = "BH")
    }
    fIds <- rownames(mat)
    if (is.null(fIds)) {
        fIds <- as.character(seq_len(nF))
    }
    tbl <- data.frame(
        featureId = fIds,
        nBatches = nBat,
        driftR2 = r2Vals,
        spearmanRho = rhoVals,
        pValue = pVals,
        adjPValue = adjP,
        associated = is.finite(adjP) & adjP < 0.05,
        stringsAsFactors = FALSE
    )
    ordIdx <- order(tbl$adjPValue, tbl$pValue, na.last = TRUE)
    tbl <- tbl[ordIdx, , drop = FALSE]
    rownames(tbl) <- NULL
    list(
        table = tbl,
        tested = tested,
        r2Vals = r2Vals,
        rhoVals = rhoVals
    )
}

.prepareStudyDriftInputs <- function(x, batch, from, qcSamples) {
    layerName <- .studyDriftLayerName(x, from = from)
    actFeat <- .activeFeatures(x)
    cd <- SummarizedExperiment::colData(x)
    hasBasics <- !is.null(layerName) && sum(actFeat) > 0L &&
        "injectionOrder" %in% colnames(cd)
    if (!hasBasics) {
        return(list(
            ok = FALSE,
            empty = .emptyStudyDrift(
                note = paste(
                    "Study-sample run-order association not assessed: an",
                    "assay layer, active features, and `injectionOrder` in",
                    "colData(x) are required."
                )
            )
        ))
    }
    actSamp <- .activeSamples(x)
    qcMask <- .selectSampleMask(x, "qc", qcSamples = qcSamples)
    studyMask <- actSamp & !qcMask & (.sampleRoles(x) == "study")
    ordVec <- as.numeric(cd$injectionOrder[studyMask])
    hasBatch <- !is.null(batch) && batch %in% colnames(cd)
    bVec <- if (hasBatch) {
        as.character(cd[[batch]][studyMask])
    } else {
        rep("1", sum(studyMask))
    }
    validS <- is.finite(ordVec) & !is.na(bVec)
    allBatches <- unique(bVec[!is.na(bVec)])
    bCounts <- if (any(validS)) table(bVec[validS]) else integer()
    if (length(bCounts) == 0L || max(bCounts) < .studyDriftMinBatchN) {
        bSum <- if (length(allBatches) > 0L) {
            data.frame(
                batch = allBatches,
                nSamples = vapply(allBatches, function(b) {
                    if (b %in% names(bCounts)) as.integer(bCounts[[b]]) else 0L
                }, integer(1)),
                status = rep("notAssessed", length(allBatches)),
                nTested = rep(0L, length(allBatches)),
                nAssociated = rep(NA_integer_, length(allBatches)),
                fractionAssociated = rep(NA_real_, length(allBatches)),
                medianR2 = rep(NA_real_, length(allBatches)),
                reason = rep(
                    sprintf(
                        paste(
                            "fewer than %d active study samples with finite",
                            "injectionOrder"
                        ),
                        .studyDriftMinBatchN
                    ),
                    length(allBatches)
                ),
                stringsAsFactors = FALSE
            )
        } else {
            .emptyBatchSummary()
        }
        return(list(
            ok = FALSE,
            empty = .emptyStudyDrift(
                note = sprintf(
                    paste(
                        "Study-sample run-order association not assessed:",
                        "fewer than %d active study samples with finite",
                        "`injectionOrder` in every batch (at least %d per",
                        "batch are required)."
                    ),
                    .studyDriftMinBatchN, .studyDriftMinBatchN
                ),
                batchSummary = bSum
            )
        ))
    }
    list(
        ok = TRUE, layerName = layerName, actFeat = actFeat,
        studyMask = studyMask, ordVec = ordVec, bVec = bVec,
        allBatches = allBatches, bCounts = bCounts,
        batches = names(bCounts)[bCounts >= .studyDriftMinBatchN]
    )
}

.summarizeStudyDrift <- function(built, batchSummary) {
    nTested <- sum(built$tested)
    if (nTested == 0L) {
        return(.emptyStudyDrift(
            note = sprintf(
                paste(
                    "Study-sample run-order association not assessed: no",
                    "active feature had >= %d finite non-constant study",
                    "values across >= 3 distinct injection orders in any",
                    "batch."
                ),
                .studyDriftMinBatchN
            ),
            batchSummary = batchSummary
        ))
    }
    nAssoc <- as.integer(sum(built$table$associated))
    frac <- nAssoc / nTested
    medR2 <- stats::median(built$r2Vals[built$tested], na.rm = TRUE)
    rhoOk <- built$rhoVals[built$tested]
    medRho <- if (any(is.finite(rhoOk))) {
        stats::median(abs(rhoOk), na.rm = TRUE)
    } else {
        NA_real_
    }
    list(
        checked = TRUE,
        status = "described",
        nTested = as.integer(nTested),
        nAssociated = nAssoc,
        fractionAssociated = frac,
        medianDriftR2 = medR2,
        medianAbsSpearman = medRho,
        batchSummary = batchSummary,
        featureTable = built$table,
        note = .formatStudyDriftNote(
            batchSummary, nAssoc, nTested, frac, medR2
        )
    )
}

.evaluateStudyDrift <- function(
    x, batch = "batch", from = NULL, qcSamples = NULL
) {
    prep <- .prepareStudyDriftInputs(x, batch, from, qcSamples)
    if (!isTRUE(prep$ok)) {
        return(prep$empty)
    }
    mat <- as.matrix(SummarizedExperiment::assay(x, prep$layerName))[
        prep$actFeat, prep$studyMask, drop = FALSE
    ]
    batchSummary <- .buildStudyDriftBatchSummary(
        mat, prep$ordVec, prep$bVec, prep$allBatches, prep$bCounts
    )
    built <- .buildStudyDriftTable(mat, prep$ordVec, prep$bVec, prep$batches)
    .summarizeStudyDrift(built, batchSummary)
}

.evaluateIonModeCoverage <- function(x, actFeat) {
    rd <- SummarizedExperiment::rowData(x)
    hasAnalyteMode <- "ionMode" %in% colnames(rd)
    analyteModes <- if (hasAnalyteMode) {
        table(as.character(rd$ionMode[actFeat]))
    } else {
        stats::setNames(sum(actFeat), "unspecified")
    }
    isExp <- .internalStandardsOf(x)
    if (is.null(isExp) || nrow(isExp) == 0L) {
        return(list(
            analyteCounts = as.integer(analyteModes),
            analyteModes = names(analyteModes),
            isCounts = integer(),
            isModes = character(),
            uncoveredModes = if (hasAnalyteMode) {
                names(analyteModes)
            } else {
                character()
            }
        ))
    }
    isRd <- SummarizedExperiment::rowData(isExp)
    isModes <- if ("ionMode" %in% colnames(isRd)) {
        table(as.character(isRd$ionMode))
    } else {
        stats::setNames(nrow(isExp), "unspecified")
    }
    uncov <- if (hasAnalyteMode && "ionMode" %in% colnames(isRd)) {
        setdiff(names(analyteModes), names(isModes))
    } else {
        character()
    }
    list(
        analyteCounts = stats::setNames(
            as.integer(analyteModes), names(analyteModes)
        ),
        analyteModes = names(analyteModes),
        isCounts = stats::setNames(as.integer(isModes), names(isModes)),
        isModes = names(isModes),
        uncoveredModes = uncov
    )
}

.buildReadinessRecommendations <- function(
    rolesInfo, ionInfo, designInfo, runOrderInfo, methodsTbl,
    orderAdvice = NULL, batch = "batch"
) {
    recs <- character()
    if (rolesInfo$counts[["pooledQC"]] < 3L) {
        recs <- c(recs, paste(
            "Fewer than 3 active pooled QCs: QC-based drift correction,",
            "qcRSD, and D-ratio are unavailable unless `qcSamples` is given."
        ))
    } else if (rolesInfo$qcPercent < 5) {
        recs <- c(recs, sprintf(
            "Pooled QCs represent %.1f%% of injections (< 5%% mQACC minimum).",
            rolesInfo$qcPercent
        ))
    }
    if (!rolesInfo$hasInjectionOrder) {
        recs <- c(recs, paste(
            "Add `colData(x)$injectionOrder` to unlock drift correction and",
            "run-order trajectory plots."
        ))
    }
    if (!is.null(orderAdvice)) {
        recs <- c(recs, paste(
            "`injectionOrder` holds dates, so drift correction is unavailable.",
            orderAdvice
        ))
    }
    if (length(ionInfo$uncoveredModes) > 0L) {
        recs <- c(recs, sprintf(
            paste(
                "Add internal standards in %s mode to unlock IS-based",
                "normalization for all analytes."
            ),
            paste(ionInfo$uncoveredModes, collapse = "/")
        ))
    }
    if (isTRUE(designInfo$confounded)) {
        recs <- c(recs, paste(
            "Batch and group are confounded on study samples:",
            designInfo$note
        ))
    }
    if (isTRUE(runOrderInfo$confounded)) {
        recs <- c(recs, paste(
            "Injection order and group are confounded on study samples:",
            runOrderInfo$note,
            "Avoid study-sample drift correction."
        ))
    }
    if (nrow(methodsTbl) > 0L && "available" %in% colnames(methodsTbl)) {
        nBlocked <- sum(!methodsTbl$available)
        if (nBlocked > 0L) {
            recs <- c(recs, sprintf(
                paste(
                    "%d/%d registered processing method(s) currently",
                    "unavailable; `listMethods(x = x%s)` gives the reason for",
                    "each."
                ),
                nBlocked, nrow(methodsTbl), .batchArgument(batch)
            ))
        }
    }
    recs
}

## Method availability for `x`. Samples named in `qcSamples` play the QC
## role, so availability is judged with them and with the batches of `batch`.
.listMethodsFor <- function(x, qcSamples, batch) {
    listMethods(step = NULL, x = x, qcSamples = qcSamples, batch = batch)
}

#' Check dataset metadata, sample roles, design balance, and method readiness
#'
#' Inspects a `MastroExperiment` before processing and summarizes sample
#' roles, measured covariates, and ion-mode internal standards alongside
#' registered method support and what metadata would enable remaining methods
#' (Kirwan et al. 2022), along with batch x group design balance in `$design`,
#' `injectionOrder x group` run-order balance in `$runOrder`, and within-batch
#' study-sample run-order association in `$studyDrift`. Batch
#' confounding is evaluated from empty cells, Cramér's V, and model-matrix
#' rank (`qr()`) on active study samples, rather than a chi-square p-value
#' that misses small confounded designs. Run-order balance (`$runOrder`)
#' evaluates within-batch normalized rank `R^2`, Kruskal-Wallis p-values,
#' worst-batch Bonferroni-adjusted p-value, and small-sample complete
#' separation. Study-sample run-order association (`$studyDrift`) is a
#' label-free descriptive summary applying a within-batch Blom
#' rank-normal-score orthogonal polynomial nested F-test on within-batch
#' ranked `injectionOrder` (with BH FDR < 0.05) to active study samples in
#' every batch holding at least 8 study samples. It reports per-batch shares
#' in `$batchSummary` and pooled feature statistics in `$featureTable`, with
#' plain status `"described"` or `"notAssessed"` (when no batch holds at
#' least 8 active study samples, when `injectionOrder` is absent, or when no
#' feature is testable). It gives no drift verdict and names no correction:
#' an association with run order is drift only if the order was randomized
#' with respect to the groups, and this check cannot establish that.
#'
#' @inheritParams mastroParams
#'
#' @return The input `MastroExperiment` with a `mastroDataCheck` summary
#'     stored in `results(x, "dataCheck")` and one new provenance entry. The
#'     summary holds `overview`, `roles`, `ionModes`, `design`, `runOrder`,
#'     `studyDrift`, `methodAvailability`, and `recommendations`.
#'
#' @section What it needs:
#' A `MastroExperiment` object. Pass a `colData(x)` column name in `group` to
#' run active-study design checks. This adds the batch x group confounding
#' check (`$design`) and the `injectionOrder` x `group` run-order balance
#' check (`$runOrder`).
#'
#' @references
#' Kirwan JA et al. (2022) Quality assurance and quality control reporting in
#' untargeted metabolic phenotyping: mQACC recommendations for analytical
#' quality management. *Metabolomics* 18(9):70.
#' \doi{10.1007/s11306-022-01926-3}
#'
#' @note
#' The name `checkData()` is also exported by the optional package
#' `pcaMethods`. If `pcaMethods` is attached after `MastroLab`, qualify calls
#' as `MastroLab::checkData()`.
#'
#' @family qc
#' @seealso `listMethods()`, `qcMetrics()`, `reportQC()`, and
#'     `vignette("preparing-your-data", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- checkData(exampleData(), group = "group", verbose = FALSE)
#' results(ex, "dataCheck")$design$note
checkData <- function(
    x,
    group = NULL,
    batch = "batch",
    qcSamples = NULL,
    verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    actFeat <- .activeFeatures(x)
    actSamp <- .activeSamples(x)
    roles <- .sampleRoles(x)
    cd <- SummarizedExperiment::colData(x)
    qcMask <- .selectSampleMask(x, "qc", qcSamples = qcSamples)
    nonQC <- actSamp & !qcMask
    studyMask <- nonQC & (roles == "study")
    if (!is.null(group)) {
        .extractGroupVector(x, group, studyMask)
    }

    roleCounts <- c(
        study = sum(studyMask),
        pooledQC = sum(qcMask),
        processBlank = sum(nonQC & (roles == "processBlank")),
        solventBlank = sum(nonQC & (roles == "solventBlank")),
        dilutionQC = sum(nonQC & (roles == "dilutionQC")),
        reference = sum(nonQC & (roles == "reference"))
    )
    qcPct <- if (sum(actSamp) > 0L) {
        100 * roleCounts[["pooledQC"]] / sum(actSamp)
    } else {
        0
    }
    rolesInfo <- list(
        counts = roleCounts,
        qcPercent = qcPct,
        hasInjectionOrder = "injectionOrder" %in% colnames(cd),
        hasBatch = !is.null(batch) && batch %in% colnames(cd),
        hasDilutionFactor = "dilutionFactor" %in% colnames(cd),
        measuredFactors = intersect(.measuredFactorColumns, colnames(cd))
    )
    ionInfo <- .evaluateIonModeCoverage(x, actFeat)
    designInfo <- .evaluateDesignConfounding(x, group, batch, studyMask)
    runOrderInfo <- .evaluateRunOrderBalance(x, group, batch, studyMask)
    studyDriftInfo <- .evaluateStudyDrift(
        x, batch = batch, from = NULL, qcSamples = qcSamples
    )
    methodsTbl <- .listMethodsFor(x, qcSamples, batch)
    recs <- .buildReadinessRecommendations(
        rolesInfo, ionInfo, designInfo, runOrderInfo, methodsTbl,
        orderAdvice = if (.orderHoldsDates(x, batch)) {
            .positionsAdvice(x, batch)
        },
        batch = batch
    )

    rec <- S4Vectors::metadata(x)$mastroRecord
    overview <- list(
        totalFeatures = nrow(x),
        activeFeatures = sum(actFeat),
        excludedFeatures = sum(!actFeat),
        totalSamples = ncol(x),
        activeSamples = sum(actSamp),
        excludedSamples = sum(!actSamp),
        platform = rec$platform,
        missingEncoding = rec$missingEncoding,
        nLayers = nrow(rec$layers)
    )

    checkObj <- structure(
        list(
            overview = overview,
            roles = rolesInfo,
            ionModes = ionInfo,
            design = designInfo,
            runOrder = runOrderInfo,
            studyDrift = studyDriftInfo,
            methodAvailability = methodsTbl,
            recommendations = recs
        ),
        class = "mastroDataCheck"
    )
    x <- .storeWholeResult(x, "dataCheck", checkObj, "checkData")
    recHint <- if (length(recs) > 0L) {
        " Inspect with `results(x, \"dataCheck\")$recommendations`."
    } else {
        ""
    }
    .mastroInform(
        paste0(
            "Checked data readiness: {overview$activeFeatures} active ",
            "features, {overview$activeSamples} active samples, ",
            "{length(recs)} recommendation(s).", recHint
        ),
        verbose = verbose
    )
    .logStep(
        x = x, verb = "checkData", step = "qc", method = "checkData",
        output = "dataCheck",
        parameters = list(group = group, batch = batch),
        diagnostics = list(
            confounded = designInfo$confounded,
            runOrderConfounded = runOrderInfo$confounded,
            studyDriftStatus = studyDriftInfo$status,
            nRecommendations = length(recs)
        )
    )
}
