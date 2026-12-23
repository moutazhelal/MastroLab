#' @include applyStep.R
NULL

## Sample normalization verb, pure workers, and method registrations.

.subsetRowsForFactor <- function(values, featureMask = NULL) {
    if (is.null(featureMask)) {
        return(values)
    }
    if (is.character(featureMask) && !is.null(rownames(values))) {
        keep <- rownames(values) %in% featureMask
    } else if (is.logical(featureMask) && length(featureMask) == nrow(values)) {
        keep <- featureMask
    } else {
        keep <- rep(TRUE, nrow(values))
    }
    if (sum(keep) < 5L) {
        .mastroAbort(
            c(
                "Fewer than 5 features remain in the normalization subset.",
                "i" = "Relax `featureSubset` or inspect `qcMetrics(x)`."
            ),
            class = "mastro_error_assumption"
        )
    }
    values[keep, , drop = FALSE]
}

## Symmetry factor (Low et al. 2024, doi:10.1021/acsmeasuresciau.4c00047):
## ratio of kernel-density area above vs below the modal log2 fold change
## relative to the reference spectrum (bandwidth fixed at 0.30).
## Distribution-free SE of log(SF) via binned symmetrized KDE bootstrap with a
## fixed local seed (leaves the caller's RNG stream untouched). Residuals are
## reflected around the sample median first so Gaussian, heavy-tailed t,
## Laplace, and flat uniform nulls keep calibrated bands; a directional trimmed
## mean-minus-median gate switches reflection to the KDE mode peakX when the
## sample itself rejects symmetry in the direction of log(SF).
.symmetryBootSeed <- 20261214L
## Odd grid size placing a bin center at 0 with fine resolution at low cost.
.symmetryBootNGrid <- 129L
## Bootstrap draws per sample balancing Monte Carlo SE stability against speed.
.symmetryBootDraws <- 150L
## Multiplier on bootstrap log-SF SE keeping balanced null rates near <= 5%.
.symmetryBandMult <- 2.05
## Two-sided trim for the directional mean-minus-median asymmetry gate.
.symmetryGateTrim <- 0.10
## Z-threshold for switching reflection from median to peakX (bounds uniform
## false switches below ~2% while recovering power on asymmetric mixtures).
.symmetryGateZ <- 2.6

.symmetryGridKernel <- function(z, center, bandwidth, nGrid) {
    d <- abs(z - center)
    maxD <- max(d)
    if (!is.finite(maxD) || maxD <= 0) {
        return(list(degenerate = TRUE))
    }
    lim <- maxD + 3 * bandwidth
    dx <- 2 * lim / (nGrid - 1L)
    symZ <- c(-d, d)
    pos <- (symZ + lim) / dx + 1
    idx <- pmin(pmax(as.integer(floor(pos)), 1L), nGrid - 1L)
    frac <- pmin(1, pmax(0, pos - idx))
    wGrid <- numeric(nGrid)
    for (k in seq_along(idx)) {
        i <- idx[k]
        f <- frac[k]
        wGrid[i] <- wGrid[i] + (1 - f)
        wGrid[i + 1L] <- wGrid[i + 1L] + f
    }
    prob <- pmax(0, wGrid)
    probSum <- sum(prob)
    if (!is.finite(probSum) || probSum <= 0) {
        return(list(degenerate = TRUE))
    }
    prob <- prob / probSum
    prob[prob < 1e-12] <- 0
    probSum <- sum(prob)
    if (probSum <= 0) {
        return(list(degenerate = TRUE))
    }
    prob <- prob / probSum
    kVec <- stats::dnorm((seq_len(nGrid) - 1L) * (dx / bandwidth))
    kern <- stats::toeplitz(kVec)
    list(degenerate = FALSE, prob = prob, kern = kern, lim = lim)
}

.symmetryBootSeDiff <- function(wt, lim, n, nGrid, nBoot, trim) {
    xGrid <- seq(-lim, lim, length.out = nGrid)
    wtCs <- MatrixGenerics::colCumsums(wt)
    medIdx <- max.col(t(wtCs >= (n / 2)), ties.method = "first")
    bMed <- xGrid[medIdx]
    if (trim > 0) {
        loC <- n * trim
        hiC <- n * (1 - trim)
        prevCs <- rbind(0, wtCs[-nGrid, , drop = FALSE])
        effW <- matrix(
            pmax(0, pmin(wtCs, hiC) - pmax(prevCs, loC)),
            nGrid, nBoot
        )
        bMean <- as.numeric(crossprod(xGrid, effW)) / pmax(colSums(effW), 1e-12)
    } else {
        bMean <- as.numeric(crossprod(xGrid, wt)) / n
    }
    stats::sd(bMean - bMed)
}

.symmetryBootDraw <- function(
    obj, n, nBoot, nGrid, trim = 0, wantSeDiff = FALSE
) {
    nz <- if (isTRUE(obj$degenerate)) {
        integer()
    } else {
        which(is.finite(obj$prob) & obj$prob > 0)
    }
    if (length(nz) == 0L) {
        return(list(sd = 0, seDiff = 0))
    }
    ## Pass only strictly positive bins to rmultinom() so the final non-zero
    ## bin receives the remainder directly without a 1 - pp rounding branch
    ## that differs between 64-bit (ARM64) and 80-bit (x86_64) long double.
    wtNz <- withr::with_seed(
        .symmetryBootSeed,
        stats::rmultinom(nBoot, size = n, prob = obj$prob[nz]),
        .rng_kind = "Mersenne-Twister",
        .rng_normal_kind = "Inversion",
        .rng_sample_kind = "Rejection"
    )
    densMat <- obj$kern[, nz, drop = FALSE] %*% wtNz
    pkIdx <- max.col(t(densMat), ties.method = "first")
    cs <- MatrixGenerics::colCumsums(densMat)
    tot <- cs[nGrid, ]
    cols <- seq_len(nBoot)
    al <- ifelse(pkIdx > 1L, cs[cbind(pmax(1L, pkIdx - 1L), cols)], 0)
    ar <- tot - cs[cbind(pkIdx, cols)]
    ok <- al > 0 & ar > 0
    se <- if (sum(ok) >= 10L) stats::sd(log(ar[ok] / al[ok])) else NA_real_
    seDiff <- if (isTRUE(wantSeDiff)) {
        wt <- matrix(0L, nrow = nGrid, ncol = nBoot)
        wt[nz, ] <- wtNz
        .symmetryBootSeDiff(wt, obj$lim, n, nGrid, nBoot, trim)
    } else {
        NA_real_
    }
    list(sd = se, seDiff = seDiff)
}

.symmetryGateScore <- function(z, med, sf, seDiff) {
    obsDiff <- mean(z, trim = .symmetryGateTrim) - med
    if (sign(obsDiff) != sign(log(sf))) {
        return(0)
    }
    if (!is.finite(seDiff) || seDiff <= 0) {
        return(0)
    }
    abs(obsDiff) / seDiff
}

.symmetryLogSEBoot <- function(
    z, peakX = stats::median(z), sf = NA_real_, bandwidth = 0.30,
    nBoot = .symmetryBootDraws, nGrid = .symmetryBootNGrid
) {
    n <- length(z)
    if (n < 5L) {
        return(NA_real_)
    }
    med <- stats::median(z)
    objMed <- .symmetryGridKernel(z, med, bandwidth, nGrid)
    wantGate <- is.finite(sf) && sf > 0
    bMed <- .symmetryBootDraw(
        objMed, n, nBoot, nGrid, trim = .symmetryGateTrim,
        wantSeDiff = wantGate
    )
    if (!wantGate || isTRUE(objMed$degenerate)) {
        return(bMed$sd)
    }
    if (.symmetryGateScore(z, med, sf, bMed$seDiff) > .symmetryGateZ) {
        objPk <- .symmetryGridKernel(z, peakX, bandwidth, nGrid)
        bPk <- .symmetryBootDraw(objPk, n, nBoot, nGrid)
        if (is.finite(bPk$sd)) {
            return(bPk$sd)
        }
    }
    bMed$sd
}

.computeSymmetryStats <- function(
    log2Quotients, bandwidth = 0.30, minSF = 0.80, maxSF = 1.25
) {
    nCols <- ncol(log2Quotients)
    nms <- colnames(log2Quotients)
    sf <- rep(NA_real_, nCols)
    nF <- integer(nCols)
    logSE <- rep(NA_real_, nCols)
    baseHalf <- max(abs(log(minSF)), abs(log(maxSF)))
    halfW <- rep(baseHalf, nCols)
    for (j in seq_len(nCols)) {
        z <- log2Quotients[, j]
        z <- z[is.finite(z)]
        nF[j] <- length(z)
        if (nF[j] < 5L) {
            next
        }
        dens <- stats::density(z, bw = bandwidth, n = 512L)
        peakX <- dens$x[which.max(dens$y)]
        areaLeft <- sum(dens$y[dens$x < peakX])
        areaRight <- sum(dens$y[dens$x > peakX])
        sf[j] <- if (areaLeft <= 0) NA_real_ else areaRight / areaLeft
        if (!is.finite(sf[j])) {
            next
        }
        se <- .symmetryLogSEBoot(
            z, peakX = peakX, sf = sf[j], bandwidth = bandwidth
        )
        logSE[j] <- se
        if (is.finite(se)) {
            halfW[j] <- max(baseHalf, .symmetryBandMult * se)
        }
    }
    names(sf) <- nms
    names(nF) <- nms
    names(logSE) <- nms
    lower <- stats::setNames(exp(-halfW), nms)
    upper <- stats::setNames(exp(halfW), nms)
    outside <- stats::setNames(
        is.finite(sf) & is.finite(lower) & is.finite(upper) &
            (sf < lower | sf > upper),
        nms
    )
    list(
        sf = sf, nFeatures = nF, logSE = logSE,
        lower = lower, upper = upper, outside = outside
    )
}

## Symmetry stats of differences of log values in the layer's base (`logBase`),
## converted to log2 because the bandwidth is in log2 units. NA when the base
## is not recorded (`NA`): normalized values of PQN, median, and quantile
## normalization do not depend on the base, only this diagnostic does.
.logSymmetryStats <- function(logDiffs, logBase, bandwidth = 0.30) {
    nms <- colnames(logDiffs)
    nCols <- ncol(logDiffs)
    if (is.na(logBase)) {
        naNum <- stats::setNames(rep(NA_real_, nCols), nms)
        return(list(
            sf = naNum,
            nFeatures = stats::setNames(rep(NA_integer_, nCols), nms),
            logSE = naNum, lower = naNum, upper = naNum,
            outside = stats::setNames(rep(FALSE, nCols), nms)
        ))
    }
    .computeSymmetryStats(logDiffs * log2(logBase), bandwidth = bandwidth)
}

.symmetrySummaryFrame <- function(symStats) {
    data.frame(
        sample = names(symStats$sf),
        symmetryFactor = unname(symStats$sf),
        nFeatures = unname(symStats$nFeatures),
        expectedLogSE = unname(symStats$logSE),
        expectedLower = unname(symStats$lower),
        expectedUpper = unname(symStats$upper),
        stringsAsFactors = FALSE
    )
}

.formatSymmetryHeadline <- function(badLabels, sfBad, loBad, hiBad, seBad, nF) {
    nBad <- length(badLabels)
    medN <- as.integer(round(stats::median(nF, na.rm = TRUE)))
    medSE <- stats::median(seBad, na.rm = TRUE)
    seTxt <- if (!is.finite(medSE)) {
        ""
    } else if (medSE < 0.01) {
        ", expected log-SD < 0.01"
    } else {
        sprintf(", expected log-SD %.2f", medSE)
    }
    if (nBad == 1L) {
        return(sprintf(
            paste(
                "1 sample has a symmetry factor outside the expected",
                "symmetric range: %s (symmetry factor %.2f; expected",
                "symmetric band %.2f-%.2f%s at n = %d features)."
            ),
            .formatExamples(badLabels), sfBad[1L],
            loBad[1L], hiBad[1L], seTxt, medN
        ))
    }
    sprintf(
        paste(
            "%d sample(s) have a symmetry factor outside the expected",
            "symmetric range: %s (symmetry factors %.2f-%.2f; median",
            "expected symmetric band %.2f-%.2f%s at n = %d features)."
        ),
        nBad, .formatExamples(badLabels),
        min(sfBad), max(sfBad),
        stats::median(loBad), stats::median(hiBad), seTxt, medN
    )
}

.warnUnbalancedSymmetry <- function(symStats, methodId) {
    sf <- symStats$sf
    lo <- symStats$lower
    hi <- symStats$upper
    se <- symStats$logSE
    nF <- symStats$nFeatures
    bad <- is.finite(sf) & is.finite(lo) & is.finite(hi) & (sf < lo | sf > hi)
    if (!any(bad)) {
        return(invisible(NULL))
    }
    nms <- names(sf)
    badLabels <- if (!is.null(nms)) nms[bad] else as.character(which(bad))
    .mastroWarn(
        c(
            .cliLiteral(.formatSymmetryHeadline(
                badLabels, sf[bad], lo[bad], hi[bad], se[bad], nF[bad]
            )),
            "i" = paste(
                "Strong asymmetry in log2 quotients can indicate unbalanced",
                "up/down-regulation, which can bias dilution factors",
                "(Low et al. 2024), or wide feature spread in smaller panels."
            ),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Do not switch normalization method on this warning alone;",
                    "inspect with `assessNormalization()` and",
                    "`plotSymmetry()`, compare against",
                    "`method = \"measuredFactor\"` when available, or check",
                    "`methodInfo(\"%s\")`."
                ),
                methodId
            ))
        ),
        class = "mastro_warning_assumption"
    )
}

## Group-linked asymmetry. A change that runs mostly in one direction in one
## study group skews the log2 quotients of that group's samples against the
## reference, so their symmetry factors (Low et al. 2024,
## doi:10.1021/acsmeasuresciau.4c00047) lie on one side of the other
## group's. Tested on log(SF) of the study samples with the Kruskal-Wallis
## rank test (the Wilcoxon rank-sum test for two groups); the effect size is
## the rank eta squared, (H - k + 1) / (n - k), for k groups and n samples
## (Tomczak & Tomczak 2014, Trends Sport Sci 1(21):19-25). A difference in
## dilution between the groups moves all quotients of a sample together and
## leaves its symmetry factor unchanged, so this does not respond to it.
## The diagnostic reads the group labels: it is reported and never ranks or
## selects a method. Groups with fewer than `minPerGroup` usable samples
## are left out.
.symmetryGroupEta2 <- 0.14
.symmetryGroupAlpha <- 0.01

## Minimum Kruskal-Wallis p-value achievable for group sizes `sizes` under
## complete separation with no ties (identical across all contiguous block
## permutations of the rank line).
.symmetryMinAchievableP <- function(sizes) {
    s <- sort(as.numeric(sizes), decreasing = TRUE)
    k <- length(s)
    n <- sum(s)
    if (k < 2L || n <= k) {
        return(1)
    }
    ord <- numeric(k)
    lo <- 1L
    hi <- k
    for (i in seq_len(k)) {
        if (i %% 2L == 1L) {
            ord[lo] <- s[i]
            lo <- lo + 1L
        } else {
            ord[hi] <- s[i]
            hi <- hi - 1L
        }
    }
    ends <- cumsum(ord)
    starts <- c(0, ends[-k])
    meanRanks <- starts + (ord + 1) / 2
    hMax <- (12 / (n * (n + 1))) * sum(ord * meanRanks^2) - 3 * (n + 1)
    stats::pchisq(max(0, hMax), df = k - 1L, lower.tail = FALSE)
}

.symmetryByGroup <- function(sf, groupVec, minPerGroup = 3L) {
    notDone <- function(why) {
        list(computed = FALSE, reason = why, usesLabels = TRUE)
    }
    if (is.null(groupVec)) {
        return(notDone("no group column"))
    }
    g <- as.character(groupVec)
    ok <- is.finite(sf) & sf > 0 & !is.na(g) & nzchar(g)
    tab <- table(g[ok])
    tab <- tab[tab >= minPerGroup]
    if (length(tab) < 2L) {
        return(notDone(sprintf(
            "fewer than 2 groups with at least %d usable samples",
            minPerGroup
        )))
    }
    use <- ok & g %in% names(tab)
    lsf <- log(unname(sf[use]))
    if (length(unique(lsf)) < 2L) {
        return(notDone("the symmetry factors are all equal"))
    }
    kw <- stats::kruskal.test(lsf, factor(g[use]))
    n <- length(lsf)
    k <- length(tab)
    eta2 <- max(0, (unname(kw$statistic) - k + 1) / (n - k))
    med <- tapply(unname(sf[use]), g[use], stats::median)
    sizes <- as.integer(tab[names(med)])
    minP <- .symmetryMinAchievableP(sizes)
    exactP <- if (k == 2L && n <= 40L && length(unique(lsf)) == n) {
        stats::wilcox.test(lsf ~ factor(g[use]), exact = TRUE)$p.value
    } else {
        NA_real_
    }
    list(
        computed = TRUE, reason = "", usesLabels = TRUE, nSamples = n,
        groups = data.frame(
            group = names(med), n = sizes,
            medianSymmetryFactor = as.numeric(med), stringsAsFactors = FALSE
        ),
        statistic = unname(kw$statistic), pValue = kw$p.value,
        exactPValue = exactP, minAchievableP = minP,
        underpowered = isTRUE(minP >= .symmetryGroupAlpha),
        etaSquared = eta2,
        strong = isTRUE(kw$p.value < .symmetryGroupAlpha) &&
            eta2 >= .symmetryGroupEta2
    )
}

## Dilution-invariant bimodal shift detector for one-sided regulation between
## two groups (at least 30% of the features in the smaller mode), where
## single-sample symmetry factors can return near 1.0 despite strong PQN/median
## bias. Each sample column is centered by its median so pure dilution
## differences cancel identically; the per-feature group-median differences are
## then checked for two well-separated modes straddling the overall mean
## difference.
.bimodalPairDelta <- function(zc, idx1, idx2) {
    m1 <- zc[, idx1, drop = FALSE]
    m2 <- zc[, idx2, drop = FALSE]
    n1 <- rowSums(is.finite(m1))
    n2 <- rowSums(is.finite(m2))
    keep <- (n1 >= min(3L, length(idx1))) & (n2 >= min(3L, length(idx2)))
    if (sum(keep) < 20L) {
        return(NULL)
    }
    m1 <- m1[keep, , drop = FALSE]
    m2 <- m2[keep, , drop = FALSE]
    delta <- MatrixGenerics::rowMedians(m1, na.rm = TRUE) -
        MatrixGenerics::rowMedians(m2, na.rm = TRUE)
    fin <- is.finite(delta)
    if (sum(fin) < 20L) {
        return(NULL)
    }
    mad1 <- MatrixGenerics::rowMads(m1[fin, , drop = FALSE], na.rm = TRUE)
    mad2 <- MatrixGenerics::rowMads(m2[fin, , drop = FALSE], na.rm = TRUE)
    seVec <- sqrt(mad1^2 / n1[keep][fin] + mad2^2 / n2[keep][fin])
    noiseSE <- stats::median(seVec, na.rm = TRUE)
    if (!is.finite(noiseSE) || noiseSE <= 0) {
        minN <- min(length(idx1), length(idx2))
        noiseSE <- stats::mad(delta[fin]) / sqrt(minN)
    }
    if (!is.finite(noiseSE) || noiseSE <= 0) {
        return(NULL)
    }
    list(delta = delta[fin], noiseSE = noiseSE)
}

.scoreBimodalDensity <- function(delta, noiseSE, g1, g2, valleyMax) {
    bw <- max(0.25, 1.5 * noiseSE)
    dens <- stats::density(delta, bw = bw, n = 512L)
    pk <- which(diff(sign(diff(dens$y))) == -2L) + 1L
    if (length(pk) < 2L) {
        return(list(
            detected = FALSE, pair = c(g1, g2), peakGapLog2 = 0,
            valleyRatio = 1, minorModeShare = 0, noiseSE = noiseSE,
            nFeatures = length(delta)
        ))
    }
    top2 <- sort(pk[order(dens$y[pk], decreasing = TRUE)[seq_len(2L)]])
    p1 <- top2[1L]
    p2 <- top2[2L]
    vIdx <- p1 + which.min(dens$y[p1:p2]) - 1L
    vRatio <- dens$y[vIdx] / min(dens$y[p1], dens$y[p2])
    muD <- mean(delta)
    minSide <- max(0.35, 1.8 * noiseSE)
    straddles <- dens$x[p1] <= (muD - minSide) && dens$x[p2] >= (muD + minSide)
    gap <- dens$x[p2] - dens$x[p1]
    shareLeft <- mean(delta <= dens$x[vIdx])
    minShare <- min(shareLeft, 1 - shareLeft)
    passed <- c(
        isTRUE(straddles), vRatio < valleyMax, gap >= 0.85,
        (gap / noiseSE) >= 4.5, minShare >= 0.30
    )
    list(
        detected = all(passed), pair = c(g1, g2), peakGapLog2 = gap,
        valleyRatio = vRatio, minorModeShare = minShare,
        peakPositions = c(dens$x[p1], dens$x[p2]),
        valleyPosition = dens$x[vIdx], noiseSE = noiseSE,
        nFeatures = length(delta)
    )
}

.bimodalPairCheck <- function(zc, idx1, idx2, g1, g2, valleyMax) {
    pairDat <- .bimodalPairDelta(zc, idx1, idx2)
    if (is.null(pairDat)) {
        return(NULL)
    }
    .scoreBimodalDensity(
        pairDat$delta, pairDat$noiseSE, g1, g2, valleyMax
    )
}

.isBetterBimodalCand <- function(cand, best) {
    if (is.null(best)) {
        return(TRUE)
    }
    if (isTRUE(cand$detected) && !isTRUE(best$detected)) {
        return(TRUE)
    }
    identical(cand$detected, best$detected) &&
        cand$peakGapLog2 > best$peakGapLog2
}

.bimodalBestPair <- function(zc, g, ok, gNames, valleyMax) {
    best <- NULL
    nG <- length(gNames)
    for (a in seq_len(nG - 1L)) {
        idx1 <- which(ok & g == gNames[a])
        for (b in (a + 1L):nG) {
            idx2 <- which(ok & g == gNames[b])
            cand <- .bimodalPairCheck(
                zc, idx1, idx2, gNames[a], gNames[b], valleyMax
            )
            if (!is.null(cand) && .isBetterBimodalCand(cand, best)) {
                best <- cand
            }
        }
    }
    best
}

.detectBimodalGroupShift <- function(log2Mat, groupVec, minPerGroup = 3L) {
    notDone <- function(why) {
        list(
            computed = FALSE, detected = FALSE, reason = why,
            usesLabels = TRUE
        )
    }
    badMat <- is.null(log2Mat) || !is.matrix(log2Mat) || nrow(log2Mat) < 20L
    if (badMat) {
        return(notDone("fewer than 20 features"))
    }
    if (is.null(groupVec) || length(groupVec) != ncol(log2Mat)) {
        return(notDone("no group column"))
    }
    g <- as.character(groupVec)
    ok <- !is.na(g) & nzchar(g)
    tab <- table(g[ok])
    tab <- tab[tab >= minPerGroup]
    if (length(tab) < 2L) {
        return(notDone(sprintf(
            "fewer than 2 groups with at least %d usable samples",
            minPerGroup
        )))
    }
    colMed <- MatrixGenerics::colMedians(log2Mat, na.rm = TRUE)
    zc <- sweep(log2Mat, 2L, colMed, "-")
    gNames <- names(tab)
    nPairs <- as.integer(length(gNames) * (length(gNames) - 1L) / 2L)
    valleyMax <- if (nPairs > 1L) 0.55 else 0.65
    best <- .bimodalBestPair(zc, g, ok, gNames, valleyMax)
    if (is.null(best)) {
        return(notDone("fewer than 20 comparable features"))
    }
    c(list(computed = TRUE, reason = "", usesLabels = TRUE), best)
}

## The groups with their median symmetry factor and size, as one phrase.
.formatSymmetryGroups <- function(groups) {
    paste(sprintf(
        "%s %.2f (n = %d)", groups$group, groups$medianSymmetryFactor,
        groups$n
    ), collapse = ", ")
}

.symmetryByGroupHeadline <- function(res, groupCol, modeTxt = "") {
    sprintf(
        paste(
            "The symmetry factor differs between the groups of `%s`%s:",
            "median %s; rank eta squared = %.2f, Kruskal-Wallis p = %.2g."
        ),
        groupCol, modeTxt, .formatSymmetryGroups(res$groups),
        res$etaSquared, res$pValue
    )
}

## The symmetry summaries of the last step record, one per ion mode ("" when
## the step ran on one mode).
.lastSymmetrySummaries <- function(x) {
    prov <- S4Vectors::metadata(x)$mastroRecord$provenance
    diag <- prov[[length(prov)]]$diagnostics
    byMode <- diag$diagnosticsByMode
    if (!is.null(byMode) && length(byMode) > 0L) {
        out <- lapply(byMode, `[[`, "symmetrySummary")
        return(Filter(Negate(is.null), out))
    }
    if (is.null(diag$symmetrySummary)) {
        return(list())
    }
    list(diag$symmetrySummary)
}

.bimodalShiftHeadline <- function(bim, groupCol, modeTxt = "") {
    sprintf(
        paste(
            "Per-feature group differences in `%s` (%s vs %s)%s split into",
            "two modes separated by %.2f log2 units (smaller mode",
            "%.0f%% of %d features)."
        ),
        groupCol, bim$pair[1L], bim$pair[2L], modeTxt,
        bim$peakGapLog2, 100 * bim$minorModeShare, bim$nFeatures
    )
}

.studyLog2ModeSlices <- function(x, fromLayer, groupCol, qcSamples) {
    if (is.null(fromLayer)) {
        return(NULL)
    }
    if (!fromLayer %in% SummarizedExperiment::assayNames(x)) {
        return(NULL)
    }
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    lRow <- tbl[tbl$name == fromLayer, , drop = FALSE]
    if (nrow(lRow) != 1L) {
        return(NULL)
    }
    actFeat <- .activeFeatures(x)
    studyMask <- .activeSamples(x) &
        .selectSampleMask(x, "study", qcSamples = qcSamples)
    if (sum(actFeat) < 20L || sum(studyMask) < 6L) {
        return(NULL)
    }
    mat <- as.matrix(SummarizedExperiment::assay(x, fromLayer))[
        actFeat, studyMask, drop = FALSE
    ]
    log2Mat <- .toLog2Matrix(mat, .rowScaleSpec(lRow[1L, , drop = FALSE]))
    grp <- as.character(SummarizedExperiment::colData(x)[[groupCol]][studyMask])
    rd <- SummarizedExperiment::rowData(x)
    hasMulti <- "ionMode" %in% colnames(rd) &&
        length(unique(as.character(rd$ionMode[actFeat]))) > 1L
    modeList <- if (hasMulti) {
        im <- as.character(rd$ionMode[actFeat])
        uModes <- unique(im)
        stats::setNames(lapply(uModes, function(m) which(im == m)), uModes)
    } else {
        stats::setNames(list(seq_len(nrow(log2Mat))), "")
    }
    list(log2Mat = log2Mat, grp = grp, modeList = modeList)
}

.emitBimodalShiftWarning <- function(bim, groupCol, m, methodId) {
    modeTxt <- if (nzchar(m)) sprintf(" (%s mode)", m) else ""
    .mastroWarn(
        c(
            .cliLiteral(.bimodalShiftHeadline(bim, groupCol, modeTxt)),
            "i" = paste(
                "When a large part of the features shifts together in one",
                "group, the single-sample symmetry factor can stay near",
                "1.0 while balanced-change normalizations remain biased",
                "and modal estimators can split between the two peaks."
            ),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Compare against `method = \"measuredFactor\"` when",
                    "a measured dilution is available, inspect the",
                    "quotients with `assessNormalization()` and",
                    "`plotSymmetry(x, byGroup = TRUE)`, or see",
                    "`methodInfo(\"%s\")`."
                ),
                methodId
            ))
        ),
        class = "mastro_warning_assumption"
    )
}

.warnBimodalGroupShift <- function(
    x, methodId, groupCol, qcSamples, fromLayer, strongModes
) {
    slices <- .studyLog2ModeSlices(x, fromLayer, groupCol, qcSamples)
    if (is.null(slices)) {
        return(invisible(NULL))
    }
    modeList <- slices$modeList
    for (idx in seq_along(modeList)) {
        m <- names(modeList)[idx]
        if (m %in% strongModes) {
            next
        }
        bim <- .detectBimodalGroupShift(
            slices$log2Mat[modeList[[idx]], , drop = FALSE], slices$grp
        )
        if (isTRUE(bim$detected)) {
            .emitBimodalShiftWarning(bim, groupCol, m, methodId)
        }
    }
    invisible(NULL)
}

## After a normalization that computed symmetry factors: warn when they
## differ between the study groups (`.symmetryByGroup()`), or when the
## dilution-invariant per-feature differences split into two separate modes.
## Silent when there is no group column or the comparison cannot be made.
.warnSymmetryByGroup <- function(
    x, methodId, groupCol, qcSamples = NULL, fromLayer = NULL
) {
    cd <- SummarizedExperiment::colData(x)
    sums <- .lastSymmetrySummaries(x)
    if (length(sums) == 0L || !groupCol %in% colnames(cd)) {
        return(invisible(NULL))
    }
    study <- colnames(x)[.selectSampleMask(x, "study", qcSamples = qcSamples)]
    grp <- stats::setNames(as.character(cd[[groupCol]]), colnames(x))
    strongModes <- character()
    detailBullet <- if (identical(methodId, "mdfc")) {
        paste(
            "MDFC estimates each sample's factor from the modal log2",
            "quotient, which is less sensitive than the median to moderate",
            "one-sided change, but strong group-linked asymmetry can still",
            "flatten or split the quotient mode."
        )
    } else {
        paste(
            "A change that runs mostly in one direction in one group",
            "shifts that group's quotients against the reference. A",
            "factor taken from their median then moves the other",
            "features of those samples the opposite way, and features",
            "that do not differ between the groups can appear changed.",
            "A factor taken from their mode is affected as well, less so",
            "when few features change."
        )
    }
    for (m in seq_along(sums)) {
        fr <- sums[[m]][sums[[m]]$sample %in% study, , drop = FALSE]
        res <- .symmetryByGroup(fr$symmetryFactor, grp[fr$sample])
        if (!isTRUE(res$strong)) {
            next
        }
        mode <- names(sums)[m]
        modeKey <- if (length(mode) == 1L && !is.na(mode)) mode else ""
        strongModes <- c(strongModes, modeKey)
        modeTxt <- if (nzchar(modeKey)) {
            sprintf(" (%s mode)", modeKey)
        } else {
            ""
        }
        .mastroWarn(
            c(
                .cliLiteral(.symmetryByGroupHeadline(res, groupCol, modeTxt)),
                "i" = detailBullet,
                "i" = .cliLiteral(sprintf(
                    paste(
                        "Do not switch normalization method on this warning",
                        "alone; compare against `method = \"measuredFactor\"`",
                        "when a measured dilution is available, inspect the",
                        "quotients with `assessNormalization()` and",
                        "`plotSymmetry()`, or see `methodInfo(\"%s\")`.",
                        "Agreement between normalizations that share the",
                        "assumption of balanced change does not confirm it."
                    ),
                    methodId
                ))
            ),
            class = "mastro_warning_assumption"
        )
    }
    .warnBimodalGroupShift(
        x, methodId, groupCol, qcSamples, fromLayer, strongModes
    )
    invisible(NULL)
}

## The symmetry stats the warning names (PQN, MDFC, median, quantile, total
## sum, and MSTUS normalization): blanks (`processBlank`, `solventBlank`) are
## left out, as they are left out of the reference. The stored factors keep
## every sample.
.nonBlankSymmetry <- function(symStats, sampleRoles = NULL) {
    n <- length(symStats$sf)
    if (is.null(sampleRoles) || length(sampleRoles) != n) {
        return(symStats)
    }
    keep <- !as.character(sampleRoles) %in% c("processBlank", "solventBlank")
    lapply(symStats, function(v) v[keep])
}

## Logical mask of blank sample roles (`processBlank` / `solventBlank`).
.isBlankRole <- function(sampleRoles, nCol) {
    if (is.null(sampleRoles) || length(sampleRoles) != nCol) {
        return(rep(FALSE, nCol))
    }
    as.character(sampleRoles) %in% c("processBlank", "solventBlank")
}

## Columns over which feature detection is measured by `median`, `totalSum`,
## and `mstus`: `fitOn` during held-out isolation, otherwise all active
## non-blank, non-dilution samples (falling back to all columns when none
## remain or when `sampleRoles` is not supplied).
.detectionFitColumns <- function(
    fitOn, nCol, sampleRoles = NULL, isolateFitMask = FALSE
) {
    if (isTRUE(isolateFitMask)) {
        return(fitOn)
    }
    if (is.null(sampleRoles) || length(sampleRoles) != nCol) {
        return(seq_len(nCol))
    }
    roles <- as.character(sampleRoles)
    keep <- which(!(roles %in% c(
        "processBlank", "solventBlank", "dilutionQC"
    )))
    if (length(keep) == 0L) {
        keep <- which(!(roles %in% c("processBlank", "solventBlank")))
    }
    if (length(keep) == 0L) seq_len(nCol) else keep
}

.warnUnmeasurableBlanks <- function(blankIds, methodLabel, ionMode = NULL) {
    if (length(blankIds) == 0L) {
        return(invisible(NULL))
    }
    modeTxt <- if (!is.null(ionMode) && nzchar(ionMode)) {
        sprintf(" in %s mode", ionMode)
    } else {
        ""
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%s could not estimate factors%s for %d sparse blank",
                    "sample(s) (%s); those blank columns were set to NA."
                ),
                methodLabel, modeTxt, length(blankIds),
                .formatExamples(blankIds)
            )),
            "i" = paste(
                "Exclude blanks before normalizing with `filterSamples()`,",
                "or ignore blank columns downstream."
            )
        ),
        class = "mastro_warning_requirement"
    )
    invisible(NULL)
}

## A sample factor that rests on fewer than 5 values (the minimum the
## symmetry factor and the modal fold change already require of a sample) is
## not trustworthy: the samples are named in a warning and returned.
.warnSparseFactors <- function(
    nValues, sampleIds, methodLabel, aboveLimit = NULL, ionMode = NULL,
    sampleRoles = NULL
) {
    isBlank <- .isBlankRole(sampleRoles, length(nValues))
    sparse <- nValues < 5L & !(nValues == 0L & isBlank)
    ids <- if (!is.null(sampleIds)) {
        sampleIds[sparse]
    } else {
        as.character(which(sparse))
    }
    modeTxt <- if (!is.null(ionMode) && nzchar(ionMode)) {
        sprintf(" in %s mode", ionMode)
    } else {
        ""
    }
    if (any(sparse)) {
        subAbove <- if (!is.null(aboveLimit)) {
            aboveLimit[, sparse, drop = FALSE]
        } else {
            NULL
        }
        if (!is.null(subAbove) && any(subAbove)) {
            info <- .summarizeAboveLimit(subAbove)
            .mastroWarn(
                c(
                    .cliLiteral(sprintf(
                        paste(
                            "%d sample(s) have fewer than 5 values behind",
                            "the %s%s: %s."
                        ),
                        sum(sparse), methodLabel, modeTxt, .formatExamples(ids)
                    )),
                    "x" = .cliLiteral(sprintf(
                        paste(
                            "A factor estimated from so few features is",
                            "unreliable; missing entries include %s (%s),",
                            "which MastroLab never fills and `qcMetrics()`",
                            "counts as detected by default."
                        ),
                        .aboveLimitCountText(info),
                        .formatExamples(info$features)
                    )),
                    "i" = .cliLiteral(sprintf(
                        paste(
                            "Exclude these sample(s) explicitly with",
                            "`filterSamples(x, useQCFlags = FALSE,",
                            "exclude = %s)`."
                        ),
                        .excludeAdviceArg(ids)
                    ))
                ),
                class = "mastro_warning_requirement"
            )
            return(ids)
        }
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "%d sample(s) have fewer than 5 values behind",
                        "the %s%s: %s."
                    ),
                    sum(sparse), methodLabel, modeTxt, .formatExamples(ids)
                )),
                "x" = "A factor estimated from so few features is unreliable.",
                "i" = .cliLiteral(sprintf(
                    paste(
                        "Check why these samples miss most features, or",
                        "exclude them first with `filterSamples(x,",
                        "useQCFlags = FALSE, exclude = %s)`."
                    ),
                    .excludeAdviceArg(ids)
                ))
            ),
            class = "mastro_warning_requirement"
        )
    }
    ids
}

## Identity baseline: returns unmodified intensities.
.normNone <- function(values, fitOn = seq_len(ncol(values))) {
    list(
        values = values,
        factors = stats::setNames(rep(1, ncol(values)), colnames(values)),
        learned = list()
    )
}

.normNoneLog <- function(values, fitOn = seq_len(ncol(values))) {
    list(
        values = values,
        factors = stats::setNames(rep(0, ncol(values)), colnames(values)),
        learned = list()
    )
}

## Probabilistic quotient normalization (Dieterle et al. 2006,
## doi:10.1021/ac051632c): reference = feature-wise median over `fitOn`,
## sample factor = median(sample / reference), normalized = sample / factor.
## The log-scale form subtracts the median difference instead; its symmetry
## factors are computed on log2 differences whatever the layer's base
## (`logBase`), because their bandwidth is fixed in log2 units. The values do
## not depend on the base, so with an unknown base (`NA`) only the symmetry
## factors are skipped (`.logSymmetryStats()`).
.checkSampleNormFactors <- function(
    factors, obsCounts, sampleIds, methodLabel, isLog = FALSE, ionMode = NULL,
    sampleRoles = NULL
) {
    zeroObs <- obsCounts == 0L
    badFac <- if (isLog) {
        !is.finite(factors)
    } else {
        !is.finite(factors) | factors <= 0
    }
    bad <- zeroObs | badFac
    if (!any(bad)) {
        return(factors)
    }
    isBlank <- .isBlankRole(sampleRoles, length(factors))
    badBlanks <- bad & isBlank
    badNonBlank <- bad & !isBlank
    if (any(badBlanks) && !any(badNonBlank)) {
        blankIds <- if (!is.null(sampleIds)) {
            sampleIds[badBlanks]
        } else {
            as.character(which(badBlanks))
        }
        factors[badBlanks] <- NA_real_
        .warnUnmeasurableBlanks(blankIds, methodLabel, ionMode = ionMode)
        return(factors)
    }
    badReport <- if (any(badNonBlank)) badNonBlank else bad
    ids <- if (!is.null(sampleIds)) {
        sampleIds[badReport]
    } else {
        as.character(which(badReport))
    }
    modeTxt <- if (!is.null(ionMode) && nzchar(ionMode)) {
        sprintf(" in %s mode", ionMode)
    } else {
        ""
    }
    msg <- if (any(zeroObs & badReport)) {
        sprintf(
            paste(
                "%s cannot estimate dilution factors%s for %d sample(s) with",
                "0 usable observations or invalid totals: %s."
            ),
            methodLabel, modeTxt, length(ids), .formatExamples(ids)
        )
    } else {
        sprintf(
            paste(
                "%s computed non-positive or non-finite dilution factors%s",
                "for %d sample(s): %s."
            ),
            methodLabel, modeTxt, length(ids), .formatExamples(ids)
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(msg),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Exclude empty or unmeasurable samples first with",
                    "`filterSamples(x, useQCFlags = FALSE, exclude = %s)`",
                    "before normalizing."
                ),
                .excludeAdviceArg(ids)
            ))
        ),
        class = "mastro_error_assumption"
    )
}

.quotientSupportSummary <- function(
    obsCounts, sampleIds, nActiveMode, nSubsetMode, nRefFeatures
) {
    sIds <- if (!is.null(sampleIds)) {
        sampleIds
    } else {
        as.character(seq_along(obsCounts))
    }
    list(
        nActiveFeatures = as.integer(nActiveMode),
        nSubsetFeatures = as.integer(nSubsetMode),
        nReferenceFeatures = as.integer(nRefFeatures),
        minUsableQuotients = as.integer(min(obsCounts)),
        medianUsableQuotients = as.numeric(stats::median(obsCounts)),
        maxUsableQuotients = as.integer(max(obsCounts)),
        perSampleUsableQuotients = stats::setNames(as.integer(obsCounts), sIds),
        sparseSamples = sIds[obsCounts < 5L],
        singleQuotientSamples = sIds[obsCounts == 1L]
    )
}

.normPQN <- function(
    values, fitOn = seq_len(ncol(values)), featureMask = NULL,
    sampleRoles = NULL, aboveLimit = NULL, ionMode = NULL
) {
    subVals <- .subsetRowsForFactor(values, featureMask)
    if (nrow(subVals) < 2L) {
        .mastroAbort(
            paste(
                "PQN cannot run on fewer than 2 features in a mode",
                "(a single feature divides by itself)."
            ),
            class = "mastro_error_requirement"
        )
    }
    subAbove <- if (!is.null(aboveLimit)) {
        .subsetRowsForFactor(aboveLimit, featureMask)
    } else {
        NULL
    }
    refSpec <- MatrixGenerics::rowMedians(
        subVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec) & refSpec > 0
    quotients <- subVals[validRef, , drop = FALSE] / refSpec[validRef]
    obsCounts <- colSums(is.finite(quotients))
    factors <- MatrixGenerics::colMedians(quotients, na.rm = TRUE)
    names(factors) <- colnames(values)
    factors <- .checkSampleNormFactors(
        factors, obsCounts, colnames(values), "PQN", isLog = FALSE,
        ionMode = ionMode, sampleRoles = sampleRoles
    )
    sparse <- .warnSparseFactors(
        obsCounts, colnames(values), "PQN factor",
        if (!is.null(subAbove)) subAbove[validRef, , drop = FALSE] else NULL,
        ionMode = ionMode, sampleRoles = sampleRoles
    )
    qSup <- .quotientSupportSummary(
        obsCounts, colnames(values), nrow(values), nrow(subVals), sum(validRef)
    )
    sym <- .computeSymmetryStats(log2(quotients))
    .warnUnbalancedSymmetry(.nonBlankSymmetry(sym, sampleRoles), "pqn")
    list(
        values = sweep(values, 2L, factors, "/"),
        factors = factors,
        learned = list(
            referenceSpectrum = refSpec, symmetryFactors = sym$sf,
            sparseFactorSamples = sparse, quotientSupport = qSup
        ),
        diagnostics = list(
            quotientSupport = qSup,
            symmetrySummary = .symmetrySummaryFrame(sym)
        )
    )
}

.normPQNLog <- function(
    values, fitOn = seq_len(ncol(values)), featureMask = NULL, logBase = 2,
    sampleRoles = NULL, aboveLimit = NULL, ionMode = NULL
) {
    subVals <- .subsetRowsForFactor(values, featureMask)
    if (nrow(subVals) < 2L) {
        .mastroAbort(
            paste(
                "PQN cannot run on fewer than 2 features in a mode",
                "(a single feature subtracts itself)."
            ),
            class = "mastro_error_requirement"
        )
    }
    subAbove <- if (!is.null(aboveLimit)) {
        .subsetRowsForFactor(aboveLimit, featureMask)
    } else {
        NULL
    }
    refSpec <- MatrixGenerics::rowMedians(
        subVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec)
    diffs <- subVals - refSpec
    obsCounts <- colSums(is.finite(diffs))
    shifts <- MatrixGenerics::colMedians(diffs, na.rm = TRUE)
    names(shifts) <- colnames(values)
    shifts <- .checkSampleNormFactors(
        shifts, obsCounts, colnames(values), "PQN", isLog = TRUE,
        ionMode = ionMode, sampleRoles = sampleRoles
    )
    sparse <- .warnSparseFactors(
        obsCounts, colnames(values), "PQN factor", subAbove,
        ionMode = ionMode, sampleRoles = sampleRoles
    )
    qSup <- .quotientSupportSummary(
        obsCounts, colnames(values), nrow(values), nrow(subVals), sum(validRef)
    )
    sym <- .logSymmetryStats(diffs, logBase)
    .warnUnbalancedSymmetry(.nonBlankSymmetry(sym, sampleRoles), "pqn")
    list(
        values = sweep(values, 2L, shifts, "-"),
        factors = shifts,
        learned = list(
            referenceSpectrum = refSpec, symmetryFactors = sym$sf,
            sparseFactorSamples = sparse, quotientSupport = qSup
        ),
        diagnostics = list(
            quotientSupport = qSup,
            symmetrySummary = .symmetrySummaryFrame(sym)
        )
    )
}

## Maximal density fold change (Yu & Huan 2022,
## doi:10.1093/bioinformatics/btac355; Low et al. 2024,
## doi:10.1021/acsmeasuresciau.4c00047): modal log2 quotient at fixed
## kernel bandwidth (default 0.30, never tuned with group labels).
.modalLog2Shift <- function(log2Mat, bandwidth = 0.30) {
    shifts <- vapply(seq_len(ncol(log2Mat)), function(j) {
        z <- log2Mat[, j]
        z <- z[is.finite(z)]
        if (length(z) < 5L) {
            return(NA_real_)
        }
        dens <- stats::density(z, bw = bandwidth, n = 512L)
        dens$x[which.max(dens$y)]
    }, numeric(1))
    names(shifts) <- colnames(log2Mat)
    shifts
}

.normMDFC <- function(
    values,
    fitOn = seq_len(ncol(values)),
    bandwidth = 0.30,
    featureMask = NULL,
    sampleRoles = NULL,
    ionMode = NULL
) {
    subVals <- .subsetRowsForFactor(values, featureMask)
    refSpec <- MatrixGenerics::rowMedians(
        subVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec) & refSpec > 0
    log2Quot <- log2(subVals[validRef, , drop = FALSE] / refSpec[validRef])
    obsCounts <- colSums(is.finite(log2Quot))
    log2Shifts <- .modalLog2Shift(log2Quot, bandwidth = bandwidth)
    factors <- 2^log2Shifts
    bad <- !is.finite(factors) | factors <= 0
    if (any(bad)) {
        isBlank <- .isBlankRole(sampleRoles, length(factors))
        badBlanks <- bad & isBlank
        badNonBlank <- bad & !isBlank
        if (any(badBlanks) && !any(badNonBlank)) {
            factors[badBlanks] <- NA_real_
            .warnUnmeasurableBlanks(
                .sampleLabels(values, which(badBlanks)), "MDFC",
                ionMode = ionMode
            )
        } else {
            badIds <- .sampleLabels(
                values, which(if (any(badNonBlank)) badNonBlank else bad)
            )
            .mastroAbort(
                c(
                    .cliLiteral(sprintf(
                        paste(
                            "MDFC could not estimate modal dilution factors",
                            "for %d sample(s): %s."
                        ),
                        length(badIds), .formatExamples(badIds)
                    )),
                    "i" = .cliLiteral(sprintf(
                        paste(
                            "Exclude sparse sample(s) first with",
                            "`filterSamples(x, useQCFlags = FALSE,",
                            "exclude = %s)`."
                        ),
                        .excludeAdviceArg(badIds)
                    ))
                ),
                class = "mastro_error_assumption"
            )
        }
    }
    qSup <- .quotientSupportSummary(
        obsCounts, colnames(values), nrow(values), nrow(subVals), sum(validRef)
    )
    sym <- .computeSymmetryStats(log2Quot, bandwidth = bandwidth)
    .warnUnbalancedSymmetry(.nonBlankSymmetry(sym, sampleRoles), "mdfc")
    list(
        values = sweep(values, 2L, factors, "/"),
        factors = factors,
        learned = list(
            referenceSpectrum = refSpec,
            bandwidth = bandwidth,
            symmetryFactors = sym$sf,
            quotientSupport = qSup
        ),
        diagnostics = list(
            quotientSupport = qSup,
            symmetrySummary = .symmetrySummaryFrame(sym)
        )
    )
}

## Log-scale form: the kernel bandwidth (0.30) is in log2 units, so the
## differences are converted to log2 (times log2(`logBase`)) for the mode and
## the symmetry factor, and the modal shift is converted back.
.normMDFCLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    bandwidth = 0.30,
    featureMask = NULL,
    logBase = 2,
    sampleRoles = NULL,
    ionMode = NULL
) {
    subVals <- .subsetRowsForFactor(values, featureMask)
    refSpec <- MatrixGenerics::rowMedians(
        subVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec)
    toLog2 <- log2(logBase)
    log2Diffs <- (subVals - refSpec) * toLog2
    obsCounts <- colSums(is.finite(log2Diffs))
    shifts <- .modalLog2Shift(log2Diffs, bandwidth = bandwidth) / toLog2
    bad <- !is.finite(shifts)
    if (any(bad)) {
        isBlank <- .isBlankRole(sampleRoles, length(shifts))
        badBlanks <- bad & isBlank
        badNonBlank <- bad & !isBlank
        if (any(badBlanks) && !any(badNonBlank)) {
            shifts[badBlanks] <- NA_real_
            .warnUnmeasurableBlanks(
                .sampleLabels(values, which(badBlanks)), "MDFC",
                ionMode = ionMode
            )
        } else {
            badIds <- .sampleLabels(
                values, which(if (any(badNonBlank)) badNonBlank else bad)
            )
            .mastroAbort(
                c(
                    .cliLiteral(sprintf(
                        paste(
                            "MDFC could not estimate modal dilution factors",
                            "for %d sample(s): %s."
                        ),
                        length(badIds), .formatExamples(badIds)
                    )),
                    "i" = .cliLiteral(sprintf(
                        paste(
                            "Exclude sparse sample(s) first with",
                            "`filterSamples(x, useQCFlags = FALSE,",
                            "exclude = %s)`."
                        ),
                        .excludeAdviceArg(badIds)
                    ))
                ),
                class = "mastro_error_assumption"
            )
        }
    }
    qSup <- .quotientSupportSummary(
        obsCounts, colnames(values), nrow(values), nrow(subVals), sum(validRef)
    )
    sym <- .computeSymmetryStats(log2Diffs, bandwidth = bandwidth)
    .warnUnbalancedSymmetry(.nonBlankSymmetry(sym, sampleRoles), "mdfc")
    list(
        values = sweep(values, 2L, shifts, "-"),
        factors = shifts,
        learned = list(
            referenceSpectrum = refSpec,
            bandwidth = bandwidth,
            symmetryFactors = sym$sf,
            quotientSupport = qSup
        ),
        diagnostics = list(
            quotientSupport = qSup,
            symmetrySummary = .symmetrySummaryFrame(sym)
        )
    )
}

## Keeps the features observed in at least `minDetection` of the detection
## columns (`fitOn` during held-out isolation, otherwise active non-blank,
## non-dilution samples).
.filterByDetection <- function(mat, minDetection, methodLabel, fitOn = NULL) {
    detMat <- if (is.null(fitOn)) mat else mat[, fitOn, drop = FALSE]
    detRate <- rowMeans(!is.na(detMat))
    keep <- detRate >= minDetection
    if (sum(keep) < 5L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Only %d features meet `minDetection = %.2f` for %s.",
                    sum(keep), minDetection, methodLabel
                )),
                "x" = paste(
                    "Detection is measured over active non-blank,",
                    "non-dilution samples (or the fitting subset)."
                ),
                "i" = "Lower `minDetection` explicitly or filter sparse rows."
            ),
            class = "mastro_error_assumption"
        )
    }
    mat[keep, , drop = FALSE]
}

## Sample median normalization (Craig et al. 2006, doi:10.1021/ac0519312):
## factor_j = median of sample j / median of those medians over `fitOn`,
## computed on features observed in at least `minDetection` (0.95) of the
## active non-blank, non-dilution samples, so left censoring cannot inflate
## sample medians.
.normMedian <- function(
    values,
    fitOn = seq_len(ncol(values)),
    minDetection = 0.95,
    featureMask = NULL,
    sampleRoles = NULL,
    aboveLimit = NULL,
    isolateFitMask = FALSE,
    ionMode = NULL
) {
    symVals <- .subsetRowsForFactor(values, featureMask)
    detFit <- .detectionFitColumns(
        fitOn, ncol(values), sampleRoles, isolateFitMask
    )
    subVals <- .filterByDetection(symVals, minDetection, "median", detFit)
    subAbove <- if (!is.null(aboveLimit)) {
        aboveLimit[rownames(subVals), , drop = FALSE]
    } else {
        NULL
    }
    obsCounts <- colSums(is.finite(subVals))
    rawMed <- MatrixGenerics::colMedians(subVals, na.rm = TRUE)
    targetMed <- stats::median(rawMed[fitOn], na.rm = TRUE)
    if (!is.finite(targetMed) || targetMed <= 0) {
        .mastroAbort(
            "Median normalization reference median is missing or non-positive.",
            class = "mastro_error_assumption"
        )
    }
    factors <- rawMed / targetMed
    names(factors) <- colnames(values)
    factors <- .checkSampleNormFactors(
        factors, obsCounts, colnames(values), "Median normalization",
        isLog = FALSE, ionMode = ionMode, sampleRoles = sampleRoles
    )
    sparse <- .warnSparseFactors(
        obsCounts, colnames(values), "median", subAbove, ionMode = ionMode,
        sampleRoles = sampleRoles
    )
    qSup <- .quotientSupportSummary(
        obsCounts, colnames(values), nrow(values), nrow(subVals), nrow(subVals)
    )
    refSpec <- MatrixGenerics::rowMedians(
        symVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec) & refSpec > 0
    sym <- .computeSymmetryStats(
        log2(symVals[validRef, , drop = FALSE] / refSpec[validRef])
    )
    .warnUnbalancedSymmetry(.nonBlankSymmetry(sym, sampleRoles), "median")
    list(
        values = sweep(values, 2L, factors, "/"),
        factors = factors,
        learned = list(
            targetMedian = targetMed, symmetryFactors = sym$sf,
            sparseFactorSamples = sparse, quotientSupport = qSup
        ),
        diagnostics = list(
            quotientSupport = qSup,
            symmetrySummary = .symmetrySummaryFrame(sym)
        )
    )
}

## Log-scale form: subtracts each sample's median shift instead of dividing
## by its factor. Its symmetry factors, as for PQN's log form, are skipped
## when the layer's base is unknown; the values do not depend on it.
.normMedianLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    minDetection = 0.95,
    featureMask = NULL,
    logBase = 2,
    sampleRoles = NULL,
    aboveLimit = NULL,
    isolateFitMask = FALSE,
    ionMode = NULL
) {
    symVals <- .subsetRowsForFactor(values, featureMask)
    detFit <- .detectionFitColumns(
        fitOn, ncol(values), sampleRoles, isolateFitMask
    )
    subVals <- .filterByDetection(symVals, minDetection, "median", detFit)
    subAbove <- if (!is.null(aboveLimit)) {
        aboveLimit[rownames(subVals), , drop = FALSE]
    } else {
        NULL
    }
    obsCounts <- colSums(is.finite(subVals))
    rawMed <- MatrixGenerics::colMedians(subVals, na.rm = TRUE)
    targetMed <- stats::median(rawMed[fitOn], na.rm = TRUE)
    if (!is.finite(targetMed)) {
        .mastroAbort(
            "Median normalization reference median is missing.",
            class = "mastro_error_assumption"
        )
    }
    shifts <- rawMed - targetMed
    names(shifts) <- colnames(values)
    shifts <- .checkSampleNormFactors(
        shifts, obsCounts, colnames(values), "Median normalization",
        isLog = TRUE, ionMode = ionMode, sampleRoles = sampleRoles
    )
    sparse <- .warnSparseFactors(
        obsCounts, colnames(values), "median", subAbove, ionMode = ionMode,
        sampleRoles = sampleRoles
    )
    qSup <- .quotientSupportSummary(
        obsCounts, colnames(values), nrow(values), nrow(subVals), nrow(subVals)
    )
    refSpec <- MatrixGenerics::rowMedians(
        symVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    sym <- .logSymmetryStats(symVals - refSpec, logBase)
    .warnUnbalancedSymmetry(.nonBlankSymmetry(sym, sampleRoles), "median")
    list(
        values = sweep(values, 2L, shifts, "-"),
        factors = shifts,
        learned = list(
            targetMedian = targetMed, symmetryFactors = sym$sf,
            sparseFactorSamples = sparse, quotientSupport = qSup
        ),
        diagnostics = list(
            quotientSupport = qSup,
            symmetrySummary = .symmetrySummaryFrame(sym)
        )
    )
}

## Total-sum normalization (Craig et al. 2006, doi:10.1021/ac0519312):
## factor_j = sum of sample j / median of the sums over `fitOn`, and
## normalized sample = sample / factor_j. The sum runs over the features
## observed in every sample (after any feature subset): sums over different
## features are not comparable (complete features, or a stated subset).
## Linear scale only.
.completeRowsForSum <- function(subVals, subAbove = NULL, fitOn = NULL) {
    chkMat <- if (is.null(fitOn)) subVals else subVals[, fitOn, drop = FALSE]
    complete <- rowSums(is.na(chkMat)) == 0L
    if (!any(complete)) {
        if (!is.null(subAbove) && any(subAbove)) {
            info <- .summarizeAboveLimit(subAbove, subVals)
            remCols <- !colnames(subVals) %in% info$samples
            canDrop <- sum(remCols) >= 2L &&
                any(rowSums(is.na(subVals[, remCols, drop = FALSE])) == 0L)
            advice <- if (canDrop) {
                sprintf(
                    paste(
                        "Exclude the affected sample(s) explicitly with",
                        "`filterSamples(x, useQCFlags = FALSE, exclude = %s)`,",
                        "or choose an NA-tolerant method",
                        "(`listMethods(\"normalization\", x)`, e.g. \"pqn\"",
                        "or \"median\")."
                    ),
                    .excludeAdviceArg(info$samples)
                )
            } else {
                paste(
                    "Total-sum normalization needs at least one complete",
                    "feature across all samples and above-limit cells stay",
                    "empty; choose an NA-tolerant method",
                    "(`listMethods(\"normalization\", x)`, e.g. \"pqn\"",
                    "or \"median\")."
                )
            }
            .mastroAbort(
                c(
                    "No feature is observed in every sample for the total sum.",
                    "x" = .cliLiteral(sprintf(
                        paste(
                            "Missing entries include %s (%s), which MastroLab",
                            "never fills and `qcMetrics()` counts as detected",
                            "by default; sums over different features are not",
                            "comparable."
                        ),
                        .aboveLimitCountText(info),
                        .formatExamples(info$features)
                    )),
                    "i" = .cliLiteral(advice)
                ),
                class = "mastro_error_requirement"
            )
        }
        missPerFeat <- rowSums(is.na(chkMat))
        bestIdx <- which.min(missPerFeat)
        dropNames <- colnames(chkMat)[is.na(chkMat[bestIdx, ])]
        altMethod <- if (nrow(subVals) >= 20L) "pqn" else "mstus"
        canDrop <- length(dropNames) > 0L &&
            (ncol(chkMat) - length(dropNames)) >= 2L
        adv <- if (canDrop) {
            sprintf(
                paste(
                    "Exclude incomplete sample(s) with",
                    "`filterSamples(x, useQCFlags = FALSE, exclude = %s)`,",
                    "or use `normalizeSamples(x, method = \"%s\")`."
                ),
                .excludeAdviceArg(dropNames), altMethod
            )
        } else {
            sprintf(
                paste(
                    "Use an NA-tolerant method such as",
                    "`normalizeSamples(x, method = \"%s\")`."
                ),
                altMethod
            )
        }
        .mastroAbort(
            c(
                "No feature is observed in every sample for the total sum.",
                "x" = paste(
                    "Sums taken over different features in different",
                    "samples are not comparable dilution estimates."
                ),
                "i" = .cliLiteral(adv)
            ),
            class = "mastro_error_requirement"
        )
    }
    complete
}

.totalSumFactors <- function(subVals, complete, fitOn) {
    compMat <- subVals[complete, , drop = FALSE]
    fitMat <- compMat[, fitOn, drop = FALSE]
    fitComplete <- colSums(is.na(fitMat)) == 0L
    if (any(fitComplete)) {
        targetSum <- stats::median(
            MatrixGenerics::colSums2(fitMat[, fitComplete, drop = FALSE]),
            na.rm = TRUE
        )
    } else {
        targetSum <- stats::median(
            MatrixGenerics::colSums2(fitMat, na.rm = TRUE), na.rm = TRUE
        )
    }
    factors <- MatrixGenerics::colSums2(compMat) / targetSum
    partialCols <- which(colSums(is.na(compMat)) > 0L)
    if (length(partialCols) > 0L) {
        for (j in partialCols) {
            colV <- compMat[, j]
            obsJ <- !is.na(colV)
            if (!any(obsJ)) {
                factors[j] <- NA_real_
            } else {
                fitSub <- fitMat[obsJ, , drop = FALSE]
                okFit <- colSums(is.na(fitSub)) == 0L
                if (!any(okFit)) {
                    factors[j] <- NA_real_
                } else {
                    refJ <- stats::median(
                        MatrixGenerics::colSums2(fitSub[, okFit, drop = FALSE]),
                        na.rm = TRUE
                    )
                    factors[j] <- sum(colV[obsJ]) / refJ
                }
            }
        }
    }
    names(factors) <- colnames(subVals)
    list(factors = factors, targetSum = targetSum)
}

.normTotalSum <- function(
    values, fitOn = seq_len(ncol(values)), featureMask = NULL,
    aboveLimit = NULL, isolateFitMask = FALSE, ionMode = NULL,
    sampleRoles = NULL
) {
    subVals <- .subsetRowsForFactor(values, featureMask)
    subAbove <- if (!is.null(aboveLimit)) {
        .subsetRowsForFactor(aboveLimit, featureMask)
    } else {
        NULL
    }
    detFit <- .detectionFitColumns(
        fitOn, ncol(values), sampleRoles, isolateFitMask
    )
    complete <- .completeRowsForSum(subVals, subAbove, fitOn = detFit)
    ts <- .totalSumFactors(subVals, complete, fitOn)
    factors <- ts$factors
    obsCounts <- colSums(is.finite(subVals[complete, , drop = FALSE]))
    factors <- .checkSampleNormFactors(
        factors, obsCounts, colnames(values), "Total-sum normalization",
        isLog = FALSE, ionMode = ionMode, sampleRoles = sampleRoles
    )
    sparse <- .warnSparseFactors(
        obsCounts, colnames(values), "total-sum factor",
        if (!is.null(subAbove)) subAbove[complete, , drop = FALSE] else NULL,
        ionMode = ionMode, sampleRoles = sampleRoles
    )
    refSpec <- MatrixGenerics::rowMedians(
        subVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec) & refSpec > 0
    sym <- if (sum(validRef) >= 5L) {
        s <- .computeSymmetryStats(
            log2(subVals[validRef, , drop = FALSE] / refSpec[validRef])
        )
        .warnUnbalancedSymmetry(.nonBlankSymmetry(s, sampleRoles), "totalSum")
        s
    } else {
        NULL
    }
    list(
        values = sweep(values, 2L, factors, "/"),
        factors = factors,
        learned = c(
            list(
                targetSum = ts$targetSum,
                nFeaturesUsed = sum(complete),
                nFeaturesIncomplete = sum(!complete),
                sparseFactorSamples = sparse
            ),
            if (!is.null(sym)) list(symmetryFactors = sym$sf)
        ),
        diagnostics = if (!is.null(sym)) {
            list(symmetrySummary = .symmetrySummaryFrame(sym))
        }
    )
}

## MS total useful signal (Warrack et al. 2009,
## doi:10.1016/j.jchromb.2009.01.007): sum over features detected in at least
## `minDetection` (0.90) of active non-blank, non-dilution samples; never
## lowers threshold silently.
.normMSTUS <- function(
    values,
    fitOn = seq_len(ncol(values)),
    minDetection = 0.90,
    featureMask = NULL,
    aboveLimit = NULL,
    isolateFitMask = FALSE,
    ionMode = NULL,
    sampleRoles = NULL
) {
    subVals <- .subsetRowsForFactor(values, featureMask)
    detFit <- .detectionFitColumns(
        fitOn, ncol(values), sampleRoles, isolateFitMask
    )
    useful <- .filterByDetection(subVals, minDetection, "MSTUS", detFit)
    subAbove <- if (!is.null(aboveLimit)) {
        aboveLimit[rownames(useful), , drop = FALSE]
    } else {
        NULL
    }
    obsCounts <- colSums(is.finite(useful))
    sums <- MatrixGenerics::colSums2(useful, na.rm = TRUE)
    sums[obsCounts == 0L] <- NA_real_
    targetSum <- stats::median(sums[fitOn], na.rm = TRUE)
    if (!is.finite(targetSum) || targetSum <= 0) {
        .mastroAbort(
            "MSTUS reference total useful signal is missing or non-positive.",
            class = "mastro_error_assumption"
        )
    }
    factors <- sums / targetSum
    names(factors) <- colnames(values)
    factors <- .checkSampleNormFactors(
        factors, obsCounts, colnames(values), "MSTUS", isLog = FALSE,
        ionMode = ionMode, sampleRoles = sampleRoles
    )
    sparse <- .warnSparseFactors(
        obsCounts, colnames(values), "useful-signal sum",
        subAbove, ionMode = ionMode, sampleRoles = sampleRoles
    )
    refSpec <- MatrixGenerics::rowMedians(
        subVals[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec) & refSpec > 0
    sym <- if (sum(validRef) >= 5L) {
        s <- .computeSymmetryStats(
            log2(subVals[validRef, , drop = FALSE] / refSpec[validRef])
        )
        .warnUnbalancedSymmetry(.nonBlankSymmetry(s, sampleRoles), "mstus")
        s
    } else {
        NULL
    }
    list(
        values = sweep(values, 2L, factors, "/"),
        factors = factors,
        learned = c(
            list(
                targetSum = targetSum,
                minDetection = minDetection,
                nUsefulFeatures = nrow(useful),
                sparseFactorSamples = sparse
            ),
            if (!is.null(sym)) list(symmetryFactors = sym$sf)
        ),
        diagnostics = if (!is.null(sym)) {
            list(symmetrySummary = .symmetrySummaryFrame(sym))
        }
    )
}

## Measured physical/physiological sample factor (Chetwynd et al. 2016,
## doi:10.1016/j.chroma.2015.12.056; Rosen Vollmar et al. 2019,
## doi:10.3390/metabo9100198): factor_j = v_j / median(v over `fitOn`), and
## normalized sample = sample / factor_j. The log-scale form subtracts
## log(factor_j) in the layer's own base (`logBase`); a factor feature read
## from a log layer is already in log units, so its shift is v_j minus its
## median over `fitOn`. Assumes analytes scale in proportion to the measured
## factor. A sample whose factor is missing or not positive cannot be
## normalized: its values become NA and it is named in a warning.
.warnMissingFactors <- function(
    valid, sampleIds, alreadyWarned = character(), nonPosMask = NULL
) {
    if (all(valid)) {
        return(character())
    }
    badIdx <- which(!valid)
    bad <- if (!is.null(sampleIds)) sampleIds[badIdx] else as.character(badIdx)
    keepWarn <- !bad %in% alreadyWarned
    toWarn <- bad[keepWarn]
    if (length(toWarn) > 0L) {
        hasNonPos <- !is.null(nonPosMask) && any(nonPosMask[badIdx[keepWarn]])
        exclArg <- .excludeAdviceArg(toWarn)
        hint <- if (hasNonPos) {
            .cliLiteral(sprintf(
                paste(
                    "Supply positive, finite factor values (non-positive",
                    "values cannot scale intensities), or exclude these",
                    "samples first with `filterSamples(x, useQCFlags =",
                    "FALSE, exclude = %s)`."
                ),
                exclArg
            ))
        } else {
            .cliLiteral(sprintf(
                paste(
                    "Supply the missing factor values (the `colData(x)`",
                    "column, or the factor feature), or exclude these",
                    "samples first with `filterSamples(x, useQCFlags =",
                    "FALSE, exclude = %s)`."
                ),
                exclArg
            ))
        }
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    "%d sample(s) have no usable measured factor: %s.",
                    length(toWarn), .formatExamples(toWarn)
                )),
                "x" = paste(
                    "They cannot be normalized, so their values are NA in the",
                    "new layer."
                ),
                "i" = hint
            ),
            class = "mastro_warning_requirement"
        )
    }
    bad
}

.referenceFactor <- function(factorValues, valid, fitOn) {
    fitVals <- factorValues[fitOn][valid[fitOn]]
    if (length(fitVals) == 0L) {
        .mastroAbort(
            c(
                "No usable measured factor found in the reference samples.",
                "x" = paste(
                    "The reference value is the median factor of those",
                    "samples, so at least one must be finite and positive."
                ),
                "i" = "Check the factor column in `colData(x)`."
            ),
            class = "mastro_error_assumption"
        )
    }
    stats::median(fitVals)
}

.measuredFactorLearned <- function(
    refVal, factorColumn, factorFeature, noFactor
) {
    out <- list(
        referenceFactor = refVal,
        factorSource = if (!is.null(factorFeature)) {
            factorFeature
        } else {
            factorColumn
        },
        samplesWithoutFactor = noFactor
    )
    if (is.null(factorFeature) && "specificGravity" %in% factorColumn) {
        out$specificGravityTransform <- "SG - 1"
    }
    out
}

.normMeasuredFactor <- function(
    values,
    fitOn = seq_len(ncol(values)),
    factorColumn = NULL,
    factorFeature = NULL,
    alreadyApplied = FALSE,
    factorValues = NULL,
    factorColumnUsed = factorColumn,
    factorWarnedSamples = character(),
    factorUnscaledMask = NULL,
    factorNonPositiveMask = NULL
) {
    if (isTRUE(alreadyApplied)) {
        return(.normNone(values, fitOn))
    }
    unscaled <- if (is.null(factorUnscaledMask)) {
        rep(FALSE, ncol(values))
    } else {
        as.logical(factorUnscaledMask)
    }
    valid <- !unscaled & is.finite(factorValues) & factorValues > 0
    nonPos <- (!is.na(factorValues) & factorValues <= 0) |
        if (!is.null(factorNonPositiveMask)) {
            as.logical(factorNonPositiveMask)
        } else {
            FALSE
        }
    refVal <- .referenceFactor(factorValues, valid, fitOn)
    noFactor <- .warnMissingFactors(
        valid | unscaled, colnames(values), factorWarnedSamples,
        nonPosMask = nonPos
    )
    factors <- rep(NA_real_, ncol(values))
    factors[valid] <- factorValues[valid] / refVal
    factors[unscaled] <- 1
    names(factors) <- colnames(values)
    list(
        values = sweep(values, 2L, factors, "/"),
        factors = factors,
        learned = .measuredFactorLearned(
            refVal, factorColumnUsed, factorFeature, noFactor
        )
    )
}

.normMeasuredFactorLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    factorColumn = NULL,
    factorFeature = NULL,
    alreadyApplied = FALSE,
    factorValues = NULL,
    logBase = 2,
    factorColumnUsed = factorColumn,
    factorWarnedSamples = character(),
    factorUnscaledMask = NULL,
    factorNonPositiveMask = NULL
) {
    if (isTRUE(alreadyApplied)) {
        return(.normNoneLog(values, fitOn))
    }
    unscaled <- if (is.null(factorUnscaledMask)) {
        rep(FALSE, ncol(values))
    } else {
        as.logical(factorUnscaledMask)
    }
    inLogUnits <- !is.null(factorFeature)
    valid <- !unscaled & is.finite(factorValues) &
        (inLogUnits | factorValues > 0)
    nonPos <- (!inLogUnits & !is.na(factorValues) & factorValues <= 0) |
        if (!is.null(factorNonPositiveMask)) {
            as.logical(factorNonPositiveMask)
        } else {
            FALSE
        }
    refVal <- .referenceFactor(factorValues, valid, fitOn)
    noFactor <- .warnMissingFactors(
        valid | unscaled, colnames(values), factorWarnedSamples,
        nonPosMask = nonPos
    )
    shifts <- rep(NA_real_, ncol(values))
    shifts[valid] <- if (inLogUnits) {
        factorValues[valid] - refVal
    } else {
        log(factorValues[valid] / refVal, base = logBase)
    }
    shifts[unscaled] <- 0
    names(shifts) <- colnames(values)
    list(
        values = sweep(values, 2L, shifts, "-"),
        factors = shifts,
        learned = .measuredFactorLearned(
            refVal, factorColumnUsed, factorFeature, noFactor
        )
    )
}

## Single or mapped internal-standard normalization (Sysi-Aho et al. 2007,
## doi:10.1186/1471-2105-8-93): divides analytes by a named standard, a
## feature-to-standard map, or the geometric mean of same-mode standards,
## rescaled to intensity units via the median over `fitOn`.

## Geometric mean of strictly positive, finite internal-standard intensities
## per sample (`NA_real_` when a sample has no positive finite standard).
.positiveISGeoMean <- function(isMat) {
    pos <- isMat
    pos[!is.finite(pos) | pos <= 0] <- NA_real_
    logPos <- log(pos)
    vapply(seq_len(ncol(logPos)), function(j) {
        col <- logPos[, j]
        fin <- col[is.finite(col)]
        if (length(fin) == 0L) NA_real_ else exp(mean(fin))
    }, numeric(1))
}

.warnUnusableISSamples <- function(colNames, badIdx) {
    if (length(badIdx) == 0L) {
        return(character())
    }
    badIds <- if (!is.null(colNames)) colNames[badIdx] else as.character(badIdx)
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%d sample(s) have missing or non-positive internal",
                    "standard(s); affected feature values were set to",
                    "missing (NA): %s."
                ),
                length(badIds), .formatExamples(badIds)
            )),
            "i" = "Check `altExp(x, \"internal_standards\")` for those samples."
        ),
        class = "mastro_warning_requirement"
    )
    badIds
}

.resolveISProfile <- function(isValues, standard, nRows) {
    if (is.null(isValues) || nrow(isValues) == 0L) {
        .mastroAbort(
            "Internal-standard matrix is empty for this ion mode.",
            class = "mastro_error_requirement"
        )
    }
    if (!is.null(standard)) {
        if (!standard %in% rownames(isValues)) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "Internal standard \"%s\" not found in this ion mode.",
                    standard
                )),
                class = "mastro_error_input"
            )
        }
        prof <- as.numeric(isValues[standard, ])
        prof[!is.finite(prof) | prof <= 0] <- NA_real_
        return(list(profile = prof, used = standard))
    }
    list(profile = .positiveISGeoMean(isValues), used = rownames(isValues))
}

## Above-limit warning for features left unnormalized due to sparse fitting
## values: explains that "aboveLOQ" cells stay empty (not filled by
## `imputeMissing()` and counted as detected by `qcMetrics()`), counts cells
## and features, and gives explicit-exclusion advice.
.warnUnchangedAboveLimit <- function(ids, reason, nRows, subAbove) {
    info <- .summarizeAboveLimit(subAbove)
    advice <- if (!is.null(nRows) && nRows > length(ids)) {
        sprintf(
            paste(
                "Exclude those feature(s) explicitly with",
                "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`."
            ),
            .excludeAdviceArg(ids)
        )
    } else {
        paste(
            "Excluding those feature(s) would leave no active features;",
            "values above the upper limit stay empty."
        )
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "%d feature(s) %s and were left unnormalized: %s.",
                length(ids), reason, .formatExamples(ids)
            )),
            "x" = .cliLiteral(sprintf(
                paste(
                    "Missing entries in the fitting samples include %s (%s),",
                    "which stay empty (not filled by `imputeMissing()` and",
                    "counted as detected by `qcMetrics()` by default, so",
                    "plain `filterFeatures(x)` keeps them)."
                ),
                .aboveLimitCountText(info), .formatExamples(info$features)
            )),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_warning_requirement"
    )
}

## Features an internal-standard method left unchanged are named in a
## warning and returned, so the provenance records them.
.warnFeaturesUnchanged <- function(
    ids, reason, fix, aboveLimit = NULL, nRows = NULL
) {
    if (length(ids) == 0L) {
        return(invisible(NULL))
    }
    if (!is.null(aboveLimit) && any(aboveLimit)) {
        .warnUnchangedAboveLimit(ids, reason, nRows, aboveLimit)
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "%d feature(s) %s and were left unnormalized: %s.",
                length(ids), reason, .formatExamples(ids)
            )),
            "i" = fix
        ),
        class = "mastro_warning_requirement"
    )
}

## Per-feature standards from `standardMap` (feature ID -> standard ID). A
## feature mapped to a standard that is not among this ion mode's standards
## stops the run; a feature without an entry is left unchanged and named.
.checkStandardMap <- function(values, standardMap, isValues) {
    mapped <- unname(standardMap[rownames(values)])
    unknown <- setdiff(unique(mapped[!is.na(mapped)]), rownames(isValues))
    if (length(unknown) > 0L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "`standardMap` names unknown internal standard(s): %s.",
                    .formatExamples(unknown)
                )),
                "x" = paste(
                    "A feature can only be corrected by a standard measured",
                    "in its own ion mode."
                ),
                "i" = .cliLiteral(sprintf(
                    "Standards available for these features: %s.",
                    .formatExamples(rownames(isValues))
                ))
            ),
            class = "mastro_error_input"
        )
    }
    unmapped <- rownames(values)[is.na(mapped)]
    .warnFeaturesUnchanged(
        unmapped, "have no internal standard in `standardMap`",
        "Add them to `standardMap`, or exclude them with `filterFeatures()`."
    )
    list(mapped = mapped, unmapped = unmapped)
}

.applyStandardMap <- function(values, fitOn, standardMap, isValues, onLog) {
    chk <- .checkStandardMap(values, standardMap, isValues)
    out <- values
    badRef <- character()
    badCols <- integer()
    badFeats <- character()
    featIds <- .orDefault(rownames(values), as.character(seq_len(nrow(values))))
    for (i in which(!is.na(chk$mapped))) {
        sVec <- as.numeric(isValues[chk$mapped[i], ])
        sVec[!is.finite(sVec) | (!onLog & sVec <= 0)] <- NA_real_
        sMed <- stats::median(sVec[fitOn], na.rm = TRUE)
        if (!is.finite(sMed) || (!onLog && sMed <= 0)) {
            badRef <- c(badRef, featIds[i])
            next
        }
        ok <- is.finite(sVec)
        if (any(!ok)) {
            badCols <- union(badCols, which(!ok))
            badFeats <- c(badFeats, featIds[i])
            out[i, !ok] <- NA_real_
        }
        if (onLog) {
            out[i, ok] <- values[i, ok] - (sVec[ok] - sMed)
        } else {
            out[i, ok] <- values[i, ok] / (sVec[ok] / sMed)
        }
    }
    .warnFeaturesUnchanged(
        badRef, "have no positive finite internal standard in the reference",
        "Check `altExp(x, \"internal_standards\")` for those standards."
    )
    missingCols <- .warnUnusableISSamples(colnames(values), sort(badCols))
    list(
        values = out,
        learned = list(
            standardMap = standardMap,
            unmappedFeatures = chk$unmapped,
            missingISSamples = missingCols,
            affectedFeatures = unique(badFeats)
        )
    )
}

.formatMissingISEntry <- function(stdNames, mCol, label) {
    mStds <- paste(stdNames[mCol], collapse = ", ")
    if (!is.null(label) && nzchar(label)) {
        sprintf("%s (%s)", label, mStds)
    } else {
        mStds
    }
}

.collectMissingISDetails <- function(
    isValues, sampleIds, onLog, label = NULL, partialOnly = FALSE
) {
    empty <- data.frame(
        sample = character(), missing = character(), status = character(),
        stringsAsFactors = FALSE
    )
    if (is.null(isValues) || nrow(isValues) == 0L || ncol(isValues) == 0L) {
        return(empty)
    }
    miss <- if (isTRUE(onLog)) {
        !is.finite(isValues)
    } else {
        !is.finite(isValues) | isValues <= 0
    }
    stdNames <- .orDefault(
        rownames(isValues), as.character(seq_len(nrow(isValues)))
    )
    sIds <- .orDefault(sampleIds, as.character(seq_len(ncol(isValues))))
    hitCols <- vapply(seq_len(ncol(isValues)), function(j) {
        mCol <- miss[, j]
        if (isTRUE(partialOnly)) any(mCol) && any(!mCol) else any(mCol)
    }, logical(1L))
    hitIdx <- which(hitCols)
    if (length(hitIdx) == 0L) {
        return(empty)
    }
    details <- vapply(hitIdx, function(j) {
        .formatMissingISEntry(stdNames, miss[, j], label)
    }, character(1L))
    statuses <- vapply(hitIdx, function(j) {
        if (all(miss[, j])) "uncovered" else "partial"
    }, character(1L))
    data.frame(
        sample = sIds[hitIdx], missing = details, status = statuses,
        stringsAsFactors = FALSE
    )
}

.extractMissingISFrames <- function(diag) {
    frames <- list()
    byMode <- diag$diagnosticsByMode
    if (!is.null(byMode) && length(byMode) > 0L) {
        for (m in names(byMode)) {
            df <- byMode[[m]]$missingStandardDetails
            if (is.data.frame(df) && nrow(df) > 0L) {
                frames[[length(frames) + 1L]] <- df
            }
        }
    } else {
        dfTop <- diag$missingStandardDetails
        if (is.data.frame(dfTop) && nrow(dfTop) > 0L) {
            frames[[1L]] <- dfTop
        }
    }
    frames
}

.formatPerSampleMissingIS <- function(df) {
    uSamps <- unique(df$sample)
    vapply(uSamps, function(s) {
        items <- unique(df$missing[df$sample == s])
        sprintf("\"%s\" [%s]", s, paste(items, collapse = "; "))
    }, character(1L))
}

.warnMissingISInSamples <- function(x, method) {
    if (!method %in% c("internalStandard", "lipidClassIS")) {
        return(invisible(NULL))
    }
    prov <- S4Vectors::metadata(x)$mastroRecord$provenance
    diag <- prov[[length(prov)]]$diagnostics
    if (is.null(diag)) {
        return(invisible(NULL))
    }
    frames <- .extractMissingISFrames(diag)
    if (length(frames) == 0L) {
        return(invisible(NULL))
    }
    allDf <- do.call(rbind, frames)
    kindTxt <- if (identical(method, "lipidClassIS")) {
        "lipid-class internal standard(s)"
    } else {
        "pooled internal standard(s)"
    }
    partDf <- allDf[allDf$status == "partial", , drop = FALSE]
    uncDf <- allDf[allDf$status == "uncovered", , drop = FALSE]
    lines <- character()
    if (nrow(partDf) > 0L) {
        perPart <- .formatPerSampleMissingIS(partDf)
        lines <- c(lines, .cliLiteral(sprintf(
            paste(
                "%d sample(s) are missing %s and were normalized using only",
                "the remaining measured standard(s): %s."
            ),
            length(perPart), kindTxt, paste(perPart, collapse = ", ")
        )))
    }
    if (nrow(uncDf) > 0L) {
        perUnc <- .formatPerSampleMissingIS(uncDf)
        uncLine <- if (identical(method, "lipidClassIS")) {
            .cliLiteral(sprintf(
                paste(
                    "%d sample(s) lack every internal standard of that class;",
                    "affected feature values were set to missing (NA): %s."
                ),
                length(perUnc), paste(perUnc, collapse = ", ")
            ))
        } else {
            .cliLiteral(sprintf(
                paste(
                    "%d sample(s) lack every pooled internal standard;",
                    "affected feature values were set to missing (NA): %s."
                ),
                length(perUnc), paste(perUnc, collapse = ", ")
            ))
        }
        lines <- if (length(lines) == 0L) uncLine else c(lines, "!" = uncLine)
    }
    .mastroWarn(
        c(
            lines,
            "i" = paste(
                "Inspect `altExp(x, \"internal_standards\")` for those",
                "samples before comparing them with samples that measured",
                "the full standard panel."
            )
        ),
        class = "mastro_warning_requirement"
    )
    invisible(NULL)
}

.normInternalStandard <- function(
    values,
    fitOn = seq_len(ncol(values)),
    standard = NULL,
    standardMap = NULL,
    isValues = NULL
) {
    if (!is.null(standardMap)) {
        return(.applyStandardMap(
            values, fitOn, standardMap, isValues, onLog = FALSE
        ))
    }
    resolved <- .resolveISProfile(isValues, standard, nrow(values))
    sMed <- stats::median(resolved$profile[fitOn], na.rm = TRUE)
    if (!is.finite(sMed) || sMed <= 0) {
        .mastroAbort(
            paste(
                "Internal-standard reference median is missing or",
                "non-positive over `fitOn`."
            ),
            class = "mastro_error_requirement"
        )
    }
    badIdx <- which(!is.finite(resolved$profile))
    missingSamples <- .warnUnusableISSamples(colnames(values), badIdx)
    partMiss <- if (is.null(standard)) {
        .collectMissingISDetails(
            isValues, colnames(values), onLog = FALSE, partialOnly = TRUE
        )
    } else {
        NULL
    }
    factors <- resolved$profile / sMed
    factors[badIdx] <- NA_real_
    names(factors) <- colnames(values)
    featIds <- .orDefault(rownames(values), as.character(seq_len(nrow(values))))
    list(
        values = sweep(values, 2L, factors, "/"),
        factors = factors,
        learned = list(
            standardsUsed = resolved$used,
            medianIS = sMed,
            missingISSamples = missingSamples,
            affectedFeatures = if (length(badIdx) > 0L) featIds else character()
        ),
        diagnostics = list(missingStandardDetails = partMiss)
    )
}

.normInternalStandardLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    standard = NULL,
    standardMap = NULL,
    isValues = NULL
) {
    if (!is.null(standardMap)) {
        return(.applyStandardMap(
            values, fitOn, standardMap, isValues, onLog = TRUE
        ))
    }
    sVec <- if (!is.null(standard)) {
        if (!standard %in% rownames(isValues)) {
            .mastroAbort(
                .cliLiteral(sprintf("Standard \"%s\" not found.", standard)),
                class = "mastro_error_input"
            )
        }
        as.numeric(isValues[standard, ])
    } else {
        vapply(seq_len(ncol(isValues)), function(j) {
            col <- isValues[, j]
            fin <- col[is.finite(col)]
            if (length(fin) == 0L) NA_real_ else mean(fin)
        }, numeric(1))
    }
    sVec[!is.finite(sVec)] <- NA_real_
    sMed <- stats::median(sVec[fitOn], na.rm = TRUE)
    if (!is.finite(sMed)) {
        .mastroAbort(
            "Internal-standard reference median is missing over `fitOn`.",
            class = "mastro_error_requirement"
        )
    }
    badIdx <- which(!is.finite(sVec))
    missingSamples <- .warnUnusableISSamples(colnames(values), badIdx)
    partMiss <- if (is.null(standard)) {
        .collectMissingISDetails(
            isValues, colnames(values), onLog = TRUE, partialOnly = TRUE
        )
    } else {
        NULL
    }
    shifts <- sVec - sMed
    shifts[badIdx] <- NA_real_
    names(shifts) <- colnames(values)
    featIds <- .orDefault(rownames(values), as.character(seq_len(nrow(values))))
    list(
        values = sweep(values, 2L, shifts, "-"),
        factors = shifts,
        learned = list(
            medianIS = sMed,
            missingISSamples = missingSamples,
            affectedFeatures = if (length(badIdx) > 0L) featIds else character()
        ),
        diagnostics = list(missingStandardDetails = partMiss)
    )
}

## Best-matched internal standard (B-MIS; Boysen et al. 2018,
## doi:10.1021/acs.analchem.7b04400): selects per analyte the standard that
## minimizes pooled-QC RSD when improvement exceeds `minImprovement` (10%).
.rsdVec <- function(v) {
    v <- v[is.finite(v)]
    if (length(v) < 3L) {
        return(NA_real_)
    }
    m <- mean(v)
    if (m <= 0) NA_real_ else stats::sd(v) / m
}

.bmisSanitizedFactors <- function(isValues, fitOn) {
    isClean <- isValues
    isClean[!is.finite(isClean) | isClean <= 0] <- NA_real_
    refMed <- MatrixGenerics::rowMedians(
        isClean[, fitOn, drop = FALSE], na.rm = TRUE
    )
    badRef <- !is.finite(refMed) | refMed <= 0
    isFactors <- sweep(isClean, 1L, refMed, "/")
    if (any(badRef)) {
        isFactors[badRef, ] <- NA_real_
    }
    list(factors = isFactors, validRef = !badRef)
}

.bmisPickOnCommonQC <- function(rawSub, facSub, usable, minImprovement) {
    baseRsd <- .rsdVec(rawSub)
    if (is.na(baseRsd) || baseRsd == 0) {
        return(NA_integer_)
    }
    candRsds <- vapply(seq_len(nrow(facSub)), function(k) {
        if (!usable[k]) return(NA_real_)
        .rsdVec(rawSub / facSub[k, ])
    }, numeric(1))
    if (all(is.na(candRsds))) {
        return(NA_integer_)
    }
    bestK <- which.min(candRsds)
    relGain <- (baseRsd - candRsds[bestK]) / baseRsd
    if (is.finite(relGain) && relGain >= minImprovement) bestK else NA_integer_
}

.bmisPairwiseGainOne <- function(rawQC, facRow) {
    ok <- is.finite(rawQC) & is.finite(facRow) & facRow > 0
    if (sum(ok) < 3L) {
        return(NA_real_)
    }
    baseRsd <- .rsdVec(rawQC[ok])
    candRsd <- .rsdVec(rawQC[ok] / facRow[ok])
    if (is.na(baseRsd) || baseRsd == 0 || is.na(candRsd)) {
        return(NA_real_)
    }
    (baseRsd - candRsd) / baseRsd
}

.bmisPickPairwiseQC <- function(rawQC, isFactors, usable, minImprovement) {
    gains <- vapply(seq_len(nrow(isFactors)), function(k) {
        if (!usable[k]) {
            return(NA_real_)
        }
        .bmisPairwiseGainOne(rawQC, isFactors[k, ])
    }, numeric(1))
    if (all(is.na(gains))) {
        return(NA_integer_)
    }
    bestK <- which.max(gains)
    if (is.finite(gains[bestK]) && gains[bestK] >= minImprovement) {
        bestK
    } else {
        NA_integer_
    }
}

.bmisPickBestStandard <- function(rawQC, isFactors, validRef, minImprovement) {
    rawOk <- is.finite(rawQC)
    if (sum(rawOk) < 3L) {
        return(NA_integer_)
    }
    candOkMat <- is.finite(isFactors) & isFactors > 0
    usable <- validRef & rowSums(candOkMat[, rawOk, drop = FALSE]) >= 3L
    if (!any(usable)) {
        return(NA_integer_)
    }
    commonQC <- rawOk & colSums(
        candOkMat[usable, , drop = FALSE]
    ) == sum(usable)
    if (sum(commonQC) >= 3L) {
        return(.bmisPickOnCommonQC(
            rawQC[commonQC], isFactors[, commonQC, drop = FALSE],
            usable, minImprovement
        ))
    }
    .bmisPickPairwiseQC(rawQC, isFactors, usable, minImprovement)
}

.normBMIS <- function(
    values,
    fitOn = seq_len(ncol(values)),
    minImprovement = 0.10,
    isValues = NULL
) {
    sf <- .bmisSanitizedFactors(isValues, fitOn)
    isFactors <- sf$factors
    fitFactors <- isFactors[, fitOn, drop = FALSE]
    out <- values
    matched <- stats::setNames(rep("none", nrow(values)), rownames(values))
    badCols <- integer()
    badFeats <- character()
    featIds <- .orDefault(rownames(values), as.character(seq_len(nrow(values))))
    for (i in seq_len(nrow(values))) {
        bestK <- .bmisPickBestStandard(
            values[i, fitOn], fitFactors, sf$validRef, minImprovement
        )
        if (is.na(bestK)) {
            next
        }
        fac <- isFactors[bestK, ]
        ok <- is.finite(fac) & fac > 0
        out[i, ok] <- values[i, ok] / fac[ok]
        matched[i] <- rownames(isValues)[bestK]
        if (any(!ok)) {
            out[i, !ok] <- NA_real_
            badCols <- union(badCols, which(!ok))
            badFeats <- c(badFeats, featIds[i])
        }
    }
    missingSamples <- .warnUnusableISSamples(colnames(values), sort(badCols))
    list(
        values = out,
        learned = list(
            matchedStandards = matched,
            minImprovement = minImprovement,
            missingISSamples = missingSamples,
            affectedFeatures = unique(badFeats)
        )
    )
}

## Log-scale form: RSDs are defined on intensities, so the values are taken
## back to the linear scale with the layer's own base (`logBase`).
.normBMISLog <- function(values, fitOn = seq_len(ncol(values)),
    minImprovement = 0.10, isValues = NULL, logBase = 2
) {
    linRes <- .normBMIS(
        logBase^values, fitOn, minImprovement, logBase^isValues
    )
    list(
        values = log(linRes$values, base = logBase),
        learned = linRes$learned
    )
}

## NOMIS (Sysi-Aho et al. 2007, doi:10.1186/1471-2105-8-93): multiple
## regression of log analyte variability onto centered log internal standards.
## A feature with fewer observed fitting values than standards + 2 cannot be
## fitted: it is left unchanged and named in a warning.
.skippedFeatureIds <- function(mat, skipped) {
    if (!is.null(rownames(mat))) {
        rownames(mat)[skipped]
    } else {
        as.character(which(skipped))
    }
}

## Validates log-scale internal-standard matrix for NOMIS and CCMN: drops any
## standard completely missing or non-positive across `fitOn` (aborting if
## none remain), and warns when isolated missing/non-positive entries are
## mean-filled to zero after centering.
.prepareLogISMatrix <- function(logIS, fitOn, methodLabel) {
    obsFit <- rowSums(is.finite(logIS[, fitOn, drop = FALSE]))
    badRows <- obsFit == 0L
    dropped <- character()
    if (any(badRows)) {
        dropped <- .skippedFeatureIds(logIS, badRows)
        if (all(badRows)) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    paste(
                        "%s has no usable internal standards with finite",
                        "positive values in the fitting samples."
                    ),
                    methodLabel
                )),
                class = "mastro_error_assumption"
            )
        }
        .mastroWarn(
            .cliLiteral(sprintf(
                paste(
                    "%s dropped %d internal standard(s) with no finite",
                    "positive values in the fitting samples: %s."
                ),
                methodLabel, length(dropped), .formatExamples(dropped)
            )),
            class = "mastro_warning_assumption"
        )
        logIS <- logIS[!badRows, , drop = FALSE]
    }
    badCells <- !is.finite(logIS)
    nBad <- sum(badCells)
    if (nBad > 0L) {
        badSampIdx <- which(colSums(badCells) > 0L)
        badSampIds <- .sampleLabels(logIS, badSampIdx)
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "%s found %d missing or non-positive internal-standard",
                        "entry/entries across %d sample(s) (%s) and",
                        "mean-centered them to 0."
                    ),
                    methodLabel, nBad, length(badSampIds),
                    .formatExamples(badSampIds)
                )),
                "i" = paste(
                    "Verify internal-standard peaks or exclude affected",
                    "samples before normalizing."
                )
            ),
            class = "mastro_warning_assumption"
        )
    }
    list(
        logIS = logIS, nImputedISCells = as.integer(nBad),
        droppedStandards = dropped
    )
}

.fitNomisLog <- function(
    logVals, logIS, fitOn, ridge = 1e-4, aboveLimit = NULL
) {
    prep <- .prepareLogISMatrix(logIS, fitOn, "NOMIS")
    logIS <- prep$logIS
    zMean <- rowMeans(logIS[, fitOn, drop = FALSE], na.rm = TRUE)
    zMat <- t(logIS - zMean)
    zMat[!is.finite(zMat)] <- 0
    out <- logVals
    betas <- matrix(0, nrow = nrow(logVals), ncol = ncol(zMat))
    rownames(betas) <- rownames(logVals)
    colnames(betas) <- rownames(logIS)
    skipped <- logical(nrow(logVals))
    for (i in seq_len(nrow(logVals))) {
        y <- logVals[i, ]
        obs <- fitOn[is.finite(y[fitOn])]
        if (length(obs) < ncol(zMat) + 2L) {
            skipped[i] <- TRUE
            next
        }
        yMean <- mean(y[obs])
        zSub <- zMat[obs, , drop = FALSE]
        gSub <- crossprod(zSub) + diag(ridge, ncol(zMat))
        b <- as.numeric(solve(gSub, crossprod(zSub, y[obs] - yMean)))
        betas[i, ] <- b
        out[i, ] <- y - as.numeric(zMat %*% b)
    }
    skippedIds <- .skippedFeatureIds(logVals, skipped)
    subAbove <- if (!is.null(aboveLimit) && any(skipped)) {
        aboveLimit[skipped, fitOn, drop = FALSE]
    } else {
        NULL
    }
    .warnFeaturesUnchanged(
        skippedIds,
        sprintf(
            "have fewer than %d observed values in the fitting samples",
            ncol(zMat) + 2L
        ),
        "Exclude sparse features first with `filterFeatures()`, or impute.",
        aboveLimit = subAbove, nRows = nrow(logVals)
    )
    list(
        values = out,
        learned = list(
            coefficients = betas,
            skippedFeatures = skippedIds,
            nImputedISCells = prep$nImputedISCells,
            droppedStandards = prep$droppedStandards
        )
    )
}

.normNOMIS <- function(
    values, fitOn = seq_len(ncol(values)), ridge = 1e-4, isValues = NULL,
    aboveLimit = NULL
) {
    res <- .fitNomisLog(
        log2(values), log2(isValues), fitOn, ridge = ridge,
        aboveLimit = aboveLimit
    )
    list(values = 2^res$values, learned = res$learned)
}

## Log-scale form: the ridge constant is in log2 units, so the regression
## runs on log2 values (times log2(`logBase`)) and the result is converted
## back to the layer's base.
.normNOMISLog <- function(
    values, fitOn = seq_len(ncol(values)), ridge = 1e-4, isValues = NULL,
    logBase = 2, aboveLimit = NULL
) {
    toLog2 <- log2(logBase)
    res <- .fitNomisLog(
        values * toLog2, isValues * toLog2, fitOn, ridge = ridge,
        aboveLimit = aboveLimit
    )
    list(values = res$values / toLog2, learned = res$learned)
}

.finalizeLipidClassIS <- function(
    out, values, uncovered, badCols, badFeats, missFrames
) {
    if (length(uncovered) > 0L) {
        .mastroWarn(
            .cliLiteral(sprintf(
                "No internal standard for lipid class(es) %s; left unchanged.",
                .formatExamples(uncovered)
            )),
            class = "mastro_warning_requirement"
        )
    }
    sortedBad <- sort(badCols)
    missingSamples <- if (length(sortedBad) == 0L) {
        character()
    } else if (!is.null(colnames(values))) {
        colnames(values)[sortedBad]
    } else {
        as.character(sortedBad)
    }
    missDf <- if (length(missFrames) > 0L) {
        do.call(rbind, missFrames)
    } else {
        data.frame(
            sample = character(), missing = character(),
            stringsAsFactors = FALSE
        )
    }
    list(
        values = out,
        learned = list(
            uncoveredClasses = uncovered,
            missingISSamples = missingSamples,
            affectedFeatures = badFeats
        ),
        diagnostics = list(missingStandardDetails = missDf)
    )
}

## Lipid-class internal-standard matching (Koelmel et al. 2019,
## doi:10.1186/s12859-019-2803-8): normalizes each lipid class by the internal
## standard(s) measured in the same class and ion mode.
.normLipidClassIS <- function(
    values,
    fitOn = seq_len(ncol(values)),
    isValues = NULL,
    lipidClass = NULL,
    isLipidClass = NULL
) {
    out <- values
    classes <- unique(lipidClass)
    uncovered <- character()
    missFrames <- list()
    badCols <- integer()
    badFeats <- character()
    featIds <- .orDefault(rownames(values), as.character(seq_len(nrow(values))))
    for (cls in classes) {
        cRows <- lipidClass == cls
        isMatch <- which(isLipidClass == cls)
        if (length(isMatch) == 0L) {
            uncovered <- c(uncovered, cls)
            next
        }
        subIS <- isValues[isMatch, , drop = FALSE]
        prof <- .positiveISGeoMean(subIS)
        medVal <- stats::median(prof[fitOn], na.rm = TRUE)
        if (!is.finite(medVal) || medVal <= 0) {
            uncovered <- c(uncovered, cls)
            next
        }
        md <- .collectMissingISDetails(
            subIS, colnames(values), onLog = FALSE, label = cls,
            partialOnly = FALSE
        )
        if (nrow(md) > 0L) {
            missFrames[[length(missFrames) + 1L]] <- md
        }
        fac <- prof / medVal
        badFac <- !is.finite(fac) | fac <= 0
        if (any(badFac)) {
            out[cRows, badFac] <- NA_real_
            badCols <- union(badCols, which(badFac))
            badFeats <- union(badFeats, featIds[cRows])
        }
        if (any(!badFac)) {
            out[cRows, !badFac] <- sweep(
                values[cRows, !badFac, drop = FALSE], 2L, fac[!badFac], "/"
            )
        }
    }
    .finalizeLipidClassIS(out, values, uncovered, badCols, badFeats, missFrames)
}

.normLipidClassISLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    isValues = NULL,
    lipidClass = NULL,
    isLipidClass = NULL,
    logBase = 2
) {
    linRes <- .normLipidClassIS(
        logBase^values, fitOn, logBase^isValues, lipidClass, isLipidClass
    )
    list(
        values = log(linRes$values, base = logBase),
        learned = linRes$learned,
        diagnostics = linRes$diagnostics
    )
}

## Quantile normalization (Bolstad et al. 2003,
## doi:10.1093/bioinformatics/19.2.185), written from the published
## description (the numbers equal limma::normalizeQuantiles when `fitOn` is
## every sample):
##   1. target distribution = the mean, over the `fitOn` samples, of each
##      sample's sorted values (a sample with missing values is stretched to
##      full length by linear interpolation of its sorted observed values);
##   2. every sample, in `fitOn` or not, gets the target value at the same
##      relative rank (ties share their average rank).
## Assumes all samples share one true intensity distribution.
## A sample with exactly one observed value has no rank between 0 and 1
## (its relative rank divides by the count minus one): in `fitOn` its
## distribution cannot be estimated, outside it, it cannot be mapped. Both
## are refused, as limma::normalizeQuantiles() does; a sample with no
## observed value has nothing to map.
.abortQuantileFewValues <- function(
    sampleId, isReference, colAbove = NULL, nCols = 2L
) {
    if (!is.null(colAbove) && any(colAbove)) {
        info <- .summarizeAboveLimit(colAbove)
        advice <- if (nCols >= 3L) {
            sprintf(
                paste(
                    "Exclude it explicitly with `filterSamples(x,",
                    "useQCFlags = FALSE, exclude = %s)`."
                ),
                .excludeAdviceArg(sampleId)
            )
        } else {
            paste(
                "Quantile normalization needs at least 2 active samples with",
                ">= 2 observed values each, and these cells stay empty."
            )
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "%s \"%s\" has fewer than 2 observed values.",
                    if (isReference) "Reference sample" else "Sample", sampleId
                )),
                "x" = .cliLiteral(sprintf(
                    paste(
                        "%s (%s) in this sample are never filled by MastroLab",
                        "and are counted as detected by `qcMetrics()` by",
                        "default, so plain `filterSamples(x)` keeps it."
                    ),
                    .aboveLimitCountText(info), .formatExamples(info$features)
                )),
                "i" = .cliLiteral(advice)
            ),
            class = "mastro_error_assumption"
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "%s \"%s\" has fewer than 2 observed values.",
                if (isReference) "Reference sample" else "Sample", sampleId
            )),
            "x" = if (isReference) {
                "Its intensity distribution cannot be estimated."
            } else {
                "Its one value has no rank to map onto the target."
            },
            "i" = .cliLiteral(sprintf(
                paste(
                    "Exclude it first with `filterSamples(x,",
                    "useQCFlags = FALSE, exclude = %s)`."
                ),
                .excludeAdviceArg(sampleId)
            ))
        ),
        class = "mastro_error_assumption"
    )
}

.quantileSampleId <- function(values, j) {
    if (is.null(colnames(values))) as.character(j) else colnames(values)[j]
}

.quantileTarget <- function(values, fitOn, aboveLimit = NULL) {
    nRow <- nrow(values)
    grid <- seq(0, 1, length.out = nRow)
    sorted <- vapply(fitOn, function(j) {
        obs <- sort(values[, j])
        nObs <- length(obs)
        if (nObs < 2L) {
            colAb <- if (!is.null(aboveLimit)) {
                aboveLimit[, j, drop = FALSE]
            } else {
                NULL
            }
            .abortQuantileFewValues(
                .quantileSampleId(values, j), TRUE, colAb, ncol(values)
            )
        }
        if (nObs == nRow) {
            return(obs)
        }
        stats::approx(
            seq(0, 1, length.out = nObs), obs, grid, ties = "ordered"
        )$y
    }, numeric(nRow))
    rowMeans(sorted)
}

.quantileMap <- function(
    values, target, aboveLimit = NULL, sampleRoles = NULL, ionMode = NULL
) {
    grid <- seq(0, 1, length.out = nrow(values))
    out <- values
    isBlank <- .isBlankRole(sampleRoles, ncol(values))
    sparseBlanks <- character()
    for (j in seq_len(ncol(values))) {
        obs <- !is.na(values[, j])
        nObs <- sum(obs)
        if (isBlank[j] && nObs < 2L) {
            out[, j] <- NA_real_
            sparseBlanks <- c(sparseBlanks, .quantileSampleId(values, j))
            next
        }
        if (nObs == 0L) {
            next
        }
        if (nObs < 2L) {
            colAb <- if (!is.null(aboveLimit)) {
                aboveLimit[, j, drop = FALSE]
            } else {
                NULL
            }
            .abortQuantileFewValues(
                .quantileSampleId(values, j), FALSE, colAb, ncol(values)
            )
        }
        relRank <- (rank(values[obs, j]) - 1) / (nObs - 1)
        out[obs, j] <- stats::approx(grid, target, relRank, ties = "ordered")$y
    }
    .warnUnmeasurableBlanks(
        sparseBlanks, "Quantile normalization", ionMode = ionMode
    )
    out
}

.quantileNormalize <- function(
    values, fitOn, aboveLimit = NULL, sampleRoles = NULL, ionMode = NULL
) {
    if (ncol(values) < 2L) {
        return(list(values = values, learned = list()))
    }
    target <- .quantileTarget(values, fitOn, aboveLimit)
    list(
        values = .quantileMap(
            values, target, aboveLimit, sampleRoles = sampleRoles,
            ionMode = ionMode
        ),
        learned = list(targetDistribution = target)
    )
}

.normQuantile <- function(
    values, fitOn = seq_len(ncol(values)), sampleRoles = NULL,
    aboveLimit = NULL, ionMode = NULL
) {
    refSpec <- MatrixGenerics::rowMedians(
        values[, fitOn, drop = FALSE], na.rm = TRUE
    )
    validRef <- is.finite(refSpec) & refSpec > 0
    sym <- if (sum(validRef) >= 5L) {
        s <- .computeSymmetryStats(
            log2(values[validRef, , drop = FALSE] / refSpec[validRef])
        )
        .warnUnbalancedSymmetry(.nonBlankSymmetry(s, sampleRoles), "quantile")
        s
    } else {
        NULL
    }
    res <- .quantileNormalize(
        values, fitOn, aboveLimit, sampleRoles = sampleRoles, ionMode = ionMode
    )
    if (!is.null(sym)) {
        res$learned$symmetryFactors <- sym$sf
        res$diagnostics <- list(symmetrySummary = .symmetrySummaryFrame(sym))
    }
    res
}

## Log-scale form: the same steps on the log values (not equivalent to the
## linear route: a mean of logs is not the log of a mean). The symmetry
## factor is computed on log2 differences whatever the base (`logBase`), and
## skipped when the base is unknown (`NA`): the values do not depend on it.
.normQuantileLog <- function(
    values, fitOn = seq_len(ncol(values)), logBase = 2, sampleRoles = NULL,
    aboveLimit = NULL, ionMode = NULL
) {
    refSpec <- MatrixGenerics::rowMedians(
        values[, fitOn, drop = FALSE], na.rm = TRUE
    )
    sym <- .logSymmetryStats(values - refSpec, logBase)
    .warnUnbalancedSymmetry(.nonBlankSymmetry(sym, sampleRoles), "quantile")
    res <- .quantileNormalize(
        values, fitOn, aboveLimit, sampleRoles = sampleRoles, ionMode = ionMode
    )
    res$learned$symmetryFactors <- sym$sf
    res$diagnostics <- list(symmetrySummary = .symmetrySummaryFrame(sym))
    res
}

## TRUE when `fitOn` covers every non-blank, non-dilution column (or every
## non-blank / every column when none remain or `sampleRoles` is not supplied).
## Allows blank/dilution-excluded default fits while refusing held-out study or
## pooled-QC subsets.
.isAllNonBlankSamples <- function(fitOn, nCol, sampleRoles = NULL) {
    needed <- if (is.null(sampleRoles)) {
        seq_len(nCol)
    } else {
        roles <- as.character(sampleRoles)
        keep <- which(!(roles %in% c(
            "processBlank", "solventBlank", "dilutionQC"
        )))
        if (length(keep) == 0L) {
            keep <- which(!(roles %in% c("processBlank", "solventBlank")))
        }
        keep
    }
    length(needed) > 0L && all(needed %in% fitOn)
}

## Columns consumed by label-using whole-matrix backends (`qsmooth`, EigenMS):
## non-missing, non-empty group labels on non-blank roles. Both the subset
## guard and the backend call operate on this exact column set.
.labeledBackendCols <- function(groupVec, sampleRoles = NULL) {
    if (is.null(groupVec)) {
        return(integer())
    }
    g <- as.character(groupVec)
    ok <- !is.na(g) & nzchar(g)
    if (!is.null(sampleRoles)) {
        ok <- ok & !(as.character(sampleRoles) %in% c(
            "processBlank", "solventBlank"
        ))
    }
    which(ok)
}

## Class-specific quantile normalization (Zhao et al. 2020,
## doi:10.1038/s41598-020-72664-6), or smooth quantile normalization with
## `useQsmooth = TRUE` (Hicks et al. 2018, doi:10.1093/biostatistics/kxx028).
## Label-aware (`usesLabels = TRUE`).
## Quantile normalization within each group: the group's target distribution
## comes from its `fitOn` samples and is applied to all of its samples.
## Samples without a label form one more group. The `qsmooth` backend cannot
## be fitted on a subset of the non-blank samples.
.abortQsmoothAboveLimit <- function(subVals, subAbove, nRows) {
    info <- .summarizeAboveLimit(subAbove, subVals)
    canDrop <- (nRows - info$nFeatures) >= 20L
    advice <- if (canDrop && info$otherOutsideFeatures == 0L) {
        sprintf(
            paste(
                "Use `useQsmooth = FALSE` for NA-tolerant class quantile",
                "normalization, or exclude those feature(s) with",
                "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`."
            ),
            .excludeAdviceArg(info$features)
        )
    } else if (canDrop) {
        sprintf(
            paste(
                "Use `useQsmooth = FALSE` for NA-tolerant class quantile",
                "normalization, or exclude those feature(s) with",
                "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)` and",
                "run `imputeMissing(x)` for the other %d missing value(s)."
            ),
            .excludeAdviceArg(info$features),
            info$otherOutsideFeatures
        )
    } else {
        paste(
            "Use `useQsmooth = FALSE` for NA-tolerant class quantile",
            "normalization."
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Smooth quantile normalization (`useQsmooth = TRUE`)",
                    "requires complete values on labeled samples, which hold",
                    "%s (%s)."
                ),
                .aboveLimitCountText(info), .formatExamples(info$features)
            )),
            "x" = paste(
                "MastroLab never fills values above the upper limit, so these",
                "cells stay empty even after `imputeMissing()`."
            ),
            "i" = .cliLiteral(advice)
        ),
        class = "mastro_error_requirement"
    )
}

.runQsmooth <- function(
    values, fitOn, groupVec, sampleRoles = NULL, aboveLimit = NULL
) {
    .requireBackend("qsmooth", "classQuantile", "normalization")
    consumed <- .labeledBackendCols(groupVec, sampleRoles)
    coversAll <- .isAllNonBlankSamples(fitOn, ncol(values), sampleRoles) &&
        all(consumed %in% fitOn)
    if (length(consumed) == 0L || !coversAll) {
        .mastroAbort(
            c(
                "Smooth quantile normalization cannot be fitted on a subset.",
                "x" = paste(
                    "The `qsmooth` backend learns from every sample it",
                    "normalizes, so held-out samples would leak into the fit."
                ),
                "i" = "Use `useQsmooth = FALSE` when a reference is needed."
            ),
            class = "mastro_error_requirement"
        )
    }
    subVals <- values[, consumed, drop = FALSE]
    if (anyNA(subVals)) {
        subAbove <- if (!is.null(aboveLimit)) {
            aboveLimit[, consumed, drop = FALSE]
        } else {
            NULL
        }
        if (!is.null(subAbove) && any(subAbove)) {
            .abortQsmoothAboveLimit(subVals, subAbove, nrow(values))
        }
        .mastroAbort(
            c(
                paste(
                    "Smooth quantile normalization (`useQsmooth = TRUE`)",
                    "requires complete values on labeled samples."
                ),
                "i" = paste(
                    "Impute missing values first or use `useQsmooth = FALSE`",
                    "for NA-tolerant class quantile normalization."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    out <- values
    qsObj <- qsmooth::qsmooth(
        object = values[, consumed, drop = FALSE],
        group_factor = as.factor(groupVec[consumed])
    )
    out[, consumed] <- qsmooth::qsmoothData(qsObj)
    list(values = out, learned = list(backend = "qsmooth"))
}

.warnGroupsWithoutReference <- function(groups) {
    if (length(groups) == 0L) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "No reference samples in group(s) %s; left unchanged.",
                .formatExamples(groups)
            )),
            "i" = "Choose a reference that has samples of every group."
        ),
        class = "mastro_warning_requirement"
    )
}

.normClassQuantile <- function(
    values,
    fitOn = seq_len(ncol(values)),
    useQsmooth = FALSE,
    groupVec = NULL,
    sampleRoles = NULL,
    aboveLimit = NULL
) {
    if (isTRUE(useQsmooth)) {
        return(.runQsmooth(values, fitOn, groupVec, sampleRoles, aboveLimit))
    }
    out <- values
    lvls <- unique(groupVec[!is.na(groupVec)])
    colSets <- lapply(lvls, function(g) which(!is.na(groupVec) & groupVec == g))
    names(colSets) <- lvls
    colSets[["unlabeled samples"]] <- which(is.na(groupVec))
    noRef <- character()
    for (g in names(colSets)) {
        gCols <- colSets[[g]]
        if (length(gCols) < 2L) {
            next
        }
        gFit <- which(gCols %in% fitOn)
        if (length(gFit) == 0L) {
            noRef <- c(noRef, g)
            next
        }
        gAbove <- if (!is.null(aboveLimit)) {
            aboveLimit[, gCols, drop = FALSE]
        } else {
            NULL
        }
        out[, gCols] <- .quantileNormalize(
            values[, gCols, drop = FALSE], gFit, gAbove
        )$values
    }
    .warnGroupsWithoutReference(noRef)
    list(
        values = out,
        learned = list(groups = lvls, groupsWithoutReference = noRef)
    )
}

## CCMN (Redestig et al. 2009, doi:10.1021/ac901143w): Cross-Contribution
## Compensating Multiple standard Normalization, on log values.
##   1. center each internal standard by its mean over the fitting samples
##      (the `fitOn` samples that have a group label);
##   2. remove the group means of the centered standards, learned on the
##      fitting samples (a sample without a learned group keeps step 1);
##   3. principal components of the fitting samples' design-free standards
##      give the unwanted factors; every sample is projected onto them;
##   4. regress each feature on those factors over the fitting samples and
##      subtract the fitted part from every sample.
## Assumes the standards carry the technical variation once the study design
## is projected out. Label-aware (`usesLabels = TRUE`).
.ccmnScores <- function(logIS, groupVec, fitSet, nComp) {
    prep <- .prepareLogISMatrix(logIS, fitSet, "CCMN")
    logIS <- prep$logIS
    grpFit <- as.character(groupVec[fitSet])
    center <- rowMeans(logIS[, fitSet, drop = FALSE], na.rm = TRUE)
    zAll <- t(logIS - center)
    zAll[!is.finite(zAll)] <- 0
    grpSums <- rowsum(zAll[fitSet, , drop = FALSE], grpFit)
    grpMeans <- grpSums / as.vector(table(grpFit)[rownames(grpSums)])
    known <- which(groupVec %in% rownames(grpMeans))
    zAll[known, ] <- zAll[known, , drop = FALSE] -
        grpMeans[groupVec[known], , drop = FALSE]
    k <- min(as.integer(nComp), ncol(zAll), length(fitSet) - 1L)
    if (k < 1L) {
        return(NULL)
    }
    pcaZ <- stats::prcomp(
        zAll[fitSet, , drop = FALSE], center = FALSE, scale. = FALSE
    )
    rot <- pcaZ$rotation[, seq_len(k), drop = FALSE]
    list(
        scores = zAll %*% rot,
        learned = list(
            nComp = k, rotation = rot, standardCenter = center,
            groupMeans = grpMeans,
            nImputedISCells = prep$nImputedISCells,
            droppedStandards = prep$droppedStandards
        )
    )
}

.fitCCMNLog <- function(
    logVals, logIS, groupVec, nComp = 2L, fitOn = seq_len(ncol(logVals)),
    aboveLimit = NULL
) {
    labeled <- which(!is.na(groupVec) & nzchar(groupVec))
    fitSet <- labeled[labeled %in% fitOn]
    if (length(fitSet) < 2L) {
        .mastroAbort(
            c(
                "CCMN needs at least 2 reference samples with a group label.",
                "i" = "Choose a reference that contains labeled samples."
            ),
            class = "mastro_error_requirement"
        )
    }
    fac <- .ccmnScores(logIS, groupVec, fitSet, nComp)
    if (is.null(fac)) {
        return(list(values = logVals, learned = list(nComp = 0L)))
    }
    k <- fac$learned$nComp
    out <- logVals
    betas <- matrix(
        0, nrow = nrow(logVals), ncol = k,
        dimnames = list(rownames(logVals), NULL)
    )
    skipped <- logical(nrow(logVals))
    for (i in seq_len(nrow(logVals))) {
        y <- logVals[i, ]
        obs <- fitSet[is.finite(y[fitSet])]
        if (length(obs) < k + 2L) {
            skipped[i] <- TRUE
            next
        }
        tSub <- fac$scores[obs, , drop = FALSE]
        tMean <- colMeans(tSub)
        tCent <- sweep(tSub, 2L, tMean, "-")
        yCent <- y[obs] - mean(y[obs])
        b <- solve(crossprod(tCent) + diag(1e-6, k), crossprod(tCent, yCent))
        betas[i, ] <- as.numeric(b)
        scoresCent <- sweep(fac$scores, 2L, tMean, "-")
        out[i, ] <- y - as.numeric(scoresCent %*% b)
    }
    skippedIds <- .skippedFeatureIds(logVals, skipped)
    subAbove <- if (!is.null(aboveLimit) && any(skipped)) {
        aboveLimit[skipped, fitSet, drop = FALSE]
    } else {
        NULL
    }
    .warnFeaturesUnchanged(
        skippedIds,
        sprintf(
            "have fewer than %d observed values in the fitting samples",
            k + 2L
        ),
        "Exclude sparse features first with `filterFeatures()`, or impute.",
        aboveLimit = subAbove, nRows = nrow(logVals)
    )
    list(
        values = out,
        learned = c(
            fac$learned,
            list(coefficients = betas, skippedFeatures = skippedIds)
        )
    )
}

.normCCMN <- function(
    values, fitOn = seq_len(ncol(values)), nComp = 2L,
    isValues = NULL, groupVec = NULL, aboveLimit = NULL
) {
    res <- .fitCCMNLog(
        log2(values), log2(isValues), groupVec, nComp = nComp, fitOn = fitOn,
        aboveLimit = aboveLimit
    )
    list(values = 2^res$values, learned = res$learned)
}

## Log-scale form: the ridge constant is in log2 units, so the model runs
## on log2 values (times log2(`logBase`)) and the result is converted back.
.normCCMNLog <- function(
    values, fitOn = seq_len(ncol(values)), nComp = 2L,
    isValues = NULL, groupVec = NULL, logBase = 2, aboveLimit = NULL
) {
    toLog2 <- log2(logBase)
    res <- .fitCCMNLog(
        values * toLog2, isValues * toLog2, groupVec,
        nComp = nComp, fitOn = fitOn, aboveLimit = aboveLimit
    )
    list(values = res$values / toLog2, learned = res$learned)
}

## EigenMS (Karpievitch et al. 2009, doi:10.1093/bioinformatics/btp426;
## 2014, doi:10.1371/journal.pone.0116221) via ProteoMM, shared with batch
## step. Preserves container row dimensions even if ProteoMM drops sparse rows.
## ProteoMM cannot fit on a subset: `fitOn` other than every sample stops.
## Only samples with a group label are corrected; the others are returned
## unchanged and named in a warning. ProteoMM chooses the number of bias
## trends by permutation, so the result depends on the random seed.
## ProteoMM attaches a data frame (`TREATS`) to the search path and leaves
## it there. Anything attached during the call is detached again, counting
## entries, since the same name can be attached more than once.
.detachNewEntries <- function(before) {
    now <- search()
    for (nm in unique(now[!startsWith(now, "package:")])) {
        nNew <- sum(now == nm) - sum(before == nm)
        for (i in seq_len(max(nNew, 0L))) {
            detach(nm, character.only = TRUE)
        }
    }
    invisible(NULL)
}

.warnEigenMSUnlabeled <- function(sampleIds, stepWarnOnce = NULL) {
    if (length(sampleIds) == 0L) {
        return(invisible(NULL))
    }
    if (!is.null(stepWarnOnce) && isTRUE(stepWarnOnce$eigenMSUnlabeled)) {
        return(invisible(NULL))
    }
    if (!is.null(stepWarnOnce)) {
        stepWarnOnce$eigenMSUnlabeled <- TRUE
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%d sample(s) have no group label and were left",
                    "unchanged by EigenMS: %s."
                ),
                length(sampleIds), .formatExamples(sampleIds)
            )),
            "x" = paste(
                "EigenMS corrects only samples with a group label, so the",
                "new layer mixes corrected and uncorrected samples (pooled",
                "QCs and blanks usually have no label)."
            ),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Do not compare the unlabeled samples with the others on",
                    "this layer, or exclude them first with",
                    "`filterSamples(x, useQCFlags = FALSE, exclude = %s)`."
                ),
                .excludeAdviceArg(sampleIds)
            ))
        ),
        class = "mastro_warning_requirement"
    )
}

.abortEigenMSSubset <- function() {
    .mastroAbort(
        c(
            "EigenMS cannot be fitted on a subset of samples.",
            "x" = paste(
                "The ProteoMM backend learns its bias trends from every",
                "sample it corrects, so held-out samples would leak",
                "into the fit."
            ),
            "i" = "Use a method that learns from a reference instead."
        ),
        class = "mastro_error_requirement"
    )
}

.restoreEigenMSDevice <- function(eigenDev, prevDev) {
    if (as.integer(eigenDev) > 1L &&
            as.integer(eigenDev) != as.integer(prevDev) &&
            eigenDev %in% grDevices::dev.list()) {
        grDevices::dev.off(which = eigenDev)
    }
    if (as.integer(prevDev) > 1L && prevDev %in% grDevices::dev.list()) {
        grDevices::dev.set(prevDev)
    }
    invisible(NULL)
}

.runEigenMSWorker <- function(
    values,
    fitOn = seq_len(ncol(values)),
    groupVec = NULL,
    sampleRoles = NULL,
    stepWarnOnce = NULL
) {
    .requireBackend("ProteoMM", "eigenMS")
    labeled <- .labeledBackendCols(groupVec, sampleRoles)
    coversAll <- .isAllNonBlankSamples(fitOn, ncol(values), sampleRoles) &&
        all(labeled %in% fitOn)
    if (!coversAll) {
        .abortEigenMSSubset()
    }
    if (length(labeled) < 4L) {
        .mastroAbort(
            "EigenMS needs at least 4 samples with non-missing group labels.",
            class = "mastro_error_requirement"
        )
    }
    unlabIdx <- setdiff(seq_len(ncol(values)), labeled)
    unlabeled <- if (!is.null(colnames(values))) {
        colnames(values)[unlabIdx]
    } else {
        as.character(unlabIdx)
    }
    .warnEigenMSUnlabeled(unlabeled, stepWarnOnce = stepWarnOnce)
    subMat <- values[, labeled, drop = FALSE]
    rowInfo <- data.frame(
        featureId = rownames(subMat), row.names = rownames(subMat)
    )
    attachedBefore <- search()
    on.exit(.detachNewEntries(attachedBefore), add = TRUE, after = FALSE)
    prevDev <- grDevices::dev.cur()
    grDevices::pdf(NULL)
    eigenDev <- grDevices::dev.cur()
    on.exit(
        .restoreEigenMSDevice(eigenDev, prevDev),
        add = TRUE, after = FALSE
    )
    m1 <- ProteoMM::eig_norm1(
        m = subMat,
        treatment = as.factor(groupVec[labeled]),
        prot.info = rowInfo
    )
    learned <- list(h_c = m1$h.c, unlabeledSamples = unlabeled)
    if (is.null(m1$h.c) || m1$h.c < 1L) {
        learned$h_c <- 0L
        return(list(values = values, learned = learned))
    }
    m2 <- ProteoMM::eig_norm2(rv = m1)
    normSub <- as.matrix(m2$norm_m)
    out <- values
    commonRows <- intersect(rownames(values), rownames(normSub))
    droppedRows <- setdiff(rownames(values), commonRows)
    learned$droppedFeatures <- droppedRows
    if (length(droppedRows) > 0L) {
        .warnFeaturesUnchanged(
            droppedRows,
            "were dropped by ProteoMM::eig_norm1() as too sparse",
            "Exclude sparse features first with `filterFeatures()`, or impute."
        )
    }
    out[commonRows, labeled] <- normSub[commonRows, , drop = FALSE]
    list(values = out, learned = learned)
}

## Active non-blank, non-dilution sample IDs (`processBlank`, `solventBlank`,
## and `dilutionQC` excluded) for default `reference = "all"` normalization
## and transformation fits; falls back to non-blank active samples if all
## non-blanks are `dilutionQC`, or `NULL` if every active sample is a blank.
.nonBlankActiveNames <- function(x) {
    nonBlank <- .activeSamples(x) & !.selectSampleMask(x, "blank")
    keep <- nonBlank & !.selectSampleMask(x, "dilutionQC")
    if (!any(keep)) {
        keep <- nonBlank
    }
    if (!any(keep)) {
        return(NULL)
    }
    colnames(x)[keep]
}

.resolveNormReference <- function(
    x, reference, group, qcSamples, specFitOn = "all"
) {
    if (is.null(reference) || identical(reference, "all")) {
        fitOn <- if (identical(specFitOn, "all")) {
            .nonBlankActiveNames(x)
        } else {
            NULL
        }
        return(list(fitOn = fitOn, usesLabels = FALSE))
    }
    if (reference %in% c("pooledQC", "study")) {
        return(list(fitOn = reference, usesLabels = FALSE))
    }
    if (reference %in% colnames(x)) {
        return(list(fitOn = reference, usesLabels = FALSE))
    }
    cd <- SummarizedExperiment::colData(x)
    gCol <- if (!is.null(group)) group else "group"
    if (gCol %in% colnames(cd)) {
        gVals <- as.character(cd[[gCol]])
        hitMask <- .activeSamples(x) & !is.na(gVals) & (gVals == reference)
        if (any(hitMask)) {
            .mastroWarn(
                paste(
                    "Reference group {.val {reference}} uses biological",
                    "group labels; downstream results will record label use."
                ),
                class = "mastro_warning_assumption"
            )
            return(list(
                fitOn = colnames(x)[hitMask],
                usesLabels = TRUE
            ))
        }
    }
    .mastroAbort(c(
        "Unknown {.arg reference} {.val {reference}}.",
        "i" = paste(
            "Use {.val all}, {.val pooledQC}, {.val study}, a sample ID,",
            "or a level of {.arg group}."
        )
    ))
}

.resolveNormFeatureMask <- function(x, fromLayer, featureSubset) {
    if (is.null(featureSubset) || identical(featureSubset, "all")) {
        return(NULL)
    }
    actFeat <- .activeFeatures(x)
    rd <- SummarizedExperiment::rowData(x)
    if (identical(featureSubset, "qcStable")) {
        if (!"qcRSD" %in% colnames(rd)) {
            .mastroAbort(
                c(
                    "`featureSubset = \"qcStable\"` requires QC RSD metrics.",
                    "i" = "Run `x <- qcMetrics(x)` first."
                ),
                class = "mastro_error_requirement"
            )
        }
        keep <- actFeat & !is.na(rd$qcRSD) & rd$qcRSD <= 30
        return(rownames(x)[keep])
    }
    if (identical(featureSubset, "complete")) {
        nonBlank <- .activeSamples(x) & !.selectSampleMask(x, "blank")
        refMask <- nonBlank & !.selectSampleMask(x, "dilutionQC")
        if (!any(refMask)) {
            refMask <- nonBlank
        }
        mat <- SummarizedExperiment::assay(x, fromLayer)[
            actFeat, refMask, drop = FALSE
        ]
        keepNames <- rownames(mat)[rowMeans(!is.na(mat)) >= 0.95]
        return(keepNames)
    }
    if (is.character(featureSubset)) {
        miss <- setdiff(featureSubset, rownames(x))
        if (length(miss) > 0L) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "Features in `featureSubset` not found in `x`: %s.",
                    .formatExamples(miss)
                )),
                class = "mastro_error_input"
            )
        }
        return(intersect(featureSubset, rownames(x)[actFeat]))
    }
    .mastroAbort(
        "`featureSubset` must be 'all', 'qcStable', 'complete', or feature IDs."
    )
}

## After `featureSubset`, every ion mode must still hold the method's own
## minimum number of features; failing that minimum stops the run.
.checkSubsetSize <- function(x, spec, fMask) {
    rd <- SummarizedExperiment::rowData(x)
    actFeat <- .activeFeatures(x)
    modes <- if (isTRUE(spec$perIonMode) && "ionMode" %in% colnames(rd)) {
        as.character(rd$ionMode[actFeat])
    } else {
        rep("all", sum(actFeat))
    }
    counts <- tapply(rownames(x)[actFeat] %in% fMask, modes, sum)
    low <- counts[counts < spec$minFeatures]
    if (length(low) == 0L) {
        return(invisible(NULL))
    }
    where <- if (identical(names(low), "all")) {
        sprintf("%d feature(s)", low)
    } else {
        paste(sprintf("%d %s-mode", low, names(low)), collapse = ", ")
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "`featureSubset` leaves too few features for %s: %s.",
                spec$label, where
            )),
            "x" = .cliLiteral(sprintf(
                "The method needs at least %d features%s to estimate a factor.",
                spec$minFeatures,
                if (identical(names(low), "all")) "" else " in each ion mode"
            )),
            "i" = "Use a larger `featureSubset`, or `featureSubset = \"all\"`."
        ),
        class = "mastro_error_requirement"
    )
}

## The feature mask for methods that take one (NULL otherwise), checked.
.checkedFeatureMask <- function(x, spec, fromLayer, featureSubset) {
    fMask <- .resolveNormFeatureMask(x, fromLayer, featureSubset)
    if (is.null(fMask) || !"featureMask" %in% names(formals(spec$worker))) {
        return(NULL)
    }
    .checkSubsetSize(x, spec, fMask)
    fMask
}

## Chooses the measured-factor column(s). With no `factorColumn` the first
## preset column present in `colData(x)` is used, and the message says which.
.chooseFactorColumns <- function(x, cols, verbose = TRUE) {
    cd <- SummarizedExperiment::colData(x)
    if (is.null(cols)) {
        avail <- intersect(.measuredFactorColumns, colnames(cd))
        if (length(avail) == 0L) {
            .mastroAbort(
                "Supply `factorColumn` or `factorFeature` for measuredFactor.",
                class = "mastro_error_requirement"
            )
        }
        cols <- avail[1L]
        .mastroInform(
            c(
                "i" = .cliLiteral(sprintf(
                    paste(
                        "No `factorColumn` given: using measured factor",
                        "column \"%s\" (measured factor columns present: %s)."
                    ),
                    cols, paste0('"', avail, '"', collapse = ", ")
                ))
            ),
            verbose = verbose
        )
    }
    missCols <- setdiff(cols, colnames(cd))
    if (length(missCols) > 0L) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Column(s) %s not found in `colData(x)`.",
                .formatExamples(missCols)
            )),
            class = "mastro_error_input"
        )
    }
    cols
}

.factorFeatureValues <- function(x, fromLayer, fFeat) {
    if (!fFeat %in% rownames(x)) {
        .mastroAbort(
            .cliLiteral(sprintf("Feature \"%s\" not found in `x`.", fFeat)),
            class = "mastro_error_input"
        )
    }
    if (grepl("creatinin", fFeat, ignore.case = TRUE)) {
        .warnCreatinine()
    }
    mat <- SummarizedExperiment::assay(x, fromLayer)
    as.numeric(mat[fFeat, .activeSamples(x)])
}

## Aborts on urinary `specificGravity` readings outside [1.000, 1.100],
## naming the offending sample(s)/value(s) and the accepted refractometer
## form.
.abortBadSpecificGravity <- function(vals, badIdx, sampleIds = NULL) {
    badLabels <- if (!is.null(sampleIds)) {
        sprintf(
            "%s (%s)", sampleIds[badIdx], format(vals[badIdx], trim = TRUE)
        )
    } else {
        format(vals[badIdx], trim = TRUE)
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%d value(s) in `specificGravity` are outside the",
                    "accepted urinary specific-gravity range [1.000, 1.100]:",
                    "%s."
                ),
                length(badIdx), .formatExamples(badLabels)
            )),
            "x" = paste(
                "`specificGravity` must hold refractometer specific-gravity",
                "readings in (1.000, 1.100] (e.g. 1.020; 1.000 has zero",
                "solute excess and receives NA with a warning), not values",
                "scaled by 1000 (e.g. 1020) and not pre-subtracted SG - 1",
                "excess values (e.g. 0.020)."
            ),
            "i" = paste(
                "MastroLab transforms column \"specificGravity\" as `SG - 1`",
                "internally; store pre-subtracted excess values under another",
                "column name."
            )
        ),
        class = "mastro_error_input"
    )
}

## Aborts when `specificGravity` holds a factor, non-numeric type, or
## unparseable character entries rather than numeric readings in (1.000, 1.100].
.abortNonNumericSG <- function(detail, sampleHint = NULL) {
    headMsg <- if (is.null(sampleHint)) {
        sprintf("`specificGravity` must be numeric (got %s).", detail)
    } else {
        sprintf(
            paste(
                "`specificGravity` contains %s that cannot be read as",
                "numbers: %s."
            ),
            detail, sampleHint
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(headMsg),
            "x" = paste(
                "`specificGravity` must hold numeric refractometer",
                "specific-gravity readings in (1.000, 1.100] (e.g. 1.020;",
                "1.000 receives NA with a warning), not factors, logicals,",
                "or unparseable text."
            ),
            "i" = paste(
                "Convert `colData(x)$specificGravity` to numeric values",
                "with decimal points (for factors use",
                "`as.numeric(as.character(...))`, not `as.numeric(...)`)."
            )
        ),
        class = "mastro_error_input"
    )
}

## Validates and converts raw `specificGravity` column values to double without
## silently coercing factors, non-NA logicals, or unparseable text: R's
## warning on such text is replaced by the error below, which names the
## samples.
.parseSpecificGravity <- function(vals, sampleIds = NULL) {
    if (is.numeric(vals)) {
        return(as.numeric(vals))
    }
    if (is.logical(vals) && all(is.na(vals))) {
        return(rep(NA_real_, length(vals)))
    }
    if (is.character(vals)) {
        parsed <- suppressWarnings(as.numeric(vals))
        badParse <- !is.na(vals) & is.na(parsed)
        if (any(badParse)) {
            badIdx <- which(badParse)
            badLabels <- if (!is.null(sampleIds)) {
                sprintf("%s (%s)", sampleIds[badIdx], vals[badIdx])
            } else {
                vals[badIdx]
            }
            .abortNonNumericSG(
                sprintf("%d text value(s)", length(badIdx)),
                .formatExamples(badLabels)
            )
        }
        return(parsed)
    }
    clsTxt <- paste(class(vals), collapse = "/")
    if (is.logical(vals)) {
        badIdx <- which(!is.na(vals))
        badLabels <- if (!is.null(sampleIds)) {
            sprintf("%s (%s)", sampleIds[badIdx], as.character(vals[badIdx]))
        } else {
            as.character(vals[badIdx])
        }
        .abortNonNumericSG(
            sprintf("logical value(s) (%s)", clsTxt),
            .formatExamples(badLabels)
        )
    }
    .abortNonNumericSG(sprintf("class \"%s\"", clsTxt))
}

## Warns when urinary `specificGravity` equals 1.000 (zero solute excess,
## SG - 1 = 0), matching `.warnMissingFactors()`.
.warnZeroSpecificGravity <- function(
    zeroIdx, sampleIds = NULL, alreadyWarned = character()
) {
    badIds <- if (!is.null(sampleIds)) {
        sampleIds[zeroIdx]
    } else {
        as.character(zeroIdx)
    }
    toWarn <- setdiff(badIds, alreadyWarned)
    if (length(toWarn) > 0L) {
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "%d sample(s) have `specificGravity` == 1.000 (zero",
                        "solute excess, `SG - 1 = 0`): %s."
                    ),
                    length(toWarn), .formatExamples(toWarn)
                )),
                "x" = paste(
                    "They receive no normalization factor (`NA`): they cannot",
                    "be normalized (their values become `NA` in a normalized",
                    "layer) and are excluded from the measured-factor",
                    "benchmark."
                ),
                "i" = .cliLiteral(sprintf(
                    paste(
                        "Check the refractometer reading for these sample(s),",
                        "or exclude them first with `filterSamples(x,",
                        "useQCFlags = FALSE, exclude = %s)`."
                    ),
                    .excludeAdviceArg(toWarn)
                ))
            ),
            class = "mastro_warning_requirement"
        )
    }
    badIds
}

## Warns once per column when a non-`specificGravity` measured-factor column's
## finite study values all fall in [1.000, 1.100] (no silent guess; values
## are used as supplied, and the caller is told how to get `SG - 1`).
.warnSpecificGravityLikeColumn <- function(
    numVals, colName, studyMask = NULL, warnedEnv = NULL
) {
    if (identical(colName, "specificGravity")) {
        return(invisible(NULL))
    }
    if (!is.null(warnedEnv) && colName %in% warnedEnv$sgLikeCols) {
        return(invisible(NULL))
    }
    studyVals <- if (is.null(studyMask)) numVals else numVals[studyMask]
    fin <- studyVals[is.finite(studyVals)]
    if (length(fin) == 0L || any(fin < 1.0 | fin > 1.1)) {
        return(invisible(NULL))
    }
    if (!is.null(warnedEnv)) {
        warnedEnv$sgLikeCols <- union(warnedEnv$sgLikeCols, colName)
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Measured factor column \"%s\" has all finite study",
                    "values in [1.000, 1.100] (range %.4g to %.4g), which",
                    "look like urinary specific-gravity readings."
                ),
                colName, min(fin), max(fin)
            )),
            "!" = paste(
                "These values were used as supplied (not transformed to",
                "`SG - 1`)."
            ),
            "i" = paste(
                "If this column holds urinary specific gravity, rename it to",
                "{.val specificGravity} in {.code colData(x)} to apply",
                "`SG - 1` solute-excess scaling; otherwise ignore this warning."
            )
        ),
        class = "mastro_warning_assumption"
    )
    invisible(NULL)
}

## Emits the specific-gravity-like assumption warning for one factor column.
.warnOneMeasuredFactorCol <- function(cd, col, actSamp, studyPos, warnedEnv) {
    if (identical(col, "specificGravity")) {
        return(invisible(NULL))
    }
    rawStudy <- cd[[col]][actSamp][studyPos]
    if (!is.numeric(rawStudy)) {
        return(invisible(NULL))
    }
    .warnSpecificGravityLikeColumn(
        as.numeric(rawStudy), col, studyMask = NULL, warnedEnv = warnedEnv
    )
}

## Checks measured-factor `colData(x)` columns once per assessment call so
## quiet candidate/pipeline workers never hide or duplicate the SG-like
## assumption warning.
.warnMeasuredFactorColumns <- function(
    x, factorColsList, actSamp, studyPos, warnedEnv
) {
    if (length(factorColsList) == 0L || length(studyPos) == 0L) {
        return(invisible(NULL))
    }
    cd <- SummarizedExperiment::colData(x)
    cdNames <- colnames(cd)
    for (fc in factorColsList) {
        cols <- if (is.null(fc)) {
            avail <- intersect(.measuredFactorColumns, cdNames)
            if (length(avail) > 0L) avail[1L] else character()
        } else {
            intersect(as.character(fc), cdNames)
        }
        for (col in cols) {
            .warnOneMeasuredFactorCol(cd, col, actSamp, studyPos, warnedEnv)
        }
    }
    invisible(NULL)
}

.transformSpecificGravitySlice <- function(
    vals, sampleIds = NULL, warnedEnv = NULL
) {
    numVals <- .parseSpecificGravity(vals, sampleIds)
    badRange <- !is.na(numVals) &
        (is.infinite(numVals) | numVals < 1.0 | numVals > 1.1)
    if (any(badRange)) {
        .abortBadSpecificGravity(numVals, which(badRange), sampleIds)
    }
    fin <- is.finite(numVals)
    zeroExcess <- fin & (numVals == 1.0)
    if (any(zeroExcess)) {
        already <- if (!is.null(warnedEnv)) warnedEnv$ids else character()
        zeroIds <- .warnZeroSpecificGravity(
            which(zeroExcess), sampleIds, alreadyWarned = already
        )
        if (!is.null(warnedEnv)) {
            warnedEnv$ids <- union(warnedEnv$ids, zeroIds)
        }
    }
    out <- numVals
    out[zeroExcess] <- NA_real_
    out[fin & !zeroExcess] <- numVals[fin & !zeroExcess] - 1.0
    out
}

## Shared transform for a single measured-factor column (used by both
## `.addMeasuredFactorArgs()` and `.extractMeasuredBenchmarkLog2()`).
## Urinary `specificGravity` tracks solute concentration as `SG - 1`;
## process and solvent blanks are skipped silently when `blankMask` marks
## them. Every other factor column is returned untouched (warning once if
## all finite study values lie in [1.000, 1.100]).
.transformMeasuredFactorColumn <- function(
    vals, colName, sampleIds = NULL, warnedEnv = NULL, studyMask = NULL,
    blankMask = NULL
) {
    if (!identical(colName, "specificGravity")) {
        numVals <- .parseNumericMetadataColumn(
            vals, colName, sampleIds = sampleIds, what = "measured factor"
        )
        .warnSpecificGravityLikeColumn(
            numVals, colName, studyMask = studyMask, warnedEnv = warnedEnv
        )
        return(numVals)
    }
    if (is.null(blankMask) || !any(blankMask)) {
        return(.transformSpecificGravitySlice(vals, sampleIds, warnedEnv))
    }
    checkIdx <- which(!as.logical(blankMask))
    out <- rep(NA_real_, length(vals))
    if (length(checkIdx) == 0L) {
        return(out)
    }
    subIds <- if (!is.null(sampleIds)) sampleIds[checkIdx] else NULL
    out[checkIdx] <- .transformSpecificGravitySlice(
        vals[checkIdx], subIds, warnedEnv
    )
    out
}

## Refuses calls supplying both `factorFeature` and `factorColumn`.
.checkFactorSourceConflict <- function(args) {
    if (!is.null(args$factorFeature) && !is.null(args$factorColumn)) {
        .mastroAbort(
            c(
                "Supply either `factorFeature` or `factorColumn`, not both.",
                "x" = paste(
                    "Both a feature name and a `colData(x)` column were",
                    "supplied for `method = \"measuredFactor\"`."
                ),
                "i" = "Omit one of `factorFeature` or `factorColumn`."
            ),
            class = "mastro_error_input"
        )
    }
    invisible(NULL)
}

## Adds the per-sample factor values to the worker arguments, and the
## column(s) used (`factorColumnUsed`, an internal argument): the worker
## records them in what it learned (`factorSource`). A column the verb chose
## because none was given is not a setting: logged as one, it would make the
## pipeline rebuilt by `pipelineOf()` hash differently from the typed one.
## A typed `factorColumn` stays in the settings.
.addMeasuredFactorArgs <- function(
    x, fromLayer, args, verbose = TRUE, qcSamples = NULL
) {
    .checkFactorSourceConflict(args)
    if (!is.null(args$factorFeature)) {
        args$factorValues <- .factorFeatureValues(
            x, fromLayer, args$factorFeature
        )
        return(args)
    }
    cols <- .chooseFactorColumns(x, args$factorColumn, verbose)
    if (any(grepl("creatinin", cols, ignore.case = TRUE))) {
        .warnCreatinine()
    }
    if (isTRUE(args$alreadyApplied)) {
        args$factorColumnUsed <- cols
        return(args)
    }
    actSamp <- .activeSamples(x)
    roles <- .sampleRoles(x)[actSamp]
    studyMask <- .selectSampleMask(x, "study", qcSamples = qcSamples)[actSamp]
    blankMask <- roles %in% c("processBlank", "solventBlank")
    sampleIds <- if (!is.null(colnames(x))) colnames(x)[actSamp] else NULL
    cd <- SummarizedExperiment::colData(x)
    vals <- rep(1, sum(actSamp))
    nonPosMask <- rep(FALSE, sum(actSamp))
    warnedEnv <- new.env(parent = emptyenv())
    warnedEnv$ids <- character()
    warnedEnv$sgLikeCols <- character()
    for (col in cols) {
        colVals <- .transformMeasuredFactorColumn(
            cd[[col]][actSamp], col, sampleIds = sampleIds,
            warnedEnv = warnedEnv, studyMask = studyMask,
            blankMask = blankMask
        )
        nonPos <- is.finite(colVals) & colVals <= 0
        nonPosMask <- nonPosMask | nonPos
        invalidComp <- !is.finite(colVals) | colVals <= 0
        colVals[invalidComp] <- NA_real_
        vals <- vals * colVals
    }
    args$factorColumnUsed <- cols
    args$factorValues <- vals
    if (any(nonPosMask)) {
        args$factorNonPositiveMask <- nonPosMask
    }
    if (length(warnedEnv$ids) > 0L) {
        args$factorWarnedSamples <- warnedEnv$ids
    }
    if ("specificGravity" %in% cols && any(blankMask)) {
        args$factorUnscaledMask <- blankMask
    }
    args
}

.warnCreatinine <- function() {
    .mastroWarn(
        c(
            "Creatinine normalization can distort exposure and diet markers.",
            "i" = paste(
                "Specific gravity, osmolality, or PQN are more reliable",
                "(Rosen Vollmar et al. 2019)."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

.formatOneQuotientSupport <- function(qSup, modeLabel = NULL) {
    base <- sprintf(
        "median %g (range %d-%d of %d reference features)",
        qSup$medianUsableQuotients, qSup$minUsableQuotients,
        qSup$maxUsableQuotients, qSup$nReferenceFeatures
    )
    if (is.null(modeLabel)) base else sprintf("%s: %s", modeLabel, base)
}

.informQuotientSupport <- function(x, method, verbose) {
    if (!isTRUE(verbose) || !method %in% c("pqn", "mdfc", "median")) {
        return(invisible(NULL))
    }
    prov <- S4Vectors::metadata(x)$mastroRecord$provenance
    diag <- prov[[length(prov)]]$diagnostics
    if (is.null(diag)) {
        return(invisible(NULL))
    }
    label <- if (identical(method, "median")) "Median" else toupper(method)
    byMode <- diag$diagnosticsByMode
    if (!is.null(byMode) && length(byMode) > 0L) {
        parts <- vapply(names(diag$diagnosticsByMode), function(m) {
            qs <- diag$diagnosticsByMode[[m]]$quotientSupport
            if (is.null(qs)) "" else .formatOneQuotientSupport(qs, m)
        }, character(1L))
        parts <- parts[nzchar(parts)]
        if (length(parts) > 0L) {
            .mastroInform(
                c("i" = .cliLiteral(sprintf(
                    "%s usable quotients per sample: %s.",
                    label, paste(parts, collapse = "; ")
                ))),
                verbose = verbose
            )
        }
        return(invisible(NULL))
    }
    if (!is.null(diag$quotientSupport)) {
        .mastroInform(
            c("i" = .cliLiteral(sprintf(
                "%s usable quotients per sample: %s.",
                label, .formatOneQuotientSupport(diag$quotientSupport)
            ))),
            verbose = verbose
        )
    }
    invisible(NULL)
}

#' Normalize sample intensities to remove dilution and loading differences
#'
#' Adjusts per-sample intensities while keeping internal standards in `altExp`
#' synchronized. Methods by family:
#' - Mathematical dilution estimators: `"pqn"`, `"mdfc"`, `"median"`, and
#'   `"totalSum"`. Also `"mstus"`.
#' - Measured sample factors: `"measuredFactor"`.
#' - Spiked internal standards: `"internalStandard"`, `"bmis"`, `"nomis"`, and
#'   `"lipidClassIS"`. Also `"ccmn"`.
#' - Empirical distribution alignment: `"quantile"`, `"classQuantile"`, and
#'   `"eigenMS"`.
#' - Baseline: `"none"` (explicit no-op).
#'
#' @inheritParams mastroParams
#' @param method Character string naming a registered normalization method
#'     (`"pqn"` by default; call `listMethods("normalization")` to inspect all
#'     15 options).
#' @param ... Method-specific parameters checked against the chosen method's
#'     definition. Examples include `bandwidth`, `minDetection`, `factorColumn`,
#'     `factorFeature`, `alreadyApplied`, `standard`, `standardMap`,
#'     `minImprovement`, and `nComp`.
#' @param reference Optional reference specification for factor-based methods:
#'     `"all"` (default), `"pooledQC"`, `"study"`, a sample ID, or a level of
#'     `group` (which marks the layer as having used biological group labels).
#'     The default `"all"` uses all active samples except blanks
#'     (`processBlank`, `solventBlank`) and dilution QCs, so that neither pulls
#'     the reference spectrum. Neither `"pqn"` nor `"mdfc"` requires pooled QCs
#'     or a control group.
#' @param featureSubset Optional subset of features from which dilution factors
#'     are estimated:
#' - `"all"` (default): all active features.
#' - `"qcStable"`: features with `qcRSD <= 30`.
#' - `"complete"`: features observed in >= 95% of the active samples except
#'   blanks and dilution QCs.
#' - A character vector of feature IDs.
#' @param name Character string naming the new layer (`"normalized"` by
#'     default).
#'
#' @details
#' For biofluids and general untargeted metabolomics, probabilistic quotient
#' normalization (`"pqn"`, Dieterle et al. 2006) is the default. It uses the
#' median quotient across features, needs no pooled QCs or control group (the
#' default `reference = "all"` takes the median across all active samples except
#' blanks and dilution QCs), and runs Low et al. (2024)'s label-free
#' symmetry-factor diagnostic with a sampling-aware expected band (at least
#' 0.80--1.25 and widening with finite feature count and quotient spread; blanks
#' are left out of the reference and symmetry check, and any warning reports the
#' observed symmetry factor alongside its expected spread). In small, noisy
#' panels the widened band has limited power to detect moderate asymmetry, so
#' silence of the warning is not evidence of symmetry. In particular, when
#' roughly half (about 50%--55%) of a sample's features shift together, even
#' strongly (e.g., 4-fold), the two halves look symmetric around their
#' midpoint and the sample is usually not flagged while its PQN factor is
#' biased (see `plotSymmetry()`). Do not switch
#' normalization methods on the symmetry warning alone: inspect with
#' `assessNormalization()` and `plotSymmetry()`, and compare against a measured
#' physiological dilution column via `method = "measuredFactor"` when available.
#' Sensitivity across `"pqn"` and `"mdfc"` in `assessRobustness()` is read in
#' one direction only: a disagreement between the two can reveal an unbalanced
#' change, whereas their agreement does not confirm a balanced one, because
#' both methods rest on the assumption that most features are unchanged.
#' When the group column is present, the symmetry factors of the study samples
#' are also compared between the study groups (Kruskal-Wallis test on the log
#' symmetry factors; rank eta squared as the effect size) for `"pqn"`,
#' `"mdfc"`, `"median"`, `"quantile"`, `"totalSum"`, and `"mstus"`, and a
#' warning names the groups when they differ strongly (`p < 0.01` and rank
#' eta squared of at least 0.14). Very small group sizes (such as 4 vs 4)
#' cannot reach `p < 0.01` under Kruskal-Wallis even under complete separation,
#' so silence on small cohorts does not confirm balanced change; the stored
#' `assessNormalization()` diagnostic records the minimum achievable p-value
#' (`minAchievableP`, `underpowered`) and exact Wilcoxon p-value for two
#' untied groups (`exactPValue`). A complementary dilution-invariant check also
#' tests whether per-feature median differences between study groups split into
#' two separate modes with at least 30% of the features in the smaller one,
#' catching large split shifts where the single-sample symmetry factor
#' collapses toward 1.0. A pure
#' difference in dilution between the groups triggers neither check. Both
#' comparisons read the group labels only to warn: they change no factor and do
#' not mark the layer as label-using.
#' `"mdfc"` (Yu & Huan 2022; Low et al. 2024) estimates each sample's dilution
#' factor from the kernel-density mode of log2 quotients and requires no pooled
#' QCs or control group. Factors are computed separately per ion mode whenever
#' `rowData(x)$ionMode` contains both positive and negative modes.
#'
#' For `method = "measuredFactor"`, supply either `factorColumn` or
#' `factorFeature`, not both (passing both aborts with `mastro_error_input`).
#' Measured-factor columns must hold positive finite numbers. A column stored
#' as an R `factor` is refused; a sample with a zero or negative value in any
#' column (including paired negative values in multi-column composites) gets no
#' factor and `NA` values in the new layer, with a warning. A
#' `colData(x)` column named `"specificGravity"` is treated as urinary
#' refractometer specific gravity in (1.000, 1.100]. It is transformed
#' internally to solute excess `SG - 1` before computing relative factors (and
#' before multiplying with any other column in a multi-column `factorColumn`).
#' Here, values equal to `1.000` receive no factor (`NA`) with a warning, and
#' values < 1.000 or > 1.100 stop with an error naming the accepted form.
#' Process blanks (`"processBlank"`) and solvent blanks (`"solventBlank"`)
#' receive no specific-gravity factor silently and remain unscaled, while
#' study, pooled QC, reference, and dilution QC samples are checked. All other
#' factor columns are used as supplied. If another column's finite study values
#' all lie in `[1.000, 1.100]`, MastroLab warns once
#' (`mastro_warning_assumption`) that they were used as supplied and advises
#' renaming the column to `"specificGravity"` if `SG - 1` scaling is intended.
#'
#' For `"internalStandard"` and `"bmis"`, if the chosen internal standard is
#' missing or non-positive in a sample, the affected feature cells in that
#' sample are set to `NA` (rather than left unnormalized) with a warning naming
#' the affected samples, and `missingISSamples` / `affectedFeatures` are
#' recorded in `provenance(x)`. In `"bmis"`, candidate standards and the
#' unnormalized baseline are compared on the same set of pooled QCs. For
#' `"pqn"`, `"mdfc"`, `"median"`, and `"mstus"`, any sample other than a blank
#' with zero usable positive observations aborts with `mastro_error_assumption`.
#' A blank without usable values is set to `NA` with a warning that names it.
#' `"totalSum"` aborts with `mastro_error_requirement` when no feature is
#' observed in every active non-blank, non-dilution sample. For `"pqn"`,
#' `"mdfc"`, and `"median"`, the number of finite quotients backing each
#' sample's factor is recorded as `quotientSupport` in the step provenance
#' (`learned` and `diagnostics`, per ion mode when multiple modes are present)
#' and printed when `verbose = TRUE`.
#'
#' @section What it needs:
#' Per-ion-mode active feature minimums are enforced consistently across
#' `listMethods()`, `checkData()`, and `normalizeSamples()`: `"pqn"`,
#' `"mdfc"`, `"median"`, `"quantile"`, and `"classQuantile"` require at least
#' 20 active features per ion mode; `"totalSum"` and `"mstus"` require at least
#' 10 active features per ion mode; `"eigenMS"` requires at least 15.
#'
#' An input layer on the `"linear"` scale, or on the `"log"` scale for methods
#' with a log-scale form. The following methods give the same result on linear
#' and plain log scales (exact when each median has an odd number of values):
#' - Quotient and factor methods: `"pqn"`, `"mdfc"`, `"median"`,
#'   `"measuredFactor"`, and `"none"`.
#' - Internal-standard methods: `"internalStandard"`, `"bmis"`, `"nomis"`,
#'   `"lipidClassIS"`, and `"ccmn"`.
#'
#' On values from glog, VSN, CLR or ALR, which are not a plain logarithm, their
#' log-scale form is an approximation, and the step warns
#' (`mastro_warning_order`). `"quantile"` and `"classQuantile"`
#' also run on a log layer, but average log values, so their result differs
#' from the linear route. On a log layer, six methods require a recorded log
#' base (`layers(x)$logBase`; see `declareLayer()`) and stop otherwise:
#' `"mdfc"`, `"measuredFactor"`, `"bmis"`, `"nomis"`, `"lipidClassIS"`, and
#' `"ccmn"`. `"pqn"`, `"median"`, and `"quantile"` give the
#' same values in every base, so they also run when the base is not recorded
#' (for example on a VSN layer). Only their symmetry factors, which need the
#' base, are then skipped, and the step says so. `"eigenMS"` needs a log layer;
#' `"totalSum"` and `"mstus"` need a linear one. Additional metadata
#' requirements:
#' - Internal-standard methods: `altExp(x, "internal_standards")`. `"bmis"`
#'   also requires at least 3 pooled QCs in every batch, and `"lipidClassIS"`
#'   requires `lipidClass` in `rowData(x)`.
#' - `"measuredFactor"`: a `colData(x)` factor column or `factorFeature`.
#' - Label-aware methods (`"classQuantile"`, `"ccmn"`, `"eigenMS"`): require a
#'   grouping column. Supply `group` labels in `colData(x)`.
#'
#' `"totalSum"` sums only the features observed in every active non-blank,
#' non-dilution sample; `"median"` and `"mstus"` use the features observed in
#' at least `minDetection` of active non-blank, non-dilution samples. With
#' `featureSubset`, every ion mode must keep the method's minimum number of
#' features.
#'
#' @return `x` (`MastroExperiment`) with one new assay layer `name`,
#'     synchronized internal standards, and one provenance record.
#'
#' @references
#' Dieterle F, Ross A, Schlotterbeck G, Senn H (2006) Probabilistic quotient
#' normalization as robust method to account for dilution of complex
#' biological mixtures. Application in 1H NMR metabonomics. *Anal Chem*
#' 78(13):4281-4290. \doi{10.1021/ac051632c}
#'
#' Low B, Wang Y, Zhao T, Yu H, Huan T (2024) Closing the knowledge gap of
#' post-acquisition sample normalization in untargeted metabolomics. *ACS Meas
#' Sci Au* 4(6):702-711. \doi{10.1021/acsmeasuresciau.4c00047}
#'
#' Sysi-Aho M, Katajamaa M, Yetukuri L, Orešič M (2007) Normalization method
#' for metabolomics data using optimal selection of multiple internal
#' standards. *BMC Bioinformatics* 8(1):93. \doi{10.1186/1471-2105-8-93}
#'
#' Zhao Y, Wong L, Goh WWB (2020) How to do quantile normalization correctly
#' for gene expression data analyses. *Sci Rep* 10(1):15534.
#' \doi{10.1038/s41598-020-72664-6}
#'
#' Hicks SC, Okrah K, Paulson JN, Quackenbush J, Irizarry RA, Bravo HC (2018)
#' Smooth quantile normalization. *Biostatistics* 19(2):185-198.
#' \doi{10.1093/biostatistics/kxx028}
#'
#' Yu H, Huan T (2022) MAFFIN: metabolomics sample normalization using maximal
#' density fold change with high-quality metabolic features and corrected
#' signal intensities. *Bioinformatics* 38(13):3429-3437.
#' \doi{10.1093/bioinformatics/btac355}
#'
#' @family processing
#' @seealso `transformValues()`, `scaleFeatures()`, `listMethods()`,
#'     `methodInfo()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' exNorm <- normalizeSamples(ex, method = "pqn", reference = "pooledQC")
#' layers(exNorm)
normalizeSamples <- function(
    x,
    method = "pqn",
    ...,
    reference = NULL,
    featureSubset = NULL,
    group = NULL,
    qcSamples = NULL,
    from = NULL,
    name = "normalized",
    allowInvalidOrder = FALSE,
    seed = NULL,
    verbose = TRUE
) {
    x <- .asMastro(x)
    spec <- .method("normalization", method)
    resolved <- .resolveLayer(
        x, from = from, spec = spec, allowInvalidOrder = allowInvalidOrder
    )
    gCol <- if (!is.null(group)) group else "group"
    if (identical(method, "measuredFactor")) {
        extraPreview <- list(...)
        hasCustomFac <- !is.null(extraPreview$factorColumn) ||
            !is.null(extraPreview$factorFeature)
        if (!hasCustomFac) {
            .preflight(x, spec, resolved$layer, qcSamples, groupCol = gCol)
        }
    } else {
        .preflight(x, spec, resolved$layer, qcSamples, groupCol = gCol)
    }
    args <- .methodArgs(spec, ...)
    refInfo <- .resolveNormReference(
        x, reference, group, qcSamples, specFitOn = spec$fitOn
    )
    args$featureMask <- .checkedFeatureMask(
        x, spec, resolved$layer, featureSubset
    )
    if (identical(method, "measuredFactor")) {
        args <- .addMeasuredFactorArgs(
            x, resolved$layer, args, verbose, qcSamples = qcSamples
        )
    }
    groupToPass <- if (spec$usesLabels) gCol else group
    extraVerb <- list(
        reference = reference,
        featureSubset = featureSubset,
        group = group
    )
    out <- .applyStep(
        x = x, step = "normalization", spec = spec, resolved = resolved,
        name = name, args = args, extraParams = extraVerb,
        fitOn = refInfo$fitOn, qcSamples = qcSamples,
        groupCol = groupToPass,
        usesLabels = spec$usesLabels || refInfo$usesLabels,
        seed = seed, verb = "normalizeSamples", verbose = verbose
    )
    .warnMissingISInSamples(out, method)
    .informQuotientSupport(out, method, verbose)
    .warnSymmetryByGroup(
        out, method, gCol, qcSamples, fromLayer = resolved$layer
    )
    .appendPostStepWarnings(out)
}

## ---- Method registrations (15 normalization methods) ----

.registerMethod(
    step = "normalization", id = "none",
    label = "No sample normalization",
    worker = .normNone, logForm = .normNoneLog,
    scale = "either", sets = "normalized", fitOn = "all",
    isMode = "none", complexity = 0L,
    assumptions = "Samples already have comparable loading and dilution.",
    citation = "doi:10.1021/acsmeasuresciau.4c00047",
    evidence = list(grade = "A", reviewed = "2026-09-25"),
    card = "normalization/none.md"
)

.registerMethod(
    step = "normalization", id = "pqn",
    label = "Probabilistic quotient normalization",
    worker = .normPQN, logForm = .normPQNLog,
    logFormBase = "free",
    scale = "either", sets = "normalized", fitOn = "all",
    requires = "positiveValues", perIonMode = TRUE, isMode = "sameFactors",
    complexity = 2L, minFeatures = 20L,
    assumptions = "Most features (>50%) are not unidirectionally regulated.",
    citation = "doi:10.1021/ac051632c",
    evidence = list(grade = "A", reviewed = "2026-09-25"),
    card = "normalization/pqn.md"
)

.registerMethod(
    step = "normalization", id = "mdfc",
    label = "Maximal density fold change normalization",
    worker = .normMDFC, logForm = .normMDFCLog,
    scale = "either", sets = "normalized", fitOn = "all",
    requires = "positiveValues", perIonMode = TRUE, isMode = "sameFactors",
    complexity = 2L, minFeatures = 20L,
    assumptions = "The mode of log2 quotients is formed by unchanged features.",
    citation = "doi:10.1093/bioinformatics/btac355",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "normalization/mdfc.md"
)

.registerMethod(
    step = "normalization", id = "median",
    label = "Sample median normalization",
    worker = .normMedian, logForm = .normMedianLog,
    logFormBase = "free",
    scale = "either", sets = "normalized", fitOn = "all",
    requires = "positiveValues", perIonMode = TRUE, isMode = "sameFactors",
    complexity = 2L, minFeatures = 20L,
    assumptions = "Sample median over complete features tracks amount.",
    citation = "doi:10.1021/ac0519312",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "normalization/median.md"
)

.registerMethod(
    step = "normalization", id = "totalSum",
    label = "Total-sum normalization",
    worker = .normTotalSum,
    scale = "linear", sets = "normalized", fitOn = "all",
    requires = "positiveValues", perIonMode = TRUE, isMode = "sameFactors",
    baselineOnly = TRUE, complexity = 2L, minFeatures = 10L,
    assumptions = "Total ion signal is constant across samples (baseline).",
    citation = "doi:10.1021/ac0519312",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "normalization/totalSum.md"
)

.registerMethod(
    step = "normalization", id = "mstus",
    label = "MS total useful signal normalization",
    worker = .normMSTUS,
    scale = "linear", sets = "normalized", fitOn = "all",
    requires = "positiveValues", perIonMode = TRUE, isMode = "sameFactors",
    complexity = 2L, minFeatures = 10L,
    assumptions = "Sum of consistently detected features tracks amount.",
    citation = "doi:10.1016/j.jchromb.2009.01.007",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "normalization/mstus.md"
)

.registerMethod(
    step = "normalization", id = "measuredFactor",
    label = "Measured sample factor normalization",
    worker = .normMeasuredFactor, logForm = .normMeasuredFactorLog,
    scale = "either", sets = "normalized", fitOn = "study",
    requires = "measuredFactor", perIonMode = FALSE, isMode = "sameFactors",
    complexity = 1L,
    assumptions = "Analytes scale proportionally with the measured factor.",
    citation = "doi:10.1016/j.chroma.2015.12.056",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "normalization/measuredFactor.md"
)

.registerMethod(
    step = "normalization", id = "internalStandard",
    label = "Internal-standard normalization",
    worker = .normInternalStandard, logForm = .normInternalStandardLog,
    scale = "either", sets = "normalized", fitOn = "all",
    requires = "internalStandards", perIonMode = TRUE, isMode = "source",
    complexity = 2L,
    assumptions = "Spiked internal standard(s) track recovery and loading.",
    citation = "doi:10.1186/1471-2105-8-93",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "normalization/internalStandard.md"
)

.registerMethod(
    step = "normalization", id = "bmis",
    label = "Best-matched internal standard (B-MIS)",
    worker = .normBMIS, logForm = .normBMISLog,
    scale = "either", sets = "normalized", fitOn = "pooledQC",
    requires = c("internalStandards", "pooledQCPerBatch"),
    perIonMode = TRUE, isMode = "source", fitted = TRUE, complexity = 3L,
    assumptions = "Pooled QCs identify the standard matching each analyte.",
    citation = "doi:10.1021/acs.analchem.7b04400",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "normalization/bmis.md"
)

.registerMethod(
    step = "normalization", id = "nomis",
    label = "Optimal selection of multiple internal standards (NOMIS)",
    worker = .normNOMIS, logForm = .normNOMISLog,
    scale = "either", sets = "normalized", fitOn = "all",
    requires = c("internalStandards", "positiveValues"),
    perIonMode = TRUE, isMode = "source", fitted = TRUE, complexity = 3L,
    assumptions = "Log technical error is linear in log internal standards.",
    citation = "doi:10.1186/1471-2105-8-93",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "normalization/nomis.md"
)

.registerMethod(
    step = "normalization", id = "lipidClassIS",
    label = "Lipid-class internal-standard normalization",
    worker = .normLipidClassIS, logForm = .normLipidClassISLog,
    scale = "either", sets = "normalized", fitOn = "all",
    requires = c("internalStandards", "lipidClass"),
    perIonMode = TRUE, isMode = "source", complexity = 3L,
    assumptions = "Lipids in the same class and ion mode co-ionize similarly.",
    citation = "doi:10.1186/s12859-019-2803-8",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "normalization/lipidClassIS.md"
)

.registerMethod(
    step = "normalization", id = "quantile",
    label = "Quantile normalization",
    worker = .normQuantile, logForm = .normQuantileLog,
    logFormBase = "free",
    scale = "either", sets = "normalized", fitOn = "all",
    perIonMode = TRUE, isMode = "skip", complexity = 4L, minFeatures = 20L,
    assumptions = "True intensity distributions are identical across samples.",
    citation = "doi:10.1093/bioinformatics/19.2.185",
    evidence = list(grade = "B", reviewed = "2026-09-25"),
    card = "normalization/quantile.md"
)

.registerMethod(
    step = "normalization", id = "classQuantile",
    label = "Class-specific quantile normalization",
    worker = .normClassQuantile, logForm = .normClassQuantile,
    scale = "either", sets = "normalized", fitOn = "all",
    requires = "groupLabels", perIonMode = TRUE, isMode = "skip",
    usesLabels = TRUE, complexity = 4L, minFeatures = 20L,
    assumptions = "Samples within each group share one distribution.",
    citation = "doi:10.1038/s41598-020-72664-6",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "normalization/classQuantile.md"
)

.registerMethod(
    step = "normalization", id = "ccmn",
    label = "Cross-contribution compensating normalization (CCMN)",
    worker = .normCCMN, logForm = .normCCMNLog,
    scale = "either", sets = "normalized", fitOn = "all",
    requires = c("internalStandards", "groupLabels", "positiveValues"),
    perIonMode = TRUE, isMode = "source", usesLabels = TRUE, fitted = TRUE,
    complexity = 4L,
    assumptions = "Standards capture noise after projecting out group design.",
    citation = "doi:10.1021/ac901143w",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "normalization/ccmn.md"
)

.registerMethod(
    step = "normalization", id = "eigenMS",
    label = "EigenMS SVD residual normalization",
    worker = .runEigenMSWorker,
    scale = "log", sets = "normalized", fitOn = "all",
    requires = "groupLabels", perIonMode = TRUE, isMode = "skip",
    usesLabels = TRUE, fitted = TRUE, stochastic = TRUE, complexity = 4L,
    minFeatures = 15L, allowsNA = FALSE, package = "ProteoMM",
    assumptions = "Major residual SVD trends after group ANOVA are technical.",
    citation = "doi:10.1371/journal.pone.0116221",
    evidence = list(grade = "C", reviewed = "2026-11-21"),
    card = "normalization/eigenMS.md"
)
