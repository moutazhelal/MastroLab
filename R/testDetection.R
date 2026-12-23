#' @include testContrast.R
NULL

## Detected in one group, not (or less often) in the other: a test on the
## record of what each value was, for the metabolites that a test on
## measured values cannot see.

## ---- Fisher's exact test on detected / not detected -----------------------

## A relative tolerance for comparing probabilities and p-values that are
## equal in exact arithmetic: the one `stats::fisher.test()` uses to find
## the tables at most as likely as the observed one.
.detectionRelErr <- 1 + 1e-7

## Two-sided p-value of Fisher's exact test (Fisher 1922,
## doi:10.2307/2340521) on one 2 x 2 table of detected / not detected by
## group: `k` of the `m` samples of the numerator group and `nDet - k` of
## the `n` samples of the denominator group detect the feature. Given the
## total `nDet`, k follows the hypergeometric distribution
##   P(k) = choose(m, k) choose(n, nDet - k) / choose(m + n, nDet),
##   max(0, nDet - n) <= k <= min(nDet, m),
## and the p-value is the sum of P over the tables at most as likely as the
## observed one (up to the relative tolerance 1e-7). Computed as
## `stats::fisher.test()` computes it, so the two agree to the last digit.
## Assumes independent samples.
.fisherTableP <- function(k, nDet, m, n) {
    d <- .fisherTableProbs(nDet, m, n)
    p <- sum(d$prob[d$prob <= d$prob[k - d$lo + 1L] * .detectionRelErr])
    max(0, min(1, p))
}

## The hypergeometric probabilities of every table with total `nDet`, as
## `stats::fisher.test()` forms them (on the log scale, scaled by the
## largest), and the smallest count `lo` of the numerator group.
.fisherTableProbs <- function(nDet, m, n) {
    lo <- max(0L, nDet - n)
    hi <- min(nDet, m)
    logd <- stats::dhyper(lo:hi, m, n, nDet, log = TRUE)
    d <- exp(logd - max(logd))
    list(prob = d / sum(d), lo = lo)
}

## Fisher's p-value of every feature, from its count in the numerator group
## (`kNum`) and its total (`nDet`) over `nNum` and `nDen` samples (scalar or
## per-feature vectors when `excludeMissing = TRUE`). Each distinct tuple is
## computed once; features with an empty effective group get `NA_real_`.
.detectionFisherP <- function(kNum, nDet, nNum, nDen) {
    nFeat <- length(kNum)
    nA <- rep_len(as.integer(nNum), nFeat)
    nB <- rep_len(as.integer(nDen), nFeat)
    out <- rep(NA_real_, nFeat)
    ok <- nA > 0L & nB > 0L
    if (!any(ok)) {
        return(out)
    }
    key <- paste(kNum[ok], nDet[ok], nA[ok], nB[ok])
    first <- !duplicated(key)
    p <- mapply(
        .fisherTableP, kNum[ok][first], nDet[ok][first],
        nA[ok][first], nB[ok][first]
    )
    out[ok] <- as.numeric(p)[match(key, key[first])]
    out
}

## The smallest p-value Fisher's test can give a feature that `nDet` of the
## compared samples detect, whichever samples they are: the p-value of the
## least likely table with that total (Tarone 1990, doi:10.2307/2531456).
## 1 when no sample or every sample detects it; `NA_real_` when an effective
## group is empty.
.fisherMinP <- function(nDet, nNum, nDen) {
    nFeat <- length(nDet)
    nA <- rep_len(as.integer(nNum), nFeat)
    nB <- rep_len(as.integer(nDen), nFeat)
    out <- rep(NA_real_, nFeat)
    ok <- nA > 0L & nB > 0L
    if (!any(ok)) {
        return(out)
    }
    key <- paste(nDet[ok], nA[ok], nB[ok])
    first <- !duplicated(key)
    vals <- mapply(function(tot, m, n) {
        d <- .fisherTableProbs(tot, m, n)$prob
        max(0, min(1, sum(d[d <= min(d) * .detectionRelErr])))
    }, nDet[ok][first], nA[ok][first], nB[ok][first])
    out[ok] <- as.numeric(vals)[match(key, key[first])]
    out
}

## The smallest p-value the design can give any feature: the smallest of
## .fisherMinP() over every possible total.
.fisherDesignMinP <- function(nNum, nDen) {
    min(.fisherMinP(seq.int(0L, nNum + nDen), nNum, nDen))
}

## Which features count in the adjustment for multiple testing: those
## whose smallest possible p-value is at most `alpha`. Leaving out the tests
## that cannot reach significance is Tarone's idea (Tarone 1990,
## doi:10.2307/2531456), which Gilbert used with the false discovery rate
## (Gilbert 2005, doi:10.1111/j.1467-9876.2005.00475.x), both with a
## stricter threshold than this one. The rule is valid because the smallest
## possible p-value depends only on how many compared samples detect the
## feature in total, the margin on which the exact test conditions, never
## on which group they are in: a filter independent of the test under the
## null hypothesis (Bourgon, Gentleman and Huber 2010,
## doi:10.1073/pnas.0914005107). "At most" holds up to the relative
## tolerance of `stats::fisher.test()`: a p-value equal to `alpha` in exact
## arithmetic counts.
.countsInAdjustment <- function(minP, alpha) {
    !is.na(minP) & minP <= alpha * .detectionRelErr
}

## ---- Fisher's exact test within batches -----------------------------------

## With several batches the two groups are compared inside each batch: every
## batch gives one 2 x 2 table, the number of its samples that detect the
## feature is held fixed, and the statistic is the number of detections in
## the numerator group summed over the batches. Under the null hypothesis it
## follows the convolution of the hypergeometric distributions of the
## batches (Birch 1964, doi:10.1111/j.2517-6161.1964.tb00564.x); the p-value
## is the sum over the totals at most as likely as the observed one, as
## `stats::mantelhaen.test(exact = TRUE)` computes it. With one batch it is
## Fisher's exact test. A batch that holds one group only has one possible
## table and adds nothing. Assumes independent samples.

## The samples of the numerator (`m`) and the denominator group (`n`) in
## every batch and, as matrices of features by batches, the detections in the
## numerator group (`k`) and in both groups (`nDet`).
.detectionBatchCounts <- function(det, inNum, batch) {
    count <- function(cols) {
        out <- vapply(levels(batch), function(b) {
            as.integer(MatrixGenerics::rowSums2(
                det[, cols & batch == b, drop = FALSE]
            ))
        }, integer(nrow(det)))
        matrix(out, nrow = nrow(det))
    }
    list(
        m = as.integer(table(batch[inNum])),
        n = as.integer(table(batch[!inNum])),
        k = count(inNum), nDet = count(rep(TRUE, length(inNum)))
    )
}

## The distribution of the sum of two independent counts.
.convolveProbs <- function(a, b) {
    if (length(a) < length(b)) {
        return(.convolveProbs(b, a))
    }
    out <- numeric(length(a) + length(b) - 1L)
    for (i in seq_along(b)) {
        at <- seq_along(a) + i - 1L
        out[at] <- out[at] + a * b[i]
    }
    out
}

## The probability of every total of detections in the numerator group, given
## the detections `nDet` of every batch, and the smallest total `lo`.
.batchTableProbs <- function(nDet, m, n) {
    lo <- pmax(0L, nDet - n)
    prob <- 1
    for (b in which(pmin(nDet, m) > lo)) {
        prob <- .convolveProbs(
            prob, .fisherTableProbs(nDet[b], m[b], n[b])$prob
        )
    }
    list(prob = prob / sum(prob), lo = sum(lo))
}

## The p-value of a table with probability `ref` among `prob`.
.atMostAsLikely <- function(ref, prob) {
    max(0, min(1, sum(prob[prob <= ref * .detectionRelErr])))
}

## The p-value and the smallest possible p-value of every feature from its
## counts by batch. Features with the same detections in every batch share
## one distribution.
.detectionBatchP <- function(counts) {
    margins <- do.call(paste, as.data.frame(counts$nDet))
    total <- as.integer(rowSums(counts$k))
    pValue <- minPValue <- rep(NA_real_, length(total))
    for (rows in split(seq_along(total), factor(margins, unique(margins)))) {
        d <- .batchTableProbs(counts$nDet[rows[1L], ], counts$m, counts$n)
        pValue[rows] <- vapply(
            d$prob[total[rows] - d$lo + 1L], .atMostAsLikely, numeric(1),
            prob = d$prob
        )
        minPValue[rows] <- .atMostAsLikely(min(d$prob), d$prob)
    }
    list(pValue = pValue, minPValue = minPValue)
}

## The difference in detection rate inside the batches, averaged with the
## weights m n / (m + n) of the Mantel-Haenszel statistic (Mantel and
## Haenszel 1959, doi:10.1093/jnci/22.4.719), so that its sign is that of the
## observed minus the expected detections in the numerator group.
.detectionBatchDiff <- function(counts) {
    both <- counts$m > 0L & counts$n > 0L
    m <- counts$m[both]
    n <- counts$n[both]
    k <- counts$k[, both, drop = FALSE]
    other <- counts$nDet[, both, drop = FALSE] - k
    weight <- m * n / (m + n)
    rate <- sweep(k, 2L, m, "/") - sweep(other, 2L, n, "/")
    as.numeric(rate %*% weight) / sum(weight)
}

## Fisher's test of every feature within the batches: p-values, the
## difference inside the batches and the smallest p-value of the design, that
## of a feature detected in every sample of one group and in none of the
## other in every batch.
.runFisherWithinBatches <- function(det, inNum, batch) {
    counts <- .detectionBatchCounts(det, inNum, batch)
    extreme <- vapply(list(counts$m, counts$n), function(nDet) {
        d <- .batchTableProbs(nDet, counts$m, counts$n)$prob
        .atMostAsLikely(min(d), d)
    }, numeric(1))
    c(.detectionBatchP(counts), list(
        rateDiff = .detectionBatchDiff(counts), designMinP = min(extreme)
    ))
}

## ---- The two-part permutation test ----------------------------------------

## The most assignments of the group labels that are enumerated; beyond it
## `nPermutations` are drawn at random. 200,000 covers 10 against 10
## (184,756).
.twoPartMaxExact <- 2e5

## The two-part statistic (detection, then the values of the detected
## cells) for counts on one or more assignments of the labels. With nA and
## nB samples, nDet of them detecting the feature (kA in the numerator
## group) and nVal of the detected cells holding a value (mA in the
## numerator group, whose ranks among them sum to wA):
##   statistic = z1 squared + z2 squared, where
##   z1 squared: (kA / nA - kB / nB)^2 over p (1 - p) (1 / nA + 1 / nB),
##          p = nDet / (nA + nB): the squared z of the difference in
##          detection rate (pooled variance); 0 when every or no sample
##          detects the feature;
##   z2 squared: (wA - mA (nVal + 1) / 2)^2 over
##          mA mB / 12 ((nVal + 1) - sum(t^3 - t) / (nVal (nVal - 1))):
##          the squared z of the Wilcoxon rank-sum of the numerator group
##          among the detected cells that hold a value (Wilcoxon 1945,
##          doi:10.2307/3001968), with the correction for ties (t: the
##          sizes of the groups of tied values) and no continuity
##          correction; 0 when a group has no such cell.
## kA, mA, wA: a vector, or a matrix of features by assignments; nDet,
## nVal, tieSum: one per feature (recycled down the columns). No reference
## distribution is assumed: the p-value comes from the assignments
## (.twoPartPermutation()).
.twoPartStatistic <- function(kA, mA, wA, nDet, nVal, tieSum, nA, nB) {
    p <- nDet / (nA + nB)
    z1 <- (kA / nA - (nDet - kA) / nB)^2 /
        (p * (1 - p) * (1 / nA + 1 / nB))
    z1[!is.finite(z1)] <- 0
    v <- mA * (nVal - mA) / 12 *
        ((nVal + 1) - tieSum / (nVal * (nVal - 1)))
    z2 <- (wA - mA * (nVal + 1) / 2)^2 / v
    z2[!is.finite(z2) | !(v > 0)] <- 0
    z1 + z2
}

## Per feature: the ranks of the detected cells that hold a value (0
## elsewhere; ties get their mean rank), how many such cells there are, the
## tie term sum(t^3 - t) of their values, and whether all observed values are
## identical (so the rank-sum part is 0 on every label assignment).
.twoPartRanks <- function(valued, vals) {
    nFeat <- nrow(vals)
    ranks <- matrix(0, nFeat, ncol(vals))
    tieSum <- numeric(nFeat)
    nVal <- MatrixGenerics::rowSums2(valued)
    allEqual <- rep(TRUE, nFeat)
    for (i in which(nVal > 0L)) {
        ok <- valued[i, ]
        v <- vals[i, ok]
        ranks[i, ok] <- rank(v)
        u <- unique(v)
        allEqual[i] <- length(u) <= 1L
        t <- tabulate(match(v, u))
        tieSum[i] <- sum(t^3 - t)
    }
    list(ranks = ranks, nVal = nVal, tieSum = tieSum, allEqual = allEqual)
}

## The assignments of `nA` numerator labels to `n` samples, one per column
## (1 = numerator): all of them when there are at most `maxExact`, else
## `nDraw` drawn at random from the caller's random stream (the verb sets a
## local seed). With equal groups every assignment and its mirror (the
## labels swapped) give the same two-part statistic, so only the half in
## which the first sample is a numerator sample is enumerated, each with
## `weight` 2.
.labelAssignments <- function(n, nA, nDraw, maxExact = .twoPartMaxExact) {
    total <- choose(n, nA)
    exact <- total <= maxExact
    half <- exact && 2L * nA == n
    idx <- if (half) {
        rest <- if (nA > 1L) {
            utils::combn(n - 1L, nA - 1L) + 1L
        } else {
            matrix(integer(), 0L, 1L)
        }
        rbind(1L, rest)
    } else if (exact) {
        utils::combn(n, nA)
    } else {
        vapply(seq_len(nDraw), function(b) sample.int(n, nA), integer(nA))
    }
    idx <- matrix(idx, nrow = nA)
    assign <- matrix(0, n, ncol(idx))
    assign[cbind(c(idx), rep(seq_len(ncol(idx)), each = nA))] <- 1
    list(
        assign = assign, exact = exact, total = total,
        weight = if (half) 2 else 1
    )
}

## Permutation p-values of the two-part statistic (.twoPartStatistic())
## for every feature (row) of `det` (detected cells, logical) and `vals`
## (the values of the value part: NA where a detected cell holds no
## value), with the samples of the numerator group `inNum`. The p-value is
## the share of assignments of the group labels whose statistic is at
## least the observed one: of all assignments when there are at most
## `maxExact`, else p = (b + 1) / (B + 1) over B = `nPermutations` random
## ones (Phipson and Smyth 2010, doi:10.2202/1544-6115.1585). Also
## returns, per feature, the smallest p-value its counts and values could
## give (when drawn, 1 / (B + 1), and 1 for a constant feature that no
## compared sample detects or that every compared sample detects with
## identical values: its statistic is 0 on every assignment), and for the
## design the smallest p-value any feature could give (2 / total for equal
## groups, whose mirrored assignments give the same statistic; 1 / total
## otherwise; 1 / (B + 1) when drawn).
.twoPartPermutation <- function(
    det, vals, inNum, nPermutations = 99999L, maxExact = .twoPartMaxExact
) {
    n <- length(inNum)
    nA <- sum(inNum)
    nB <- n - nA
    valued <- det & !is.na(vals)
    rk <- .twoPartRanks(valued, vals)
    parts <- list(det = det * 1, valued = valued * 1, ranks = rk$ranks)
    nDet <- MatrixGenerics::rowSums2(parts$det)
    obs <- .twoPartStatistic(
        drop(parts$det %*% inNum), drop(parts$valued %*% inNum),
        drop(rk$ranks %*% inNum), nDet, rk$nVal, rk$tieSum, nA, nB
    )
    lab <- .labelAssignments(n, nA, nPermutations, maxExact)
    counts <- .twoPartCounts(lab$assign, parts, rk, nDet, obs, nA, nB)
    used <- if (lab$exact) lab$total else as.numeric(ncol(lab$assign))
    isConstant <- (nDet == 0) | (nDet == n & rk$allEqual)
    list(
        pValue = if (lab$exact) {
            lab$weight * counts$atLeast / used
        } else {
            (counts$atLeast + 1) / (used + 1)
        },
        minPValue = if (lab$exact) {
            lab$weight * counts$atMax / used
        } else {
            ifelse(isConstant, 1, 1 / (used + 1))
        },
        statistic = obs, detectedNoValue = as.integer(nDet - rk$nVal),
        exact = lab$exact, nAssignments = lab$total, nUsed = used,
        designMinP = if (lab$exact) lab$weight / used else 1 / (used + 1)
    )
}

## For every feature: on how many assignments (columns of `assign`) the
## statistic is at least the observed one (`atLeast`), and at least the
## largest it takes on any assignment (`atMax`). Features are taken in
## chunks, so that a matrix of features by assignments stays near two
## million cells; per-feature terms recycle down its columns.
.twoPartCounts <- function(assign, parts, rk, nDet, obs, nA, nB) {
    nCol <- ncol(assign)
    chunk <- max(1L, floor(2e6 / nCol))
    atLeast <- numeric(length(obs))
    atMax <- numeric(length(obs))
    for (s in seq.int(1L, length(obs), by = chunk)) {
        j <- seq.int(s, min(length(obs), s + chunk - 1L))
        kA <- parts$det[j, , drop = FALSE] %*% assign
        mA <- if (identical(parts$det[j, ], parts$valued[j, ])) {
            kA
        } else {
            parts$valued[j, , drop = FALSE] %*% assign
        }
        wA <- parts$ranks[j, , drop = FALSE] %*% assign
        stat <- .twoPartStatistic(
            kA, mA, wA, nDet[j], rk$nVal[j], rk$tieSum[j], nA, nB
        )
        atLeast[j] <- MatrixGenerics::rowSums2(stat >= obs[j] * (1 - 1e-9))
        top <- MatrixGenerics::rowMaxs(stat)
        atMax[j] <- MatrixGenerics::rowSums2(stat >= top * (1 - 1e-9))
    }
    list(atLeast = atLeast, atMax = atMax)
}

## Design-level permutation metadata for `twoPart` based on full group sizes.
.twoPartDesignSummary <- function(
    nA, nB, nPermutations, maxExact = .twoPartMaxExact
) {
    total <- choose(nA + nB, nA)
    exact <- total <= maxExact
    weight <- if (exact && nA == nB) 2 else 1
    used <- if (exact) total else as.numeric(nPermutations)
    list(
        minP = if (exact) weight / used else 1 / (used + 1),
        exact = exact,
        nAssignments = total,
        nUsed = used
    )
}

.emptyPatternSummary <- function() {
    data.frame(
        nNumerator = integer(),
        nDenominator = integer(),
        nFeatures = integer(),
        procedure = character(),
        nAssignments = numeric(),
        minPValue = numeric(),
        stringsAsFactors = FALSE
    )
}

## Aggregates per-pattern records by effective group sizes (nNumerator,
## nDenominator) in a deterministic order invariant to feature order.
.aggregatePatternRows <- function(rows) {
    if (length(rows) == 0L) {
        return(.emptyPatternSummary())
    }
    df <- do.call(rbind, rows)
    key <- paste(df$nNumerator, df$nDenominator, sep = ":")
    uKeys <- unique(key)
    out <- df[match(uKeys, key), , drop = FALSE]
    out$nFeatures <- as.integer(vapply(uKeys, function(k) {
        sum(df$nFeatures[key == k])
    }, integer(1)))
    ord <- order(out$procedure, out$nNumerator, out$nDenominator)
    out <- out[ord, , drop = FALSE]
    rownames(out) <- NULL
    out
}

.resolveTwoPartAssignCount <- function(exactFlag, exRange, rnRows) {
    if (isTRUE(exactFlag) && exRange[1L] == exRange[2L]) {
        return(exRange[1L])
    }
    if (isFALSE(exactFlag) && nrow(rnRows) == 1L) {
        return(choose(
            rnRows$nNumerator[1L] + rnRows$nDenominator[1L],
            rnRows$nNumerator[1L]
        ))
    }
    NA_real_
}

.twoPartExactFlag <- function(nExact, nRandom) {
    if (nExact > 0L && nRandom == 0L) {
        return(TRUE)
    }
    if (nExact == 0L && nRandom > 0L) {
        return(FALSE)
    }
    NA
}

## Summarizes effective permutation procedures across all tested patterns,
## falling back to the full design only when no feature was testable.
.summarizeTwoPartPatterns <- function(
    patSummary, designNNum, designNDen, nPermutations,
    maxExact = .twoPartMaxExact
) {
    if (nrow(patSummary) == 0L) {
        full <- .twoPartDesignSummary(
            designNNum, designNDen, nPermutations, maxExact
        )
        return(list(
            minP = full$minP, exact = full$exact,
            nAssignments = full$nAssignments, nUsed = full$nUsed,
            nExactFeatures = 0L, nRandomFeatures = 0L,
            exactMinPValue = NA_real_,
            mcResolution = if (!isTRUE(full$exact)) {
                1 / (full$nUsed + 1)
            } else {
                NA_real_
            },
            nExactAssignmentsRange = c(NA_real_, NA_real_),
            patternSummary = patSummary
        ))
    }
    exRows <- patSummary[patSummary$procedure == "exact", , drop = FALSE]
    rnRows <- patSummary[patSummary$procedure == "random", , drop = FALSE]
    nExact <- as.integer(sum(exRows$nFeatures))
    nRandom <- as.integer(sum(rnRows$nFeatures))
    exactFlag <- .twoPartExactFlag(nExact, nRandom)
    exRange <- if (nExact > 0L) range(exRows$nAssignments) else rep(NA_real_, 2)
    nAssign <- .resolveTwoPartAssignCount(exactFlag, exRange, rnRows)
    list(
        minP = min(patSummary$minPValue),
        exact = exactFlag,
        nAssignments = nAssign,
        nUsed = if (isTRUE(exactFlag)) nAssign else as.numeric(nPermutations),
        nExactFeatures = nExact,
        nRandomFeatures = nRandom,
        exactMinPValue = if (nExact > 0L) min(exRows$minPValue) else NA_real_,
        mcResolution = if (nRandom > 0L) {
            1 / (as.numeric(nPermutations) + 1)
        } else {
            NA_real_
        },
        nExactAssignmentsRange = exRange,
        patternSummary = patSummary
    )
}

## Two-part permutation test when `excludeMissing = TRUE`: groups features by
## their missingness pattern so both z1 and z2 operate strictly on non-missing
## cells; features with an empty effective group receive `NA`.
.twoPartByMissingPattern <- function(
    det, vals, isMissing, inNum, nPermutations, seed,
    maxExact = .twoPartMaxExact
) {
    nFeat <- nrow(det)
    out <- list(
        pValue = rep(NA_real_, nFeat),
        minPValue = rep(NA_real_, nFeat),
        statistic = rep(NA_real_, nFeat),
        detectedNoValue = rep(NA_integer_, nFeat),
        pProcedure = rep(NA_character_, nFeat),
        nAssignments = rep(NA_real_, nFeat)
    )
    patKeys <- apply(isMissing, 1L, function(r) {
        paste(which(r), collapse = ",")
    })
    patRows <- list()
    for (pk in unique(patKeys)) {
        rows <- which(patKeys == pk)
        keep <- which(!isMissing[rows[1L], ])
        inSub <- inNum[keep]
        nA <- sum(inSub)
        nB <- length(inSub) - nA
        if (nA < 1L || nB < 1L) {
            next
        }
        tp <- .withDetectionStream(seed, .twoPartPermutation(
            det[rows, keep, drop = FALSE],
            vals[rows, keep, drop = FALSE],
            inSub, nPermutations, maxExact
        ))
        proc <- if (isTRUE(tp$exact)) "exact" else "random"
        out$pValue[rows] <- tp$pValue
        out$minPValue[rows] <- tp$minPValue
        out$statistic[rows] <- tp$statistic
        out$detectedNoValue[rows] <- tp$detectedNoValue
        out$pProcedure[rows] <- proc
        out$nAssignments[rows] <- tp$nUsed
        patRows[[length(patRows) + 1L]] <- data.frame(
            nNumerator = as.integer(nA), nDenominator = as.integer(nB),
            nFeatures = length(rows), procedure = proc,
            nAssignments = tp$nUsed, minPValue = tp$designMinP,
            stringsAsFactors = FALSE
        )
    }
    patSummary <- .aggregatePatternRows(patRows)
    out$design <- .summarizeTwoPartPatterns(
        patSummary, sum(inNum), sum(!inNum), nPermutations, maxExact
    )
    out
}

## The kind of random number generator of the random assignments, the same
## whatever the caller's settings, and recorded with the seed: R's default
## kinds (generator, normal, sample).
.detectionRngKind <- c("Mersenne-Twister", "Inversion", "Rejection")

## Evaluates `expr` in the random stream of the two-part test: seeded with
## `seed`, of the kinds .detectionRngKind. On exit, also when `expr` stops,
## the caller's kinds and random state (or absence of one) are restored
## (without R's warning on the sampler "Rounding", if the caller uses it).
.withDetectionStream <- function(seed, expr) {
    oldKind <- as.list(RNGkind())
    withr::local_preserve_seed()
    withr::defer(
        if (!identical(as.list(RNGkind()), oldKind)) {
            suppressWarnings(do.call(RNGkind, oldKind))
        }
    )
    withr::with_seed(
        as.integer(seed),
        expr,
        .rng_kind = .detectionRngKind[1L],
        .rng_normal_kind = .detectionRngKind[2L],
        .rng_sample_kind = .detectionRngKind[3L]
    )
}

## ---- Which samples, which features, which cells ---------------------------

## The one boundary of the detection result, for the features that count
## (smallest possible p-value) and those that are called (adjusted
## p-value): at most `alpha`, up to the relative tolerance of
## `stats::fisher.test()`.
.atMostAlpha <- function(p, alpha) {
    !is.na(p) & p <= alpha * .detectionRelErr
}

## Paired and blocked designs are refused: both tests assume independent
## samples.
.refuseDetectionBlock <- function(block) {
    if (is.null(block)) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            "Paired and blocked designs are not supported by
            {.fn testDetection}.",
            "x" = "Fisher's exact test and the two-part test assume that
                every sample is independent; samples of one subject or
                block are not.",
            "i" = "Leave out {.arg block} to compare independent groups.
                To compare measured values within subjects, use
                {.code testContrast(x, contrast = ..., block = ...)}."
        ),
        class = "mastro_error_requirement"
    )
}

## `batch` names a column of `colData(x)` other than the groups, and asks for
## Fisher's test on all compared samples.
.checkDetectionBatch <- function(x, args) {
    batch <- args$batch
    if (is.null(batch)) {
        return(invisible(NULL))
    }
    cols <- setdiff(
        colnames(SummarizedExperiment::colData(x)), args$group
    )
    if (!.isSingleString(batch) || !batch %in% cols) {
        .mastroAbort(c(
            paste(
                "{.arg batch} must name the column of {.code colData(x)} that",
                "holds the batches."
            ),
            "i" = "Available columns: {.val {cols}}."
        ))
    }
    if (!identical(args$method, "fisher") || args$excludeMissing) {
        .mastroAbort(c(
            paste(
                "{.arg batch} is available for {.code method = \"fisher\"}",
                "with {.code excludeMissing = FALSE}."
            ),
            "i" = "Leave out {.arg batch}, or change the other argument."
        ))
    }
    invisible(NULL)
}

## The batch of every compared sample as a factor, or NULL when `batch` is
## NULL or when the compared samples come from one batch: the test is then
## Fisher's.
.detectionBatches <- function(x, args, sInfo, pair) {
    if (is.null(args$batch)) {
        return(NULL)
    }
    inPair <- sInfo$grp %in% c(pair$num, pair$den)
    ids <- sInfo$sampleIds[inPair]
    batch <- SummarizedExperiment::colData(x)[ids, args$batch]
    if (anyNA(batch)) {
        .mastroAbort(c(
            paste(
                "{sum(is.na(batch))} compared sample(s) have no batch:",
                "{.val {ids[is.na(batch)]}}."
            ),
            "i" = paste(
                "Fill in the column {.val {args$batch}} of",
                "{.code colData(x)}, or leave out {.arg batch}."
            )
        ))
    }
    batch <- factor(batch)
    if (nlevels(batch) < 2L) {
        return(NULL)
    }
    nGroups <- rowSums(table(batch, sInfo$grp[inPair]) > 0L)
    if (max(nGroups) < 2L) {
        .mastroAbort(c(
            paste(
                "Every batch holds samples of one group only, so the groups",
                "cannot be compared within the batches."
            ),
            "i" = paste(
                "A difference between these groups can be a difference",
                "between batches."
            )
        ), class = "mastro_error_requirement")
    }
    batch
}

.checkExcludeMissing <- function(excludeMissing) {
    ok <- is.logical(excludeMissing) && length(excludeMissing) == 1L &&
        !is.na(excludeMissing)
    if (!ok) {
        .mastroAbort(
            "{.arg excludeMissing} must be {.code TRUE} or {.code FALSE}.",
            class = "mastro_error_input"
        )
    }
    excludeMissing
}

## `nPermutations` and `seed`: whole numbers; the seed is never NULL, so
## that random assignments never come from the caller's stream.
.checkDetectionDraws <- function(nPermutations, seed) {
    whole <- function(v) {
        is.numeric(v) && length(v) == 1L && is.finite(v) && v == round(v)
    }
    if (!(whole(nPermutations) && nPermutations >= 1)) {
        .mastroAbort(
            "{.arg nPermutations} must be one whole number of at least 1."
        )
    }
    if (!whole(seed)) {
        .mastroAbort(c(
            "{.arg seed} must be one whole number.",
            "i" = "Random assignments of the group labels are drawn from a
                stream of their own, never from the session's."
        ))
    }
    invisible(NULL)
}

## The samples testDetection() compares, chosen as testContrast() chooses
## them: the active samples of the `samples` selection, whose labels in the
## grouping column are checked (none missing, at least two groups); of
## those, the samples of the two groups of the contrast. No least number of
## samples is asked for: the test runs at every group size.
.detectionSamples <- function(x, group, samples) {
    cd <- SummarizedExperiment::colData(x)
    badGrp <- !is.character(group) || length(group) != 1L ||
        !group %in% colnames(cd)
    if (badGrp) {
        .mastroAbort(c(
            "Grouping column {.val {group}} not found in {.code colData(x)}.",
            "i" = "Available columns: {.val {colnames(cd)}}."
        ))
    }
    mask <- .selectSampleMask(x, samples = samples)
    sIds <- colnames(x)[mask]
    gInfo <- .checkGroupVector(cd[[group]][mask], sIds, group)
    list(
        mask = mask, sampleIds = sIds, grp = gInfo$grp,
        grpLevels = gInfo$grpLevels
    )
}

## One contrast per call, parsed as testContrast() parses it; the default
## name is testContrast()'s with "_detection" added, so that a detection
## result never takes the default name of a contrast.
.parseDetectionContrast <- function(contrast, name, grpLevels, group) {
    if (missing(contrast) || is.null(contrast)) {
        .parseContrastsArg(NULL, name, grpLevels, group)
    }
    if (!is.character(contrast)) {
        .mastroAbort(c(
            "{.fn testDetection} tests one contrast per call.",
            "i" = "Pass {.code contrast = c(numerator, denominator)}."
        ))
    }
    if (!is.null(name) && !(.isSingleString(name) && nzchar(name))) {
        .mastroAbort("{.arg name} must be one non-empty string or NULL.")
    }
    pair <- .parseOneContrastPair(contrast, NULL, grpLevels, group)
    pair$outName <- if (is.null(name)) {
        paste0(pair$num, "_vs_", pair$den, "_detection")
    } else {
        name
    }
    pair
}

## A default name already taken by another verb's result is not taken over:
## only the user, naming it, may overwrite a result of another verb.
.guardDetectionName <- function(x, outName, named) {
    rd <- SummarizedExperiment::rowData(x)
    mr <- rd$mastroResults
    held <- !named && methods::is(mr, "DataFrame") && outName %in% colnames(mr)
    verb <- if (held) S4Vectors::metadata(mr[[outName]])$verb else NULL
    if (held && !identical(verb, "testDetection")) {
        .mastroAbort(c(
            "Result {.val {outName}} already holds a result of
            {.fn {verb}}.",
            "i" = "Pass {.arg name} to store the detection result beside
                it, or to replace it."
        ))
    }
    invisible(NULL)
}

## The reason texts of the feature rules of filterFeatures() that are
## detection rules ("detected in too few samples"; .featureQCRules()): the
## rule's label, the detection rate and the limit, as in "studyDetection
## 0.50 < 0.80". Several reasons in one text are joined by "; ".
.detectionReasonPattern <- paste0(
    "^(qcDetection|studyDetection|maxGroupDetection) ",
    "[0-9.]+ < [0-9.]+$"
)

## The features the user set aside by name and never took back, read from the
## log in order: naming a feature in `exclude` of filterFeatures() marks it;
## `combineIonModes()` carries each mode's active named exclusions forward
## (mapped across `pos_`/`neg_` prefixes) in
## `diagnostics$inheritedNamedExclusions`; `keep` of the same or a later call,
## or a later includeFeatures() that re-included it, clears the mark. (The
## recorded reason keeps only a feature's first reason, so a feature set aside
## by a rule and later named in `exclude` does not show it there.)
.setAsideByName <- function(x) {
    marked <- character()
    for (e in S4Vectors::metadata(x)$mastroRecord$provenance) {
        if (identical(e$verb, "combineIonModes")) {
            marked <- union(
                marked, as.character(e$diagnostics$inheritedNamedExclusions)
            )
        } else if (identical(e$verb, "filterFeatures")) {
            marked <- union(marked, as.character(e$parameters$exclude))
            marked <- setdiff(marked, names(e$parameters$keep))
        } else if (identical(e$verb, "includeFeatures")) {
            ## Re-included: those it named, or with none named, every
            ## feature set aside at the time (`restored`).
            marked <- setdiff(marked, c(
                as.character(e$parameters$features),
                as.character(e$diagnostics$restored)
            ))
        }
    }
    marked
}

## Which features are tested: every active feature, and every feature set
## aside only by a detection rule of filterFeatures(): each part of its
## recorded reason is a detection rule, and the log does not show that the
## user set it aside by name and never took that back (.setAsideByName()).
.detectionFeatures <- function(x) {
    active <- .activeFeatures(x)
    rd <- SummarizedExperiment::rowData(x)
    reason <- if ("excludedReason" %in% colnames(rd)) {
        as.character(rd$excludedReason)
    } else {
        rep("", nrow(x))
    }
    parts <- strsplit(ifelse(is.na(reason), "", reason), "; ", fixed = TRUE)
    byDetection <- vapply(parts, function(p) {
        length(p) > 0L && all(grepl(.detectionReasonPattern, p))
    }, logical(1))
    rescued <- !active & byDetection & !rownames(x) %in% .setAsideByName(x)
    list(tested = active | rescued, excluded = !active, rescued = rescued)
}

## The layer of values as imported, which the record of what each value
## was describes: the earliest kept imported root layer (`step == "import"`,
## `parent = NA`), falling back to `"raw"` or the first value layer when no
## imported root is registered (as `.valueStatusOf()` reads the record).
.detectionLayer <- function(x) {
    names <- .dataAssayNames(x)
    full <- .fullLayerTable(x)
    kept <- full[!full$dropped, , drop = FALSE]
    imp <- kept[
        is.na(kept$parent) &
            as.character(kept$step) == "import" &
            kept$name %in% names,
        ,
        drop = FALSE
    ]
    if (nrow(imp) > 0L) {
        imp <- imp[order(imp$sequence), , drop = FALSE]
        return(as.character(imp$name[1L]))
    }
    if ("raw" %in% names) "raw" else names[1L]
}

## The steps a layer can be declared with (`steps` of the readers,
## `asMastro()`, `declareLayer()`) after which detection is read from it:
## normalized, transformed (a log scale is read as such, .detectedCells())
## and drift- or batch-corrected values keep their gaps and their sign.
## Nothing is guessed about any other step.
.detectionReadSteps <- c(
    "normalized", "transformed", "driftCorrected", "batchCorrected"
)

## Why a declared step that is not read is refused: the two steps for which
## qcMetrics() also refuses a layer (.resolveQCLayer()), after which a value
## that was not detected no longer shows as one, and any other step, about
## which the function knows nothing (`atnv`, a name stored as given).
.detectionHidingSteps <- c(
    imputed = paste(
        "Its gaps were filled with numbers: a value that was not detected",
        "would count as detected."
    ),
    scaled = paste(
        "Scaled or centered values lie above and below zero whatever was",
        "measured: a value below its feature's mean would count as not",
        "detected."
    )
)
.detectionUnknownStep <- paste(
    "{.fn testDetection} does not read this step: it cannot tell whether a",
    "value that was not detected is still visible after that step."
)

## Detection is read only from a layer whose every declared step is one of
## `.detectionReadSteps`; any other declared step refuses.
.refuseHiddenDetection <- function(x, layer) {
    tbl <- .fullLayerTable(x)
    steps <- .splitSteps(tbl$steps[match(layer, tbl$name)])
    bad <- setdiff(steps, .detectionReadSteps)
    if (length(bad) == 0L) {
        return(invisible(layer))
    }
    why <- unique(ifelse(
        bad %in% names(.detectionHidingSteps),
        .detectionHidingSteps[bad], .detectionUnknownStep
    ))
    .mastroAbort(
        c(
            "Layer {.val {layer}} is declared {.val {bad}}: which values
            were detected cannot be read from it.",
            stats::setNames(why, rep("x", length(why))),
            "i" = "Use the values as they were before that step, with those
                that were not detected left empty or recorded as not
                detected (for example with {.arg tokens} when reading a
                file with {.fn readTable}), and test that object."
        ),
        class = "mastro_error_order"
    )
}

## A layer on a linear scale that holds numbers below zero: they count as not
## detected, which is right for a raw table and gives false calls for a table
## centered or scaled before it was imported and not declared so. Warned once
## per call, with the counts among the cells of the test; zeros and log-scale
## layers do not warn.
.warnBelowZero <- function(values, layer, logScale) {
    below <- !is.na(values) & values < 0
    if (isTRUE(logScale) || !any(below)) {
        return(invisible(NULL))
    }
    counts <- c(sum(below), sum(MatrixGenerics::rowAnys(below)))
    head <- sprintf(
        "%d value%s below zero in %d feature%s of layer \"%s\", which is
        on a linear scale.",
        counts[1L], if (counts[1L] == 1L) "" else "s", counts[2L],
        if (counts[2L] == 1L) "" else "s", layer
    )
    .mastroWarn(
        c(
            ## The layer's name is text, not cli markup.
            gsub("}", "}}", gsub("{", "{{", head, fixed = TRUE), fixed = TRUE),
            "!" = "On a linear scale a number below zero counts as not
                detected. A table centered or scaled before it was
                imported, and not declared so, gives false calls: a
                value below its feature's mean counts as not detected.",
            "i" = "If the table was centered or scaled, declare it
                ({.code steps = \"scaled\"}), which {.fn testDetection}
                refuses, or use the table as it was before that step."
        ),
        class = "mastro_warning_assumption"
    )
}

## Which cells are detected: the package's shared rule, .isDetected(), on the
## values of that layer and on the record. On a layer recorded on a log scale
## (log, logRatio), where a negative number is a measured value, any finite
## number counts as one.
.detectedCells <- function(values, status, states, logScale) {
    if (logScale) {
        values <- ifelse(is.finite(values), 1, NA_real_)
    }
    .isDetected(values, status, states)
}

## The cells of the test: the detected cells of the tested features and the
## compared samples, the numerator samples, the record of those cells and,
## for the two-part test, the values of `from` read only at detected cells
## that hold a measured number (a value below or above a limit, or filled
## in later, is not read).
.detectionCells <- function(
    x, sInfo, pair, feat, states, method, from, excludeMissing = FALSE
) {
    compared <- sInfo$mask
    compared[sInfo$mask] <- sInfo$grp %in% c(pair$num, pair$den)
    layer <- .detectionLayer(x)
    tbl <- .fullLayerTable(x)
    logScale <- tbl$scale[match(layer, tbl$name)] %in% .logLikeScales
    raw <- as.matrix(SummarizedExperiment::assay(x, layer))
    raw <- raw[feat$tested, compared, drop = FALSE]
    .warnBelowZero(raw, layer, logScale)
    status <- as.matrix(.valueStatusOf(x))[feat$tested, compared, drop = FALSE]
    isMissing <- !is.na(status) & status == "missing"
    dim(isMissing) <- dim(status)
    det <- .detectedCells(raw, status, states, logScale)
    if (isTRUE(excludeMissing)) {
        det[isMissing] <- FALSE
    }
    inPair <- sInfo$grp %in% c(pair$num, pair$den)
    out <- list(
        det = det, status = status, isMissing = isMissing,
        layer = layer, valueLayer = NULL, imputationInfo = NULL,
        logScale = logScale, inNum = sInfo$grp[inPair] == pair$num,
        compared = compared
    )
    if (identical(method, "twoPart")) {
        res <- .resolveInferenceLayer(x, from, "testDetection")
        vals <- as.matrix(SummarizedExperiment::assay(x, res$layer))
        vals <- vals[feat$tested, compared, drop = FALSE]
        ## A feature set aside before the layer was made holds no values
        ## there (placeholders): counted apart from the limit cells.
        notInLayer <- as.integer(
            MatrixGenerics::rowSums2(det & !is.na(raw) & !is.finite(vals))
        )
        out$notInLayer <- notInLayer
        out$nNotInLayer <- as.integer(sum(notInLayer))
        vals[!(det & !is.na(raw) & is.finite(vals))] <- NA_real_
        out$vals <- vals
        out$valueLayer <- res$layer
        out$imputationInfo <- res$imputationInfo
    }
    out
}

## When a compared cell is recorded below a limit and the compared samples
## come from more than one batch, return the group-by-batch table because
## detection limits can differ from plate to plate. NULL otherwise.
.detectionBatchTable <- function(x, cells, pair) {
    cd <- SummarizedExperiment::colData(x)
    below <- any(cells$status %in% c("belowLOD", "belowLOQ"))
    if (!below || !"batch" %in% colnames(cd)) {
        return(NULL)
    }
    batch <- as.character(cd$batch[cells$compared])
    if (length(unique(batch[!is.na(batch)])) < 2L) {
        return(NULL)
    }
    group <- ifelse(cells$inNum, pair$num, pair$den)
    table(
        group = factor(group, levels = c(pair$num, pair$den)), batch = batch
    )
}

## ---- The test, the stored table, the message and the log ------------------

.runTwoPartBranch <- function(
    det, cells, isMissing, inNum, args, designNNum, designNDen, excl
) {
    if (excl) {
        return(.twoPartByMissingPattern(
            det, cells$vals, isMissing, inNum, args$nPermutations, args$seed
        ))
    }
    tp <- .withDetectionStream(args$seed, .twoPartPermutation(
        det, cells$vals, inNum, args$nPermutations
    ))
    proc <- if (isTRUE(tp$exact)) "exact" else "random"
    tp$pProcedure <- rep(proc, nrow(det))
    tp$nAssignments <- rep(tp$nUsed, nrow(det))
    patSummary <- data.frame(
        nNumerator = as.integer(designNNum),
        nDenominator = as.integer(designNDen),
        nFeatures = as.integer(nrow(det)),
        procedure = proc,
        nAssignments = tp$nUsed,
        minPValue = tp$designMinP,
        stringsAsFactors = FALSE
    )
    tp$design <- .summarizeTwoPartPatterns(
        patSummary, designNNum, designNDen, args$nPermutations
    )
    tp
}

## Runs the chosen test on the cells (.detectionCells()) and adjusts the
## p-values of the features that count: for Fisher's test those whose
## smallest possible p-value is at most `alpha` (.countsInAdjustment()); for
## the two-part test every feature detected in at least one compared sample
## (its smallest possible p-value depends on the observed values as well).
.runDetectionTest <- function(cells, args) {
    det <- cells$det
    isMissing <- if (is.null(cells$isMissing)) {
        matrix(FALSE, nrow = nrow(det), ncol = ncol(det))
    } else {
        cells$isMissing
    }
    inNum <- cells$inNum
    excl <- isTRUE(args$excludeMissing)
    countMat <- function(m, cols) {
        as.integer(MatrixGenerics::rowSums2(m[, cols, drop = FALSE]))
    }
    nMissA <- countMat(isMissing, inNum)
    nMissB <- countMat(isMissing, !inNum)
    designNNum <- sum(inNum)
    designNDen <- sum(!inNum)
    nNum <- if (excl) designNNum - nMissA else designNNum
    nDen <- if (excl) designNDen - nMissB else designNDen
    out <- list(
        kNum = countMat(det, inNum), kDen = countMat(det, !inNum),
        nNum = nNum, nDen = nDen,
        designNNum = designNNum, designNDen = designNDen,
        nMissingA = nMissA, nMissingB = nMissB,
        nMissingTotal = nMissA + nMissB,
        excludeMissing = excl
    )
    nDet <- out$kNum + out$kDen
    testable <- if (excl) (nNum > 0L & nDen > 0L) else rep(TRUE, length(nDet))
    if (identical(args$method, "fisher")) {
        fit <- if (is.null(cells$batch)) {
            list(
                pValue = .detectionFisherP(out$kNum, nDet, nNum, nDen),
                minPValue = .fisherMinP(nDet, nNum, nDen),
                designMinP = .fisherDesignMinP(designNNum, designNDen)
            )
        } else {
            .runFisherWithinBatches(det, inNum, cells$batch)
        }
        out$pValue <- fit$pValue
        out$minPValue <- fit$minPValue
        out$rateDiff <- fit$rateDiff
        out$counted <- .countsInAdjustment(out$minPValue, args$alpha)
        out$design <- list(
            minP = fit$designMinP, exact = TRUE,
            nAssignments = NA_real_, nUsed = NA_real_
        )
    } else {
        tp <- .runTwoPartBranch(
            det, cells, isMissing, inNum, args, designNNum, designNDen, excl
        )
        tpCols <- c(
            "pValue", "minPValue", "statistic", "detectedNoValue",
            "pProcedure", "nAssignments"
        )
        out[tpCols] <- tp[tpCols]
        out$nDetectedNoValue <- as.integer(
            sum(out$detectedNoValue[testable], na.rm = TRUE)
        )
        out$nNotInLayer <- if (!is.null(cells$notInLayer)) {
            as.integer(sum(cells$notInLayer[testable]))
        } else {
            cells$nNotInLayer
        }
        out$counted <- testable & (nDet > 0L)
        out$design <- tp$design
    }
    out$nEmptyGroup <- as.integer(sum(!testable))
    out$adjPValue <- rep(NA_real_, length(nDet))
    out$adjPValue[out$counted] <- stats::p.adjust(
        out$pValue[out$counted], method = args$adjustMethod
    )
    out$called <- .atMostAlpha(out$adjPValue, args$alpha)
    out
}

## The stored table: one row per feature of `x`, in its order. Features
## not tested (set aside for another reason) hold NA, and FALSE in
## `counted`; the group sizes hold for every row when `excludeMissing = FALSE`
## (and per tested feature when `excludeMissing = TRUE`).
.detectionTable <- function(x, pair, feat, res) {
    idx <- which(feat$tested)
    fill <- function(v, empty) {
        out <- rep(empty, nrow(x))
        out[idx] <- v
        out
    }
    nA <- rep_len(res$nNum, length(res$kNum))
    nB <- rep_len(res$nDen, length(res$kDen))
    valid <- nA > 0L & nB > 0L
    diff <- rep(NA_real_, length(res$kNum))
    diff[valid] <- res$kNum[valid] / nA[valid] - res$kDen[valid] / nB[valid]
    if (!is.null(res$rateDiff)) {
        diff <- res$rateDiff
    }
    more <- ifelse(
        !is.na(diff) & diff > 0, pair$num,
        ifelse(!is.na(diff) & diff < 0, pair$den, NA_character_)
    )
    nNumCol <- if (isTRUE(res$excludeMissing)) {
        fill(res$nNum, NA_integer_)
    } else {
        res$nNum
    }
    nDenCol <- if (isTRUE(res$excludeMissing)) {
        fill(res$nDen, NA_integer_)
    } else {
        res$nDen
    }
    df <- data.frame(
        numerator = pair$num, denominator = pair$den,
        detectedNumerator = fill(res$kNum, NA_integer_),
        nNumerator = nNumCol,
        detectedDenominator = fill(res$kDen, NA_integer_),
        nDenominator = nDenCol,
        nMissingA = fill(res$nMissingA, NA_integer_),
        nMissingB = fill(res$nMissingB, NA_integer_),
        nMissingTotal = fill(res$nMissingTotal, NA_integer_),
        detectionRateDiff = fill(diff, NA_real_),
        moreOftenIn = fill(as.character(more), NA_character_),
        row.names = rownames(x), stringsAsFactors = FALSE
    )
    if (!is.null(res$statistic)) {
        df$statistic <- fill(res$statistic, NA_real_)
    }
    df$pValue <- fill(res$pValue, NA_real_)
    df$adjPValue <- fill(res$adjPValue, NA_real_)
    df$minPValue <- fill(res$minPValue, NA_real_)
    df$counted <- fill(res$counted, FALSE)
    df$called <- fill(res$called, FALSE)
    df$tested <- feat$tested
    df$excluded <- feat$excluded
    if (!is.null(res$detectedNoValue)) {
        df$detectedNoValue <- fill(res$detectedNoValue, NA_integer_)
    }
    if (!is.null(res$pProcedure)) {
        df$pProcedure <- fill(res$pProcedure, NA_character_)
        df$nAssignments <- fill(res$nAssignments, NA_real_)
    }
    df
}

.twoPartMetaFields <- function(res, args) {
    if (!identical(args$method, "twoPart")) {
        return(list(
            nExactFeatures = NULL, nRandomFeatures = NULL,
            exactMinPValue = NULL, mcResolution = NULL,
            nExactAssignmentsRange = NULL, patternSummary = NULL
        ))
    }
    d <- res$design
    list(
        nExactFeatures = d$nExactFeatures,
        nRandomFeatures = d$nRandomFeatures,
        exactMinPValue = d$exactMinPValue,
        mcResolution = d$mcResolution,
        nExactAssignmentsRange = d$nExactAssignmentsRange,
        patternSummary = d$patternSummary
    )
}

## The compared samples in batches that hold one of the two groups only.
.samplesInOneGroupBatches <- function(cells) {
    if (is.null(cells$batch)) {
        return(NULL)
    }
    n <- table(cells$batch, cells$inNum)
    as.integer(sum(n[rowSums(n > 0L) < 2L, ]))
}

## The metadata kept with the table and the summary the message and the
## log use.
.detectionMeta <- function(pair, feat, cells, res, args, lock, batchTable) {
    c(list(
        verb = "testDetection", method = args$method, group = args$group,
        contrast = c(pair$num, pair$den), numerator = pair$num,
        denominator = pair$den, samples = args$samples,
        layer = cells$layer, valueLayer = cells$valueLayer,
        logScale = cells$logScale, detectedStates = args$states,
        excludeMissing = isTRUE(args$excludeMissing),
        batch = if (!is.null(cells$batch)) args$batch,
        nBatches = if (!is.null(cells$batch)) nlevels(cells$batch),
        nOneGroupBatchSamples = .samplesInOneGroupBatches(cells),
        alpha = args$alpha,
        adjustMethod = args$adjustMethod,
        nTested = sum(feat$tested), nRescued = sum(feat$rescued),
        nCounted = sum(res$counted),
        nNotCounted = sum(feat$tested) - sum(res$counted),
        nCalled = sum(res$called),
        nEmptyGroup = res$nEmptyGroup,
        nNumerator = res$designNNum, nDenominator = res$designNDen,
        minPValueDesign = res$design$minP, exact = res$design$exact,
        nAssignments = res$design$nAssignments,
        nPermutations = if (!isTRUE(res$design$exact)) {
            as.integer(res$design$nUsed)
        },
        seed = if (identical(args$method, "twoPart")) {
            as.integer(args$seed)
        },
        rngKind = if (identical(args$method, "twoPart")) .detectionRngKind,
        nDetectedNoValue = if (!is.null(res$nDetectedNoValue)) {
            res$nDetectedNoValue
        } else if (!is.null(res$detectedNoValue)) {
            as.integer(sum(res$detectedNoValue, na.rm = TRUE))
        },
        nNotInLayer = if (!is.null(res$nNotInLayer)) {
            res$nNotInLayer
        } else {
            cells$nNotInLayer
        },
        complete = all(cells$det), batchTable = batchTable, lock = lock
    ), .twoPartMetaFields(res, args))
}

## A p-value as the message and the methods text print it: two significant
## digits (0.029 for 4 against 4).
.formatSmallP <- function(p) {
    p <- signif(p, 2L)
    format(
        p, scientific = isTRUE(p > 0 & p < 1e-4), trim = TRUE,
        drop0trailing = TRUE
    )
}

## The lines of the message about the batches: one per batch, with the
## samples of each group in it.
.batchTableLines <- function(bt) {
    lines <- vapply(colnames(bt), function(b) {
        paste0(
            "batch ", b, ": ",
            paste(rownames(bt), bt[, b], sep = " ", collapse = ", ")
        )
    }, character(1))
    stats::setNames(unname(lines), rep(" ", length(lines)))
}

.hasFiniteRange <- function(rng) {
    if (is.null(rng) || length(rng) != 2L) {
        return(FALSE)
    }
    all(is.finite(rng))
}

## Classifies a two-part test run's effective permutation regime from metadata
## or provenance diagnostics: uniform exact, multi-pattern exact, all-random,
## or mixed exact and random.
.twoPartProcedureMode <- function(d) {
    if (is.na(d$exact)) {
        return("mixed")
    }
    if (!isTRUE(d$exact)) {
        return("random")
    }
    rng <- d$nExactAssignmentsRange
    if (.hasFiniteRange(rng) && rng[1L] < rng[2L]) {
        return("exactMulti")
    }
    "exactUniform"
}

.twoPartExactRangeText <- function(d) {
    rng <- d$nExactAssignmentsRange
    if (.hasFiniteRange(rng)) {
        if (rng[1L] == rng[2L]) {
            return(sprintf(
                "all %s assignments", format(rng[1L], big.mark = ",")
            ))
        }
        return(sprintf(
            "%s to %s assignments across patterns",
            format(rng[1L], big.mark = ","), format(rng[2L], big.mark = ",")
        ))
    }
    sprintf("all %s assignments", format(d$nAssignments, big.mark = ","))
}

.twoPartMcResolution <- function(d) {
    if (!is.null(d$mcResolution) && is.finite(d$mcResolution)) {
        return(d$mcResolution)
    }
    1 / (as.numeric(d$nPermutations) + 1)
}

.twoPartHowConsole <- function(meta) {
    mode <- .twoPartProcedureMode(meta)
    if (identical(mode, "exactUniform")) {
        return(sprintf(
            "all %s assignments of the group labels",
            format(meta$nAssignments, big.mark = ",")
        ))
    }
    if (identical(mode, "exactMulti")) {
        return(sprintf(
            paste(
                "exact enumeration of all group-label assignments per",
                "feature (%s)"
            ),
            .twoPartExactRangeText(meta)
        ))
    }
    if (identical(mode, "random")) {
        return(sprintf(
            paste(
                "%s random assignments of the group labels (seed %d; Monte",
                "Carlo resolution %s)"
            ),
            format(meta$nPermutations, big.mark = ","), meta$seed,
            .formatSmallP(.twoPartMcResolution(meta))
        ))
    }
    sprintf(
        paste(
            "exact enumeration for %d feature(s) (%s, smallest exact p-value",
            "%s) and %s random assignments for %d feature(s) (seed %d; Monte",
            "Carlo resolution %s)"
        ),
        as.integer(meta$nExactFeatures), .twoPartExactRangeText(meta),
        .formatSmallP(meta$exactMinPValue),
        format(meta$nPermutations, big.mark = ","),
        as.integer(meta$nRandomFeatures), meta$seed,
        .formatSmallP(.twoPartMcResolution(meta))
    )
}

## What the two-part test drew, and the detected cells without a value:
## those recorded below or above a limit, and those the value layer leaves
## empty, for example because their features were set aside before.
.twoPartNote <- function(meta) {
    how <- .twoPartHowConsole(meta)
    limits <- as.integer(meta$nDetectedNoValue - meta$nNotInLayer)
    out <- c("i" = sprintf(
        paste(
            "The two-part test used %s; %d detected cell(s) recorded below",
            "or above a limit hold no value and count in the detection part",
            "only."
        ),
        how, limits
    ))
    if (meta$nNotInLayer > 0L) {
        out <- c(out, "!" = sprintf(
            paste(
                "%d detected cell(s) have no value in layer \"%s\" and count",
                "in the detection part only. Features set aside before the",
                "layer was made have no values there until they are processed",
                "again (see `includeFeatures()`)."
            ),
            as.integer(meta$nNotInLayer), meta$valueLayer
        ))
    }
    out
}

.smallestPNote <- function(meta) {
    pTxt <- .formatSmallP(meta$minPValueDesign)
    baseMsg <- sprintf("The smallest p-value this design can give is %s.", pTxt)
    if (!identical(meta$method, "twoPart")) {
        return(baseMsg)
    }
    mode <- .twoPartProcedureMode(meta)
    if (identical(mode, "exactUniform")) {
        return(baseMsg)
    }
    if (identical(mode, "exactMulti")) {
        return(sprintf(
            paste(
                "The smallest attainable p-value across tested missingness",
                "patterns is %s."
            ),
            pTxt
        ))
    }
    if (identical(mode, "random")) {
        return(sprintf(
            paste(
                "The smallest p-value this design can give is %s (Monte Carlo",
                "resolution 1 / (B + 1); constant features have",
                "minPValue = 1)."
            ),
            pTxt
        ))
    }
    sprintf(
        paste(
            "The smallest attainable p-value across tested patterns is %s",
            "(exact patterns down to %s; Monte Carlo resolution %s for random",
            "assignments; constant features have minPValue = 1)."
        ),
        pTxt, .formatSmallP(meta$exactMinPValue),
        .formatSmallP(.twoPartMcResolution(meta))
    )
}

## The message of testDetection().
.informDetectionOutcome <- function(meta, verbose) {
    testName <- if (!identical(meta$method, "fisher")) {
        "the two-part permutation test"
    } else if (is.null(meta$nBatches)) {
        "Fisher's exact test"
    } else {
        sprintf("Fisher's exact test within %d batches", meta$nBatches)
    }
    head <- sprintf(
        paste(
            "Tested how often %d feature(s) are detected in \"%s\" (%d",
            "sample(s)) and \"%s\" (%d) with %s: %d called at %s-adjusted",
            "p <= %s."
        ),
        meta$nTested, meta$numerator, meta$nNumerator, meta$denominator,
        meta$nDenominator, testName, meta$nCalled, meta$adjustMethod,
        format(meta$alpha)
    )
    lines <- c(head, .detectionNotes(meta))
    ## Group names and layer names are text, not cli markup.
    lines[] <- gsub("}", "}}", gsub("{", "{{", lines, fixed = TRUE),
                    fixed = TRUE)
    .mastroInform(lines, verbose = verbose)
}

## Samples from several batches compared without `batch`: a difference in
## detection between the batches counts as a group difference where the
## groups are uneven over the batches.
.informDetectionBatchLeftOut <- function(x, cells, args, verbose) {
    stated <- !is.null(args$batch) || identical(args$group, "batch")
    batch <- .extractCompleteBatch(x, colnames(x)[cells$compared])
    if (!isTRUE(verbose) || stated || is.null(batch)) {
        return(invisible(NULL))
    }
    both <- any(rowSums(table(batch, cells$inNum) > 0L) == 2L)
    advice <- if (!both) {
        c("!" = paste(
            "Batch and group cannot be separated in these samples: the",
            "difference between the groups can be a difference between batches."
        ))
    } else {
        needs <- c(
            if (!identical(args$method, "fisher")) "method = \"fisher\"",
            if (isTRUE(args$excludeMissing)) "excludeMissing = FALSE",
            "batch = \"batch\""
        )
        c("i" = paste(
            "Set", paste0("{.code ", needs, "}", collapse = " and "),
            "to compare the groups within the batches."
        ))
    }
    .mastroInform(
        c(
            "i" = paste(
                "The compared samples come from {length(unique(batch))}",
                "batches, and the test does not separate them. A difference",
                "in detection between the batches counts as a group",
                "difference where the groups are uneven over the batches."
            ),
            advice
        ),
        class = "mastro_message_batch", verbose = verbose
    )
}

## Counted-feature explanation when `excludeMissing = TRUE` left at least
## one tested feature with an empty effective group (`pValue = NA`).
.countedNoteEmptyGroup <- function(meta) {
    nEmpty <- as.integer(meta$nEmptyGroup)
    nOther <- as.integer(meta$nNotCounted - nEmpty)
    if (!identical(meta$method, "fisher")) {
        if (nOther == 0L) {
            return(sprintf(
                paste(
                    "%d feature(s) counted in the adjustment: those with",
                    "non-missing cells in both groups and detected in at",
                    "least one compared sample; %d did not because they had",
                    "no non-missing cells in at least one group",
                    "(`pValue = NA`)."
                ),
                meta$nCounted, nEmpty
            ))
        }
        return(sprintf(
            paste(
                "%d feature(s) counted in the adjustment: those with",
                "non-missing cells in both groups and detected in at least",
                "one compared sample; %d did not (%d had no non-missing",
                "cells in at least one group and received `pValue = NA`,",
                "and %d had no detections)."
            ),
            meta$nCounted, meta$nNotCounted, nEmpty, nOther
        ))
    }
    if (nOther == 0L) {
        return(sprintf(
            paste(
                "%d feature(s) counted in the adjustment; %d did not",
                "because they had no non-missing cells in at least one",
                "group (`pValue = NA`)."
            ),
            meta$nCounted, nEmpty
        ))
    }
    sprintf(
        paste(
            "%d feature(s) counted in the adjustment; %d did not: %d had no",
            "non-missing cells in at least one group (`pValue = NA`), and",
            "%d had a smallest possible p-value above alpha = %s (they keep",
            "their p-value and get no adjusted p-value; they could not be",
            "judged with this number of samples, which is not evidence that",
            "they do not differ)."
        ),
        meta$nCounted, meta$nNotCounted, nEmpty, nOther, format(meta$alpha)
    )
}

## Which features counted in the adjustment, and why the others did not:
## for Fisher's test, those whose smallest possible p-value is above alpha
## could not be judged with this number of samples.
.countedNote <- function(meta) {
    if (isTRUE(meta$excludeMissing) && isTRUE(meta$nEmptyGroup > 0L)) {
        return(.countedNoteEmptyGroup(meta))
    }
    if (!identical(meta$method, "fisher")) {
        return(sprintf(
            paste(
                "%d feature(s) counted in the adjustment: those detected in",
                "at least one compared sample; %d did not."
            ),
            meta$nCounted, meta$nNotCounted
        ))
    }
    if (meta$nNotCounted == 0L) {
        return(sprintf(
            "All %d tested feature(s) counted in the adjustment.",
            meta$nCounted
        ))
    }
    sprintf(
        paste(
            "%d feature(s) counted in the adjustment; %d did not: their",
            "smallest possible p-value, given how many compared samples",
            "detect them%s, is above alpha = %s, so they keep their p-value",
            "and get no adjusted p-value. They could not be judged with this",
            "number of samples, which is not evidence that they do not",
            "differ."
        ),
        meta$nCounted, meta$nNotCounted,
        if (is.null(meta$nBatches)) "" else " in each batch",
        format(meta$alpha)
    )
}

## The notes of the message: which features counted and why, the smallest
## p-value of the design, what the two-part test drew, a complete table,
## and the batches.
.detectionNotes <- function(meta) {
    why <- .countedNote(meta)
    notes <- c(
        "i" = why,
        "i" = .smallestPNote(meta)
    )
    if (meta$nRescued > 0L) {
        notes <- c(notes, "i" = sprintf(
            paste(
                "%d of the tested features were set aside by a detection",
                "rule only, and are tested here."
            ),
            meta$nRescued
        ))
    }
    if (isTRUE(meta$nOneGroupBatchSamples > 0L)) {
        notes <- c(notes, "i" = sprintf(
            paste(
                "%d compared sample(s) are in batches that hold only one of",
                "the two groups and add nothing to the comparison."
            ),
            meta$nOneGroupBatchSamples
        ))
    }
    if (isTRUE(meta$excludeMissing)) {
        notes <- c(notes, "i" = paste(
            "Cells recorded as \"missing\" were excluded per feature",
            "(`excludeMissing = TRUE`)."
        ))
        if (isTRUE(meta$nEmptyGroup > 0L)) {
            notes <- c(notes, "i" = sprintf(
                paste(
                    "%d tested feature(s) had no non-missing cells in at",
                    "least one group and received `pValue = NA`."
                ),
                as.integer(meta$nEmptyGroup)
            ))
        }
    }
    if (identical(meta$method, "twoPart")) {
        notes <- c(notes, .twoPartNote(meta))
    }
    c(notes, .completeNote(meta), .batchNote(meta))
}

.completeNote <- function(meta) {
    if (!isTRUE(meta$complete)) {
        return(character())
    }
    c("!" = if (identical(meta$method, "fisher")) {
        paste(
            "Every compared sample detects every tested feature: there is",
            "nothing to find."
        )
    } else {
        paste(
            "Every compared sample detects every tested feature: only the",
            "values can differ."
        )
    })
}

.batchNote <- function(meta) {
    if (is.null(meta$batchTable)) {
        return(character())
    }
    c(
        "i" = paste(
            "Some compared cells are recorded below a limit, and the samples",
            "come from more than one batch: detection limits can differ from",
            "plate to plate. Samples of each group in each batch:"
        ),
        .batchTableLines(meta$batchTable)
    )
}

## The provenance record: the settings, the lock and the counts the
## methods text reads.
.logDetection <- function(x, meta, args, outName) {
    params <- list(
        group = args$group, contrast = meta$contrast,
        samples = args$samples, detectedStates = args$states,
        excludeMissing = isTRUE(args$excludeMissing), batch = args$batch,
        adjustMethod = args$adjustMethod, alpha = args$alpha
    )
    if (identical(args$method, "twoPart")) {
        params$nPermutations <- as.integer(args$nPermutations)
    }
    keep <- c(
        "layer", "valueLayer", "logScale", "excludeMissing", "batch",
        "nBatches", "nOneGroupBatchSamples", "nTested",
        "nRescued", "nCounted", "nNotCounted", "nCalled", "nEmptyGroup",
        "nNumerator", "nDenominator", "minPValueDesign", "exact",
        "nAssignments", "nPermutations", "nExactFeatures", "nRandomFeatures",
        "exactMinPValue", "mcResolution", "nExactAssignmentsRange",
        "patternSummary", "nDetectedNoValue", "nNotInLayer", "complete",
        "rngKind"
    )
    .logStep(
        x = x, verb = "testDetection", step = "statistics",
        method = args$method,
        from = if (is.null(meta$valueLayer)) meta$layer else meta$valueLayer,
        output = outName, parameters = params,
        seed = if (is.null(meta$seed)) NA_integer_ else meta$seed,
        warnings = meta$lock$warnings,
        diagnostics = c(meta[keep], list(
            pipelineHash = meta$lock$pipelineHash,
            featureHash = meta$lock$featureHash,
            sampleHash = meta$lock$sampleHash
        ))
    )
}

## Nothing can be tested when every feature was set aside for a reason
## other than detection.
.requireTestedFeatures <- function(feat) {
    if (!any(feat$tested)) {
        .mastroAbort(
            c(
                "No feature can be tested.",
                "x" = "Every feature was set aside for a reason other than
                    too few detections.",
                "i" = "Put features back with {.fn includeFeatures}."
            ),
            class = "mastro_error_requirement"
        )
    }
    feat
}

#' Test whether a feature is detected more often in one of two groups
#'
#' Compares how often each feature is detected in the two groups of a
#' declared contrast (`contrast = c(numerator, denominator)`). A metabolite
#' that is present in one group and absent in the other has no measured
#' value in the second group, so a test on measured values
#' (`testContrast()`) cannot see it; this test reads which values were
#' detected. Detection is read from the imported values and `valueStatus()`,
#' never from a layer made by `imputeMissing()` or another processing
#' function. The result is therefore the same before and after
#' `imputeMissing()`. The result is stored beside
#' the other results, in `rowData(x)$mastroResults`, read with `results()`
#' and drawn with `plotDetection()`.
#'
#' @section What counts as detected:
#' A value is detected by the same rule as `qcMetrics()`: a number above zero
#' in the imported layer (`"raw"`, or the first layer when `"raw"` is absent).
#' A gap whose `valueStatus()` label is in `detectedStates` also counts as
#' detected. By default,
#' `detectedStates` counts values recorded below the lower or above the upper
#' limit of quantification. On a raw layer recorded on a log scale (`"log"` or
#' `"logRatio"`), where a negative number is a measured value, every finite
#' number counts as detected.
#'
#' By default (`excludeMissing = FALSE`), cells recorded as `"missing"` in
#' `valueStatus(x)` count as not detected, matching `qcMetrics()`. These are
#' unknown-reason gaps such as blank or `NA` cells imported with
#' `missingAs = "NA"` in untargeted LC-MS peak tables. The result table always
#' reports per-feature `"missing"` counts (`nMissingA`, `nMissingB`, and
#' `nMissingTotal`). Curated or targeted tables can therefore distinguish
#' `"notDetected"` from unknown `"missing"` cells. Setting
#' `excludeMissing = TRUE` drops `"missing"` cells per feature from both
#' Fisher's 2x2 table and the two-part permutation test. This decreases
#' per-feature `nNumerator` and `nDenominator`, returning `NA` when an
#' effective group drops to zero.
#'
#' Detection is read from that layer only when every step declared for it (by
#' `steps` when it was imported) is permitted. The permitted steps are
#' `"normalized"`,
#' `"transformed"`, `"driftCorrected"`, and `"batchCorrected"`; every other
#' declared step refuses. A table declared imputed or scaled is refused (as in
#' `qcMetrics()`): filled-in gaps make undetected values look detected, and
#' scaled or centered values lie above and below zero whatever was measured.
#' Any other step (`"atnv"`, or a custom step name passed to an importer) is
#' also refused because the function cannot tell whether undetected values are
#' distinguishable after that step. Read the table as it was before that step.
#'
#' The function cannot see processing that was not declared. A table whose
#' gaps were filled in, or that was scaled or centered, before import and
#' declared raw is read as it stands. Its filled-in values count as detected,
#' and its values below a feature's mean (numbers below zero) count as not
#' detected, which gives false calls. A layer
#' on a linear scale that holds numbers below zero therefore gives a
#' warning (class `mastro_warning_assumption`) with how many there are;
#' zeros and layers on a log scale do not.
#'
#' @section Which samples and which features:
#' The active samples of the `samples` selection that belong to the two
#' groups of `contrast` are compared. Every active feature is tested, along
#' with any feature that `filterFeatures()` set aside only by a detection rule
#' (detected in too few study samples, in too few samples of every group, or
#' in too few pooled QC samples). Such a feature is often present in one group
#' only. Only by a detection rule means:
#' every part of its recorded reason (`rowData(x)$excludedReason`) is a
#' detection rule, and the log of the object does not show that you set it
#' aside by name and never took that back. The log is read in order: naming
#' a feature in `exclude` of `filterFeatures()` marks it; naming it in
#' `keep` of the same or a later call, or re-including it with
#' `includeFeatures()`, takes the mark away. Any other feature is not
#' tested; it keeps its row, with `tested = FALSE`.
#'
#' `combineIonModes()` carries each mode's active named exclusions forward
#' (mapped across `pos_`/`neg_` prefixes), so features set aside by name
#' before combining have `tested = FALSE`. However, `filterFeatures()` does
#' not re-evaluate a feature already excluded by an earlier call, keeping its
#' first recorded reason: applying both a detection rule and the QC RSD rule
#' in one call records both reasons (`tested = FALSE`), whereas running the
#' detection rule in an earlier call of its own leaves only the detection
#' reason (`tested = TRUE`).
#'
#' @section The two tests:
#' - `"fisher"` (default): the two-sided p-value of Fisher's exact test on
#'   the table of detected and not detected samples by group, the p-value
#'   of `stats::fisher.test()`. It uses the detections only: `from` is not
#'   used. With `batch`, the groups are compared within the batches (see
#'   *Batches*).
#' - `"twoPart"`: joint test of whether detection frequency, the measured
#'   values among detected samples, or both differ between the two groups (a
#'   feature detected in every sample of both groups can still be called on its
#'   values alone). The statistic is the squared z of the difference in
#'   detection rate plus the squared z of a Wilcoxon rank-sum on the values
#'   of the detected cells (0 for the values when a group has no detected
#'   value). The p-value is the share of group-label assignments whose
#'   statistic is at least as large. All assignments are evaluated when there
#'   are at most 200,000 (up to 10 against 10); otherwise `nPermutations`
#'   random ones give `p = (b + 1) / (B + 1)`. With `excludeMissing = TRUE`,
#'   missingness patterns can have different effective group sizes, so one call
#'   can use exact enumeration for some features and random assignments for
#'   others. Each tested row records its procedure in `pProcedure` (`"exact"`
#'   or `"random"`) and its assignment or draw count in `nAssignments`. The
#'   random assignments come from a stream of their own (`seed`), never from
#'   the session's, and always of R's default kinds of generator, whatever
#'   `RNGkind()` the session has set. For random assignments, the Monte Carlo
#'   resolution is `1 / (B + 1)` (`mcResolution` in metadata), whereas a
#'   feature that no compared sample detects or that has identical values in
#'   every compared sample has `p = 1` and `minPValue = 1`. The values come
#'   from the layer `from`, chosen as `testContrast()` chooses it, and are
#'   read only at detected cells that hold a measured number: a cell recorded
#'   below or above a limit (detected, without a number), or filled in later,
#'   counts in the detection part only, and so does every cell of a feature
#'   set aside before that layer was made, which holds no values there;
#'   `detectedNoValue` says how many such cells each feature has, and the
#'   message counts both kinds.
#'
#' Under a detection limit, a metabolite that is only less abundant in one
#' group is also detected less often there; a detection call therefore does not
#' separate true absence from lower abundance and should be read alongside
#' `testContrast()`. Both tests assume independent samples: paired and blocked
#' designs are not supported, and giving `block` stops.
#'
#' @section Why some features get no adjusted p-value:
#' With few samples, Fisher's test cannot give every feature a small
#' p-value, whichever samples detect it: the smallest p-value a feature can
#' get depends on how many of the compared samples detect it in total. With
#' 6 per group, a feature detected in 2 of the 12 samples never gets a
#' p-value below 0.45, and one detected in 8 of the 12 never below 0.061
#' (all 6 of one group and 2 of the other). Counting such a feature in the
#' adjustment for multiple testing only makes the adjustment harder for the
#' features that can reach `alpha`. So, for Fisher's test, a feature counts
#' in the adjustment when its smallest possible p-value is at most `alpha`.
#' Leaving out the tests that cannot reach significance is Tarone's idea
#' (Tarone 1990), which Gilbert (2005) used with the false discovery rate,
#' both with a stricter threshold than this one. The rule is valid because it
#' depends only on the total number of samples with a peak, on which the exact
#' test conditions. A filter independent of the test under the null hypothesis
#' leaves the adjustment valid (Bourgon, Gentleman and Huber 2010). It never
#' looks at which group a sample is in. The other
#' features keep their p-value and get no adjusted p-value (`counted =
#' FALSE`): they could not be judged with this number of samples, which is
#' not evidence that they do not differ. The set that counts depends on
#' `alpha`, and so do the adjusted p-values: the same data tested at
#' another `alpha` can give other adjusted p-values. `alpha` is therefore
#' stored with the result, and `plotDetection()` uses it. For the two-part
#' test, whose smallest possible p-value depends on the values too, every
#' tested feature detected in at least one compared sample counts.
#'
#' A feature is called when its adjusted p-value is at most `alpha`. Read the
#' column `called` rather than comparing the numbers, because with few
#' possible p-values an adjusted p-value can equal `alpha` mathematically yet
#' compute slightly above it (0.10000000000000003 for 0.1).
#'
#' @section What a small group can show:
#' The test runs at every group size, and the message and the stored result
#' give the smallest p-value the design can produce. Examples: 0.029 for 4
#' against 4, 0.0079 for 5 against 5, 0.0022 for 6 against 6, and 1 for one
#' sample against one. It is the p-value of a feature detected in every sample
#' of one group and in none of the other, the strongest evidence the design
#' holds; when it is above `alpha`, no feature can be called. A table in which
#' every compared sample detects every feature is not an error: nothing
#' counts, and the message says there is nothing to find.
#'
#' @section Batches:
#' A feature can be detected less often in one batch than in another. Where
#' the groups are uneven over the batches, such a difference counts as a
#' difference between the groups unless the test separates the batches. When
#' the compared samples come from several batches (`colData(x)$batch`) and
#' `batch` is not given, a message says so.
#'
#' With `batch = "batch"`, Fisher's test compares the groups within each
#' batch. The number of samples that detect the feature is held fixed in
#' every batch, and the statistic is the number of detections in the first
#' group summed over the batches (Birch 1964). The p-value is exact, as in
#' `stats::mantelhaen.test(exact = TRUE)`, and with one batch it is that of
#' Fisher's test. `detectionRateDiff` is then the difference within the
#' batches, averaged with the weights of Mantel and Haenszel (1959), and a
#' feature counts in the adjustment according to how many samples detect it
#' in each batch. A batch that holds one of the two groups only adds nothing;
#' the message counts its samples. When no batch holds both groups, the test
#' stops.
#'
#' When a compared cell is recorded below a limit and the compared samples
#' come from more than one batch, the message shows sample counts by group
#' and batch, and the result stores that table in `batchTable`, because
#' detection limits can differ from plate to plate.
#'
#' @inheritParams mastroParams
#' @param group Character string naming the grouping column in `colData(x)`
#'     (`"group"` by default).
#' @param contrast A length-2 character vector `c(numerator, denominator)`:
#'     one contrast per call.
#' @param method `"fisher"` (default; Fisher's exact test) or `"twoPart"`
#'     (the two-part permutation test).
#' @param block Not supported: giving it stops, since both tests assume
#'     independent samples.
#' @param from For `"twoPart"`: the layer whose measured values the value part
#'     reads, or `NULL` (default: as in `testContrast()`, the newest unscaled
#'     layer, stepping back past imputation when imputation was the last
#'     non-scaling step). The two-part test reads measured values and the
#'     detection pattern by design, so cells filled by imputation are never
#'     used even when an imputed layer is named. Not used by `"fisher"`.
#' @param name Optional result name in `rowData(x)$mastroResults`
#'     (`"<numerator>_vs_<denominator>_detection"` when `NULL`, never the
#'     default name of `testContrast()`).
#' @param detectedStates The `valueStatus()` labels whose gaps count as
#'     detected, as in `qcMetrics()`. Pass any of `"belowLOD"`, `"belowLOQ"`,
#'     or `"aboveLOQ"`, or `character()`. `NULL` (default) is the default of
#'     `qcMetrics()`, `c("belowLOQ", "aboveLOQ")`.
#' @param excludeMissing Logical scalar (`FALSE` by default). When `FALSE`,
#'     cells recorded as `"missing"` in `valueStatus(x)` count as not detected
#'     (standard untargeted LC-MS behavior). When `TRUE`, `"missing"` cells are
#'     excluded per feature from both Fisher's 2x2 table and the two-part
#'     permutation test. This shrinks effective per-feature `nNumerator` and
#'     `nDenominator` and gives `pValue = NA` whenever either effective group
#'     drops to zero.
#' @param adjustMethod Multiple-testing procedure passed to
#'     `stats::p.adjust()` (`"BH"` by default).
#' @param alpha The level (`0.05` by default): for `"fisher"` a feature
#'     counts in the adjustment when its smallest possible p-value is at
#'     most `alpha`, and a feature is called when its adjusted p-value is at
#'     most `alpha`. Stored with the result.
#' @param nPermutations For `"twoPart"`: the number of random assignments
#'     of the group labels when there are more than 200,000 in all
#'     (`99999L` by default).
#' @param seed For `"twoPart"`: the seed for random assignments (`42L` by
#'     default). The result records the seed and generator kinds (`rngKind`,
#'     R's defaults: `"Mersenne-Twister"`, `"Inversion"`, `"Rejection"`),
#'     leaving the session's random state and kinds unchanged.
#' @param batch Name of the column of `colData(x)` that holds the batches
#'     (usually `"batch"`), to compare the groups within the batches, or
#'     `NULL` (default). Available for `"fisher"` with
#'     `excludeMissing = FALSE`.
#'
#' @return The updated `MastroExperiment`, with one row-aligned `DataFrame`
#'     in `rowData(x)$mastroResults` (read it with `results(x, name)`) and
#'     one provenance entry. Table columns:
#' - Groups: `numerator` and `denominator`.
#' - Detection counts: `detectedNumerator` of `nNumerator` samples, and
#'   `detectedDenominator` of `nDenominator`.
#' - Missing counts: `nMissingA`, `nMissingB`, and `nMissingTotal`
#'   (counts of `"missing"` cells in the numerator group, denominator
#'   group, and combined).
#' - Effect and direction: `detectionRateDiff` (numerator minus
#'   denominator; with `batch`, within the batches) and `moreOftenIn` (the
#'   group detecting the feature more often, or `NA` when equal). For
#'   `"twoPart"`, also `statistic`.
#' - Inference: `pValue`, `adjPValue` (`NA` for features that did not count),
#'   `minPValue` (smallest possible p-value), and `counted`.
#' - Status: `called` (adjusted p-value at most `alpha`: the column to
#'   use for called features), `tested`, and `excluded` (set aside by a
#'   filter), plus `detectedNoValue`, `pProcedure` (exact or random), and
#'   `nAssignments` (enumerated assignments or random draws) in two-part
#'   tables.
#'
#' Result metadata hold:
#' - Settings (including `excludeMissing`) and the counts `nTested`,
#'   `nRescued`, `nCounted`, `nNotCounted`, and `nCalled`.
#' - Design and permutation fields: `minPValueDesign`, `exact`,
#'   `nAssignments`, and `nPermutations`. When both procedures run in a
#'   two-part test, `exact` is `NA` and `minPValueDesign` gives the smallest
#'   attainable p-value across tested patterns.
#' - Two-part procedure summaries: `nExactFeatures`, `nRandomFeatures`,
#'   `exactMinPValue`, `mcResolution`, `nExactAssignmentsRange`, and
#'   `patternSummary` (counts and minimum p-values by effective group sizes).
#' - Random-number and batch fields: `seed`, `rngKind`, `batchTable` and,
#'   with several batches in the test, `batch`, `nBatches`, and
#'   `nOneGroupBatchSamples` (samples in batches that hold one group only).
#' - Inference-context lock: `lock` (as `testContrast()` keeps it).
#'
#' @section What it needs:
#' - A `MastroExperiment` (or `SummarizedExperiment`) whose
#'   `colData(x)[[group]]` holds both groups of `contrast`, with any number
#'   of samples in each.
#'
#' @references
#' Fisher RA (1922) On the interpretation of chi-squared from contingency
#' tables, and the calculation of P. *J R Stat Soc* 85(1):87-94.
#' \doi{10.2307/2340521}
#'
#' Tarone RE (1990) A modified Bonferroni method for discrete data.
#' *Biometrics* 46(2):515-522. \doi{10.2307/2531456}
#'
#' Gilbert PB (2005) A modified false discovery rate multiple-comparisons
#' procedure for discrete data, applied to human immunodeficiency virus
#' genetics. *J R Stat Soc C* 54(1):143-158.
#' \doi{10.1111/j.1467-9876.2005.00475.x}
#'
#' Bourgon R, Gentleman R, Huber W (2010) Independent filtering increases
#' detection power for high-throughput experiments. *Proc Natl Acad Sci
#' USA* 107(21):9546-9551. \doi{10.1073/pnas.0914005107}
#'
#' Birch MW (1964) The detection of partial association, I: the 2 x 2 case.
#' *J R Stat Soc B* 26(2):313-324.
#' \doi{10.1111/j.2517-6161.1964.tb00564.x}
#'
#' Mantel N, Haenszel W (1959) Statistical aspects of the analysis of data
#' from retrospective studies of disease. *J Natl Cancer Inst* 22(4):719-748.
#' \doi{10.1093/jnci/22.4.719}
#'
#' Phipson B, Smyth GK (2010) Permutation P-values should never be zero:
#' calculating exact P-values when permutations are randomly drawn. *Stat
#' Appl Genet Mol Biol* 9(1):39. \doi{10.2202/1544-6115.1585}
#'
#' Wilcoxon F (1945) Individual comparisons by ranking methods. *Biometrics
#' Bulletin* 1(6):80-83. \doi{10.2307/3001968}
#'
#' @family statistics
#' @seealso `plotDetection()`, `testContrast()`, `valueStatus()`,
#'     `filterFeatures()`, `results()`.
#' @export
#' @examples
#' ## An invented table: two groups of six samples, forty metabolites; a
#' ## value not detected is written "ND", one below the limit of
#' ## quantification "<LOQ".
#' file <- system.file(
#'     "extdata", "D1_detection_two_groups.csv", package = "MastroLab"
#' )
#' x <- readTable(
#'     file, samplesIn = "columns", steps = character(), headerRows = 2,
#'     sampleIdRow = 1, sampleInfoRows = c(group = 2), featureId = 1,
#'     values = 2:13, tokens = c(ND = "notDetected", "<LOQ" = "belowLOQ"),
#'     verbose = FALSE
#' )
#' x <- testDetection(x, contrast = c("treated", "control"))
#' head(results(x, "treated_vs_control_detection"))
testDetection <- function(
    x, group = "group", contrast, method = c("fisher", "twoPart"),
    block = NULL, from = NULL, name = NULL, samples = "study",
    detectedStates = NULL, excludeMissing = FALSE, adjustMethod = "BH",
    alpha = 0.05, nPermutations = 99999L, seed = 42L, verbose = TRUE,
    batch = NULL
) {
    x <- .asMastro(x, requireRecord = TRUE)
    method <- match.arg(method)
    .refuseDetectionBlock(block)
    excludeMissing <- .checkExcludeMissing(excludeMissing)
    .validateStatsThresholds(adjustMethod, alpha)
    .checkDetectionDraws(nPermutations, seed)
    .refuseHiddenDetection(x, .detectionLayer(x))
    args <- list(
        method = method, group = group, samples = samples,
        states = .checkDetectedStates(
            if (is.null(detectedStates)) .defaultDetectedStates else
                detectedStates
        ),
        excludeMissing = excludeMissing, batch = batch,
        adjustMethod = adjustMethod, alpha = alpha,
        nPermutations = nPermutations, seed = seed
    )
    .checkDetectionBatch(x, args)
    sInfo <- .detectionSamples(x, group, samples)
    pair <- .parseDetectionContrast(contrast, name, sInfo$grpLevels, group)
    .guardDetectionName(x, pair$outName, !is.null(name))
    feat <- .requireTestedFeatures(.detectionFeatures(x))
    cells <- .detectionCells(
        x, sInfo, pair, feat, args$states, method, from, excludeMissing
    )
    cells$batch <- .detectionBatches(x, args, sInfo, pair)
    lock <- .lockInferenceContext(
        x, if (is.null(cells$valueLayer)) cells$layer else cells$valueLayer,
        rownames(x)[feat$tested], sInfo$sampleIds,
        comparedIds = colnames(x)[cells$compared], groupCol = group,
        grpVec = sInfo$grp
    )
    res <- .runDetectionTest(cells, args)
    meta <- .detectionMeta(
        pair, feat, cells, res, args, lock,
        .detectionBatchTable(x, cells, pair)
    )
    detTbl <- .detectionTable(x, pair, feat, res)
    x <- .storeFeatureResult(x, pair$outName, detTbl, meta)
    if (identical(method, "twoPart")) {
        .informInferenceImputation(
            list(imputationInfo = cells$imputationInfo), "testDetection",
            list(detTbl), verbose, isDetection = TRUE
        )
    }
    .informDetectionOutcome(meta, verbose)
    .informDetectionBatchLeftOut(x, cells, args, verbose)
    .logDetection(x, meta, args, pair$outName)
}
