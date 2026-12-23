#' @include imputeMissing.R
NULL

## Intra-batch analytical signal-drift correction verb, pure workers, and
## method registrations.

## Smallest number of `fitOn` samples (pooled QCs by default) a batch must hold
## for each drift worker to correct it: what the worker and its backend need
## to run at all (checked at the boundary), not a recommendation.
##   - linear 3: the default of `minFit` (MetaboCoreUtils' `minVals`);
##   - loess 3: a local linear fit needs three QC positions (`.loessMinObs`);
##   - tGAM 4: scaled-t GAM thin-plate spline needs at least four distinct
##     fitting positions (`minFit = 4L`);
##   - qcRSC 4: pmp's smoothing spline needs four distinct QC positions (with
##     three, `smooth.spline()` stops and pmp fails for the whole run);
##   - notameSpline 4: notame returns a batch with fewer QCs unchanged;
##   - clusterDrift 3: batchCorr stops with two ("'degree' must be less than
##     number of unique points") and corrects with three;
##   - qcRFSC 2: registered, like the others, as 2 pooled QCs in every
##     batch, which pre-flight checks; the worker itself fits one forest
##     over the whole run, so it needs only a fitting sample at the first
##     and at the last injection of the run (`.checkRFSCRequirements()`);
##   - tiger 2: TIGERr stops with one ("invalid number of intervals").
## A batch with fewer is copied unchanged and reported in one classed warning;
## when no batch reaches the minimum the worker refuses
## (`.checkBatchFitCounts()`). The registry's `minPooledQC` takes these
## values with the need `pooledQCPerBatch`, so pre-flight (and
## `listMethods()`) refuses a batch below them for every method: the workers
## correct a batch only from its own QCs.
.driftMinFitPerBatch <- c(
    linear = 3L, loess = 3L, tGAM = 4L, qcRSC = 4L, notameSpline = 4L,
    clusterDrift = 3L, qcRFSC = 2L, tiger = 2L
)

## Counts the `fitOn` samples in every batch, warns once about batches below
## `minNeeded` (they keep their input values), and refuses when no batch can be
## corrected, so a layer never claims a correction that was not made.
.checkBatchFitCounts <- function(methodId, fitOn, batchVec, minNeeded) {
    batches <- unique(batchVec)
    nFit <- vapply(
        batches, function(b) sum(batchVec[fitOn] == b), integer(1)
    )
    names(nFit) <- batches
    low <- nFit[nFit < minNeeded]
    if (length(low) == 0L) {
        return(list(usable = batches, uncorrected = low))
    }
    shown <- .cliLiteral(
        .formatExamples(sprintf("%s (%d)", names(low), low))
    )
    if (length(low) == length(batches)) {
        .mastroAbort(
            c(
                "Can't correct drift with {.val {methodId}}.",
                "x" = paste(
                    "It needs at least {minNeeded} fitting samples (pooled",
                    "QCs by default) in a batch, and no batch has that",
                    "many:", shown, "(count in brackets)."
                ),
                "i" = paste(
                    "Add pooled QCs, name substitute QCs with",
                    "{.arg qcSamples}, or see",
                    "{.code listMethods(\"drift\", x)} with the same",
                    "{.arg batch} for other methods."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    .warnUncorrectedBatches(methodId, length(low), shown, minNeeded)
    list(usable = setdiff(batches, names(low)), uncorrected = low)
}

.warnUncorrectedBatches <- function(methodId, nLow, shown, minNeeded) {
    .mastroWarn(
        c(
            paste(
                "{.val {methodId}} left {nLow} batch(es) uncorrected:",
                shown, "(fitting samples in brackets)."
            ),
            "!" = paste(
                "It needs at least {minNeeded} fitting samples (pooled QCs",
                "by default) per batch; these batches were copied unchanged",
                "into the new layer."
            ),
            "i" = paste(
                "Add pooled QCs to these batches or choose a method that",
                "needs fewer ({.code listMethods(\"drift\", x)} with the",
                "same {.arg batch})."
            )
        ),
        class = "mastro_warning_requirement"
    )
}

.driftNone <- function(values, fitOn = seq_len(ncol(values))) {
    list(values = values, learned = list())
}

## Within-batch linear drift model (Wehrens et al. 2016,
## doi:10.1007/s11306-016-1015-8) using MetaboCoreUtils::fit_lm and adjust_lm
## in log2 space so linear intensities never turn negative. Batches with fewer
## than `minFit` fitting samples are left unchanged and reported.
.fitBatchLinearLog <- function(
    logVals, fitOn, injectionOrder, batchVec, minFit = 3L
) {
    batches <- unique(batchVec)
    chk <- .checkBatchFitCounts(
        "linear", fitOn, batchVec, as.integer(minFit)
    )
    out <- logVals
    nAdjusted <- integer(length(batches))
    names(nAdjusted) <- batches
    for (b in chk$usable) {
        bCols <- which(batchVec == b)
        fitB <- intersect(fitOn, bCols)
        ## The line does not depend on the origin of the run order, but a
        ## least-squares fit drops the slope if the numbers are very large.
        origin <- mean(injectionOrder[fitB])
        dfFit <- data.frame(injectionOrder = injectionOrder[fitB] - origin)
        dfAll <- data.frame(injectionOrder = injectionOrder[bCols] - origin)
        fits <- .callBackend("MetaboCoreUtils", "linear", {
            MetaboCoreUtils::fit_lm(
                formula = y ~ injectionOrder,
                data = dfFit,
                y = logVals[, fitB, drop = FALSE],
                method = "lm",
                minVals = as.integer(minFit)
            )
        })
        nAdjusted[[b]] <- sum(!is.na(fits))
        out[, bCols] <- .callBackend("MetaboCoreUtils", "linear", {
            MetaboCoreUtils::adjust_lm(
                y = logVals[, bCols, drop = FALSE],
                data = dfAll,
                lm = fits
            )
        })
    }
    list(
        values = out,
        learned = list(
            featuresAdjustedPerBatch = nAdjusted,
            uncorrectedBatches = chk$uncorrected
        )
    )
}

.driftLinear <- function(
    values,
    fitOn = seq_len(ncol(values)),
    minFit = 3L,
    injectionOrder = NULL,
    batchVec = NULL,
    studyMask = NULL
) {
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    .warnDriftExtrapolation(
        "linear", fitOn, injectionOrder, batchVec, studyMask = studyMask
    )
    res <- .fitBatchLinearLog(
        log2(values), fitOn, injectionOrder, batchVec, minFit = minFit
    )
    list(values = 2^res$values, learned = res$learned)
}

.driftLinearLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    minFit = 3L,
    injectionOrder = NULL,
    batchVec = NULL,
    studyMask = NULL
) {
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    .warnDriftExtrapolation(
        "linear", fitOn, injectionOrder, batchVec, studyMask = studyMask
    )
    .fitBatchLinearLog(
        values, fitOn, injectionOrder, batchVec, minFit = minFit
    )
}

## QC-RLSC LOESS smoothing (Dunn et al. 2011, doi:10.1038/nprot.2011.335;
## Wehrens et al. 2016, doi:10.1007/s11306-016-1015-8): per feature and batch,
## a local polynomial of injection order is fitted to the log2 values of the
## `fitOn` QCs with `stats::loess()` (tricube weights, `surface = "direct"`),
## and the fitted curve minus the median of the fitted QC values is subtracted
## from every sample of the batch. Injection orders outside the QC range are
## clamped to the boundary QCs so the curve is never extrapolated.
##
## A local polynomial of degree d needs at least d + 1 distinct QC positions
## with a strictly positive weight at every position where it is evaluated.
## `stats::loess()` gives weight zero to the q-th nearest QC and to every QC
## tied with it (q = floor(n * span)), so at a position equidistant from its
## neighboring QCs fewer QCs than that can remain and the fit degenerates.
## The worker therefore counts the positively weighted QCs from the actual
## distances and widens the span just enough (to the next q; to
## (n + 1) / n when all n QCs are needed). When the QCs cannot support the
## requested degree it uses degree 1, and below that removes no trend:
##   - fewer than 6 observed QC values: degree 1 instead of 2;
##   - fewer than 3 observed QC values, or a fit that `stats::loess()` reports
##     as numerically unstable: no trend removed for that feature and batch.
##
## Enough QCs with a positive weight do not make the fit an average of QC
## measurements. The fitted value at a position is a weighted sum of the QC
## values, sum(l_i * y_i), so its variance is sum(l_i^2) times the variance
## of one QC measurement; this noise gain depends on the QC positions, the
## span and the degree only (`.loessNoiseGain()`). It exceeds 1 where the
## local polynomial rests on barely more QCs than it has coefficients and
## these are unevenly spaced, and it grows without limit where the QCs of a
## neighborhood all lie on one side of a sample (several QCs at the start
## of a run and the next one much later): the polynomial is then extended
## to that sample. The worker keeps the gain at or below `maxNoiseGain`
## (default 1: the curve is nowhere noisier than a single QC measurement)
## at every corrected position: it first lowers the degree to 1 and then
## widens the span, which moves the fit toward the straight line through
## all QCs of the batch, whose noise gain inside the QC range never
## exceeds 1. With the default this also replaces the local quadratic by a
## local line at some positions of batches with about 6 to 8 QCs.
## Assumption: drift is a smooth function of injection order within a batch
## and the `fitOn` QCs bracket the samples to correct.
.loessMinObs <- 3L
.loessMinObsDegree2 <- 6L

## Number of distinct QC positions with strictly positive tricube weight at
## each evaluation position when the q nearest QCs form the neighborhood.
.loessPositiveCounts <- function(distMat, sortedDist, isFirst, q) {
    radius <- sortedDist[, q]
    rowSums(distMat[, isFirst, drop = FALSE] < radius)
}

## Smallest span >= `span` at which every evaluation position keeps at least
## `nNeed` distinct QC positions with strictly positive weight; `NA` when the
## QC positions cannot provide that many.
.loessSafeSpan <- function(xObs, xEval, span, nNeed) {
    nObs <- length(xObs)
    isFirst <- !duplicated(xObs)
    if (sum(isFirst) < nNeed) {
        return(NA_real_)
    }
    if (span > 1) {
        return(span)
    }
    distMat <- abs(outer(xEval, xObs, "-"))
    sortedDist <- t(apply(distMat, 1L, sort))
    qStart <- max(1L, floor(nObs * span + 1e-5))
    for (q in seq(qStart, nObs)) {
        counts <- .loessPositiveCounts(distMat, sortedDist, isFirst, q)
        if (min(counts) >= nNeed) {
            return(if (q == qStart) span else q / nObs)
        }
    }
    (nObs + 1) / nObs
}

## Weights of the local polynomial that `stats::loess(surface = "direct")`
## evaluates at each position of `xEval`: row j holds the l_i with
## fitted(xEval[j]) = sum(l_i * y_i). The neighborhood radius is the distance
## to the q-th nearest QC (q = floor(n * span)), times sqrt(span) for a span
## above 1; the weights are tricube. Closed form for degree 0, 1 and 2.
.loessHatRows <- function(xObs, xEval, span, degree) {
    nObs <- length(xObs)
    distMat <- abs(outer(xEval, xObs, "-"))
    q <- min(nObs, max(1L, floor(nObs * span + 1e-5)))
    radius <- apply(distMat, 1L, function(d) sort(d)[q])
    if (span > 1) {
        radius <- radius * sqrt(span)
    }
    rel <- distMat / radius
    wMat <- ifelse(rel < 1, (1 - rel^3)^3, 0)
    uMat <- outer(xEval, xObs, function(a, b) b - a) / radius
    moment <- function(k) rowSums(wMat * uMat^k)
    if (degree == 0L) {
        return(wMat / moment(0L))
    }
    m0 <- moment(0L)
    m1 <- moment(1L)
    m2 <- moment(2L)
    if (degree == 1L) {
        return(wMat * (m2 - m1 * uMat) / (m0 * m2 - m1^2))
    }
    m3 <- moment(3L)
    m4 <- moment(4L)
    c0 <- m2 * m4 - m3^2
    c1 <- m2 * m3 - m1 * m4
    c2 <- m1 * m3 - m2^2
    wMat * (c0 + c1 * uMat + c2 * uMat^2) / (m0 * c0 + m1 * c1 + m2 * c2)
}

## Largest noise gain of the LOESS curve over `xEval`: the variance of the
## fitted value in units of the variance of one QC measurement. `Inf` when
## the local fit is not determined at some position.
.loessNoiseGain <- function(xObs, xEval, span, degree) {
    gain <- rowSums(.loessHatRows(xObs, xEval, span, degree)^2)
    if (any(!is.finite(gain))) Inf else max(gain)
}

## Spans above `span` to try when the noise gain is too large: the next
## neighborhood sizes up to all QCs, then spans above 1, at which every QC
## keeps a positive weight and the fit approaches the straight line through
## all QCs.
.loessWiderSpans <- function(nObs, span) {
    steps <- c(
        seq_len(nObs) / nObs, (nObs + 1) / nObs,
        1.5, 2, 3, 4, 6, 9, 16, 36, 100
    )
    steps[steps > span * (1 + 1e-9)]
}

## Degree and span to use for one set of observed QC positions: the requested
## degree where the QCs support it, otherwise degree 1, otherwise none (`NA`).
## `noiseGain` is the largest noise gain of the chosen fit over `xEval`, and
## `supportAdjusted` says whether the degree was lowered or the span widened
## to bring it to `maxNoiseGain` or below; `degreeByQC` and `spanByQC` are
## the settings the number and positions of the QCs allowed before that.
.planLoessFit <- function(xObs, xEval, span, degree, maxNoiseGain = 1) {
    nObs <- length(xObs)
    noTrend <- list(
        degree = NA_integer_, span = NA_real_, noiseGain = NA_real_,
        supportAdjusted = FALSE, degreeByQC = NA_integer_, spanByQC = NA_real_
    )
    if (nObs < .loessMinObs) {
        return(noTrend)
    }
    degStart <- if (nObs < .loessMinObsDegree2) {
        min(1L, as.integer(degree))
    } else {
        as.integer(degree)
    }
    bound <- maxNoiseGain * (1 + 1e-8)
    first <- NULL
    last <- NULL
    for (deg in unique(c(degStart, min(1L, degStart)))) {
        spanStart <- max(as.double(span), min(1.0, (deg + 2) / nObs))
        cand <- .loessCandidate(xObs, xEval, spanStart, deg, !is.null(first))
        if (is.null(cand)) {
            next
        }
        last <- cand
        if (is.null(first)) {
            first <- last
        }
        if (last$noiseGain <= bound) {
            break
        }
    }
    if (is.null(last)) {
        return(noTrend)
    }
    if (last$noiseGain > bound) {
        last <- .loessWidenToBound(xObs, xEval, last, bound)
    }
    c(last, list(degreeByQC = first$degree, spanByQC = first$span))
}

## One candidate fit at `degree`, from the starting span `span`: the span that
## keeps enough QCs with a positive weight and the noise gain it gives, or
## `NULL` where no such span exists.
.loessCandidate <- function(xObs, xEval, span, degree, adjusted) {
    spanSafe <- .loessSafeSpan(xObs, xEval, span, degree + 1L)
    if (is.na(spanSafe)) {
        return(NULL)
    }
    list(
        degree = degree, span = spanSafe,
        noiseGain = .loessNoiseGain(xObs, xEval, spanSafe, degree),
        supportAdjusted = adjusted
    )
}

## Widens the span of `plan` step by step (`.loessWiderSpans()`) until the
## noise gain is at `bound` or below; the widest candidate if none reaches it.
.loessWidenToBound <- function(xObs, xEval, plan, bound) {
    for (wider in .loessWiderSpans(length(xObs), plan$span)) {
        cand <- .loessCandidate(xObs, xEval, wider, plan$degree, TRUE)
        if (is.null(cand)) {
            next
        }
        plan <- cand
        if (plan$noiseGain <= bound) {
            break
        }
    }
    plan
}

## Fitted LOESS curve at `xNew`, or `NULL` when `stats::loess()` fails or
## reports any numerical problem (those warnings never reach the user). The
## residual statistics are switched off: they are not used, and with as many
## local parameters as QCs their computation divides by zero and warns although
## the curve itself is sound.
.loessCurve <- function(xObs, yObs, xNew, span, degree) {
    pred <- tryCatch(
        {
            fit <- stats::loess(
                yObs ~ xObs,
                span = span,
                degree = degree,
                control = stats::loess.control(
                    surface = "direct", statistics = "none"
                )
            )
            stats::predict(fit, newdata = data.frame(xObs = xNew))
        },
        warning = function(w) NULL,
        error = function(e) NULL
    )
    if (is.null(pred) || any(!is.finite(pred))) NULL else unname(pred)
}

## Drift of one feature in one batch: `dev` is the amount to subtract from
## each sample (0 everywhere when no trend is removed), `degree` and `span`
## the local polynomial degree and span used (`NA` when no trend is
## removed).
.fitSingleLoessRow <- function(
    yRow, ordFit, ordPred, span, degree, plan = NULL, maxNoiseGain = 1
) {
    obs <- is.finite(yRow)
    xObs <- ordFit[obs]
    yObs <- yRow[obs]
    noTrend <- list(
        dev = rep(0, length(ordPred)), degree = NA_integer_, span = NA_real_,
        noiseGain = NA_real_, supportAdjusted = FALSE,
        degreeByQC = NA_integer_, spanByQC = NA_real_
    )
    if (sum(obs) < .loessMinObs) {
        return(noTrend)
    }
    clamped <- pmin(pmax(ordPred, min(xObs)), max(xObs))
    if (is.null(plan)) {
        plan <- .planLoessFit(
            xObs, unique(c(xObs, clamped)), span, degree, maxNoiseGain
        )
    }
    if (is.na(plan$degree)) {
        return(noTrend)
    }
    pred <- .loessCurve(xObs, yObs, clamped, plan$span, plan$degree)
    if (is.null(pred)) {
        return(noTrend)
    }
    list(
        dev = pred - stats::median(yObs), degree = plan$degree,
        span = plan$span, noiseGain = plan$noiseGain,
        supportAdjusted = plan$supportAdjusted,
        degreeByQC = plan$degreeByQC, spanByQC = plan$spanByQC
    )
}

## LOESS drift of every feature in one batch. Features with the same pattern
## of observed QC values share one degree-and-span plan.
.fitLoessOneBatch <- function(
    logB, isFit, ordB, span, degree, maxNoiseGain = 1
) {
    ordFit <- ordB[isFit]
    plans <- new.env(parent = emptyenv())
    devMat <- matrix(0, nrow = nrow(logB), ncol = ncol(logB))
    degUsed <- rep(NA_integer_, nrow(logB))
    spanUsed <- rep(NA_real_, nrow(logB))
    gainUsed <- rep(NA_real_, nrow(logB))
    adjusted <- rep(FALSE, nrow(logB))
    degByQC <- rep(NA_integer_, nrow(logB))
    spanByQC <- rep(NA_real_, nrow(logB))
    for (i in seq_len(nrow(logB))) {
        yRow <- logB[i, isFit]
        obs <- is.finite(yRow)
        key <- paste(which(obs), collapse = ",")
        if (sum(obs) >= .loessMinObs && is.null(plans[[key]])) {
            xObs <- ordFit[obs]
            clamped <- pmin(pmax(ordB, min(xObs)), max(xObs))
            plans[[key]] <- .planLoessFit(
                xObs, unique(c(xObs, clamped)), span, degree, maxNoiseGain
            )
        }
        res <- .fitSingleLoessRow(
            yRow, ordFit, ordB, span, degree, plan = plans[[key]],
            maxNoiseGain = maxNoiseGain
        )
        devMat[i, ] <- res$dev
        degUsed[i] <- res$degree
        spanUsed[i] <- res$span
        gainUsed[i] <- res$noiseGain
        adjusted[i] <- res$supportAdjusted
        degByQC[i] <- res$degreeByQC
        spanByQC[i] <- res$spanByQC
    }
    list(
        dev = devMat, degree = degUsed, span = spanUsed,
        noiseGain = gainUsed, supportAdjusted = adjusted,
        degreeByQC = degByQC, spanByQC = spanByQC
    )
}

## One classed warning for every fit that could not use the requested
## settings: a lower degree, no trend removed, or a span widened so that
## every corrected position keeps enough QCs with a positive weight
## (`.loessSafeSpan()`; `nWidened` fits, widest span `maxSpan`). `nSupport`
## fits used a lower degree or a wider span than that, to keep the noise
## gain at `maxNoiseGain`.
.warnLoessFallbacks <- function(
    nFits, nLower, nNone, degree, nWidened = 0L, span = NA, maxSpan = NA,
    nSupport = 0L, maxNoiseGain = 1, gap = NULL
) {
    if (nLower + nNone + nWidened + nSupport == 0L) {
        return(invisible(NULL))
    }
    degreeLines <- if (nLower + nNone > 0L) {
        c(
            paste(
                "LOESS drift correction could not use the requested local",
                "polynomial (degree {degree}) for {nLower + nNone} of",
                "{nFits} feature-batch fits."
            ),
            "!" = paste(
                "{nLower} used degree 1 (fewer than {(.loessMinObsDegree2)}",
                "observed QC values, or too few distinct QC positions);",
                "{nNone} had no trend removed (fewer than {(.loessMinObs)}",
                "observed QC values, or a numerically unstable fit)."
            ),
            "i" = paste(
                "Inject at least {(.loessMinObsDegree2)} pooled QCs per",
                "batch for degree 2, or request {.code degree = 1}."
            )
        )
    } else if (nWidened > 0L) {
        paste(
            "LOESS drift correction could not use the requested span",
            "({span}) for {nWidened} of {nFits} feature-batch fits."
        )
    } else {
        paste(
            "LOESS drift correction did not use the requested degree",
            "({degree}) and span ({span}) for {nSupport} of {nFits}",
            "feature-batch fits."
        )
    }
    .mastroWarn(
        c(
            degreeLines,
            .loessWidenedBullets(nWidened, nFits, span, maxSpan),
            .loessSupportBullets(nSupport, nFits, maxNoiseGain, gap)
        ),
        class = "mastro_warning_requirement"
    )
}

## Longest run of injections of one batch without a fitting QC: how many
## there are, and the injection order of the first and the last of them.
.longestQCGap <- function(isFit, ord, batch) {
    byOrder <- order(ord)
    runs <- rle(isFit[byOrder])
    if (all(runs$values)) {
        return(NULL)
    }
    longest <- which.max(ifelse(runs$values, 0L, runs$lengths))
    last <- cumsum(runs$lengths)[longest]
    n <- runs$lengths[longest]
    ends <- ord[byOrder][c(last - n + 1L, last)]
    list(n = n, from = ends[1L], to = ends[2L], batch = batch)
}

.longerQCGap <- function(a, b) {
    if (is.null(b) || (!is.null(a) && a$n >= b$n)) a else b
}

.loessGapBullet <- function(gap) {
    if (is.null(gap)) {
        return(character())
    }
    c("i" = .cliLiteral(sprintf(
        paste(
            "Longest stretch without a pooled QC in these batches: %d",
            "injection(s) in batch \"%s\" (injection order %s to %s)."
        ),
        gap$n, gap$batch, format(gap$from), format(gap$to)
    )))
}

.loessSupportBullets <- function(nSupport, nFits, maxNoiseGain, gap = NULL) {
    if (nSupport == 0L) {
        return(character())
    }
    c(
        "!" = sprintf(
            paste(
                "%d of %d fits used a lower degree or a wider span to keep",
                "the noise gain at %s or below: at the requested settings",
                "the curve at some injections would rest on too few pooled",
                "QCs near them (at worst on QCs that all lie on one side of",
                "a sample) and would amplify the noise of the QC",
                "measurements; `learned$noiseGainUsed` and",
                "`learned$spanUsed` record the ranges used."
            ),
            nSupport, nFits, format(maxNoiseGain)
        ),
        .loessGapBullet(gap),
        "i" = paste(
            "More pooled QCs per batch, injected at regular intervals",
            "through the run, keep the requested fit. With few observed QCs",
            "in a batch, or a long stretch without one, the correction",
            "approaches a straight line through the QCs of the batch."
        )
    )
}

.loessWidenedBullets <- function(nWidened, nFits, span, maxSpan) {
    if (nWidened == 0L) {
        return(character())
    }
    c(
        "!" = sprintf(
            paste(
                "%d of %d fits used a wider span than %s (up to %s), so",
                "that every corrected position keeps enough pooled QCs with",
                "a positive weight; `learned$spanUsed` records the range."
            ),
            nWidened, nFits, format(span), format(signif(maxSpan, 4L))
        ),
        "i" = "Request a larger {.arg span} to set it yourself."
    )
}

## Range of the values a set of fits used; `NA` twice when none was fitted.
.usedRange <- function(v) {
    if (all(is.na(v))) {
        return(c(v[1L], v[1L]))
    }
    range(v, na.rm = TRUE)
}

.warnLoessClamped <- function(nClamped) {
    if (nClamped == 0L) {
        return(invisible(NULL))
    }
    .mastroWarn(
        sprintf(
            paste(
                "%d injection(s) fell outside QC run-order bounds",
                "and were clamped."
            ),
            nClamped
        ),
        class = "mastro_warning_assumption"
    )
}

.fitBatchLoessLog <- function(
    logVals, fitOn, injectionOrder, batchVec, span = 0.75, degree = 2L,
    maxNoiseGain = 1
) {
    .checkLoessNoiseGain(maxNoiseGain)
    chk <- .checkBatchFitCounts(
        "loess", fitOn, batchVec, .driftMinFitPerBatch[["loess"]]
    )
    out <- logVals
    nClamped <- 0L
    degUsed <- integer()
    spanUsed <- numeric()
    gainUsed <- numeric()
    adjusted <- logical()
    degByQC <- integer()
    spanByQC <- numeric()
    gap <- NULL
    for (b in chk$usable) {
        bCols <- which(batchVec == b)
        isFit <- bCols %in% fitOn
        ordB <- injectionOrder[bCols]
        outside <- ordB < min(ordB[isFit]) | ordB > max(ordB[isFit])
        nClamped <- nClamped + sum(outside)
        resB <- .fitLoessOneBatch(
            logVals[, bCols, drop = FALSE], isFit, ordB, span, degree,
            maxNoiseGain = maxNoiseGain
        )
        out[, bCols] <- logVals[, bCols, drop = FALSE] - resB$dev
        degUsed <- c(degUsed, resB$degree)
        spanUsed <- c(spanUsed, resB$span)
        gainUsed <- c(gainUsed, resB$noiseGain)
        adjusted <- c(adjusted, resB$supportAdjusted)
        degByQC <- c(degByQC, resB$degreeByQC)
        spanByQC <- c(spanByQC, resB$spanByQC)
        if (any(resB$supportAdjusted)) {
            gap <- .longerQCGap(gap, .longestQCGap(isFit, ordB, b))
        }
    }
    .loessResult(
        out, span, degree, degUsed, spanUsed, nClamped, chk$uncorrected,
        support = list(
            gain = gainUsed, adjusted = adjusted, degreeByQC = degByQC,
            spanByQC = spanByQC, maxNoiseGain = maxNoiseGain, gap = gap
        )
    )
}

.checkLoessNoiseGain <- function(maxNoiseGain) {
    ok <- is.numeric(maxNoiseGain) && length(maxNoiseGain) == 1L &&
        !is.na(maxNoiseGain) && maxNoiseGain >= 1
    if (!ok) {
        .mastroAbort(c(
            "{.arg maxNoiseGain} must be one number of at least 1.",
            "i" = paste(
                "The default 1 keeps the LOESS curve nowhere noisier than",
                "a single pooled-QC measurement; {.code Inf} switches the",
                "safeguard off."
            )
        ))
    }
    invisible(NULL)
}

## Warns once about clamped injections and about fits that could not use the
## requested settings, and records the requested span and degree next to
## the ranges used over the fits (`spanUsed`, `degreeUsed`).
.loessResult <- function(
    out, span, degree, degUsed, spanUsed, nClamped, uncorrected,
    support = list(
        gain = rep(NA_real_, length(degUsed)),
        adjusted = rep(FALSE, length(degUsed)), degreeByQC = degUsed,
        spanByQC = spanUsed, maxNoiseGain = Inf
    )
) {
    wider <- function(v) sum(v > span * (1 + 1e-9), na.rm = TRUE)
    lower <- function(v) sum(v < as.integer(degree), na.rm = TRUE)
    nNone <- sum(is.na(degUsed))
    nSupport <- sum(support$adjusted)
    .warnLoessClamped(nClamped)
    ## The first bullets count what the number and positions of the QCs
    ## required; the last counts the fits changed to bound the noise gain.
    .warnLoessFallbacks(
        length(degUsed), lower(support$degreeByQC), nNone,
        as.integer(degree), wider(support$spanByQC), span,
        max(c(span, support$spanByQC), na.rm = TRUE),
        nSupport = nSupport, maxNoiseGain = support$maxNoiseGain,
        gap = support$gap
    )
    list(
        values = out,
        learned = list(
            span = span, degree = degree,
            spanUsed = .usedRange(spanUsed),
            degreeUsed = .usedRange(as.integer(degUsed)),
            maxNoiseGain = support$maxNoiseGain,
            noiseGainUsed = .usedRange(support$gain),
            nClamped = nClamped, nFits = length(degUsed),
            nLowerDegree = lower(degUsed), nNoTrend = nNone,
            nWidenedSpan = wider(spanUsed), nSupportAdjusted = nSupport,
            uncorrectedBatches = uncorrected
        )
    )
}

.driftLoess <- function(
    values,
    fitOn = seq_len(ncol(values)),
    span = 0.75,
    degree = 2L,
    maxNoiseGain = 1,
    injectionOrder = NULL,
    batchVec = NULL
) {
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    res <- .fitBatchLoessLog(
        log2(values), fitOn, injectionOrder, batchVec,
        span = span, degree = degree, maxNoiseGain = maxNoiseGain
    )
    list(values = 2^res$values, learned = res$learned)
}

.driftLoessLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    span = 0.75,
    degree = 2L,
    maxNoiseGain = 1,
    injectionOrder = NULL,
    batchVec = NULL
) {
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    .fitBatchLoessLog(
        values, fitOn, injectionOrder, batchVec,
        span = span, degree = degree, maxNoiseGain = maxNoiseGain
    )
}

## Scaled-t generalized additive model (tGAM; Vynck et al. 2026,
## doi:10.1021/acs.analchem.5c06841; Wood, Pya & Safken 2016,
## doi:10.1080/01621459.2016.1180986): per feature and batch, a
## thin-plate regression spline with scaled-t errors (`mgcv::scat()`) is fitted
## via REML on log2 intensities along injection order (or directly on log
## layers via exact `logForm`), capping basis dimension per feature-batch to
## `min(k, max(3L, nUniq - 2L))` and clamping boundary predictions to the
## fitting run-order range.
.validateTGAMIntParam <- function(val, name, minVal) {
    isScalar <- is.numeric(val) && length(val) == 1L
    isValid <- isScalar && is.finite(val) &&
        val >= minVal && val == floor(val)
    if (!isValid) {
        .mastroAbort(
            c(
                paste(
                    "{.arg {name}} must be a single integer >= {minVal}",
                    "for {.val tGAM}."
                ),
                "x" = "Received {.val {val}}."
            ),
            class = "mastro_error_input"
        )
    }
    as.integer(val)
}

.tgamNoTrend <- function(nPred) {
    list(
        dev = rep(0, nPred),
        fitted = FALSE,
        constant = FALSE,
        kUsed = NA_integer_,
        edf = NA_real_,
        stepWarn = FALSE
    )
}

.predictTGAMCurve <- function(fit, xObs, clamped) {
    predOne <- function(xNew) {
        tryCatch(
            as.numeric(
                stats::predict(fit, newdata = data.frame(xObs = xNew))
            ),
            error = function(e) NULL
        )
    }
    pAll <- predOne(clamped)
    pFit <- predOne(xObs)
    if (is.null(pAll) || is.null(pFit)) {
        return(NULL)
    }
    if (any(!is.finite(pAll)) || any(!is.finite(pFit))) {
        return(NULL)
    }
    list(pAll = pAll, pFit = pFit)
}

.runTGAMFit <- function(xObs, yObs, clamped, kUse) {
    state <- new.env(parent = emptyenv())
    state$stepWarn <- FALSE
    fit <- tryCatch(
        withCallingHandlers(
            mgcv::gam(
                yObs ~ s(xObs, k = kUse, bs = "tp"),
                data = data.frame(xObs = xObs, yObs = yObs),
                family = mgcv::scat(),
                method = "REML",
                control = mgcv::gam.control(nthreads = 1L)
            ),
            warning = function(w) {
                state$stepWarn <- TRUE
                invokeRestart("muffleWarning")
            }
        ),
        error = function(e) NULL
    )
    if (is.null(fit) || !isTRUE(fit$converged)) {
        return(NULL)
    }
    preds <- .predictTGAMCurve(fit, xObs, clamped)
    if (is.null(preds)) {
        return(NULL)
    }
    list(
        dev = preds$pAll - stats::median(preds$pFit),
        fitted = TRUE,
        constant = FALSE,
        kUsed = kUse,
        edf = sum(fit$edf),
        stepWarn = state$stepWarn
    )
}

.fitSingleTGAMRow <- function(yRow, ordFit, ordPred, k, minFit) {
    obs <- is.finite(yRow)
    xObs <- ordFit[obs]
    yObs <- yRow[obs]
    nUniq <- length(unique(xObs))
    if (nUniq < minFit) {
        return(.tgamNoTrend(length(ordPred)))
    }
    if (stats::sd(yObs) <= 1e-12) {
        return(list(
            dev = rep(0, length(ordPred)),
            fitted = TRUE,
            constant = TRUE,
            kUsed = NA_integer_,
            edf = 1,
            stepWarn = FALSE
        ))
    }
    kUse <- min(as.integer(k), max(3L, nUniq - 2L))
    clamped <- pmin(pmax(ordPred, min(xObs)), max(xObs))
    res <- .runTGAMFit(xObs, yObs, clamped, kUse)
    if (is.null(res)) .tgamNoTrend(length(ordPred)) else res
}

.fitTGAMOneBatch <- function(logB, isFit, ordB, k, minFit) {
    ordFit <- ordB[isFit]
    nRows <- nrow(logB)
    devMat <- matrix(0, nrow = nRows, ncol = ncol(logB))
    kUsed <- rep(NA_integer_, nRows)
    edfUsed <- rep(NA_real_, nRows)
    nNoTrend <- 0L
    nStepWarn <- 0L
    for (i in seq_len(nRows)) {
        res <- .fitSingleTGAMRow(logB[i, isFit], ordFit, ordB, k, minFit)
        devMat[i, ] <- res$dev
        kUsed[i] <- res$kUsed
        edfUsed[i] <- res$edf
        if (!isTRUE(res$fitted)) {
            nNoTrend <- nNoTrend + 1L
        }
        if (isTRUE(res$stepWarn)) {
            nStepWarn <- nStepWarn + 1L
        }
    }
    list(
        dev = devMat, kUsed = kUsed, edfUsed = edfUsed,
        nNoTrend = nNoTrend, nStepWarn = nStepWarn
    )
}

.warnTGAMClamped <- function(nClamped) {
    if (nClamped == 0L) {
        return(invisible(NULL))
    }
    .mastroWarn(
        sprintf(
            paste(
                "%d injection(s) fell outside fitting run-order bounds",
                "and were clamped."
            ),
            nClamped
        ),
        class = "mastro_warning_assumption"
    )
}

.warnTGAMFallbacks <- function(nFits, nNoTrend, minFit) {
    if (nNoTrend == 0L) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            paste(
                "tGAM drift correction left {nNoTrend} of {nFits}",
                "feature-batch fits uncorrected."
            ),
            "!" = paste(
                "Each had fewer than {minFit} distinct finite fitting",
                "positions or failed to converge; its values were copied",
                "unchanged into the new layer."
            ),
            "i" = paste(
                "Ensure at least {minFit} observed fitting injections per",
                "batch or exclude rarely detected features with",
                "{.fn filterFeatures}."
            )
        ),
        class = "mastro_warning_requirement"
    )
}

.fitBatchTGAMLog <- function(
    logVals, fitOn, injectionOrder, batchVec, k = 10L, minFit = 4L
) {
    kInt <- .validateTGAMIntParam(k, "k", 3L)
    minFitInt <- .validateTGAMIntParam(minFit, "minFit", 4L)
    chk <- .checkBatchFitCounts("tGAM", fitOn, batchVec, minFitInt)
    out <- logVals
    nClamped <- 0L
    nNoTrend <- 0L
    nStepWarnings <- 0L
    kUsed <- integer()
    edfUsed <- numeric()
    for (b in chk$usable) {
        bCols <- which(batchVec == b)
        isFit <- bCols %in% fitOn
        ordB <- injectionOrder[bCols]
        outside <- ordB < min(ordB[isFit]) | ordB > max(ordB[isFit])
        nClamped <- nClamped + sum(outside)
        resB <- .fitTGAMOneBatch(
            logVals[, bCols, drop = FALSE], isFit, ordB, kInt, minFitInt
        )
        out[, bCols] <- logVals[, bCols, drop = FALSE] - resB$dev
        kUsed <- c(kUsed, resB$kUsed)
        edfUsed <- c(edfUsed, resB$edfUsed)
        nNoTrend <- nNoTrend + resB$nNoTrend
        nStepWarnings <- nStepWarnings + resB$nStepWarn
    }
    nFits <- length(kUsed)
    .warnTGAMClamped(nClamped)
    .warnTGAMFallbacks(nFits, nNoTrend, minFitInt)
    list(
        values = out,
        learned = list(
            k = kInt, minFit = minFitInt,
            kUsed = .usedRange(as.integer(kUsed)),
            edfUsed = .usedRange(edfUsed),
            nClamped = as.integer(nClamped),
            nFits = as.integer(nFits),
            nNoTrend = as.integer(nNoTrend),
            nStepWarnings = as.integer(nStepWarnings),
            uncorrectedBatches = chk$uncorrected
        )
    )
}

.driftTGAM <- function(
    values,
    fitOn = seq_len(ncol(values)),
    k = 10L,
    minFit = 4L,
    injectionOrder = NULL,
    batchVec = NULL
) {
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    res <- .fitBatchTGAMLog(
        log2(values), fitOn, injectionOrder, batchVec,
        k = k, minFit = minFit
    )
    list(values = 2^res$values, learned = res$learned)
}

.driftTGAMLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    k = 10L,
    minFit = 4L,
    injectionOrder = NULL,
    batchVec = NULL
) {
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    .fitBatchTGAMLog(
        values, fitOn, injectionOrder, batchVec,
        k = k, minFit = minFit
    )
}

## QC-RSC cubic smoothing spline (Kirwan et al. 2013,
## doi:10.1007/s00216-013-6856-7) via Bioconductor `pmp::QCRSC()`: per feature
## and batch, a cubic smoothing spline of log intensity on injection order is
## fitted to the `fitOn` QCs (smoothing parameter by leave-one-out
## cross-validation when `spar = 0`), and every sample is divided by the curve
## and multiplied by the feature's level. pmp takes that level from every
## sample passed in (the median over all of them), so a sample outside
## `fitOn`, a held-out QC, would move every other sample; the worker takes
## pmp's fitted curve (`pmp::processing_history()`) and applies the
## feature's median over the `fitOn` samples itself, as QC-RFSC does (learn
## from `fitOn` only), so a sample outside `fitOn` does not alter any other
## sample's value. Every batch is brought to that one level, so between-batch
## shifts are removed together with within-batch drift. `pmp` returns `NA`
## for a whole feature-batch when the feature has fewer than `minQC` observed
## QC values in that batch; the worker restores their input values and
## reports how many in one classed warning.
## Assumption: every batch holds at least `minQC` `fitOn` QCs (at least 4,
## pmp's own need; checked before pmp runs).
.restoreLostFeatureBatches <- function(out, values, batchVec) {
    nRestored <- 0L
    restoredRows <- logical(nrow(values))
    for (b in unique(batchVec)) {
        bCols <- which(batchVec == b)
        inB <- values[, bCols, drop = FALSE]
        lost <- rowSums(is.finite(inB) & !is.finite(out[, bCols, drop = FALSE]))
        hit <- lost > 0L
        out[hit, bCols] <- inB[hit, , drop = FALSE]
        restoredRows <- restoredRows | hit
        nRestored <- nRestored + sum(hit)
    }
    list(values = out, nRestored = nRestored, restoredRows = restoredRows)
}

.warnQCRSCUncorrected <- function(
    nRestored, minQC, subAbove = NULL, nRows = 2L
) {
    if (nRestored == 0L) {
        return(invisible(NULL))
    }
    if (!is.null(subAbove) && any(subAbove)) {
        info <- .summarizeAboveLimit(subAbove)
        advice <- if (nRows > info$nFeatures) {
            sprintf(
                paste(
                    "Exclude those feature(s) explicitly with",
                    "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`,",
                    "or lower `minQC`."
                ),
                .excludeAdviceArg(info$features)
            )
        } else {
            "Lower `minQC`; above-limit cells stay empty."
        }
        .mastroWarn(
            c(
                sprintf(
                    paste(
                        "QC-RSC left %d feature-batch(es) uncorrected for",
                        "lack of QC values."
                    ),
                    nRestored
                ),
                "!" = .cliLiteral(sprintf(
                    paste(
                        "Missing QC entries include %s (%s), which MastroLab",
                        "never fills and `qcMetrics()` counts as detected by",
                        "default; their values were copied unchanged."
                    ),
                    .aboveLimitCountText(info), .formatExamples(info$features)
                )),
                "i" = .cliLiteral(advice)
            ),
            class = "mastro_warning_requirement"
        )
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            paste(
                "QC-RSC left {nRestored} feature-batch(es) uncorrected for",
                "lack of QC values."
            ),
            "!" = paste(
                "Each has fewer than {minQC} observed pooled-QC values in",
                "its batch; its values were copied unchanged into the new",
                "layer."
            ),
            "i" = paste(
                "Exclude features rarely detected in the QCs with",
                "{.fn filterFeatures}, or lower {.arg minQC}."
            )
        ),
        class = "mastro_warning_requirement"
    )
}

## QC-RSC brings every batch to one level, so a batch it cannot correct would
## leave the layer wrongly recorded as batch-corrected: the run is refused,
## naming every batch with fewer than `minQC` fitting samples. `minQC` below
## pmp's own need (`.driftMinFitPerBatch[["qcRSC"]]`) is refused too: pmp then
## fails for the whole run as soon as one feature has fewer QC values.
.checkQCRSCBatches <- function(fitOn, batchVec, minQC) {
    pmpMin <- .driftMinFitPerBatch[["qcRSC"]]
    if (minQC < pmpMin) {
        .mastroAbort(
            c(
                "{.arg minQC} must be at least {pmpMin} for {.val qcRSC}.",
                "x" = paste(
                    "Package {.pkg pmp} fits a smoothing spline, which needs",
                    "{pmpMin} distinct QC positions; with fewer it fails for",
                    "the whole run."
                )
            ),
            class = "mastro_error_input"
        )
    }
    batches <- unique(batchVec)
    nFit <- vapply(batches, function(b) sum(batchVec[fitOn] == b), integer(1))
    low <- nFit < minQC
    if (!any(low)) {
        return(invisible(TRUE))
    }
    shown <- .cliLiteral(.formatExamples(sprintf(
        "%s (%d)", batches[low], nFit[low]
    )))
    .mastroAbort(
        c(
            paste0(
                "Can't correct drift with \"qcRSC\": batch(es) ", shown,
                " (pooled QCs in brackets) hold fewer than ", minQC, "."
            ),
            "x" = paste(
                "QC-RSC fits a spline to the pooled QCs of every batch and",
                "aligns the batches, so it cannot leave a batch out."
            ),
            "i" = paste(
                "Add pooled QCs, or use {.code method = \"loess\"} (3 QCs per",
                "batch) and then {.fn correctBatch}."
            )
        ),
        class = "mastro_error_requirement"
    )
}

## The curve `pmp::QCRSC()` fitted (features x samples, `NA` where it fitted
## none), from the processing history pmp attaches to its result.
.qcrscCurve <- function(corr, values) {
    curve <- pmp::processing_history(corr)$QCRSC$QC_fit
    if (!identical(dim(curve), dim(values))) {
        .mastroAbort(
            c(
                "Package {.pkg pmp} returned no QC-RSC curve for every value.",
                "x" = paste(
                    "MastroLab applies the curve pmp fitted, read from",
                    "{.code pmp::processing_history()}, with the level of the",
                    "pooled QCs; this pmp version does not record it."
                ),
                "i" = "Update pmp: {.code BiocManager::install(\"pmp\")}."
            ),
            class = "mastro_error_backend"
        )
    }
    curve
}

.countBatchExtrapolated <- function(bCols, isFit, isEval, injectionOrder) {
    qcOrd <- injectionOrder[bCols[isFit[bCols]]]
    qcOrd <- qcOrd[is.finite(qcOrd)]
    evOrd <- injectionOrder[bCols[isEval[bCols]]]
    evOrd <- evOrd[is.finite(evOrd)]
    if (length(qcOrd) == 0L || length(evOrd) == 0L) {
        return(0L)
    }
    as.integer(sum(evOrd < min(qcOrd) | evOrd > max(qcOrd)))
}

.warnDriftExtrapolation <- function(
    method, fitOn, injectionOrder, batchVec, studyMask = NULL
) {
    if (is.null(injectionOrder) || length(fitOn) == 0L) {
        return(invisible(NULL))
    }
    nCol <- length(injectionOrder)
    isFit <- seq_len(nCol) %in% fitOn
    isEval <- if (is.null(studyMask)) !isFit else as.logical(studyMask) & !isFit
    bVec <- if (is.null(batchVec)) rep("1", nCol) else as.character(batchVec)
    batches <- unique(bVec)
    counts <- vapply(batches, function(b) {
        .countBatchExtrapolated(
            which(bVec == b), isFit, isEval, injectionOrder
        )
    }, integer(1L))
    nOut <- sum(counts)
    outBatches <- batches[counts > 0L]
    if (nOut > 0L) {
        curveKind <- if (identical(method, "linear")) {
            "Linear drift fits"
        } else {
            "Spline drift curves"
        }
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "`%s` is extrapolating beyond the QC `injectionOrder`",
                        "range for %d study sample(s) across %d batch(es): %s."
                    ),
                    method, nOut, length(outBatches),
                    .formatExamples(outBatches)
                )),
                "!" = .cliLiteral(sprintf(
                    paste(
                        "%s outside the first and last QC in a batch can",
                        "diverge sharply and inflate error."
                    ),
                    curveKind
                )),
                "i" = paste(
                    "Bracket each batch with pooled QCs at the start and end,",
                    "or use a method that does not extrapolate beyond the QC",
                    "range."
                )
            ),
            class = "mastro_warning_assumption"
        )
    }
    invisible(NULL)
}

.driftQCRSC <- function(
    values,
    fitOn = seq_len(ncol(values)),
    spar = 0,
    minQC = 4L,
    injectionOrder = NULL,
    batchVec = NULL,
    studyMask = NULL,
    aboveLimit = NULL
) {
    .requireBackend("pmp", "qcRSC", "drift")
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    .checkQCRSCBatches(fitOn, batchVec, as.integer(minQC))
    .warnDriftExtrapolation(
        "qcRSC", fitOn, injectionOrder, batchVec, studyMask = studyMask
    )
    classes <- rep("Sample", ncol(values))
    classes[fitOn] <- "QC"
    corr <- .callBackend("pmp", "qcRSC", pmp::QCRSC(
        df = values,
        order = injectionOrder,
        batch = batchVec,
        classes = classes,
        spar = spar,
        log = TRUE,
        minQC = as.integer(minQC),
        qc_label = "QC"
    ))
    ## pmp's own output is values / (curve / mpa), `mpa` each feature's
    ## median over all samples; the worker divides by the curve pmp fitted
    ## (`pmp::processing_history()`) and multiplies by the median over the
    ## `fitOn` samples instead, before the restore, so feature-batches
    ## copied unchanged are not rescaled. As pmp, values <= 0 become NA.
    fitMedian <- MatrixGenerics::rowMedians(
        values[, fitOn, drop = FALSE], na.rm = TRUE
    )
    out <- values / .qcrscCurve(corr, values) * fitMedian
    out[which(out <= 0)] <- NA_real_
    kept <- .restoreLostFeatureBatches(out, values, batchVec)
    subAbove <- if (!is.null(aboveLimit) && any(kept$restoredRows)) {
        aboveLimit[kept$restoredRows, fitOn, drop = FALSE]
    } else {
        NULL
    }
    .warnQCRSCUncorrected(
        kept$nRestored, as.integer(minQC), subAbove, nrow(values)
    )
    list(
        values = kept$values,
        learned = list(
            spar = spar, minQC = minQC, fitMedian = fitMedian,
            nFeatureBatchesUncorrected = kept$nRestored
        )
    )
}

## Klåvus et al. (2020, doi:10.3390/metabo10040135) quality gate: retains the
## spline-corrected profile only when both robust QC RSD and robust D-ratio
## decrease (`RSD_r_after < RSD_r_before` and `D_ratio_r_after < D_ratio_r`).
## Evaluated directly because `notame 1.2.0` fails on `!pass` with characters.
## Biological dispersion (`stOrig`, `stDc`) uses active non-QC study samples
## (`studyMask & !qcMask`) so held-out QCs and blanks never enter the gate.
.gateNotameBatch <- function(origMat, dcMat, qcMask, studyMask = !qcMask) {
    evalStudy <- as.logical(studyMask) & !qcMask
    if (!any(evalStudy)) {
        return(dcMat)
    }
    qcOrig <- origMat[, qcMask, drop = FALSE]
    stOrig <- origMat[, evalStudy, drop = FALSE]
    qcDc <- dcMat[, qcMask, drop = FALSE]
    stDc <- dcMat[, evalStudy, drop = FALSE]

    madQc0 <- MatrixGenerics::rowMads(qcOrig, na.rm = TRUE)
    medQc0 <- abs(MatrixGenerics::rowMedians(qcOrig, na.rm = TRUE))
    madSt0 <- MatrixGenerics::rowMads(stOrig, na.rm = TRUE)

    madQc1 <- MatrixGenerics::rowMads(qcDc, na.rm = TRUE)
    medQc1 <- abs(MatrixGenerics::rowMedians(qcDc, na.rm = TRUE))
    madSt1 <- MatrixGenerics::rowMads(stDc, na.rm = TRUE)

    rsd0 <- madQc0 / medQc0
    rsd1 <- madQc1 / medQc1
    dr0 <- madQc0 / madSt0
    dr1 <- madQc1 / madSt1

    improved <- is.finite(rsd0) & is.finite(rsd1) &
        is.finite(dr0) & is.finite(dr1) &
        (rsd1 < rsd0) & (dr1 < dr0)
    out <- origMat
    out[improved, ] <- dcMat[improved, , drop = FALSE]
    out
}

## notame (`dc_cubic_spline()`) and batchCorr (`clust()`) call
## `BiocParallel::bplapply()` without a `BPPARAM`, so they run on the backend
## registered as BiocParallel's default: on a many-core machine a
## MulticoreParam that can fork one worker per core for every fit. MastroLab
## parallelizes only through the `BPPARAM` a user passes to the assessment
## functions, so these backends run with `BPPARAM` (serial by default)
## registered as the default for the call. Every registration the user had,
## in its order, is put back on exit, after an error too.
.withSerialBiocParallel <- function(
    expr, BPPARAM = BiocParallel::SerialParam()
) {
    saved <- BiocParallel::registered()
    on.exit(.restoreBiocParallelRegistry(saved), add = TRUE)
    BiocParallel::register(BPPARAM, default = TRUE)
    expr
}

.restoreBiocParallelRegistry <- function(saved) {
    for (param in rev(saved)) {
        BiocParallel::register(param, default = TRUE)
    }
    invisible(NULL)
}

## One batch through `notame::correct_drift()`, with MastroLab's quality gate
## when the batch holds samples to judge it on.
.notameOneBatch <- function(
    bSub, ordB, qcRel, spar, checkQuality, studyRel = !qcRel
) {
    fNames <- rownames(bSub)
    seTmp <- SummarizedExperiment::SummarizedExperiment(
        assays = list(exprs = bSub),
        rowData = S4Vectors::DataFrame(Feature_ID = fNames, row.names = fNames),
        colData = S4Vectors::DataFrame(
            Injection_order = ordB, QC = ifelse(qcRel, "QC", "Sample")
        )
    )
    corrObj <- .callBackend("notame", "notameSpline", .withSerialBiocParallel(
        notame::correct_drift(
            seTmp, spar = spar, check_quality = FALSE,
            assay.type = "exprs", name = "corrected"
        )
    ))
    dcMat <- as.matrix(SummarizedExperiment::assay(corrObj, "corrected"))
    if (isTRUE(checkQuality) && any(as.logical(studyRel) & !qcRel)) {
        return(.gateNotameBatch(bSub, dcMat, qcRel, studyMask = studyRel))
    }
    dcMat
}

## Quality-gated cubic spline (Klåvus et al. 2020,
## doi:10.3390/metabo10040135) via Bioconductor `notame`, applied per batch.
## `notame` leaves a batch uncorrected when it holds fewer than four QCs, so
## such batches are skipped here and reported.
.driftNotameSpline <- function(
    values,
    fitOn = seq_len(ncol(values)),
    spar = NULL,
    checkQuality = TRUE,
    injectionOrder = NULL,
    batchVec = NULL,
    studyMask = NULL
) {
    .requireBackend("notame", "notameSpline", "drift")
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    stMask <- if (is.null(studyMask)) {
        rep(TRUE, ncol(values))
    } else {
        as.logical(studyMask)
    }
    fNames <- .orDefault(
        rownames(values), sprintf("F%04d", seq_len(nrow(values)))
    )
    chk <- .checkBatchFitCounts(
        "notameSpline", fitOn, batchVec,
        .driftMinFitPerBatch[["notameSpline"]]
    )
    .warnDriftExtrapolation(
        "notameSpline", fitOn, injectionOrder, batchVec, studyMask = stMask
    )
    out <- values
    for (b in chk$usable) {
        bCols <- which(batchVec == b)
        bSub <- values[, bCols, drop = FALSE]
        rownames(bSub) <- fNames
        out[, bCols] <- .notameOneBatch(
            bSub, injectionOrder[bCols], bCols %in% fitOn, spar, checkQuality,
            studyRel = stMask[bCols]
        )
    }
    dimnames(out) <- dimnames(values)
    list(
        values = out,
        learned = list(
            spar = spar, checkQuality = checkQuality,
            uncorrectedBatches = chk$uncorrected
        )
    )
}

.orDefault <- function(a, b) if (!is.null(a)) a else b

## Cluster-based within-batch spline drift correction (Brunius et al. 2016,
## doi:10.1007/s11306-016-1124-4) via Bioconductor `batchCorr`: within each
## batch, features are clustered by the shape of their QC drift, one spline of
## injection order is fitted per cluster to the `fitOn` QCs, and every sample
## is corrected with its cluster's curve.
## Requirements checked before the backend runs (it otherwise fails with
## "Batch injections outside of QCs" or "argument is of length zero"): at least
## two features, and in every corrected batch a `fitOn` QC as the first and as
## the last injection.
.clusterMinFeatures <- 2L

.checkClusterFeatures <- function(nFeatures) {
    if (nFeatures >= .clusterMinFeatures) {
        return(invisible(TRUE))
    }
    .mastroAbort(
        c(
            "Can't run cluster-based drift correction on {nFeatures} feature.",
            "x" = paste(
                "{.val clusterDrift} groups features by the shape of their",
                "drift and needs at least {(.clusterMinFeatures)} features",
                "in a set (analytes and internal standards of one ion mode",
                "form one set)."
            ),
            "i" = "Use {.code method = \"loess\"} for single features."
        ),
        class = "mastro_error_requirement"
    )
}

.checkClusterBrackets <- function(fitOn, injectionOrder, batchVec, batches) {
    open <- character()
    for (b in batches) {
        bCols <- which(batchVec == b)
        ordB <- injectionOrder[bCols]
        ends <- bCols[c(which.min(ordB), which.max(ordB))]
        if (!all(ends %in% fitOn)) {
            open <- c(open, b)
        }
    }
    if (length(open) == 0L) {
        return(invisible(TRUE))
    }
    .mastroAbort(
        c(
            paste(
                "Can't run cluster-based drift correction on batch(es)",
                paste0(.cliLiteral(.formatExamples(open)), ".")
            ),
            "x" = paste(
                "{.val clusterDrift} needs a pooled QC (a fitting sample) as",
                "the first and as the last injection of every batch; these",
                "batches have other samples injected outside their QCs."
            ),
            "i" = paste(
                "Exclude samples injected before the first or after the",
                "last pooled QC of a batch with {.fn filterSamples}, or use",
                "{.code method = \"loess\"}, which holds the curve at the",
                "boundary QCs."
            )
        ),
        class = "mastro_error_requirement"
    )
}

## One batch (columns in injection order) through `batchCorr::correctDrift()`.
.clusterOneBatch <- function(bVals, ordB, isQC, validG) {
    bMat <- t(bVals)
    if (is.null(colnames(bMat))) {
        colnames(bMat) <- sprintf("F%04d", seq_len(ncol(bMat)))
    }
    corrB <- .callBackend("batchCorr", "clusterDrift", .withSerialBiocParallel(
        batchCorr::correctDrift(
            peakTable = bMat, injections = ordB,
            sampleGroups = ifelse(isQC, "QC", "Sample"), QCID = "QC",
            modelNames = c("EII", "VII", "EEI", "VEI", "VVI", "VVE", "VEE"),
            G = validG, CVlimit = Inf, report = FALSE
        )
    ))
    t(as.matrix(corrB$TestFeatsCorr))
}

.driftCluster <- function(
    values,
    fitOn = seq_len(ncol(values)),
    clusters = seq(5L, 15L, by = 5L),
    injectionOrder = NULL,
    batchVec = NULL
) {
    .requireBackend("batchCorr", "clusterDrift", "drift")
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    .checkClusterFeatures(nrow(values))
    chk <- .checkBatchFitCounts(
        "clusterDrift", fitOn, batchVec,
        .driftMinFitPerBatch[["clusterDrift"]]
    )
    .checkClusterBrackets(fitOn, injectionOrder, batchVec, chk$usable)
    validG <- as.integer(clusters[clusters >= 1L & clusters < nrow(values)])
    if (length(validG) == 0L) {
        validG <- 1L
    }
    out <- values
    for (b in chk$usable) {
        bCols <- which(batchVec == b)
        bCols <- bCols[order(injectionOrder[bCols])]
        out[, bCols] <- .clusterOneBatch(
            values[, bCols, drop = FALSE], injectionOrder[bCols],
            bCols %in% fitOn, validG
        )
    }
    list(
        values = out,
        learned = list(
            clusters = validG, uncorrectedBatches = chk$uncorrected
        )
    )
}

## QC random-forest signal correction (QC-RFSC; Luan et al. 2018,
## doi:10.1016/j.aca.2018.08.002) via Bioconductor `statTarget::shiftCor()`:
## per feature, a random forest of intensity on run position is trained on the
## `fitOn` samples over the whole run (statTarget ignores batches when it
## fits, so between-batch steps are removed together with within-batch drift),
## and every sample is divided by the forest's prediction at its position.
##
## statTarget recognizes QC samples by the pattern "QC" in the sample name and
## returns `x / prediction * 1000`. The wrapper therefore (1) writes its
## temporary files with sample names it controls, in which exactly the `fitOn`
## samples match that pattern, (2) writes one batch for all samples, because
## statTarget uses the batch column only for a QC RSD report that is discarded,
## and (3) restores each feature's level by multiplying the result by the
## median of that feature over the `fitOn` samples divided by 1000.
## Assumptions: complete positive values; the first and the last injection of
## the run are `fitOn` samples; at least two features.
.statTargetScale <- 1000
.rfscMinFeatures <- 2L

.checkRFSCRequirements <- function(values, isFit, runOrder) {
    problems <- character()
    if (!isFit[which.min(runOrder)]) {
        problems <- c(problems, "the first injection of the run")
    }
    if (!isFit[which.max(runOrder)]) {
        problems <- c(problems, "the last injection of the run")
    }
    if (length(problems) > 0L) {
        .mastroAbort(
            c(
                "Can't run QC-RFSC ({.val qcRFSC}) on this run order.",
                "x" = paste(
                    "It needs a pooled QC (a fitting sample) at the start",
                    "and at the end of the run, but",
                    paste(problems, collapse = " and "),
                    "did not satisfy this requirement."
                ),
                "i" = paste(
                    "Exclude samples injected before the first or after the",
                    "last pooled QC with {.fn filterSamples}, or use",
                    "{.code method = \"loess\"}, which holds the curve at",
                    "the boundary QCs."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    if (nrow(values) < .rfscMinFeatures) {
        .mastroAbort(
            c(
                "Can't run QC-RFSC ({.val qcRFSC}) on {nrow(values)} feature.",
                "x" = paste(
                    "Package {.pkg statTarget} needs at least",
                    "{(.rfscMinFeatures)} features in a set (analytes and",
                    "internal standards of one ion mode form one set)."
                ),
                "i" = "Use {.code method = \"loess\"} for single features."
            ),
            class = "mastro_error_requirement"
        )
    }
    invisible(TRUE)
}

## Writes statTarget's two input files with neutral names (`QC0001`... for the
## `fitOn` samples, `X0001`... for all others, `F000001`... for features).
.writeStatTargetInput <- function(values, isFit, runOrder, tmpDir) {
    idx <- seq_len(ncol(values))
    sNames <- ifelse(isFit, sprintf("QC%04d", idx), sprintf("X%04d", idx))
    fNames <- sprintf("F%06d", seq_len(nrow(values)))
    samPeno <- data.frame(
        sample = sNames,
        batch = 1L,
        class = ifelse(isFit, NA_integer_, 1L),
        order = runOrder,
        stringsAsFactors = FALSE
    )
    samFile <- cbind(name = fNames, as.data.frame(values))
    colnames(samFile)[-1L] <- sNames
    utils::write.csv(
        samPeno, file.path(tmpDir, "pheno.csv"), row.names = FALSE
    )
    utils::write.csv(
        samFile, file.path(tmpDir, "profile.csv"), row.names = FALSE
    )
    list(samples = sNames, features = fNames)
}

## Runs `statTarget::shiftCor()` inside a temporary directory (it writes its
## reports to the working directory) and returns `x / prediction * 1000` with
## the dimensions of `values`; rows statTarget did not return are `NA`. The
## working directory is restored and the directory removed on exit, also when
## statTarget fails.
.runStatTargetRFSC <- function(values, isFit, runOrder, ntree) {
    tmpDir <- tempfile("mastro_stattarget_")
    dir.create(tmpDir, recursive = TRUE)
    oldWd <- getwd()
    on.exit(
        {
            setwd(oldWd)
            unlink(tmpDir, recursive = TRUE)
        },
        add = TRUE
    )
    ids <- .writeStatTargetInput(values, isFit, runOrder, tmpDir)
    setwd(tmpDir)
    ## statTarget has no switch for its progress messages.
    .callBackend("statTarget", "qcRFSC", withCallingHandlers(
        utils::capture.output(suppressMessages(statTarget::shiftCor(
            samPeno = "pheno.csv", samFile = "profile.csv",
            MLmethod = "QCRFSC", ntree = as.integer(ntree), coCV = 10000
        ))),
        warning = function(w) {
            ## Suppress statTarget's duplicate directory-creation warning.
            if (grepl("already exists", conditionMessage(w), fixed = TRUE)) {
                invokeRestart("muffleWarning")
            }
        }
    ))
    outCsv <- list.files(
        tmpDir, pattern = "shift_all_cor\\.csv$",
        recursive = TRUE, full.names = TRUE
    )
    corrDf <- utils::read.csv(outCsv[1L], row.names = 1L, check.names = FALSE)
    out <- matrix(
        NA_real_, nrow = nrow(values), ncol = ncol(values),
        dimnames = dimnames(values)
    )
    got <- ids$features %in% rownames(corrDf)
    block <- corrDf[ids$features[got], ids$samples, drop = FALSE]
    out[got, ] <- vapply(block, as.numeric, numeric(sum(got)))
    out
}

.warnRFSCUncorrected <- function(nKept) {
    if (nKept == 0L) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            "QC-RFSC left {nKept} feature(s) uncorrected.",
            "!" = paste(
                "They hold missing or non-positive values, which",
                "{.pkg statTarget} would impute or drop, or were not",
                "returned by it; their values were copied unchanged."
            ),
            "i" = "Impute before {.fn correctDrift}, or use another method."
        ),
        class = "mastro_warning_requirement"
    )
}

.checkRFSCBatchOrder <- function(injectionOrder, batchVec) {
    if (is.null(injectionOrder) || is.null(batchVec)) {
        return(invisible(NULL))
    }
    ok <- is.finite(injectionOrder) & !is.na(batchVec)
    batches <- unique(as.character(batchVec[ok]))
    if (length(batches) < 2L) {
        return(invisible(NULL))
    }
    ord <- injectionOrder[ok]
    bat <- as.character(batchVec[ok])
    bMin <- vapply(batches, function(b) min(ord[bat == b]), numeric(1L))
    bMax <- vapply(batches, function(b) max(ord[bat == b]), numeric(1L))
    idx <- order(bMin, bMax)
    bMin <- bMin[idx]
    bMax <- bMax[idx]
    if (any(bMax[-length(bMax)] >= bMin[-1L])) {
        .mastroAbort(
            c(
                paste(
                    "`qcRFSC` fits one run-wide drift curve and cannot use",
                    "`injectionOrder` values that repeat or overlap across",
                    "batches."
                ),
                "x" = paste(
                    "Injection-order ranges overlap across batches (for",
                    "example, run order restarts in each batch), which",
                    "interleaves batches during run-wide fitting."
                ),
                "i" = paste(
                    "Supply a monotonic run-wide `injectionOrder` across",
                    "batches, or use a per-batch drift method (`\"qcRSC\"`,",
                    "`\"notameSpline\"`, `\"loess\"`, or `\"tiger\"`)."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    invisible(NULL)
}

.driftQCRFSC <- function(
    values,
    fitOn = seq_len(ncol(values)),
    ntree = 500L,
    injectionOrder = NULL,
    batchVec = NULL
) {
    .requireBackend("statTarget", "qcRFSC", "drift")
    .checkRFSCBatchOrder(injectionOrder, batchVec)
    isFit <- seq_len(ncol(values)) %in% fitOn
    runOrder <- rank(
        .orDefault(injectionOrder, seq_len(ncol(values))),
        ties.method = "first"
    )
    usable <- rowSums(!is.finite(values) | values <= 0) == 0L
    .checkRFSCRequirements(values[usable, , drop = FALSE], isFit, runOrder)
    corr <- .runStatTargetRFSC(
        values[usable, , drop = FALSE], isFit, runOrder, ntree
    )
    fitMedian <- MatrixGenerics::rowMedians(
        values[usable, fitOn, drop = FALSE]
    )
    restored <- corr * fitMedian / .statTargetScale
    returned <- rowSums(!is.finite(restored)) == 0L
    out <- values
    out[which(usable)[returned], ] <- restored[returned, , drop = FALSE]
    nKept <- nrow(values) - sum(returned)
    .warnRFSCUncorrected(nKept)
    list(
        values = out,
        learned = list(
            ntree = ntree, nFitSamples = sum(isFit), fitMedian = fitMedian,
            nFeaturesUncorrected = nKept
        )
    )
}

## Ensemble stacked random-forest technical variation elimination (TIGER;
## Han et al. 2022, doi:10.1093/bib/bbab535): per feature and batch, random
## forests trained on the `fitOn` samples predict each sample's relative error
## from injection order and the features most correlated with it; every sample
## (the `fitOn` samples included) is divided by one plus its predicted error.
## Target values are computed over all batches (`TIGERr::compute_targetVal()`),
## and correlated predictors are selected on `fitOn` only
## (`TIGERr::select_variable()`). The ensemble loop runs serially in-process
## using `randomForest::randomForest()` so a seeded call is bit-identical
## across runs (TIGERr's own wrapper spawns an unseeded PSOCK cluster).
.tigerMetaCols <- c("sampleID", "sampleType", "injectionOrder", "batchID")

## TIGERr has no switch for the progress messages of the two functions called
## below.
.tigerSelectVariables <- function(trainNum) {
    .callBackend("TIGERr", "tiger", suppressMessages(
        TIGERr::select_variable(
            train_num = trainNum, test_num = NULL,
            selectVar_corType = "cor", selectVar_corMethod = "pearson",
            selectVar_minNum = 5, selectVar_maxNum = 10
        )
    ))
}

.tigerTargetValues <- function(trainSamples, featCols) {
    .callBackend("TIGERr", "tiger", suppressMessages(
        TIGERr::compute_targetVal(
            QC_num = trainSamples[featCols],
            sampleType = trainSamples$sampleType,
            batchID = trainSamples$batchID,
            targetVal_method = "mean",
            targetVal_batchWise = FALSE,
            targetVal_removeOutlier = TRUE,
            coerce_numeric = FALSE
        )
    ))
}

.tigerErrorRatio <- function(rawVals, target) {
    err <- if (!is.finite(target) || target == 0) {
        rep(0, length(rawVals))
    } else {
        (rawVals - target) / target
    }
    if (all(err == 0)) {
        err <- stats::rnorm(length(err), mean = 5e-4, sd = 1e-3)
    }
    err
}

.tigerFitRF <- function(x, y, mtry, nodesize) {
    withCallingHandlers(
        randomForest::randomForest(
            x = x, y = y, mtry = mtry, nodesize = nodesize
        ),
        warning = function(w) {
            if (grepl(
                "five or fewer unique values", conditionMessage(w),
                fixed = TRUE
            )) {
                invokeRestart("muffleWarning")
            }
        }
    )
}

.tigerFoldLoss <- function(xTr, yTr, rawTr, target, mtry, nodesize) {
    n <- nrow(xTr)
    if (n < 3L) {
        return(0)
    }
    kFold <- min(5L, n)
    foldId <- sample(rep_len(seq_len(kFold), n))
    losses <- numeric()
    for (f in seq_len(kFold)) {
        inVa <- foldId == f
        inTr <- !inVa
        if (sum(inTr) < 2L || !any(inVa)) {
            next
        }
        mod <- .tigerFitRF(
            x = xTr[inTr, , drop = FALSE], y = yTr[inTr],
            mtry = mtry, nodesize = nodesize
        )
        pErr <- stats::predict(mod, newdata = xTr[inVa, , drop = FALSE])
        conv <- rawTr[inVa] / (pErr + 1)
        losses <- c(losses, abs(conv - target) / target)
    }
    mean(losses, na.rm = TRUE)
}

.tigerFitOneBatch <- function(xTr, yTr, rawTr, target, xTe, rawTe) {
    mtryVals <- unique(pmax(1L, as.integer(
        round(seq(0.2, 0.8, 0.2) * ncol(xTr))
    )))
    nodeVals <- unique(pmax(1L, as.integer(
        round(seq(0.2, 0.8, 0.2) * nrow(xTr))
    )))
    grid <- expand.grid(mtry = mtryVals, nodesize = nodeVals)
    nGrid <- nrow(grid)
    weights <- numeric(nGrid)
    preds <- matrix(NA_real_, nrow = nrow(xTe), ncol = nGrid)
    for (g in seq_len(nGrid)) {
        mt <- grid$mtry[g]
        ns <- grid$nodesize[g]
        cvLoss <- .tigerFoldLoss(xTr, yTr, rawTr, target, mt, ns)
        weights[g] <- if (is.finite(cvLoss)) exp(-cvLoss) else NA_real_
        baseMod <- .tigerFitRF(x = xTr, y = yTr, mtry = mt, nodesize = ns)
        pErr <- stats::predict(baseMod, newdata = xTe)
        preds[, g] <- rawTe / (pErr + 1)
    }
    wSum <- sum(weights, na.rm = TRUE)
    wNorm <- if (is.finite(wSum) && wSum > 0) {
        weights / wSum
    } else {
        rep(1 / nGrid, nGrid)
    }
    wNorm[!is.finite(wNorm)] <- 0
    out <- apply(preds, 1L, function(r) sum(r * wNorm, na.rm = TRUE))
    bad <- !is.finite(out) | out < 0
    out[bad] <- rawTe[bad]
    out[rawTe == 0] <- 0
    out
}

.tigerFitOneFeature <- function(
    feat, trainSamples, testSamples, targetList, selected, batches
) {
    target <- as.numeric(targetList$wholeDataset[[feat]][1L])
    rawTrain <- as.numeric(trainSamples[[feat]])
    errAll <- .tigerErrorRatio(rawTrain, target)
    predCols <- unique(c("injectionOrder", selected$wholeDataset[[feat]]))
    out <- rep(NA_real_, nrow(testSamples))
    for (b in batches) {
        trIdx <- which(trainSamples$batchID == b)
        teIdx <- which(testSamples$batchID == b)
        rawTe <- as.numeric(testSamples[[feat]][teIdx])
        if (length(trIdx) < 2L) {
            out[teIdx] <- rawTe
            next
        }
        out[teIdx] <- .tigerFitOneBatch(
            xTr = as.matrix(trainSamples[trIdx, predCols, drop = FALSE]),
            yTr = errAll[trIdx],
            rawTr = rawTrain[trIdx],
            target = target,
            xTe = as.matrix(testSamples[teIdx, predCols, drop = FALSE]),
            rawTe = rawTe
        )
    }
    out
}

.driftTiger <- function(
    values,
    fitOn = seq_len(ncol(values)),
    injectionOrder = NULL,
    batchVec = NULL
) {
    .requireBackend("TIGERr", "tiger", "drift")
    .requireBackend("randomForest", "tiger", "drift")
    if (is.null(batchVec)) {
        batchVec <- rep("1", ncol(values))
    }
    chk <- .checkBatchFitCounts(
        "tiger", fitOn, batchVec, .driftMinFitPerBatch[["tiger"]]
    )
    isFit <- seq_len(ncol(values)) %in% fitOn
    usable <- batchVec %in% chk$usable
    dfIn <- data.frame(
        sampleID = sprintf("S%05d", seq_len(ncol(values))),
        sampleType = "QC",
        injectionOrder = .orDefault(injectionOrder, seq_len(ncol(values))),
        batchID = batchVec,
        t(unname(values)),
        stringsAsFactors = FALSE
    )
    featCols <- setdiff(colnames(dfIn), .tigerMetaCols)
    trainSamples <- dfIn[isFit & usable, , drop = FALSE]
    testSamples <- dfIn[usable, , drop = FALSE]
    targetList <- .tigerTargetValues(trainSamples, featCols)
    selected <- .tigerSelectVariables(trainSamples[featCols])
    batches <- unique(testSamples$batchID)
    corrected <- .callBackend("randomForest", "tiger", vapply(
        featCols,
        .tigerFitOneFeature,
        numeric(nrow(testSamples)),
        trainSamples = trainSamples,
        testSamples = testSamples,
        targetList = targetList,
        selected = selected,
        batches = batches
    ))
    out <- values
    out[, usable] <- t(as.matrix(corrected))
    list(
        values = out,
        learned = list(
            nTrainQC = sum(isFit & usable),
            uncorrectedBatches = chk$uncorrected
        )
    )
}

#' Correct intra-batch analytical signal drift along run order
#'
#' Fits and removes within-batch run-order drift per feature and keeps
#' internal standards in step. Methods:
#' - `"linear"`: linear models.
#' - `"loess"`: LOESS (QC-RLSC).
#' - `"tGAM"`: heavy-tailed scaled-*t* generalized additive models
#'   (Vynck et al. 2026; Wood, Pya & Säfken 2016). Because of its run time,
#'   `assessDrift()` compares it only when it is named in `candidates`.
#' - `"qcRSC"`: cubic smoothing splines with leave-one-out cross-validation
#'   (LOO-CV).
#' - `"notameSpline"`: quality-gated splines.
#' - `"clusterDrift"`: cluster splines.
#' - `"qcRFSC"`: QC random forests.
#' - `"tiger"`: ensemble stacked random forests.
#' - `"none"`: explicit no-op baseline.
#'
#' @inheritParams mastroParams
#' @param method Character string naming a registered drift-correction method
#'     (required; call `listMethods("drift")` to inspect all 9 options).
#' @param ... Method-specific parameters checked against the chosen method's
#'     definition. Examples include `span`, `degree`, `maxNoiseGain`, `k`,
#'     and `minFit`.
#'     Other methods accept `spar`, `minQC`, `clusters`, or `ntree`.
#' @param group Optional character string naming a grouping column in
#'     `colData(x)` checked whenever the resolved fitting samples include
#'     study-role samples (defaults to `"group"` when present in
#'     `colData(x)`). Biological group labels are never added to any drift
#'     model (`usesLabels = FALSE`).
#' @param fitOn Optional sample selection used to fit the drift model:
#'     `"pooledQC"` by default, or `"study"` (or another selection holding
#'     study samples) for `"linear"` when pooled QCs are absent. Every drift
#'     method other than `"none"` and `"linear"` refuses
#'     (`mastro_error_assumption`) whenever the resolved fitting samples
#'     include study-role samples carrying two or more distinct values of
#'     `group`. When the fitting samples include study samples of two or more
#'     groups, `"linear"` refuses a severely confounded run order
#'     (`mastro_error_assumption`). The expected share of a constant group
#'     difference removed by the linear fit is computed from the run order,
#'     emitting a `mastro_warning_assumption` warning when above 10% and
#'     reporting the figure in `verbose = TRUE` output and `methodsText()`.
#' @param name Character string naming the new layer (`"driftCorrected"` by
#'     default).
#'
#' @details
#' Non-linear smoothers require pooled QCs bracketing every batch (>= 8
#' recommended by Broadhurst et al. 2018); this applies to `"loess"`, `"tGAM"`,
#' `"qcRSC"`, `"notameSpline"`, `"clusterDrift"`, `"qcRFSC"`, and `"tiger"`.
#' These methods refuse (`mastro_error_assumption`)
#' whenever the resolved fitting samples include study-role samples spanning
#' two or more values of `group`, because a curve fitted to study samples
#' across groups removes biological differences that follow the run order. This
#' restriction needs the group column, either a column named `"group"` in
#' `colData(x)` or the argument `group`; without it, `"tGAM"` still refuses
#' study samples and other curve methods warn. Only `"linear"` supports
#' fitting on study samples across groups. When the fitting samples include
#' study samples of two or more groups, `"linear"` refuses a severely
#' confounded run order. The design-level expected loss of a constant
#' group difference (`learned$designExpectedGroupLoss`) assumes complete
#' observations across the fit set (and is an approximation when pooled QCs are
#' also included in the fit set). When active features contain missing values,
#' `correctDrift()` also computes per-feature expected loss on each feature's
#' observed samples, emits a `mastro_warning_assumption` warning if either the
#' design loss or the median expected loss across active features exceeds 10%,
#' and records `learned$designExpectedGroupLoss`,
#' `learned$maxFeatureExpectedGroupLoss`,
#' `learned$medianFeatureExpectedGroupLoss`,
#' `learned$nFeaturesHighExpectedLoss`,
#' and `learned$nFeaturesUnderSupported` in `provenance(x)` and `methodsText()`.
#'
#' Minimum pooled QCs (or other `fitOn` samples) needed per batch.
#' - Minimum 2 samples: `"qcRFSC"` and `"tiger"`.
#' - Minimum 3 samples: `"linear"` (`minFit`), `"loess"`, and `"clusterDrift"`.
#' - Minimum 4 samples: `"tGAM"` (`minFit`), `"qcRSC"` (`minQC`), and
#'   `"notameSpline"`.
#'
#' Before running, `correctDrift()` refuses (and `listMethods()` reports as
#' unavailable) a run in which any batch has fewer pooled QCs, for every method.
#' When a batch holds fewer
#' fitting samples (for example, when held-out QC assessment withholds QCs),
#' the method leaves that batch uncorrected and names it in a
#' `mastro_warning_requirement` (`learned$uncorrectedBatches`). It stops when no
#' batch reaches the minimum; `"qcRSC"`, which aligns the batches, stops
#' instead. `"qcRFSC"` fits one forest over the whole run: `correctDrift()`
#' requires 2 pooled QCs in every batch, and the method also needs a fitting
#' sample at the first and at the last injection of the run.
#' `"loess"` fits a local quadratic (`degree = 2`) only where a batch holds
#' at least 6 QC values, a local line with 3 to 5, and removes no trend for a
#' feature with fewer than 3. It widens `span` where too few QCs would keep a
#' positive weight. It also bounds the noise gain of the curve: the fitted
#' value at an injection is a weighted sum of the QC values, and the sum of the
#' squared weights is the variance of the fit in units of the variance of one
#' QC measurement. This gain exceeds 1 where the local polynomial rests on
#' barely more QCs than it has coefficients, and it grows far above 1 where
#' the QCs with a positive weight all lie on one side of a sample (several
#' QCs at the start of a run and the next one much later), because the
#' polynomial is then extended to that sample. `"loess"` keeps it at or below
#' `maxNoiseGain` (default `1`: the curve is nowhere noisier than a single QC
#' measurement; at least 1) at every corrected injection, first by using a
#' local line and then by widening the span, which moves the fit toward a
#' straight line through the QCs of the batch. In batches with about 6 to 8
#' QCs this can replace the local quadratic by a local line although the QCs
#' are regularly spaced; `maxNoiseGain = Inf` switches the bound off. Every
#' fallback is counted in one warning, and the log records the span, degree
#' and noise gain used (`learned$spanUsed`, `learned$degreeUsed`,
#' `learned$noiseGainUsed`, as ranges over the fits) next to the requested
#' ones. No other method has such a bound: `"linear"` extends its line beyond
#' the outermost fitting samples, and `"qcRSC"`, `"notameSpline"` and
#' `"clusterDrift"` fit their splines as the wrapped packages define them. They
#' rely on pooled QCs that are spread over the whole batch.
#' `"tGAM"` fits `mgcv::gam(..., family = mgcv::scat(), method = "REML")`
#' with thin-plate basis dimension `k` (default `10L`). Per feature-batch, the
#' basis dimension is capped at `min(k, max(3L, nUniq - 2L))`, where `nUniq`
#' is the number of distinct fitting injection orders, with `minFit = 4L`. It
#' resists heavy-tailed QC outlier spikes, clamps boundary predictions,
#' bypasses constant rows, and leaves non-converged or sparse feature-batches
#' uncorrected with one classed warning. It records `kUsed`, `edfUsed`, and
#' `nStepWarnings` in `learned`. `"notameSpline"` evaluates its
#' D-ratio quality gate on active study samples only (excluding held-out QCs,
#' blanks, and dilution QCs). `"tiger"` runs its stacked random-forest ensemble
#' serially in-process on the fitting QCs so seeded runs are deterministic.
#' `"qcRSC"`, `"qcRFSC"`, and `"tiger"` bring the batches to one level as well,
#' so their layer is recorded as drift- and batch-corrected. Run `NA`-tolerant
#' drift methods (`"linear"`, `"loess"`, `"notameSpline"`, `"tGAM"`, and
#' `"qcRSC"`) *before* `imputeMissing()` so substituted values never bias the
#' regression curve (Wehrens et al. 2016; Hui et al. 2025); `"qcRFSC"`,
#' `"clusterDrift"`, and `"tiger"` require a complete matrix (filter to complete
#' features or run a linear-scale `imputeMissing()` step first).
#'
#' @section What it needs:
#' An unscaled linear or log layer is required, depending on method.
#' - Both scales: `"none"`, `"linear"`, `"loess"`, and `"tGAM"`.
#' - Linear scale only: `"qcRSC"`, `"notameSpline"`, and `"clusterDrift"`.
#' - Linear scale only (random forests): `"qcRFSC"` and `"tiger"`.
#'
#' Requires `colData(x)$injectionOrder` and pooled QCs
#' (`colData(x)$sampleType == "pooledQC"` or `qcSamples`). Exceptions are
#' `"none"` and `"linear"` with explicit `fitOn = "study"` on a non-confounded
#' run order.
#'
#' The run order holds the position of each sample in the run (1, 2, 3, and so
#' on). Numbers that start with year, month and day, such as `20250301080000`
#' or `250301001`, jump at midnight and do not say how far apart two injections
#' are. Where they jump within a batch, every method except `"none"` stops, and
#' the message says how to give positions.
#'
#' @return `x` (`MastroExperiment`) with one new assay layer `name`,
#'     synchronized internal standards, and one provenance record.
#'
#' @references
#' Dunn WB et al. (2011) Procedures for large-scale metabolic profiling of
#' serum and plasma using gas chromatography and liquid chromatography coupled
#' to mass spectrometry. *Nat Protoc* 6(7):1060-1083.
#' \doi{10.1038/nprot.2011.335}
#'
#' Kirwan JA et al. (2013) Characterising and correcting batch variation in an
#' automated direct infusion mass spectrometry (DIMS) metabolomics workflow.
#' *Anal Bioanal Chem* 405(15):5147-5157. \doi{10.1007/s00216-013-6856-7}
#'
#' Wood SN, Pya N, Säfken B (2016) Smoothing parameter and model selection
#' for general smooth models. *J Am Stat Assoc* 111(516):1548-1563.
#' \doi{10.1080/01621459.2016.1180986}
#'
#' Han S et al. (2022) TIGER: technical variation elimination for metabolomics
#' data using ensemble learning architecture. *Brief Bioinform* 23(2):bbab535.
#' \doi{10.1093/bib/bbab535}
#'
#' Vynck M, Vangeenderhuysen P, De Paepe E, Nawrot T, Plekhova V,
#' Vanhaecke L (2026) Robust metabolomics data normalization across scales
#' and experimental designs. *Anal Chem* 98(24):17627-17637.
#' \doi{10.1021/acs.analchem.5c06841}
#'
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' Wehrens R et al. (2016) Improved batch correction in untargeted MS-based
#' metabolomics. *Metabolomics* 12(5):88. \doi{10.1007/s11306-016-1015-8}
#'
#' Hui HWH, Chan WX, Goh WWB (2025) Assessing the impact of batch effect
#' associated missing values on downstream analysis in high-throughput
#' biomedical data. *Brief Bioinform* 26(2):bbaf168.
#' \doi{10.1093/bib/bbaf168}
#'
#' @note
#' The name `correctDrift()` is also exported by the optional package
#' `batchCorr`. If `batchCorr` is attached after `MastroLab`, qualify calls
#' as `MastroLab::correctDrift()`.
#'
#' @family processing
#' @seealso `correctBatch()`, `qcMetrics()`, `listMethods()`, `methodInfo()`,
#'     and the website article `r .articleLink("drift-and-batch-correction")`.
#' @export
#' @examples
#' ## Filter to features observed in all pooled QCs; with 5 pooled QCs per
#' ## batch, pass `degree = 1` and `span = 0.8` (degree 2 needs >= 6 QCs).
#' ex <- filterFeatures(exampleData(), minQCDetection = 1, verbose = FALSE)
#' exDrift <- correctDrift(ex, method = "loess", span = 0.8, degree = 1)
#' layers(exDrift)
correctDrift <- function(
    x,
    method,
    ...,
    batch = "batch",
    group = NULL,
    fitOn = NULL,
    qcSamples = NULL,
    from = NULL,
    name = "driftCorrected",
    allowInvalidOrder = FALSE,
    seed = NULL,
    verbose = TRUE
) {
    if (missing(method)) {
        .mastroAbort(c(
            "{.arg method} is required for {.fn correctDrift}.",
            "i" = paste(
                "Choose e.g. {.val loess}, {.val tGAM}, {.val linear},",
                "{.val qcRSC}, {.val tiger}, or {.val none}, or inspect",
                "{.code listMethods(\"drift\")}."
            )
        ))
    }
    x <- .asMastro(x)
    spec <- .method("drift", method)
    resolved <- .resolveLayer(
        x, from = from, spec = spec, allowInvalidOrder = allowInvalidOrder
    )
    args <- .methodArgs(spec, ...)
    .checkDriftFitBeforePreflight(x, spec, fitOn, qcSamples, group, batch)
    .preflightDrift(x, spec, resolved$layer, qcSamples, fitOn, batch, group)
    fitDiag <- .checkStudyDriftRunOrder(
        x, spec, fitOn, group, batch,
        qcSamples = qcSamples, minFit = args$minFit,
        fromLayer = resolved$layer
    )
    extraVerb <- list(
        batch = if (!identical(batch, "batch")) batch else NULL,
        group = group,
        fitOn = fitOn
    )
    x <- .applyStep(
        x = x, step = "drift", spec = spec, resolved = resolved,
        name = name, args = args, extraParams = extraVerb,
        fitOn = fitOn, qcSamples = qcSamples,
        batchCol = batch, seed = seed,
        verb = "correctDrift", verbose = verbose,
        extraLearned = fitDiag, checkDriftFit = FALSE
    )
    if (!is.null(fitDiag) && is.finite(fitDiag$expectedGroupLoss)) {
        .informLinearExpectedLoss(
            fitDiag$expectedLossGroupCol, fitDiag$expectedGroupLoss,
            maxFeatureLoss = fitDiag$maxFeatureExpectedGroupLoss,
            nHighFeatures = fitDiag$nFeaturesHighExpectedLoss,
            verbose = verbose
        )
    }
    .informAlsoBatchCorrected(spec, name, verbose)
    x
}

## Resolves `fitOn` for a drift step before pre-flight when a fit set can be
## formed (defers default `fitOn = "pooledQC"` with 0 QCs to `.preflightDrift`),
## so curve drift methods on study samples spanning >= 2 groups and severely
## confounded `"linear"` study fits always refuse with
## `mastro_error_assumption` even when no pooled QCs exist.
.checkDriftFitBeforePreflight <- function(
    x, spec, fitOn, qcSamples, group, batch = "batch"
) {
    if (identical(spec$id, "none")) {
        return(invisible(NULL))
    }
    fitTarget <- if (is.null(fitOn)) spec$fitOn else fitOn
    if (identical(fitTarget, "pooledQC") &&
            sum(.selectSampleMask(x, "qc", qcSamples = qcSamples)) == 0L) {
        return(invisible(NULL))
    }
    fitIdx <- .resolveFitOn(x, fitOn = fitTarget, qcSamples = qcSamples)
    viaQc <- !is.null(qcSamples) &&
        (is.null(fitOn) || identical(fitOn, "pooledQC"))
    .checkDriftFitSet(
        x, spec, fitIdx, group = group, viaQcSamples = viaQc, batch = batch
    )
    invisible(NULL)
}

## Pre-flight for `correctDrift()`: per-batch needs are counted in the batch
## column the user named; `"linear"` with explicit non-pooledQC `fitOn` needs
## no pooled QCs (and its resolved fit set is checked by `.checkDriftFitSet()`).
.preflightDrift <- function(
    x, spec, layer, qcSamples, fitOn, batch, group = NULL
) {
    qcForPreflight <- qcSamples
    if (.driftAllowsStudyFit(spec$id) && !is.null(fitOn) &&
            !identical(fitOn, "pooledQC")) {
        spec$requires <- setdiff(
            spec$requires, c("pooledQC", "pooledQCPerBatch")
        )
        qcForPreflight <- NULL
    }
    gCol <- if (!is.null(group)) group else "group"
    .preflight(
        x, spec, layer, qcForPreflight, groupCol = gCol, batchCol = batch
    )
}

## Formats expected loss share as a compact percentage (e.g., "0%", "23%",
## "10.2%").
.formatExpectedLossPct <- function(loss) {
    pct <- 100 * max(0, as.numeric(loss))
    paste0(sub("\\.0$", "", sprintf("%.1f", pct)), "%")
}

## Expected group-difference loss and underdetermined-group flag for a single
## observed finite-value pattern across active samples.
.linearPatternKept <- function(adjRows, lvls, labeled, gAct, maskVec) {
    obsLab <- labeled & maskVec
    grpCounts <- vapply(lvls, function(lv) {
        sum(obsLab & gAct == lv)
    }, integer(1))
    under <- any(grpCounts == 0L)
    if (sum(grpCounts > 0L) < 2L) {
        return(list(loss = NA_real_, under = TRUE))
    }
    validLvls <- which(grpCounts > 0L)
    kept <- vapply(validLvls, function(r) {
        e <- as.numeric(adjRows[r, ])
        inG <- obsLab & gAct == lvls[r]
        outG <- obsLab & gAct != lvls[r]
        mean(e[inG], na.rm = TRUE) - mean(e[outG], na.rm = TRUE)
    }, numeric(1))
    if (!any(is.finite(kept))) {
        return(list(loss = NA_real_, under = TRUE))
    }
    list(loss = max(0, 1 - min(kept, na.rm = TRUE)), under = under)
}

## Summarizes expected linear-drift signal loss across each active feature's
## observed finite mask on `fromLayer`.
.linearFeatureLossSummary <- function(
    x, fromLayer, actIdx, gMat, lvls, labeled, gAct, fitOnIdx, ordVec,
    batchVec, minFitInt, designLoss
) {
    if (is.null(fromLayer) ||
            !fromLayer %in% SummarizedExperiment::assayNames(x)) {
        return(NULL)
    }
    mat <- as.matrix(SummarizedExperiment::assay(x, fromLayer))[
        .activeFeatures(x), actIdx, drop = FALSE
    ]
    if (nrow(mat) == 0L) {
        return(NULL)
    }
    isLin <- identical(.layerScaleForMatrixCheck(x, fromLayer), "linear")
    obsMask <- if (isLin) is.finite(mat) & mat > 0 else is.finite(mat)
    relCols <- labeled | (seq_along(actIdx) %in% fitOnIdx)
    if (all(obsMask[, relCols, drop = FALSE])) {
        return(list(
            maxLoss = designLoss, medianLoss = designLoss,
            nHigh = if (designLoss > 0.10) nrow(mat) else 0L,
            nUnder = 0L,
            featureLoss = stats::setNames(
                rep(designLoss, nrow(mat)), rownames(mat)
            )
        ))
    }
    relMat <- obsMask[, relCols, drop = FALSE]
    keys <- apply(relMat, 1L, function(r) paste0(as.integer(r), collapse = ""))
    uIdx <- which(!duplicated(keys))
    keyMap <- match(keys, keys[uIdx])
    nL <- nrow(gMat)
    bigMat <- do.call(rbind, lapply(uIdx, function(i) {
        m <- gMat
        m[, !obsMask[i, ]] <- NA_real_
        m
    }))
    ## The step's own fit on the same samples shows these warnings.
    bigRes <- tryCatch(
        suppressWarnings(.fitBatchLinearLog(
            bigMat, fitOnIdx, ordVec, batchVec, minFit = minFitInt
        )),
        error = function(e) NULL
    )
    if (is.null(bigRes)) {
        return(NULL)
    }
    patRes <- lapply(seq_along(uIdx), function(p) {
        rIdx <- ((p - 1L) * nL + 1L):(p * nL)
        .linearPatternKept(
            bigRes$values[rIdx, , drop = FALSE], lvls, labeled, gAct,
            obsMask[uIdx[p], ]
        )
    })
    patLoss <- vapply(patRes, `[[`, numeric(1), "loss")
    patUnder <- vapply(patRes, `[[`, logical(1), "under")
    featLoss <- patLoss[keyMap]
    featUnder <- patUnder[keyMap]
    list(
        maxLoss = if (any(is.finite(featLoss))) {
            max(featLoss, na.rm = TRUE)
        } else {
            designLoss
        },
        medianLoss = if (any(is.finite(featLoss))) {
            stats::median(featLoss, na.rm = TRUE)
        } else {
            designLoss
        },
        nHigh = as.integer(sum(is.finite(featLoss) & featLoss > 0.10)),
        nUnder = as.integer(sum(featUnder)),
        featureLoss = stats::setNames(as.numeric(featLoss), rownames(mat))
    )
}

## Exact expected kept share and expected loss of a constant group difference
## when this linear drift fit (same `fitOnIdx`, active batches, `minFit`, and
## `.fitBatchLinearLog()` code path) is applied to a noise-free feature. With
## more than two groups, evaluates each group one-vs-rest and takes the
## smallest kept share (largest expected loss). When `fromLayer` is supplied,
## also evaluates each active feature's observed finite mask so missingness
## correlated with injection order cannot hide elevated feature-level loss.
.linearDriftExpectedLoss <- function(
    x, fitOnIdx, groupCol, batch = "batch", minFit = 3L,
    fromLayer = NULL, qcSamples = NULL
) {
    cd <- SummarizedExperiment::colData(x)
    if (!"injectionOrder" %in% colnames(cd)) {
        return(NULL)
    }
    actIdx <- which(.activeSamples(x))
    ## Match `.inspectDriftFitSet()`: keep study-role samples in `actStudy`
    ## even when they are passed via `qcSamples`, so `assessDrift()` and
    ## `correctDrift(..., qcSamples = ...)` detect study-fit group loss.
    actStudy <- (.sampleRoles(x) == "study")[actIdx]
    gAct <- as.character(cd[[groupCol]][actIdx])
    labeled <- actStudy & !is.na(gAct) & nzchar(trimws(gAct))
    lvls <- sort(unique(gAct[labeled]))
    if (length(lvls) < 2L) {
        return(NULL)
    }
    gMat <- do.call(rbind, lapply(lvls, function(lv) {
        as.numeric(labeled & gAct == lv)
    }))
    ordVec <- as.numeric(cd$injectionOrder[actIdx])
    batchVec <- .activeBatches(x, batch)
    minFitInt <- if (is.null(minFit)) 3L else as.integer(minFit)
    ## The step's own fit on the same samples shows these warnings.
    res <- tryCatch(
        suppressWarnings(.fitBatchLinearLog(
            gMat, fitOnIdx, ordVec, batchVec, minFit = minFitInt
        )),
        error = function(e) NULL
    )
    if (is.null(res)) {
        return(NULL)
    }
    kept <- vapply(seq_along(lvls), function(r) {
        e <- as.numeric(res$values[r, ])
        inG <- labeled & gAct == lvls[r]
        outG <- labeled & gAct != lvls[r]
        mean(e[inG]) - mean(e[outG])
    }, numeric(1))
    minKept <- min(kept)
    designLoss <- max(0, 1 - minKept)
    featInfo <- .linearFeatureLossSummary(
        x, fromLayer, actIdx, gMat, lvls, labeled, gAct, fitOnIdx, ordVec,
        batchVec, minFitInt, designLoss
    )
    list(
        expectedKeptShare = minKept,
        expectedLoss = designLoss,
        designExpectedLoss = designLoss,
        maxFeatureExpectedLoss = if (!is.null(featInfo)) {
            featInfo$maxLoss
        } else {
            designLoss
        },
        medianFeatureExpectedLoss = if (!is.null(featInfo)) {
            featInfo$medianLoss
        } else {
            designLoss
        },
        nFeaturesHighExpectedLoss = if (!is.null(featInfo)) {
            featInfo$nHigh
        } else {
            NA_integer_
        },
        nFeaturesUnderSupported = if (!is.null(featInfo)) {
            featInfo$nUnder
        } else {
            NA_integer_
        },
        featureExpectedLoss = if (!is.null(featInfo)) {
            featInfo$featureLoss
        } else {
            NULL
        },
        groupCol = groupCol,
        keptByGroup = stats::setNames(kept, lvls)
    )
}

## Mandatory run-order balance guard for `"linear"` drift correction: refuses
## severely confounded injectionOrder x group designs on the study samples in
## any resolved fit set.
.abortConfoundedStudyDrift <- function(methodId, groupCol, note) {
    .mastroAbort(
        c(
            paste(
                "Can't fit {.val {methodId}} when the fitting samples include",
                "study samples whose injection order and {.field {groupCol}}",
                "are confounded."
            ),
            "x" = paste(
                .cliLiteral(note),
                "Fitting study samples along a group-confounded run",
                "order removes biological differences."
            ),
            "i" = paste(
                "Fit on pooled QCs when the run has them, randomize the run",
                "order otherwise, use {.code method = \"none\"}, or inspect",
                "{.code checkData(x, group = \"{groupCol}\")}."
            )
        ),
        class = "mastro_error_assumption"
    )
}

.warnUncheckedStudyDrift <- function(methodId, reason = NULL) {
    detail <- if (is.null(reason)) {
        paste(
            "Study-sample drift fitting assumes randomized injection",
            "order across groups, which could not be checked because",
            "no {.arg group} column was found or supplied."
        )
    } else {
        paste(
            "Study-sample drift fitting assumes randomized injection",
            "order across groups, which could not be checked:",
            .cliLiteral(reason)
        )
    }
    .mastroWarn(
        c(
            paste(
                "Fitting {.val {methodId}} on study samples",
                "without checking run-order balance."
            ),
            "!" = detail,
            "i" = paste(
                "Pass {.arg group} (or add {.field group} to",
                "{.code colData(x)}) and inspect {.fn checkData}."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

.warnLinearExpectedLoss <- function(
    groupCol, expectedLoss, maxFeatureLoss = NULL, nHighFeatures = NULL,
    medianFeatureLoss = NULL
) {
    pctTxt <- .formatExpectedLossPct(expectedLoss)
    byMedian <- !isTRUE(expectedLoss > 0.10) &&
        .isScalarFinite(medianFeatureLoss) &&
        isTRUE(medianFeatureLoss > 0.10)
    headline <- if (byMedian) {
        sprintf(
            paste(
                "Linear drift correction fitted on study samples across",
                "\"%s\" has a median per-feature expected group loss of %s",
                "due to missingness (design-level loss from run order alone",
                "is %s)."
            ),
            groupCol, .formatExpectedLossPct(medianFeatureLoss), pctTxt
        )
    } else {
        sprintf(
            paste(
                "Linear drift correction fitted on study samples across",
                "\"%s\" is expected to remove about %s of a difference",
                "between groups; computed from the run order."
            ),
            groupCol, pctTxt
        )
    }
    elevated <- !is.null(maxFeatureLoss) && is.finite(maxFeatureLoss) &&
        maxFeatureLoss > expectedLoss + 1e-6
    extraLine <- if (elevated) {
        c("!" = .cliLiteral(sprintf(
            paste(
                "Due to feature-specific missingness, %d active feature(s)",
                "exceed 10%% expected loss (up to %s)."
            ),
            as.integer(if (is.null(nHighFeatures)) 0L else nHighFeatures),
            .formatExpectedLossPct(maxFeatureLoss)
        )))
    }
    .mastroWarn(
        c(
            .cliLiteral(headline),
            extraLine,
            "i" = paste(
                "Anchor drift correction on pooled QCs, compare against",
                "{.code method = \"none\"}, or inspect",
                "{.code checkData(x, group = \"{groupCol}\")}."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

.informLinearExpectedLoss <- function(
    groupCol, expectedLoss, maxFeatureLoss = NULL, nHighFeatures = NULL,
    verbose = TRUE
) {
    pctTxt <- .formatExpectedLossPct(expectedLoss)
    hasFeatLoss <- .isScalarFinite(maxFeatureLoss) &&
        .isScalarFinite(nHighFeatures)
    featClause <- if (hasFeatLoss) {
        sprintf(
            "; %d active feature(s) exceed 10%% expected loss, largest %s",
            as.integer(nHighFeatures), .formatExpectedLossPct(maxFeatureLoss)
        )
    } else {
        ""
    }
    .mastroInform(
        .cliLiteral(sprintf(
            paste(
                "Linear drift correction fitted on study samples across",
                "\"%s\" is expected to remove about %s of a difference",
                "between groups (computed from the run order)%s."
            ),
            groupCol, pctTxt, featClause
        )),
        verbose = verbose
    )
}

.maybeWarnUncheckedStudyDrift <- function(specId, info, fitOn, qcSamples) {
    viaQcOnly <- !is.null(qcSamples) &&
        (is.null(fitOn) || identical(fitOn, "pooledQC"))
    if (viaQcOnly) {
        return(invisible(NULL))
    }
    if (is.null(info$groupCol)) {
        .warnUncheckedStudyDrift(specId)
    } else if (info$nFitGroups == 0L) {
        .warnUncheckedStudyDrift(
            specId,
            reason = paste(
                "Group column has no non-missing values on the fitted",
                "study samples."
            )
        )
    }
    invisible(NULL)
}

.warnUncheckedDriftMethod <- function(
    x, spec, fitOnIdx, info, fitOn, group, qcSamples, viaQc
) {
    if (.isCurveStudyUnknownGroups(
        x, spec, fitOnIdx, group = group, viaQcSamples = viaQc
    )) {
        .warnCurveStudyUnknownGroups()
    } else if (identical(spec$id, "linear")) {
        .maybeWarnUncheckedStudyDrift(spec$id, info, fitOn, qcSamples)
    }
    invisible(NULL)
}

.checkStudyDriftRunOrder <- function(
    x, spec, fitOn, group, batch, qcSamples = NULL, minFit = 3L,
    fromLayer = NULL
) {
    if (identical(spec$id, "none")) {
        return(NULL)
    }
    fitTarget <- if (is.null(fitOn)) spec$fitOn else fitOn
    fitOnIdx <- .resolveFitOn(x, fitOn = fitTarget, qcSamples = qcSamples)
    viaQc <- .isViaQcSamples(fitOn, qcSamples)
    info <- .checkDriftFitSet(
        x, spec, fitOnIdx, group = group, viaQcSamples = viaQc, batch = batch
    )
    if (is.null(info) || !isTRUE(info$hasStudy)) {
        return(NULL)
    }
    if (.hasUnknownStudyGroups(info)) {
        .warnUncheckedDriftMethod(
            x, spec, fitOnIdx, info, fitOn, group, qcSamples, viaQc
        )
        return(NULL)
    }
    lossInfo <- .linearDriftExpectedLoss(
        x, fitOnIdx, info$groupCol, batch = batch, minFit = minFit,
        fromLayer = fromLayer, qcSamples = qcSamples
    )
    if (is.null(lossInfo)) {
        return(NULL)
    }
    highDesign <- isTRUE(lossInfo$expectedLoss > 0.10)
    highMedian <- isTRUE(lossInfo$medianFeatureExpectedLoss > 0.10)
    if (highDesign || highMedian) {
        .warnLinearExpectedLoss(
            info$groupCol, lossInfo$expectedLoss,
            maxFeatureLoss = lossInfo$maxFeatureExpectedLoss,
            nHighFeatures = lossInfo$nFeaturesHighExpectedLoss,
            medianFeatureLoss = lossInfo$medianFeatureExpectedLoss
        )
    }
    list(
        expectedGroupKeptShare = lossInfo$expectedKeptShare,
        expectedGroupLoss = lossInfo$expectedLoss,
        designExpectedGroupLoss = lossInfo$designExpectedLoss,
        maxFeatureExpectedGroupLoss = lossInfo$maxFeatureExpectedLoss,
        medianFeatureExpectedGroupLoss = lossInfo$medianFeatureExpectedLoss,
        nFeaturesHighExpectedLoss = lossInfo$nFeaturesHighExpectedLoss,
        nFeaturesUnderSupported = lossInfo$nFeaturesUnderSupported,
        featureExpectedGroupLoss = lossInfo$featureExpectedLoss,
        expectedLossGroupCol = info$groupCol
    )
}

## Says that a method which also removes between-batch shifts records the new
## layer as drift- and batch-corrected.
.informAlsoBatchCorrected <- function(spec, name, verbose) {
    if (!"batchCorrected" %in% spec$sets) {
        return(invisible(NULL))
    }
    .mastroInform(
        paste(
            "{spec$label} also removes shifts between batches, so layer",
            "{.val {name}} is recorded as drift- and batch-corrected."
        ),
        verbose = verbose
    )
}

## ---- Method registrations (9 drift methods) ----

.registerMethod(
    step = "drift", id = "none",
    label = "No signal-drift correction",
    worker = .driftNone,
    scale = "either", sets = "driftCorrected", fitOn = "all",
    isMode = "none", complexity = 0L,
    assumptions = "Within-batch analytical signal drift is negligible.",
    citation = "doi:10.1007/s11306-018-1367-3",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "drift/none.md"
)

.registerMethod(
    step = "drift", id = "linear",
    label = "Within-batch linear run-order drift model",
    worker = .driftLinear, logForm = .driftLinearLog,
    scale = "either", sets = "driftCorrected", fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["linear"]],
    perIonMode = TRUE, isMode = "apply", fitted = TRUE, complexity = 3L,
    assumptions = "Log signal drifts linearly with injection order per batch.",
    citation = "doi:10.1007/s11306-016-1015-8",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "drift/linear.md"
)

.registerMethod(
    step = "drift", id = "loess",
    label = "QC-RLSC LOESS signal-drift correction",
    worker = .driftLoess, logForm = .driftLoessLog,
    scale = "either", sets = "driftCorrected", fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["loess"]],
    perIonMode = TRUE, isMode = "apply", fitted = TRUE, complexity = 4L,
    assumptions = "Smooth within-batch drift tracked by bracketing pooled QCs.",
    citation = "doi:10.1038/nprot.2011.335",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "drift/loess.md"
)

.registerMethod(
    step = "drift", id = "tGAM",
    label = "Scaled-t GAM signal-drift correction (tGAM)",
    worker = .driftTGAM, logForm = .driftTGAMLog,
    scale = "either", sets = "driftCorrected", fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["tGAM"]],
    perIonMode = TRUE, isMode = "apply", fitted = TRUE,
    allowsNA = TRUE, usesLabels = FALSE, complexity = 4L,
    assumptions = paste(
        "Smooth within-batch drift with heavy-tailed errors on bracketing",
        "pooled QCs."
    ),
    citation = "doi:10.1021/acs.analchem.5c06841",
    evidence = list(grade = "B", reviewed = "2026-12-07"),
    card = "drift/tGAM.md"
)

.registerMethod(
    step = "drift", id = "qcRSC",
    label = "QC robust spline correction (QC-RSC)",
    worker = .driftQCRSC,
    scale = "linear", sets = c("driftCorrected", "batchCorrected"),
    fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["qcRSC"]],
    perIonMode = TRUE,
    isMode = "apply", fitted = TRUE, complexity = 4L, package = "pmp",
    assumptions = "Smooth drift fitted by LOO-CV cubic spline on pooled QCs.",
    citation = "doi:10.1007/s00216-013-6856-7",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "drift/qcRSC.md"
)

.registerMethod(
    step = "drift", id = "notameSpline",
    label = "Quality-gated cubic spline drift correction",
    worker = .driftNotameSpline,
    scale = "linear", sets = "driftCorrected", fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["notameSpline"]],
    perIonMode = TRUE,
    isMode = "apply", fitted = TRUE, complexity = 4L, package = "notame",
    assumptions = "Retains log cubic-spline fit only if QC RSD & D-ratio drop.",
    citation = "doi:10.3390/metabo10040135",
    evidence = list(grade = "C", reviewed = "2026-11-21"),
    card = "drift/notameSpline.md"
)

.registerMethod(
    step = "drift", id = "clusterDrift",
    label = "Cluster-based within-batch spline drift correction",
    worker = .driftCluster,
    scale = "linear", sets = "driftCorrected", fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["clusterDrift"]],
    perIonMode = TRUE,
    isMode = "apply", fitted = TRUE, complexity = 4L, minFeatures = 2L,
    allowsNA = FALSE, package = "batchCorr",
    assumptions = "Features share cluster-level within-batch drift shapes.",
    citation = "doi:10.1007/s11306-016-1124-4",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "drift/clusterDrift.md"
)

.registerMethod(
    step = "drift", id = "qcRFSC",
    label = "QC random-forest signal correction (QC-RFSC)",
    worker = .driftQCRFSC,
    scale = "linear", sets = c("driftCorrected", "batchCorrected"),
    fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["qcRFSC"]],
    perIonMode = TRUE,
    isMode = "apply", fitted = TRUE, stochastic = TRUE, complexity = 5L,
    minFeatures = 2L, allowsNA = FALSE, package = "statTarget",
    assumptions = "Non-parametric run-order drift learned on pooled QCs.",
    citation = "doi:10.1016/j.aca.2018.08.002",
    evidence = list(grade = "B", reviewed = "2026-11-21"),
    card = "drift/qcRFSC.md"
)

.registerMethod(
    step = "drift", id = "tiger",
    label = "Ensemble stacked random-forest correction (TIGER)",
    worker = .driftTiger,
    scale = "linear", sets = c("driftCorrected", "batchCorrected"),
    fitOn = "pooledQC",
    requires = c("injectionOrder", "pooledQCPerBatch", "positiveValues"),
    minPooledQC = .driftMinFitPerBatch[["tiger"]],
    perIonMode = TRUE,
    isMode = "apply", fitted = TRUE, stochastic = TRUE, complexity = 5L,
    allowsNA = FALSE, package = "TIGERr",
    assumptions = "Technical error predictable from correlated QC features.",
    citation = "doi:10.1093/bib/bbab535",
    evidence = list(grade = "A", reviewed = "2026-11-21"),
    card = "drift/tiger.md"
)
