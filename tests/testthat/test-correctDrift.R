test_that("correctDrift linear and loess remove drift and clamp bounds", {
    skipIfFastTests()
    ## Known-answer linear drift on log2 scale: slopes +0.5 and -0.25 per
    ## injection.
    inj <- seq_len(8L)
    qcIdx <- c(1L, 3L, 6L, 8L)
    trueBase <- c(10, 14)
    logMat <- outer(trueBase, rep(1, 8L)) + outer(c(0.5, -0.25), inj)
    rownames(logMat) <- c("F1", "F2")
    colnames(logMat) <- paste0("S", inj)

    linAdj <- MastroLab:::.driftLinearLog(
        logMat, fitOn = qcIdx, injectionOrder = inj, batchVec = rep("B1", 8L)
    )
    ## Residual variance across all 8 injections vanishes to zero.
    expect_lt(max(MatrixGenerics::rowSds(linAdj$values)), 1e-10)

    ## Unbracketed study sample triggers boundary clamping warning in LOESS.
    ## (Four QCs also mean a degree-1 fit, reported in its own warning.)
    qcInner <- c(2L, 4L, 5L, 7L)
    expect_warning(
        expect_warning(
            loessAdj <- MastroLab:::.driftLoessLog(
                logMat, fitOn = qcInner, injectionOrder = inj,
                batchVec = rep("B1", 8L), span = 0.9
            ),
            class = "mastro_warning_assumption"
        ),
        class = "mastro_warning_requirement"
    )
    expect_true(all(is.finite(loessAdj$values)))

    ## Full verb checks on exampleData: reduces QC RSD on drifted simulation.
    ex <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 8L, driftStrength = 0.6,
        batchShiftSD = 0, mnarRate = 0, marRate = 0, seed = 12L
    )
    expect_error(correctDrift(ex), class = "mastro_error_input")

    beforeQC <- qcMetrics(ex, verbose = FALSE)
    medRsdBefore <- stats::median(
        SummarizedExperiment::rowData(beforeQC)$qcRSD, na.rm = TRUE
    )

    ## Five QCs per batch and blanks outside the QC range: the degree
    ## fallback and the clamping are each reported in a classed warning
    ## (once for each ion mode, as the worker runs once per mode). The run
    ## on the internal standards falls back to degree 1 too; that arrives
    ## as one warning about the standards, prefixed "Internal standards:".
    seen <- character()
    seenText <- character()
    afterLoess <- withCallingHandlers(
        correctDrift(ex, method = "loess", verbose = FALSE),
        warning = function(w) {
            seen <<- c(seen, class(w)[1L])
            seenText <<- c(seenText, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_setequal(
        seen,
        c(
            "mastro_warning_assumption", "mastro_warning_requirement",
            "mastro_warning_internalStandards"
        )
    )
    isText <- seenText[seen == "mastro_warning_internalStandards"]
    expect_length(isText, 1L)
    expect_match(isText, "Internal standards:")
    expect_match(isText, "degree 2")
    afterQC <- qcMetrics(
        afterLoess, from = "driftCorrected", verbose = FALSE
    )
    medRsdAfter <- stats::median(
        SummarizedExperiment::rowData(afterQC)$qcRSD, na.rm = TRUE
    )
    expect_lt(medRsdAfter, medRsdBefore)

    ## Internal standards also get drift-corrected (`isMode = "apply"`).
    isExp <- SingleCellExperiment::altExp(afterLoess, "internal_standards")
    expect_true("driftCorrected" %in% SummarizedExperiment::assayNames(isExp))

    ## QC-free design refuses loess, but allows linear with fitOn = "study".
    noQC <- exampleData(includeQCs = FALSE)
    expect_error(
        correctDrift(noQC, method = "loess", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    linStudy <- correctDrift(
        noQC, method = "linear", fitOn = "study", verbose = FALSE
    )
    expect_s4_class(linStudy, "MastroExperiment")
    expect_s4_class(
        correctDrift(noQC, method = "none", verbose = FALSE),
        "MastroExperiment"
    )

    ## Log-scale forms and linear-scale `linear` agree across scales.
    expect_s4_class(
        correctDrift(ex, method = "linear", verbose = FALSE),
        "MastroExperiment"
    )
    exLog <- transformValues(ex, method = "log", verbose = FALSE)
    expect_s4_class(
        correctDrift(exLog, method = "linear", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        suppressWarnings(
            correctDrift(exLog, method = "loess", verbose = FALSE),
            classes = "mastro_warning"
        ),
        "MastroExperiment"
    )
})

test_that("optional drift backends satisfy backend contracts on compact data", {
    skipIfFastTests()
    ## Compact complete 2-batch simulation with 5 pooled QCs per batch so
    ## spline, cluster, and random-forest backends execute in < 2 seconds.
    tiny <- simulateMetabolomics(
        nFeatures = 12L, nSamplesPerGroup = 10L, nBatches = 2L,
        qcEvery = 3L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        driftStrength = 0.4, mnarRate = 0, marRate = 0,
        nInternalStandards = 4L, seed = 21L
    )

    if (requireNamespace("pmp", quietly = TRUE)) {
        resRsc <- suppressMessages(
            correctDrift(tiny, method = "qcRSC", verbose = FALSE)
        )
        expect_s4_class(resRsc, "MastroExperiment")
        expect_false(anyNA(
            SummarizedExperiment::assay(resRsc, "driftCorrected")
        ))
        expect_error(
            correctDrift(tiny, method = "qcRSC", minQC = 20L, verbose = FALSE),
            class = "mastro_error_requirement"
        )
    }
    if (requireNamespace("notame", quietly = TRUE)) {
        resNotame <- suppressMessages(suppressWarnings(
            correctDrift(tiny, method = "notameSpline", verbose = FALSE)
        ))
        expect_s4_class(resNotame, "MastroExperiment")
    }
    if (requireNamespace("batchCorr", quietly = TRUE)) {
        resClust <- suppressMessages(suppressWarnings(
            correctDrift(
                tiny, method = "clusterDrift",
                clusters = c(2L, 3L), verbose = FALSE
            )
        ))
        expect_s4_class(resClust, "MastroExperiment")
    }
    if (requireNamespace("statTarget", quietly = TRUE)) {
        resRf <- suppressMessages(suppressWarnings(
            correctDrift(
                tiny, method = "qcRFSC", ntree = 30L,
                seed = 3L, verbose = FALSE
            )
        ))
        expect_s4_class(resRf, "MastroExperiment")
    }
    if (requireNamespace("TIGERr", quietly = TRUE)) {
        resTiger <- suppressMessages(suppressWarnings(
            correctDrift(
                tiny, method = "tiger", seed = 3L, verbose = FALSE
            )
        ))
        expect_s4_class(resTiger, "MastroExperiment")
    }
})

## Collects every warning raised by `expr` (message and classes) without
## letting it escape, so tests can assert which warnings were raised.
collectWarnings <- function(expr) {
    seen <- list()
    value <- withCallingHandlers(
        expr,
        warning = function(w) {
            seen[[length(seen) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    list(
        value = value,
        messages = vapply(seen, conditionMessage, character(1)),
        isMastro = vapply(seen, inherits, logical(1), "mastro_warning")
    )
}

test_that("loess recovers a noiseless quadratic trend exactly", {
    ## Known answer. Trend t(x) = 10 + 0.01 * (x - 16)^2 on log2 values,
    ## pooled QCs at x = 1, 6, 11, 16, 21, 26, 31, where t = 12.25, 11, 10.25,
    ## 10, 10.25, 11, 12.25 (median 11). A local quadratic reproduces a
    ## quadratic exactly, so every corrected value is t(x) - (t(x) - 11) = 11.
    inj <- seq_len(31L)
    trend <- 10 + 0.01 * (inj - 16)^2
    logMat <- rbind(F1 = trend, F2 = trend)
    qcAll <- seq(1L, 31L, by = 5L)
    resAll <- collectWarnings(MastroLab:::.driftLoessLog(
        logMat, fitOn = qcAll, injectionOrder = inj, batchVec = rep("B1", 31L)
    ))
    expect_equal(unname(resAll$value$values[1L, ]), rep(11, 31L))
    expect_length(resAll$messages, 0L)
    expect_identical(resAll$value$learned$spanUsed, c(0.75, 0.75))
    expect_identical(resAll$value$learned$degreeUsed, c(2L, 2L))
    expect_identical(resAll$value$learned$nWidenedSpan, 0L)

    ## Same trend with the middle QC (x = 16) left out: x = 16 is then
    ## equidistant from its neighbors (11 and 21; 6 and 26), so with
    ## span = 0.75 (q = 4 of 6) only two QCs keep a positive tricube weight
    ## and the span must be widened there. The six remaining QC values
    ## (10.25, 10.25, 11, 11, 12.25, 12.25) still have median 11. The bound
    ## on the noise gain is switched off here: with it, the local quadratic
    ## is not used across the wider gap (see the noise-gain tests below).
    qcHeld <- setdiff(qcAll, 16L)
    resHeld <- collectWarnings(MastroLab:::.driftLoessLog(
        logMat, fitOn = qcHeld, injectionOrder = inj, batchVec = rep("B1", 31L),
        maxNoiseGain = Inf
    ))
    expect_equal(unname(resHeld$value$values[1L, ]), rep(11, 31L))
    expect_identical(resHeld$value$learned$nLowerDegree, 0L)
    ## The span was widened to keep enough QCs at x = 16: the span
    ## used is recorded next to the one requested, and the one warning
    ## counts both features' fits.
    learned <- resHeld$value$learned
    expect_identical(learned$span, 0.75)
    expect_gt(learned$spanUsed[2L], 0.75)
    expect_identical(learned$degreeUsed, c(2L, 2L))
    expect_identical(learned$nWidenedSpan, 2L)
    expect_length(resHeld$messages, 1L)
    expect_true(all(resHeld$isMastro))
    expect_match(resHeld$messages, "2 of 2 feature-batch fits", fixed = TRUE)
    expect_match(resHeld$messages, "wider span", fixed = TRUE)
})

test_that("loess weights in closed form equal those of stats::loess", {
    ## Known answer: the fitted value at a position is sum(l_i * y_i), so
    ## fitting the unit vectors with `stats::loess()` returns the l_i.
    ## `NULL` where `stats::loess()` reports a degenerate fit at some
    ## position (too few QCs with a positive weight); those settings are
    ## never used by the worker and are left out of the comparison.
    byLoess <- function(xObs, xEval, span, degree) {
        cols <- lapply(seq_along(xObs), function(i) {
            y <- numeric(length(xObs))
            y[i] <- 1
            MastroLab:::.loessCurve(xObs, y, xEval, span, degree)
        })
        if (any(vapply(cols, is.null, logical(1L)))) {
            return(NULL)
        }
        do.call(cbind, cols)
    }
    nCompared <- 0L
    layouts <- list(
        even = c(1, 17, 33, 49, 65), bunched = c(1, 2, 3, 4, 65),
        seven = c(1, 6, 11, 16, 21, 26, 31), ragged = c(2, 5, 6, 19, 40, 41, 58)
    )
    settings <- list(
        c(0.75, 1), c(0.8, 1), c(1, 1), c(1.2, 1), c(9, 1), c(1, 0),
        c(0.75, 2), c(1, 2), c(1.5, 2)
    )
    for (nm in names(layouts)) {
        xObs <- layouts[[nm]]
        xEval <- seq(min(xObs), max(xObs), length.out = 23L)
        for (st in settings) {
            deg <- as.integer(st[2L])
            if (length(xObs) < 6L && deg == 2L) {
                next
            }
            ref <- byLoess(xObs, xEval, st[1L], deg)
            if (is.null(ref)) {
                next
            }
            nCompared <- nCompared + 1L
            expect_equal(
                MastroLab:::.loessHatRows(xObs, xEval, st[1L], deg), ref,
                tolerance = 1e-7, ignore_attr = TRUE,
                info = paste(nm, st[1L], deg)
            )
        }
    }
    expect_gte(nCompared, 20L)
    ## Interpolating fits have a noise gain of at most 1; a line through
    ## QCs on one side of a sample does not. Five QCs at 1, 2, 3, 4 and 65,
    ## span 0.8 (the 3 nearest QCs keep a positive weight): at injection 33
    ## these are 2, 3 and 4, a line extended by 29 injections.
    expect_lte(
        MastroLab:::.loessNoiseGain(c(1, 17, 33, 49, 65), 1:65, 0.8, 1L), 1
    )
    expect_gt(
        MastroLab:::.loessNoiseGain(c(1, 2, 3, 4, 65), 1:65, 0.8, 1L), 100
    )
})

test_that("loess bounds the noise gain where QCs do not bracket samples", {
    ## QCs bunched at the start of a run of 65 injections and one at the
    ## end; no drift, QC values with small errors. Without the bound a line
    ## through neighboring QCs is extended over half the run.
    inj <- seq_len(65L)
    qc <- c(1L, 2L, 3L, 4L, 65L)
    logMat <- rbind(F1 = rep(10, 65L), F2 = rep(12, 65L))
    logMat[1L, qc] <- 10 + c(0.10, -0.15, 0.05, 0.20, 0)
    logMat[2L, qc] <- 12 + c(-0.20, 0.10, 0.15, -0.05, 0.10)
    study <- setdiff(inj, qc)
    run <- function(...) {
        collectWarnings(MastroLab:::.driftLoessLog(
            logMat, fitOn = qc, injectionOrder = inj,
            batchVec = rep("B1", 65L), ...
        ))
    }
    removed <- function(res) {
        max(abs(res$value$values[, study] - logMat[, study]))
    }
    guarded <- run()
    free <- run(maxNoiseGain = Inf)
    ## The QC errors are at most 0.2: the bounded curve stays within them,
    ## the unbounded one removes a "trend" of several log2 units.
    expect_lt(removed(guarded), 0.2)
    expect_gt(removed(free), 2)
    learned <- guarded$value$learned
    expect_identical(learned$maxNoiseGain, 1)
    expect_lte(learned$noiseGainUsed[2L], 1 + 1e-8)
    expect_identical(learned$nSupportAdjusted, 2L)
    expect_identical(learned$degreeUsed, c(1L, 1L))
    expect_gt(learned$spanUsed[1L], 1)
    expect_gt(free$value$learned$noiseGainUsed[2L], 100)
    expect_identical(free$value$learned$nSupportAdjusted, 0L)
    ## One classed warning; only the bounded run names the reason.
    expect_length(guarded$messages, 1L)
    expect_true(all(guarded$isMastro))
    expect_match(guarded$messages, "to keep the noise gain", fixed = TRUE)
    expect_match(guarded$messages, "2 of 2 fits", fixed = TRUE)
    ## It says where the QCs are missing: injections 5 to 64.
    expect_match(
        guarded$messages,
        "60 injection(s) in batch \"B1\" (injection order 5 to 64)",
        fixed = TRUE
    )
    expect_no_match(free$messages, "to keep the noise gain", fixed = TRUE)

    ## Evenly spaced QCs: the bound changes nothing.
    even <- c(1L, 17L, 33L, 49L, 65L)
    flat <- rbind(F1 = rep(10, 65L), F2 = rep(12, 65L))
    flat[1L, even] <- 10 + c(0.10, -0.15, 0.05, 0.20, 0)
    runEven <- function(...) {
        suppressWarnings(MastroLab:::.driftLoessLog(
            flat, fitOn = even, injectionOrder = inj,
            batchVec = rep("B1", 65L), ...
        ))
    }
    expect_identical(runEven()$values, runEven(maxNoiseGain = Inf)$values)
    expect_identical(runEven()$learned$nSupportAdjusted, 0L)

    ## Six QCs or more with a long stretch without one: the degree is
    ## lowered although the QC count allows degree 2, and the warning says
    ## so without blaming the number of QCs.
    gap <- c(1L, 8L, 15L, 22L, 29L, 36L, 65L)
    wide <- rbind(F1 = rep(10, 65L))
    wide[1L, gap] <- 10 + c(0.1, -0.1, 0.05, 0, 0.1, -0.05, 0)
    resGap <- collectWarnings(MastroLab:::.driftLoessLog(
        wide, fitOn = gap, injectionOrder = inj, batchVec = rep("B1", 65L)
    ))
    expect_identical(resGap$value$learned$degreeUsed, c(1L, 1L))
    expect_identical(resGap$value$learned$nSupportAdjusted, 1L)
    expect_length(resGap$messages, 1L)
    expect_match(resGap$messages, "did not use the requested degree")
    expect_no_match(resGap$messages, "fewer than 6", fixed = TRUE)

    ## A bound below 1 cannot always be reached (a straight line through
    ## n QCs has a gain of up to about 4 / n at the ends), so it is refused.
    expect_error(run(maxNoiseGain = 0.5), class = "mastro_error")
    expect_error(run(maxNoiseGain = c(1, 2)), class = "mastro_error")
})

test_that("the longest stretch without a QC is found in run order", {
    gapOf <- function(qc, ord) {
        MastroLab:::.longestQCGap(ord %in% qc, ord, "B1")
    }
    ## In the middle, before the first QC, after the last QC, in any column
    ## order, and none at all.
    middle <- list(n = 4L, from = 5L, to = 8L, batch = "B1")
    expect_identical(gapOf(c(1L, 4L, 9L), 1:10), middle)
    expect_identical(gapOf(c(1L, 4L, 9L), c(10:6, 1:5)), middle)
    expect_identical(
        gapOf(c(6L, 8L), 1:9)[1:3], list(n = 5L, from = 1L, to = 5L)
    )
    expect_identical(
        gapOf(c(1L, 3L), 1:9)[1:3], list(n = 6L, from = 4L, to = 9L)
    )
    expect_null(gapOf(1:4, 1:4))
    ## Injection numbers need not be consecutive: injections are counted.
    expect_identical(
        gapOf(c(10L, 40L), c(10L, 20L, 30L, 40L))[1:3],
        list(n = 2L, from = 20L, to = 30L)
    )
    ## The longest over the batches is kept.
    a <- list(n = 3L, batch = "A")
    b <- list(n = 5L, batch = "B")
    expect_identical(MastroLab:::.longerQCGap(NULL, a), a)
    expect_identical(MastroLab:::.longerQCGap(a, b), b)
    expect_identical(MastroLab:::.longerQCGap(b, a), b)
    expect_identical(MastroLab:::.longerQCGap(b, NULL), b)
})

test_that("the planned loess fit always reaches the noise-gain bound", {
    ## Property: for any 3 to 20 QC positions, requested span and degree,
    ## the planned fit has a noise gain at or below the bound at every
    ## injection between the first and the last QC. (The straight line
    ## through all QCs, which wide spans approach, never exceeds 1 there.)
    withr::local_seed(1222L)
    for (i in seq_len(300L)) {
        n <- sample(3:20, 1L)
        xObs <- sort(sample(seq_len(sample(c(30L, 80L, 150L, 400L), 1L)), n))
        span <- sample(c(0.4, 0.75, 1), 1L)
        degree <- sample(1:2, 1L)
        xEval <- seq(min(xObs), max(xObs))
        for (bound in c(1, 2)) {
            plan <- MastroLab:::.planLoessFit(xObs, xEval, span, degree, bound)
            expect_lte(plan$noiseGain, bound * (1 + 1e-8))
            expect_equal(
                plan$noiseGain,
                MastroLab:::.loessNoiseGain(
                    xObs, xEval, plan$span, plan$degree
                )
            )
        }
    }
})

test_that("correctDrift passes maxNoiseGain to loess and records it", {
    skipIfFastTests()
    ex <- exampleData()
    off <- suppressWarnings(
        correctDrift(ex, "loess", maxNoiseGain = Inf, verbose = FALSE)
    )
    recs <- provenance(off, asList = TRUE)
    byMode <- recs[[length(recs)]]$learned
    for (mode in names(byMode)) {
        expect_identical(byMode[[mode]]$maxNoiseGain, Inf, info = mode)
        expect_identical(byMode[[mode]]$nSupportAdjusted, 0L, info = mode)
    }
    on <- suppressWarnings(correctDrift(ex, "loess", verbose = FALSE))
    recs <- provenance(on, asList = TRUE)
    byMode <- recs[[length(recs)]]$learned
    for (mode in names(byMode)) {
        expect_identical(byMode[[mode]]$maxNoiseGain, 1, info = mode)
        expect_lte(byMode[[mode]]$noiseGainUsed[2L], 1 + 1e-8)
    }
})

test_that("loess records the span it used and counts widened fits", {
    skipIfFastTests()
    ## Span widening check: 13 QCs (every 5th of 61 injections), span 0.3,
    ## degree 1: q = floor(13 * 0.3) = 3 neighbors leave fewer than 2
    ## positively weighted QCs where an injection is equidistant from two,
    ## so the worker uses q = 4 (span 4 / 13).
    x <- seq_len(61L)
    isQC <- (x - 1L) %% 5L == 0L
    y <- rbind(F1 = 10 + 0.6 * sin(x / 15))
    got <- collectWarnings(MastroLab:::.driftLoessLog(
        y, fitOn = which(isQC), injectionOrder = x, span = 0.3, degree = 1L
    ))
    expect_identical(got$value$learned$span, 0.3)
    expect_equal(got$value$learned$spanUsed, rep(4 / 13, 2L))
    expect_identical(got$value$learned$nWidenedSpan, 1L)
    expect_length(got$messages, 1L)
    expect_match(got$messages, "wider span", fixed = TRUE)
    ## 3 QCs per batch, so degree 1 and the whole batch (span 4 / 3) in
    ## every fit, recorded per ion mode.
    ex <- suppressWarnings(
        correctDrift(threeQCExampleData(), "loess", verbose = FALSE)
    )
    recs <- provenance(ex, asList = TRUE)
    byMode <- recs[[length(recs)]]$learned
    for (mode in names(byMode)) {
        expect_equal(byMode[[mode]]$spanUsed, rep(4 / 3, 2L), info = mode)
        expect_identical(byMode[[mode]]$degreeUsed, c(1L, 1L), info = mode)
        expect_identical(byMode[[mode]]$span, 0.75, info = mode)
    }
})

test_that("loess never blows up at positions equidistant from QCs", {
    skipIfFastTests()
    ## Property: n = 4..10 regularly spaced QCs, each interior QC left out in
    ## turn, QC values N(15, 0.2). The correction at the left-out position
    ## must stay within the range of the deviations of the fitted QC values
    ## from their median when the local fit is linear (a local linear fit at
    ## a point with symmetric neighbors is a weighted mean of QC values).
    ## A local quadratic through four symmetric neighbors equals
    ## (4 * mean(inner pair) - mean(outer pair)) / 3, which can leave that
    ## range by at most one third of it; solving the weighted least squares
    ## by hand for every configuration below gives negative weights summing
    ## to at most 1/3, so the bound for degree 2 is the range widened by a
    ## third on each side.
    withr::local_seed(20261123L)
    allMsgs <- character()
    for (n in 4:10) {
        ordQC <- seq(1, by = 7, length.out = n)
        ordAll <- seq_len(max(ordQC))
        for (held in 2:(n - 1L)) {
            for (rep in seq_len(20L)) {
                y <- stats::rnorm(n, 15, 0.2)
                got <- collectWarnings(MastroLab:::.fitSingleLoessRow(
                    y[-held], ordQC[-held], ordAll, span = 0.75, degree = 2L
                ))
                allMsgs <- c(allMsgs, got$messages)
                qcDev <- range(y[-held] - stats::median(y[-held]))
                slack <- if (identical(got$value$degree, 2L)) {
                    diff(qcDev) / 3
                } else {
                    0
                }
                atHeld <- got$value$dev[ordAll == ordQC[held]]
                expect_gte(atHeld, qcDev[1L] - slack - 1e-9)
                expect_lte(atHeld, qcDev[2L] + slack + 1e-9)
                ## A correction is made: with three or more QCs left, the fit
                ## never falls back to "no trend removed" (a zero correction
                ## would meet the bounds above trivially), and the curve is not
                ## flat. (At the left-out position itself a local line can
                ## equal the median of the QC values: with two symmetric
                ## neighbors it is their mean.)
                expect_false(is.na(got$value$degree))
                expect_gt(diff(range(got$value$dev)), 0)
            }
        }
    }
    ## No numerical warning from `stats::loess` reaches the caller.
    expect_length(allMsgs, 0L)
})

test_that("loess reports degree fallbacks once, in one classed warning", {
    ## Five QCs per batch support a local linear fit only (fewer than six
    ## observed QC values), so both features fall back from degree 2 to 1.
    inj <- seq_len(21L)
    qcIdx <- seq(1L, 21L, by = 5L)
    withr::local_seed(4L)
    logMat <- matrix(
        stats::rnorm(42L, 12, 0.1), nrow = 2L,
        dimnames = list(c("F1", "F2"), paste0("S", inj))
    )
    logMat["F2", c(6L, 11L, 16L)] <- NA_real_
    got <- collectWarnings(MastroLab:::.driftLoessLog(
        logMat, fitOn = qcIdx, injectionOrder = inj, batchVec = rep("B1", 21L)
    ))
    expect_length(got$messages, 1L)
    expect_true(all(got$isMastro))
    expect_match(got$messages, "degree 1")
    ## F1: 5 QC values -> degree 1. F2: 2 QC values -> no trend removed.
    expect_identical(got$value$learned$nLowerDegree, 1L)
    expect_identical(got$value$learned$nNoTrend, 1L)
    expect_equal(
        got$value$values["F2", ], logMat["F2", ], ignore_attr = TRUE
    )
    expect_warning(
        MastroLab:::.driftLoessLog(
            logMat, fitOn = qcIdx, injectionOrder = inj,
            batchVec = rep("B1", 21L)
        ),
        class = "mastro_warning_requirement"
    )
})

test_that("drift workers report batches they cannot correct", {
    skipIfFastTests()
    ## Two batches of 12 injections; batch B1 has 7 QCs, batch B2 only 1.
    inj <- seq_len(24L)
    batchVec <- rep(c("B1", "B2"), each = 12L)
    qcIdx <- c(1L, 3L, 5L, 7L, 9L, 11L, 12L, 18L)
    withr::local_seed(8L)
    logMat <- matrix(
        stats::rnorm(72L, 12, 0.1), nrow = 3L,
        dimnames = list(paste0("F", 1:3), paste0("S", inj))
    )
    for (w in c(".driftLinearLog", ".driftLoessLog", ".driftTGAMLog")) {
        worker <- getFromNamespace(w, "MastroLab")
        got <- collectWarnings(worker(
            logMat, fitOn = qcIdx, injectionOrder = inj, batchVec = batchVec
        ))
        expect_true(any(grepl("B2", got$messages)), info = w)
        expect_true(all(got$isMastro), info = w)
        expect_identical(
            got$value$learned$uncorrectedBatches, c(B2 = 1L), info = w
        )
        ## The uncorrected batch keeps its input values.
        expect_identical(got$value$values[, 13:24], logMat[, 13:24], info = w)
        expect_warning(
            worker(
                logMat, fitOn = qcIdx, injectionOrder = inj,
                batchVec = batchVec
            ),
            class = "mastro_warning_requirement"
        )
        ## No batch can be corrected: refuse instead of returning the input.
        expect_error(
            worker(
                logMat, fitOn = c(1L, 18L), injectionOrder = inj,
                batchVec = batchVec
            ),
            class = "mastro_error_requirement"
        )
    }
})

## Small linear-scale run for the backend tests: 6 features x 24 injections
## with a mild downward drift, pooled QCs every fourth injection plus the last
## one, QC columns named without "QC" and one study sample named with "qc".
makeDriftRun <- function() {
    withr::local_seed(11L)
    nS <- 24L
    inj <- seq_len(nS)
    level <- c(14.2, 11.6, 15.4, 12, 13, 10)
    logMat <- outer(level, rep(1, nS)) - outer(rep(0.02, 6L), inj) +
        matrix(stats::rnorm(6L * nS, 0, 0.1), nrow = 6L)
    qcIdx <- c(1L, 5L, 9L, 13L, 17L, 21L, 24L)
    sNames <- sprintf("S%02d", inj)
    sNames[qcIdx] <- sprintf("REF%02d", seq_along(qcIdx))
    sNames[3L] <- "S_qc_rerun"
    dimnames(logMat) <- list(paste0("M", seq_len(6L)), sNames)
    list(values = 2^logMat, inj = inj, qcIdx = qcIdx)
}

## The drift run with injection 2 turned into a blank (1% of the signal), so
## backend comparisons also cover a non-study, non-QC sample.
makeDriftRunWithBlank <- function() {
    run <- makeDriftRun()
    run$values[, 2L] <- run$values[, 2L] * 0.01
    colnames(run$values)[2L] <- "BLK01"
    run
}

quietBackend <- function(expr) {
    out <- NULL
    utils::capture.output(out <- suppressMessages(expr))
    out
}

## Direct `statTarget::shiftCor()` call the way its manual describes: QC
## samples named "QC...", class NA for QCs, files in the working directory.
directStatTarget <- function(values, qcIdx, inj, ntree, seed) {
    tmpDir <- withr::local_tempdir()
    withr::local_dir(tmpDir)
    isQC <- seq_len(ncol(values)) %in% qcIdx
    sNames <- ifelse(isQC, paste0("QC", inj), paste0("sample", inj))
    pheno <- data.frame(
        sample = sNames, batch = 1L,
        class = ifelse(isQC, NA_integer_, 1L), order = inj
    )
    prof <- cbind(name = rownames(values), as.data.frame(values))
    colnames(prof)[-1L] <- sNames
    utils::write.csv(pheno, "pheno.csv", row.names = FALSE)
    utils::write.csv(prof, "profile.csv", row.names = FALSE)
    quietBackend(withr::with_seed(seed, suppressWarnings(statTarget::shiftCor(
        samPeno = "pheno.csv", samFile = "profile.csv",
        MLmethod = "QCRFSC", ntree = ntree, coCV = 10000
    ))))
    res <- utils::read.csv(
        "statTarget/shiftCor/After_shiftCor/shift_all_cor.csv",
        row.names = 1L, check.names = FALSE
    )
    out <- vapply(
        res[rownames(values), sNames], as.numeric, numeric(nrow(values))
    )
    dimnames(out) <- dimnames(values)
    out
}

test_that("QC-RFSC honors fitOn, not sample names, and keeps levels", {
    skipIfFastTests()
    skip_if_not_installed("statTarget")
    ## (Injection 2 is a blank, so the comparison covers a non-QC,
    ## non-study sample too.)
    run <- makeDriftRunWithBlank()
    rfsc <- function(values, fitOn) {
        quietBackend(withr::with_seed(5L, MastroLab:::.driftQCRFSC(
            values, fitOn = fitOn, ntree = 30L, injectionOrder = run$inj
        )))$values
    }
    wdBefore <- getwd()
    full <- rfsc(run$values, run$qcIdx)

    ## Backend equality: the worker equals a direct statTarget call (QCs
    ## named "QC...") rescaled from statTarget's constant 1000 to each
    ## feature's median over the fitting samples.
    direct <- directStatTarget(run$values, run$qcIdx, run$inj, 30L, 5L)
    fitMed <- apply(run$values[, run$qcIdx], 1L, stats::median)
    expect_equal(full, direct * fitMed / 1000, tolerance = 1e-6)

    ## Each feature keeps its level: the QC median after correction is the
    ## QC median before it, up to the forest's fitting error.
    medAfter <- apply(full[, run$qcIdx], 1L, stats::median)
    expect_equal(medAfter, fitMed, tolerance = 0.1)

    ## `fitOn` is honored: fitting on the first and last QC only differs.
    ## (randomForest warns that two QC values are few for a regression.)
    ends <- suppressWarnings(rfsc(run$values, run$qcIdx[c(1L, 7L)]))
    expect_gt(max(abs(log2(ends) - log2(full))), 0.01)

    ## A held-out QC is not in the training set: scaling it by 3 leaves every
    ## other sample unchanged and its own correction factor unchanged.
    held <- run$qcIdx[3L]
    fitHeld <- setdiff(run$qcIdx, held)
    pert <- run$values
    pert[, held] <- pert[, held] * 3
    outA <- rfsc(run$values, fitHeld)
    outB <- rfsc(pert, fitHeld)
    ## (statTarget writes its result to a file with 7 significant digits.)
    expect_equal(outB[, -held], outA[, -held])
    expect_equal(
        outB[, held] / pert[, held], outA[, held] / run$values[, held],
        tolerance = 1e-6
    )

    ## A study sample with "qc" in its name is not treated as a QC.
    pertStudy <- run$values
    pertStudy[, "S_qc_rerun"] <- pertStudy[, "S_qc_rerun"] * 3
    outC <- rfsc(pertStudy, run$qcIdx)
    expect_equal(outC[, -3L], full[, -3L])

    ## statTarget's own requirements are checked up front and refused,
    ## and the working directory is restored in every case.
    expect_error(
        rfsc(run$values, run$qcIdx[-1L]), class = "mastro_error_requirement"
    )
    expect_error(
        rfsc(run$values, run$qcIdx[-7L]), class = "mastro_error_requirement"
    )
    expect_error(
        rfsc(run$values[1L, , drop = FALSE], run$qcIdx),
        class = "mastro_error_requirement"
    )
    expect_identical(getwd(), wdBefore)
})

test_that("correctDrift qcRFSC works with qcSamples of arbitrary names", {
    skip_if_not_installed("statTarget")
    run <- makeDriftRun()
    cd <- data.frame(
        sampleType = "study", injectionOrder = run$inj, batch = "B1",
        row.names = colnames(run$values)
    )
    obj <- MastroExperiment(
        assays = list(raw = run$values), colData = cd, scale = "linear",
        verbose = FALSE
    )
    res <- quietBackend(correctDrift(
        obj, method = "qcRFSC", ntree = 30L, seed = 5L,
        qcSamples = colnames(run$values)[run$qcIdx], verbose = FALSE
    ))
    direct <- directStatTarget(run$values, run$qcIdx, run$inj, 30L, 5L)
    fitMed <- apply(run$values[, run$qcIdx], 1L, stats::median)
    expect_equal(
        SummarizedExperiment::assay(res, "driftCorrected"),
        direct * fitMed / 1000, tolerance = 1e-6
    )
})

## TIGERr trains its forests in a parallel cluster it creates itself, so a
## seed set in this session does not make it reproducible. For exact
## comparisons the tests give that cluster fixed random-number streams.
withSeededCluster <- function(code) {
    realMake <- parallel::makeCluster
    testthat::with_mocked_bindings(
        code,
        makeCluster = function(...) {
            cl <- realMake(...)
            parallel::clusterSetRNGStream(cl, 99L)
            cl
        },
        .package = "parallel"
    )
}

test_that("TIGER corrects every sample from the fitOn samples only", {
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    run <- makeDriftRunWithBlank()
    tiger <- function(values, fitOn) {
        withr::with_seed(99L, quietBackend(MastroLab:::.driftTiger(
            values, fitOn = fitOn, injectionOrder = run$inj
        )))$values
    }
    full <- tiger(run$values, run$qcIdx)

    ## Backend agreement: matches a direct TIGERr call within random-forest
    ## Monte Carlo tolerance while staying natively deterministic under a seed.
    dfAll <- data.frame(
        sampleID = colnames(run$values), sampleType = "QC",
        injectionOrder = run$inj, batchID = "1", t(run$values),
        stringsAsFactors = FALSE
    )
    feats <- rownames(run$values)
    direct <- withSeededCluster(quietBackend({
        sel <- TIGERr::select_variable(
            train_num = dfAll[run$qcIdx, feats], selectVar_corType = "cor",
            selectVar_corMethod = "pearson"
        )
        TIGERr::run_TIGER(
            test_samples = dfAll, train_samples = dfAll[run$qcIdx, ],
            col_sampleID = "sampleID", col_sampleType = "sampleType",
            col_batchID = "batchID", col_order = "injectionOrder",
            selectVar_external = sel
        )
    }))
    dirMat <- t(as.matrix(direct[, feats]))
    ## Separate random streams (in-process vs PSOCK cluster) show ~0.004-0.006
    ## log2 Monte Carlo spread on this fixture; 0.02 (~4x noise) guards against
    ## systematic divergence without flaking on RF sampling variation.
    expect_lt(max(abs(log2(full / dirMat))), 0.02)

    ## QC columns are corrected too (not copied unchanged), so
    ## the QC RSD of the corrected values is below the QC RSD of the input.
    rsd <- function(m) stats::median(apply(m, 1L, stats::sd) / rowMeans(m))
    expect_false(isTRUE(all.equal(full[, run$qcIdx], run$values[, run$qcIdx])))
    expect_lt(rsd(full[, run$qcIdx]), rsd(run$values[, run$qcIdx]))

    ## A held-out QC is a test sample; scaling it by 3 must not change
    ## what is applied to any other sample (exact bit-identity under one seed).
    held <- run$qcIdx[3L]
    fitHeld <- setdiff(run$qcIdx, held)
    pert <- run$values
    pert[, held] <- pert[, held] * 3
    outA <- tiger(run$values, fitHeld)
    outB <- tiger(pert, fitHeld)
    expect_identical(outB[, -held], outA[, -held])
})

test_that("TIGER leaves batches with too few QCs as input and warns", {
    skipIfFastTests()
    skip_if_not_installed("TIGERr")
    run <- makeDriftRun()
    batchVec <- rep(c("B1", "B2"), each = 12L)
    ## Batch B2 holds one fitting sample only: it is left as input with a
    ## classed warning.
    fitOne <- c(1L, 5L, 9L, 12L, 17L)
    expect_warning(
        res <- quietBackend(MastroLab:::.driftTiger(
            run$values, fitOn = fitOne, injectionOrder = run$inj,
            batchVec = batchVec
        )),
        class = "mastro_warning_requirement"
    )
    expect_identical(res$values[, 13:24], run$values[, 13:24])
    expect_identical(res$learned$uncorrectedBatches, c(B2 = 1L))
    expect_error(
        MastroLab:::.driftTiger(
            run$values, fitOn = c(1L, 17L), injectionOrder = run$inj,
            batchVec = batchVec
        ),
        class = "mastro_error_requirement"
    )
})


test_that("QC-RSC equals pmp and keeps values it cannot correct", {
    skipIfFastTests()
    skip_if_not_installed("pmp")
    run <- makeDriftRunWithBlank()
    classes <- ifelse(seq_len(24L) %in% run$qcIdx, "QC", "Sample")
    direct <- function(values) {
        as.matrix(pmp::QCRSC(
            df = values, order = run$inj, batch = rep("B1", 24L),
            classes = classes, spar = 0, log = TRUE, minQC = 4L,
            qc_label = "QC"
        ))
    }
    ## pmp multiplies by each feature's median over every sample it gets;
    ## the worker takes the level from `fitOn` samples only, so its values
    ## equal pmp's times, per feature, the median over the QCs divided by the
    ## median over all samples.
    rowMed <- function(m) apply(m, 1L, stats::median, na.rm = TRUE)
    relevel <- function(values) {
        rowMed(values[, run$qcIdx]) / rowMed(values)
    }
    res <- MastroLab:::.driftQCRSC(
        run$values, fitOn = run$qcIdx, injectionOrder = run$inj,
        batchVec = rep("B1", 24L)
    )
    expect_equal(
        res$values, direct(run$values) * relevel(run$values),
        ignore_attr = TRUE
    )
    expect_equal(
        res$learned$fitMedian, rowMed(run$values[, run$qcIdx]),
        ignore_attr = TRUE
    )
    ## The QCs' median is the level: corrected QCs keep it.
    expect_equal(
        rowMed(res$values[, run$qcIdx]), rowMed(run$values[, run$qcIdx]),
        tolerance = 0.05
    )
    expect_identical(res$learned$nFeatureBatchesUncorrected, 0L)
    ## The worker divides by pmp's fitted curve and multiplies by the
    ## `fitOn` level itself, so a sample outside `fitOn` changes no other
    ## sample's value, bit for bit.
    withr::local_seed(1L)
    wide <- matrix(exp(stats::rnorm(200L * 24L, 8)), 200L, 24L)
    rsc <- function(v) {
        suppressMessages(MastroLab:::.driftQCRSC(
            v, fitOn = run$qcIdx, injectionOrder = run$inj,
            batchVec = rep("B1", 24L)
        ))$values
    }
    moved <- wide
    out1 <- setdiff(seq_len(24L), run$qcIdx)[1L]
    moved[, out1] <- moved[, out1] * 16
    expect_identical(rsc(moved)[, -out1], rsc(wide)[, -out1])

    ## Feature M1 loses 4 of its 7 QC values: 3 observed < minQC = 4. pmp
    ## returns NA for all 24 injections of M1 (20 of them observed); the
    ## worker gives M1 its input values back and says so.
    gappy <- run$values
    gappy["M1", run$qcIdx[1:4]] <- NA_real_
    expect_true(all(is.na(direct(gappy)[1L, ])))
    expect_warning(
        resGap <- MastroLab:::.driftQCRSC(
            gappy, fitOn = run$qcIdx, injectionOrder = run$inj,
            batchVec = rep("B1", 24L)
        ),
        class = "mastro_warning_requirement"
    )
    expect_identical(resGap$values["M1", ], gappy["M1", ])
    expect_identical(sum(is.na(resGap$values)), 4L)
    expect_identical(resGap$learned$nFeatureBatchesUncorrected, 1L)
    expect_equal(
        resGap$values[-1L, ], (direct(gappy) * relevel(gappy))[-1L, ],
        ignore_attr = TRUE
    )
})

test_that("notameSpline equals notame and reports skipped batches", {
    skipIfFastTests()
    skip_if_not_installed("notame")
    run <- makeDriftRunWithBlank()
    isQC <- seq_len(24L) %in% run$qcIdx
    seTmp <- SummarizedExperiment::SummarizedExperiment(
        assays = list(exprs = run$values),
        rowData = S4Vectors::DataFrame(
            Feature_ID = rownames(run$values),
            row.names = rownames(run$values)
        ),
        colData = S4Vectors::DataFrame(
            Injection_order = run$inj, QC = ifelse(isQC, "QC", "Sample")
        )
    )
    ## On a serial backend, as the worker runs it.
    direct <- MastroLab:::.withSerialBiocParallel(suppressMessages(
        notame::correct_drift(
            seTmp, check_quality = FALSE, assay.type = "exprs",
            name = "corrected"
        )
    ))
    res <- suppressMessages(MastroLab:::.driftNotameSpline(
        run$values, fitOn = run$qcIdx, checkQuality = FALSE,
        injectionOrder = run$inj
    ))
    expect_equal(
        res$values,
        as.matrix(SummarizedExperiment::assay(direct, "corrected")),
        ignore_attr = TRUE
    )
    expect_gt(max(abs(log2(res$values) - log2(run$values))), 0.01)

    ## Second batch with three QCs: left unchanged, with a classed warning.
    batchVec <- rep(c("B1", "B2"), each = 12L)
    fitTwo <- c(1L, 4L, 7L, 9L, 12L, 13L, 18L, 24L)
    expect_warning(
        resTwo <- suppressMessages(MastroLab:::.driftNotameSpline(
            run$values, fitOn = fitTwo, injectionOrder = run$inj,
            batchVec = batchVec
        )),
        class = "mastro_warning_requirement"
    )
    expect_identical(resTwo$values[, 13:24], run$values[, 13:24])
    expect_identical(resTwo$learned$uncorrectedBatches, c(B2 = 3L))

    ## Three QCs per batch: the verb refuses instead of recording an
    ## uncorrected layer as drift-corrected.
    expect_error(
        correctDrift(
            threeQCExampleData(), method = "notameSpline", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
})

test_that("clusterDrift equals batchCorr and checks its requirements", {
    skipIfFastTests()
    skip_if_not_installed("batchCorr")
    run <- makeDriftRunWithBlank()
    isQC <- seq_len(24L) %in% run$qcIdx
    ## On a serial backend, as the worker runs it.
    direct <- MastroLab:::.withSerialBiocParallel(suppressMessages(
        batchCorr::correctDrift(
            peakTable = t(run$values), injections = run$inj,
            sampleGroups = ifelse(isQC, "QC", "Sample"), QCID = "QC",
            modelNames = c("EII", "VII", "EEI", "VEI", "VVI", "VVE", "VEE"),
            G = 2:3, CVlimit = Inf, report = FALSE
        )
    ))
    cluster <- function(values, fitOn, ...) {
        suppressMessages(MastroLab:::.driftCluster(
            values, fitOn = fitOn, clusters = 2:3,
            injectionOrder = run$inj, ...
        ))
    }
    res <- cluster(run$values, run$qcIdx)
    expect_equal(res$values, t(direct$TestFeatsCorr), ignore_attr = TRUE)
    expect_gt(max(abs(log2(res$values) - log2(run$values))), 0.01)

    ## A sample injected before the first QC of a batch (batchCorr: "Batch
    ## injections outside of QCs") and a single feature (batchCorr: "argument
    ## is of length zero") are refused before the backend is called.
    expect_error(
        cluster(run$values, run$qcIdx[-1L]),
        class = "mastro_error_requirement"
    )
    expect_error(
        cluster(run$values[1L, , drop = FALSE], run$qcIdx),
        class = "mastro_error_requirement"
    )
    ## Two QCs in every batch (batchCorr needs three): nothing can be
    ## corrected, so refuse.
    expect_error(
        cluster(
            run$values, c(1L, 12L, 13L, 24L),
            batchVec = rep(c("B1", "B2"), each = 12L)
        ),
        class = "mastro_error_requirement"
    )
    ## The default simulation injects a blank before the first QC.
    sim <- simulateMetabolomics(
        nFeatures = 12L, nSamplesPerGroup = 10L, qcEvery = 3L,
        mnarRate = 0, marRate = 0, seed = 21L
    )
    expect_error(
        correctDrift(sim, method = "clusterDrift", verbose = FALSE),
        class = "mastro_error_requirement"
    )
})

## notame and batchCorr call `BiocParallel::bplapply()` on the registered
## default backend, which on a many-core machine can fork one worker per
## core for every fit (30 here). MastroLab parallelizes only through the
## `BPPARAM` of the assessment functions.
restoreRegistry <- function(saved) {
    for (p in rev(saved)) {
        BiocParallel::register(p, default = TRUE)
    }
}

test_that("notame and batchCorr fits run serially with registry preserved", {
    skipIfFastTests()
    skip_if_not_installed("notame")
    skip_if_not_installed("batchCorr")
    saved <- BiocParallel::registered()
    withr::defer(restoreRegistry(saved))
    BiocParallel::register(BiocParallel::MulticoreParam(2L))
    userRegistry <- BiocParallel::registered()
    seen <- character()
    realBplapply <- BiocParallel::bplapply
    spyBplapply <- function(...) {
        param <- list(...)[["BPPARAM"]]
        if (is.null(param)) {
            param <- BiocParallel::bpparam()
        }
        seen <<- c(seen, class(param)[1L])
        realBplapply(...)
    }
    run <- makeDriftRun()
    fits <- function() {
        list(
            notame = quietBackend(MastroLab:::.driftNotameSpline(
                run$values, fitOn = run$qcIdx, injectionOrder = run$inj
            ))$values,
            cluster = quietBackend(MastroLab:::.driftCluster(
                run$values, fitOn = run$qcIdx, clusters = 2:3,
                injectionOrder = run$inj
            ))$values
        )
    }
    underUserDefault <- testthat::with_mocked_bindings(
        fits(), bplapply = spyBplapply, .package = "BiocParallel"
    )
    expect_gte(length(seen), 2L)
    expect_true(all(seen == "SerialParam"))
    expect_identical(BiocParallel::registered(), userRegistry)
    ## The values are those of a run with a serial default registered.
    BiocParallel::register(BiocParallel::SerialParam())
    expect_identical(underUserDefault, fits())

    ## The user's registry comes back after a backend error too.
    restoreRegistry(userRegistry)
    expect_error(MastroLab:::.withSerialBiocParallel(stop("backend failed")))
    expect_identical(BiocParallel::registered(), userRegistry)
})

test_that("backend errors come back as mastro_error_backend", {
    err <- tryCatch(
        MastroLab:::.callBackend("somePkg", "someMethod", stop("raw {boom}")),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_backend")
    expect_match(conditionMessage(err), "somePkg")
    expect_match(conditionMessage(err), "raw {boom}", fixed = TRUE)
    ## MastroLab's own refusals pass through with their class.
    expect_error(
        MastroLab:::.callBackend(
            "somePkg", "someMethod",
            MastroLab:::.mastroAbort("no", class = "mastro_error_requirement")
        ),
        class = "mastro_error_requirement"
    )
    expect_identical(MastroLab:::.callBackend("p", "m", 1 + 1), 2)
})

test_that("drift workers learn from fitOn and apply to all", {
    skipIfFastTests()
    run <- makeDriftRunWithBlank()
    logMat <- log2(run$values)

    ## Linear, by hand: for M1, least squares of the QC log2 values on the QC
    ## injection orders gives intercept a and slope b; every injection is
    ## corrected to y - (a + b * x) + mean(y of the QCs).
    resLin <- MastroLab:::.driftLinearLog(
        logMat, fitOn = run$qcIdx, injectionOrder = run$inj
    )
    xQC <- run$inj[run$qcIdx]
    yQC <- logMat["M1", run$qcIdx]
    slope <- sum((xQC - mean(xQC)) * (yQC - mean(yQC))) /
        sum((xQC - mean(xQC))^2)
    intercept <- mean(yQC) - slope * mean(xQC)
    byHand <- logMat["M1", ] - (intercept + slope * run$inj) + mean(yQC)
    expect_equal(resLin$values["M1", ], byHand)

    ## LOESS, by hand: the curve fitted to the QCs alone, evaluated at every
    ## injection, minus the median of the QC values.
    resLoess <- MastroLab:::.driftLoessLog(
        logMat, fitOn = run$qcIdx, injectionOrder = run$inj
    )
    fit <- stats::loess(
        yQC ~ xQC, span = 0.75, degree = 2,
        control = stats::loess.control(surface = "direct")
    )
    curve <- stats::predict(fit, data.frame(xQC = run$inj))
    expect_equal(
        unname(resLoess$values["M1", ]),
        unname(logMat["M1", ] - (curve - stats::median(yQC)))
    )

    ## Samples outside fitOn never change what is applied to other samples.
    pert <- logMat
    nonFit <- setdiff(seq_len(24L), run$qcIdx)
    pert[, nonFit] <- pert[, nonFit] + 1
    for (w in c(".driftLinearLog", ".driftLoessLog", ".driftTGAMLog")) {
        worker <- getFromNamespace(w, "MastroLab")
        base <- worker(logMat, fitOn = run$qcIdx, injectionOrder = run$inj)
        moved <- worker(pert, fitOn = run$qcIdx, injectionOrder = run$inj)
        expect_equal(moved$values - pert, base$values - logMat, info = w)
    }
})

## Out-of-sample scale invariance for drift workers on linear values: doubling
## every sample outside `fitOn` leaves each sample's multiplicative correction
## factor identical. `notameSpline` and `tiger` are tested separately:
## `notameSpline`'s quality gate compares `fitOn` QC dispersion with
## `studyMask` samples (held-out assessment runs exclude held-out QCs and
## blanks via `studyMask`), and `tiger` predicts each sample's relative error
## from correlated predictor features in that sample (held-out sample
## independence is tested separately).
test_that("no drift worker learns from samples outside fitOn", {
    skipIfFastTests()
    run <- makeDriftRunWithBlank()
    nonFit <- setdiff(seq_len(24L), run$qcIdx)
    pert <- run$values
    pert[, nonFit] <- pert[, nonFit] * 2
    workers <- list(
        linear = list(fn = MastroLab:::.driftLinear),
        loess = list(fn = MastroLab:::.driftLoess),
        tGAM = list(fn = MastroLab:::.driftTGAM),
        qcRSC = list(fn = MastroLab:::.driftQCRSC, pkg = "pmp"),
        clusterDrift = list(
            fn = function(...) MastroLab:::.driftCluster(..., clusters = 2:3),
            pkg = "batchCorr"
        ),
        qcRFSC = list(
            fn = function(...) MastroLab:::.driftQCRFSC(..., ntree = 30L),
            pkg = "statTarget"
        )
    )
    expect_setequal(
        c(names(workers), "notameSpline", "tiger", "none"),
        vapply(MastroLab:::.registryEntries("drift"), `[[`, "", "id")
    )
    for (m in names(workers)) {
        pkg <- workers[[m]]$pkg
        if (!is.null(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
            next
        }
        call <- function(values) {
            quietBackend(withr::with_seed(3L, suppressWarnings(
                workers[[m]]$fn(
                    values, fitOn = run$qcIdx, injectionOrder = run$inj,
                    batchVec = rep("B1", 24L)
                )
            )))$values
        }
        ## statTarget passes values through CSV files: equal to 1e-6.
        expect_equal(
            log2(call(pert)) - log2(pert),
            log2(call(run$values)) - log2(run$values),
            tolerance = 1e-6, info = m
        )
    }
})

test_that("correctDrift default equals fitOn = all pooled QCs", {
    skipIfFastTests()
    run <- makeDriftRunWithBlank()
    cd <- data.frame(
        sampleType = "study", injectionOrder = run$inj, batch = "B1",
        row.names = colnames(run$values)
    )
    cd$sampleType[run$qcIdx] <- "pooledQC"
    cd$sampleType[2L] <- "processBlank"
    obj <- MastroExperiment(
        assays = list(raw = run$values), colData = cd, scale = "linear",
        verbose = FALSE
    )
    qcNames <- colnames(run$values)[run$qcIdx]
    methods <- c(
        linear = NA, loess = NA, tGAM = NA, qcRSC = "pmp",
        notameSpline = "notame", clusterDrift = "batchCorr",
        qcRFSC = "statTarget"
    )
    for (m in names(methods)) {
        pkg <- methods[[m]]
        if (!is.na(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
            next
        }
        runVerb <- function(...) {
            out <- quietBackend(suppressWarnings(correctDrift(
                obj, method = m, seed = 7L, verbose = FALSE, ...
            )))
            SummarizedExperiment::assay(out, "driftCorrected")
        }
        expect_equal(runVerb(), runVerb(fitOn = qcNames), info = m)
        expect_gt(
            max(abs(log2(runVerb()) - log2(run$values))), 0.01,
            label = paste(m, "largest log2 change")
        )
    }
    ## (`tiger` is omitted here for runtime; seeded determinism, held-out
    ## `fitOn` leak-freedom, and `assessDrift()` scoring are covered in
    ## `test-tiger-reproducible.R`.)
})

## The drift run doubled into two ion modes (6 features each).
makeTwoModeDriftObject <- function() {
    run <- makeDriftRun()
    withr::local_seed(13L)
    second <- run$values * 2^stats::rnorm(6L * 24L, 0, 0.1)
    values <- rbind(run$values, second)
    rownames(values) <- sprintf("M%02d", seq_len(12L))
    cd <- data.frame(
        sampleType = "study", injectionOrder = run$inj, batch = "B1",
        row.names = colnames(values)
    )
    cd$sampleType[run$qcIdx] <- "pooledQC"
    MastroExperiment(
        assays = list(raw = values), colData = cd,
        rowData = data.frame(
            ionMode = rep(c("positive", "negative"), each = 6L),
            row.names = rownames(values)
        ),
        scale = "linear", verbose = FALSE
    )
}

checkApproxIonModes <- function(both, obj, modes, runIt, spec) {
    if (is.null(spec$approxModes)) {
        return(invisible(NULL))
    }
    tol <- if (is.null(spec$approxTol)) 0.02 else spec$approxTol
    for (mode in spec$approxModes) {
        alone <- runIt(obj[modes == mode, ])
        expect_lt(max(abs(log2(both[modes == mode, ] / alone))), tol)
    }
}

checkDriftPerIonMode <- function(obj, modes, m, spec) {
    expect_true(MastroLab:::.method("drift", m)$perIonMode, info = m)
    pkg <- spec$pkg
    if (!is.null(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
        return(invisible(NULL))
    }
    if (!isFullTests() && identical(m, "tiger")) {
        return(invisible(NULL))
    }
    checkModes <- if (is.null(spec$modes)) {
        c("positive", "negative")
    } else {
        spec$modes
    }
    runIt <- function(x) {
        call <- c(
            list(x, method = m, seed = 4L, verbose = FALSE),
            spec$args
        )
        run <- function() {
            out <- quietBackend(suppressWarnings(do.call(correctDrift, call)))
            SummarizedExperiment::assay(out, "driftCorrected")
        }
        if (isTRUE(spec$cluster)) withSeededCluster(run()) else run()
    }
    both <- runIt(obj)
    for (mode in checkModes) {
        alone <- runIt(obj[modes == mode, ])
        expect_equal(both[modes == mode, ], alone, info = paste(m, mode))
    }
    checkApproxIonModes(both, obj, modes, runIt, spec)
}

test_that("drift corrections are computed for each ion mode", {
    skipIfFastTests()
    obj <- makeTwoModeDriftObject()
    modes <- SummarizedExperiment::rowData(obj)$ionMode
    ## A mode's result is the same with or without the other mode's
    ## features. Under one seed the modes share a single in-process RNG
    ## stream, so for stochastic in-process methods (qcRFSC and tiger)
    ## only the first-processed mode matches bit-for-bit; for tiger,
    ## negative mode is also checked against a standalone run within
    ## 0.02 log2 (~4x RF Monte Carlo spread).
    methods <- list(
        linear = list(), loess = list(), tGAM = list(),
        qcRSC = list(pkg = "pmp"),
        notameSpline = list(pkg = "notame"),
        clusterDrift = list(pkg = "batchCorr", args = list(clusters = 2:3)),
        qcRFSC = list(
            pkg = "statTarget", args = list(ntree = 20L),
            modes = "positive"
        ),
        tiger = list(
            pkg = "TIGERr", modes = "positive",
            approxModes = "negative", approxTol = 0.02
        )
    )
    for (m in names(methods)) {
        checkDriftPerIonMode(obj, modes, m, methods[[m]])
    }
})

test_that("methods that also remove batch shifts say so in the layer", {
    skipIfFastTests()
    skip_if_not_installed("pmp")
    obj <- makeTwoModeDriftObject()
    for (m in c("qcRSC", "qcRFSC", "tiger")) {
        expect_setequal(
            MastroLab:::.method("drift", m)$sets,
            c("driftCorrected", "batchCorrected")
        )
    }
    expect_identical(
        MastroLab:::.method("drift", "loess")$sets, "driftCorrected"
    )
    expect_message(
        res <- correctDrift(obj, method = "qcRSC"),
        "also removes shifts between batches"
    )
    lay <- layers(res)
    steps <- lay$steps[lay$name == "driftCorrected"]
    expect_match(steps, "driftCorrected")
    expect_match(steps, "batchCorrected")
    linearRes <- suppressMessages(correctDrift(obj, method = "linear"))
    lay <- layers(linearRes)
    steps <- lay$steps[lay$name == "driftCorrected"]
    expect_false(grepl("batchCorrected", steps))
})

test_that("correctDrift reads the batch column the user names", {
    skipIfFastTests()
    ## The batch column is called "plate"; pre-flight must resolve the named
    ## batch column when checking per-batch requirements.
    run <- makeDriftRunWithBlank()
    cd <- data.frame(
        sampleType = "study", injectionOrder = run$inj,
        plate = rep(c("P1", "P2"), each = 12L),
        row.names = colnames(run$values)
    )
    cd$sampleType[c(1L, 4L, 8L, 12L, 13L, 16L, 20L, 24L)] <- "pooledQC"
    cd$sampleType[2L] <- "processBlank"
    obj <- MastroExperiment(
        assays = list(raw = run$values), colData = cd, scale = "linear",
        verbose = FALSE
    )
    res <- suppressWarnings(
        correctDrift(obj, method = "loess", batch = "plate", verbose = FALSE),
        classes = "mastro_warning"
    )
    ## Each plate is corrected on its own: the same as the worker run with
    ## the plates as batches.
    byHand <- suppressWarnings(MastroLab:::.driftLoess(
        run$values, fitOn = which(cd$sampleType == "pooledQC"),
        injectionOrder = run$inj, batchVec = cd$plate
    ), classes = "mastro_warning")
    expect_equal(
        SummarizedExperiment::assay(res, "driftCorrected"), byHand$values
    )
    ## Pre-flight counts the pooled QCs per plate: with two QCs on plate P2
    ## (loess needs three in every batch) the run is refused up front.
    cd$sampleType[16L] <- "study"
    cd$sampleType[20L] <- "study"
    fewer <- MastroExperiment(
        assays = list(raw = run$values), colData = cd, scale = "linear",
        verbose = FALSE
    )
    expect_error(
        correctDrift(fewer, method = "loess", batch = "plate", verbose = FALSE),
        "per batch.*P2",
        class = "mastro_error_requirement"
    )
})

test_that("each drift worker runs at its QC minimum and refuses below it", {
    skipIfFastTests()
    ## The minimum of every worker is what it or its backend needs to run
    ## at all: at that many QCs (first and last injection included) the
    ## worker changes the values; with one QC fewer it refuses.
    run <- makeDriftRunWithBlank()
    pkgs <- c(
        linear = NA, loess = NA, tGAM = NA, qcRSC = "pmp",
        notameSpline = "notame", clusterDrift = "batchCorr",
        qcRFSC = "statTarget", tiger = "TIGERr"
    )
    minima <- MastroLab:::.driftMinFitPerBatch
    expect_identical(
        minima,
        c(
            linear = 3L, loess = 3L, tGAM = 4L, qcRSC = 4L,
            notameSpline = 4L, clusterDrift = 3L, qcRFSC = 2L, tiger = 2L
        )
    )
    workers <- list(
        linear = MastroLab:::.driftLinear, loess = MastroLab:::.driftLoess,
        tGAM = MastroLab:::.driftTGAM,
        qcRSC = MastroLab:::.driftQCRSC,
        notameSpline = MastroLab:::.driftNotameSpline,
        clusterDrift = function(...) {
            MastroLab:::.driftCluster(..., clusters = 2:3)
        },
        qcRFSC = function(...) MastroLab:::.driftQCRFSC(..., ntree = 30L),
        tiger = MastroLab:::.driftTiger
    )
    for (m in names(pkgs)) {
        if (!is.na(pkgs[[m]]) && !requireNamespace(pkgs[[m]], quietly = TRUE)) {
            next
        }
        if (!isFullTests() && identical(m, "tiger")) {
            next
        }
        ## The registry's minimum is the worker's, so pre-flight refuses
        ## what the worker cannot correct.
        expect_identical(
            MastroLab:::.method("drift", m)$minPooledQC, minima[[m]], info = m
        )
        atMin <- round(seq(1, 24, length.out = minima[[m]]))
        below <- round(seq(1, 24, length.out = minima[[m]] - 1L))
        if (identical(m, "qcRFSC")) {
            below <- 1L
        }
        out <- quietBackend(withr::with_seed(5L, suppressWarnings(
            workers[[m]](run$values, fitOn = atMin, injectionOrder = run$inj)
        )))
        expect_gt(
            max(abs(log2(out$values) - log2(run$values))), 0.01,
            label = paste(m, "change at its minimum")
        )
        expect_error(
            quietBackend(suppressWarnings(workers[[m]](
                run$values, fitOn = below, injectionOrder = run$inj
            ))),
            class = "mastro_error_requirement", info = m
        )
    }
})

test_that("drift pre-flight refuses a batch below the method's minimum", {
    skipIfFastTests()
    ## Two plates of 12 injections. Plate P1 holds five pooled QCs; plate P2
    ## holds one fewer than the method needs. Every drift worker corrects a
    ## batch only from that batch's QCs, so every method is refused for P2
    ## because every method enforces its minimum per batch.
    run <- makeDriftRun()
    plate <- rep(c("P1", "P2"), each = 12L)
    p1QC <- c(1L, 4L, 7L, 10L, 12L)
    makeObj <- function(nP2) {
        cd <- data.frame(
            sampleType = "study", injectionOrder = run$inj, batch = plate,
            row.names = colnames(run$values)
        )
        qcP2 <- if (nP2 > 0L) round(seq(13, 24, length.out = nP2)) else NULL
        cd$sampleType[c(p1QC, qcP2)] <- "pooledQC"
        MastroExperiment(
            assays = list(raw = run$values), colData = cd, scale = "linear",
            verbose = FALSE
        )
    }
    for (m in names(MastroLab:::.driftMinFitPerBatch)) {
        nMin <- MastroLab:::.method("drift", m)$minPooledQC
        expect_error(
            correctDrift(makeObj(nMin - 1L), method = m, verbose = FALSE),
            sprintf("needs >= %d pooled QCs per batch.*P2", nMin),
            class = "mastro_error_requirement", info = m
        )
    }
    ## linear with `fitOn = "study"` needs no pooled QCs; tGAM requires QCs.
    expect_no_error(suppressWarnings(
        correctDrift(makeObj(0L), "linear", fitOn = "study", verbose = FALSE)
    ))
    expect_error(
        correctDrift(makeObj(0L), "tGAM", fitOn = "study", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    ## pmp fails for the whole run below four QC values, whatever minQC says.
    skip_if_not_installed("pmp")
    expect_error(
        correctDrift(
            makeObj(5L), method = "qcRSC", minQC = 3L, verbose = FALSE
        ),
        class = "mastro_error_input"
    )
})

## Availability agreement: listMethods() must match correctDrift() per-batch
## pooled-QC requirements; every method declares its pooled-QC need per
## batch, as its worker applies it. At each method's minimum in every batch
## both say yes; one below in one batch, both say no.
test_that("listing and verb agree at each drift method's QC minimum", {
    skipIfFastTests()
    run <- makeDriftRun()
    plate <- rep(c("P1", "P2"), each = 12L)
    makeObj <- function(nP1, nP2) {
        cd <- data.frame(
            sampleType = "study", injectionOrder = run$inj, batch = plate,
            row.names = colnames(run$values)
        )
        qc1 <- round(seq(1, 12, length.out = nP1))
        qc2 <- round(seq(13, 24, length.out = nP2))
        cd$sampleType[c(qc1, qc2)] <- "pooledQC"
        MastroExperiment(
            assays = list(raw = run$values), colData = cd, scale = "linear",
            verbose = FALSE
        )
    }
    pkgs <- c(
        linear = NA, loess = NA, tGAM = NA, qcRSC = "pmp",
        notameSpline = "notame", clusterDrift = "batchCorr",
        qcRFSC = "statTarget", tiger = "TIGERr"
    )
    extra <- list(clusterDrift = list(clusters = 2:3), qcRFSC = list(
        ntree = 30L
    ))
    agree <- function(obj, m) {
        tbl <- listMethods("drift", obj)
        listed <- tbl$available[tbl$id == m]
        runs <- tryCatch(
            {
                quietBackend(suppressWarnings(do.call(correctDrift, c(
                    list(x = obj, method = m, seed = 1L, verbose = FALSE),
                    extra[[m]]
                ))))
                TRUE
            },
            mastro_error = function(err) FALSE
        )
        expect_identical(listed, runs, info = paste(m, tbl$reason[tbl$id == m]))
        runs
    }
    for (m in names(pkgs)) {
        if (!is.na(pkgs[[m]]) && !requireNamespace(pkgs[[m]], quietly = TRUE)) {
            next
        }
        if (!isFullTests() && identical(m, "tiger")) {
            next
        }
        expect_identical(
            MastroLab:::.method("drift", m)$requires[2L], "pooledQCPerBatch",
            info = m
        )
        nMin <- MastroLab:::.method("drift", m)$minPooledQC
        expect_true(agree(makeObj(nMin, nMin), m), info = m)
        expect_false(agree(makeObj(nMin, nMin - 1L), m), info = m)
    }
    ## 3 pooled QCs in each batch (threeQCExampleData()).
    tbl <- listMethods("drift", threeQCExampleData())
    expect_false(tbl$available[tbl$id == "notameSpline"])
    expect_match(tbl$reason[tbl$id == "notameSpline"], "per batch")
})

test_that("drift log forms give the same correction in every log base", {
    skipIfFastTests()
    ## The linear and loess log forms fit and subtract a curve of the log
    ## values; that is linear in the logs, so base^(log form on log_base(x))
    ## equals the linear-scale worker's result for base 2, 10 and e.
    run <- makeDriftRunWithBlank()
    linear <- MastroLab:::.driftLinear(
        run$values, fitOn = run$qcIdx, injectionOrder = run$inj
    )$values
    loess <- MastroLab:::.driftLoess(
        run$values, fitOn = run$qcIdx, injectionOrder = run$inj
    )$values
    tgam <- MastroLab:::.driftTGAM(
        run$values, fitOn = run$qcIdx, injectionOrder = run$inj
    )$values
    for (base in c(2, 10, exp(1))) {
        logVals <- log(run$values, base)
        linLog <- MastroLab:::.driftLinearLog(
            logVals, fitOn = run$qcIdx, injectionOrder = run$inj
        )$values
        loessLog <- MastroLab:::.driftLoessLog(
            logVals, fitOn = run$qcIdx, injectionOrder = run$inj
        )$values
        tgamLog <- MastroLab:::.driftTGAMLog(
            logVals, fitOn = run$qcIdx, injectionOrder = run$inj
        )$values
        expect_equal(base^linLog, linear, info = as.character(base))
        expect_equal(base^loessLog, loess, info = as.character(base))
        expect_equal(
            base^tgamLog, tgam, tolerance = 1e-4, info = as.character(base)
        )
    }
})

test_that("drift correction without an injection order names the way on", {
    x <- exampleData()
    x$injectionOrder <- NULL
    for (m in c("linear", "loess")) {
        err <- expect_error(
            correctDrift(x, method = m, verbose = FALSE),
            class = "mastro_error_requirement"
        )
        txt <- gsub("[[:space:]]+", " ", conditionMessage(err))
        expect_match(txt, "leave this step out and continue from layer")
        expect_match(txt, "colData(x)$injectionOrder", fixed = TRUE)
    }
    ## The route the message names runs to the filter.
    y <- correctBatch(x, method = "batchRatio", from = "raw", verbose = FALSE)
    y <- qcMetrics(y, from = "batchCorrected", verbose = FALSE)
    y <- suppressWarnings(filterFeatures(y, verbose = FALSE))
    expect_true(any(!SummarizedExperiment::rowData(y)$excluded))
    ## With an order the hint stays away.
    one <- exampleData()
    one <- one[, one$sampleType != "pooledQC"]
    err <- expect_error(
        correctDrift(one, method = "loess", verbose = FALSE)
    )
    expect_no_match(conditionMessage(err), "Without an injection order")
})
