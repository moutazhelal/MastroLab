## testDetection(): detected in one group, not (or less often) in the other.
## Known answers against base R, properties, contracts, edge
## cases, the readers of stored results, and the scientific validity of the
## two tests (full tier).

## ---- Fisher's exact test on detected / not detected ----------------------

test_that("the Fisher p-value equals fisher.test() for every table", {
    ## Every 2 x 2 table of every pair of group sizes from 1 to 10 (the
    ## fast tier: 1 to 6): detected k1 of n1 in one group and k2 of n2 in
    ## the other. One expectation per pair of sizes.
    fisherP <- MastroLab:::.detectionFisherP
    sizes <- if (isFullTests()) 1:10 else 1:6
    for (n1 in sizes) {
        for (n2 in sizes) {
            grid <- expand.grid(k1 = 0:n1, k2 = 0:n2)
            got <- fisherP(grid$k1, grid$k1 + grid$k2, n1, n2)
            want <- mapply(function(a, b) {
                stats::fisher.test(matrix(c(a, n1 - a, b, n2 - b), 2L))$p.value
            }, grid$k1, grid$k2)
            expect_equal(got, want, tolerance = 1e-12,
                         label = sprintf("%d against %d", n1, n2))
        }
    }
})

test_that("Fisher's p-value is computed once per distinct pair of counts", {
    ## 300 features, but only three distinct tables: three computations.
    calls <- 0L
    one <- MastroLab:::.fisherTableP
    local_mocked_bindings(.fisherTableP = function(...) {
        calls <<- calls + 1L
        one(...)
    })
    kNum <- rep(c(6L, 3L, 0L), 100L)
    nDet <- rep(c(6L, 6L, 2L), 100L)
    p <- MastroLab:::.detectionFisherP(kNum, nDet, 6L, 6L)
    expect_identical(calls, 3L)
    expect_length(p, 300L)
    expect_equal(p[1:3], c(
        stats::fisher.test(matrix(c(6, 0, 0, 6), 2L))$p.value, 1,
        stats::fisher.test(matrix(c(0, 6, 2, 4), 2L))$p.value
    ))
})

test_that("the smallest possible Fisher p-value is known for each design", {
    designMin <- MastroLab:::.fisherDesignMinP
    ## 4 against 4: 2 / choose(8, 4) = 0.029; 5: 0.0079; 6: 0.0022.
    expect_equal(designMin(4L, 4L), 2 / choose(8, 4))
    expect_identical(round(designMin(4L, 4L), 3L), 0.029)
    expect_identical(round(designMin(5L, 5L), 4L), 0.0079)
    expect_identical(round(designMin(6L, 6L), 4L), 0.0022)
    ## One sample against one: no table can give less than 1.
    expect_equal(designMin(1L, 1L), 1)
    ## Per feature: with 6 per group a feature seen in 2 of 12 samples can
    ## never give less than 0.45; seen in none or in all, 1.
    minP <- MastroLab:::.fisherMinP(c(0L, 2L, 6L, 12L, 8L), 6L, 6L)
    expect_equal(minP[2L], 30 / 66)
    expect_equal(minP[c(1L, 4L)], c(1, 1))
    expect_equal(minP[3L], 2 / choose(12, 6))
    ## Seen in 8 of 12: at best 6 against 2, p = 0.061 (the help's example).
    expect_identical(signif(minP[5L], 2L), 0.061)
    ## The smallest over all tables of fisher.test(), for every total.
    for (nDet in 0:12) {
        lo <- max(0L, nDet - 6L)
        hi <- min(nDet, 6L)
        brute <- min(vapply(lo:hi, function(a) {
            stats::fisher.test(
                matrix(c(a, 6 - a, nDet - a, 6 - nDet + a), 2L)
            )$p.value
        }, numeric(1)))
        expect_equal(
            MastroLab:::.fisherMinP(nDet, 6L, 6L), brute, tolerance = 1e-12
        )
    }
})

test_that("a feature counts when its smallest possible p is at most alpha", {
    counted <- MastroLab:::.countsInAdjustment
    expect_identical(
        counted(c(0.01, 0.05, 0.0500001, 1, NA), 0.05),
        c(TRUE, TRUE, FALSE, FALSE, FALSE)
    )
    ## At the boundary: 3 against 3, perfect split, smallest p 0.10 as
    ## computed in floating point, counts at alpha = 0.10.
    minP <- MastroLab:::.fisherMinP(3L, 3L, 3L)
    expect_equal(minP, 0.1)
    expect_true(counted(minP, 0.10))
    expect_false(counted(minP, 0.0999))
})

test_that("the counted features do not depend on which group a sample is in", {
    ## Property: the rule reads only how many compared samples
    ## detect a feature, so any relabeling of the samples keeps the set.
    withr::local_seed(7)
    det <- matrix(stats::runif(60 * 12) < stats::runif(60), 60L)
    grp <- rep(c(TRUE, FALSE), each = 6L)
    countedOf <- function(g) {
        minP <- MastroLab:::.fisherMinP(rowSums(det), sum(g), sum(!g))
        MastroLab:::.countsInAdjustment(minP, 0.05)
    }
    first <- countedOf(grp)
    expect_true(any(first) && !all(first))
    for (i in 1:20) {
        expect_identical(countedOf(sample(grp)), first)
    }
})

## ---- The two-part permutation test ---------------------------------------

## One feature as the worker takes it: detected cells, the values of the
## value part (NA where a cell is not in it) and the numerator samples.
twoPartOne <- function(det, vals = ifelse(det, seq_along(det), NA_real_),
                       inNum, ...) {
    MastroLab:::.twoPartPermutation(
        matrix(det, 1L), matrix(as.numeric(vals), 1L), inNum, ...
    )
}

test_that("a perfect split gives Fisher's p-value and 2 / choose(2n, n)", {
    ## 3 against 3: 0.10.
    res <- twoPartOne(rep(c(TRUE, FALSE), each = 3L),
                      inNum = rep(c(TRUE, FALSE), each = 3L))
    expect_equal(res$pValue, 0.10)
    expect_true(res$exact)
    expect_identical(res$nAssignments, 20)
    for (n in 3:8) {
        g <- rep(c(TRUE, FALSE), each = n)
        p <- twoPartOne(g, vals = ifelse(g, 15 + seq_len(2L * n) / 10, NA),
                        inNum = g)$pValue
        fisherP <- stats::fisher.test(matrix(c(n, 0, 0, n), 2L))$p.value
        expect_equal(p, fisherP, label = sprintf("%d against %d", n, n))
        expect_equal(p, 2 / choose(2 * n, n))
    }
})

test_that("a feature detected everywhere gives the exact Wilcoxon p-value", {
    vals <- c(1.1, 2.3, 3.2, 4.8, 5.5, 2.9, 6.1, 7.4, 8.8, 9.3)
    for (nNum in c(5L, 4L, 3L)) {
        g <- seq_along(vals) <= nNum
        res <- twoPartOne(rep(TRUE, 10L), vals = vals, inNum = g)
        want <- stats::wilcox.test(vals[g], vals[!g], exact = TRUE)$p.value
        expect_equal(res$pValue, want, label = sprintf("%d against %d",
                                                       nNum, 10L - nNum))
    }
})

test_that("the statistic is the sum of the two squared z values", {
    ## Detection: 4 of 5 against 2 of 5. Values: ranks among the six
    ## detected cells that hold a value; the seventh detected cell (a value
    ## below a limit) counts in the detection part only.
    det <- c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE)
    vals <- c(10, 12, NA, 15, NA, 3, 11, NA, NA, NA)
    g <- rep(c(TRUE, FALSE), each = 5L)
    res <- twoPartOne(det, vals = vals, inNum = g)
    p <- 6 / 10
    z1 <- (4 / 5 - 2 / 5)^2 / (p * (1 - p) * (1 / 5 + 1 / 5))
    r <- rank(c(10, 12, 15, 3, 11))
    w <- sum(r[1:3])
    z2 <- (w - 3 * 6 / 2)^2 / (3 * 2 / 12 * (5 + 1))
    expect_equal(res$statistic, z1 + z2)
    expect_identical(res$detectedNoValue, 1L)
    ## A number in a cell that is not detected (filled in by an imputation)
    ## is not read: the same statistic and p-value.
    filled <- twoPartOne(det, vals = ifelse(det, vals, 99), inNum = g)
    expect_identical(filled[c("statistic", "pValue")],
                     res[c("statistic", "pValue")])
    ## A group without a detected value: the value part is 0.
    one <- twoPartOne(c(TRUE, TRUE, FALSE, FALSE), vals = c(1, 2, NA, NA),
                      inNum = c(TRUE, TRUE, FALSE, FALSE))
    expect_equal(one$statistic, (1 - 0)^2 / (0.25 * (1 / 2 + 1 / 2)))
})

test_that("tied values: the rank-sum part is corrected for ties", {
    ## Detected everywhere, with ties: the statistic is the squared z of
    ## wilcox.test()'s normal approximation with the correction for ties
    ## and without the continuity correction.
    vals <- c(3, 3, 5, 7, 7, 7, 2, 3, 5, 5)
    g <- rep(c(TRUE, FALSE), each = 5L)
    res <- twoPartOne(rep(TRUE, 10L), vals = vals, inNum = g)
    w <- suppressWarnings(stats::wilcox.test(
        vals[g], vals[!g], exact = FALSE, correct = FALSE
    ))
    expect_equal(res$statistic, stats::qnorm(w$p.value / 2)^2)
    ## Both parts varying (4 against 4, ties, a cell detected without a
    ## value): the p-value of all 70 assignments, each statistic computed
    ## with prop.test() (no continuity correction: the squared z of the
    ## detection rates) and wilcox.test() as above.
    det <- c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, FALSE)
    v <- c(4, 4, 6, NA, 2, NA, 4, NA)
    stat <- function(a) {
        z1 <- suppressWarnings(stats::prop.test(
            c(sum(det[a]), sum(det[-a])), c(4L, 4L), correct = FALSE
        )$statistic)
        va <- v[a][!is.na(v[a])]
        vb <- v[-a][!is.na(v[-a])]
        z2 <- suppressWarnings(stats::wilcox.test(
            va, vb, exact = FALSE, correct = FALSE
        )$p.value)
        unname(z1) + stats::qnorm(z2 / 2)^2
    }
    all70 <- vapply(seq_len(70L), function(j) {
        stat(utils::combn(8L, 4L)[, j])
    }, numeric(1))
    obs <- stat(1:4)
    one <- twoPartOne(det, vals = v, inNum = seq_len(8L) <= 4L)
    expect_equal(one$statistic, obs)
    expect_equal(one$pValue, mean(all70 >= obs * (1 - 1e-9)))
})

test_that("past the exact limit the assignments are drawn at random", {
    ## Forced here on a small design (maxExact = 0): B random assignments,
    ## p = (b + 1) / (B + 1), the smallest possible p 1 / (B + 1).
    g <- rep(c(TRUE, FALSE), each = 4L)
    det <- matrix(c(rep(TRUE, 4L), rep(FALSE, 4L)), 1L)
    vals <- matrix(c(1:4, rep(NA, 4L)), 1L)
    res <- MastroLab:::.twoPartPermutation(
        det, vals, g, nPermutations = 999L, maxExact = 0
    )
    expect_false(res$exact)
    expect_identical(res$nUsed, 999)
    expect_equal(res$designMinP, 1 / 1000)
    expect_equal(res$minPValue, 1 / 1000)
    ## b is a whole number of the 999 draws.
    b <- res$pValue * 1000 - 1
    expect_equal(b, round(b))
    ## 2 of the 70 assignments reach the observed statistic: about 2.9%.
    expect_gt(res$pValue, 0.01)
    expect_lt(res$pValue, 0.06)
    ## A feature that no sample detects: p = 1, and its smallest possible
    ## p-value is 1 too (every assignment gives it the same statistic).
    none <- MastroLab:::.twoPartPermutation(
        rbind(det, FALSE), rbind(vals, NA), g, nPermutations = 999L,
        maxExact = 0
    )
    expect_identical(none$pValue[2L], 1)
    expect_identical(none$minPValue, c(1 / 1000, 1))
})

test_that("random assignments use one kind of generator, the caller's kept", {
    ## 11 against 11: 705,432 assignments, so 99 are drawn. The same
    ## p-values (five invented features) whatever kind of generator the
    ## caller uses, and the caller's kind and state are left as they were.
    g <- rep(c(TRUE, FALSE), each = 11L)
    det <- withr::with_seed(5, matrix(stats::runif(5L * 22L) < 0.6, 5L))
    cells <- list(det = det, inNum = g)
    cells$vals <- ifelse(cells$det, seq_len(22L), NA_real_)
    args <- list(method = "twoPart", seed = 42L, nPermutations = 99L,
                 adjustMethod = "BH", alpha = 0.05)
    run <- function() MastroLab:::.runDetectionTest(cells, args)$pValue
    withr::local_seed(1)
    before <- .Random.seed
    p <- run()
    expect_identical(.Random.seed, before)
    withr::with_seed(2, expect_identical(run(), p))
    withr::with_seed(3, .rng_kind = "L'Ecuyer-CMRG", {
        kind <- RNGkind()
        expect_identical(run(), p)
        expect_identical(RNGkind(), kind)
    })
    withr::with_seed(4, .rng_sample_kind = "Rounding", {
        expect_identical(suppressWarnings(run()), p)
        expect_identical(RNGkind()[3L], "Rounding")
    })
})

test_that("the caller's kinds come back without a seed and after a stop", {
    ## A session without .Random.seed whose kind is not R's default: the
    ## stream must put that kind back and leave no seed behind, for drawn
    ## and exact runs, also when the call stops part-way.
    key <- ".Random.seed"
    had <- exists(key, envir = globalenv(), inherits = FALSE)
    old <- if (had) get(key, envir = globalenv())
    oldKind <- RNGkind()
    withr::defer({
        suppressWarnings(do.call(RNGkind, as.list(oldKind)))
        if (had) {
            assign(key, old, envir = globalenv())
        } else if (exists(key, envir = globalenv(), inherits = FALSE)) {
            rm(list = key, envir = globalenv())
        }
    })
    stream <- MastroLab:::.withDetectionStream
    drawn <- function() stats::runif(1L)
    exact <- function() 1
    for (k in list(c("L'Ecuyer-CMRG", "Inversion", "Rejection"),
                   c("Knuth-TAOCP-2002", "Inversion", "Rejection"),
                   c("Mersenne-Twister", "Inversion", "Rounding"))) {
        for (run in list(drawn, exact, function() stop("part-way"))) {
            suppressWarnings(RNGkind(k[1L], k[2L], k[3L]))
            if (exists(key, envir = globalenv(), inherits = FALSE)) {
                rm(list = key, envir = globalenv())
            }
            ## Every kind R reports, read after they were set: R 4.7.0
            ## reports a fourth one (the kind of `rbinom()`).
            before <- RNGkind()
            expect_identical(before[seq_len(3L)], k)
            try(stream(42L, run()), silent = TRUE)
            expect_identical(RNGkind(), before)
            expect_false(exists(key, envir = globalenv(), inherits = FALSE))
        }
    }
})

test_that("the smallest possible two-part p-value is reported", {
    ## Exact, equal groups: each assignment and its mirror give the same
    ## statistic, so 2 / choose(2n, n); unequal groups: 1 / choose(n, k).
    g <- rep(c(TRUE, FALSE), each = 4L)
    res <- twoPartOne(rep(TRUE, 8L), vals = c(1:8), inNum = g)
    expect_equal(res$designMinP, 2 / 70)
    expect_equal(res$minPValue, 2 / 70)
    g2 <- c(rep(TRUE, 3L), rep(FALSE, 5L))
    res2 <- twoPartOne(rep(TRUE, 8L), vals = c(1:8), inNum = g2)
    expect_equal(res2$designMinP, 1 / 56)
    ## Tied values cannot reach it: the smallest p of this feature is that
    ## of the least likely assignment of its values.
    res3 <- twoPartOne(rep(TRUE, 8L), vals = c(1, 1, 1, 1, 2, 2, 2, 2),
                       inNum = g)
    expect_equal(res3$minPValue, 2 / 70)
    res4 <- twoPartOne(rep(TRUE, 8L), vals = rep(5, 8L), inNum = g)
    expect_equal(res4$pValue, 1)
    expect_equal(res4$minPValue, 1)
})

## ---- The verb (fixtures: helper-detection.R) ----------------------------

## Shared results: the default test of the fixture, the fixture on a log
## scale, and the fixture after a detection rule set features aside.
detected <- function() {
    cached("detected", detect(detectionFixture()))
}
logFixture <- function() {
    cached("log", transformValues(detectionFixture(), method = "log",
                                  verbose = FALSE))
}
byDetectionRule <- function() {
    cached("rule", filterFeatures(detectionFixture(), minStudyDetection = 0.8,
                                  verbose = FALSE))
}

detect <- function(x, ..., contrast = c("treated", "control")) {
    testDetection(x, contrast = contrast, verbose = FALSE, ...)
}

## ---- The verb: what it stores --------------------------------------------

test_that("testDetection() stores Fisher's result beside the others", {
    skipIfFastTests()
    x <- detectionFixture()
    y <- detected()
    expect_s4_class(y, "MastroExperiment")
    tbl <- results(y, detectionName)
    expect_s4_class(tbl, "DataFrame")
    expect_identical(rownames(tbl), rownames(x))
    expect_identical(colnames(tbl), c(
        "numerator", "denominator", "detectedNumerator", "nNumerator",
        "detectedDenominator", "nDenominator", "nMissingA", "nMissingB",
        "nMissingTotal", "detectionRateDiff", "moreOftenIn", "pValue",
        "adjPValue", "minPValue", "counted", "called", "tested", "excluded"
    ))
    expect_identical(unique(tbl$numerator), "treated")
    expect_identical(unique(tbl$nNumerator), 6L)
    expect_identical(tbl[c("F01", "F05", "F07", "F19"), "detectedNumerator"],
                     c(6L, 0L, 6L, 0L))
    expect_identical(tbl[c("F01", "F05", "F07", "F19"), "detectedDenominator"],
                     c(0L, 6L, 1L, 0L))
    ## Known answers: fisher.test() on each feature's counts; the rate
    ## difference; the group that detects it more often.
    want <- mapply(function(a, b) {
        stats::fisher.test(matrix(c(a, 6 - a, b, 6 - b), 2L))$p.value
    }, tbl$detectedNumerator, tbl$detectedDenominator)
    expect_equal(tbl$pValue, want, tolerance = 1e-12)
    expect_equal(tbl$detectionRateDiff,
                 (tbl$detectedNumerator - tbl$detectedDenominator) / 6)
    expect_identical(tbl[c("F01", "F05", "F09"), "moreOftenIn"],
                     c("treated", "control", NA))
    ## Counted: smallest possible p at most alpha; adjusted over those only.
    nDet <- tbl$detectedNumerator + tbl$detectedDenominator
    expect_equal(tbl$minPValue, MastroLab:::.fisherMinP(nDet, 6L, 6L))
    expect_identical(tbl$counted, tbl$minPValue <= 0.05)
    adj <- rep(NA_real_, nrow(tbl))
    adj[tbl$counted] <- stats::p.adjust(tbl$pValue[tbl$counted], "BH")
    expect_equal(tbl$adjPValue, adj)
    expect_true(all(is.na(tbl$adjPValue[!tbl$counted])))
    expect_true(all(tbl$tested) && !any(tbl$excluded))
    ## Called: adjusted p-value at most alpha (no ties with alpha here).
    expect_identical(tbl$called, tbl$counted & tbl$adjPValue <= 0.05)
    expect_true(all(tbl[1:6, "called"]))
    ## Default record: belowLOQ gaps count as detected, belowLOD do not.
    expect_identical(tbl["F20", "detectedDenominator"], 6L)
    expect_identical(tbl["F21", "detectedNumerator"], 4L)
    ## Fisher's test reads no value layer: `from` is not used.
    expect_identical(stored(detect(x, from = "no such layer")), tbl)
})

test_that("the stored metadata say what was tested and how", {
    y <- detected()
    meta <- S4Vectors::metadata(results(y, detectionName))
    expect_identical(meta$verb, "testDetection")
    expect_identical(meta$method, "fisher")
    expect_identical(meta$contrast, c("treated", "control"))
    expect_identical(meta$group, "group")
    expect_identical(meta$samples, "study")
    expect_identical(meta$layer, "raw")
    expect_identical(meta$detectedStates, c("belowLOQ", "aboveLOQ"))
    expect_identical(meta$alpha, 0.05)
    expect_identical(meta$adjustMethod, "BH")
    tbl <- results(y, detectionName)
    expect_identical(meta$nCounted, sum(tbl$counted))
    expect_identical(meta$nNotCounted, sum(tbl$tested & !tbl$counted))
    expect_identical(meta$nCalled, sum(tbl$called))
    expect_equal(meta$minPValueDesign, 2 / choose(12, 6))
    expect_true(meta$exact)
    expect_null(meta$batchTable)
    expect_named(meta$lock, c(
        "pipelineHash", "featureHash", "sampleHash", "usesLabels",
        "invalidOrder", "warnings"
    ))
    ## Logged in the provenance, and listed by results().
    log <- provenance(y, asList = TRUE)
    last <- log[[length(log)]]
    expect_identical(last$verb, "testDetection")
    expect_identical(last$output, detectionName)
    expect_identical(last$diagnostics$sampleHash, meta$lock$sampleHash)
    listed <- results(y)
    expect_true(listed$sameSet[listed$name == detectionName])
})

test_that("the default name is not testContrast()'s; another is not taken", {
    skipIfFastTests()
    ## Both default names stored side by side (tested together below).
    x <- detectionFixture()
    ## The user's name is used as given.
    z <- detect(x, name = "onOff")
    expect_true("onOff" %in% results(z)$name)
    ## A default name already held by another verb's result is not taken.
    w <- MastroLab:::.storeFeatureResult(
        x, detectionName, data.frame(pValue = rep(0.5, nrow(x))),
        list(verb = "testContrast")
    )
    expect_error(detect(w), "name", class = "mastro_error_input")
    expect_true("other" %in% results(detect(w, name = "other"))$name)
})

## ---- Sample selection and a third group ----------------------------------

test_that("only the active study samples of the two groups are compared", {
    x <- detectionFixture(third = TRUE)
    y <- detect(x)
    tbl <- results(y, detectionName)
    expect_identical(unique(tbl$nNumerator), 6L)
    expect_identical(unique(tbl$nDenominator), 6L)
    ## The samples of the third group and the QCs are not compared, and the
    ## result is not stale for it (the hash covers every active study
    ## sample, as testContrast()'s does).
    listed <- expect_silent(results(y))
    expect_true(listed$sameSet[listed$name == detectionName])
    expect_silent(results(y, detectionName))
    ## Excluding a control sample changes the counts.
    skipIfFastTests()
    z <- detect(filterSamples(x, exclude = "S07", verbose = FALSE))
    expect_identical(unique(results(z, detectionName)$nDenominator), 5L)
    ## After that exclusion the earlier result is stale.
    stale <- filterSamples(y, exclude = "S07", verbose = FALSE)
    expect_warning(results(stale, detectionName), "another set of samples")
})

## ---- Feature selection ---------------------------------------------------

test_that("features set aside only by a detection rule are tested", {
    skipIfFastTests()
    ## Without groups the study-detection rule (at least 80% of the study
    ## samples) sets aside the on/off features: rule "studyDetection".
    y <- byDetectionRule()
    rd <- SummarizedExperiment::rowData(y)
    expect_true(all(rd[1:8, "excluded"]))
    expect_match(rd$excludedReason[1L], "^studyDetection [0-9.]+ < 0[.]80$")
    ## A feature set aside explicitly, and features set aside by a rule
    ## that is not about detection (the QC RSD rule).
    y <- filterFeatures(y, exclude = "F09", maxRSD = 25, verbose = FALSE)
    rd <- SummarizedExperiment::rowData(y)
    rsdOnly <- rownames(y)[rd$excluded & grepl("^qcRSD", rd$excludedReason)]
    expect_gt(length(rsdOnly), 0L)
    z <- detect(y)
    tbl <- stored(z)
    expect_identical(tbl$excluded, as.logical(rd$excluded))
    expect_true(all(tbl[1:8, "tested"]))
    expect_false(tbl["F09", "tested"])
    expect_false(any(tbl[rsdOnly, "tested"]))
    expect_true(all(is.na(tbl[rsdOnly, "pValue"])))
    expect_false(any(tbl[rsdOnly, "counted"]))
    ## The on/off features are still called.
    expect_true(all(tbl[1:6, "called"]))
    meta <- S4Vectors::metadata(tbl)
    expect_identical(meta$nRescued, sum(tbl$tested & tbl$excluded))
})

test_that("several reasons: tested only when every one is a detection rule", {
    x <- detectionFixture()
    rd <- SummarizedExperiment::rowData(x)
    rd$excluded <- c(TRUE, TRUE, TRUE, rep(FALSE, nrow(x) - 3L))
    rd$excludedReason <- c(
        "qcDetection 0.50 < 0.70; maxGroupDetection 0.40 < 0.80",
        "studyDetection 0.50 < 0.80; blankRatio 0.90 > 0.20 (process blank)",
        "excluded explicitly", rep("", nrow(x) - 3L)
    )
    SummarizedExperiment::rowData(x) <- rd
    feat <- MastroLab:::.detectionFeatures(x)
    expect_identical(feat$tested[1:4], c(TRUE, FALSE, FALSE, TRUE))
    expect_identical(feat$rescued[1:4], c(TRUE, FALSE, FALSE, FALSE))
})

test_that("the log decides: set aside by name, and never taken back", {
    skipIfFastTests()
    ## One history, read in order. `exclude` names F01, F02 and F03 and
    ## `keep` (the same call) F02; includeFeatures() takes F01 back; the
    ## detection rule then sets aside F01, F02, F04 ...; `exclude` names
    ## F04 after the rule; F03 was set aside by name before it.
    x <- filterFeatures(detectionFixture(), useQCFlags = FALSE,
                        exclude = c("F01", "F02", "F03"), keep = "F02",
                        verbose = FALSE)
    x <- includeFeatures(x, features = "F01", verbose = FALSE)
    x <- filterFeatures(x, minStudyDetection = 0.8, verbose = FALSE)
    x <- filterFeatures(x, useQCFlags = FALSE, exclude = "F04",
                        verbose = FALSE)
    rd <- SummarizedExperiment::rowData(x)
    expect_true(all(grepl("^studyDetection",
                          rd[c("F01", "F02", "F04"), "excludedReason"])))
    tested <- MastroLab:::.detectionFeatures(x)$tested
    names(tested) <- rownames(x)
    expect_identical(tested[sprintf("F%02d", 1:5)],
                     c(F01 = TRUE, F02 = TRUE, F03 = FALSE, F04 = FALSE,
                       F05 = TRUE))
    ## includeFeatures() without names takes every mark away.
    back <- includeFeatures(x, verbose = FALSE)
    expect_identical(MastroLab:::.setAsideByName(x), c("F03", "F04"))
    expect_identical(MastroLab:::.setAsideByName(back), character())
    expect_identical(stored(detect(x))$tested, unname(tested))
    ## The rule, run again, sets F03 and F04 aside, and both are tested.
    y <- filterFeatures(back, minStudyDetection = 0.8, verbose = FALSE)
    expect_true(all(stored(detect(y))[c("F03", "F04"), "tested"]))
})

test_that("named exclusions survive combineIonModes(); first reason stands", {
    skipIfFastTests()
    ## combineIonModes() carries named exclusions forward (mapped across
    ## pos_/neg_ prefixes): F03, set aside by the rule and then by name, stays
    ## excluded (not tested) in the combined object just as in its own mode.
    a <- filterFeatures(byDetectionRule(), useQCFlags = FALSE,
                        exclude = "F03", verbose = FALSE)
    expect_false(stored(detect(a))["F03", "tested"])
    b <- a
    SummarizedExperiment::rowData(a)$ionMode <- "positive"
    SummarizedExperiment::rowData(b)$ionMode <- "negative"
    both <- combineIonModes(a, b, verbose = FALSE)
    expect_false(stored(detect(both))["pos_F03", "tested"])
    expect_false(stored(detect(both))["neg_F03", "tested"])
    ## A filter does not judge again a feature an earlier call set aside,
    ## and keeps its first reason: F01 fails the detection rule and the QC
    ## RSD rule (52% in its pooled QCs). In one call both reasons are
    ## recorded and it is not tested; after the detection rule alone, the
    ## RSD rule of a second call adds nothing and it is tested.
    one <- filterFeatures(detectionFixture(), minStudyDetection = 0.8,
                          maxRSD = 40, verbose = FALSE)
    two <- filterFeatures(byDetectionRule(), maxRSD = 40, verbose = FALSE)
    expect_match(SummarizedExperiment::rowData(one)["F01", "excludedReason"],
                 "^qcRSD .*; studyDetection")
    expect_false(stored(detect(one))["F01", "tested"])
    expect_true(stored(detect(two))["F01", "tested"])
})

## ---- What counts as detected ---------------------------------------------

## The fixture without its never-detected feature, set aside by hand:
## imputeMissing() cannot fill a feature without any value.
imputable <- function(x) {
    filterFeatures(x, useQCFlags = FALSE, exclude = "F19", verbose = FALSE)
}

test_that("the record decides; an imputed layer is never read", {
    skipIfFastTests()
    x <- imputable(detectionFixture())
    y <- detect(x)
    imp <- suppressWarnings(imputeMissing(x, method = "halfMin",
                                          verbose = FALSE))
    expect_gt(nrow(layers(imp)), nrow(layers(x)))
    z <- detect(imp)
    expect_identical(as.data.frame(stored(z)),
                     as.data.frame(stored(y)))
    ## The states: every limit label, or none.
    all3 <- stored(detect(
        x, detectedStates = c("belowLOD", "belowLOQ", "aboveLOQ")
    ))
    expect_identical(all3["F21", "detectedNumerator"], 6L)
    none <- stored(detect(x, detectedStates = character()))
    expect_identical(none["F20", "detectedDenominator"], 3L)
    expect_error(detect(x, detectedStates = "measured"), "detectedStates",
                 class = "mastro_error_input")
})

## The fixture's values and record, declared with one processing step
## (`asMastro()` stores any name as given).
declaredAs <- function(step, scale = "linear") {
    se <- cached("fixtureSE", {
        x <- detectionFixture()
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = SummarizedExperiment::assay(x, "raw"),
                          valueStatus = valueStatus(x)),
            colData = SummarizedExperiment::colData(x)
        )
    })
    asMastro(se, scale = scale, logBase = if (scale == "log") 2,
             steps = step, verbose = FALSE)
}

test_that("a layer declared with a step other than the four read is refused", {
    skipIfFastTests()
    ## Two synthetic tables: autoscaled before export (z-scores,
    ## none missing: a value below its feature's mean would count as not
    ## detected) and with its non-detects filled with the number 50 before
    ## export (each would count as detected), read with the step declared.
    scaled <- readTwoGroupTable("detection_scaled_before_export.csv",
                                steps = "scaled", missingAs = "NA")
    filled <- readTwoGroupTable("detection_filled_before_export.csv",
                                steps = "imputed", tokens = exampleTokens)
    for (m in c("fisher", "twoPart")) {
        err <- expect_error(detect(scaled, method = m),
                            class = "mastro_error_order")
        msg <- conditionMessage(err)
        expect_match(msg, "Layer \"raw\" is declared \"scaled\":",
                     fixed = TRUE)
        expect_no_match(msg, "when it was imported", fixed = TRUE)
        expect_match(msg, "below its feature's mean", fixed = TRUE)
        expect_match(msg, "as they were before that step", fixed = TRUE)
        expect_match(msg, "for example with `tokens` when", fixed = TRUE)
        err <- expect_error(detect(filled, method = m),
                            class = "mastro_error_order")
        msg <- conditionMessage(err)
        expect_match(msg, "Layer \"raw\" is declared \"imputed\":",
                     fixed = TRUE)
        expect_match(msg, "filled with numbers", fixed = TRUE)
    }
    ## Only known steps are read: "atnv" (a transformation of negative NMR
    ## values) and a name the function does not know, stored as given by
    ## asMastro(), refuse too.
    for (st in c("atnv", "autoscaled")) {
        y <- declaredAs(st)
        for (m in c("fisher", "twoPart")) {
            err <- expect_error(detect(y, method = m),
                                class = "mastro_error_order")
            msg <- conditionMessage(err)
            expect_match(msg, sprintf("Layer \"raw\" is declared \"%s\"", st),
                         fixed = TRUE)
            expect_match(msg, paste(
                "cannot tell whether a value that was not detected is still",
                "visible after that step"
            ), fixed = TRUE)
            expect_match(msg, "as they were before that step", fixed = TRUE)
        }
    }
    ## Declared with one of the four steps that are read: not refused (the
    ## verb's result is that of the raw table: the full tier below).
    refuse <- MastroLab:::.refuseHiddenDetection
    for (st in c("normalized", "driftCorrected", "batchCorrected")) {
        expect_identical(refuse(declaredAs(st), "raw"), "raw", label = st)
    }
    expect_identical(
        refuse(declaredAs("transformed", scale = "log"), "raw"), "raw"
    )
    ## The four steps that are read, each alone, run as on the raw table.
    want <- stored(detected())$pValue
    expect_identical(
        stored(detect(declaredAs("transformed", scale = "log")))$pValue,
        want
    )
    for (st in c("normalized", "driftCorrected", "batchCorrected")) {
        expect_identical(stored(detect(declaredAs(st)))$pValue, want,
                         label = st)
    }
    ## A table filled in before export but declared raw cannot be told
    ## apart: its filled cells count as detected (the help says so).
    asRaw <- readTwoGroupTable("detection_filled_before_export.csv",
                               tokens = exampleTokens)
    expect_identical(stored(detect(asRaw))[1:3, "detectedDenominator"],
                     rep(6L, 3L))
    ## Declared normalized, corrected or log-transformed inputs are accepted.
    ok <- readTwoGroupTable(
        "D1_detection_two_groups.csv", tokens = exampleTokens,
        steps = c("driftCorrected", "batchCorrected", "normalized",
                  "transformed"),
        scale = "log", logBase = 2
    )
    expect_identical(stored(detect(ok))$pValue,
                     stored(detect(detectionExample()))$pValue)
})

test_that("a linear layer with numbers below zero warns, and is read", {
    skipIfFastTests()
    ## The synthetic z-score table read as if raw: on a linear scale
    ## its 60 values below zero (in all 10 features) count as not detected,
    ## and five features are called that differ in nothing detected.
    zs <- readTwoGroupTable("detection_scaled_before_export.csv",
                            missingAs = "NA")
    called <- integer()
    for (m in c("fisher", "twoPart")) {
        y <- NULL
        w <- expect_warning(
            y <- detect(zs, method = m), class = "mastro_warning_assumption"
        )
        msg <- conditionMessage(w)
        expect_match(msg, "60 values below zero in 10 features of layer",
                     fixed = TRUE)
        expect_match(msg, "counts as not detected", fixed = TRUE)
        expect_match(msg, "steps = \"scaled\"", fixed = TRUE)
        called[m] <- sum(stored(y)$called)
    }
    expect_identical(called[["fisher"]], 5L)
    ## The example table (positive numbers and gaps) does not warn.
    expect_no_warning(detect(detectionExample()))
    ## A zero is not below zero: it counts as not detected, without a
    ## warning.
    expect_no_warning(MastroLab:::.warnBelowZero(
        matrix(c(0, 5, NA, 3), 2L), "raw", FALSE
    ))
})

test_that("on a log-scale raw layer a finite number is detected", {
    x <- detectionFixture()
    raw <- log2(SummarizedExperiment::assay(x, "raw")) - 14.5
    expect_true(any(raw < 0, na.rm = TRUE))
    se <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = raw, valueStatus = valueStatus(x)),
        colData = SummarizedExperiment::colData(x)
    )
    lx <- asMastro(se, scale = "log", logBase = 2, verbose = FALSE)
    ## Numbers below zero on a log scale are measured values: no warning.
    a <- stored(expect_no_warning(detect(lx)))
    b <- stored(detected())
    expect_identical(a$detectedNumerator, b$detectedNumerator)
    expect_identical(a$pValue, b$pValue)
    ## A first layer with another name: the layer the record describes.
    skipIfFastTests()
    se2 <- SummarizedExperiment::SummarizedExperiment(
        assays = list(intensity = SummarizedExperiment::assay(x, "raw"),
                      valueStatus = valueStatus(x)),
        colData = SummarizedExperiment::colData(x)
    )
    nx <- asMastro(se2, scale = "linear", verbose = FALSE)
    c2 <- stored(detect(nx))
    expect_identical(c2$pValue, b$pValue)
    expect_identical(S4Vectors::metadata(c2)$layer, "intensity")
})

test_that("internal standards and the values are left as they were", {
    x <- detectionFixture()
    std <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = matrix(
            stats::rlnorm(2L * ncol(x), 11, 0.1), 2L,
            dimnames = list(c("IS1", "IS2"), colnames(x))
        ))
    )
    SingleCellExperiment::altExp(x, "internal_standards") <- std
    y <- detect(x)
    expect_identical(SingleCellExperiment::altExp(y, "internal_standards"),
                     SingleCellExperiment::altExp(x, "internal_standards"))
    expect_identical(SummarizedExperiment::assays(y),
                     SummarizedExperiment::assays(x))
    expect_identical(layers(y), layers(x))
})

## ---- Properties ------------------------------------------------------------

test_that("swapping the groups flips the direction and keeps every p", {
    skipIfFastTests()
    x <- detectionFixture()
    a <- stored(detected())
    b <- stored(detect(x, contrast = c("control", "treated")),
                "control_vs_treated_detection")
    expect_identical(b$detectionRateDiff, -a$detectionRateDiff)
    expect_identical(b$detectedNumerator, a$detectedDenominator)
    ## The group that detects a feature more often is the same group; it
    ## was the numerator and is now the denominator.
    expect_identical(b$moreOftenIn, a$moreOftenIn)
    expect_identical(b$moreOftenIn == b$numerator,
                     !(a$moreOftenIn == a$numerator))
    for (col in c("pValue", "adjPValue", "minPValue", "counted", "tested")) {
        expect_identical(b[[col]], a[[col]], label = col)
    }
})

test_that("the order of samples and features changes nothing", {
    x <- detectionFixture()
    a <- as.data.frame(stored(detected()))
    withr::local_seed(3)
    ro <- sample(nrow(x))
    co <- sample(ncol(x))
    y <- x[ro, co]
    b <- as.data.frame(stored(detect(y)))
    expect_identical(b[rownames(a), ], a)
})

test_that("the counted features do not change when the labels are shuffled", {
    ## Verb invariance: relabeling the compared samples keeps the set.
    skipIfFastTests()
    x <- detectionFixture()
    first <- stored(detected())$counted
    withr::local_seed(5)
    for (i in 1:2) {
        y <- x
        study <- which(y$sampleType == "study")
        y$group[study] <- sample(y$group[study])
        expect_identical(stored(detect(y))$counted, first)
    }
})

## ---- Edge cases ------------------------------------------------------------

test_that("a complete table is not an error: there is nothing to find", {
    x <- detectionFixture()
    keep <- c(sprintf("F%02d", 9:18))
    y <- x[keep, ]
    msgs <- character()
    z <- withCallingHandlers(
        testDetection(y, contrast = c("treated", "control")),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    tbl <- stored(z)
    expect_identical(nrow(tbl), 10L)
    expect_false(any(tbl$counted))
    expect_true(all(is.na(tbl$adjPValue)))
    expect_true(all(tbl$pValue == 1))
    expect_match(paste(msgs, collapse = " "), "nothing to find")
})

test_that("a group of one sample runs and says what it can show", {
    skipIfFastTests()
    x <- detectionFixture()
    x <- filterSamples(x, exclude = sprintf("S%02d", 8:12), verbose = FALSE)
    msgs <- character()
    y <- withCallingHandlers(
        testDetection(x, contrast = c("treated", "control")),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    tbl <- stored(y)
    expect_identical(unique(tbl$nDenominator), 1L)
    meta <- S4Vectors::metadata(tbl)
    expect_equal(meta$minPValueDesign, 1 / 7)
    expect_false(any(tbl$counted))
    expect_match(paste(msgs, collapse = " "), "can give is 0.14.", fixed = TRUE)
    ## One against one.
    one <- filterSamples(x, exclude = sprintf("S%02d", 2:6), verbose = FALSE)
    tbl1 <- stored(detect(one))
    expect_equal(S4Vectors::metadata(tbl1)$minPValueDesign, 1)
    expect_true(all(tbl1$pValue == 1))
})

test_that("bad input stops with the class of testContrast()'s stops", {
    skipIfFastTests()
    x <- detectionFixture()
    expect_error(detect(x, contrast = c("treated", "Control")),
                 "not found", class = "mastro_error_input")
    expect_error(detect(x, contrast = c("treated", "treated")),
                 class = "mastro_error_input")
    expect_error(testDetection(x, verbose = FALSE), "contrast",
                 class = "mastro_error_input")
    expect_error(detect(x, contrast = list(c("treated", "control"))),
                 "one contrast", class = "mastro_error_input")
    expect_error(detect(x, group = "nope"), "nope",
                 class = "mastro_error_input")
    expect_error(detect(x, alpha = 1), "alpha", class = "mastro_error_input")
    expect_error(detect(x, method = "twoPart", nPermutations = 0),
                 "nPermutations", class = "mastro_error_input")
    expect_error(detect(x, method = "twoPart", seed = NULL),
                 "seed", class = "mastro_error_input")
    ## Paired and blocked designs are not supported.
    x$subject <- rep_len(seq_len(8L), ncol(x))
    err <- expect_error(detect(x, block = "subject"),
                        class = "mastro_error_requirement")
    expect_match(conditionMessage(err), "paired", ignore.case = TRUE)
    ## No record: stops as testContrast() does.
    bare <- x
    S4Vectors::metadata(bare)$mastroRecord <- NULL
    want <- class(tryCatch(
        testContrast(bare, contrast = c("treated", "control"),
                     verbose = FALSE),
        error = identity
    ))
    got <- class(tryCatch(detect(bare), error = identity))
    expect_identical(got, want)
    expect_true("mastro_error" %in% got)
})

test_that("a feature never detected gets p = 1 and does not count", {
    tbl <- stored(detected())
    expect_identical(tbl["F19", "pValue"], 1)
    expect_identical(tbl["F19", "minPValue"], 1)
    expect_false(tbl["F19", "counted"])
    expect_true(is.na(tbl["F19", "adjPValue"]))
    expect_true(is.na(tbl["F19", "moreOftenIn"]))
})

test_that("values below a limit in two batches: the table is shown", {
    x <- detectionFixture(batches = 2L)
    msgs <- character()
    y <- withCallingHandlers(
        testDetection(x, contrast = c("treated", "control")),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    bt <- S4Vectors::metadata(stored(y))$batchTable
    expect_identical(dim(bt), c(2L, 2L))
    expect_identical(sum(bt), 12L)
    text <- paste(msgs, collapse = " ")
    expect_match(text, "batch", ignore.case = TRUE)
    expect_match(text, "limit", ignore.case = TRUE)
    ## One batch: no table.
    expect_null(S4Vectors::metadata(
        stored(detected())
    )$batchTable)
})

## ---- The two-part test on the object -------------------------------------

test_that("the two-part test reads values only at detected cells", {
    x <- logFixture()
    y <- detect(x, method = "twoPart")
    tbl <- stored(y)
    expect_identical(colnames(tbl), c(
        "numerator", "denominator", "detectedNumerator", "nNumerator",
        "detectedDenominator", "nDenominator", "nMissingA", "nMissingB",
        "nMissingTotal", "detectionRateDiff", "moreOftenIn", "statistic",
        "pValue", "adjPValue", "minPValue", "counted", "called", "tested",
        "excluded", "detectedNoValue", "pProcedure", "nAssignments"
    ))
    meta <- S4Vectors::metadata(tbl)
    expect_identical(meta$method, "twoPart")
    expect_identical(meta$layer, "raw")
    expect_identical(meta$valueLayer, layers(x)$name[2L])
    expect_true(meta$exact)
    expect_identical(meta$nAssignments, choose(12, 6))
    expect_equal(meta$minPValueDesign, 2 / choose(12, 6))
    expect_identical(meta$seed, 42L)
    expect_identical(meta$rngKind,
                     c("Mersenne-Twister", "Inversion", "Rejection"))
    ## The three cells of F20 recorded below a limit are detected but hold
    ## no value: detection part only.
    expect_identical(tbl["F20", "detectedNoValue"], 3L)
    expect_identical(meta$nDetectedNoValue,
                     sum(tbl$detectedNoValue, na.rm = TRUE))
    ## Known answer: a feature detected everywhere gets the exact Wilcoxon
    ## p-value on its log values.
    lg <- SummarizedExperiment::assay(x, meta$valueLayer)
    tr <- x$group %in% "treated"
    ct <- x$group %in% "control"
    want <- stats::wilcox.test(lg["F12", tr], lg["F12", ct],
                               exact = TRUE)$p.value
    expect_equal(tbl["F12", "pValue"], want)
    ## Counted: every tested feature with a peak in a compared sample.
    expect_identical(
        tbl$counted,
        tbl$tested & (tbl$detectedNumerator + tbl$detectedDenominator) > 0L
    )
    expect_false(tbl["F19", "counted"])
})

test_that("the two-part result is the same before and after imputation", {
    skipIfFastTests()
    x <- transformValues(imputable(detectionFixture()), method = "log",
                         verbose = FALSE)
    a <- stored(detect(x, method = "twoPart"))
    imp <- suppressWarnings(imputeMissing(x, method = "halfMin",
                                          verbose = FALSE))
    b <- stored(detect(imp, method = "twoPart"))
    expect_identical(as.data.frame(b), as.data.frame(a))
    expect_identical(
        S4Vectors::metadata(b)$valueLayer, S4Vectors::metadata(a)$valueLayer
    )
    bExp <- stored(detect(imp, method = "twoPart", from = "imputed"))
    expect_identical(as.data.frame(bExp), as.data.frame(a))
    expect_identical(S4Vectors::metadata(bExp)$valueLayer, "imputed")
})

test_that("random assignments come from a local stream and are recorded", {
    skipIfFastTests()
    ## 11 against 11 has 705,432 assignments: drawn at random.
    x <- detectionFixture(nPer = 11L)
    withr::local_seed(99)
    before <- .Random.seed
    a <- stored(detect(x, method = "twoPart", nPermutations = 199L))
    expect_identical(.Random.seed, before)
    meta <- S4Vectors::metadata(a)
    expect_false(meta$exact)
    expect_identical(meta$nPermutations, 199L)
    expect_equal(meta$minPValueDesign, 1 / 200)
    expect_identical(meta$seed, 42L)
    d <- stored(detect(
        x, method = "twoPart", nPermutations = 199L, seed = 7L
    ))
    expect_false(identical(d$pValue, a$pValue))
    if (isFullTests()) {
        b <- stored(detect(x, method = "twoPart", nPermutations = 199L))
        expect_identical(b$pValue, a$pValue)
    }
    ## p = (b + 1) / (B + 1).
    bCount <- a$pValue[a$tested] * 200 - 1
    expect_equal(bCount, round(bCount))
    ## A session without a random state is left without one.
    rm(".Random.seed", envir = globalenv())
    detect(x, method = "twoPart", nPermutations = 9L)
    expect_false(exists(".Random.seed", envir = globalenv(),
                        inherits = FALSE))
})

## ---- The readers of stored results ---------------------------------------

## A contrast object with and without a detection result, the detection
## result stored after (newest) or before (first) the contrast.
readerObjects <- function() {
    cached("readerObjects", buildReaderObjects())
}
buildReaderObjects <- function() {
    x <- logFixture()
    contrast <- function(y) {
        suppressWarnings(testContrast(y, contrast = c("treated", "control"),
                                      verbose = FALSE))
    }
    plain <- contrast(x)
    only <- detect(x)
    list(plain = plain, newest = detect(plain), first = contrast(only),
         only = only)
}

## ---- Both tests on one object --------------------------------------------

test_that("testContrast() and testDetection() do not change each other", {
    skipIfFastTests()
    ## The objects of the readers' tests: the contrast alone, then a
    ## detection test after it, and the detection test before it.
    obj <- readerObjects()
    onlyC <- obj$plain
    onlyD <- obj$only
    cThenD <- obj$newest
    dThenC <- obj$first
    ## The on/off features have too few values in one group for a test on
    ## measured values: testContrast() cannot test them.
    expect_false(any(stored(onlyC, "treated_vs_control")[1:6, "status"] ==
                         "ok"))
    for (y in list(cThenD, dThenC)) {
        ## Both default names coexist.
        expect_setequal(results(y)$name,
                        c("treated_vs_control", detectionName))
        expect_identical(stored(y, "treated_vs_control"),
                         stored(onlyC, "treated_vs_control"))
        expect_identical(stored(y),
                         stored(onlyD))
    }
})

test_that("the contrast plots refuse a detection result and name its plot", {
    obj <- readerObjects()
    for (fn in list(plotVolcano, plotEffects, plotPValues)) {
        err <- expect_error(fn(obj$newest, name = detectionName),
                            class = "mastro_error_input")
        expect_match(conditionMessage(err), "plotDetection(", fixed = TRUE)
    }
})

test_that("plots without a name pick the newest test result", {
    obj <- readerObjects()
    pick <- function(y) {
        c(MastroLab:::.resolveStoredContrastTbl(y, NULL)$name,
          MastroLab:::.findStoredStatAnnotation(y, NULL)$name)
    }
    want <- pick(obj$plain)
    expect_identical(want, rep("treated_vs_control", 2L))
    expect_identical(pick(obj$newest), want)
    expect_identical(pick(obj$first), want)
    ## Only a detection result: plotFeature() picks none.
    only <- detected()
    expect_null(MastroLab:::.findStoredStatAnnotation(only, NULL))
})

test_that("plots without a name draw the newest test result", {
    skipIfFastTests()
    obj <- readerObjects()
    for (fn in list(plotVolcano, plotEffects, plotPValues)) {
        want <- plotData(fn(obj$plain))
        expect_identical(plotData(fn(obj$newest)), want)
        expect_identical(plotData(fn(obj$first)), want)
    }
    want <- plotData(plotFeature(obj$plain, group = "group"))
    expect_identical(plotData(plotFeature(obj$newest, group = "group")), want)
    expect_identical(plotData(plotFeature(obj$first, group = "group")), want)
    ## Named, plotFeature() draws the features with the smallest detection
    ## p-values, without a bracket (it is not a contrast of values).
    p <- plotFeature(obj$newest, group = "group", result = detectionName,
                     topN = 3L)
    tbl <- stored(obj$newest)
    act <- rownames(tbl)
    expect_setequal(unique(as.character(plotData(p)$feature)),
                    act[order(tbl$pValue)][1:3])
})

test_that("reportResults() keeps its other results and adds the detection", {
    skipIfFastTests()
    obj <- readerObjects()
    a <- reportResults(obj$plain, verbose = FALSE)
    for (b in list(reportResults(obj$newest, verbose = FALSE),
                   reportResults(obj$first, verbose = FALSE))) {
        expect_identical(b$featureResults$treated_vs_control,
                         a$featureResults$treated_vs_control)
        det <- b$featureResults[[detectionName]]
        expect_identical(det$metadata$verb, "testDetection")
        expect_identical(nrow(det$topTable), 15L)
        expect_identical(b$modelValidations, a$modelValidations)
    }
})

## The detection sentences of a methods text: what methodsText() adds for
## the detection results of `x`.
detectionSentences <- function(x) {
    MastroLab:::.describeDetectionResults(provenance(x, asList = TRUE))$text
}

test_that("methodsText() adds a paragraph for detection and changes no other", {
    obj <- readerObjects()
    a <- methodsText(obj$plain)$paragraphs
    for (y in list(obj$newest, obj$first)) {
        b <- methodsText(y)$paragraphs
        added <- detectionSentences(y)
        expect_length(added, 1L)
        expect_identical(b[names(a)], a)
        expect_identical(setdiff(names(b), names(a)), "Detection test")
        expect_identical(b[["Detection test"]], added)
    }
    ## One convention in each paragraph: the contrast's "p < 0.05" stays in
    ## its own; the detection paragraph says "at most" throughout.
    expect_match(a[["Statistical and multivariate analysis"]],
                 "p < 0.05", fixed = TRUE)
    txt <- detectionSentences(obj$newest)
    expect_no_match(txt, "<", fixed = TRUE)
    expect_match(txt, "Fisher's exact test", fixed = TRUE)
    expect_match(txt, paste(
        "8 features were called: their adjusted p-value was at most alpha."
    ), fixed = TRUE)
    ## The counting rule and its sources, attributed as they are.
    expect_match(txt, paste(
        "8 of the 30 tested features counted in the BH adjustment at alpha =",
        "0.05: those whose smallest possible p-value, given how many compared",
        "samples detected them in total, was at most alpha."
    ), fixed = TRUE)
    expect_match(txt, paste(
        "Leaving out the tests that cannot reach significance is Tarone's",
        "idea (doi:10.2307/2531456), which Gilbert used with the false",
        "discovery rate (doi:10.1111/j.1467-9876.2005.00475.x), both with a",
        "stricter threshold than this one; the rule is valid because it",
        "depends only on the total number of samples with a peak, on which",
        "the exact test conditions, so that it is independent of the test",
        "under the null hypothesis (doi:10.1073/pnas.0914005107)."
    ), fixed = TRUE)
    expect_no_match(txt, "(Tarone|Gilbert)'s (procedure|method|rule)")
    ## One sample in a group; features set aside by a detection rule are
    ## said to be tested, before the count of tested features.
    log <- provenance(obj$newest, asList = TRUE)
    e <- log[[length(log)]]
    e$diagnostics$nNumerator <- 1L
    e$diagnostics$nRescued <- 16L
    edited <- MastroLab:::.describeDetectionEntry(e)
    expect_match(edited, "\"treated\" (1 sample) and \"control\" (6 samples)",
                 fixed = TRUE)
    e$diagnostics$nCalled <- 0L
    expect_match(MastroLab:::.describeDetectionEntry(e),
                 " No feature was called. ", fixed = TRUE)
    expect_match(edited, paste(
        "Besides the 14 active features, the 16 features that",
        "`filterFeatures()` had set aside only for being detected in too few",
        "samples were tested, 30 in all. 8 of the 30 tested features"
    ), fixed = TRUE)
    ## Its references are full entries of the citation catalog.
    mt <- methodsText(obj$newest)
    expect_identical(mt$doiOnly, character())
    cited <- vapply(seq_along(mt$citations), function(i) {
        tolower(paste(mt$citations[i]$doi, collapse = ""))
    }, "")
    for (doi in c("10.2307/2340521", "10.2307/2531456",
                  "10.1111/j.1467-9876.2005.00475.x",
                  "10.1073/pnas.0914005107")) {
        bib <- mt$citations[which(cited == doi)]
        expect_length(bib, 1L)
        expect_gte(length(bib$author), 1L)
        expect_match(as.character(bib$year), "^(1922|1990|2005|2010)$")
    }
    bourgon <- mt$citations[which(cited == "10.1073/pnas.0914005107")]
    expect_identical(as.character(bourgon$author$family),
                     c("Bourgon", "Gentleman", "Huber"))
    tbl <- stored(obj$newest)
    meta <- S4Vectors::metadata(tbl)
    expect_match(txt, sprintf("%d of the %d tested features counted",
                              meta$nCounted, sum(tbl$tested)), fixed = TRUE)
    ## The two-part test names its value layer and its assignments.
    skipIfFastTests()
    two <- detect(obj$plain, method = "twoPart", name = "two")
    txt2 <- detectionSentences(two)
    expect_match(txt2, "two-part", fixed = TRUE)
    expect_match(txt2, "all 924 assignments", fixed = TRUE)
    expect_no_match(txt2, "doi:10.2202/1544-6115.1585", fixed = TRUE)
    drawn <- detect(detectionFixture(nPer = 11L), method = "twoPart",
                    nPermutations = 99L)
    txt3 <- detectionSentences(drawn)
    expect_match(txt3, "99 random assignments", fixed = TRUE)
    expect_match(txt3, paste(
        "seed = 42, kinds of random number generator \"Mersenne-Twister\",",
        "\"Inversion\", \"Rejection\";"
    ), fixed = TRUE)
    expect_match(txt3, "doi:10.2202/1544-6115.1585", fixed = TRUE)
    ## Features set aside by a detection rule, on a real object.
    rule <- detect(byDetectionRule())
    expect_match(detectionSentences(rule), paste(
        "Besides the 14 active features, the 16 features that",
        "`filterFeatures()` had set aside only for being detected in too few",
        "samples were tested, 30 in all."
    ), fixed = TRUE)
    ## Only a detection result: the lineage paragraph says so.
    only <- obj$only
    pre <- methodsText(only)$paragraphs[["Data pretreatment"]]
    expect_match(pre, "other than a detection test", fixed = TRUE)
})

test_that("the other readers of stored results handle a detection result", {
    skipIfFastTests()
    obj <- readerObjects()
    y <- obj$newest
    ## The round trip through a SummarizedExperiment keeps it.
    back <- asMastro(asSummarizedExperiment(y, verbose = FALSE),
                     verbose = FALSE)
    expect_identical(results(back, detectionName),
                     results(y, detectionName))
    ## exportMetaboanalyst() writes the values only: the same file.
    f1 <- tempfile(fileext = ".csv")
    f2 <- tempfile(fileext = ".csv")
    exportMetaboanalyst(obj$plain, f1, verbose = FALSE)
    exportMetaboanalyst(y, f2, verbose = FALSE)
    expect_identical(readLines(f2), readLines(f1))
    ## suggested() reads assessments only and says so.
    expect_error(suggested(y, result = detectionName), "mastroAssessment",
                 class = "mastro_error_input")
})

## ---- Messages and the level ----------------------------------------------

## The messages of one call, as text.
messagesOf <- function(expr) {
    msgs <- character()
    withCallingHandlers(expr, message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    paste(msgs, collapse = " ")
}

test_that("the message gives the smallest p-value the design can give", {
    x4 <- detectionFixture(nPer = 4L)
    txt <- messagesOf(testDetection(x4, contrast = c("treated", "control")))
    expect_match(txt, "can give is 0.029.", fixed = TRUE)
    expect_match(txt, "counted in the adjustment", fixed = TRUE)
    ## Those that did not count could not be judged, which is not evidence.
    expect_match(txt, paste(
        "They could not be judged with this number of samples, which is not",
        "evidence that they do not differ."
    ), fixed = TRUE)
    ## When every tested feature counts, the message says only that.
    expect_identical(
        MastroLab:::.countedNote(
            list(method = "fisher", nCounted = 4L, nNotCounted = 0L)
        ),
        "All 4 tested feature(s) counted in the adjustment."
    )
    ## Features set aside by a detection rule are counted in the message.
    skipIfFastTests()
    y <- byDetectionRule()
    txt <- messagesOf(testDetection(y, contrast = c("treated", "control")))
    expect_match(txt, "set aside by a detection rule only", fixed = TRUE)
})

test_that("which features count, and so the adjusted p, depend on alpha", {
    x <- detectionFixture()
    a <- stored(detected())
    b <- stored(detect(x, alpha = 0.01))
    expect_identical(b$counted, a$minPValue <= 0.01)
    expect_gt(sum(a$counted), sum(b$counted))
    both <- a$counted & b$counted
    expect_true(any(b$adjPValue[both] < a$adjPValue[both]))
    expect_identical(S4Vectors::metadata(b)$alpha, 0.01)
    ## At the boundary: 3 against 3 at alpha = 0.10, the smallest possible
    ## p-value of a perfect split (0.10) counts, and the split is called.
    t3 <- stored(detect(detectionFixture(nPer = 3L), alpha = 0.10))
    expect_true(all(t3[1:6, "counted"]))
})

test_that("an adjusted p-value equal to alpha is called: column called", {
    ## 3 against 3 at alpha = 0.10: four perfect splits (p = 0.10, the
    ## smallest p-value of the design) and a feature detected everywhere,
    ## which does not count. A split's adjusted p-value is 0.10 in exact
    ## arithmetic and 0.10000000000000003 as computed: `called` holds the
    ## comparison that counts features; comparing the numbers would not.
    det <- rbind(matrix(rep(c(TRUE, TRUE, TRUE, FALSE, FALSE, FALSE), 4L),
                        4L, byrow = TRUE), TRUE)
    vals <- ifelse(det, 1000, NA_real_)
    dimnames(vals) <- list(sprintf("F%d", 1:5), sprintf("S%d", 1:6))
    x <- MastroExperiment(vals, colData = data.frame(
        group = rep(c("a", "b"), each = 3L), row.names = colnames(vals)
    ), verbose = FALSE)
    y <- NULL
    txt <- messagesOf(
        y <- testDetection(x, contrast = c("a", "b"), alpha = 0.10)
    )
    tbl <- stored(y, "a_vs_b_detection")
    expect_equal(tbl$adjPValue[1:4], rep(0.10, 4L))
    expect_false(any(tbl$adjPValue[1:4] <= 0.10))
    expect_identical(tbl$called, c(rep(TRUE, 4L), FALSE))
    expect_identical(S4Vectors::metadata(tbl)$nCalled, 4L)
    expect_match(txt, ": 4 called at BH-adjusted p <= 0.1.", fixed = TRUE)
})

test_that("the two-part message tells the limit cells from absent values", {
    skipIfFastTests()
    ## Set aside by detection, then processed: the processed layer holds no
    ## values for those features.
    x <- transformValues(byDetectionRule(), method = "log", verbose = FALSE)
    txt <- messagesOf(testDetection(x, contrast = c("treated", "control"),
                                    method = "twoPart"))
    expect_match(txt, "have no value in layer", fixed = TRUE)
    y <- testDetection(x, contrast = c("treated", "control"),
                       method = "twoPart", verbose = FALSE)
    meta <- S4Vectors::metadata(stored(y))
    expect_gt(meta$nNotInLayer, 0L)
    tbl <- stored(y)
    expect_identical(tbl["F01", "detectedNoValue"], 6L)
    ## A complete table: only the values can differ.
    full <- detectionFixture()[sprintf("F%02d", 9:18), ]
    txt <- messagesOf(testDetection(full, contrast = c("treated", "control"),
                                    method = "twoPart"))
    expect_match(txt, "only the values can differ", fixed = TRUE)
})

test_that("combineIonModes() drops a detection result like any other", {
    skipIfFastTests()
    a <- detected()
    b <- detect(detectionFixture(seed = 12L))
    SummarizedExperiment::rowData(a)$ionMode <- "positive"
    SummarizedExperiment::rowData(b)$ionMode <- "negative"
    both <- combineIonModes(a, b, verbose = FALSE)
    expect_identical(nrow(results(both)), 0L)
    ## The combined object can be tested again.
    again <- stored(detect(both))
    expect_identical(nrow(again), 60L)
})

## ---- Full tier: the report, the multiverse, scientific validity ----------

test_that("the HTML report has a section for the detection result", {
    skipIfFastTests()
    skip_if_not_installed("rmarkdown")
    skip_if_not_installed("knitr")
    skip_if(!rmarkdown::pandoc_available(), "pandoc not available")
    y <- readerObjects()$newest
    htmlFile <- tempfile(fileext = ".html")
    reportResults(y, outputFile = htmlFile, verbose = FALSE)
    html <- paste(readLines(htmlFile, warn = FALSE), collapse = "\n")
    expect_match(html, paste0("Detection: <code>", detectionName), fixed = TRUE)
    expect_match(html, "Univariate analysis: <code>treated_vs_control",
                 fixed = TRUE)
})

test_that("assessRobustness() is unaffected by a stored detection result", {
    skipIfFastTests()
    x <- filterFeatures(qcMetrics(exampleData(), verbose = FALSE),
                        verbose = FALSE)
    run <- function(y) {
        suppressWarnings(assessRobustness(
            y, group = "group", contrast = c("treated", "control"),
            normalization = c("pqn", "median"), transformation = "log",
            seed = 3L, verbose = FALSE
        ))
    }
    a <- stored(run(x), "robustness")
    b <- stored(run(detect(x)), "robustness")
    expect_identical(b$pipelineTable, a$pipelineTable)
    expect_identical(b$sentence, a$sentence)
})

## Invented data for the validity checks: `nPer` samples per group, `nNull`
## features detected with the same probability in both groups (drawn
## between 5% and 100%), and `nOnOff` features detected in every sample of
## one group and in none of the other.
validityData <- function(seed, nPer, nNull = 40L, nOnOff = 0L) {
    withr::local_seed(seed)
    n <- 2L * nPer
    pDet <- stats::runif(nNull, 0.05, 1)
    det <- matrix(stats::runif(nNull * n) < pDet, nNull)
    onOff <- rep(c(TRUE, FALSE), each = nPer)
    det <- rbind(det, matrix(rep(onOff, nOnOff), nrow = nOnOff, ncol = n,
                             byrow = TRUE))
    vals <- matrix(stats::rlnorm(length(det), 10, 0.4), nrow(det))
    vals[!det] <- NA
    dimnames(vals) <- list(sprintf("F%03d", seq_len(nrow(vals))),
                           sprintf("S%02d", seq_len(n)))
    MastroExperiment(
        vals, colData = data.frame(
            group = rep(c("a", "b"), each = nPer), row.names = colnames(vals)
        ),
        verbose = FALSE
    )
}

test_that("with no difference anywhere, few data sets get any call", {
    skipIfFastTests()
    ## 400 data sets at 6 per group: at least one call in at most 5%.
    for (m in c("fisher", "twoPart")) {
        anyCall <- vapply(seq_len(400L), function(i) {
            y <- testDetection(validityData(1000L + i, 6L),
                               contrast = c("a", "b"), method = m,
                               verbose = FALSE)
            any(stored(y, "a_vs_b_detection")$called)
        }, logical(1))
        expect_lte(mean(anyCall), 0.05, label = m)
    }
})

test_that("planted on/off features are found at 8 per group", {
    skipIfFastTests()
    for (m in c("fisher", "twoPart")) {
        found <- vapply(seq_len(100L), function(i) {
            y <- testDetection(validityData(2000L + i, 8L, nOnOff = 5L),
                               contrast = c("a", "b"), method = m,
                               verbose = FALSE)
            tbl <- stored(y, "a_vs_b_detection")
            sum(tbl$called[41:45])
        }, numeric(1))
        expect_gte(mean(found), 4.75, label = m)
    }
})

## ---- The example table (inst/extdata/D1_detection_two_groups.csv) -------

test_that("the example table is what its note says", {
    ## (The fixture is a checked copy of the shipped file: test-readTable.R.)
    x <- detectionExample()
    expect_identical(dim(x), c(40L, 12L))
    expect_identical(as.vector(table(x$group)), c(6L, 6L))
    vs <- valueStatus(x)
    expect_identical(sum(vs == "belowLOQ"), 4L)
    expect_true(all(rownames(vs)[rowSums(vs == "belowLOQ") > 0L] %in%
                        c("M20", "M21")))
    ctl <- x$group == "control"
    det <- vs != "notDetected"
    expect_equal(unname(rowSums(det[1:7, ctl])), c(0, 0, 0, 6, 1, 2, 1))
    expect_equal(unname(rowSums(det[1:7, !ctl])), c(6, 6, 6, 0, 6, 6, 6))
    ## The article's numbers: the smallest p of 6 against 6, and the
    ## features whose smallest possible p cannot reach alpha do not count.
    tbl <- stored(example05())
    meta <- S4Vectors::metadata(tbl)
    ## A value below the limit of quantification counts as detected.
    expect_identical(tbl["M20", "detectedDenominator"],
                     sum(vs["M20", ctl] != "notDetected"))
    expect_identical(signif(meta$minPValueDesign, 2), 0.0022)
    expect_identical(tbl$counted, tbl$minPValue <= meta$alpha)
    expect_gt(meta$nNotCounted, 0L)
    expect_true(all(tbl[c("M01", "M02", "M03", "M04"), "called"]))
    ## The article's example: M06, detected in 8 of the 12 samples (6 of 6
    ## and 2 of 6), can at best get 0.061, and does not count at 0.05.
    expect_identical(tbl["M06", "detectedNumerator"] +
                         tbl["M06", "detectedDenominator"], 8L)
    expect_identical(signif(tbl["M06", "minPValue"], 2L), 0.061)
    expect_false(tbl["M06", "counted"])
})

## ---- The two-part test at every group size -------------------------------

test_that("the two-part test runs with one or two samples in a group", {
    one <- function(det, nNum) {
        twoPartOne(det, vals = ifelse(det, seq_along(det), NA),
                   inNum = seq_along(det) <= nNum)
    }
    ## One against one: two assignments, mirrors of each other.
    a <- one(c(TRUE, FALSE), 1L)
    expect_identical(a$nAssignments, 2)
    expect_equal(a$pValue, 1)
    expect_equal(a$designMinP, 1)
    ## Two against two: six assignments; one against six: seven.
    b <- one(c(TRUE, TRUE, FALSE, FALSE), 2L)
    expect_equal(b$pValue, 2 / 6)
    expect_equal(b$designMinP, 2 / 6)
    d <- one(c(TRUE, rep(FALSE, 6L)), 1L)
    expect_equal(d$designMinP, 1 / 7)
    expect_equal(d$pValue, 1 / 7)
    skipIfFastTests()
    ## Through the verb: one against one, and ten against ten (184,756
    ## assignments, all of them).
    x <- filterSamples(detectionFixture(),
                       exclude = sprintf("S%02d", c(2:6, 8:12)),
                       verbose = FALSE)
    t1 <- stored(detect(x, method = "twoPart"))
    expect_identical(unique(t1$nNumerator), 1L)
    expect_true(all(t1$pValue[t1$tested] == 1))
    t10 <- stored(detect(detectionFixture(nPer = 10L), method = "twoPart"))
    meta <- S4Vectors::metadata(t10)
    expect_true(meta$exact)
    expect_identical(meta$nAssignments, choose(20, 10))
    expect_equal(meta$minPValueDesign, 2 / choose(20, 10))
    expect_equal(t10["F01", "pValue"], 2 / choose(20, 10))
})

test_that("small p-values are written with an exponent", {
    fmt <- MastroLab:::.formatSmallP
    expect_identical(fmt(2.834e-57), "2.8e-57")
    expect_identical(fmt(9.9e-5), "9.9e-05")
    expect_identical(fmt(1e-4), "0.0001")
    expect_identical(fmt(0.00123), "0.0012")
    expect_identical(fmt(0.01), "0.01")
    expect_identical(fmt(1), "1")
    expect_identical(fmt(NA_real_), "NA")
})
