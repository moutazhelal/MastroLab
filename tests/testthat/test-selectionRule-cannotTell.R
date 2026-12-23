## Underpowered baseline-in-top-group guard (`cannotTell`) and per-feature
## held-out improvement share in `assessDrift()` and `assessNormalization()`.

makeSinusoidalDrift <- function(seed, qcEvery, share, amp, driftSeed) {
    x <- suppressWarnings(suppressMessages(simulateMetabolomics(
        nFeatures = 150L, nSamplesPerGroup = 20L, nBatches = 1L,
        qcEvery = qcEvery, qcBrackets = TRUE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, nInternalStandards = 0L,
        driftStrength = 0, batchShiftSD = 0, dilutionSD = 0,
        mnarRate = 0, marRate = 0, seed = seed
    )))
    if (share > 0) {
        MastroLab:::.withLocalSeed(driftSeed, {
            ord <- x$injectionOrder
            tNorm <- (ord - min(ord)) / diff(range(ord))
            a <- SummarizedExperiment::assay(x, "raw")
            hit <- sample(nrow(a), round(share * nrow(a)))
            for (i in hit) {
                a[i, ] <- a[i, ] * 2^(
                    stats::rnorm(1L, 0, amp) *
                        sin(2 * pi * tNorm + stats::runif(1L, 0, 2 * pi))
                )
            }
            SummarizedExperiment::assay(x, "raw") <- a
        })
    }
    x
}

test_that("assessDrift returns NA when none stays in top group past 10% gain", {
    skipIfFastTests()
    x <- makeSinusoidalDrift(
        seed = 501L, qcEvery = 7L, share = 1, amp = 0.30, driftSeed = 901L
    )
    z <- suppressWarnings(assessDrift(
        x, candidates = c("none", "linear", "loess"),
        nBoot = 400L, seed = 1L, verbose = FALSE
    ))
    res <- results(z, "assessDrift")
    expect_true(res$ranked)
    expect_identical(suggested(z, "assessDrift"), NA_character_)
    expect_true(isTRUE(res$cannotTell))
    expect_match(
        res$summary, "the comparison cannot tell with these data", fixed = TRUE
    )
    expect_true("none" %in% res$topGroup)
    expect_gt(res$diagnostics$improvedFeatureShare[["loess"]], 0.4)
})

test_that("assessDrift suggests none under no drift without caveat", {
    skipIfFastTests()
    x <- makeSinusoidalDrift(
        seed = 501L, qcEvery = 4L, share = 0, amp = 0, driftSeed = 901L
    )
    z <- suppressWarnings(assessDrift(
        x, candidates = c("none", "linear", "loess"),
        nBoot = 200L, seed = 1L, verbose = FALSE
    ))
    res <- results(z, "assessDrift")
    expect_true(res$ranked)
    expect_identical(suggested(z, "assessDrift"), "none")
    expect_false(isTRUE(res$cannotTell))
    expect_false(grepl("median held-out QC RSD stayed flat", res$summary))
    expect_true("improvedFeatureShare" %in% colnames(res$table))
    expect_identical(res$diagnostics$improvedFeatureShare[["none"]], 0)
})

test_that("assessDrift reports minority-feature share when median is flat", {
    skipIfFastTests()
    x <- makeSinusoidalDrift(
        seed = 501L, qcEvery = 4L, share = 0.2, amp = 0.60, driftSeed = 901L
    )
    z <- suppressWarnings(assessDrift(
        x, candidates = c("none", "linear", "loess"),
        nBoot = 200L, seed = 1L, verbose = FALSE
    ))
    res <- results(z, "assessDrift")
    expect_true(res$ranked)
    expect_true("improvedFeatureShare" %in% colnames(res$table))
    expect_true(is.numeric(res$diagnostics$improvedFeatureShare))
    expect_gt(res$diagnostics$improvedFeatureShare[["loess"]], 0.15)
    expect_match(
        res$summary, "median held-out QC RSD stayed flat", fixed = TRUE
    )
    expect_match(res$summary, "of features", fixed = TRUE)
})

test_that("assessNormalization withholds none past 10% gain over none", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 180L, nSamplesPerGroup = 10L, nBatches = 2L,
        qcEvery = 3L, nInternalStandards = 10L, seed = 2026L
    )
    sim <- suppressWarnings(correctDrift(sim, method = "none", verbose = FALSE))
    qSim <- suppressWarnings(
        qcMetrics(sim, from = "driftCorrected", verbose = FALSE)
    )
    sim <- suppressWarnings(filterFeatures(qSim, verbose = FALSE))
    z <- suppressWarnings(assessNormalization(
        sim,
        candidates = c("none", "pqn", "mdfc"),
        measuredFactor = "osmolality",
        nBoot = 1000L, seed = 42L, verbose = FALSE
    ))
    res <- results(z, "assessNormalization")
    expect_true(res$ranked)
    expect_identical(suggested(z, "assessNormalization"), NA_character_)
    expect_true(isTRUE(res$cannotTell))
    expect_match(
        res$summary, "the comparison cannot tell with these data", fixed = TRUE
    )
})

test_that("assessPipelines drift gate withholds when drift cannot tell", {
    skipIfFastTests()
    x <- makeSinusoidalDrift(
        seed = 501L, qcEvery = 7L, share = 1, amp = 0.30, driftSeed = 901L
    )
    out <- suppressWarnings(assessPipelines(
        x, drift = c("none", "linear", "loess"), transformation = "log",
        nBoot = 400L, seed = 1L, verbose = FALSE
    ))
    joint <- results(out, "assessPipelines")
    expect_true(joint$ranked)
    expect_null(suggested(out))
    expect_identical(joint$suggested, NA_character_)
    expect_true(length(joint$passingPipelines) >= 2L)
    expect_match(
        joint$summary, "drift comparison cannot tell with these data",
        fixed = TRUE
    )
})

test_that(".selectWithHalves preserves cannotTell when nBoot is 2 or 3", {
    res <- MastroLab:::.selectWithHalves(
        scores = c(none = 10, linear = 6),
        bootScores = rbind(none = c(10, 10, 10), linear = c(12, 3, 6)),
        complexity = c(none = 0L, linear = 1L),
        baselineId = "none",
        margin = 0.10
    )
    expect_true(isTRUE(res$cannotTell))
    expect_true(isTRUE(res$notCheckedOnHalves))
    expect_null(res$candidateSet)
    expect_identical(res$suggested, NA_character_)
    expect_match(res$summary, "needs at least 4 resamples", fixed = TRUE)
    expect_match(
        res$summary, "cannot tell with these data", fixed = TRUE
    )
    expect_false(grepl(
        "does not show that any candidate improves", res$summary, fixed = TRUE
    ))
})
