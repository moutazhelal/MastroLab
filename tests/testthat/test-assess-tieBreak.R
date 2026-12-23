## Complexity tie-break reporting: the suggestion is the simplest method in
## the top group; when that is not the best-scoring one, the result says so,
## names the best-scoring method with both scores, and stores `bestId` and
## `wonByTieBreak`.

## "a" (simpler) and "b" (best on the point scores) inside the top group,
## "r" far behind; the resamples keep "a" in the top group in both halves.
## Each check marks the tie-break after its halves.
tieRule <- function(scoreB = 4.9) {
    scores <- c(r = 10, a = 5, b = scoreB)
    boot <- rbind(r = rep(10, 10), a = rep(5, 10), b = rep(scoreB, 10))
    MastroLab:::.markTieBreak(MastroLab:::.selectWithHalves(
        scores, boot, complexity = c(r = 0L, a = 1L, b = 2L),
        baselineId = "r", baselineIsNone = FALSE, unitLabel = "log2 SD"
    ), scores, "log2 SD")
}

test_that("a method suggested only by the tie-break says so", {
    rule <- tieRule()
    expect_identical(rule$suggested, "a")
    expect_identical(rule$bestId, "b")
    expect_true(rule$wonByTieBreak)
    expect_match(
        rule$summary,
        paste(
            "\"a\" is suggested because it is the simplest method in the top",
            "group, not because it scored best: \"b\" scored best",
            "(4.9 log2 SD, against 5 log2 SD for \"a\")."
        ),
        fixed = TRUE
    )
    fields <- MastroLab:::.tieBreakFields(rule)
    expect_identical(fields, list(bestId = "b", wonByTieBreak = TRUE))
})

test_that("a method that scored best is not said to win by the tie-break", {
    rule <- tieRule(scoreB = 5.2)
    expect_identical(rule$suggested, "a")
    expect_identical(rule$bestId, "a")
    expect_false(rule$wonByTieBreak)
    expect_false(grepl("tie", rule$summary, fixed = TRUE))
    expect_false(grepl("not because it scored best", rule$summary))
    expect_identical(
        MastroLab:::.tieBreakFields(NULL),
        list(bestId = NA_character_, wonByTieBreak = FALSE)
    )
})

test_that("no method named: nothing won by the tie-break", {
    scores <- c(r = 10, a = 5, b = 4.9)
    boot <- rbind(
        r = rep(10, 10), a = c(rep(4.9, 5), rep(6.9, 5)), b = rep(4.9, 10)
    )
    rule <- MastroLab:::.markTieBreak(MastroLab:::.selectWithHalves(
        scores, boot, complexity = c(r = 0L, a = 1L, b = 2L),
        baselineId = "r", baselineIsNone = FALSE
    ), scores)
    expect_identical(rule$suggested, NA_character_)
    expect_false(rule$wonByTieBreak)
    expect_false(grepl("not because it scored best", rule$summary))
})

test_that("the stored normalization result says it won by the tie-break", {
    skipIfFastTests()
    ## Using the data and call of test-criteria.R: "pqn" is suggested
    ## over the better-scoring "mdfc" by its evidence grade, in one tier.
    MastroLab:::.withLocalSeed(2026L, {
        nF <- 240L
        grp <- rep(c("A", "B"), each = 16L)
        nSt <- length(grp)
        nQC <- 8L
        lvl <- stats::rnorm(nF, 12, 1.8)
        changed <- seq_len(nF) <= (nF / 4L)
        grpEff <- 2.0 * outer(changed, grp == "B")
        bio <- matrix(stats::rnorm(nF * nSt, 0, 0.22), nF)
        undil <- lvl + grpEff + bio
        dil <- stats::runif(nSt, -0.9, 0.9)
        coll <- sweep(undil, 2L, dil, "+")
        pool <- log2(rowMeans(2^coll))
        qcs <- matrix(pool, nF, nQC)
        measLog <- cbind(coll, qcs) +
            matrix(stats::rnorm(nF * (nSt + nQC), 0, 0.08), nF)
        mat <- 2^measLog
        rownames(mat) <- sprintf("F%03d", seq_len(nF))
        colnames(mat) <- sprintf("S%02d", seq_len(ncol(mat)))
        osm <- c(2^(dil + stats::rnorm(nSt, 0, 0.06)), rep(1, nQC))
        cd <- data.frame(
            sampleType = c(rep("study", nSt), rep("pooledQC", nQC)),
            group = c(grp, rep(NA_character_, nQC)),
            osmolality = osm,
            row.names = colnames(mat),
            stringsAsFactors = FALSE
        )
        me <- MastroExperiment(assays = list(raw = mat), colData = cd)
    })
    out <- assessNormalization(
        me,
        candidates = c(
            "none", "totalSum", "median", "pqn", "mdfc",
            "measuredFactor", "classQuantile"
        ),
        measuredFactor = "osmolality", group = "group", nBoot = 10000L,
        seed = 99L, verbose = FALSE
    )
    res <- results(out, "assessNormalization")
    expect_identical(res$suggested, "pqn")
    expect_identical(res$bestId, "mdfc")
    expect_true(res$wonByTieBreak)
    expect_match(res$summary, "\"mdfc\" scored best", fixed = TRUE)
})

test_that("the joint check stores the two fields as well", {
    skipIfFastTests()
    x <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 2026L
    )
    ## Unranked (normalization without a measured factor): NA and FALSE.
    res <- results(suppressWarnings(assessPipelines(
        x, normalization = c("none", "median"), transformation = "log",
        nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_false(res$ranked)
    expect_identical(res$bestId, NA_character_)
    expect_false(res$wonByTieBreak)
    ## Ranked on the measured-factor route: the best-scoring pipeline.
    res <- results(suppressWarnings(assessPipelines(
        x, normalization = c("none", "median", "pqn"), transformation = "log",
        measuredFactor = "osmolality", nBoot = 40L, seed = 1L, verbose = FALSE
    )), "assessPipelines")
    expect_true(res$ranked)
    tb <- res$table
    best <- tb$candidate[tb$suggestable][which.min(
        tb$primaryScore[tb$suggestable]
    )]
    expect_identical(res$bestId, best)
    expect_identical(res$wonByTieBreak, !identical(res$suggested, best))
})

test_that("the drift check and its gate in the joint check say so", {
    skipIfFastTests()
    ## "none" stays in the top group; "linear" scored best by <= 10%
    ## (improvements above 10% trigger the cannot-tell withhold instead of
    ## naming "none").
    y <- simulateMetabolomics(
        nFeatures = 60L, nSamplesPerGroup = 10L, nBatches = 1L, qcEvery = 3L,
        driftStrength = 0.35, seed = 2L
    )
    expect_message(
        out <- suppressWarnings(assessDrift(
            y, candidates = c("none", "linear"), nBoot = 200L, seed = 3L
        )),
        "\"linear\"\\s+scored\\s+best"
    )
    res <- results(out, "assessDrift")
    expect_identical(res$suggested, "none")
    expect_identical(res$bestId, "linear")
    expect_true(res$wonByTieBreak)
    expect_match(
        res$summary,
        paste(
            "\"none\" is suggested because it is the simplest method in the",
            "top group, not because it scored best: \"linear\" scored best"
        ),
        fixed = TRUE
    )
    ## The joint check's drift gate carries it to the pipelines.
    joint <- results(suppressWarnings(assessPipelines(
        y, drift = c("none", "linear"), transformation = "log", nBoot = 200L,
        seed = 3L, verbose = FALSE
    )), "assessPipelines")
    expect_identical(joint$suggested, "P01")
    expect_identical(joint$bestId, "P02")
    expect_true(joint$wonByTieBreak)
})

test_that("the joint check's measured-factor route says so as well", {
    ## As in test-assessPipelines-measuredFactorRoute.R: on the factor's
    ## axis "a" (simpler) and "b" (best on the point scores); both halves
    ## and all resamples name "a".
    ids <- c("r", "a", "b")
    na3 <- stats::setNames(rep(NA_real_, 3L), ids)
    naB <- matrix(NA_real_, 3L, 10L, dimnames = list(ids, NULL))
    sc <- list(
        rms = na3, med = na3, dec = na3, stRLE = na3,
        mf = c(r = 10, a = 5, b = 4.9), bRms = naB, bDec = naB,
        bMf = rbind(r = rep(10, 10), a = rep(4.9, 10), b = rep(4.9, 10))
    )
    ok <- list(status = "ok", reason = "")
    plain <- list(usesLabels = FALSE, baselineOnly = FALSE)
    flags <- list(
        varied = "normalization", hasQCs = FALSE, hasMF = TRUE, refId = "r",
        refRec = NULL, refSteps = NULL,
        selfRef = c(r = FALSE, a = FALSE, b = FALSE),
        compared = list(
            recs = list(r = ok, a = ok, b = ok),
            metas = list(plain, plain, plain), ids = ids
        )
    )
    rule <- MastroLab:::.rulePipelineAxes(
        sc, ids, c(r = TRUE, a = TRUE, b = TRUE), c(r = 0L, a = 1L, b = 2L),
        NULL, flags, 0.10
    )$rule
    expect_true(rule$agreement$agreed)
    expect_identical(rule$suggested, "a")
    expect_identical(rule$bestId, "b")
    expect_true(rule$wonByTieBreak)
    expect_match(rule$summary, "\"b\" scored best", fixed = TRUE)
})

test_that("the imputation check says when its method won by the tie-break", {
    skipIfFastTests()
    ## The package example data on its log layer, 20 masks, seed 3, with
    ## candidates c("min", "knnSample", "nipals"): "knnSample" is the simplest
    ## method in the top group, "nipals" scored best.
    ex <- suppressMessages(filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    ))
    exLog <- suppressMessages(transformValues(
        ex, method = "log", verbose = FALSE
    ))
    res <- results(suppressWarnings(assessImputation(
        exLog, candidates = c("min", "knnSample", "nipals"),
        nRepeats = 20L, nBoot = 400L, seed = 3L, verbose = FALSE
    )), "assessImputation")
    expect_identical(res$suggested, "knnSample")
    expect_identical(res$bestId, "nipals")
    expect_true(res$wonByTieBreak)
    expect_match(
        res$summary,
        paste(
            "\"knnSample\" is suggested because it is the simplest method in",
            "the top group, not because it scored best: \"nipals\" scored best"
        ),
        fixed = TRUE
    )
    expect_match(res$summary, "log2 RMSE, against", fixed = TRUE)
})
