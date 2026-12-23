test_that("assessRobustness integrates with assessPipelines and keeps layers", {
    skipIfFastTests()
    ## Joint mode holds out every QC and refits the glog pipelines once per
    ## QC. The fast tier runs a compact one-batch cohort with 3 pooled QCs and
    ## internal standards, varying two stages (4 pipelines); the full tier runs
    ## exampleData() and also varies the imputation (8 pipelines).
    ## The passing set comes from the same rule on both (normalization varies
    ## without a measured factor, so it is not gated).
    imputers <- if (isFullTests()) c("halfMin", "qrilc") else "halfMin"
    cohort <- if (isFullTests()) {
        exampleData()
    } else {
        simulateMetabolomics(
            nFeatures = 120L, nSamplesPerGroup = 8L, nBatches = 1L,
            nDiff = 12L, log2FoldChange = 1.2, qcEvery = 8L,
            nInternalStandards = 10L, includeDilutionSeries = FALSE,
            seed = 2026L
        )
    }
    ex <- qcMetrics(cohort, verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    ex <- assessPipelines(
        ex,
        normalization = c("pqn", "mdfc"),
        transformation = c("log", "glog"),
        imputation = imputers,
        nBoot = 40L, seed = 101L, verbose = FALSE
    )
    layersBefore <- SummarizedExperiment::assayNames(ex)

    expect_message(
        ex <- assessRobustness(
            ex,
            group = "group",
            contrast = c("treated", "control"),
            seed = 101L,
            verbose = TRUE
        ),
        "Across"
    )
    expect_identical(SummarizedExperiment::assayNames(ex), layersBefore)

    rob <- results(ex, "robustness")
    expect_s3_class(rob, "mastroRobustness")
    expect_output(print(rob), "mastroRobustness: robustness")
    expect_output(print(rob), "Stage variance")
    expect_gte(length(rob$okPipelines), 2L)
    expect_equal(nrow(rob$leaveOneOut), length(rob$okPipelines))
    expect_true(all(rob$leaveOneOut$jaccardWithFull >= 0))
    expect_true(all(rob$leaveOneOut$jaccardWithFull <= 1))

    fTbl <- results(ex, "robustness_features")
    expect_s4_class(fTbl, "DataFrame")
    expect_equal(nrow(fTbl), nrow(ex))
    expect_true(all(
        c(
            "propSig", "weightedPropSig", "janusFlag", "pcPValue",
            "pcAdjPValue", "medianEffect", "classification", "status"
        ) %in% colnames(fTbl)
    ))
    okRows <- fTbl$status == "ok"
    expect_true(all(fTbl$pcPValue[okRows] >= 0 & fTbl$pcPValue[okRows] <= 1))
    expect_true(all(
        rob$stepVariance$eta2Percent >= 0 & rob$stepVariance$eta2Percent <= 100
    ))
    expect_gt(sum(rob$stepVariance$eta2Percent), 50)
    ## Normalization (without a measured factor), transformation, and
    ## imputation vary, and none of them is gated: no QC gate was applied,
    ## and the set is called ungated.
    expect_false(results(ex, "assessPipelines")$diagnostics$qcGateApplied)
    expect_true(rob$flags$ungated)
    expect_match(rob$sentence, "ungated pipeline(s) ran", fixed = TRUE)
    expect_no_match(rob$sentence, "quality-passing")
})

test_that("a robustness run over an ungated set says it is ungated", {
    skipIfFastTests()
    ## The transformation varies and the fixed imputer, MinProb, needs log
    ## values, so the assessment's reference ("none" at the transformation)
    ## cannot be built and no QC gate is applied: its passing set is every
    ## eligible pipeline, which a robustness run over it must say.
    x <- simulateMetabolomics(
        nFeatures = 30L, nSamplesPerGroup = 6L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 2026L
    )
    x <- suppressWarnings(assessPipelines(
        x, transformation = c("log", "glog"), imputation = "minProb",
        nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    expect_false(results(x, "assessPipelines")$diagnostics$qcGateApplied)
    rob <- results(suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"), seed = 1L,
        verbose = FALSE
    )), "robustness")
    expect_true(rob$flags$ungated)
    expect_match(rob$sentence, "2 of 2 ungated pipeline(s) ran", fixed = TRUE)
    expect_no_match(rob$sentence, "quality-passing")
    expect_match(rob$sentence, "no QC gate", fixed = TRUE)
})

test_that("assessRobustness downweights clones and flags Janus reversals", {
    skipIfFastTests()
    withr::local_seed(602)
    p <- 60L
    nS <- 24L
    grp <- rep(c("control", "treated"), each = 12L)
    logBase <- matrix(
        rnorm(p * nS, mean = 10, sd = 0.25), nrow = p,
        dimnames = list(paste0("M", seq_len(p)), paste0("S", seq_len(nS)))
    )
    ## Asymmetric strong up-regulation in M1..M15, mild +0.55 shift in M16..M22:
    ## under totalSum normalization, total library doubles in treated (~ +1.0
    ## log2 shift), flipping M16..M22 from +0.55 (true up) to ~ -0.45 (false
    ## down = Janus opposite-sign significance vs PQN/MDFC).
    logBase[1:15, grp == "treated"] <- logBase[1:15, grp == "treated"] + 4.2
    logBase[16:22, grp == "treated"] <- logBase[16:22, grp == "treated"] + 0.65
    rawMat <- 2^logBase
    rawMat[25:30, c(1L, 13L)] <- NA_real_

    cd <- data.frame(
        sampleType = "study", group = grp, row.names = colnames(rawMat)
    )
    x <- MastroExperiment(
        list(raw = rawMat), colData = cd, scale = "linear", verbose = FALSE
    )
    x <- filterFeatures(
        x, useQCFlags = FALSE, exclude = "M60", verbose = FALSE
    )

    pipes <- list(
        TS1 = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "log",
            imputeMissing = "halfMin"
        ),
        TS2 = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "log",
            imputeMissing = "min"
        ),
        TS3 = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "glog",
            imputeMissing = "min"
        ),
        PQN = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "halfMin"
        ),
        MDFC = mastroPipeline(
            normalizeSamples = "mdfc", transformValues = "log",
            imputeMissing = "halfMin"
        )
    )

    expect_warning(
        x <- assessRobustness(
            x, group = "group", contrast = c("treated", "control"),
            pipelines = pipes, reference = "PQN", useWeights = TRUE,
            verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    rob <- results(x, "robustness")
    expect_identical(rob$okPipelines, names(pipes))
    expect_equal(rob$referencePipeline, "PQN")
    ## 3 correlated totalSum clones each get lower weight than PQN/MDFC
    expect_lt(
        mean(rob$weights[c("TS1", "TS2", "TS3")]),
        mean(rob$weights[c("PQN", "MDFC")])
    )
    expect_lt(rob$kEffective, 5)

    fs <- rob$featureSummary
    expect_equal(fs["M60", "classification"], "excluded")
    expect_equal(fs["M60", "status"], "excluded")
    ## Strong biomarkers M1..M15 remain positive & significant everywhere
    expect_true(all(fs$classification[1:15] == "robust"))
    ## Mild true-up features M16..M22 flip negative under totalSum -> Janus.
    expect_true(any(fs$janusFlag[16:22]))
    expect_true(all(fs$classification[which(fs$janusFlag)] == "janus"))

    ## Unweighted mode (useWeights = FALSE).
    xUnw <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = pipes, useWeights = FALSE, name = "robUnw",
        verbose = FALSE
    ))
    expect_false(results(xUnw, "robUnw")$useWeights)
})

test_that("assessRobustness supports ANOVA, non-parametric, and multivariate", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    withr::local_seed(603)
    p <- 60L
    nS <- 18L
    grp3 <- rep(c("G1", "G2", "G3"), each = 6L)
    mat <- 2^matrix(
        rnorm(p * nS, mean = 9, sd = 0.3), nrow = p,
        dimnames = list(paste0("F", seq_len(p)), paste0("S", seq_len(nS)))
    )
    mat[1:10, grp3 == "G2"] <- mat[1:10, grp3 == "G2"] * 6
    mat[11:18, grp3 == "G3"] <- mat[11:18, grp3 == "G3"] * 6
    cd <- data.frame(
        sampleType = "study", group = grp3, row.names = colnames(mat)
    )
    x3 <- MastroExperiment(
        list(raw = mat), colData = cd, scale = "linear", verbose = FALSE
    )

    ## Omnibus ANOVA with mixed log + cubeRoot transformations + PCA/PLS-DA
    x3 <- assessRobustness(
        x3, group = "group", analysis = "anova", method = "welch",
        normalization = c("pqn", "mdfc"),
        transformation = c("log", "cubeRoot"),
        includeMultivariate = "both",
        seed = 19L, verbose = FALSE
    )
    rob3 <- results(x3, "robustness")
    expect_equal(rob3$analysis, "anova")
    expect_equal(sum(rob3$stepVariance$eta2Percent), 100, tolerance = 1e-5)
    expect_true(all(is.na(rob3$featureSummary$signConsistency)))
    expect_false(any(rob3$featureSummary$janusFlag))
    expect_gte(sum(rob3$featureSummary$classification[1:18] == "robust"), 12L)

    mv <- rob3$multivariate
    expect_true(!is.null(mv$pcaProcrustes))
    expect_true(!is.null(mv$plsdaProcrustes))
    expect_equal(unname(diag(mv$pcaProcrustes)), rep(1, 4L))
    expect_true(all(mv$pcaProcrustes >= 0 & mv$pcaProcrustes <= 1))
    expect_true(mv$pcaLoadingKendallW >= 0 && mv$pcaLoadingKendallW <= 1)
    expect_true(mv$vipKendallW >= 0 && mv$vipKendallW <= 1)

    ## Kruskal omnibus and Wilcoxon 2-group contrast
    x3Kr <- assessRobustness(
        x3, group = "group", analysis = "anova", method = "kruskal",
        normalization = c("pqn", "mdfc"), transformation = "log",
        name = "robKr", verbose = FALSE
    )
    expect_equal(results(x3Kr, "robKr")$method, "kruskal")

    x2Wil <- assessRobustness(
        x3, group = "group", contrast = c("G2", "G1"), method = "wilcoxon",
        normalization = c("pqn", "mdfc"), transformation = "log",
        name = "robWil", verbose = FALSE
    )
    expect_equal(results(x2Wil, "robWil")$method, "wilcoxon")
})

test_that("assessRobustness round-trips SE, subsets, and validates inputs", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    ex <- assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"),
        transformation = "log",
        imputation = "halfMin",
        verbose = FALSE
    )

    ## SummarizedExperiment round-trip preserves whole and feature results
    se <- asSummarizedExperiment(ex)
    exBack <- asMastro(se)
    expect_s3_class(results(exBack, "robustness"), "mastroRobustness")
    expect_equal(nrow(results(exBack, "robustness_features")), nrow(ex))

    ## Subsetting rows aligns robustness_features
    exSub <- ex[1:12, ]
    expect_equal(nrow(results(exSub, "robustness_features")), 12L)

    ## Helpful error guards
    expect_error(
        assessRobustness(ex, analysis = "contrast", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        assessRobustness(
            ex, contrast = "treated", normalization = c("pqn", "mdfc"),
            verbose = FALSE
        )
    )
    expect_error(
        assessRobustness(
            ex, contrast = c("treated", "control"), minProp = 1.5,
            normalization = c("pqn", "mdfc"), verbose = FALSE
        )
    )
    expect_error(
        assessRobustness(
            ex, contrast = c("treated", "control"), name = "",
            normalization = c("pqn", "mdfc"), verbose = FALSE
        )
    )
    expect_error(
        assessRobustness(
            ex, contrast = c("treated", "control"),
            assessment = "missingAssess", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    expect_error(
        assessRobustness(
            ex, contrast = c("treated", "control"),
            normalization = "pqn", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    expect_error(
        assessRobustness(
            ex, contrast = c("treated", "control"),
            normalization = c("pqn", "mdfc"), reference = "NOPE",
            verbose = FALSE
        )
    )
})

test_that("partial-conjunction p is the Benjamini-Heller bound", {
    pcFun <- MastroLab:::.rowPartialConjunctionP
    ## Hand calculation (Benjamini & Heller 2008, Bonferroni form): for "at
    ## least u of K", p = min(1, (K - u + 1) * p_(u)).
    ## K = 4, minProp = 0.5 -> u = 2, multiplier K - u + 1 = 3.
    pVec <- c(0.01, 0.02, 0.5, 0.9)
    ## Omnibus (no direction): p_(2) = 0.02 -> 3 * 0.02 = 0.06.
    expect_equal(pcFun(pVec, rep(1, 4L), 0.5, FALSE), 0.06)
    ## Contrast, statistics (+, +, +, -): one-sided "up" p-values are
    ## (0.005, 0.01, 0.25, 0.55) -> 3 * 0.01 = 0.03; one-sided "down" are
    ## (0.995, 0.99, 0.75, 0.45) -> min(1, 3 * 0.75) = 1; two-sided result
    ## 2 * min(0.03, 1) = 0.06.
    expect_equal(pcFun(pVec, c(2, 2, 1, -1), 0.5, TRUE), 0.06)
    ## u = 1 (minProp small): plain Bonferroni, K * p_(1) = 4 * 0.01 = 0.04.
    expect_equal(pcFun(pVec, rep(1, 4L), 0.1, FALSE), 0.04)
    ## u = K (all pipelines): multiplier 1, the largest p-value = 0.9.
    expect_equal(pcFun(pVec, rep(1, 4L), 1, FALSE), 0.9)
    ## Non-finite cells stay in the fixed eligible denominator K = 4 with
    ## unavailable directional tests set to p = 1: K = 4, u = 2, 3 * 0.02.
    expect_equal(pcFun(c(pVec[1:3], NA), rep(1, 4L), 0.5, FALSE), 0.06)
    ## 2 of 4 pipelines testable at a 4-of-4 quorum (minProp = 0.8) do not
    ## pass by shrinking K from 4 to 2 (must return 1, not 0.001).
    expect_equal(
        pcFun(c(0.001, 0.001, NA, NA), c(3, 3, NA, NA), 0.8, TRUE), 1
    )
    expect_equal(
        pcFun(rep(0.001, 4L), rep(3, 4L), 0.8, TRUE), 0.001
    )
    expect_true(is.na(pcFun(rep(NA_real_, 3L), rep(NA_real_, 3L), 0.5, TRUE)))
})

test_that("partial-conjunction p is calibrated under the null", {
    ## Full tier: 160,000 simulated rows. The formula itself is checked by the
    ## fast known-answer test "partial-conjunction p is the Benjamini-Heller
    ## bound".
    skipIfFastTests()
    pcFun <- MastroLab:::.rowPartialConjunctionP
    withr::local_seed(4107)
    nSim <- 20000L
    ## Least favorable null for "at least u of K": u - 1 pipelines carry a
    ## true (strong, positive) signal and K - u + 1 are null. The rejection
    ## rate at 0.05 must not exceed 0.05 beyond simulation error
    ## (3 binomial standard errors: 0.05 + 3 * sqrt(0.05 * 0.95 / 20000)).
    limit <- 0.05 + 3 * sqrt(0.05 * 0.95 / nSim)
    grid <- list(c(20, 0.5), c(10, 0.1), c(5, 0.9), c(8, 0.75))
    for (g in grid) {
        k <- as.integer(g[1L])
        minProp <- g[2L]
        u <- as.integer(ceiling(minProp * k))
        nNull <- k - u + 1L
        for (isCon in c(FALSE, TRUE)) {
            rej <- vapply(seq_len(nSim), function(i) {
                pVec <- c(rep(1e-12, u - 1L), stats::runif(nNull))
                sVec <- c(
                    rep(8, u - 1L), sample(c(-1, 1), nNull, replace = TRUE)
                )
                pcFun(pVec, sVec, minProp, isCon) <= 0.05
            }, logical(1))
            expect_lte(mean(rej), limit)
        }
    }
})

test_that("significance shares count every pipeline that ran", {
    ## 4 features x 4 pipelines; NA = the feature could not be tested there.
    qMat <- rbind(
        A = c(0.01, NA, NA, NA),
        B = c(0.01, 0.02, 0.20, NA),
        C = c(0.01, 0.01, 0.01, 0.01),
        D = c(NA, NA, NA, NA)
    )
    statMat <- rbind(
        A = c(2, NA, NA, NA),
        B = c(3, 2, -1, NA),
        C = c(2, 2, -2, 2),
        D = c(NA, NA, NA, NA)
    )
    estMat <- rbind(
        A = c(1, NA, NA, NA),
        B = c(1, 0.5, -0.2, NA),
        C = c(1, 1, -1, 1),
        D = c(NA, NA, NA, NA)
    )
    w <- c(0.4, 0.3, 0.2, 0.1)
    res <- MastroLab:::.summarizeContrastDirections(
        qMat, statMat, estMat, w, alpha = 0.05
    )
    ## Hand calculation, denominator = 4 pipelines that ran:
    ## A: significant (+) in 1 of 4 -> 0.25 (not 1/1); weighted 0.4.
    ## B: significant (+) in 2 of 4 -> 0.50 (not 2/3); weighted 0.4 + 0.3.
    ## C: (+) in 3 of 4 = 0.75, (-) in 1 of 4; weighted 0.4 + 0.3 + 0.1.
    ## D: never testable -> NA.
    expect_equal(res$propSig, c(0.25, 0.5, 0.75, NA))
    expect_equal(res$weightedPropSig, c(0.4, 0.7, 0.8, NA))
    expect_identical(res$nUsed, c(1L, 3L, 4L, 0L))
    expect_identical(res$janusFlag, c(FALSE, FALSE, TRUE, FALSE))
    ## Sign consistency is over the pipelines with an estimate: B has signs
    ## (+, +, -) -> 2/3.
    expect_equal(res$signConsistency, c(1, 2 / 3, 0.75, NA))

    ## A feature significant in its single testable pipeline is not "robust".
    cl <- MastroLab:::.classifyRobustnessRows(
        rep(TRUE, 4L), res, minProp = 0.9, useWeights = FALSE
    )
    expect_identical(
        cl$classification,
        c("pipelineSensitive", "pipelineSensitive", "janus", "insufficientN")
    )

    omni <- MastroLab:::.summarizeOmnibusHits(qMat, w, alpha = 0.05)
    ## Omnibus hits: A 1/4, B 2/4, C 4/4; weighted 0.4, 0.7, 1.
    expect_equal(omni$propSig, c(0.25, 0.5, 1, NA))
    expect_equal(omni$weightedPropSig, c(0.4, 0.7, 1, NA))
    expect_identical(omni$nUsed, c(1L, 3L, 4L, 0L))
})

test_that("effects from different scales are never pooled", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    pipes <- list(
        LOGA = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log"
        ),
        LOGB = mastroPipeline(
            normalizeSamples = "mdfc", transformValues = "log"
        ),
        LIN = mastroPipeline(normalizeSamples = "pqn")
    )
    con <- c("treated", "control")
    rob <- results(suppressWarnings(assessRobustness(
        ex, group = "group", contrast = con, method = "wilcoxon",
        pipelines = pipes, reference = "LOGA", verbose = FALSE
    )), "robustness")
    ## Wilcoxon names its effect "hlShift" on every scale: the scale of the
    ## tested layer has to be part of the key.
    expect_identical(unname(rob$matrices$effectColumns), rep("hlShift", 3L))
    expect_identical(
        rob$pipelineTable$effectScale, c("log", "log", "linear")
    )
    expect_identical(rob$effectScale, "log")
    expect_identical(rob$nCommensuratePipelines, 2L)
    expect_identical(rob$commensuratePipelines, c("LOGA", "LOGB"))

    ## Reference computation by hand: the two log-scale pipelines run verb by
    ## verb; the pooled median of two values is their mean, the range is
    ## their min and max. The linear-scale shift must not enter.
    byHand <- function(normMethod) {
        y <- normalizeSamples(ex, method = normMethod, verbose = FALSE)
        y <- transformValues(y, method = "log", verbose = FALSE)
        y <- suppressWarnings(testContrast(
            y, group = "group", contrast = con, method = "wilcoxon",
            name = "w", verbose = FALSE
        ))
        results(y, "w")$hlShift
    }
    hA <- byHand("pqn")
    hB <- byHand("mdfc")
    fs <- rob$featureSummary
    ok <- is.finite(hA) & is.finite(hB)
    expect_gt(sum(ok), 10L)
    expect_equal(fs$medianEffect[ok], ((hA + hB) / 2)[ok])
    expect_equal(fs$minEffect[ok], pmin(hA, hB)[ok])
    expect_equal(fs$maxEffect[ok], pmax(hA, hB)[ok])
    ## The linear-scale shifts are orders of magnitude larger.
    linShift <- rob$matrices$estimate[ok, "LIN"]
    expect_gt(max(abs(linShift)), 10 * max(abs(fs$maxEffect[ok])))
})

robustnessFixture <- function() {
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    filterFeatures(ex, verbose = FALSE)
}

collectWarnings <- function(expr) {
    seen <- list()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            seen[[length(seen) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, warnings = seen)
}

test_that("failed pipelines are warned about, counted and recorded", {
    skipIfFastTests()
    ex <- robustnessFixture()
    pipes <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        B = mastroPipeline(normalizeSamples = "mdfc", transformValues = "log"),
        F1 = mastroPipeline(
            normalizeSamples = list(
                method = "measuredFactor", factorColumn = "noSuchColumn"
            ),
            transformValues = "log"
        ),
        F2 = mastroPipeline(
            normalizeSamples = list(
                method = "measuredFactor", factorColumn = "alsoMissing"
            ),
            transformValues = "log"
        )
    )
    con <- c("treated", "control")
    got <- collectWarnings(assessRobustness(
        ex, group = "group", contrast = con, pipelines = pipes,
        verbose = FALSE
    ))
    isFail <- vapply(got$warnings, function(w) {
        inherits(w, "mastro_warning_requirement")
    }, logical(1))
    expect_identical(sum(isFail), 1L)
    failMsg <- conditionMessage(got$warnings[[which(isFail)]])
    expect_match(failMsg, "2 of 4 pipeline\\(s\\) failed")
    expect_match(failMsg, "\"F1\"")
    expect_match(failMsg, "noSuchColumn")
    expect_match(failMsg, "alsoMissing")

    rob <- results(got$value, "robustness")
    expect_identical(rob$okPipelines, c("A", "B"))
    expect_identical(rob$nPipelinesAttempted, 4L)
    expect_identical(rob$failedPipelines$pipeline, c("F1", "F2"))
    expect_match(rob$sentence, "2 of 4 user-specified pipeline\\(s\\) ran")
    expect_no_match(rob$sentence, "quality-passing")
    prov <- provenance(got$value, asList = TRUE)
    last <- prov[[length(prov)]]
    expect_true(any(grepl("2 of 4 pipeline\\(s\\) failed", last$warnings)))
    expect_identical(last$parameters$nPipelinesAttempted, 4L)

    ## Fewer than 2 succeeded: the error carries the reasons.
    err <- tryCatch(
        suppressWarnings(assessRobustness(
            ex, group = "group", contrast = con, pipelines = pipes[-1L],
            verbose = FALSE
        )),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_requirement")
    expect_match(conditionMessage(err), "Only 1 of 3 pipeline")
    expect_match(conditionMessage(err), "noSuchColumn")
})

test_that("too few valid pipelines: the error names the layer and reasons", {
    skipIfFastTests()
    ## A grid read from an already processed (log) layer by `from = NULL`:
    ## no pipeline can start there. The error says from which layer, why
    ## each pipeline is invalid, and how to start elsewhere.
    ex <- robustnessFixture()
    ex <- suppressWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    err <- tryCatch(
        suppressWarnings(assessRobustness(
            ex, group = "group", contrast = c("treated", "control"),
            normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
            verbose = FALSE
        )),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_requirement")
    msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
    expect_match(msg, "0 of 4 pipeline(s) can start", fixed = TRUE)
    expect_match(msg, "layer \"transformed\" (log scale)", fixed = TRUE)
    expect_match(msg, "\"P01\": Can't use", fixed = TRUE)
    expect_match(msg, "\"P04\": Can't use", fixed = TRUE)
    expect_match(msg, "`from`", fixed = TRUE)

    ## One candidate, valid where it starts: the advice is to supply more
    ## candidates, not to move the starting layer.
    errOne <- tryCatch(
        assessRobustness(
            robustnessFixture(), group = "group",
            contrast = c("treated", "control"), normalization = "pqn",
            verbose = FALSE
        ),
        error = function(e) e
    )
    expect_s3_class(errOne, "mastro_error_requirement")
    msgOne <- gsub("[[:space:]]+", " ", conditionMessage(errOne))
    expect_match(msgOne, "1 of 1 pipeline(s) can start", fixed = TRUE)
    expect_match(msgOne, "at least two candidate", fixed = TRUE)
    expect_no_match(msgOne, "`from`", fixed = TRUE)
})

test_that("more than five failures are listed as five and a count", {
    failed <- data.frame(
        pipeline = paste0("P", 1:7), reason = paste("reason", 1:7),
        stringsAsFactors = FALSE
    )
    out <- MastroLab:::.formatFailureReasons(failed)
    expect_length(out, 6L)
    expect_identical(out[1L], "\"P1\": reason 1")
    expect_identical(out[6L], "and 2 more")
})

test_that("warnings raised inside pipelines are re-raised and recorded", {
    skipIfFastTests()
    ex <- robustnessFixture()
    ## Inject a real one-sided shift in one study sample so PQN's
    ## sampling-aware symmetry check reliably raises a warning on this copy.
    rawM <- SummarizedExperiment::assay(ex, "raw")
    posIdx <- which(
        !SummarizedExperiment::rowData(ex)$excluded &
            SummarizedExperiment::rowData(ex)$ionMode == "positive"
    )
    s1 <- which(SummarizedExperiment::colData(ex)$sampleType == "study")[1L]
    nonBlk <- SummarizedExperiment::colData(ex)$sampleType != "processBlank"
    refMed <- apply(rawM[posIdx, nonBlk, drop = FALSE], 1L, stats::median,
                    na.rm = TRUE)
    nShift <- floor(0.45 * length(posIdx))
    rawM[posIdx, s1] <- refMed
    rawM[posIdx[seq_len(nShift)], s1] <- refMed[seq_len(nShift)] * 8
    SummarizedExperiment::assay(ex, "raw") <- rawM
    con <- c("treated", "control")
    ## Reference: the warning the PQN step raises when run by hand.
    byHand <- collectWarnings(
        normalizeSamples(ex, method = "pqn", verbose = FALSE)
    )
    expect_gte(length(byHand$warnings), 1L)
    firstLine <- strsplit(
        conditionMessage(byHand$warnings[[1L]]), "\n", fixed = TRUE
    )[[1L]][1L]

    got <- collectWarnings(assessRobustness(
        ex, group = "group", contrast = con,
        normalization = c("pqn", "totalSum"),
        transformation = c("log", "glog"), verbose = FALSE
    ))
    msgs <- vapply(got$warnings, conditionMessage, character(1))
    flat <- gsub("[[:space:]]+", " ", msgs)
    flatFirst <- gsub("[[:space:]]+", " ", firstLine)
    hitPqn <- grepl(flatFirst, flat, fixed = TRUE) &
        grepl("methodInfo(\"pqn\")", flat, fixed = TRUE)
    hitTot <- grepl(flatFirst, flat, fixed = TRUE) &
        grepl("methodInfo(\"totalSum\")", flat, fixed = TRUE)
    ## One warning for PQN (naming both pipelines sharing PQN) and one for
    ## totalSum (naming both pipelines sharing totalSum).
    expect_identical(sum(hitPqn), 1L)
    expect_match(flat[hitPqn], "Raised inside 2 pipeline\\(s\\)")
    expect_identical(sum(hitTot), 1L)
    expect_match(flat[hitTot], "Raised inside 2 pipeline\\(s\\)")

    rob <- results(got$value, "robustness")
    wDf <- rob$pipelineWarnings
    expect_gte(nrow(wDf), 1L)
    expect_false(anyDuplicated(wDf$message) > 0L)
    prov <- provenance(got$value, asList = TRUE)
    stored <- prov[[length(prov)]]$warnings
    expect_true(any(grepl("raised in 2 pipeline(s)", stored, fixed = TRUE)))

    ## Step warnings (`stepWarnings`, from the step tree) and the test's
    ## own warnings (`warnings`) are both read; a failed leaf has only the
    ## former.
    aggr <- MastroLab:::.aggregatePipelineWarnings(list(
        P1 = list(stepWarnings = "a", warnings = c("b", "a")),
        P2 = list(status = "failed", stepWarnings = "b"),
        P3 = list(stepWarnings = character(), warnings = character())
    ))
    expect_identical(aggr$message, c("a", "b"))
    expect_identical(aggr$pipelines, c("P1", "P1, P2"))
    expect_identical(aggr$nPipelines, c(1L, 2L))
})

test_that("label-use and forced-order flags reach every result", {
    skipIfFastTests()
    ex <- robustnessFixture()
    pInv <- suppressWarnings(mastroPipeline(
        transformValues = "log", normalizeSamples = "totalSum",
        imputeMissing = "halfMin", allowInvalidOrder = TRUE
    ))
    pipes <- list(
        A = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "halfMin"
        ),
        LBL = mastroPipeline(
            normalizeSamples = "classQuantile", transformValues = "log",
            imputeMissing = "halfMin"
        ),
        INV = pInv
    )
    got <- collectWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        pipelines = pipes, verbose = FALSE
    ))
    cls <- lapply(got$warnings, class)
    msgs <- vapply(got$warnings, conditionMessage, character(1))
    isOrd <- vapply(cls, function(k) "mastro_warning_order" %in% k, TRUE)
    expect_true(any(isOrd & grepl("\"INV\"", msgs)))
    isAss <- vapply(cls, function(k) "mastro_warning_assumption" %in% k, TRUE)
    expect_true(any(isAss & grepl("group labels", msgs) & grepl("LBL", msgs)))

    rob <- results(got$value, "robustness")
    pt <- rob$pipelineTable
    expect_identical(pt$usesLabels, c(FALSE, TRUE, FALSE))
    expect_identical(pt$invalidOrder, c(FALSE, FALSE, TRUE))
    expect_true(rob$flags$usesLabels)
    expect_true(rob$flags$invalidOrder)
    expect_identical(rob$flags$labelPipelines, "LBL")
    expect_identical(rob$flags$invalidOrderPipelines, "INV")
    expect_match(rob$sentence, "\"LBL\" used the group labels")
    expect_match(rob$sentence, "\"INV\" were forced past an invalid")
    fMeta <- S4Vectors::metadata(results(got$value, "robustness_features"))
    expect_true(fMeta$usesLabels)
    expect_true(fMeta$invalidOrder)

    ## A clean set carries FALSE flags and no flag text.
    clean <- results(suppressWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        pipelines = pipes[c("A", "A")] |> stats::setNames(c("A1", "A2")),
        verbose = FALSE
    )), "robustness")
    expect_false(clean$flags$usesLabels)
    expect_false(clean$flags$invalidOrder)
    expect_no_match(clean$sentence, "Flagged")
})

test_that("features chosen with the group labels flag every pipeline", {
    skipIfFastTests()
    ## filterFeatures(group = ) chose the features with the labels before
    ## any pipeline ran; no step of either pipeline uses them, so the flag
    ## can only come from the filter's sticky log record.
    ex <- filterFeatures(
        exampleData(), minStudyDetection = 0.8, group = "group",
        verbose = FALSE
    )
    pipes <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        B = mastroPipeline(normalizeSamples = "median", transformValues = "log")
    )
    got <- collectWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        pipelines = pipes, verbose = FALSE
    ))
    rob <- results(got$value, "robustness")
    expect_identical(rob$pipelineTable$usesLabels, c(TRUE, TRUE))
    expect_true(rob$flags$usesLabels)
    expect_identical(rob$flags$labelPipelines, c("A", "B"))
    expect_match(
        rob$sentence, "pipeline(s) \"A\", \"B\" used the group labels",
        fixed = TRUE
    )
    fMeta <- S4Vectors::metadata(results(got$value, "robustness_features"))
    expect_true(fMeta$usesLabels)

    ## Without `group` the same filter flags nothing.
    free <- results(suppressWarnings(assessRobustness(
        filterFeatures(
            exampleData(), minStudyDetection = 0.8, verbose = FALSE
        ),
        group = "group", contrast = c("treated", "control"),
        pipelines = pipes, verbose = FALSE
    )), "robustness")
    expect_false(free$flags$usesLabels)
})

test_that("the pre-run warning names pipelines labeled by a setting", {
    skipIfFastTests()
    ## A pipeline whose step uses the group labels through its settings
    ## (PQN with a group as its reference) is named before the run, as one
    ## whose method is label-aware is; one with the default reference is not.
    ## Only the object can tell that the reference is a group, so this runs
    ## `assessRobustness()` end to end rather than only calling a helper. The
    ## warning PQN itself raises inside the pipeline is re-raised after the
    ## run with other words; the pre-run one is the first warning.
    pipes <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        Ctl = mastroPipeline(
            normalizeSamples = list(method = "pqn", reference = "control"),
            transformValues = "log"
        )
    )
    got <- collectWarnings(assessRobustness(
        exampleData(), group = "group", contrast = c("treated", "control"),
        pipelines = pipes, verbose = FALSE
    ))
    msgs <- vapply(got$warnings, conditionMessage, character(1))
    isLbl <- vapply(got$warnings, inherits, TRUE, "mastro_warning_assumption")
    isPreRun <- isLbl & grepl("group labels included: ", msgs, fixed = TRUE)
    expect_identical(which(isPreRun), 1L)
    expect_match(msgs[1L], "group labels included: \"Ctl\".", fixed = TRUE)
    expect_no_match(msgs[1L], "\"A\"", fixed = TRUE)
    expect_identical(
        results(got$value, "robustness")$pipelineTable$usesLabels,
        c(FALSE, TRUE)
    )
})

test_that("a step warning missing from the step's log reaches the result", {
    skipIfFastTests()
    ## correctDrift(method = "loess") raises "... the internal standards need
    ## attention." on exampleData(); its log record keeps only the detail
    ## lines ("Internal standards: LOESS drift correction ..."), so a result
    ## built from the log would lose the headline.
    ex <- exampleData()
    byHand <- collectWarnings(
        correctDrift(ex, method = "loess", verbose = FALSE)
    )
    isMsgs <- vapply(byHand$warnings, conditionMessage, character(1))
    expect_true(any(grepl("internal standards need attention", isMsgs)))
    logged <- provenance(byHand$value, asList = TRUE)
    expect_false(any(grepl(
        "internal standards need attention",
        logged[[length(logged)]]$warnings
    )))

    pipes <- list(
        L = mastroPipeline(correctDrift = "loess", transformValues = "log"),
        N = mastroPipeline(transformValues = "log")
    )
    got <- collectWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        pipelines = pipes, verbose = FALSE
    ))
    wDf <- results(got$value, "robustness")$pipelineWarnings
    hit <- grepl("internal standards need attention", wDf$message)
    expect_identical(sum(hit), 1L)
    expect_identical(wDf$pipelines[hit], "L")
    reraised <- vapply(got$warnings, conditionMessage, character(1))
    expect_true(any(grepl("internal standards need attention", reraised)))
})

test_that("the result keeps each pipeline's lock and the step seeds", {
    skipIfFastTests()
    ex <- robustnessFixture()
    con <- c("treated", "control")
    pipes <- list(
        A = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "qrilc"
        ),
        B = mastroPipeline(
            normalizeSamples = "mdfc", transformValues = "log",
            imputeMissing = "qrilc"
        )
    )
    exRob <- suppressWarnings(assessRobustness(
        ex, group = "group", contrast = con, pipelines = pipes,
        seed = 40L, verbose = FALSE
    ))
    rob <- results(exRob, "robustness")

    ## Reference lock: pipeline A run verb by verb, then testContrast() on its
    ## leaf layer ("imputed", as assessRobustness() passes explicitly).
    y <- suppressWarnings(pretreat(ex, pipes$A, seed = 40L, verbose = FALSE))
    y <- suppressWarnings(testContrast(
        y, group = "group", contrast = con, from = "imputed", name = "byHand",
        verbose = FALSE
    ))
    refLock <- S4Vectors::metadata(results(y, "byHand"))$lock
    expect_identical(rob$lock$featureHash, refLock$featureHash)
    expect_identical(rob$lock$sampleHash, refLock$sampleHash)
    lk <- rob$lock$pipelines
    expect_identical(lk$pipeline, c("A", "B"))
    expect_identical(lk$testedLayerHash[1L], refLock$pipelineHash)
    expect_identical(lk$declaredHash, c(pipes$A$hash, pipes$B$hash))
    fMeta <- S4Vectors::metadata(results(exRob, "robustness_features"))
    expect_identical(fMeta$lock$featureHash, refLock$featureHash)

    ## Seeds: the step at depth d inside a pipeline runs with seed + d (the
    ## rule of the shared step runner), so with seed = 40 the three steps
    ## used 41, 42, 43; the result records them, with verb and method.
    ss <- rob$stepSeeds
    expect_identical(ss$pipeline, rep(c("A", "B"), each = 3L))
    expect_identical(ss$seed, rep(41:43, 2L))
    expect_identical(
        ss$method, c("pqn", "log", "qrilc", "mdfc", "log", "qrilc")
    )
    expect_identical(rob$seed, 40L)
    expect_true(all(ss$packageVersion == as.character(
        utils::packageVersion("MastroLab")
    )))

    ## Without a seed nothing is invented.
    noSeed <- results(suppressWarnings(assessRobustness(
        ex, group = "group", contrast = con, pipelines = pipes,
        verbose = FALSE
    )), "robustness")
    expect_true(all(is.na(noSeed$stepSeeds$seed)))
    expect_null(noSeed$seed)
})

test_that("PLS-DA stability uses each pipeline's own scaling", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ex <- robustnessFixture()
    con <- c("treated", "control")
    mk <- function(sc) {
        args <- list(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "halfMin"
        )
        if (!is.null(sc)) args$scaleFeatures <- sc
        do.call(mastroPipeline, args)
    }
    pipes <- list(
        AU = mk("auto"), PA = mk("pareto"), NS = mk(NULL), RB = mk("robust")
    )
    rob <- results(suppressWarnings(assessRobustness(
        ex, group = "group", contrast = con, pipelines = pipes,
        includeMultivariate = "plsda", verbose = FALSE
    )), "robustness")
    sc <- rob$multivariate$plsdaScaling
    expect_identical(sc$pipeline, c("AU", "PA", "NS", "RB"))
    ## Own scaling where the model code offers it; the fitPLSDA() default,
    ## stated as such, without a scaling step; no substitute for "robust".
    expect_identical(sc$scaling, c("auto", "pareto", "pareto", NA))
    expect_match(sc$source[3L], "no scaling step")
    expect_match(sc$source[4L], "\"robust\" is not offered")
    expect_true(any(grepl(
        "PLS-DA stability skipped", rob$pipelineWarnings$message
    )))

    ## Reference: fitPLSDA() by hand on the unscaled layer of the shared
    ## prefix with each scaling; the Procrustes similarity of the two score
    ## matrices is 1 only if scaling was ignored.
    two <- results(suppressWarnings(assessRobustness(
        ex, group = "group", contrast = con, pipelines = pipes[1:2],
        includeMultivariate = "plsda", name = "two", verbose = FALSE
    )), "two")
    y <- suppressWarnings(pretreat(ex, mk(NULL), verbose = FALSE))
    vipOf <- function(sc) {
        z <- suppressWarnings(fitPLSDA(
            y, group = "group", contrast = con, nComp = 2L, scaling = sc,
            nFolds = 3L, nRepeats = 1L, nPerm = 19L, name = "m", seed = 1L,
            verbose = FALSE
        ))
        results(z, "m_VIP")$vip
    }
    vAuto <- vipOf("auto")
    vPareto <- vipOf("pareto")
    refCor <- stats::cor(
        vAuto, vPareto, method = "spearman", use = "pairwise.complete.obs"
    )
    expect_lt(refCor, 1)
    expect_equal(two$multivariate$vipRankCor["AU", "PA"], refCor)
})

test_that("similarity weights follow the documented formula and example", {
    ## w_k is proportional to 1 / sum_j max(R_kj, 0). Five identical
    ## pipelines (R = 1 among them) and one other correlating r with them:
    ## row sums 5 + r (clones) and 1 + 5 r (other). Hand calculation for
    ## r = 0.9: clones 1 / 5.9 each, other 1 / 5.5; the clones' share is
    ## (5 / 5.9) / (5 / 5.9 + 1 / 5.5) = 0.8234 and bounded
    ## K_eff = sum(1 / rowSums(S)) = 5 / 5.9 + 1 / 5.5 = 1.0293.
    withr::local_seed(88)
    base <- stats::rnorm(400)
    other <- 0.9 * base + sqrt(1 - 0.81) * stats::rnorm(400)
    scoreMat <- cbind(
        C1 = base, C2 = base, C3 = base, C4 = base, C5 = base, O = other
    )
    r <- stats::cor(base, other, method = "spearman")
    res <- MastroLab:::.computePipelineWeights(scoreMat)
    cloneRaw <- 5 / (5 + r)
    otherRaw <- 1 / (1 + 5 * r)
    expect_equal(
        sum(res$weights[1:5]), cloneRaw / (cloneRaw + otherRaw)
    )
    expect_gt(sum(res$weights[1:5]), 0.8)
    expect_equal(res$kEffective, cloneRaw + otherRaw)
})

test_that("the pooled effect set follows the effect column and the scale", {
    pick <- MastroLab:::.commensurateEffectSet
    nm <- c("A", "B", "C", "D")
    ## Reference C is on the linear scale; A and B report a log2 fold change:
    ## the log2FC set is pooled, the reference's own set is not.
    res <- pick(
        stats::setNames(c("log2FC", "log2FC", "diffLinear", "diffGlog"), nm),
        stats::setNames(c("log", "log", "linear", "glog"), nm), "C"
    )
    expect_identical(res$ids, c("A", "B"))
    expect_identical(res$effectColumn, "log2FC")
    expect_identical(res$effectScale, "log")
    ## Log effects are the names testContrast() gives a difference of plain
    ## logarithms (.mapLogEffectCol()): log<base>FC for a recorded base, lnFC
    ## for natural logs, logDiff for an unrecorded base; and only on a layer
    ## recorded as log scale (a glog layer is also recorded as "log" but its
    ## effect is "glogDiff").
    effNm <- c(
        "log2FC", "logDiff", "log10FC", "lnFC", "log1.5FC", "logeFC",
        "glogDiff", "hlShift", "logRatioDiff", "diffLinear", "log2FC"
    )
    effSc <- c(rep("log", 10L), "linear")
    expect_identical(
        MastroLab:::.isLogEffectColumn(effNm, effSc),
        c(rep(TRUE, 5L), rep(FALSE, 6L))
    )
    ## A natural-log reference keeps its own set: it is a log effect.
    resLn <- pick(
        stats::setNames(c("log2FC", "log2FC", "lnFC", "diffLinear"), nm),
        stats::setNames(c("log", "log", "log", "linear"), nm), "C"
    )
    expect_identical(resLn$ids, "C")
    expect_identical(resLn$effectColumn, "lnFC")
    res2 <- pick(
        stats::setNames(c("logDiff", "logDiff", "diffLinear", "log10FC"), nm),
        stats::setNames(c("log", "log", "linear", "log"), nm), "C"
    )
    expect_identical(res2$ids, c("A", "B"))
    ## Same column on two scales is two sets: the reference's is used.
    ## The scales are the ones real layers record: a glog layer and a log10
    ## layer are both "log", told apart only by the transformation that set
    ## the scale and the recorded base (the fourth argument, "method|base").
    kinds <- stats::setNames(c("log|2", "NA|NA", "log|10", "glog|2"), nm)
    res3 <- pick(
        stats::setNames(rep("hlShift", 4L), nm),
        stats::setNames(c("log", "linear", "log", "log"), nm), "B", kinds
    )
    expect_identical(res3$ids, "B")
    ## A Hodges-Lehmann shift of log2 values is not pooled with one of
    ## log10 or glog values, though all three are "hlShift" on scale "log".
    res4 <- pick(
        stats::setNames(rep("hlShift", 4L), nm),
        stats::setNames(c("log", "linear", "log", "log"), nm), "A", kinds
    )
    expect_identical(res4$ids, "A")
    res5 <- pick(
        stats::setNames(rep("hlShift", 4L), nm),
        stats::setNames(c("log", "log", "log", "log"), nm), "A",
        stats::setNames(c("log|2", "log|2", "log|10", "glog|2"), nm)
    )
    expect_identical(res5$ids, c("A", "B"))
})

test_that("Wilcoxon shifts of log2, log10 and glog layers are not pooled", {
    skipIfFastTests()
    ## Every pipeline's effect column is "hlShift" and every tested layer is
    ## recorded as scale "log"; the shifts differ by a factor log2(10) between
    ## the log2 and log10 pipelines, so pooling them would mix units.
    ex <- robustnessFixture()
    pipes <- list(
        L2 = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "min"
        ),
        L10 = mastroPipeline(
            normalizeSamples = "pqn",
            transformValues = list(method = "log", base = 10),
            imputeMissing = "min"
        ),
        GL = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "glog",
            imputeMissing = "min"
        )
    )
    rob <- results(suppressWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        method = "wilcoxon", pipelines = pipes, reference = "L2",
        verbose = FALSE
    )), "robustness")
    est <- rob$matrices$estimate
    expect_identical(
        unname(rob$matrices$effectColumns), rep("hlShift", 3L)
    )
    ok <- stats::complete.cases(est)
    expect_equal(
        stats::median(est[ok, "L2"] / est[ok, "L10"]), log2(10),
        tolerance = 1e-6
    )
    expect_identical(rob$commensuratePipelines, "L2")
    expect_equal(
        unname(rob$featureSummary$medianEffect[ok]), unname(est[ok, "L2"])
    )
})

test_that("log effects of any recorded base are found by their column", {
    skipIfFastTests()
    ex <- robustnessFixture()
    con <- c("treated", "control")
    log10 <- list(method = "log", base = 10)
    pipes <- list(
        A = mastroPipeline(normalizeSamples = "pqn", transformValues = log10),
        B = mastroPipeline(normalizeSamples = "mdfc", transformValues = log10),
        LIN = mastroPipeline(normalizeSamples = "pqn"),
        LN = mastroPipeline(
            normalizeSamples = "pqn",
            transformValues = list(method = "log", base = exp(1))
        )
    )
    run <- function(ref) {
        suppressWarnings(assessRobustness(
            ex, group = "group", contrast = con, pipelines = pipes,
            reference = ref, verbose = FALSE
        ))
    }
    ## Reference on the linear scale: the base-10 log set is pooled (the
    ## first set of log effects), never with the natural-log pipeline.
    rob <- results(run("LIN"), "robustness")
    expect_identical(
        unname(rob$matrices$effectColumns),
        c("log10FC", "log10FC", "diffLinear", "lnFC")
    )
    expect_identical(rob$effectColumn, "log10FC")
    expect_identical(rob$commensuratePipelines, c("A", "B"))
    ## Reference computation: the two base-10 pipelines run verb by verb.
    byHand <- function(normMethod) {
        y <- suppressWarnings(normalizeSamples(
            ex, method = normMethod, verbose = FALSE
        ))
        y <- transformValues(y, method = "log", base = 10, verbose = FALSE)
        y <- suppressWarnings(testContrast(
            y, group = "group", contrast = con, name = "t", verbose = FALSE
        ))
        results(y, "t")$log10FC
    }
    hA <- byHand("pqn")
    hB <- byHand("mdfc")
    ok <- is.finite(hA) & is.finite(hB)
    expect_gt(sum(ok), 10L)
    expect_equal(rob$featureSummary$medianEffect[ok], ((hA + hB) / 2)[ok])
    expect_equal(rob$featureSummary$maxEffect[ok], pmax(hA, hB)[ok])

    ## A natural-log reference is a log effect: its own set is used, and the
    ## base-10 effects are not pooled with it.
    exLn <- run("LN")
    robLn <- results(exLn, "robustness")
    expect_identical(robLn$effectColumn, "lnFC")
    expect_identical(robLn$commensuratePipelines, "LN")
    expect_equal(
        robLn$featureSummary$medianEffect,
        unname(robLn$matrices$estimate[, "LN"])
    )
    expect_match(
        plotRobustnessVolcano(exLn)$labels$x,
        "Median lnFC, log scale (treated - control) over 1 of 4",
        fixed = TRUE
    )
})

test_that("assessRobustness collapses identical analyses and weights equally", {
    skipIfFastTests()
    ex <- robustnessFixture()
    con <- c("treated", "control")

    ## 1. Same local layer name ("transformed") with different upstream paths
    ## do not collide in semantic univariate identity.
    p <- exampleData()
    p <- p[SummarizedExperiment::rowData(p)$ionMode == "positive", ]
    s <- SingleCellExperiment::altExp(p, "internal_standards")
    SingleCellExperiment::altExp(p, "internal_standards") <-
        s[SummarizedExperiment::rowData(s)$ionMode == "positive", ]
    b <- transformValues(
        suppressWarnings(normalizeSamples(p, "pqn", verbose = FALSE)),
        "log", verbose = FALSE
    )
    d <- transformValues(p, "log", verbose = FALSE)
    bPar <- scaleFeatures(b, "pareto", verbose = FALSE)
    bAut <- scaleFeatures(b, "auto", verbose = FALSE)
    expect_identical(
        utils::tail(SummarizedExperiment::assayNames(b), 1L),
        utils::tail(SummarizedExperiment::assayNames(d), 1L)
    )
    keyFn <- MastroLab:::.univariateSemanticKey
    expect_false(identical(keyFn(b, "transformed"), keyFn(d, "transformed")))
    expect_identical(keyFn(bPar, "transformed"), keyFn(bAut, "transformed"))

    ## 2. Scaling-only duplicates collapse in univariate consensus while all
    ## succeeded pipelines remain in multivariate PCA stability.
    expect_warning(
        exRob <- assessRobustness(
            ex, group = "group", contrast = con,
            normalization = c("pqn", "mdfc"), transformation = "log",
            imputation = "halfMin", scaling = c("pareto", "auto"),
            includeMultivariate = "pca", verbose = FALSE
        ),
        class = "mastro_warning_input"
    )
    rob <- results(exRob, "robustness")
    expect_false(rob$useWeights)
    expect_length(rob$okPipelines, 2L)
    expect_length(rob$allSucceededPipelines, 4L)
    expect_identical(rob$nUnivariateCollapsed, 2L)
    expect_identical(dim(rob$multivariate$pcaProcrustes), c(4L, 4L))
    expect_identical(sum(rob$pipelineTable$inUnivariateConsensus), 2L)
    expect_equal(sum(rob$pipelineTable$weight, na.rm = TRUE), 1)
    expect_identical(unique(rob$featureSummary$nPipelines), 2L)
})
