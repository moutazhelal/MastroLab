## Tests for bounded kEffective = sum(1 / rowSums(S)), useWeights = FALSE
## default, failed-pipeline denominator handling, zero-NA no-op imputation
## collapse, and collinear stageVariance diagnostics.

test_that("kEffective equals sum(1 / rowSums(S)) on analytic cases", {
    wFn <- MastroLab:::.computePipelineWeights

    ## 1. Exact identical clones (K = 6): kEffective == 1.00
    withr::local_seed(101)
    v <- stats::rnorm(200L)
    matClones <- matrix(rep(v, 6L), nrow = 200L)
    colnames(matClones) <- paste0("C", seq_len(6L))
    resClones <- wFn(matClones)
    expect_equal(resClones$kEffective, 1, tolerance = 1e-12)
    expect_equal(unname(resClones$weights), rep(1 / 6, 6L), tolerance = 1e-12)

    ## 2. Independent / non-positively correlated pipelines: kEffective == K
    ## Two exact negatively correlated vectors (r = -1): S = diag(2), K_eff = 2
    matNeg <- cbind(A = seq_len(20L), B = rev(seq_len(20L)))
    resNeg <- wFn(matNeg)
    expect_equal(resNeg$kEffective, 2, tolerance = 1e-12)
    expect_equal(unname(resNeg$weights), c(0.5, 0.5), tolerance = 1e-12)

    ## Two clone blocks of 10 with opposite ordering (r = -1 between blocks):
    ## S is block-diagonal (two 10x10 blocks of 1s) -> exact K_eff = 2.00
    a <- seq_len(30L)
    b <- rev(a)
    mat2x10 <- cbind(
        matrix(rep(a, 10L), nrow = 30L),
        matrix(rep(b, 10L), nrow = 30L)
    )
    colnames(mat2x10) <- paste0("P", seq_len(20L))
    res2x10 <- wFn(mat2x10)
    expect_equal(res2x10$kEffective, 2, tolerance = 1e-12)
    expect_equal(unname(res2x10$weights), rep(1 / 20, 20L), tolerance = 1e-12)

    ## 3. Unbalanced clone blocks (5 identical + 1 opposite, r = -1):
    ## rowSums(S) = c(5,5,5,5,5,1), rawW = c(1/5,...,1/5,1), sum = 2.00 exact
    mat5p1 <- cbind(matrix(rep(a, 5L), nrow = 30L), b)
    colnames(mat5p1) <- c(paste0("C", seq_len(5L)), "O")
    res5p1 <- wFn(mat5p1)
    expect_equal(res5p1$kEffective, 2, tolerance = 1e-12)
    expect_equal(
        unname(res5p1$weights), c(rep(0.1, 5L), 0.5), tolerance = 1e-12
    )

    ## 4. Bounds [1, K] and exact formula sum(1 / rowSums(pmax(R, 0))) on
    ## general correlated matrices + strict monotonicity in positive rho
    withr::local_seed(202)
    z <- stats::rnorm(600L)
    eMat <- matrix(stats::rnorm(600L * 10L), nrow = 600L, ncol = 10L)
    keffAt <- function(rho) {
        sMat <- sqrt(rho) * z + sqrt(1 - rho) * eMat
        colnames(sMat) <- paste0("P", seq_len(10L))
        res <- wFn(sMat)
        rMat <- res$rankCorMatrix
        sPos <- pmax(rMat, 0)
        diag(sPos) <- 1
        expect_equal(res$kEffective, sum(1 / rowSums(sPos)), tolerance = 1e-12)
        expect_gte(res$kEffective, 1)
        expect_lte(res$kEffective, 10)
        res$kEffective
    }
    kLow <- keffAt(0.2)
    kMid <- keffAt(0.5)
    kHigh <- keffAt(0.9)
    expect_gt(kLow, kMid)
    expect_gt(kMid, kHigh)
    expect_lt(abs(kMid - 10 / (1 + 9 * 0.5)), 0.2)
    expect_lt(abs(kHigh - 10 / (1 + 9 * 0.9)), 0.1)

    ## 5. Single pipeline K = 1 returns kEffective = 1
    res1 <- wFn(matrix(seq_len(10L), ncol = 1L, dimnames = list(NULL, "P1")))
    expect_equal(res1$kEffective, 1)
})

test_that("assessRobustness defaults to useWeights = FALSE and bounded K_eff", {
    skipIfFastTests()
    expect_false(isTRUE(formals(assessRobustness)$useWeights))
    ex <- filterFeatures(qcMetrics(exampleData(), verbose = FALSE),
        verbose = FALSE
    )
    ex <- suppressWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
        verbose = FALSE
    ))
    rob <- results(ex, "robustness")
    expect_false(rob$useWeights)
    sPos <- pmax(rob$rankCorMatrix, 0)
    diag(sPos) <- 1
    expect_equal(rob$kEffective, sum(1 / rowSums(sPos)), tolerance = 1e-12)
    expect_gte(rob$kEffective, 1)
    expect_lte(rob$kEffective, length(rob$okPipelines))
    ## On highly correlated pipelines (pqn/mdfc x log/glog), bounded K_eff is
    ## much smaller than K = 4 (near 1), unlike Kish's 1/sum(w^2) ~ 4.00.
    expect_lt(rob$kEffective, 2)
})

plotSubtitleOf <- function(p) {
    if (inherits(p, "patchwork")) {
        p$patches$annotation$subtitle
    } else {
        p$labels$subtitle
    }
}

makeTinyRobustnessCohort <- function(
    nFeat = 60L, nPerGroup = 6L, nQC = 2L,
    addNA = TRUE, seed = 601L
) {
    withr::local_seed(seed)
    nStudy <- 2L * nPerGroup
    nAll <- nStudy + nQC
    grp <- c(
        rep("QC", nQC),
        rep(c("control", "treated"), each = nPerGroup)
    )
    sType <- c(rep("pooledQC", nQC), rep("study", nStudy))
    lMat <- matrix(
        stats::rnorm(nFeat * nAll, mean = 10, sd = 0.3), nrow = nFeat,
        dimnames = list(
            sprintf("F%02d", seq_len(nFeat)),
            sprintf("S%02d", seq_len(nAll))
        )
    )
    lMat[seq_len(8L), grp == "treated"] <-
        lMat[seq_len(8L), grp == "treated"] + 2.5
    rawMat <- 2^lMat
    if (isTRUE(addNA)) {
        rawMat[15:18, c(nQC + 1L, nQC + nPerGroup + 1L)] <- NA_real_
    }
    cd <- data.frame(
        sampleType = sType, group = grp, batch = "b1",
        injectionOrder = seq_len(nAll), row.names = colnames(rawMat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(
        list(raw = rawMat), colData = cd, scale = "linear", verbose = FALSE
    )
}

test_that("failed-pipeline denominator applies in featureSummary and 5 plots", {
    skipIfFastTests()
    ## 3 drift x 2 norm on a 2-QC cohort: loess & qcRSC fail -> 2 of 6 run
    x <- makeTinyRobustnessCohort(nQC = 2L, addNA = TRUE, seed = 611L)
    x <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        drift = c("none", "loess", "qcRSC"),
        normalization = c("pqn", "median"),
        transformation = "log", verbose = FALSE
    ))
    rob <- results(x, "robustness")
    expect_identical(length(rob$okPipelines), 2L)
    expect_identical(rob$nPipelinesAttempted, 6L)
    expect_identical(nrow(rob$failedPipelines), 4L)

    ## featureSummary & stored robustness_features have nPipelinesAttempted
    ## right next to nPipelines
    for (tbl in list(rob$featureSummary, results(x, "robustness_features"))) {
        cols <- colnames(tbl)
        expect_true("nPipelinesAttempted" %in% cols)
        expect_identical(
            match("nPipelinesAttempted", cols),
            match("nPipelines", cols) + 1L
        )
        expect_type(tbl$nPipelinesAttempted, "integer")
        expect_identical(unique(tbl$nPipelines), 2L)
        expect_identical(unique(tbl$nPipelinesAttempted), 6L)
    }

    ## All 5 exported plotters show "2 of 6 pipelines (4 failed)" in subtitle
    expectedTag <- "2 of 6 pipelines (4 failed)"
    plots <- list(
        specCurve = plotSpecCurve(x),
        specCurveAlpha = plotSpecCurve(x, alpha = 1e-4),
        volcano = plotRobustnessVolcano(x),
        heatmap = plotRobustnessHeatmap(x, topN = 10L),
        heatmapAllPass = plotRobustnessHeatmap(x, topN = 4L, alpha = 0.99),
        overlap = plotPipelineOverlap(x),
        stageVar = plotStageVariance(x)
    )
    for (nm in names(plots)) {
        subTxt <- gsub("\\s+", " ", plotSubtitleOf(plots[[nm]]))
        expect_match(subTxt, expectedTag, fixed = TRUE, info = nm)
    }

    ## Zero-failure control: nPipelinesAttempted is present, with no "failed"
    ## text in any of the 5 plot subtitles.
    xOk <- suppressWarnings(assessRobustness(
        makeTinyRobustnessCohort(nQC = 2L, addNA = TRUE, seed = 611L),
        group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median"),
        transformation = c("log", "glog"), verbose = FALSE
    ))
    fsOk <- results(xOk, "robustness_features")
    expect_identical(unique(fsOk$nPipelines), 4L)
    expect_identical(unique(fsOk$nPipelinesAttempted), 4L)
    okPlots <- list(
        specCurve = plotSpecCurve(xOk),
        volcano = plotRobustnessVolcano(xOk),
        heatmap = plotRobustnessHeatmap(xOk, topN = 10L),
        overlap = plotPipelineOverlap(xOk),
        stageVar = plotStageVariance(xOk)
    )
    for (nm in names(okPlots)) {
        subTxt <- gsub("\\s+", " ", plotSubtitleOf(okPlots[[nm]]))
        expect_no_match(subTxt, "failed", info = nm)
    }
    expect_match(
        gsub("\\s+", " ", plotSubtitleOf(okPlots$volcano)),
        "^4 pipelines \\(median rank correlation [0-9.]+\\)",
        perl = TRUE
    )
    expect_match(
        gsub("\\s+", " ", plotSubtitleOf(okPlots$stageVar)),
        paste0(
            "^Variance explained \\(eta squared\\) across 4 pipelines ",
            "\\[2 normalization x 2 transformation\\] \\(contrast via limma\\)$"
        )
    )

    ## Combined failure + scaling collapse: 8 attempted, 4 fail, 4 succeed ->
    ## 2 distinct univariate analyses; subtitle reports failed + distinct count
    xMix <- suppressWarnings(assessRobustness(
        makeTinyRobustnessCohort(nQC = 2L, addNA = TRUE, seed = 611L),
        group = "group", contrast = c("treated", "control"),
        drift = c("none", "loess"),
        normalization = c("pqn", "median"),
        transformation = "log",
        scaling = c("pareto", "auto"),
        verbose = FALSE
    ))
    robMix <- results(xMix, "robustness")
    expect_identical(robMix$nPipelinesAttempted, 8L)
    expect_identical(nrow(robMix$failedPipelines), 4L)
    expect_identical(length(robMix$allSucceededPipelines), 4L)
    expect_identical(length(robMix$okPipelines), 2L)
    expect_identical(unique(robMix$featureSummary$nPipelines), 2L)
    expect_identical(unique(robMix$featureSummary$nPipelinesAttempted), 8L)
    mixTag <- "4 of 8 pipelines (4 failed, 2 distinct)"
    expect_match(
        gsub("\\s+", " ", plotSubtitleOf(plotRobustnessVolcano(xMix))),
        mixTag, fixed = TRUE
    )
    expect_match(
        gsub("\\s+", " ", plotSubtitleOf(plotStageVariance(xMix))),
        mixTag, fixed = TRUE
    )
    expect_output(print(robMix), "4 of 8 pipelines (2 distinct)", fixed = TRUE)
    expect_output(print(rob), "2 of 6 pipelines", fixed = TRUE)
    testthat::local_mocked_bindings(.hasPatchwork = function() FALSE)
    expect_match(
        gsub("\\s+", " ", plotSubtitleOf(plotSpecCurve(x))),
        expectedTag, fixed = TRUE
    )
})

test_that("zero-NA and aboveLOQ-only no-op imputers collapse to one analysis", {
    skipIfFastTests()
    skip_if_not_installed("missForest")
    skip_if_not_installed("imputeLCMD")
    ## 1. Complete 0-NA table: imputation-only grid collapses 3 -> 1 and
    ## triggers notAssessed = "fewerThanTwoDistinctAnalyses"
    x0 <- makeTinyRobustnessCohort(nQC = 0L, addNA = FALSE, seed = 621L)
    expect_false(anyNA(SummarizedExperiment::assay(x0, "raw")))
    xImpOnly <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        imputation = c("none", "halfMin", "rf"), verbose = FALSE
    ))
    rob0 <- results(xImpOnly, "robustness")
    expect_identical(length(rob0$okPipelines), 1L)
    expect_identical(rob0$nUnivariateCollapsed, 2L)
    expect_identical(rob0$notAssessed$reason, "fewerThanTwoDistinctAnalyses")
    expect_true(all(is.na(rob0$featureSummary$classification)))
    expect_error(plotSpecCurve(xImpOnly), class = "mastro_error_requirement")

    ## 2. 9 no-op pqn imputer clones + 1 totalSum on 0-NA compositional data:
    ## collapses 10 -> 2 so F09 pcAdjPValue stays uninflated (~1.00)
    withr::local_seed(622L)
    nF <- 60L
    nS <- 18L
    grp <- rep(c("control", "treated"), each = 9L)
    lMat <- matrix(
        stats::rnorm(nF * nS, mean = 10, sd = 0.25), nrow = nF,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            sprintf("S%02d", seq_len(nS))
        )
    )
    ## Compositional spike in F01..F08 doubles treated total sum (~+1 log2);
    ## F09 has +1.0 log2 true rise so pqn sees it strongly significant while
    ## totalSum cancels it (~0 diff -> p ~ 1).
    lMat[seq_len(8L), grp == "treated"] <-
        lMat[seq_len(8L), grp == "treated"] + 4.8
    lMat[9L, grp == "treated"] <- lMat[9L, grp == "treated"] + 1.0
    xSpike <- MastroExperiment(
        list(raw = 2^lMat),
        colData = data.frame(
            sampleType = "study", group = grp,
            row.names = colnames(lMat), stringsAsFactors = FALSE
        ),
        scale = "linear", verbose = FALSE
    )
    impMethods <- c(
        "none", "halfMin", "min", "median", "mean",
        "qrilc", "minDet", "minProb", "rf"
    )
    pipes10 <- c(
        stats::setNames(
            lapply(impMethods, function(im) {
                mastroPipeline(
                    normalizeSamples = "pqn", transformValues = "log",
                    imputeMissing = im
                )
            }),
            paste0("PQN_", impMethods)
        ),
        list(TS = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "log",
            imputeMissing = "none"
        ))
    )
    x10 <- suppressWarnings(assessRobustness(
        xSpike, group = "group", contrast = c("treated", "control"),
        pipelines = pipes10, seed = 11L, verbose = FALSE
    ))
    x2 <- suppressWarnings(assessRobustness(
        xSpike, group = "group", contrast = c("treated", "control"),
        pipelines = pipes10[c("PQN_none", "TS")], seed = 11L, verbose = FALSE
    ))
    rob10 <- results(x10, "robustness")
    rob2 <- results(x2, "robustness")
    expect_identical(length(rob10$okPipelines), 2L)
    expect_identical(rob10$nUnivariateCollapsed, 8L)
    expect_equal(
        rob10$featureSummary["F09", "pcAdjPValue"],
        rob2$featureSummary["F09", "pcAdjPValue"],
        tolerance = 1e-12
    )
    expect_gt(rob10$featureSummary["F09", "pcAdjPValue"], 0.5)

    ## 3. aboveLOQ-only table (0 fillable NAs): imputers collapse 3 -> 1
    rawAbove <- as.matrix(SummarizedExperiment::assay(x0, "raw"))
    vsAbove <- matrix(
        "measured", nrow = nrow(rawAbove), ncol = ncol(rawAbove),
        dimnames = dimnames(rawAbove)
    )
    rawAbove[20L, 1L] <- NA_real_
    rawAbove[21L, 7L] <- NA_real_
    vsAbove[20L, 1L] <- "aboveLOQ"
    vsAbove[21L, 7L] <- "aboveLOQ"
    xAbove <- asMastro(
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = rawAbove, valueStatus = vsAbove),
            colData = as.data.frame(SummarizedExperiment::colData(x0))
        ),
        scale = "linear", verbose = FALSE
    )
    xAboveRob <- suppressWarnings(assessRobustness(
        xAbove, group = "group", contrast = c("treated", "control"),
        normalization = "pqn", transformation = "log",
        imputation = c("none", "halfMin", "min"), verbose = FALSE
    ))
    robAbove <- results(xAboveRob, "robustness")
    expect_identical(length(robAbove$okPipelines), 1L)
    expect_identical(robAbove$nUnivariateCollapsed, 2L)
    expect_identical(
        robAbove$notAssessed$reason, "fewerThanTwoDistinctAnalyses"
    )

    ## 4. Custom order (imputeMissing -> transformValues) on 0-NA collapses too
    xCust0 <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        pipelines = list(
            A = mastroPipeline(
                imputeMissing = "none", transformValues = "log"
            ),
            B = mastroPipeline(
                imputeMissing = "halfMin", transformValues = "log"
            )
        ),
        verbose = FALSE
    ))
    expect_identical(length(results(xCust0, "robustness")$okPipelines), 1L)

    ## 5. Data with fillable NAs (including mixed aboveLOQ + ordinary NA):
    ## imputers remain distinct without collapsing.
    xWithNA <- makeTinyRobustnessCohort(nQC = 0L, addNA = TRUE, seed = 621L)
    xNA <- suppressWarnings(assessRobustness(
        xWithNA, group = "group", contrast = c("treated", "control"),
        normalization = "pqn", transformation = "log",
        imputation = c("none", "halfMin", "rf"), seed = 17L, verbose = FALSE
    ))
    robNA <- results(xNA, "robustness")
    expect_identical(length(robNA$okPipelines), 3L)
    expect_identical(robNA$nUnivariateCollapsed, 0L)
    expect_null(robNA$notAssessed)

    ## Mixed aboveLOQ + ordinary NA: 3 distinct analyses.
    rawMix <- rawAbove
    vsMix <- vsAbove
    rawMix[25L, 2L] <- NA_real_
    vsMix[25L, 2L] <- "missing"
    xMixNA <- asMastro(
        SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = rawMix, valueStatus = vsMix),
            colData = as.data.frame(SummarizedExperiment::colData(x0))
        ),
        scale = "linear", verbose = FALSE
    )
    xMixRob <- suppressWarnings(assessRobustness(
        xMixNA, group = "group", contrast = c("treated", "control"),
        normalization = "pqn", transformation = "log",
        imputation = c("none", "halfMin", "min"), verbose = FALSE
    ))
    expect_identical(length(results(xMixRob, "robustness")$okPipelines), 3L)
    expect_identical(results(xMixRob, "robustness")$nUnivariateCollapsed, 0L)
})

test_that("collinear stages report NA shares and collinearity diagnostics", {
    skipIfFastTests()
    x <- makeTinyRobustnessCohort(nQC = 0L, addNA = TRUE, seed = 631L)

    ## 1. Lockstep 1-to-1 collinear custom pipelines:
    ## pqn+log, median+glog, totalSum+cubeRoot -> rankFull = 3 < ncol = 5
    lockPipes <- list(
        P1 = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        P2 = mastroPipeline(
            normalizeSamples = "median", transformValues = "glog"
        ),
        P3 = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "cubeRoot"
        )
    )
    seenWarns <- character()
    xCol <- withCallingHandlers(
        assessRobustness(
            x, group = "group", contrast = c("treated", "control"),
            pipelines = lockPipes, verbose = FALSE
        ),
        warning = function(w) {
            seenWarns <<- c(seenWarns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("Collinear", seenWarns, fixed = TRUE)))
    expect_true(any(grepl("normalizeSamples", seenWarns, fixed = TRUE)))
    expect_true(any(grepl("transformValues", seenWarns, fixed = TRUE)))

    rob <- results(xCol, "robustness")
    sv <- rob$stepVariance
    expect_identical(
        sv$stage,
        c("normalizeSamples", "transformValues", "residualInteraction")
    )
    expect_true(all(is.na(sv$eta2Percent)))
    expect_true(isTRUE(attr(sv, "collinear")))
    expect_identical(
        attr(sv, "collinearStages"), c("normalizeSamples", "transformValues")
    )
    expect_true(isTRUE(rob$stageCollinearity$collinear))
    expect_identical(
        rob$stageCollinearity$collinearStages,
        c("normalizeSamples", "transformValues")
    )
    printed <- paste(utils::capture.output(print(rob)), collapse = "\n")
    expect_match(printed, "collinear|aliased", ignore.case = TRUE)
    expect_no_match(printed, "NA%", fixed = TRUE)
    expect_match(rob$sentence, "collinear", ignore.case = TRUE)
    expect_match(rob$sentence, "normalizeSamples", fixed = TRUE)
    expect_match(rob$sentence, "transformValues", fixed = TRUE)
    mt <- methodsText(xCol, includeBibtex = FALSE)$paragraphs[[
        "Cross-pipeline robustness"
    ]]
    expect_match(mt, "collinear", ignore.case = TRUE)

    ## plotStageVariance() renders in all house styles with zero warnings.
    for (st in c("mastro", "ring", "bold", "journal")) {
        expect_no_warning(p <- plotStageVariance(xCol, style = st))
        expect_s3_class(p, "ggplot")
        expect_no_warning(ggplot2::ggplot_build(p))
        expect_true(all(is.na(plotData(p)$eta2Percent)))
        expect_match(
            gsub("\\s+", " ", plotSubtitleOf(p)), "Collinear", fixed = TRUE
        )
    }
    pdfOut <- withr::local_tempfile(fileext = ".pdf")
    expect_no_error(suppressMessages(saveFigure(
        plotStageVariance(xCol), pdfOut, spec = "nature"
    )))
    expect_true(file.exists(pdfOut))

    ## 2. Partially collinear custom pipelines: 2 lockstep (norm, transform)
    ## crossed with 3 orthogonal imputers (K = 6, dfResid = 2) -> norm &
    ## transform NA, impute & residualInteraction finite and identifiable
    partPipes <- list(
        A1 = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "none"
        ),
        B1 = mastroPipeline(
            normalizeSamples = "median", transformValues = "glog",
            imputeMissing = "none"
        ),
        A2 = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "min"
        ),
        B2 = mastroPipeline(
            normalizeSamples = "median", transformValues = "glog",
            imputeMissing = "min"
        ),
        A3 = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "log",
            imputeMissing = "median"
        ),
        B3 = mastroPipeline(
            normalizeSamples = "median", transformValues = "glog",
            imputeMissing = "median"
        )
    )
    xPart <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = partPipes, name = "robPart", verbose = FALSE
    ))
    robPart <- results(xPart, "robPart")
    svPart <- robPart$stepVariance
    expect_true(is.na(svPart$eta2Percent[svPart$stage == "normalizeSamples"]))
    expect_true(is.na(svPart$eta2Percent[svPart$stage == "transformValues"]))
    expect_true(is.finite(svPart$eta2Percent[svPart$stage == "imputeMissing"]))
    expect_true(
        is.finite(svPart$eta2Percent[svPart$stage == "residualInteraction"])
    )
    expect_identical(
        robPart$stageCollinearity$collinearStages,
        c("normalizeSamples", "transformValues")
    )
    for (st in c("mastro", "ring", "bold", "journal")) {
        expect_no_warning(
            pPart <- plotStageVariance(xPart, "robPart", style = st)
        )
        expect_no_warning(ggplot2::ggplot_build(pPart))
    }

    ## 3. Partially aliased (4 pipelines: dfStage = 1 < expectedDf = 2)
    semiPipes <- list(
        P1 = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        P2 = mastroPipeline(normalizeSamples = "pqn", transformValues = "glog"),
        P3 = mastroPipeline(
            normalizeSamples = "median", transformValues = "cubeRoot"
        ),
        P4 = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "cubeRoot"
        )
    )
    xSemi <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = semiPipes, name = "robSemi", verbose = FALSE
    ))
    robSemi <- results(xSemi, "robSemi")
    expect_true(isTRUE(robSemi$stageCollinearity$collinear))
    expect_true(all(is.na(robSemi$stepVariance$eta2Percent)))

    ## 4. Orthogonal 3x3 factorial grid & single-stage control: not collinear
    xOrth <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median", "totalSum"),
        transformation = c("log", "glog", "cubeRoot"),
        name = "robOrth", verbose = FALSE
    ))
    robOrth <- results(xOrth, "robOrth")
    expect_null(robOrth$stageCollinearity)
    expect_null(attr(robOrth$stepVariance, "collinear"))
    expect_true(all(is.finite(robOrth$stepVariance$eta2Percent)))
    expect_equal(sum(robOrth$stepVariance$eta2Percent), 100, tolerance = 1e-6)
    expect_no_match(robOrth$sentence, "collinear", ignore.case = TRUE)

    xOne <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median", "totalSum"),
        transformation = "log", name = "robOne", verbose = FALSE
    ))
    robOne <- results(xOne, "robOne")
    expect_null(robOne$stageCollinearity)
    expect_equal(
        robOne$stepVariance$eta2Percent, c(100, 0), tolerance = 1e-6
    )
})

test_that("no-op impute and scale stageDesign collapse under a fixed seed", {
    skipIfFastTests()
    x0 <- makeTinyRobustnessCohort(nQC = 0L, addNA = FALSE, seed = 641L)

    ## 1. 2x2x2 orthogonal norm x trans x no-op imp on 0-NA data with
    ## non-first reference ("P05" = pqn+log+halfMin) matches default reference
    ## bit-identically and never fabricates imputeMissing variance or panel row
    xDef <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median"),
        transformation = c("log", "glog"),
        imputation = c("none", "halfMin"), verbose = FALSE
    ))
    xRef <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median"),
        transformation = c("log", "glog"),
        imputation = c("none", "halfMin"),
        reference = "P05", verbose = FALSE
    ))
    rDef <- results(xDef, "robustness")
    rRef <- results(xRef, "robustness")
    expect_identical(rRef$stepVariance, rDef$stepVariance)
    expect_null(rRef$stageCollinearity)
    expect_false("imputeMissing" %in% rRef$stepVariance$stage)
    expect_true(all(rRef$stageDesign$imputeMissing == "none"))
    expect_equal(sum(rRef$stepVariance$eta2Percent), 100, tolerance = 1e-6)
    if (requireNamespace("patchwork", quietly = TRUE)) {
        scData <- plotData(plotSpecCurve(xRef))$panel2
        expect_false("impute" %in% scData$stage)
        expect_false("scale" %in% scData$stage)
    }

    ## 2. 3x1x2 norm x no-op imp with non-first reference ("P04") and
    ## custom pipelines with differing no-op imputers give normalizeSamples
    ## 100% and zero spurious collinearity
    xNormImp <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median", "totalSum"),
        transformation = "log",
        imputation = c("none", "halfMin"),
        reference = "P04", verbose = FALSE
    ))
    rNI <- results(xNormImp, "robustness")
    expect_null(rNI$stageCollinearity)
    expect_identical(
        rNI$stepVariance$stage, c("normalizeSamples", "residualInteraction")
    )
    expect_equal(rNI$stepVariance$eta2Percent, c(100, 0), tolerance = 1e-6)

    xCustImp <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        pipelines = list(
            A = mastroPipeline(
                normalizeSamples = "pqn", transformValues = "log",
                imputeMissing = "none"
            ),
            B = mastroPipeline(
                normalizeSamples = "median", transformValues = "log",
                imputeMissing = "halfMin"
            ),
            C = mastroPipeline(
                normalizeSamples = "totalSum", transformValues = "log",
                imputeMissing = "min"
            )
        ),
        verbose = FALSE
    ))
    rCI <- results(xCustImp, "robustness")
    expect_null(rCI$stageCollinearity)
    expect_identical(
        rCI$stepVariance$stage, c("normalizeSamples", "residualInteraction")
    )
    expect_equal(rCI$stepVariance$eta2Percent, c(100, 0), tolerance = 1e-6)

    ## 3. norm x scale with non-first reference ("P04") and custom
    ## pipelines with varying scaleFeatures keep scaleFeatures = "none" in
    ## univariate stageDesign with zero spurious collinearity
    xNormSc <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "median", "totalSum"),
        transformation = "log",
        scaling = c("none", "pareto"),
        reference = "P04", verbose = FALSE
    ))
    rNS <- results(xNormSc, "robustness")
    expect_null(rNS$stageCollinearity)
    expect_true(all(rNS$stageDesign$scaleFeatures == "none"))
    expect_identical(
        rNS$stepVariance$stage, c("normalizeSamples", "residualInteraction")
    )
    expect_equal(rNS$stepVariance$eta2Percent, c(100, 0), tolerance = 1e-6)
    if (requireNamespace("patchwork", quietly = TRUE)) {
        scData2 <- plotData(plotSpecCurve(xNormSc))$panel2
        expect_false("scale" %in% scData2$stage)
    }

    ## 4. Omitted imputeMissing collapses with explicit
    ## preceding no-op imputeMissing ("none" / "halfMin") even under seeded run
    xSeed <- suppressWarnings(assessRobustness(
        x0, group = "group", contrast = c("treated", "control"),
        pipelines = list(
            NoImp = mastroPipeline(transformValues = "log"),
            ImpNone = mastroPipeline(
                imputeMissing = "none", transformValues = "log"
            ),
            ImpHalf = mastroPipeline(
                imputeMissing = "halfMin", transformValues = "log"
            )
        ),
        seed = 42L, verbose = FALSE
    ))
    rSeed <- results(xSeed, "robustness")
    expect_identical(length(rSeed$okPipelines), 1L)
    expect_identical(rSeed$nUnivariateCollapsed, 2L)
    expect_identical(
        rSeed$notAssessed$reason, "fewerThanTwoDistinctAnalyses"
    )
})

test_that("useWeights = TRUE notes weighted shares in summary text", {
    skipIfFastTests()
    x <- makeTinyRobustnessCohort(nQC = 0L, addNA = FALSE, seed = 651L)
    pipes <- list(
        A = mastroPipeline(normalizeSamples = "none", transformValues = "log"),
        B = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        C = mastroPipeline(
            normalizeSamples = "median", transformValues = "log"
        )
    )
    xW <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = pipes, useWeights = TRUE, minProp = 0.6,
        verbose = FALSE, seed = 1L
    ))
    xU <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = pipes, useWeights = FALSE, minProp = 0.6,
        verbose = FALSE, seed = 1L
    ))
    rW <- results(xW, "robustness")
    rU <- results(xU, "robustness")
    mtW <- paste(
        unlist(methodsText(xW, includeBibtex = FALSE)$paragraphs),
        collapse = " "
    )
    mtU <- paste(
        unlist(methodsText(xU, includeBibtex = FALSE)$paragraphs),
        collapse = " "
    )

    expect_match(rW$sentence, "weighted shares", ignore.case = TRUE)
    expect_match(rW$sentence, "threshold >= 60%", fixed = TRUE)
    expect_match(mtW, "weighted shares", ignore.case = TRUE)
    expect_false(grepl("weighted", rU$sentence, ignore.case = TRUE))
    expect_false(grepl("weighted", mtU, ignore.case = TRUE))
})

test_that("0-residual-df residualInteraction is NA", {
    skipIfFastTests()
    x <- makeTinyRobustnessCohort(nQC = 0L, addNA = TRUE, seed = 661L)

    ## 1. Lockstep collinear grid (2 stages, 3 pipelines, dfResid = 0)
    lockPipes <- list(
        P1 = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        P2 = mastroPipeline(
            normalizeSamples = "median", transformValues = "glog"
        ),
        P3 = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "cubeRoot"
        )
    )
    xLock <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = lockPipes, name = "robLock", verbose = FALSE
    ))
    pLock <- plotStageVariance(xLock, "robLock")
    pdLock <- plotData(pLock)
    expect_identical(
        pdLock$lbl[as.character(pdLock$stage) == "residualInteraction"],
        "NA (0 residual df)"
    )
    expect_identical(
        pdLock$lbl[as.character(pdLock$stage) == "normalizeSamples"],
        "NA (collinear)"
    )
    expect_identical(
        pdLock$lbl[as.character(pdLock$stage) == "transformValues"],
        "NA (collinear)"
    )

    ## 2. Saturated non-collinear multi-stage grid (3 norm x 2 trans, K = 4,
    ## rankFull = nColsFull = 4 -> dfResid = 0, not collinear)
    satPipes <- list(
        P1 = mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        P2 = mastroPipeline(
            normalizeSamples = "median", transformValues = "log"
        ),
        P3 = mastroPipeline(
            normalizeSamples = "totalSum", transformValues = "log"
        ),
        P4 = mastroPipeline(
            normalizeSamples = "pqn", transformValues = "glog"
        )
    )
    xSat <- suppressWarnings(assessRobustness(
        x, group = "group", contrast = c("treated", "control"),
        pipelines = satPipes, name = "robSat", verbose = FALSE
    ))
    robSat <- results(xSat, "robSat")
    svSat <- robSat$stepVariance
    expect_null(robSat$stageCollinearity)
    expect_identical(attr(svSat, "dfResid"), 0L)
    expect_true(is.finite(svSat$eta2Percent[svSat$stage == "normalizeSamples"]))
    expect_true(is.finite(svSat$eta2Percent[svSat$stage == "transformValues"]))
    expect_true(is.na(svSat$eta2Percent[svSat$stage == "residualInteraction"]))

    for (st in c("mastro", "ring", "bold", "journal")) {
        expect_no_warning(pSat <- plotStageVariance(xSat, "robSat", style = st))
        expect_no_warning(ggplot2::ggplot_build(pSat))
        pdSat <- plotData(pSat)
        expect_identical(
            pdSat$lbl[as.character(pdSat$stage) == "residualInteraction"],
            "NA (0 residual df)"
        )
    }
})

test_that("pipeline agreement is the median over pairs of stored matrices", {
    ## Known answer: off-diagonal values 0.9, 0.5, 0.7 have median 0.7.
    rMat <- matrix(
        c(1, 0.9, 0.5, 0.9, 1, 0.7, 0.5, 0.7, 1), nrow = 3L,
        dimnames = list(paste0("P", 1:3), paste0("P", 1:3))
    )
    jMat <- matrix(
        c(1, 0.2, 0.4, 0.2, 1, 0.6, 0.4, 0.6, 1), nrow = 3L,
        dimnames = dimnames(rMat)
    )
    agr <- MastroLab:::.pipelineAgreement(rMat, jMat)
    expect_equal(agr$medianRankCor, 0.7)
    expect_equal(agr$medianJaccard, 0.4)
    ## One pipeline, or no stored matrix: not defined.
    one <- MastroLab:::.pipelineAgreement(matrix(1, 1L, 1L), NULL)
    expect_true(is.na(one$medianRankCor))
    expect_true(is.na(one$medianJaccard))
    expect_identical(
        MastroLab:::.rankAgreementText(list(rankCorMatrix = NULL)), ""
    )
})

test_that("sentence, print and subtitles report the agreement of pipelines", {
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    x <- suppressWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
        verbose = FALSE
    ))
    rob <- results(x, "robustness")
    medR <- stats::median(rob$rankCorMatrix[upper.tri(rob$rankCorMatrix)])
    expect_match(
        rob$sentence,
        sprintf(
            "median pairwise rank correlation of their statistics = %.2f",
            medR
        ),
        fixed = TRUE
    )
    expect_match(
        rob$sentence, "not replication in other samples", fixed = TRUE
    )
    expect_no_match(rob$sentence, "K_eff", fixed = TRUE)
    out <- paste(utils::capture.output(print(rob)), collapse = "\n")
    expect_match(out, "Agreement between pipelines", fixed = TRUE)
    expect_match(out, "Jaccard of significant sets", fixed = TRUE)
    expect_no_match(out, "K_eff", fixed = TRUE)
    for (p in list(plotRobustnessVolcano(x), plotPipelineOverlap(x))) {
        subTxt <- gsub("\\s+", " ", plotSubtitleOf(p))
        expect_match(subTxt, "median rank correlation", fixed = TRUE)
        expect_no_match(subTxt, "effective", fixed = TRUE)
    }
    ## The stored effective count lies between 1 and the number of pipelines.
    expect_gte(rob$kEffective, 1)
    expect_lte(rob$kEffective, length(rob$okPipelines))
})

test_that("assessRobustness() says how the covariates entered the model", {
    skipIfFastTests()
    ex <- exampleData()
    ex$plate <- rep(1:3, length.out = ncol(ex))
    run <- function(covariates, verbose = TRUE) {
        testthat::capture_messages(suppressWarnings(assessRobustness(
            ex, contrast = c("treated", "control"), covariates = covariates,
            normalization = c("pqn", "mdfc"), transformation = "log",
            verbose = verbose
        )))
    }
    line <- "Covariates in the model: `batch` (2 categories), `plate` (linear"
    expect_match(run(c("batch", "plate")), line, fixed = TRUE, all = FALSE)
    expect_length(run(c("batch", "plate"), verbose = FALSE), 0L)
})
