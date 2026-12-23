## Tests for limma covariate sanitization & factor level dropping,
## Wilcoxon n >= 50 FDR retention, partially paired limma, testANOVA error
## method name, fitPLSDA betweenSubject floor & multi-class NIPALS init,
## scaleFeatures("none"), and embedTSNE boundary perplexity.

test_that("limma covariates handle non-syntactic and unused levels", {
    set.seed(4201L)
    nF <- 24L
    nS <- 20L
    mat <- matrix(stats::rnorm(nF * nS, 10, 0.4), nrow = nF, ncol = nS)
    mat[1:4, 11:20] <- mat[1:4, 11:20] + 1.5
    dimnames(mat) <- list(
        sprintf("F%02d", seq_len(nF)), sprintf("S%02d", seq_len(nS))
    )
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = rep(c("control", "treated"), each = 10L),
        plate = factor(
            rep(c("Plate-1", "Plate 2"), times = 10L),
            levels = c("Plate-1", "Plate 2", "Unused-Plate")
        ),
        dose = ordered(rep(paste0("D", 1:5), times = 4L)),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )

    ## Bit-identical across options("contrasts") with non-syntactic levels.
    r1 <- withr::with_options(
        list(contrasts = c("contr.treatment", "contr.poly")),
        results(testContrast(
            x, contrast = c("treated", "control"),
            covariates = c("plate", "dose"), verbose = FALSE
        ), "treated_vs_control")
    )
    r2 <- withr::with_options(
        list(contrasts = c("contr.sum", "contr.poly")),
        results(testContrast(
            x, contrast = c("treated", "control"),
            covariates = c("plate", "dose"), verbose = FALSE
        ), "treated_vs_control")
    )
    expect_equal(r1$log2FC, r2$log2FC, tolerance = 1e-12)
    expect_equal(r1$pValue, r2$pValue, tolerance = 1e-12)

    a1 <- results(testANOVA(
        x, covariates = c("plate", "dose"), verbose = FALSE
    ), "anova")
    expect_true(all(a1$status == "ok"))
})

test_that("Wilcoxon n >= 50 constant separated feature enters FDR adjustment", {
    set.seed(4202L)
    nF <- 20L
    nS <- 54L
    mat <- matrix(stats::rnorm(nF * nS, 10, 0.5), nrow = nF, ncol = nS)
    mat[1L, 1:27] <- 10.0
    mat[1L, 28:54] <- 15.0
    dimnames(mat) <- list(
        sprintf("F%02d", seq_len(nF)), sprintf("S%02d", seq_len(nS))
    )
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = rep(c("control", "treated"), each = 27L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
    tc <- testContrast(
        x, contrast = c("treated", "control"), method = "wilcoxon",
        verbose = FALSE
    )
    res <- results(tc, "treated_vs_control")
    expect_true(is.finite(res$pValue[1L]))
    expect_lt(res$pValue[1L], 1e-6)
    expect_true(is.finite(res$adjPValue[1L]))
    expect_lt(res$adjPValue[1L], 1e-5)
    ## ciNotEstimable hits stay visible across volcano, effects, and p-values.
    pVol <- plotVolcano(tc)
    expect_true("F01" %in% rownames(plotData(pVol)))
    expect_match(pVol$labels$subtitle, "1 of 20 tested features", fixed = TRUE)
    pEff <- plotEffects(tc, topN = 5L)
    expect_true("F01" %in% as.character(plotData(pEff)$feature))
    pPv <- plotPValues(tc)
    expect_identical(nrow(plotData(pPv)), 20L)

    ## Imputed constant-arm feature with ciNotEstimable triggers sparse guard.
    raw2 <- 2^mat
    raw2[1L, 1:27] <- NA_real_
    xImp <- MastroExperiment(
        assays = list(raw = raw2), colData = cd, verbose = FALSE
    )
    xImp <- transformValues(xImp, "log", offset = 0, verbose = FALSE)
    xImp <- imputeMissing(xImp, "halfMin", verbose = FALSE)
    expect_warning(
        testContrast(
            xImp, contrast = c("treated", "control"), method = "wilcoxon",
            from = "imputed", verbose = FALSE
        ),
        regexp = "fewer than 2 measured values"
    )
})

test_that("partially paired limma keeps features with unshared support", {
    set.seed(4203L)
    nF <- 15L
    grp <- c(rep("A", 7L), rep("B", 7L))
    subj <- c(
        "P1", "P2", "P3", "UA1", "UA2", "UA3", "UA4",
        "P1", "P2", "P3", "UB1", "UB2", "UB3", "UB4"
    )
    mat <- matrix(stats::rnorm(nF * 14L, 10, 0.4), nrow = nF)
    mat[1L, grp == "B"] <- mat[1L, grp == "B"] + 2.0
    ## Only 2 complete shared pairs on F1 (P3 missing in B), plus 4 unshared.
    mat[1L, grp == "B" & subj == "P3"] <- NA_real_
    dimnames(mat) <- list(sprintf("F%02d", seq_len(nF)), sprintf("S%02d", 1:14))
    x <- MastroExperiment(
        assays = list(log2 = mat),
        colData = data.frame(
            sampleType = "study", group = grp, subject = subj,
            row.names = colnames(mat)
        ),
        scale = "log", logBase = 2, verbose = FALSE
    )
    res <- results(suppressWarnings(testContrast(
        x, contrast = c("B", "A"), method = "limma", block = "subject",
        verbose = FALSE
    )), "B_vs_A")
    expect_identical(res$status[1L], "ok")
    expect_true(is.finite(res$pValue[1L]))
})

test_that("testANOVA('kruskal') with covariates names 'kruskal' in error", {
    ex <- transformValues(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE),
        method = "log", verbose = FALSE
    )
    expect_error(
        testANOVA(
            ex, method = "kruskal", covariates = "batch", verbose = FALSE
        ),
        regexp = 'Method "kruskal" does not adjust for covariates'
    )
})

test_that("fitPLSDA betweenSubject floor and multi-class NIPALS init work", {
    set.seed(4204L)
    blockInfo <- list(
        design = "betweenSubject",
        unitClass = factor(rep(c("A", "B"), each = 3L)),
        ids = paste0("U", 1:6)
    )
    lim <- MastroLab:::.permutationLimit(
        blockInfo, nPerm = 100L, yFac = blockInfo$unitClass
    )
    expect_false(is.null(lim))
    expect_equal(lim$minAttainableP, 2 / choose(6, 3), tolerance = 1e-12)

    ## Multi-class NIPALS: class 1 on feature 1; classes 2 vs 3 on feature 2.
    nS <- 30L
    nF <- 12L
    y <- factor(
        rep(c("C1", "C2", "C3"), each = 10L), levels = c("C1", "C2", "C3")
    )
    xMat <- matrix(stats::rnorm(nS * nF, 0, 0.2), nrow = nS, ncol = nF)
    xMat[y == "C1", 1L] <- xMat[y == "C1", 1L] + 6.0
    xMat[y == "C2", 2L] <- xMat[y == "C2", 2L] + 4.0
    xMat[y == "C3", 2L] <- xMat[y == "C3", 2L] - 4.0
    pr1 <- MastroLab:::.fastMultiPLS2(xMat, xMat, y, predI = 2L)
    pred1 <- levels(y)[max.col(pr1$yhat)]
    expect_gt(mean(pred1 == as.character(y)), 0.90)

    yRot <- factor(as.character(y), levels = c("C2", "C3", "C1"))
    pr2 <- MastroLab:::.fastMultiPLS2(xMat, xMat, yRot, predI = 2L)
    expect_equal(pr1$yhat[, c(2L, 3L, 1L)], pr2$yhat, tolerance = 1e-5)

    ## 4-class orthogonal first-level centroid does not collapse weights to 0.
    y4 <- factor(
        rep(c("Mid1", "Mid2", "Low", "High"), each = 6L),
        levels = c("Mid1", "Mid2", "Low", "High")
    )
    x4 <- matrix(0, nrow = 24L, ncol = 4L)
    x4[y4 == "Low", 1L] <- -2
    x4[y4 == "High", 1L] <- 2
    x4[, 2L] <- rep(c(-1, 1), 12L)
    pr4a <- MastroLab:::.fastMultiPLS2(x4, x4, y4, predI = 1L)
    y4b <- factor(as.character(y4), levels = c("Low", "High", "Mid1", "Mid2"))
    pr4b <- MastroLab:::.fastMultiPLS2(x4, x4, y4b, predI = 1L)
    expect_equal(sqrt(sum(pr4a$w1^2)), 1, tolerance = 1e-12)
    expect_equal(pr4a$yhat[, c(3L, 4L, 1L, 2L)], pr4b$yhat, tolerance = 1e-6)
})

test_that("scaleFeatures none skips scaled tag and guards all-NA", {
    ex <- transformValues(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE),
        method = "log", verbose = FALSE
    )
    sNone <- scaleFeatures(ex, method = "none", verbose = FALSE)
    lay <- layers(sNone)
    sRow <- lay[lay$name == "scaled", , drop = FALSE]
    expect_false(grepl("scaled", sRow$steps, fixed = TRUE))
    expect_s4_class(
        scaleFeatures(
            sNone, method = "pareto", name = "pareto2", verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_s4_class(
        fitPCA(sNone, from = "scaled", scale = "pareto", verbose = FALSE),
        "MastroExperiment"
    )

    matNa <- matrix(c(NA_real_, NA_real_, 1, 2), nrow = 2L, byrow = TRUE)
    rownames(matNa) <- c("F1", "F2")
    expect_error(
        MastroLab:::.scaleCenter(matNa),
        class = "mastro_error_assumption"
    )
    ab <- matrix(c(TRUE, TRUE, FALSE, FALSE), nrow = 2L, byrow = TRUE)
    rownames(ab) <- c("F1", "F2")
    expect_error(
        MastroLab:::.scaleCenter(matNa, aboveLimit = ab),
        regexp = "filterFeatures\\(x, useQCFlags = FALSE, exclude =",
        class = "mastro_error_assumption"
    )
})

test_that("embedTSNE accepts perplexity = 2 at n = 7", {
    expect_equal(MastroLab:::.resolveTsnePerplexity(2, 7L), 2)
    expect_error(
        MastroLab:::.resolveTsnePerplexity(2.1, 7L),
        class = "mastro_error_input"
    )
})
