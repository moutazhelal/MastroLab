## Fast-tier tests of:
## - missing internal standard warnings (lipidClassIS and pooled IS)
## - stale stored PCA refusal in embedUMAP(), embedTSNE(), and plotScores()
## - testContrast() Methods text for welch, wilcoxon, and small limma
## - median normalization quotientSupport recording and verbose summary
## - fitPLSDA()/fitOPLSDA() repeated non-block column warning phrasing
## - study-fit linear drift expected-loss trigger (design-median vs 1 feature)
## - distribution-free symmetry factor and band (plot, assess, and warning)

makeMissingISFixture <- function(dropClass = FALSE, dropOneIS = FALSE) {
    set.seed(41L)
    nF <- 12L
    nS <- 8L
    mat <- matrix(
        stats::rlnorm(nF * nS, meanlog = 9, sdlog = 0.1),
        nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            sprintf("S%02d", seq_len(nS))
        )
    )
    rd <- data.frame(
        ionMode = rep("positive", nF),
        lipidClass = rep(c("PC", "PE"), each = nF / 2L),
        row.names = rownames(mat),
        stringsAsFactors = FALSE
    )
    cd <- data.frame(
        sampleType = rep("study", nS),
        group = rep(c("control", "treated"), each = nS / 2L),
        batch = rep("B1", nS),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    isMat <- matrix(
        c(rep(100, nS), rep(400, nS)),
        nrow = 2L, ncol = nS, byrow = TRUE,
        dimnames = list(c("IS_PC", "IS_PE"), colnames(mat))
    )
    if (dropClass) {
        isMat["IS_PC", "S02"] <- NA_real_
    }
    if (dropOneIS) {
        isMat["IS_PC", "S03"] <- NA_real_
    }
    isRd <- data.frame(
        ionMode = c("positive", "positive"),
        lipidClass = c("PC", "PE"),
        row.names = rownames(isMat),
        stringsAsFactors = FALSE
    )
    isSe <- SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = isMat), rowData = isRd
    )
    MastroExperiment(
        assays = list(raw = mat), rowData = rd, colData = cd,
        internalStandards = isSe, verbose = FALSE
    )
}

test_that("lipidClassIS and pooled IS warn when a standard is missing", {
    xComplete <- makeMissingISFixture()
    expect_no_warning(
        normalizeSamples(xComplete, "lipidClassIS", verbose = FALSE)
    )
    expect_no_warning(
        normalizeSamples(xComplete, "internalStandard", verbose = FALSE)
    )

    xClass <- makeMissingISFixture(dropClass = TRUE)
    wClass <- character()
    clsClass <- list()
    yClass <- withCallingHandlers(
        normalizeSamples(xClass, "lipidClassIS", verbose = FALSE),
        warning = function(w) {
            wClass <<- c(wClass, conditionMessage(w))
            clsClass <<- c(clsClass, list(class(w)))
            invokeRestart("muffleWarning")
        }
    )
    expect_length(wClass, 1L)
    expect_true("mastro_warning_requirement" %in% clsClass[[1L]])
    expect_match(wClass[1L], "S02", fixed = TRUE)
    expect_match(wClass[1L], "PC", fixed = TRUE)
    expect_match(wClass[1L], "every internal standard of that class",
                 fixed = TRUE)
    expect_match(wClass[1L], "set to missing (NA)", fixed = TRUE)
    expect_false(grepl("remaining measured standard", wClass[1L], fixed = TRUE))
    normM <- SummarizedExperiment::assay(yClass, "normalized")
    expect_true(is.na(normM[1L, "S02"]))

    xPool <- makeMissingISFixture(dropOneIS = TRUE)
    wPool <- character()
    clsPool <- list()
    yPool <- withCallingHandlers(
        normalizeSamples(xPool, "internalStandard", verbose = FALSE),
        warning = function(w) {
            wPool <<- c(wPool, conditionMessage(w))
            clsPool <<- c(clsPool, list(class(w)))
            invokeRestart("muffleWarning")
        }
    )
    expect_length(wPool, 1L)
    expect_true("mastro_warning_requirement" %in% clsPool[[1L]])
    expect_match(wPool[1L], "S03", fixed = TRUE)
    expect_match(wPool[1L], "IS_PC", fixed = TRUE)
    expect_match(wPool[1L], "remaining measured standard", fixed = TRUE)
    expect_false(grepl("left uncorrected", wPool[1L], fixed = TRUE))
    rawP <- SummarizedExperiment::assay(xPool, "raw")
    normP <- SummarizedExperiment::assay(yPool, "normalized")
    refPool <- stats::median(c(rep(200, 7L), 400))
    expect_equal(
        normP[1L, "S03"], rawP[1L, "S03"] * (refPool / 400), tolerance = 1e-6
    )
})

test_that("embedUMAP, embedTSNE, and plotScores refuse a stale stored PCA", {
    skipIfFastTests()
    ex <- suppressWarnings(qcMetrics(exampleData(), verbose = FALSE))
    x <- suppressWarnings(transformValues(ex, "log", verbose = FALSE))
    x <- suppressWarnings(imputeMissing(x, "halfMin", verbose = FALSE))
    x <- suppressWarnings(fitPCA(x, verbose = FALSE))
    y <- suppressWarnings(filterFeatures(x, verbose = FALSE))

    calls <- list(
        function(obj) embedUMAP(obj, seed = 1L, verbose = FALSE),
        function(obj) {
            embedUMAP(obj, useDimred = "PCA", seed = 1L, verbose = FALSE)
        },
        function(obj) embedTSNE(obj, seed = 1L, verbose = FALSE),
        function(obj) {
            embedTSNE(obj, useDimred = "PCA", seed = 1L, verbose = FALSE)
        }
    )
    for (fn in calls) {
        err <- expect_error(fn(y), class = "mastro_error_requirement")
        msg <- conditionMessage(err)
        expect_match(msg, "110", fixed = TRUE)
        expect_match(msg, "69", fixed = TRUE)
        expect_match(msg, "fitPCA(x)", fixed = TRUE)
        expect_match(msg, "useDimred = NULL", fixed = TRUE)
    }

    errPlot <- expect_error(plotScores(y), class = "mastro_error_requirement")
    msgPlot <- conditionMessage(errPlot)
    expect_match(msgPlot, "110", fixed = TRUE)
    expect_match(msgPlot, "69", fixed = TRUE)
    expect_match(msgPlot, "fitPCA(x)", fixed = TRUE)

    yFresh <- suppressWarnings(fitPCA(y, verbose = FALSE))
    expect_no_error(embedUMAP(yFresh, seed = 1L, verbose = FALSE))
    expect_no_error(embedTSNE(yFresh, seed = 1L, verbose = FALSE))
    expect_s3_class(plotScores(yFresh), "ggplot")

    ## dropExcluded() and x[rows, ] removing fitted features must also stop.
    zDrop <- dropExcluded(y, verbose = FALSE)
    expect_error(
        embedUMAP(zDrop, seed = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(
        embedTSNE(zDrop, seed = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(plotScores(zDrop), class = "mastro_error_requirement")
    xSubRows <- x[seq_len(80L), ]
    expect_error(
        embedUMAP(xSubRows, seed = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(
        embedTSNE(xSubRows, seed = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(plotScores(xSubRows), class = "mastro_error_requirement")

    ## Dropping only features never in the fit, or subsetting samples, stays
    ## silent.
    zNeverFitted <- dropExcluded(yFresh, verbose = FALSE)
    expect_no_warning(embedUMAP(zNeverFitted, seed = 1L, verbose = FALSE))
    expect_no_warning(embedTSNE(zNeverFitted, seed = 1L, verbose = FALSE))
    expect_s3_class(expect_no_warning(plotScores(zNeverFitted)), "ggplot")
    xSubCols <- x[, seq_len(20L)]
    expect_s3_class(expect_no_warning(plotScores(xSubCols)), "ggplot")

    xConst <- x
    matC <- SummarizedExperiment::assay(xConst, "imputed")
    matC[1L, ] <- 5
    SummarizedExperiment::assay(xConst, "imputed") <- matC
    xConst <- suppressWarnings(fitPCA(xConst, verbose = FALSE))
    expect_no_warning(embedUMAP(xConst, seed = 1L, verbose = FALSE))
    expect_no_warning(embedTSNE(xConst, seed = 1L, verbose = FALSE))
    expect_s3_class(expect_no_warning(plotScores(xConst)), "ggplot")

    ## Stored PCA missing `fittedFeatures` metadata must stop (not pass).
    xNoMeta <- x
    embNoMeta <- SingleCellExperiment::reducedDim(xNoMeta, "PCA")
    fdNoMeta <- SingleCellExperiment::factorData(embNoMeta)
    S4Vectors::metadata(fdNoMeta)$fittedFeatures <- NULL
    SingleCellExperiment::factorData(embNoMeta) <- fdNoMeta
    SingleCellExperiment::reducedDim(xNoMeta, "PCA") <- embNoMeta
    expect_error(
        embedUMAP(xNoMeta, seed = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(
        embedTSNE(xNoMeta, seed = 1L, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(plotScores(xNoMeta), class = "mastro_error_requirement")

    ## Equal-length renamed features state that the active feature names
    ## differ from the fitted set.
    xRenamed <- x
    embRen <- SingleCellExperiment::reducedDim(xRenamed, "PCA")
    fdRen <- SingleCellExperiment::factorData(embRen)
    S4Vectors::metadata(fdRen)$fittedFeatures <- paste0(
        "R_", S4Vectors::metadata(fdRen)$fittedFeatures
    )
    SingleCellExperiment::factorData(embRen) <- fdRen
    SingleCellExperiment::reducedDim(xRenamed, "PCA") <- embRen
    errRen <- expect_error(
        plotScores(xRenamed),
        class = "mastro_error_requirement"
    )
    msgRen <- conditionMessage(errRen)
    expect_match(msgRen, "fitted on 110 feature(s)", fixed = TRUE)
    expect_match(msgRen, "active feature names in `x` differ", fixed = TRUE)

    ## Corrupted formatVersion refusal reports missing format version.
    errFmt <- expect_error(
        MastroLab:::.recordFormatVersion(list(formatVersion = NULL)),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(errFmt), "has no format version", fixed = TRUE
    )
})

test_that("testContrast Methods text reports only options actually used", {
    set.seed(43L)
    mat <- matrix(
        stats::rnorm(14L * 12L, mean = 10, sd = 0.4), nrow = 14L, ncol = 12L,
        dimnames = list(sprintf("F%02d", 1:14), sprintf("S%02d", 1:12))
    )
    mat[1:3, 7:12] <- mat[1:3, 7:12] + 1.5
    cd <- data.frame(
        sampleType = rep("study", 12L),
        group = rep(c("control", "treated"), each = 6L),
        batch = rep("B1", 12L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )

    xW <- testContrast(
        x, contrast = c("treated", "control"), method = "welch", verbose = FALSE
    )
    txtW <- methodsText(xW, includeBibtex = FALSE)$text
    expect_false(grepl("trend =", txtW, fixed = TRUE))
    expect_false(grepl("robust =", txtW, fixed = TRUE))

    xWx <- suppressWarnings(testContrast(
        x, contrast = c("treated", "control"), method = "wilcoxon",
        verbose = FALSE
    ))
    txtWx <- methodsText(xWx, includeBibtex = FALSE)$text
    expect_false(grepl("trend =", txtWx, fixed = TRUE))
    expect_false(grepl("robust =", txtWx, fixed = TRUE))

    xLim <- testContrast(
        x, contrast = c("treated", "control"), method = "limma", verbose = FALSE
    )
    txtLim <- methodsText(xLim, includeBibtex = FALSE)$text
    expect_match(txtLim, "trend = TRUE, robust = TRUE", fixed = TRUE)

    xSmall <- x[1:8, ]
    xLimSmall <- suppressWarnings(testContrast(
        xSmall, contrast = c("treated", "control"), method = "limma",
        verbose = FALSE
    ))
    txtSmall <- methodsText(xLimSmall, includeBibtex = FALSE)$text
    expect_match(txtSmall, "trend = FALSE, robust = TRUE", fixed = TRUE)

    ## testANOVA(method = "limma") on < 10 features also drops trend = TRUE
    ## and records trendApplied = FALSE so methodsText() says trend = FALSE.
    cd3 <- cd
    cd3$group <- rep(c("control", "treated", "placebo"), each = 4L)
    xAnovaSmall <- MastroExperiment(
        assays = list(log2 = mat[1:8, , drop = FALSE]),
        colData = cd3, scale = "log", logBase = 2, verbose = FALSE
    )
    xAnova <- suppressWarnings(testANOVA(
        xAnovaSmall, method = "limma", verbose = FALSE
    ))
    recAnova <- tail(provenance(xAnova, asList = TRUE), 1L)[[1L]]
    expect_false(isTRUE(recAnova$diagnostics$trendApplied))
    txtAnova <- methodsText(xAnova, includeBibtex = FALSE)$text
    expect_match(txtAnova, "trend = FALSE", fixed = TRUE)
    expect_false(grepl("trend = TRUE", txtAnova, fixed = TRUE))
})

test_that("median normalization records and prints quotientSupport like pqn", {
    set.seed(44L)
    mat <- matrix(
        stats::rlnorm(30L * 8L, meanlog = 8, sdlog = 0.2),
        nrow = 30L, ncol = 8L,
        dimnames = list(sprintf("F%02d", 1:30), sprintf("S%02d", 1:8))
    )
    mat[1:3, 1L] <- NA_real_
    cd <- data.frame(
        sampleType = rep("study", 8L),
        batch = rep("B1", 8L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    msgs <- character()
    yMed <- withCallingHandlers(
        normalizeSamples(x, "median", verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    yPqn <- normalizeSamples(x, "pqn", verbose = FALSE)
    recM <- tail(provenance(yMed, asList = TRUE), 1L)[[1L]]
    recP <- tail(provenance(yPqn, asList = TRUE), 1L)[[1L]]
    expect_identical(
        names(recM$learned$quotientSupport),
        names(recP$learned$quotientSupport)
    )
    expect_identical(
        recM$diagnostics$quotientSupport$minUsableQuotients,
        recP$diagnostics$quotientSupport$minUsableQuotients
    )
    expect_true(
        any(grepl("Median usable quotients per sample:", msgs, fixed = TRUE))
    )

    xLog <- transformValues(x, "log", verbose = FALSE)
    msgsLog <- character()
    yMedLog <- withCallingHandlers(
        normalizeSamples(xLog, "median", verbose = TRUE),
        message = function(m) {
            msgsLog <<- c(msgsLog, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    recML <- tail(provenance(yMedLog, asList = TRUE), 1L)[[1L]]
    expect_identical(recML$learned$quotientSupport$minUsableQuotients, 27L)
    expect_true(
        any(grepl("Median usable quotients per sample:", msgsLog, fixed = TRUE))
    )
})

test_that("fitPLSDA block-column warning explains subjects vs design block", {
    skip_if_not_installed("ropls")
    set.seed(45L)
    mat <- matrix(stats::rnorm(16L * 12L, mean = 10, sd = 0.2), nrow = 16L)
    mat[1:6, 7:12] <- mat[1:6, 7:12] + 2.5
    dimnames(mat) <- list(sprintf("F%02d", 1:16), sprintf("S%02d", 1:12))
    cd <- data.frame(
        sampleType = rep("study", 12L),
        group = rep(c("control", "treated"), each = 6L),
        block = rep(c("D1", "D2", "D3"), times = 4L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        assays = list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
    w <- testthat::capture_warnings(
        fitPLSDA(
            x, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
            seed = 1L, verbose = FALSE
        )
    )
    hit <- w[grepl("\"block\"", w, fixed = TRUE)]
    expect_length(hit, 1L)
    expect_match(hit, "3 distinct values", fixed = TRUE)
    expect_match(hit, "subjects or repeated measurements", fixed = TRUE)
    expect_match(hit, "preparation day, no action is needed", fixed = TRUE)

    cdOk <- cd
    cdOk$block <- NULL
    cdOk$prepBlock <- rep(c("P1", "P2"), times = 6L)
    cdOk$plateID <- rep(c("PL1", "PL2"), times = 6L)
    xOk <- MastroExperiment(
        assays = list(log2 = mat), colData = cdOk, scale = "log", logBase = 2,
        verbose = FALSE
    )
    wOk <- testthat::capture_warnings(
        fitPLSDA(
            xOk, nComp = 1L, nFolds = 3L, nRepeats = 1L, nPerm = 19L,
            seed = 1L, verbose = FALSE
        )
    )
    expect_false(any(grepl("without `block`", wOk, fixed = TRUE)))
})

test_that("study-fit linear drift warns on design or median loss", {
    skipIfFastTests()
    set.seed(46L)
    nS <- 24L
    grp <- rep(c("A", "B", "B", "A"), times = 6L)
    ord <- seq_len(nS)
    mat <- matrix(
        stats::rlnorm(16L * nS, meanlog = 8, sdlog = 0.05),
        nrow = 16L, ncol = nS,
        dimnames = list(sprintf("F%02d", 1:16), sprintf("S%02d", ord))
    )
    keepF1 <- c(head(which(grp == "A"), 4L), tail(which(grp == "B"), 4L))
    mat[1L, setdiff(seq_len(nS), keepF1)] <- NA_real_
    cd <- data.frame(
        sampleType = rep("study", nS), group = grp, batch = rep("B1", nS),
        injectionOrder = ord, row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    msgs <- character()
    expect_no_warning(
        y <- withCallingHandlers(
            correctDrift(
                x, "linear", fitOn = "study", group = "group", verbose = TRUE
            ),
            message = function(m) {
                msgs <<- c(msgs, conditionMessage(m))
                invokeRestart("muffleMessage")
            }
        )
    )
    msgAll <- paste(msgs, collapse = " ")
    expect_match(
        msgAll, "1 active feature(s) exceed 10% expected loss", fixed = TRUE
    )
    expect_match(msgAll, "largest 92.4%", fixed = TRUE)
    expect_false(grepl("\\([^()]*\\(", msgAll))
    mt <- methodsText(y, includeBibtex = FALSE)$text
    expect_match(
        mt, "1 active feature(s) exceeded 10% expected loss", fixed = TRUE
    )
    expect_match(mt, "largest 92.4%", fixed = TRUE)
    rec <- tail(provenance(y, asList = TRUE), 1L)[[1L]]
    expect_equal(rec$learned$designExpectedGroupLoss, 0, tolerance = 1e-12)
    expect_equal(
        rec$learned$featureExpectedGroupLoss[["F01"]], 0.9235, tolerance = 1e-3
    )

    ## Median-clause trigger (design loss 0): 5/10 features with holes warns
    ## and names the median loss; 4/10 does not warn (correct/assessDrift).
    makeHoleObj <- function(nHoles) {
        m10 <- mat[seq_len(10L), , drop = FALSE]
        for (ii in seq_len(nHoles)) {
            m10[ii, setdiff(seq_len(nS), keepF1)] <- NA_real_
        }
        MastroExperiment(m10, colData = cd, verbose = FALSE)
    }
    x4 <- makeHoleObj(4L)
    x5 <- makeHoleObj(5L)
    expect_no_warning(
        correctDrift(
            x4, "linear", fitOn = "study", group = "group", verbose = FALSE
        )
    )
    w5 <- testthat::capture_warnings(
        correctDrift(
            x5, "linear", fitOn = "study", group = "group", verbose = FALSE
        )
    )
    expect_true(any(grepl("median per-feature expected group loss", w5,
                          fixed = TRUE)))
    expect_false(any(grepl("remove about 0%", w5, fixed = TRUE)))

    ## Matching candidate rule in assessDrift() with study-fit linear.
    wAd4 <- testthat::capture_warnings(
        assessDrift(
            x4, candidates = c("none", "linear"), group = "group",
            qcSamples = colnames(x4), nBoot = 5L, seed = 1L, verbose = FALSE
        )
    )
    expect_false(any(grepl("expected group loss", wAd4, fixed = TRUE)))
    wAd5 <- testthat::capture_warnings(
        assessDrift(
            x5, candidates = c("none", "linear"), group = "group",
            qcSamples = colnames(x5), nBoot = 5L, seed = 1L, verbose = FALSE
        )
    )
    expect_true(any(grepl("median per-feature expected group loss", wAd5,
                          fixed = TRUE)))
    expect_false(any(grepl("remove about 0%", wAd5, fixed = TRUE)))
})

test_that("symmetry band holds across symmetric nulls and aligns outputs", {
    dists <- list(
        normal = function(m) stats::rnorm(m, mean = 0, sd = 0.5),
        t3 = function(m) stats::rt(m, df = 3) * (0.5 / sqrt(3)),
        laplace = function(m) {
            u <- stats::runif(m) - 0.5
            -sign(u) * (0.5 / sqrt(2)) * log(1 - 2 * abs(u))
        },
        uniform = function(m) stats::runif(m, -0.5 * sqrt(3), 0.5 * sqrt(3))
    )
    p <- 63L
    nS <- 20L
    for (dn in names(dists)) {
        set.seed(100L + match(dn, names(dists)))
        base <- seq(8, 14, length.out = p)
        y <- outer(base, rep(1, nS)) + matrix(dists[[dn]](p * nS), nrow = p)
        dimnames(y) <- list(
            sprintf("F%03d", seq_len(p)), sprintf("S%02d", seq_len(nS))
        )
        cd <- data.frame(
            sampleType = rep("study", nS),
            group = rep(c("a", "b"), each = nS / 2L),
            batch = rep("B1", nS),
            injectionOrder = seq_len(nS),
            row.names = colnames(y),
            stringsAsFactors = FALSE
        )
        x <- MastroExperiment(2^y, colData = cd, verbose = FALSE)
        set.seed(777L)
        seedBefore <- .Random.seed
        n1 <- suppressWarnings(normalizeSamples(x, "pqn", verbose = FALSE))
        expect_identical(.Random.seed, seedBefore, info = dn)
        n2 <- suppressWarnings(normalizeSamples(x, "pqn", verbose = FALSE))
        rec1 <- tail(provenance(n1, asList = TRUE), 1L)[[1L]]
        rec2 <- tail(provenance(n2, asList = TRUE), 1L)[[1L]]
        expect_identical(
            rec1$diagnostics$symmetrySummary,
            rec2$diagnostics$symmetrySummary,
            info = dn
        )
        symDf <- rec1$diagnostics$symmetrySummary
        nOut <- sum(
            symDf$symmetryFactor < symDf$expectedLower |
                symDf$symmetryFactor > symDf$expectedUpper,
            na.rm = TRUE
        )
        expect_lte(nOut, 1L, label = dn)
    }

    set.seed(501L)
    nF <- 80L
    nSt <- 12L
    nQc <- 4L
    base <- 2^seq(9, 13, length.out = nF)
    mat <- vapply(seq_len(nSt + nQc), function(j) {
        base * 2^stats::rnorm(nF, 0, 0.15)
    }, numeric(nF))
    mat[1:35, c(2L, 9L)] <- mat[1:35, c(2L, 9L)] * 6
    dimnames(mat) <- list(
        sprintf("F%02d", seq_len(nF)),
        c(sprintf("S%02d", seq_len(nSt)), sprintf("QC%02d", seq_len(nQc)))
    )
    cd <- data.frame(
        sampleType = c(rep("study", nSt), rep("pooledQC", nQc)),
        group = c(rep(c("a", "b"), each = nSt / 2L), rep("QC", nQc)),
        batch = rep("B1", nSt + nQc),
        injectionOrder = seq_len(nSt + nQc),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    xAsym <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    wAsym <- testthat::capture_warnings(
        normalizeSamples(xAsym, "pqn", verbose = FALSE)
    )
    wSym <- wAsym[grepl("symmetry factor", wAsym, fixed = TRUE)]
    expect_length(wSym, 1L)
    expect_match(wSym[1L], "\"S02\", \"S09\"", fixed = TRUE)

    aAsym <- suppressWarnings(assessNormalization(
        xAsym, candidates = c("none", "pqn", "median"),
        verbose = FALSE, seed = 1L
    ))
    resA <- results(aAsym, "assessNormalization")
    pd <- plotData(plotSymmetry(aAsym))
    flaggedPlot <- pd$sampleId[pd$flagged == "Outside expected band"]
    flaggedAssess <- resA$plotData$symmetryData$sampleId[
        resA$plotData$symmetryData$outside
    ]
    expect_identical(flaggedPlot, c("S02", "S09"))
    expect_identical(flaggedAssess, c("S02", "S09"))
    expect_identical(resA$diagnostics$symmetry$nOutside, 2L)

    ## Uniform miscalibration guard (fixed seed 7302, 200 samples: false-alarm
    ## rate <= 10% under the distribution-free band, versus ~25%+ under a
    ## normal approximation).
    set.seed(7302L)
    pU <- 63L
    nSU <- 200L
    yU <- outer(seq(8, 14, length.out = pU), rep(1, nSU)) +
        matrix(stats::runif(pU * nSU, -0.5 * sqrt(3), 0.5 * sqrt(3)), nrow = pU)
    dimnames(yU) <- list(
        sprintf("F%03d", seq_len(pU)), sprintf("S%03d", seq_len(nSU))
    )
    cdU <- data.frame(
        sampleType = rep("study", nSU), batch = rep("B1", nSU),
        row.names = colnames(yU), stringsAsFactors = FALSE
    )
    xU <- MastroExperiment(2^yU, colData = cdU, verbose = FALSE)
    nU <- suppressWarnings(normalizeSamples(xU, "pqn", verbose = FALSE))
    symU <- tail(provenance(nU, asList = TRUE), 1L)[[1L]]$diagnostics$
        symmetrySummary
    nOutU <- sum(
        symU$symmetryFactor < symU$expectedLower |
            symU$symmetryFactor > symU$expectedUpper,
        na.rm = TRUE
    )
    expect_lte(nOutU / nSU, 0.10)

    ## Two-ion-mode alignment (unperturbed & perturbed exampleData) across
    ## pqn, mdfc, median, quantile, plus RNGkind() invariance.
    ex2m <- exampleData(includeIS = FALSE)
    studyIds <- colnames(ex2m)[
        as.character(SummarizedExperiment::colData(ex2m)$sampleType) == "study"
    ]
    a2m <- suppressWarnings(assessNormalization(
        ex2m, candidates = c("none", "pqn", "median"),
        nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    res2m <- results(a2m, "assessNormalization")
    pd2m <- plotData(plotSymmetry(a2m))
    flagPlot2m <- pd2m$sampleId[pd2m$flagged == "Outside expected band"]
    flagAss2m <- res2m$diagnostics$symmetry$flaggedSamples
    expect_identical(flagPlot2m, flagAss2m)
    for (m in c("pqn", "mdfc", "median", "quantile")) {
        wm <- testthat::capture_warnings(
            normalizeSamples(ex2m, m, verbose = FALSE)
        )
        wmSym <- wm[grepl("symmetry factor", wm, fixed = TRUE)]
        warnedIds <- intersect(
            gsub("\"", "", unlist(regmatches(
                wmSym, gregexpr("\"[^\"]+\"", wmSym)
            ))),
            studyIds
        )
        expect_setequal(warnedIds, flagPlot2m)
    }

    oldKind <- RNGkind()
    on.exit(do.call(RNGkind, as.list(oldKind)), add = TRUE)
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    rMt <- suppressWarnings(normalizeSamples(ex2m, "pqn", verbose = FALSE))
    RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
    rLc <- suppressWarnings(normalizeSamples(ex2m, "pqn", verbose = FALSE))
    expect_identical(RNGkind()[1L], "L'Ecuyer-CMRG")
    dMt <- tail(provenance(rMt, asList = TRUE), 1L)[[1L]]$diagnostics
    dLc <- tail(provenance(rLc, asList = TRUE), 1L)[[1L]]$diagnostics
    expect_identical(dMt$diagnosticsByMode, dLc$diagnosticsByMode)
})
