## Tests for blank/dilution isolation in normalization, sparse-blank
## tolerance, IS normalizer diagnostics, and full-matrix hybrid imputation.

makeBlankContaminantCohort <- function() {
    set.seed(4101L)
    nBio <- 50L
    nCont <- 10L
    nStudy <- 16L
    nQC <- 4L
    nBlank <- 3L
    nSamp <- nStudy + nQC + nBlank
    trueDil <- c(rep(1.0, 8L), rep(2.0, 8L), rep(1.0, nQC), rep(1.0, nBlank))
    bioBase <- stats::rlnorm(nBio, 10, 0.5)
    bioMat <- outer(bioBase, trueDil) *
        matrix(stats::rlnorm(nBio * nSamp, 0, 0.03), nrow = nBio)
    bioMat[, (nStudy + nQC + 1L):nSamp] <- NA_real_
    contMat <- matrix(
        stats::rlnorm(nCont * nSamp, 9, 0.02), nrow = nCont, ncol = nSamp
    )
    mat <- rbind(bioMat, contMat)
    rownames(mat) <- sprintf("F%03d", seq_len(nrow(mat)))
    colnames(mat) <- c(
        sprintf("S%02d", seq_len(nStudy)),
        sprintf("QC%02d", seq_len(nQC)),
        sprintf("BLK%02d", seq_len(nBlank))
    )
    cd <- data.frame(
        sampleType = c(
            rep("study", nStudy), rep("pooledQC", nQC),
            rep("solventBlank", nBlank)
        ),
        group = c(
            rep(c("control", "treated"), each = 8L),
            rep(NA_character_, nQC + nBlank)
        ),
        batch = rep("B1", nSamp),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    MastroExperiment(assays = list(raw = mat), colData = cd, verbose = FALSE)
}

test_that("totalSum, median, and mstus ignore blanks in detection", {
    x <- makeBlankContaminantCohort()
    for (meth in c("totalSum", "median", "mstus")) {
        y <- suppressWarnings(
            normalizeSamples(x, method = meth, verbose = FALSE)
        )
        prov <- provenance(y)
        fac <- prov$learned[[nrow(prov)]]
        normMat <- SummarizedExperiment::assay(y, "normalized")
        rawMat <- SummarizedExperiment::assay(x, "raw")
        estRatio <- stats::median(
            (rawMat[1:50, 9:16] / normMat[1:50, 9:16]) /
                (rawMat[1:50, 1:8] / normMat[1:50, 1:8]),
            na.rm = TRUE
        )
        expect_equal(estRatio, 2.0, tolerance = 0.05, info = meth)
        expect_gte(length(fac), 1L)
    }
})

test_that("dilutionQC injections do not shift default normalization fits", {
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    dilCols <- colnames(ex)[cd$sampleType == "dilutionQC"]
    studyCols <- colnames(ex)[cd$sampleType == "study"]
    expect_gt(length(dilCols), 0L)

    exPert <- ex
    rawPert <- SummarizedExperiment::assay(exPert, "raw")
    rawPert[, dilCols] <- rawPert[, dilCols] * 50
    SummarizedExperiment::assay(exPert, "raw") <- rawPert

    for (meth in c("pqn", "median", "quantile")) {
        y1 <- suppressWarnings(
            normalizeSamples(ex, method = meth, verbose = FALSE)
        )
        y2 <- suppressWarnings(
            normalizeSamples(exPert, method = meth, verbose = FALSE)
        )
        expect_equal(
            SummarizedExperiment::assay(y1, "normalized")[, studyCols],
            SummarizedExperiment::assay(y2, "normalized")[, studyCols],
            tolerance = 1e-12, info = meth
        )
    }

    ## assessNormalization() pre-normalization symmetry and featureSubset =
    ## "complete" are likewise invariant to dilutionQC perturbation.
    an1 <- suppressWarnings(assessNormalization(
        ex, candidates = c("none", "pqn"), nBoot = 10L, seed = 1L,
        verbose = FALSE
    ))
    an2 <- suppressWarnings(assessNormalization(
        exPert, candidates = c("none", "pqn"), nBoot = 10L, seed = 1L,
        verbose = FALSE
    ))
    sf1 <- results(an1, "assessNormalization")$plotData$symmetryData
    sf2 <- results(an2, "assessNormalization")$plotData$symmetryData
    expect_equal(sf1$symmetryFactor, sf2$symmetryFactor, tolerance = 1e-12)

    exDilNa <- ex
    rNa <- SummarizedExperiment::assay(exDilNa, "raw")
    rNa[1L, dilCols] <- NA_real_
    SummarizedExperiment::assay(exDilNa, "raw") <- rNa
    expect_identical(
        MastroLab:::.resolveNormFeatureMask(ex, "raw", "complete"),
        MastroLab:::.resolveNormFeatureMask(exDilNa, "raw", "complete")
    )
})

test_that("sparse empty solvent blanks do not abort normalizers or VSN", {
    skipIfFastTests()
    set.seed(4102L)
    nF <- 50L
    nS <- 12L
    mat <- matrix(
        stats::rlnorm(nF * nS, 10, 0.4), nrow = nF, ncol = nS,
        dimnames = list(
            sprintf("F%02d", seq_len(nF)),
            c(sprintf("S%02d", seq_len(10L)), "BLK01", "BLK02")
        )
    )
    ## BLK01 completely empty; BLK02 has 1 detected feature.
    mat[, "BLK01"] <- NA_real_
    mat[-1L, "BLK02"] <- NA_real_
    cd <- data.frame(
        sampleType = c(rep("study", 10L), "solventBlank", "processBlank"),
        group = c(
            rep(c("ctrl", "trt"), each = 5L), NA_character_, NA_character_
        ),
        batch = rep("B1", nS),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        assays = list(raw = mat), colData = cd, verbose = FALSE
    )

    for (meth in c("pqn", "mdfc", "median", "totalSum", "mstus", "quantile")) {
        ws <- testthat::capture_warnings(
            y <- normalizeSamples(x, method = meth, verbose = FALSE)
        )
        expect_true(any(grepl("sparse blank", ws, fixed = TRUE)), info = meth)
        out <- SummarizedExperiment::assay(y, "normalized")
        expect_true(all(is.finite(out[, 1:10])), info = meth)
        expect_true(all(is.na(out[, "BLK01"])), info = meth)
    }

    ## Quantile also warns when the only blank column is completely empty.
    xEmptyOnly <- x[, colnames(x) != "BLK02"]
    expect_warning(
        normalizeSamples(xEmptyOnly, method = "quantile", verbose = FALSE),
        regexp = "sparse blank",
        class = "mastro_warning_requirement"
    )

    if (requireNamespace("vsn", quietly = TRUE)) {
        expect_warning(
            yv <- transformValues(x, method = "vsn", verbose = FALSE),
            regexp = "sparse blank",
            class = "mastro_warning_requirement"
        )
        outV <- SummarizedExperiment::assay(yv, "transformed")
        expect_true(all(is.finite(outV[, 1:10])))
        expect_true(all(is.na(outV[, c("BLK01", "BLK02")])))
    }
})

test_that("NOMIS, CCMN, and lipidClassIS warn on unusable IS entries", {
    skipIfFastTests()
    set.seed(4103L)
    mat <- matrix(
        stats::rlnorm(30L * 10L, 10, 0.3), nrow = 30L, ncol = 10L,
        dimnames = list(sprintf("F%02d", 1:30), sprintf("S%02d", 1:10))
    )
    isMat <- matrix(
        stats::rlnorm(3L * 10L, 10, 0.15), nrow = 3L, ncol = 10L,
        dimnames = list(sprintf("IS%d", 1:3), colnames(mat))
    )
    isMat[1L, 2L] <- NA_real_
    grp <- rep(c("A", "B"), each = 5L)

    expect_warning(
        rNom <- MastroLab:::.normNOMIS(mat, isValues = isMat),
        regexp = "missing or non-positive internal-standard",
        class = "mastro_warning_assumption"
    )
    expect_identical(rNom$learned$nImputedISCells, 1L)

    expect_warning(
        rCcm <- MastroLab:::.normCCMN(mat, isValues = isMat, groupVec = grp),
        regexp = "missing or non-positive internal-standard",
        class = "mastro_warning_assumption"
    )
    expect_identical(rCcm$learned$nImputedISCells, 1L)

    ## lipidClassIS sets sample with missing class IS to NA instead of fac = 1
    ## and emits one unified warning through normalizeSamples().
    lipCls <- rep(c("PC", "PE", "TG"), each = 10L)
    isCls <- c("PC", "PE", "TG")
    exLip <- MastroExperiment(
        assays = list(raw = mat),
        rowData = data.frame(
            ionMode = rep("positive", nrow(mat)),
            lipidClass = lipCls,
            row.names = rownames(mat),
            stringsAsFactors = FALSE
        ),
        colData = data.frame(
            sampleType = rep("study", ncol(mat)),
            group = grp,
            row.names = colnames(mat),
            stringsAsFactors = FALSE
        ),
        internalStandards = SummarizedExperiment::SummarizedExperiment(
            assays = list(raw = isMat),
            rowData = data.frame(
                ionMode = rep("positive", nrow(isMat)),
                lipidClass = isCls,
                row.names = rownames(isMat),
                stringsAsFactors = FALSE
            )
        ),
        verbose = FALSE
    )
    expect_warning(
        outLip <- normalizeSamples(
            exLip, method = "lipidClassIS", verbose = FALSE
        ),
        regexp = "set to missing \\(NA\\)",
        class = "mastro_warning_requirement"
    )
    normLip <- SummarizedExperiment::assay(outLip, "normalized")
    expect_true(all(is.na(normLip[lipCls == "PC", "S02"])))
    expect_true(all(is.finite(normLip[lipCls != "PC", "S02"])))
    provLip <- provenance(outLip, asList = TRUE)
    expect_identical(provLip[[length(provLip)]]$learned$missingISSamples, "S02")
})

test_that("hybrid imputation uses full matrix for MNAR and refuses recursion", {
    set.seed(4104L)
    nF <- 60L
    nS <- 12L
    means <- seq(6, 16, length.out = nF)
    mat <- sweep(matrix(stats::rnorm(nF * nS, 0, 0.3), nF, nS), 1L, means, "+")
    rownames(mat) <- sprintf("F%02d", seq_len(nF))
    colnames(mat) <- sprintf("S%02d", seq_len(nS))
    mat[1:6, 1:4] <- NA_real_
    mat[40:45, 5:8] <- NA_real_

    expect_error(
        MastroLab:::.impHybrid(mat, mar = "hybrid", mnar = "halfMin"),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.impHybrid(mat, mar = "median", mnar = "hybrid"),
        class = "mastro_error_input"
    )

    ## minDet on MNAR rows must match running minDet on the full matrix.
    fullMinDet <- MastroLab:::.impMinDet(mat)$values
    hyb <- MastroLab:::.impHybrid(mat, mar = "median", mnar = "minDet")
    isMnar <- seq_len(nF) <= 18L
    expect_equal(hyb$values[isMnar, ], fullMinDet[isMnar, ], tolerance = 1e-12)

    if (requireNamespace("imputeLCMD", quietly = TRUE)) {
        set.seed(77L)
        fullQ <- MastroLab:::.impQRILC(mat)$values
        set.seed(77L)
        hybQ <- MastroLab:::.impHybrid(mat, mar = "median", mnar = "qrilc")
        expect_equal(hybQ$values[isMnar, ], fullQ[isMnar, ], tolerance = 1e-12)
    }
})

test_that("halfMin on offset log allows complete zeros and blocks NA zeros", {
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    study <- which(ex$sampleType == "study")
    posRows <- which(SummarizedExperiment::rowData(ex)$ionMode == "positive")
    ## Complete feature with a literal 0 does not need imputation: succeeds.
    raw[posRows[1L], study[1L]] <- 0
    SummarizedExperiment::assay(ex, "raw") <- raw
    exLog <- suppressWarnings(transformValues(ex, "log", verbose = FALSE))
    expect_no_error(
        suppressWarnings(imputeMissing(exLog, "halfMin", verbose = FALSE))
    )

    ## Feature with both a literal 0 and an NA still refuses physical half-min.
    raw[posRows[1L], study[2L]] <- NA_real_
    SummarizedExperiment::assay(ex, "raw") <- raw
    exLog2 <- suppressWarnings(transformValues(ex, "log", verbose = FALSE))
    expect_error(
        suppressWarnings(imputeMissing(exLog2, "halfMin", verbose = FALSE)),
        class = "mastro_error_assumption"
    )

    ## hybrid(mar = "median", mnar = "halfMin") succeeds when the 0+NA feature
    ## is assigned to MAR while MNAR rows remain strictly positive.
    actPos <- which(MastroLab:::.activeFeatures(exLog2))
    randna <- rep(FALSE, length(actPos))
    randna[match(posRows[1L], actPos)] <- TRUE
    expect_no_error(suppressWarnings(
        imputeMissing(exLog2, "hybrid", randna = randna, verbose = FALSE)
    ))

    ## Complete matrix still validates hybrid sub-method compatibility.
    compMat <- matrix(1:12, nrow = 4L, ncol = 3L)
    expect_error(
        MastroLab:::.impHybrid(compMat, mar = "zero", mnar = "min"),
        regexp = "cannot run on log data"
    )

    ## .reportLogOffset() leaves warning log empty; .raiseISNotes() does not
    ## duplicate IS notes into provenance via .appendPostStepWarnings().
    expect_length(MastroLab:::.warningLog$messages, 0L)
})
