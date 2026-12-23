test_that("PQN matches hand-computed dilution factors and preserves order", {
    skipIfFastTests()
    ## Sample 2 is sample 1 scaled 2x; sample 3 differs slightly in row 3.
    ## Median reference = (10, 20, 33); quotients give medians (1, 2, 1).
    mat <- cbind(
        s1 = c(10, 20, 30, 40, 50),
        s2 = c(20, 40, 60, 80, 100),
        s3 = c(10, 20, 33, 40, 50)
    )
    rownames(mat) <- paste0("F", seq_len(5L))
    res <- MastroLab:::.normPQN(mat)
    expect_equal(unname(res$factors), c(1, 2, 1), tolerance = 1e-6)

    ## Feature order invariance (property test).
    exMat <- SummarizedExperiment::assay(exampleData(), "raw")
    perm <- withr::with_seed(11L, sample.int(nrow(exMat)))
    expect_equal(
        MastroLab:::.normPQN(exMat)$factors,
        MastroLab:::.normPQN(exMat[perm, ])$factors
    )

    ## Exact equivalence between linear PQN -> log2 and log2 -> PQN logForm
    ## (odd dimensions 61 x 5 so median order statistics are single elements).
    cleanMat <- matrix(
        abs(withr::with_seed(3L, stats::rnorm(61L * 5L, mean = 500, sd = 80))),
        nrow = 61L, ncol = 5L,
        dimnames = list(paste0("M", seq_len(61L)), paste0("S", seq_len(5L)))
    )
    linThenLog <- log2(MastroLab:::.normPQN(cleanMat)$values)
    logThenPqn <- MastroLab:::.normPQNLog(log2(cleanMat))$values
    expect_equal(linThenLog, logThenPqn, tolerance = 1e-10)
})

test_that("normalizeSamples synchronizes IS by mode and isolates exclusions", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, exclude = rownames(ex)[1L], verbose = FALSE)
    ex <- filterSamples(ex, exclude = "BLK01", verbose = FALSE)

    normed <- normalizeSamples(
        ex, method = "pqn", reference = "pooledQC", verbose = FALSE
    )
    expect_true("normalized" %in% SummarizedExperiment::assayNames(normed))
    normMat <- SummarizedExperiment::assay(normed, "normalized")
    expect_true(is.na(normMat[1L, 3L]))
    expect_true(all(
        is.na(SummarizedExperiment::assay(normed, "normalized")[, "BLK01"])
    ))

    ## Internal standards receive the per-ion-mode dilution factors.
    isExp <- SingleCellExperiment::altExp(normed, "internal_standards")
    expect_true("normalized" %in% SummarizedExperiment::assayNames(isExp))
    prov <- provenance(normed)
    byMode <- prov$diagnostics[[nrow(prov)]]$factorsByMode
    actSamps <- colnames(normed)[MastroLab:::.activeSamples(normed)]
    posIS <- SummarizedExperiment::rowData(isExp)$ionMode == "positive"
    rawPosIS <- SummarizedExperiment::assay(isExp, "raw")[
        posIS, actSamps, drop = FALSE
    ]
    expectedPos <- sweep(rawPosIS, 2L, byMode$positive, "/")
    expect_equal(
        SummarizedExperiment::assay(isExp, "normalized")[
            posIS, actSamps, drop = FALSE
        ],
        expectedPos
    )

    ## Separate positive-only normalization matches multi-mode positive slice.
    exFull <- exampleData()
    posRows <- SummarizedExperiment::rowData(exFull)$ionMode == "positive"
    both <- normalizeSamples(exFull, method = "pqn", verbose = FALSE)
    posOnly <- normalizeSamples(
        exFull[posRows, ], method = "pqn", verbose = FALSE
    )
    expect_equal(
        SummarizedExperiment::assay(both, "normalized")[posRows, ],
        SummarizedExperiment::assay(posOnly, "normalized")
    )
})

test_that("factor, IS, compositional, and label-aware normalizers work", {
    skipIfFastTests()
    ex <- exampleData()
    ex <- qcMetrics(ex, verbose = FALSE)

    ## Feature subsets: qcStable, complete, and custom IDs.
    nQcSub <- normalizeSamples(
        ex, method = "mdfc", featureSubset = "qcStable", verbose = FALSE
    )
    nCompSub <- normalizeSamples(
        ex, method = "mdfc", featureSubset = "complete", verbose = FALSE
    )
    nCustom <- normalizeSamples(
        ex, method = "median",
        featureSubset = rownames(ex)[seq_len(60L)], verbose = FALSE
    )
    expect_s4_class(nQcSub, "MastroExperiment")
    expect_s4_class(nCompSub, "MastroExperiment")
    expect_s4_class(nCustom, "MastroExperiment")

    ## Total sum & MSTUS run on linear data and refuse log data.
    nSum <- normalizeSamples(ex, method = "totalSum", verbose = FALSE)
    nMstus <- normalizeSamples(
        ex, method = "mstus", minDetection = 0.80, verbose = FALSE
    )
    expect_s4_class(nSum, "MastroExperiment")
    expect_s4_class(nMstus, "MastroExperiment")

    exLog <- transformValues(ex, method = "log", verbose = FALSE)
    expect_error(
        normalizeSamples(exLog, method = "totalSum", verbose = FALSE),
        class = "mastro_error_order"
    )
    ## Log-scale forms work on log layers.
    expect_s4_class(
        normalizeSamples(exLog, method = "pqn", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(exLog, method = "mdfc", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(exLog, method = "median", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(exLog, method = "none", verbose = FALSE),
        "MastroExperiment"
    )

    ## Measured factor (osmolality, alreadyApplied, and creatinine warning).
    exStudy <- filterSamples(
        ex,
        exclude = colnames(ex)[
            SummarizedExperiment::colData(ex)$sampleType == "processBlank"
        ],
        verbose = FALSE
    )
    nOsm <- normalizeSamples(
        exStudy, method = "measuredFactor",
        factorColumn = "osmolality", verbose = FALSE
    )
    expect_s4_class(nOsm, "MastroExperiment")
    nPre <- normalizeSamples(
        exStudy, method = "measuredFactor",
        alreadyApplied = TRUE, verbose = FALSE
    )
    expect_s4_class(nPre, "MastroExperiment")

    SummarizedExperiment::colData(exStudy)$creatinine <- 100
    expect_warning(
        normalizeSamples(
            exStudy, method = "measuredFactor",
            factorColumn = "creatinine", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )

    ## Internal-standard family: IS, bmis, nomis, lipidClassIS, ccmn.
    nIS <- normalizeSamples(ex, method = "internalStandard", verbose = FALSE)
    nBMIS <- normalizeSamples(ex, method = "bmis", verbose = FALSE)
    nNOMIS <- normalizeSamples(ex, method = "nomis", verbose = FALSE)
    nLip <- normalizeSamples(ex, method = "lipidClassIS", verbose = FALSE)
    nCCMN <- normalizeSamples(
        ex, method = "ccmn", group = "group", verbose = FALSE
    )
    expect_s4_class(nIS, "MastroExperiment")
    expect_s4_class(nBMIS, "MastroExperiment")
    expect_s4_class(nNOMIS, "MastroExperiment")
    expect_s4_class(nLip, "MastroExperiment")
    expect_true(layers(nCCMN)$usesLabels[layers(nCCMN)$name == "normalized"])

    ## Quantile and classQuantile; group-level reference flags usesLabels.
    nQuant <- suppressWarnings(
        normalizeSamples(ex, method = "quantile", verbose = FALSE)
    )
    nClsQuant <- normalizeSamples(
        ex, method = "classQuantile", group = "group", verbose = FALSE
    )
    expect_s4_class(nQuant, "MastroExperiment")
    expect_true(
        layers(nClsQuant)$usesLabels[layers(nClsQuant)$name == "normalized"]
    )
    expect_warning(
        nGrpRef <- normalizeSamples(
            ex, method = "pqn", reference = "control",
            group = "group", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    expect_true(
        layers(nGrpRef)$usesLabels[layers(nGrpRef)$name == "normalized"]
    )

    ## Symmetry-factor warning triggers on strongly unidirectional regulation.
    unbal <- matrix(100, nrow = 60L, ncol = 4L)
    rownames(unbal) <- paste0("U", seq_len(60L))
    colnames(unbal) <- paste0("S", seq_len(4L))
    unbal[seq_len(21L), 4L] <- 100 * 2^seq(1.5, 4.0, length.out = 21L)
    expect_warning(
        MastroLab:::.normPQN(unbal),
        class = "mastro_warning_assumption"
    )
})

test_that("log-scale normalizers and optional backends satisfy contracts", {
    skipIfFastTests()
    ex <- filterSamples(
        exampleData(),
        exclude = c("BLK01", "BLK02"),
        verbose = FALSE
    )
    exLog <- transformValues(ex, method = "log", verbose = FALSE)

    ## Log-scale forms for measuredFactor, IS, BMIS, NOMIS, lipidClassIS, CCMN.
    expect_s4_class(
        normalizeSamples(
            exLog, method = "measuredFactor",
            factorColumn = "osmolality", verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(
            exLog, method = "measuredFactor",
            alreadyApplied = TRUE, verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(
            exLog, method = "measuredFactor",
            factorFeature = rownames(ex)[1L], verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(
            exLog, method = "internalStandard", verbose = FALSE
        ),
        "MastroExperiment"
    )
    sMap <- stats::setNames(
        rep(c("IS01", "IS06"), length.out = nrow(ex)), rownames(ex)
    )
    expect_s4_class(
        normalizeSamples(
            ex, method = "internalStandard",
            standardMap = sMap, verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(
            exLog, method = "internalStandard",
            standardMap = sMap, verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(exLog, method = "bmis", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(exLog, method = "nomis", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(exLog, method = "lipidClassIS", verbose = FALSE),
        "MastroExperiment"
    )
    expect_s4_class(
        suppressWarnings(
            normalizeSamples(exLog, method = "quantile", verbose = FALSE)
        ),
        "MastroExperiment"
    )
    expect_s4_class(
        normalizeSamples(
            exLog, method = "ccmn", group = "group", verbose = FALSE
        ),
        "MastroExperiment"
    )

    ## Sample-ID reference and invalid/excluded reference/featureSubset checks.
    expect_s4_class(
        normalizeSamples(
            ex, method = "pqn", reference = "QC01", verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_error(
        normalizeSamples(
            ex, method = "pqn", reference = "BLK01", verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        normalizeSamples(
            ex, method = "pqn", reference = "nonexistent", verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        normalizeSamples(
            ex, method = "pqn", featureSubset = "NOPE", verbose = FALSE
        ),
        class = "mastro_error_input"
    )

    ## Optional backends: `qsmooth` and `ProteoMM` (EigenMS).
    tiny <- simulateMetabolomics(
        nFeatures = 44L, nSamplesPerGroup = 5L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 51L
    )
    tinyLog <- transformValues(tiny, method = "log", verbose = FALSE)

    if (requireNamespace("qsmooth", quietly = TRUE)) {
        resQs <- suppressMessages(normalizeSamples(
            tiny, method = "classQuantile",
            group = "group", useQsmooth = TRUE, verbose = FALSE
        ))
        expect_s4_class(resQs, "MastroExperiment")
    }
    if (requireNamespace("ProteoMM", quietly = TRUE)) {
        resEig <- suppressMessages(suppressWarnings(normalizeSamples(
            tinyLog, method = "eigenMS", group = "group", verbose = FALSE
        )))
        expect_s4_class(resEig, "MastroExperiment")
    }
})

## ---- Measured-factor normalization guards ----

## 5 features x 5 samples (odd counts, so every median is one value).
## Sample j is the base profile times dil[j].
toyDilution <- function() {
    base <- c(100, 250, 400, 800, 1600)
    dil <- c(1, 2, 0.5, 1.3, 0.8)
    mat <- outer(base, dil)
    dimnames(mat) <- list(paste0("F", seq_len(5L)), paste0("S", seq_len(5L)))
    mat
}

test_that("measuredFactor log form equals the linear form in any log base", {
    skipIfFastTests()
    mat <- toyDilution()
    ## Hand calculation: median(fv) = 280, so the factors are
    ## 280/280, 560/280, 140/280, 364/280, 224/280 = 1, 2, 0.5, 1.3, 0.8.
    fv <- c(280, 560, 140, 364, 224)
    lin <- MastroLab:::.normMeasuredFactor(mat, factorValues = fv)
    expect_equal(unname(lin$factors), c(1, 2, 0.5, 1.3, 0.8))
    expect_equal(lin$values[, 2L], mat[, 1L], ignore_attr = TRUE)
    for (b in c(2, 10, exp(1))) {
        logRes <- MastroLab:::.normMeasuredFactorLog(
            log(mat, base = b), factorValues = fv, logBase = b
        )
        expect_equal(logRes$values, log(lin$values, base = b))
        expect_equal(unname(logRes$factors), log(c(1, 2, 0.5, 1.3, 0.8), b))
        ## A factor feature read from the log layer is already in log units.
        featLin <- MastroLab:::.normMeasuredFactor(
            mat, factorFeature = "F3", factorValues = mat["F3", ]
        )
        featLog <- MastroLab:::.normMeasuredFactorLog(
            log(mat, base = b), factorFeature = "F3",
            factorValues = log(mat["F3", ], base = b), logBase = b
        )
        expect_equal(featLog$values, log(featLin$values, base = b))
    }
    expect_error(
        MastroLab:::.normMeasuredFactorLog(
            log2(mat), factorValues = rep(NA_real_, 5L)
        ),
        class = "mastro_error_assumption"
    )
})

test_that("samples without a usable measured factor are named, not silent", {
    skipIfFastTests()
    mat <- toyDilution()
    fv <- c(280, NA, 140, 0, 224)
    expect_warning(
        res <- MastroLab:::.normMeasuredFactor(mat, factorValues = fv),
        class = "mastro_warning_requirement"
    )
    expect_identical(res$learned$samplesWithoutFactor, c("S2", "S4"))
    expect_true(all(is.na(res$values[, c("S2", "S4")])))
    ## The others are divided by fv / median(280, 140, 224) = fv / 224.
    expect_equal(res$values[, "S1"], mat[, "S1"] / (280 / 224))
    expect_warning(
        resLog <- MastroLab:::.normMeasuredFactorLog(
            log2(mat), factorValues = fv
        ),
        class = "mastro_warning_requirement"
    )
    expect_identical(resLog$learned$samplesWithoutFactor, c("S2", "S4"))
    expect_true(all(is.na(resLog$values[, c("S2", "S4")])))
    expect_error(
        MastroLab:::.normMeasuredFactor(
            mat, factorValues = c(NA, 0, -1, NA, 0)
        ),
        class = "mastro_error_assumption"
    )

    ## Through the verb: the blanks of exampleData() have no osmolality.
    ex <- exampleData()
    expect_warning(
        nOsm <- normalizeSamples(
            ex, method = "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        ),
        regexp = "BLK01", class = "mastro_warning_requirement"
    )
    prov <- provenance(nOsm)
    last <- nrow(prov)
    expect_identical(
        prov$learned[[last]]$samplesWithoutFactor, c("BLK01", "BLK02")
    )
    expect_match(prov$warnings[[last]], "BLK01", all = FALSE)
})

test_that("measuredFactor says which column it chose and records it", {
    skipIfFastTests()
    ex <- filterSamples(
        exampleData(), exclude = c("BLK01", "BLK02"), verbose = FALSE
    )
    expect_message(
        res <- normalizeSamples(ex, method = "measuredFactor"),
        "osmolality"
    )
    prov <- provenance(res)
    last <- nrow(prov)
    ## The column the verb chose is recorded in what the step learned, not
    ## as a setting: it was not typed, so the rebuilt pipeline must not
    ## carry it.
    expect_null(prov$parameters[[last]]$factorColumn)
    expect_identical(prov$learned[[last]]$factorSource, "osmolality")
    osm <- SummarizedExperiment::colData(ex)$osmolality
    studyOsm <- osm[
        SummarizedExperiment::colData(ex)$sampleType == "study"
    ]
    expect_equal(
        prov$learned[[last]]$referenceFactor, stats::median(studyOsm)
    )
})

## ---- Missing values in sample factors ----

test_that("median and MSTUS measure detection over every sample", {
    ## Eight identical samples, so every true factor is 1. S4 misses its 30
    ## lowest features of 100. Those features are observed in 7 of 8 samples
    ## (0.875), below both thresholds, so they must not enter any sample's
    ## median or sum, even when the reference is the four complete QCs.
    base <- 2^seq(1, 10, length.out = 100L)
    mat <- matrix(
        base, nrow = 100L, ncol = 8L,
        dimnames = list(
            paste0("F", seq_len(100L)),
            c(paste0("Q", seq_len(4L)), paste0("S", seq_len(4L)))
        )
    )
    mat[seq_len(30L), "S4"] <- NA
    one <- stats::setNames(rep(1, 8L), colnames(mat))
    expect_equal(MastroLab:::.normMedian(mat, fitOn = 1:4)$factors, one)
    expect_equal(MastroLab:::.normMSTUS(mat, fitOn = 1:4)$factors, one)
    zero <- stats::setNames(rep(0, 8L), colnames(mat))
    expect_equal(
        MastroLab:::.normMedianLog(log2(mat), fitOn = 1:4)$factors, zero
    )
    expect_identical(
        MastroLab:::.normMSTUS(mat, fitOn = 1:4)$learned$nUsefulFeatures, 70L
    )
})

test_that("totalSum sums only features observed in every sample", {
    skipIfFastTests()
    ## s2 is s1 doubled; s3 is s1 with its 15 lowest features missing.
    ## Over the 35 complete features the sums are S, 2S and S, the median
    ## sum is S, so the factors are 1, 2 and 1.
    base <- 2^seq(1, 10, length.out = 50L)
    mat <- cbind(s1 = base, s2 = 2 * base, s3 = base)
    rownames(mat) <- paste0("F", seq_len(50L))
    mat[seq_len(15L), "s3"] <- NA
    res <- MastroLab:::.normTotalSum(mat)
    expect_equal(res$factors, c(s1 = 1, s2 = 2, s3 = 1))
    expect_identical(res$learned$nFeaturesUsed, 35L)
    expect_identical(res$learned$nFeaturesIncomplete, 15L)
    expect_equal(res$values[, "s2"], mat[, "s1"])

    ## No complete feature: nothing comparable to sum.
    sparse <- mat
    sparse[16:50, "s1"] <- NA
    expect_error(
        MastroLab:::.normTotalSum(sparse),
        regexp = "No feature is observed in every sample",
        class = "mastro_error_requirement"
    )

    ## Through the verb the count lands in the provenance, per ion mode,
    ## excluding blank and dilutionQC injections from the completeness mask.
    ex <- exampleData()
    nSum <- normalizeSamples(ex, method = "totalSum", verbose = FALSE)
    learned <- provenance(nSum)$learned[[nrow(provenance(nSum))]]
    raw <- SummarizedExperiment::assay(ex, "raw")
    pos <- SummarizedExperiment::rowData(ex)$ionMode == "positive"
    nonBlank <- !(SummarizedExperiment::colData(ex)$sampleType %in% c(
        "processBlank", "solventBlank", "dilutionQC"
    ))
    expect_identical(
        learned$positive$nFeaturesUsed,
        sum(rowSums(is.na(raw[pos, nonBlank, drop = FALSE])) == 0L)
    )
})

## ---- Every worker learns strictly from `fitOn` ----

test_that("factor-based normalizers learn from fitOn and apply to all", {
    skipIfFastTests()
    d <- fitOnToyData()
    mat <- d$values
    sub <- c(1L, 3L, 5L, 7L, 9L)
    ref <- apply(mat[, sub], 1L, stats::median)

    ## PQN: factor = median quotient against the subset's median spectrum.
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn)
            do.call(MastroLab:::.normPQN, Filter(Negate(is.null), args))
        },
        ncol(mat), sub,
        byHand = sweep(mat, 2L, apply(mat / ref, 2L, stats::median), "/")
    )
    ## MDFC: factor = 2^(mode of the log2 quotients, bandwidth 0.30).
    modes <- apply(log2(mat / ref), 2L, function(z) {
        dens <- stats::density(z, bw = 0.30, n = 512L)
        dens$x[which.max(dens$y)]
    })
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn)
            do.call(MastroLab:::.normMDFC, Filter(Negate(is.null), args))
        },
        ncol(mat), sub, byHand = sweep(mat, 2L, 2^modes, "/")
    )
    ## Median: factor = sample median / median of the subset's medians.
    med <- apply(mat, 2L, stats::median)
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn)
            do.call(MastroLab:::.normMedian, Filter(Negate(is.null), args))
        },
        ncol(mat), sub,
        byHand = sweep(mat, 2L, med / stats::median(med[sub]), "/")
    )
    ## Total sum and MSTUS (complete data): sum / median of the subset's sums.
    sums <- colSums(mat)
    bySum <- sweep(mat, 2L, sums / stats::median(sums[sub]), "/")
    for (worker in list(MastroLab:::.normTotalSum, MastroLab:::.normMSTUS)) {
        expectFitOnContract(
            function(cols, fitOn) {
                args <- list(mat[, cols], fitOn = fitOn)
                do.call(worker, Filter(Negate(is.null), args))
            },
            ncol(mat), sub, byHand = bySum
        )
    }
    ## Measured factor: value / median of the subset's values.
    fv <- c(280, 560, 140, 364, 224, 476, 308, 168, 420)
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn, factorValues = fv[cols])
            do.call(
                MastroLab:::.normMeasuredFactor, Filter(Negate(is.null), args)
            )
        },
        ncol(mat), sub,
        byHand = sweep(mat, 2L, fv / stats::median(fv[sub]), "/")
    )
})

test_that("internal-standard normalizers learn from fitOn and apply to all", {
    d <- fitOnToyData()
    mat <- d$values
    isMat <- d$isValues
    sub <- c(1L, 3L, 5L, 7L, 9L)
    runWith <- function(worker, ...) {
        extra <- list(...)
        function(cols, fitOn) {
            args <- c(
                list(mat[, cols], fitOn = fitOn, isValues = isMat[, cols]),
                extra
            )
            do.call(worker, Filter(Negate(is.null), args))
        }
    }
    ## One standard: IS1 / median of IS1 over the subset.
    is1 <- isMat["IS1", ]
    expectFitOnContract(
        runWith(MastroLab:::.normInternalStandard, standard = "IS1"),
        ncol(mat), sub,
        byHand = sweep(mat, 2L, is1 / stats::median(is1[sub]), "/")
    )
    ## No standard named: geometric mean of the standards, same rescaling.
    geo <- exp(colMeans(log(isMat)))
    expectFitOnContract(
        runWith(MastroLab:::.normInternalStandard), ncol(mat), sub,
        byHand = sweep(mat, 2L, geo / stats::median(geo[sub]), "/")
    )
    ## B-MIS: per feature, the standard with the lowest RSD over the subset,
    ## used when it lowers the RSD by at least 10%.
    isFac <- isMat / apply(isMat[, sub], 1L, stats::median)
    rsd <- function(v) stats::sd(v) / mean(v)
    bmisHand <- mat
    for (i in seq_len(nrow(mat))) {
        baseRsd <- rsd(mat[i, sub])
        cand <- apply(isFac, 1L, function(f) rsd(mat[i, sub] / f[sub]))
        best <- which.min(cand)
        if ((baseRsd - cand[best]) / baseRsd >= 0.10) {
            bmisHand[i, ] <- mat[i, ] / isFac[best, ]
        }
    }
    expectFitOnContract(
        runWith(MastroLab:::.normBMIS), ncol(mat), sub, byHand = bmisHand
    )
    ## NOMIS: ridge regression (1e-4) of each centered log2 feature on the
    ## log2 standards centered over the subset; the fit is subtracted from
    ## every sample.
    zAll <- t(log2(isMat) - rowMeans(log2(isMat[, sub])))
    zSub <- zAll[sub, ]
    nomisHand <- t(apply(log2(mat), 1L, function(y) {
        b <- solve(
            crossprod(zSub) + diag(1e-4, 3L),
            crossprod(zSub, y[sub] - mean(y[sub]))
        )
        y - as.numeric(zAll %*% b)
    }))
    expectFitOnContract(
        runWith(MastroLab:::.normNOMIS), ncol(mat), sub,
        byHand = 2^nomisHand
    )
    ## Lipid class: class A uses the geometric mean of IS1 and IS3, class B
    ## uses IS2, each rescaled by its median over the subset.
    lipCls <- rep(c("A", "B"), length.out = nrow(mat))
    profA <- exp(colMeans(log(isMat[c("IS1", "IS3"), ])))
    profB <- isMat["IS2", ]
    lipHand <- mat
    isA <- lipCls == "A"
    lipHand[isA, ] <- sweep(
        mat[isA, ], 2L, profA / stats::median(profA[sub]), "/"
    )
    lipHand[!isA, ] <- sweep(
        mat[!isA, ], 2L, profB / stats::median(profB[sub]), "/"
    )
    expectFitOnContract(
        runWith(
            MastroLab:::.normLipidClassIS,
            lipidClass = lipCls, isLipidClass = c("A", "B", "A")
        ),
        ncol(mat), sub, byHand = lipHand
    )
})

test_that("quantile normalizers learn the target from fitOn", {
    d <- fitOnToyData()
    mat <- d$values
    sub <- c(1L, 3L, 5L, 7L, 9L)
    ## Target = mean of the subset's sorted columns; each value becomes the
    ## target value of its rank (no ties, no missing values here).
    target <- rowMeans(apply(mat[, sub], 2L, sort))
    byHand <- apply(mat, 2L, function(v) target[rank(v)])
    dimnames(byHand) <- dimnames(mat)
    part <- expectFitOnContract(
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn)
            do.call(MastroLab:::.normQuantile, Filter(Negate(is.null), args))
        },
        ncol(mat), sub, byHand = byHand
    )
    ## The log-scale form does the same to the log values (the mean of
    ## sorted logs is not the log of the mean, so the two routes differ).
    logTarget <- rowMeans(apply(log2(mat[, sub]), 2L, sort))
    logHand <- apply(log2(mat), 2L, function(v) logTarget[rank(v)])
    dimnames(logHand) <- dimnames(mat)
    expect_equal(
        suppressWarnings(
            MastroLab:::.normQuantileLog(log2(mat), fitOn = sub)
        )$values,
        logHand
    )
    expect_false(isTRUE(all.equal(logHand, log2(part))))

    ## Class quantile: the same within each group, from the group's subset.
    grp <- d$group
    classHand <- mat
    for (g in c("a", "b")) {
        gCols <- which(grp == g)
        gFit <- mat[, intersect(gCols, sub), drop = FALSE]
        gTarget <- rowMeans(apply(gFit, 2L, sort))
        classHand[, gCols] <- apply(
            mat[, gCols], 2L, function(v) gTarget[rank(v)]
        )
    }
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn, groupVec = grp[cols])
            do.call(
                MastroLab:::.normClassQuantile, Filter(Negate(is.null), args)
            )
        },
        ncol(mat), sub, byHand = classHand
    )
    ## A group with no reference sample is left unchanged, and named.
    expect_warning(
        noRef <- MastroLab:::.normClassQuantile(
            mat, fitOn = which(grp == "a"), groupVec = grp
        ),
        regexp = "\"b\"", class = "mastro_warning_requirement"
    )
    expect_identical(noRef$learned$groupsWithoutReference, "b")
    expect_identical(noRef$values[, grp == "b"], mat[, grp == "b"])
})

test_that("quantile normalization equals limma when fitOn is all samples", {
    skipIfFastTests()
    skip_if_not_installed("limma")
    d <- fitOnToyData()
    mat <- d$values
    expect_equal(
        suppressWarnings(MastroLab:::.normQuantile(mat))$values,
        limma::normalizeQuantiles(mat)
    )
    ## Missing values and ties follow the same rule as limma.
    holes <- round(mat)
    holes[c(2L, 7L, 30L), 2L] <- NA
    holes[seq(5L, 60L, by = 5L), 6L] <- NA
    holes[10L, ] <- holes[11L, ]
    expect_true(anyDuplicated(holes[, 1L]) > 0L)
    expect_equal(
        suppressWarnings(MastroLab:::.normQuantile(holes))$values,
        limma::normalizeQuantiles(holes)
    )
    grp <- d$group
    classRes <- MastroLab:::.normClassQuantile(holes, groupVec = grp)$values
    for (g in c("a", "b")) {
        expect_equal(
            classRes[, grp == g], limma::normalizeQuantiles(holes[, grp == g])
        )
    }
})

## A sample outside `fitOn` with only one observed value must be refused
## (its relative rank divides by the number of values minus one), matching
## how a `fitOn` sample with fewer than 2 values is refused (limma stops
## on such a sample too).
test_that("quantile normalization refuses a sample with one observed value", {
    d <- fitOnToyData()
    one <- d$values
    one[-1L, 9L] <- NA
    for (fn in list(MastroLab:::.normQuantile, MastroLab:::.normQuantileLog)) {
        for (fit in list(1:8, NULL)) {
            args <- list(if (identical(fn, MastroLab:::.normQuantileLog)) {
                log2(one)
            } else {
                one
            })
            if (!is.null(fit)) {
                args$fitOn <- fit
            }
            expect_error(
                suppressWarnings(do.call(fn, args)), "fewer than 2 observed",
                class = "mastro_error_assumption"
            )
        }
    }
    ## A sample with no observed value has nothing to map and stays NA.
    none <- d$values
    none[, 9L] <- NA
    res <- suppressWarnings(MastroLab:::.normQuantile(none, fitOn = 1:8))
    expect_true(all(is.na(res$values[, 9L])))
    expect_false(anyNA(res$values[, 1:8]))
})

test_that("CCMN learns from the labeled fitOn samples and applies to all", {
    d <- fitOnToyData()
    mat <- d$values
    isMat <- d$isValues
    grp <- d$group
    sub <- c(1L, 2L, 3L, 4L, 5L, 7L, 9L)
    ## By hand, on log2 values: center the standards over the subset; remove
    ## the subset's group means; rotate by the subset's first two principal
    ## axes; regress each feature on those scores over the subset (ridge
    ## 1e-6, no intercept) and subtract the fit from every sample.
    zAll <- t(log2(isMat) - rowMeans(log2(isMat[, sub])))
    for (g in c("a", "b")) {
        gMean <- colMeans(zAll[intersect(which(grp == g), sub), ])
        zAll[grp == g, ] <- sweep(zAll[grp == g, ], 2L, gMean, "-")
    }
    rot <- stats::prcomp(zAll[sub, ], center = FALSE)$rotation[, 1:2]
    scores <- zAll %*% rot
    byHand <- t(apply(log2(mat), 1L, function(y) {
        b <- solve(
            crossprod(scores[sub, ]) + diag(1e-6, 2L),
            crossprod(scores[sub, ], y[sub])
        )
        y - as.numeric(scores %*% b)
    }))
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(
                mat[, cols], fitOn = fitOn, isValues = isMat[, cols],
                groupVec = grp[cols]
            )
            do.call(MastroLab:::.normCCMN, Filter(Negate(is.null), args))
        },
        ncol(mat), sub, byHand = 2^byHand
    )
})

test_that("CCMN handles a reference with one group, and none at all", {
    d <- fitOnToyData()
    grp <- d$group
    oneGroup <- which(grp == "a")
    ## Learning from group a alone equals a run on those samples alone.
    part <- MastroLab:::.normCCMN(
        d$values, fitOn = oneGroup, isValues = d$isValues, groupVec = grp
    )
    alone <- MastroLab:::.normCCMN(
        d$values[, oneGroup], isValues = d$isValues[, oneGroup],
        groupVec = grp[oneGroup]
    )
    expect_equal(part$values[, oneGroup], alone$values)
    expect_identical(rownames(part$learned$groupMeans), "a")
    expect_error(
        MastroLab:::.normCCMN(
            d$values, fitOn = 1L, isValues = d$isValues, groupVec = grp
        ),
        class = "mastro_error_requirement"
    )
})

test_that("backends that cannot fit on a subset refuse one", {
    skipIfFastTests()
    d <- fitOnToyData()
    logMat <- log2(d$values)
    grp <- d$group
    if (requireNamespace("ProteoMM", quietly = TRUE)) {
        expect_error(
            MastroLab:::.runEigenMSWorker(logMat, fitOn = 1:6, groupVec = grp),
            regexp = "subset", class = "mastro_error_requirement"
        )
    }
    if (requireNamespace("qsmooth", quietly = TRUE)) {
        expect_error(
            MastroLab:::.normClassQuantile(
                d$values, fitOn = 1:6, useQsmooth = TRUE, groupVec = grp
            ),
            regexp = "subset", class = "mastro_error_requirement"
        )
    }
})

## ---- Nothing is left unnormalized silently ----

test_that("standardMap stops on unknown standards and names unmapped rows", {
    ## Four samples with dilutions 1, 2, 0.5, 1; IS1 follows them exactly.
    dil <- c(1, 2, 0.5, 1)
    mat <- outer(c(10, 20, 30, 40, 50, 60, 70), dil)
    dimnames(mat) <- list(paste0("F", 1:7), paste0("S", 1:4))
    isMat <- rbind(IS1 = 100 * dil)
    colnames(isMat) <- colnames(mat)
    expect_error(
        MastroLab:::.normInternalStandard(
            mat, standardMap = c(F1 = "IS1", F3 = "ISX"), isValues = isMat
        ),
        regexp = "ISX", class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.normInternalStandardLog(
            log2(mat), standardMap = c(F1 = "ISX"), isValues = log2(isMat)
        ),
        regexp = "ISX", class = "mastro_error_input"
    )
    sMap <- c(F1 = "IS1", F2 = "IS1")
    expect_warning(
        res <- MastroLab:::.normInternalStandard(
            mat, standardMap = sMap, isValues = isMat
        ),
        regexp = "5 feature\\(s\\) have no internal standard",
        class = "mastro_warning_requirement"
    )
    expect_identical(res$learned$unmappedFeatures, paste0("F", 3:7))
    ## Mapped rows are divided by IS1 / median(IS1) = dil; the rest are kept.
    expect_equal(res$values["F1", ], c(S1 = 10, S2 = 10, S3 = 10, S4 = 10))
    expect_identical(res$values[3:7, ], mat[3:7, ])
    expect_warning(
        resLog <- MastroLab:::.normInternalStandardLog(
            log2(mat), standardMap = sMap, isValues = log2(isMat)
        ),
        class = "mastro_warning_requirement"
    )
    expect_equal(resLog$values, log2(res$values))
    expect_identical(resLog$learned$unmappedFeatures, paste0("F", 3:7))
})

test_that("NOMIS and CCMN name the features they could not fit", {
    d <- fitOnToyData()
    mat <- d$values
    ## F1 keeps 4 observed values: fewer than 3 standards + 2 (NOMIS) but
    ## enough for CCMN with one component (1 + 2); F2 keeps 2: too few for
    ## both.
    mat["F1", 5:9] <- NA
    mat["F2", 3:9] <- NA
    expect_warning(
        nom <- MastroLab:::.normNOMIS(mat, isValues = d$isValues),
        regexp = "\"F1\", \"F2\"", class = "mastro_warning_requirement"
    )
    expect_identical(nom$learned$skippedFeatures, c("F1", "F2"))
    expect_equal(nom$values[c("F1", "F2"), ], mat[c("F1", "F2"), ])
    expect_warning(
        ccmn <- MastroLab:::.normCCMN(
            mat, nComp = 1L, isValues = d$isValues, groupVec = d$group
        ),
        regexp = "1 feature\\(s\\) have fewer than 3 observed",
        class = "mastro_warning_requirement"
    )
    expect_identical(ccmn$learned$skippedFeatures, "F2")
    expect_equal(ccmn$values["F2", ], mat["F2", ])
    complete <- MastroLab:::.normNOMIS(d$values, isValues = d$isValues)
    expect_identical(complete$learned$skippedFeatures, character())
})

test_that("EigenMS names unlabeled samples and cleans the search path", {
    skipIfFastTests()
    skip_if_not_installed("ProteoMM")
    expect_true(MastroLab:::.method("normalization", "eigenMS")$stochastic)
    tiny <- simulateMetabolomics(
        nFeatures = 44L, nSamplesPerGroup = 5L, nBatches = 1L,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 51L
    )
    tinyLog <- transformValues(tiny, method = "log", verbose = FALSE)
    cd <- SummarizedExperiment::colData(tiny)
    noLabel <- colnames(tiny)[is.na(cd$group)]
    expect_gt(length(noLabel), 0L)
    searchBefore <- search()
    caught <- character()
    res <- withCallingHandlers(
        suppressMessages(normalizeSamples(
            tinyLog, method = "eigenMS", group = "group", seed = 3L,
            verbose = FALSE
        )),
        mastro_warning_requirement = function(w) {
            caught <<- c(caught, conditionMessage(w))
            invokeRestart("muffleWarning")
        },
        warning = function(w) invokeRestart("muffleWarning")
    )
    expect_identical(search(), searchBefore)
    expect_match(
        caught,
        sprintf("%d sample\\(s\\) have no group label", length(noLabel)),
        all = FALSE
    )
    prov <- provenance(res)
    last <- nrow(prov)
    expect_identical(prov$learned[[last]]$positive$unlabeledSamples, noLabel)
    expect_identical(prov$learned[[last]]$negative$unlabeledSamples, noLabel)
    expect_match(prov$warnings[[last]], "no group label", all = FALSE)
    ## Unlabeled samples are left uncorrected.
    expect_identical(
        SummarizedExperiment::assay(res, "normalized")[, noLabel],
        SummarizedExperiment::assay(tinyLog, "transformed")[, noLabel]
    )
})

## ---- Minimum number of features ----

test_that("featureSubset must keep the method's minimum per ion mode", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    rd <- SummarizedExperiment::rowData(ex)
    pos <- rownames(ex)[rd$ionMode == "positive"]
    neg <- rownames(ex)[rd$ionMode == "negative"]
    ## PQN needs 20 features per mode (registry); 6 per mode is refused.
    expect_error(
        normalizeSamples(
            ex, method = "pqn", featureSubset = c(pos[1:6], neg[1:6]),
            verbose = FALSE
        ),
        regexp = "6 negative-mode, 6 positive-mode",
        class = "mastro_error_requirement"
    )
    ## Slice to 25 per mode where fewer than 20 positive features have
    ## qcRSD <= 30, testing that "qcStable" enforces the per-mode 20 minimum.
    exSub <- ex[c(pos[seq_len(25L)], neg[seq_len(25L)]), ]
    rdSub <- SummarizedExperiment::rowData(exSub)
    posStable <- which(rdSub$ionMode == "positive" & rdSub$qcRSD <= 30)
    if (length(posStable) >= 20L) {
        rdSub$qcRSD[posStable[seq(20L, length(posStable))]] <- 45
        SummarizedExperiment::rowData(exSub) <- rdSub
    }
    nStable <- sum(
        rdSub$ionMode == "positive" & rdSub$qcRSD <= 30, na.rm = TRUE
    )
    expect_lt(nStable, 20L)
    expect_error(
        normalizeSamples(
            exSub, method = "pqn", featureSubset = "qcStable", verbose = FALSE
        ),
        regexp = sprintf("%d positive-mode", nStable),
        class = "mastro_error_requirement"
    )
    ## Median needs 20: 30 per mode run, 19 in one mode do not.
    expect_s4_class(
        normalizeSamples(
            ex, method = "median", featureSubset = c(pos[1:30], neg[1:30]),
            verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_error(
        normalizeSamples(
            ex, method = "median", featureSubset = c(pos[1:30], neg[1:19]),
            verbose = FALSE
        ),
        regexp = "19 negative-mode", class = "mastro_error_requirement"
    )
})

test_that("a factor resting on fewer than 5 values names the sample", {
    d <- fitOnToyData()
    mat <- d$values
    mat[3:61, "S5"] <- NA
    expect_warning(
        res <- MastroLab:::.normPQN(mat),
        regexp = "fewer than 5 values behind the PQN factor: \"S5\"",
        class = "mastro_warning_requirement"
    )
    expect_identical(res$learned$sparseFactorSamples, "S5")
    ## The factor itself is not changed: the median of the two quotients.
    ref <- apply(mat, 1L, stats::median, na.rm = TRUE)
    expect_equal(
        unname(res$factors["S5"]), stats::median((mat[, "S5"] / ref)[1:2])
    )
    expect_warning(
        resLog <- MastroLab:::.normPQNLog(log2(mat)),
        regexp = "\"S5\"", class = "mastro_warning_requirement"
    )
    expect_identical(resLog$learned$sparseFactorSamples, "S5")
    ## Median and MSTUS: detection over 9 samples keeps features missing in
    ## one sample only when the threshold allows it (8/9 = 0.889).
    expect_warning(
        med <- MastroLab:::.normMedian(mat, minDetection = 0.85),
        regexp = "\"S5\"", class = "mastro_warning_requirement"
    )
    expect_identical(med$learned$sparseFactorSamples, "S5")
    expect_warning(
        mstus <- MastroLab:::.normMSTUS(mat, minDetection = 0.85),
        regexp = "\"S5\"", class = "mastro_warning_requirement"
    )
    expect_identical(mstus$learned$sparseFactorSamples, "S5")
    complete <- suppressWarnings(MastroLab:::.normPQN(d$values))
    expect_identical(complete$learned$sparseFactorSamples, character())
})

## ---- Log-scale forms in any log base ----

test_that("log-scale forms equal the linear forms in base 2, 10 and e", {
    skipIfFastTests()
    d <- fitOnToyData()
    mat <- d$values
    isMat <- d$isValues
    grp <- d$group
    lipCls <- rep(c("A", "B"), length.out = nrow(mat))
    isCls <- c("A", "B", "A")
    sMap <- stats::setNames(
        rep(c("IS1", "IS2", "IS3"), length.out = nrow(mat)), rownames(mat)
    )
    mlNs <- asNamespace("MastroLab")
    quiet <- function(expr) suppressWarnings(expr)
    lin <- list(
        pqn = quiet(mlNs$.normPQN(mat)),
        mdfc = quiet(mlNs$.normMDFC(mat)),
        median = quiet(mlNs$.normMedian(mat)),
        isOne = mlNs$.normInternalStandard(
            mat, standard = "IS2", isValues = isMat
        ),
        isGeo = mlNs$.normInternalStandard(mat, isValues = isMat),
        isMap = mlNs$.normInternalStandard(
            mat, standardMap = sMap, isValues = isMat
        ),
        lipid = mlNs$.normLipidClassIS(
            mat, isValues = isMat, lipidClass = lipCls, isLipidClass = isCls
        ),
        bmis = mlNs$.normBMIS(mat, isValues = isMat),
        nomis = mlNs$.normNOMIS(mat, isValues = isMat),
        ccmn = mlNs$.normCCMN(mat, isValues = isMat, groupVec = grp)
    )
    for (b in c(2, 10, exp(1))) {
        lg <- log(mat, base = b)
        lgIS <- log(isMat, base = b)
        logForm <- list(
            pqn = quiet(mlNs$.normPQNLog(lg, logBase = b)),
            mdfc = quiet(mlNs$.normMDFCLog(lg, logBase = b)),
            median = quiet(mlNs$.normMedianLog(lg, logBase = b)),
            isOne = mlNs$.normInternalStandardLog(
                lg, standard = "IS2", isValues = lgIS
            ),
            isGeo = mlNs$.normInternalStandardLog(lg, isValues = lgIS),
            isMap = mlNs$.normInternalStandardLog(
                lg, standardMap = sMap, isValues = lgIS
            ),
            lipid = mlNs$.normLipidClassISLog(
                lg, isValues = lgIS, lipidClass = lipCls,
                isLipidClass = isCls, logBase = b
            ),
            bmis = mlNs$.normBMISLog(lg, isValues = lgIS, logBase = b),
            nomis = mlNs$.normNOMISLog(lg, isValues = lgIS, logBase = b),
            ccmn = mlNs$.normCCMNLog(
                lg, isValues = lgIS, groupVec = grp, logBase = b
            )
        )
        for (id in names(lin)) {
            expect_equal(
                logForm[[id]]$values, log(lin[[id]]$values, base = b),
                tolerance = 1e-9, label = paste(id, "log form, base", b)
            )
        }
        ## Log shifts are the log of the linear factors, and the symmetry
        ## factors (bandwidth fixed in log2 units) agree on both routes.
        for (id in c("pqn", "mdfc", "median")) {
            expect_equal(
                logForm[[id]]$factors, log(lin[[id]]$factors, base = b),
                tolerance = 1e-9
            )
            expect_equal(
                logForm[[id]]$learned$symmetryFactors,
                lin[[id]]$learned$symmetryFactors, tolerance = 1e-6
            )
        }
        expect_identical(
            logForm$bmis$learned$matchedStandards,
            lin$bmis$learned$matchedStandards
        )
    }
})

## ---- Registry entries follow catalog invariants ----

test_that("normalization registry entries match complexity and scale rules", {
    eigen <- MastroLab:::.method("normalization", "eigenMS")
    expect_identical(eigen$evidence$grade, "C")
    bmis <- MastroLab:::.method("normalization", "bmis")
    expect_setequal(bmis$requires, c("internalStandards", "pooledQCPerBatch"))
    ## Per-feature methods belong to complexity tier 3.
    expect_identical(
        MastroLab:::.method("normalization", "nomis")$complexity, 3L
    )
    ## The default code path is within-class quantile normalization
    ## (Zhao, Wong & Goh 2020), not qsmooth.
    expect_identical(
        MastroLab:::.method("normalization", "classQuantile")$citation,
        "doi:10.1038/s41598-020-72664-6"
    )
    ## B-MIS is refused when a batch has fewer than 3 pooled QCs.
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    dropQC <- colnames(ex)[cd$sampleType == "pooledQC" & cd$batch == "B2"]
    exOneBatch <- filterSamples(ex, exclude = dropQC[-(1:2)], verbose = FALSE)
    keptQC <- !SummarizedExperiment::colData(exOneBatch)$excluded &
        cd$sampleType == "pooledQC" & cd$batch == "B2"
    expect_identical(sum(keptQC), 2L)
    expect_error(
        normalizeSamples(exOneBatch, method = "bmis", verbose = FALSE),
        regexp = "per batch", class = "mastro_error_requirement"
    )
})

test_that("reference = 'all' excludes blanks and works without QCs", {
    skipIfFastTests()
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    blanks <- colnames(ex)[cd$sampleType %in% c("processBlank", "solventBlank")]
    study <- colnames(ex)[cd$sampleType == "study"]
    expect_gt(length(blanks), 0L)

    ## Perturbing blank intensities 100-fold must not change study dilution
    ## factors under default reference = NULL or explicit reference = "all".
    exPert <- ex
    rawPert <- SummarizedExperiment::assay(exPert, "raw")
    rawPert[, blanks] <- rawPert[, blanks] * 100
    SummarizedExperiment::assay(exPert, "raw") <- rawPert

    for (meth in c("pqn", "mdfc")) {
        n1 <- suppressWarnings(normalizeSamples(
            ex, method = meth, verbose = FALSE
        ))
        n2 <- suppressWarnings(normalizeSamples(
            exPert, method = meth, reference = "all", verbose = FALSE
        ))
        expect_equal(
            SummarizedExperiment::assay(n1, "normalized")[, study],
            SummarizedExperiment::assay(n2, "normalized")[, study],
            label = paste(meth, "study values unaffected by blanks")
        )
    }

    ## assessNormalization() excludes blanks identically for PQN and MDFC.
    a1 <- suppressWarnings(assessNormalization(
        ex, candidates = c("pqn", "mdfc"), verbose = FALSE
    ))
    a2 <- suppressWarnings(assessNormalization(
        exPert, candidates = c("pqn", "mdfc"), verbose = FALSE
    ))
    expect_equal(
        results(a1, "assessNormalization")$table$studyRLE,
        results(a2, "assessNormalization")$table$studyRLE
    )

    ## Neither PQN nor MDFC requires pooled QCs or a control group.
    qcFree <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    SummarizedExperiment::colData(qcFree)$group <- NULL
    for (meth in c("pqn", "mdfc")) {
        res <- suppressWarnings(normalizeSamples(
            qcFree, method = meth, verbose = FALSE
        ))
        expect_true("normalized" %in% SummarizedExperiment::assayNames(res))
        prov <- provenance(res)
        expect_false(isTRUE(prov$usesLabels[nrow(prov)]))
    }

    ## Methods with non-"all" default fitOn (bmis, measuredFactor) keep theirs.
    expect_null(MastroLab:::.resolveNormReference(
        ex, NULL, NULL, NULL, specFitOn = "pooledQC"
    )$fitOn)
    expect_null(MastroLab:::.resolveNormReference(
        ex, NULL, NULL, NULL, specFitOn = "study"
    )$fitOn)
})

test_that("qsmooth and eigenMS handle blanks while refusing held-out groups", {
    skipIfFastTests()
    tiny <- simulateMetabolomics(
        nFeatures = 44L, nSamplesPerGroup = 5L, nBatches = 1L,
        includeBlanks = TRUE, includeDilutionSeries = FALSE,
        mnarRate = 0, marRate = 0, seed = 52L
    )
    blanks <- SummarizedExperiment::colData(tiny)$sampleType %in%
        c("processBlank", "solventBlank")
    expect_true(any(blanks))
    tinyLog <- transformValues(tiny, method = "log", verbose = FALSE)

    if (requireNamespace("qsmooth", quietly = TRUE)) {
        resQs <- normalizeSamples(
            tiny, method = "classQuantile",
            group = "group", useQsmooth = TRUE, verbose = FALSE
        )
        expect_s4_class(resQs, "MastroExperiment")
        expect_identical(
            SummarizedExperiment::assay(resQs, "normalized")[, blanks],
            SummarizedExperiment::assay(tiny, "raw")[, blanks]
        )
        expect_error(
            suppressWarnings(normalizeSamples(
                tiny, method = "classQuantile", group = "group",
                useQsmooth = TRUE, reference = "control", verbose = FALSE
            )),
            class = "mastro_error_requirement"
        )
        expect_error(
            normalizeSamples(
                exampleData(), method = "classQuantile", group = "group",
                useQsmooth = TRUE, verbose = FALSE
            ),
            class = "mastro_error_requirement"
        )
    }

    if (requireNamespace("ProteoMM", quietly = TRUE)) {
        resEig <- suppressWarnings(normalizeSamples(
            tinyLog, method = "eigenMS", group = "group",
            seed = 7L, verbose = FALSE
        ))
        expect_s4_class(resEig, "MastroExperiment")
        expect_error(
            suppressWarnings(normalizeSamples(
                tinyLog, method = "eigenMS", group = "group",
                reference = "control", seed = 7L, verbose = FALSE
            )),
            class = "mastro_error_requirement"
        )
    }
})

test_that("CCMN preserves constants and shift invariance under missingness", {
    withr::local_seed(810L)
    isMat <- matrix(stats::rnorm(3L * 20L), 3L, 20L)
    yy <- rbind(rep(13, 20L), rep(13, 20L))
    yy[2L, 1L] <- NA_real_
    grp <- rep(c("A", "B"), each = 10L)
    res1 <- MastroLab:::.fitCCMNLog(yy, isMat, grp, nComp = 2L)$values
    res2 <- MastroLab:::.fitCCMNLog(yy + 10, isMat, grp, nComp = 2L)$values
    expect_lt(diff(range(res1[1L, ])), 1e-12)
    expect_lt(diff(range(res1[2L, ], na.rm = TRUE)), 1e-12)
    expect_lt(max(abs(res2 - res1 - 10), na.rm = TRUE), 1e-12)
})

test_that("internalStandard handles missing, zero, and partial-zero IS", {
    skipIfFastTests()
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[!is.finite(mat)] <- stats::median(mat, na.rm = TRUE)
    SummarizedExperiment::assay(ex, "raw") <- mat

    for (badVal in c(NA_real_, 0)) {
        d <- ex
        s <- SingleCellExperiment::altExp(d, "internal_standards")
        SummarizedExperiment::assay(s, "raw")[, 3L] <- badVal
        SingleCellExperiment::altExp(d, "internal_standards") <- s
        expect_warning(
            res <- normalizeSamples(d, "internalStandard", verbose = FALSE),
            class = "mastro_warning_requirement"
        )
        normMat <- SummarizedExperiment::assay(res, "normalized")
        expect_false(any(is.infinite(normMat[, 3L])))
        expect_false(any(is.nan(normMat[, 3L])))
        expect_true(all(is.na(normMat[, 3L])))
        expect_true(all(is.finite(normMat[, -3L])))
    }

    ## Known-answer test: 1 zero standard out of 3 is ignored in geometric mean.
    vals <- matrix(
        c(100, 200, 300, 400), nrow = 1L,
        dimnames = list("F1", paste0("S", 1:4))
    )
    isM <- matrix(
        c(10, 10, 0, 10, 100, 100, 100, 100, 400, 400, 400, 400),
        nrow = 3L, byrow = TRUE,
        dimnames = list(paste0("IS", 1:3), paste0("S", 1:4))
    )
    out <- MastroLab:::.normInternalStandard(vals, isValues = isM)
    ## Sample 3 positive IS geometric mean is sqrt(100 * 400) = 200; others are
    ## (10 * 100 * 400)^(1/3). Median over all 4 is (4e5)^(1/3).
    gOther <- (10 * 100 * 400)^(1 / 3)
    expect_equal(
        unname(out$values[1L, 3L]), 300 / (200 / gOther), tolerance = 1e-10
    )
})
