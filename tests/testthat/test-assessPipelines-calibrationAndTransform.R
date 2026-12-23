test_that("VSN and CLR preserve sample calibration in cross-pipeline scoring", {
    skipIfFastTests()
    skip_if_not_installed("vsn")
    sim <- simulateMetabolomics(
        nFeatures = 100L, nSamplesPerGroup = 10L, nBatches = 1L,
        qcEvery = 4L, dilutionSD = 0.55, driftStrength = 0,
        batchShiftSD = 0, mnarRate = 0, marRate = 0,
        includeBlanks = TRUE, includeDilutionSeries = FALSE,
        nInternalStandards = 0L, seed = 8101L
    )
    ## Make one blank completely empty to test skipped-blank VSN inverse too.
    rawM <- SummarizedExperiment::assay(sim, "raw")
    blanks <- which(
        SummarizedExperiment::colData(sim)$sampleType == "processBlank"
    )
    expect_gt(length(blanks), 0L)
    if (length(blanks) > 0L) {
        rawM[, blanks[1L]] <- NA_real_
        SummarizedExperiment::assay(sim, "raw") <- rawM
    }

    vs <- suppressWarnings(
        transformValues(sim, method = "vsn", verbose = FALSE)
    )
    exactSpec <- MastroLab:::.layerScaleSpec(
        vs, "transformed", preserveNormalization = FALSE
    )
    presSpec <- MastroLab:::.layerScaleSpec(
        vs, "transformed", preserveNormalization = TRUE
    )
    expect_false(is.null(exactSpec$toLinear))
    expect_false(is.null(presSpec$toLinear))

    stIdx <- which(SummarizedExperiment::colData(sim)$sampleType == "study")
    vsMat <- SummarizedExperiment::assay(vs, "transformed")[, stIdx]
    rawSt <- SummarizedExperiment::assay(sim, "raw")[, stIdx]
    exactBack <- MastroLab:::.toLinearMatrix(vsMat, exactSpec)
    presBack <- MastroLab:::.toLinearMatrix(vsMat, presSpec)
    expect_equal(exactBack, rawSt, tolerance = 1e-6)

    ## Preserved calibration recovers the sample dilution factor much more
    ## closely than unnormalized raw values.
    mfLog2 <- log2(SummarizedExperiment::colData(sim)$osmolality[stIdx])
    estVsn <- MatrixGenerics::colMedians(
        log2(rawSt) - log2(presBack), na.rm = TRUE
    )
    expect_lt(stats::sd(estVsn - mfLog2), 0.35 * stats::sd(mfLog2))

    ## CLR normalization-preserving back-conversion recovers geometric-mean
    ## calibration in assessPipelines().
    simNoBlank <- filterSamples(
        sim,
        useQCFlags = FALSE,
        exclude = colnames(sim)[
            SummarizedExperiment::colData(sim)$sampleType == "processBlank"
        ],
        verbose = FALSE
    )
    ap <- suppressWarnings(assessPipelines(
        simNoBlank,
        pipelines = list(
            logOnly = mastroPipeline(transformValues = "log"),
            vsnOnly = mastroPipeline(transformValues = "vsn"),
            clrOnly = mastroPipeline(transformValues = "clr")
        ),
        measuredFactor = "osmolality",
        goal = "association",
        nBoot = 40L,
        seed = 11L,
        verbose = FALSE
    ))
    tbl <- results(ap, "assessPipelines")$table
    mfLog <- tbl$measuredFactorAgreement[tbl$candidate == "logOnly"]
    mfVsn <- tbl$measuredFactorAgreement[tbl$candidate == "vsnOnly"]
    mfClr <- tbl$measuredFactorAgreement[tbl$candidate == "clrOnly"]
    expect_true(all(is.finite(c(mfLog, mfVsn, mfClr))))
    expect_lt(mfVsn, 0.5 * mfLog)
    expect_lt(mfClr, 0.5 * mfLog)
})

test_that("assessPipelines measuredFactor isolates normalization span", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 80L, nSamplesPerGroup = 10L, nBatches = 1L,
        qcEvery = 3L, dilutionSD = 0.50, driftStrength = 0.65,
        batchShiftSD = 0, mnarRate = 0, marRate = 0,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        nInternalStandards = 0L, seed = 8102L
    )
    ap <- suppressWarnings(assessPipelines(
        sim,
        pipelines = list(
            noneNone = mastroPipeline(
                correctDrift = "none",
                normalizeSamples = "none",
                transformValues = "log"
            ),
            loessNone = mastroPipeline(
                correctDrift = list(method = "loess", degree = 1, span = 0.8),
                normalizeSamples = "none",
                transformValues = "log"
            ),
            loessOmit = mastroPipeline(
                correctDrift = list(method = "loess", degree = 1, span = 0.8),
                transformValues = "log"
            ),
            loessPqn = mastroPipeline(
                correctDrift = list(method = "loess", degree = 1, span = 0.8),
                normalizeSamples = "pqn",
                transformValues = "log"
            )
        ),
        measuredFactor = "osmolality",
        nBoot = 40L,
        seed = 12L,
        verbose = FALSE
    ))
    tbl <- results(ap, "assessPipelines")$table
    mf <- stats::setNames(tbl$measuredFactorAgreement, tbl$candidate)
    ## Upstream drift removal must not be counted as sample normalization.
    expect_equal(mf[["loessNone"]], mf[["noneNone"]], tolerance = 1e-10)
    expect_equal(mf[["loessOmit"]], mf[["noneNone"]], tolerance = 1e-10)
    ## Drift-corrected PQN still recovers the physiological dilution factor.
    expect_lt(mf[["loessPqn"]], 0.4 * mf[["noneNone"]])

    ## Downstream log-scale batch correction must not perturb normalization
    ## agreement either.
    sim2 <- simulateMetabolomics(
        nFeatures = 80L, nSamplesPerGroup = 8L, nBatches = 2L,
        qcEvery = 3L, dilutionSD = 0.45, driftStrength = 0,
        batchShiftSD = 0.8, mnarRate = 0, marRate = 0,
        includeBlanks = FALSE, includeDilutionSeries = FALSE,
        nInternalStandards = 0L, seed = 8103L
    )
    apB <- suppressWarnings(assessPipelines(
        sim2,
        pipelines = list(
            pqnLog = mastroPipeline(
                normalizeSamples = "pqn", transformValues = "log"
            ),
            pqnLogBatch = mastroPipeline(
                normalizeSamples = "pqn", transformValues = "log",
                correctBatch = "limmaBatch"
            )
        ),
        measuredFactor = "osmolality",
        nBoot = 40L,
        seed = 13L,
        verbose = FALSE
    ))
    tblB <- results(apB, "assessPipelines")$table
    mfB <- stats::setNames(tblB$measuredFactorAgreement, tblB$candidate)
    expect_equal(mfB[["pqnLogBatch"]], mfB[["pqnLog"]], tolerance = 1e-10)
})

test_that("glog fits on 2 replicates and warns/records study fallback", {
    set.seed(8104L)
    mat2 <- matrix(
        exp(stats::rnorm(60L, 10, 1.5)), nrow = 30L, ncol = 2L,
        dimnames = list(paste0("F", 1:30), c("QC1", "QC2"))
    )
    fit2 <- MastroLab:::.fitGlogLambda(mat2)
    expect_identical(fit2$source, "fittedReplicates")
    expect_true(is.finite(fit2$lambda) && fit2$lambda > 0)

    exNoQC <- exampleData(includeQCs = FALSE)
    expect_warning(
        gOut <- transformValues(exNoQC, method = "glog", verbose = FALSE),
        class = "mastro_warning_assumption"
    )
    prov <- provenance(gOut)
    learned <- prov$learned[[nrow(prov)]]
    expect_identical(learned$positive$fitSource, "studyFallback")
    expect_identical(learned$positive$source, "fittedStudyFallback")
})

test_that("CLR and ALR guard negatives, preserve closure, and mark logFC", {
    set.seed(8105L)
    mat <- matrix(
        stats::runif(120L, 100, 1000), nrow = 15L, ncol = 8L,
        dimnames = list(paste0("F", 1:15), paste0("S", 1:8))
    )
    matNeg <- mat
    matNeg[2L, 3L] <- -5
    expect_error(
        MastroLab:::.transCLR(matNeg),
        class = "mastro_error_assumption"
    )
    expect_error(
        MastroLab:::.transALR(matNeg, referenceFeature = "F1"),
        class = "mastro_error_assumption"
    )

    ## Closure-preserving multiplicative zero replacement preserves column sums
    ## and pairwise ratios among positive parts.
    matZero <- mat
    matZero[c(1L, 4L), 2L] <- 0
    clean <- suppressWarnings(
        MastroLab:::.replaceCompositionalZeros(
            matZero, zeroMethod = "multiplicative"
        )
    )
    expect_equal(sum(clean$values[, 2L]), sum(matZero[, 2L]), tolerance = 1e-10)
    posIdx <- setdiff(seq_len(15L), c(1L, 4L))
    expect_equal(
        clean$values[posIdx, 2L] / clean$values[posIdx[1L], 2L],
        matZero[posIdx, 2L] / matZero[posIdx[1L], 2L],
        tolerance = 1e-12
    )

    ## ALR with cmultRepl handles a zero in the 1-row IS cleanly without crash.
    if (requireNamespace("zCompositions", quietly = TRUE)) {
        isMat <- matrix(
            c(0, 50, 60, 55, 48, 62, 51, 59), nrow = 1L,
            dimnames = list("IS1", colnames(mat))
        )
        alrRes <- suppressWarnings(MastroLab:::.transALR(
            matZero, isValues = isMat, zeroMethod = "cmultRepl"
        ))
        expect_true(all(is.finite(alrRes$values)))
    }

    ## CLR and ALR do not preserve raw log fold changes.
    expect_false(methodInfo("clr", step = "transformation")$preservesFoldChange)
    expect_false(methodInfo("alr", step = "transformation")$preservesFoldChange)

    ## Double-normalization warning includes ALR and ignores identity "none".
    ex <- exampleData()
    exNone <- normalizeSamples(ex, method = "none", verbose = FALSE)
    expect_no_warning(
        suppressMessages(transformValues(
            exNone, method = "alr", from = "normalized", verbose = FALSE
        )),
        class = "mastro_warning_order"
    )
    exPqn <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
    expect_warning(
        transformValues(
            exPqn, method = "alr", from = "normalized", verbose = FALSE
        ),
        class = "mastro_warning_order"
    )
})

test_that("assessment helpers avoid bias and false exclusions", {
    ## .usesBenchmarkFactor allows factorFeature and alreadyApplied.
    expect_false(MastroLab:::.usesBenchmarkFactor(
        "measuredFactor", NULL, "osmolality", factorFeature = "M0001"
    ))
    expect_false(MastroLab:::.usesBenchmarkFactor(
        "measuredFactor", NULL, "osmolality", alreadyApplied = TRUE
    ))
    expect_true(MastroLab:::.usesBenchmarkFactor(
        "measuredFactor", "osmolality", "osmolality"
    ))

    ## .simplestScoredImputer prefers median over min under MCAR (wMNAR == 0).
    meta <- list(
        ids = c("min", "halfMin", "median", "mean"),
        methods = c("min", "halfMin", "median", "mean"),
        complexity = c(min = 1L, halfMin = 1L, median = 1L, mean = 1L),
        grades = c(min = "C", halfMin = "C", median = "C", mean = "C")
    )
    prim <- c(min = 1.2, halfMin = 1.4, median = 0.6, mean = 0.7)
    elig <- c(min = TRUE, halfMin = TRUE, median = TRUE, mean = TRUE)
    expect_identical(
        MastroLab:::.simplestScoredImputer(meta, prim, elig, wMNAR = 0),
        "median"
    )
    expect_identical(
        MastroLab:::.simplestScoredImputer(meta, prim, elig, wMNAR = 0.4),
        "min"
    )

    ## .computeMaskedCorError spans all masked rows, not only the first 40.
    set.seed(8106L)
    trueL2 <- matrix(stats::rnorm(80L * 15L), nrow = 80L, ncol = 15L)
    impL2 <- trueL2
    impL2[42:80, ] <- matrix(stats::rnorm(39L * 15L), nrow = 39L, ncol = 15L)
    corErr <- MastroLab:::.computeMaskedCorError(impL2, trueL2, seq_len(80L))
    expect_true(is.finite(corErr) && corErr > 0.05)

    ## .applyPipelineAxisOnce triggers cannotTell when in-grid refId stays in
    ## topGroup despite >10% improvement by the best pipeline.
    scores <- c(P01 = 10, P02 = 6)
    boot <- rbind(
        P01 = c(10, 10, 10, 10, 10, 10, 10, 10),
        P02 = c(11, 2, 6, 5, 11, 3, 6, 4)
    )
    r <- MastroLab:::.applyPipelineAxisOnce(
        scores = scores, boot = boot,
        complexity = c(P01 = 1L, P02 = 2L),
        grades = c(P01 = "A", P02 = "A"),
        eligible = c(P01 = TRUE, P02 = TRUE),
        refId = "P01", margin = 0.10, unitLabel = "log2 SD",
        hiddenRef = FALSE
    )
    expect_true(isTRUE(r$cannotTell))
    expect_identical(r$suggested, NA_character_)

    ## .selectPipelineAxes() and .finalizeAxisRule() keep cannotTell clean on
    ## both mfWanted = TRUE and mfWanted = FALSE routes.
    rMf <- MastroLab:::.selectPipelineAxes(
        scores = scores, bootScores = boot,
        complexity = c(P01 = 1L, P02 = 2L),
        grades = c(P01 = "A", P02 = "A"),
        eligible = c(P01 = TRUE, P02 = TRUE),
        refId = "P01", margin = 0.10, unitLabel = "log2 SD",
        mfWanted = TRUE, hiddenRef = FALSE
    )
    expect_true(isTRUE(rMf$cannotTell))
    expect_identical(rMf$candidateSet, rMf$topGroup)
    expect_false(grepl("no method and no method", rMf$summary, fixed = TRUE))

    rNoMf <- MastroLab:::.finalizeAxisRule(
        MastroLab:::.selectPipelineAxes(
            scores = scores, bootScores = boot,
            complexity = c(P01 = 1L, P02 = 2L),
            grades = c(P01 = "A", P02 = "A"),
            eligible = c(P01 = TRUE, P02 = TRUE),
            refId = "P01", margin = 0.10, unitLabel = "log2 SD",
            mfWanted = FALSE, hiddenRef = FALSE
        ),
        scores, "log2 SD"
    )
    expect_false(grepl("< 4 resamples", rNoMf$summary, fixed = TRUE))
    expect_match(rNoMf$summary, "`suggested()` returns NULL.", fixed = TRUE)

    rStg <- MastroLab:::.selectStagedPipelineAxes(
        rms = c(P01 = 5, P02 = 5),
        bRms = rbind(P01 = rep(5, 8), P02 = rep(5, 8)),
        mf = scores, bMf = boot,
        complexity = c(P01 = 1L, P02 = 2L),
        grades = c(P01 = "A", P02 = "A"),
        eligible = c(P01 = TRUE, P02 = TRUE),
        refId = "P01", margin = 0.10, mfWanted = TRUE, hiddenRef = FALSE
    )
    expect_true(isTRUE(rStg$cannotTell))
    expect_identical(rStg$candidateSet, rStg$topGroup)
    expect_false(grepl("no method and no method", rStg$summary, fixed = TRUE))

    ## Stage-1 cannotTell overriding Stage-2 refId replaces the suggestion
    ## clause, so that the summary does not name a method.
    rStg1 <- MastroLab:::.selectStagedPipelineAxes(
        rms = scores, bRms = boot,
        mf = c(P01 = 0.50, P02 = 0.50),
        bMf = rbind(P01 = rep(0.50, 8), P02 = rep(0.50, 8)),
        complexity = c(P01 = 1L, P02 = 2L),
        grades = c(P01 = "A", P02 = "A"),
        eligible = c(P01 = TRUE, P02 = TRUE),
        refId = "P01", margin = 0.10, mfWanted = TRUE, hiddenRef = FALSE
    )
    expect_true(isTRUE(rStg1$cannotTell))
    expect_identical(rStg1$suggested, NA_character_)
    expect_false(grepl("suggesting simplest", rStg1$summary, fixed = TRUE))
    expect_match(rStg1$summary, "Stage-1 QC comparison cannot tell",
                 fixed = TRUE)
})

test_that("normalizationSpan ignores none and imputation uses exact inverse", {
    ex <- exampleData()
    exN <- normalizeSamples(ex, method = "none", verbose = FALSE)
    expect_null(MastroLab:::.normalizationSpan(exN, "normalized", "raw"))

    ## Missing intermediate assay is distinguished from no normalization step.
    exP <- suppressWarnings(normalizeSamples(ex, method = "pqn",
                                             verbose = FALSE))
    exPL <- transformValues(exP, method = "log", verbose = FALSE)
    exMissing <- exPL
    SummarizedExperiment::assay(exMissing, "normalized") <- NULL
    spMiss <- MastroLab:::.normalizationSpan(exMissing, "transformed", "raw")
    expect_true(isTRUE(spMiss$missing))

    ## assessImputation on a VSN layer keeps exact parent inversion.
    if (requireNamespace("vsn", quietly = TRUE)) {
        exV <- suppressWarnings(transformValues(
            ex, method = "vsn", verbose = FALSE
        ))
        spImp <- MastroLab:::.layerScaleSpec(
            exV, "transformed", preserveNormalization = FALSE
        )
        spNorm <- MastroLab:::.layerScaleSpec(
            exV, "transformed", preserveNormalization = TRUE
        )
        matV <- SummarizedExperiment::assay(exV, "transformed")
        actF <- MastroLab:::.activeFeatures(exV)
        actS <- MastroLab:::.activeSamples(exV)
        subV <- matV[actF, actS, drop = FALSE]
        rawSub <- SummarizedExperiment::assay(exV, "raw")[actF, actS,
            drop = FALSE
        ]
        expect_equal(spImp$toLinear(subV), rawSub, tolerance = 1e-6)
        expect_gt(max(abs(spNorm$toLinear(subV) - rawSub), na.rm = TRUE), 1)
    }
})
