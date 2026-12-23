## Tests for single-batch preflight, group-linked symmetry
## diagnostics, bimodal shift detection, plotSymmetry byGroup, and
## assessRobustness agreement/vibration summaries.

makeBalancedCohort <- function(
    nFeat = 110L, nPerGrp = 8L, seed = 9101L
) {
    withr::local_seed(seed)
    nStudy <- 2L * nPerGrp
    ids <- c(sprintf("S%02d", seq_len(nStudy)), "QC1", "QC2", "QC3")
    base <- stats::rlnorm(nFeat, 10, 0.9)
    mat <- vapply(seq_along(ids), function(j) {
        base * stats::rlnorm(nFeat, 0, 0.14)
    }, numeric(nFeat))
    rownames(mat) <- sprintf("F%03d", seq_len(nFeat))
    colnames(mat) <- ids
    cd <- data.frame(
        sampleType = c(rep("study", nStudy), rep("pooledQC", 3L)),
        group = c(
            rep("control", nPerGrp), rep("treated", nPerGrp),
            rep(NA_character_, 3L)
        ),
        batch = rep("B1", length(ids)),
        injectionOrder = seq_along(ids),
        row.names = ids,
        stringsAsFactors = FALSE
    )
    MastroExperiment(mat, colData = cd, verbose = FALSE)
}

test_that("single-batch preflight ignores NA or empty batch entries", {
    ex <- makeBalancedCohort(nFeat = 40L, nPerGrp = 5L)
    SummarizedExperiment::colData(ex)$runPlate <- rep("P1", ncol(ex))
    SummarizedExperiment::colData(ex)$runPlate[1L] <- NA_character_
    expect_identical(
        MastroLab:::.distinctActiveBatches(ex, "runPlate"), "P1"
    )
    expect_error(
        correctBatch(
            ex, method = "batchRatio", batch = "runPlate", verbose = FALSE
        ),
        "A single batch needs no batch correction",
        class = "mastro_error_requirement"
    )

    exAllNa <- ex
    SummarizedExperiment::colData(exAllNa)$runPlate <- NA_character_
    err <- tryCatch(
        correctBatch(
            exAllNa, method = "batchRatio", batch = "runPlate", verbose = FALSE
        ),
        error = function(e) conditionMessage(e)
    )
    expect_false(grepl("A single batch needs no batch correction", err))
})

test_that(".symmetryByGroup reports exact Wilcoxon p and small-n power floor", {
    sf8 <- c(0.80, 0.85, 0.90, 0.95, 1.10, 1.20, 1.30, 1.40)
    g8 <- rep(c("a", "b"), each = 4L)
    r8 <- MastroLab:::.symmetryByGroup(sf8, g8)
    expect_true(r8$computed)
    expect_true(r8$underpowered)
    expect_gt(r8$minAchievableP, 0.01)
    expect_equal(
        r8$exactPValue,
        stats::wilcox.test(log(sf8) ~ factor(g8), exact = TRUE)$p.value
    )

    sf10 <- c(0.75, 0.80, 0.85, 0.90, 0.95, 1.10, 1.15, 1.20, 1.30, 1.40)
    g10 <- rep(c("a", "b"), each = 5L)
    r10 <- MastroLab:::.symmetryByGroup(sf10, g10)
    expect_true(r10$computed)
    expect_false(r10$underpowered)
    expect_lt(r10$minAchievableP, 0.01)
    expect_true(r10$strong)
})

test_that("bimodal 50% shift fires while balanced and dilution stay quiet", {
    skipIfFastTests()
    ex <- makeBalancedCohort(nFeat = 110L, nPerGrp = 8L, seed = 9102L)
    cd <- SummarizedExperiment::colData(ex)
    tr <- which(cd$group == "treated")

    ## 50% one-sided 4x shift in treated
    exHalf <- ex
    mHalf <- as.matrix(SummarizedExperiment::assay(exHalf, "raw"))
    mHalf[seq_len(55L), tr] <- mHalf[seq_len(55L), tr] * 4
    SummarizedExperiment::assay(exHalf, "raw") <- mHalf

    wBox <- new.env(parent = emptyenv())
    wBox$warns <- character()
    nHalf <- withCallingHandlers(
        normalizeSamples(exHalf, method = "pqn", verbose = FALSE),
        warning = function(w) {
            wBox$warns <- c(wBox$warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_true(any(grepl("two modes separated", wBox$warns, fixed = TRUE)))
    prov <- provenance(nHalf, asList = TRUE)
    lastWarns <- prov[[length(prov)]]$warnings
    expect_true(any(grepl("two modes separated", lastWarns, fixed = TRUE)))
    ## Post-step warning log is cleared and does not leak to the next verb.
    trHalf <- transformValues(nHalf, method = "log", verbose = FALSE)
    provTr <- provenance(trHalf, asList = TRUE)
    expect_false(any(grepl(
        "two modes separated", provTr[[length(provTr)]]$warnings, fixed = TRUE
    )))

    anHalf <- suppressWarnings(assessNormalization(
        exHalf, candidates = c("none", "pqn", "mdfc"), nBoot = 30L,
        seed = 1L, verbose = FALSE
    ))
    resHalf <- results(anHalf, "assessNormalization")
    expect_true(resHalf$diagnostics$symmetryByGroup$bimodalShift$detected)
    expect_match(resHalf$summary, "two modes separated", fixed = TRUE)
    mtHalf <- methodsText(anHalf)$text
    expect_match(mtHalf, "two modes separated", fixed = TRUE)

    ## Pure 4x dilution in treated must not trigger bimodal shift.
    exDil <- ex
    mDil <- as.matrix(SummarizedExperiment::assay(exDil, "raw"))
    mDil[, tr] <- mDil[, tr] * 4
    SummarizedExperiment::assay(exDil, "raw") <- mDil
    bimDil <- MastroLab:::.detectBimodalGroupShift(
        log2(mDil[, cd$sampleType == "study", drop = FALSE]),
        cd$group[cd$sampleType == "study"]
    )
    expect_false(bimDil$detected)

    ## Balanced 25% up + 25% down must not trigger bimodal shift.
    exBal <- ex
    mBal <- as.matrix(SummarizedExperiment::assay(exBal, "raw"))
    mBal[1:28, tr] <- mBal[1:28, tr] * 4
    mBal[29:56, tr] <- mBal[29:56, tr] / 4
    SummarizedExperiment::assay(exBal, "raw") <- mBal
    bimBal <- MastroLab:::.detectBimodalGroupShift(
        log2(mBal[, cd$sampleType == "study", drop = FALSE]),
        cd$group[cd$sampleType == "study"]
    )
    expect_false(bimBal$detected)
})

test_that("MDFC tailors warning and quantile/totalSum/mstus record symmetry", {
    skipIfFastTests()
    ex <- makeBalancedCohort(nFeat = 100L, nPerGrp = 8L, seed = 9103L)
    tr <- which(SummarizedExperiment::colData(ex)$group == "treated")
    m <- as.matrix(SummarizedExperiment::assay(ex, "raw"))
    m[seq_len(35L), tr] <- m[seq_len(35L), tr] * 3
    SummarizedExperiment::assay(ex, "raw") <- m

    mBox <- new.env(parent = emptyenv())
    mBox$warns <- character()
    outMdfc <- withCallingHandlers(
        normalizeSamples(ex, method = "mdfc", verbose = FALSE),
        warning = function(w) {
            mBox$warns <- c(mBox$warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    grpW <- mBox$warns[grepl("differs between the groups", mBox$warns)]
    expect_length(grpW, 1L)
    expect_match(grpW, "modal log2 quotient", fixed = TRUE)
    provMdfc <- provenance(outMdfc, asList = TRUE)
    expect_true(any(grepl(
        "differs between the groups",
        provMdfc[[length(provMdfc)]]$warnings,
        fixed = TRUE
    )))

    for (meth in c("quantile", "totalSum", "mstus")) {
        sBox <- new.env(parent = emptyenv())
        sBox$warns <- character()
        outM <- withCallingHandlers(
            normalizeSamples(ex, method = meth, verbose = FALSE),
            warning = function(w) {
                sBox$warns <- c(sBox$warns, conditionMessage(w))
                invokeRestart("muffleWarning")
            }
        )
        expect_true(any(grepl("differs between the groups", sBox$warns)))
        pRec <- provenance(outM, asList = TRUE)
        diagM <- pRec[[length(pRec)]]$diagnostics
        expect_true(is.data.frame(diagM$symmetrySummary))
        expect_gt(nrow(diagM$symmetrySummary), 0L)
    }
})

test_that("multi-mode assessNormalization checks symmetryByGroup per mode", {
    skipIfFastTests()
    ex <- makeBalancedCohort(nFeat = 100L, nPerGrp = 8L, seed = 9104L)
    SummarizedExperiment::rowData(ex)$ionMode <- rep(
        c("positive", "negative"), each = 50L
    )
    tr <- which(SummarizedExperiment::colData(ex)$group == "treated")
    m <- as.matrix(SummarizedExperiment::assay(ex, "raw"))
    ## One-sided shift only in positive mode (18 of 50 features = 36%)
    m[seq_len(18L), tr] <- m[seq_len(18L), tr] * 3
    SummarizedExperiment::assay(ex, "raw") <- m

    an <- suppressWarnings(assessNormalization(
        ex, candidates = c("none", "pqn", "median"), nBoot = 30L,
        seed = 2L, verbose = FALSE
    ))
    sbg <- results(an, "assessNormalization")$diagnostics$symmetryByGroup
    expect_true(is.list(sbg$byMode))
    expect_true(sbg$byMode$positive$strong)
    expect_false(sbg$byMode$negative$strong)
    expect_true(sbg$strong)
    expect_identical(sbg$mode, "positive")
    expect_match(methodsText(an)$text, "positive mode", fixed = TRUE)

    ## `byGroup` stands behind the arguments of 0.99.0.
    expect_identical(names(formals(plotSymmetry))[3L], "title")
    pGrp <- plotSymmetry(an, byGroup = TRUE)
    expect_error(
        plotSymmetry(an, byGroup = NA),
        class = "mastro_error_input"
    )
    expect_s3_class(pGrp, "ggplot")
    expect_match(
        gsub("\\s+", " ", pGrp$labels$subtitle),
        "group symmetry differs (positive mode)",
        fixed = TRUE
    )
    expect_true("group" %in% names(plotData(pGrp)))

    ## NA symmetryFactor renders without stat_summary non-finite warning.
    anNa <- results(an, "assessNormalization")
    anNa$plotData$symmetryData$symmetryFactor[1L] <- NA_real_
    pNa <- plotSymmetry(anNa, byGroup = TRUE)
    expect_no_warning(ggplot2::ggplot_build(pNa))

    ## Groups follow the levels of a factor column; a stored assessment
    ## holds no column and gives them in sorted order.
    grps <- sort(unique(stats::na.omit(as.character(an$group[
        an$sampleType == "study"
    ]))))
    anFac <- an
    anFac$group <- factor(an$group, levels = rev(sort(unique(an$group))))
    drawnLevels <- function(p) levels(p$data$groupFactor)
    expect_identical(drawnLevels(pGrp), grps)
    expect_identical(
        drawnLevels(plotSymmetry(anFac, byGroup = TRUE)), rev(grps)
    )
    expect_identical(
        drawnLevels(plotSymmetry(
            results(anFac, "assessNormalization"), byGroup = TRUE
        )),
        grps
    )

    exNoGrp <- ex
    SummarizedExperiment::colData(exNoGrp)$group <- NULL
    anNoGrp <- suppressWarnings(assessNormalization(
        exNoGrp, candidates = c("none", "pqn"), nBoot = 20L,
        seed = 3L, verbose = FALSE
    ))
    expect_error(
        plotSymmetry(anNoGrp, byGroup = TRUE),
        "requires stored study group labels",
        class = "mastro_error_requirement"
    )
})

test_that("assessRobustness keeps NA rankCor and exposes vibration", {
    skipIfFastTests()
    ## Undefined correlation stays NA in rankCorMatrix; weights stay finite.
    sMat <- cbind(
        P1 = c(1, 2, 3, 4, 5),
        P2 = c(1, 2, 3, 4, 6),
        P3 = rep(1, 5)
    )
    wInfo <- MastroLab:::.computePipelineWeights(sMat)
    expect_true(is.na(wInfo$rankCorMatrix["P1", "P3"]))
    expect_true(is.na(wInfo$rankCorMatrix["P2", "P3"]))
    expect_equal(wInfo$rankCorMatrix["P3", "P3"], 1)
    expect_true(all(is.finite(wInfo$weights)))
    expect_equal(sum(wInfo$weights), 1)

    ## .computeStageVariance preserves actual nLevels when ssTot <= 1e-15.
    sdZero <- data.frame(
        normalization = c("pqn", "mdfc"),
        stringsAsFactors = FALSE
    )
    svZero <- MastroLab:::.computeStageVariance(
        sdZero, cbind(P1 = c(1, 2, 3), P2 = c(1, 2, 3))
    )
    expect_identical(svZero$nLevels, 2L)
    expect_equal(svZero$eta2Percent, 0)

    ## End-to-end robustness: medianRankCor, medianJaccard, vibrationRatio.
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    ex <- suppressWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
        verbose = FALSE
    ))
    rob <- results(ex, "robustness")
    expect_equal(
        rob$medianRankCor,
        stats::median(
            rob$rankCorMatrix[upper.tri(rob$rankCorMatrix)], na.rm = TRUE
        )
    )
    expect_equal(
        rob$medianJaccard,
        stats::median(
            rob$jaccardMatrix[upper.tri(rob$jaccardMatrix)], na.rm = TRUE
        )
    )
    fs <- rob$featureSummary
    expect_true("vibrationRatio" %in% names(fs))
    okRow <- fs$status == "ok"
    expect_true(all(is.finite(fs$vibrationRatio[okRow])))
    expect_true(all(fs$vibrationRatio[okRow] >= 0))
    txt <- paste(utils::capture.output(print(rob)), collapse = "\n")
    expect_match(txt, "Effect vibration / CI width", fixed = TRUE)

    ## Zero-discovery Jaccard annotation in print()
    exNull <- makeBalancedCohort(nFeat = 50L, nPerGrp = 6L, seed = 9105L)
    exNull <- suppressWarnings(assessRobustness(
        exNull, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = "log",
        alpha = 1e-6, verbose = FALSE
    ))
    robNull <- results(exNull, "robustness")
    outNull <- paste(utils::capture.output(print(robNull)), collapse = "\n")
    expect_match(outNull, "0 significant in all pipelines", fixed = TRUE)
})
