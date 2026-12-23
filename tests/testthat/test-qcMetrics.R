test_that("RSD and D-ratio match MetaboCoreUtils and exclude blanks", {
    qcMat <- matrix(
        c(100, 105, 95, 200, 250, 150),
        nrow = 2, byrow = TRUE,
        dimnames = list(c("F1", "F2"), c("QC1", "QC2", "QC3"))
    )
    stMat <- matrix(
        c(80, 120, 140, 60, 190, 210, 205, 195),
        nrow = 2, byrow = TRUE,
        dimnames = list(c("F1", "F2"), c("S1", "S2", "S3", "S4"))
    )

    expect_equal(
        unname(MastroLab:::.calcRowRSD(qcMat, minN = 3L, robust = FALSE)),
        unname(100 * MetaboCoreUtils::rowRsd(qcMat, mad = FALSE))
    )
    expect_equal(
        unname(MastroLab:::.calcRowRSD(qcMat, minN = 3L, robust = TRUE)),
        unname(100 * MetaboCoreUtils::rowRsd(qcMat, mad = TRUE))
    )
    expect_equal(
        unname(MastroLab:::.calcDRatio(
            qcMat, stMat, minN = 3L, robust = FALSE
        )),
        unname(100 * MetaboCoreUtils::rowDratio(stMat, qcMat, mad = FALSE))
    )
    expect_equal(
        unname(MastroLab:::.calcDRatio(
            qcMat, stMat, minN = 3L, robust = TRUE
        )),
        unname(100 * MetaboCoreUtils::rowDratio(stMat, qcMat, mad = TRUE))
    )

    ## Adding a near-zero blank injection must never deflate D-ratio.
    allMat <- cbind(qcMat, stMat, BLK1 = c(0.1, 0.1))
    cd <- data.frame(
        sampleType = c(rep("pooledQC", 3), rep("study", 4), "processBlank"),
        row.names = colnames(allMat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        allMat, colData = cd, ionMode = "positive", verbose = FALSE
    )
    xQc <- qcMetrics(x, verbose = FALSE)
    expect_equal(
        unname(SummarizedExperiment::rowData(xQc)$dRatio),
        unname(100 * MetaboCoreUtils::rowDratio(stMat, qcMat, mad = FALSE))
    )
    ## F1 has low D-ratio (good biomarker); F2 has D-ratio > 100% (noisy).
    expect_lt(SummarizedExperiment::rowData(xQc)$dRatio[1L], 30)
    expect_gt(SummarizedExperiment::rowData(xQc)$dRatio[2L], 100)
    expect_identical(
        SummarizedExperiment::rowData(xQc)$flagDRatio,
        c(FALSE, TRUE)
    )
})

test_that("per-sample metrics match hand calculations", {
    ## log2 values: F1 = 1, 2, 3; F2 = 4, 4, 6; F3 = NA, 1, 1.
    ## RLA (log2 minus the feature's median over the samples): F1 -1, 0, 1;
    ## F2 0, 0, 2; F3 NA, 0, 0. Per sample: RLA median S1 = -0.5, S2 = 0,
    ## S3 = 1; RLA IQR (type 7) S1 = 0.5, S2 = 0, S3 = 1. Total signal
    ## 2 + 16 = 18, 4 + 16 + 2 = 22, 8 + 64 + 2 = 74. Median log2 2.5, 2, 3.
    ## Detection 2/3, 1, 1.
    mat <- rbind(F1 = c(2, 4, 8), F2 = c(16, 16, 64), F3 = c(NA, 2, 2))
    colnames(mat) <- c("S1", "S2", "S3")
    out <- qcMetrics(MastroExperiment(mat, verbose = FALSE), verbose = FALSE)
    cd <- SummarizedExperiment::colData(out)
    expect_equal(cd$sampleRLAMedian, c(-0.5, 0, 1))
    expect_equal(cd$sampleRLAIQR, c(0.5, 0, 1))
    expect_equal(cd$sampleTotalSignal, c(18, 22, 74))
    expect_equal(cd$sampleMedianLogIntensity, c(2.5, 2, 3))
    expect_equal(cd$sampleDetectionRate, c(2 / 3, 1, 1))
})

test_that("blank ratio and dilution correlation match hand calculations", {
    blMat <- matrix(c(NA, 0, 50, 50), nrow = 2, byrow = TRUE)
    expect_equal(MastroLab:::.calcBlankRatio(blMat, c(100, 100)), c(0, 0.5))

    dilMat <- matrix(
        c(100, 50, 25, 12.5, 50, 50, 50, 50),
        nrow = 2, byrow = TRUE
    )
    dils <- c(1.0, 0.5, 0.25, 0.125)
    cors <- MastroLab:::.calcDilutionCor(dilMat, dils)
    expect_equal(cors[1L], 1.0)
    expect_true(is.na(cors[2L]))
})

test_that("blank ratio is computed per blank type and never returns Inf", {
    ## 3 QCs, 3 study samples, 1 process blank, 2 solvent blanks.
    ## F1: process blank 1e6, solvent blanks not detected, QC median 100
    ##     -> process 1e6 / 100 = 10000, solvent 0, worst 10000 (flag).
    ## F2: no QC detects it, study median 200 is the reference
    ##     -> process 20 / 200 = 0.1; solvent median(100) / 200 = 0.5 (flag).
    ## F3: seen only in the process blank: no reference -> NA with a note.
    ## F4: clean: QC median 100, no blank detects it -> 0 and 0.
    mat <- rbind(
        F1 = c(100, 100, 100, 150, 160, 170, 1e6, NA, NA),
        F2 = c(NA, NA, NA, 200, 200, 400, 20, 100, NA),
        F3 = c(NA, NA, NA, NA, NA, NA, 50, NA, NA),
        F4 = c(100, 110, 90, 150, 160, 170, NA, NA, NA)
    )
    colnames(mat) <- c(
        "QC1", "QC2", "QC3", "S1", "S2", "S3", "PB1", "SB1", "SB2"
    )
    cd <- data.frame(
        sampleType = c(
            rep("pooledQC", 3L), rep("study", 3L), "processBlank",
            "solventBlank", "solventBlank"
        ),
        row.names = colnames(mat)
    )
    x <- qcMetrics(
        MastroExperiment(mat, colData = cd, verbose = FALSE), verbose = FALSE
    )
    rd <- SummarizedExperiment::rowData(x)
    expect_equal(rd$processBlankRatio, c(10000, 0.1, NA, 0))
    expect_equal(rd$solventBlankRatio, c(0, 0.5, NA, 0))
    expect_equal(rd$blankRatio, c(10000, 0.5, NA, 0))
    expect_false(any(is.infinite(rd$blankRatio)))
    expect_identical(rd$flagBlank, c(TRUE, TRUE, FALSE, FALSE))
    expect_match(
        rd$qcFlagReason[1L], "blankRatio 10000.00 > 0.20 (process blank)",
        fixed = TRUE
    )
    expect_match(
        rd$qcFlagReason[2L], "blankRatio 0.50 > 0.20 (solvent blank)",
        fixed = TRUE
    )
    expect_false(grepl("blankRatio", rd$qcFlagReason[3L]))
    expect_match(rd$qcNote[3L], "blank ratio not computed")
    expect_identical(rd$qcNote[c(1L, 2L, 4L)], rep("", 3L))
})

test_that("modified 80% rule rescues group-specific metabolites", {
    skipIfFastTests()
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    cd <- SummarizedExperiment::colData(ex)
    ctrlIdx <- which(cd$sampleType == "study" & cd$group == "control")
    trtIdx <- which(cd$sampleType == "study" & cd$group == "treated")
    ## Feature 1 is completely absent in controls and 100% present in treated.
    mat[1L, ctrlIdx] <- NA_real_
    mat[1L, trtIdx] <- 50000
    SummarizedExperiment::assay(ex, "raw") <- mat

    globalQc <- qcMetrics(ex, group = NULL, verbose = FALSE)
    expect_true(SummarizedExperiment::rowData(globalQc)$flagStudyDetection[1L])
    expect_false(results(globalQc, "qcMetrics")$usedGroupLabels)

    groupQc <- qcMetrics(ex, group = "group", verbose = FALSE)
    expect_false(SummarizedExperiment::rowData(groupQc)$flagStudyDetection[1L])
    expect_true(results(groupQc, "qcMetrics")$usedGroupLabels)
})

test_that("a singleton or mis-cased group cannot satisfy the 80% rule", {
    skipIfFastTests()
    ## 9 study samples: a a a a b b b b B. The feature is detected in one "b"
    ## sample and in the lone "B" sample. Usable groups: a (0/4) and b (1/4),
    ## so the best group detection rate is 0.25 < 0.80 and the feature is
    ## flagged. Counting "B" (1/1 = 1.00) would have rescued it.
    grp <- c(rep("a", 4L), rep("b", 4L), "B")
    expect_equal(
        MastroLab:::.calcMaxGroupDetection(
            matrix(c(rep(NA, 4L), 5, NA, NA, NA, 7), nrow = 1L), grp
        ),
        0.25
    )
    mat <- rbind(
        F1 = c(rep(NA, 4L), 5, NA, NA, NA, 7),
        F2 = c(10, 11, 12, 13, 14, 15, 16, 17, 18)
    )
    colnames(mat) <- paste0("S", seq_len(9L))
    x <- MastroExperiment(
        mat, colData = data.frame(group = grp, row.names = colnames(mat)),
        verbose = FALSE
    )
    wrn <- testthat::capture_warnings(
        out <- qcMetrics(x, group = "group", verbose = FALSE)
    )
    expect_length(wrn, 2L)
    expect_match(wrn[1L], "single study sample")
    expect_match(wrn[1L], "\"B\"")
    expect_match(wrn[2L], "letter case")
    expect_warning(
        expect_warning(
            qcMetrics(x, group = "group", verbose = FALSE),
            "single study sample", class = "mastro_warning_input"
        ),
        "letter case", class = "mastro_warning_input"
    )
    rd <- SummarizedExperiment::rowData(out)
    expect_equal(rd$maxGroupDetectionRate, c(0.25, 1))
    expect_identical(rd$flagStudyDetection, c(TRUE, FALSE))
    ## Both warnings are kept in the provenance record.
    prov <- provenance(out)
    logged <- prov$warnings[[nrow(prov)]]
    expect_length(logged, 2L)
    expect_match(logged[1L], "single study sample")
    expect_match(logged[2L], "letter case")
    ## Without group labels nothing is warned.
    expect_no_warning(qcMetrics(x, verbose = FALSE))
})

test_that("internal-standard deviation is computed for each ion mode", {
    skipIfFastTests()
    ex <- exampleData()
    isExp <- SingleCellExperiment::altExp(ex, "internal_standards")
    isMat <- SummarizedExperiment::assay(isExp, "raw")
    modes <- SummarizedExperiment::rowData(isExp)$ionMode
    roles <- SummarizedExperiment::colData(ex)$sampleType
    j <- which(roles == "study")[3L]
    ## One study injection loses 60% of its IS signal in negative mode only.
    isMat[modes == "negative", j] <- isMat[modes == "negative", j] * 0.4
    SummarizedExperiment::assay(isExp, "raw") <- isMat
    SingleCellExperiment::altExp(ex, "internal_standards") <- isExp

    ## Hand calculation: per standard, robust z = |log2 - median| / MAD over
    ## study and pooled-QC injections; per sample, the median z over the
    ## standards of one mode.
    idx <- which(roles %in% c("study", "pooledQC"))
    handDev <- function(mode) {
        logIs <- log2(isMat[modes == mode, idx, drop = FALSE])
        z <- abs(logIs - apply(logIs, 1L, stats::median)) /
            apply(logIs, 1L, stats::mad)
        out <- rep(NA_real_, ncol(isMat))
        out[idx] <- apply(z, 2L, stats::median)
        out
    }
    out <- qcMetrics(ex, verbose = FALSE)
    cd <- SummarizedExperiment::colData(out)
    expect_equal(cd$sampleISDeviationNegative, handDev("negative"))
    expect_equal(cd$sampleISDeviationPositive, handDev("positive"))
    expect_equal(
        cd$sampleISDeviation,
        pmax(handDev("negative"), handDev("positive"))
    )
    ## The loss is flagged, on the mode it happened in.
    expect_gt(cd$sampleISDeviationNegative[j], 3.5)
    expect_lt(cd$sampleISDeviationPositive[j], 3.5)
    expect_true(cd$flagSampleIS[j])
    expect_identical(cd$sampleISWorstMode[j], "negative")
    expect_match(
        cd$qcSampleFlagReason[j], "ISDeviation .* > 3.50 \\(negative mode\\)"
    )

    ## Standards without a recorded mode are treated as one set.
    SummarizedExperiment::rowData(isExp)$ionMode <- NULL
    oneSet <- MastroLab:::.isDeviationByMode(
        log2(isMat), rep(NA_character_, nrow(isMat)), idx, ncol(isMat)
    )
    logAll <- log2(isMat[, idx])
    zAll <- abs(logAll - apply(logAll, 1L, stats::median)) /
        apply(logAll, 1L, stats::mad)
    expect_equal(oneSet$worst[idx], unname(apply(zAll, 2L, stats::median)))
    expect_identical(ncol(oneSet$byMode), 0L)
})

test_that("samples in the QC role are not also counted as study samples", {
    skipIfFastTests()
    ex <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    cd <- SummarizedExperiment::colData(ex)
    ord <- order(cd$injectionOrder)
    ## Four repeated injections play the QC role: first and last of the run
    ## and one more in each batch, so they cover the run and both batches.
    qcIds <- colnames(ex)[ord[c(1L, 5L, 12L, 16L)]]
    expect_identical(sort(unique(cd[qcIds, "batch"])), c("B1", "B2"))
    out <- expect_no_warning(
        qcMetrics(ex, qcSamples = qcIds, verbose = FALSE)
    )
    mat <- SummarizedExperiment::assay(ex, "raw")
    stIds <- setdiff(colnames(ex), qcIds)
    ## Reference: study side = study samples that do not play the QC role.
    ## MastroLab reports NA when fewer than 3 QC or study values are observed.
    refDr <- unname(100 * MetaboCoreUtils::rowDratio(
        mat[, stIds], mat[, qcIds], mad = FALSE
    ))
    enough <- rowSums(!is.na(mat[, qcIds])) >= 3L &
        rowSums(!is.na(mat[, stIds])) >= 3L
    gotDr <- unname(SummarizedExperiment::rowData(out)$dRatio)
    expect_gt(sum(enough), 90L)
    expect_equal(gotDr[enough], refDr[enough])
    expect_true(all(is.na(gotDr[!enough])))
    expect_equal(
        unname(SummarizedExperiment::rowData(out)$studyDetectionRate),
        unname(rowMeans(!is.na(mat[, stIds])))
    )
    counts <- results(out, "qcMetrics")$roleCounts
    expect_identical(unname(counts[c("study", "pooledQC")]), c(12L, 4L))
    outCd <- SummarizedExperiment::colData(out)
    expect_true(all(is.na(outCd[qcIds, "sampleOutlierPValue"])))

    ## QC coverage: QC-role samples all in batch B1 and all early in the run
    ## leave B2 and the end of the run uncovered.
    early <- colnames(ex)[ord[1:4]]
    wrn <- testthat::capture_warnings(
        bad <- qcMetrics(ex, qcSamples = early, verbose = FALSE)
    )
    expect_length(wrn, 2L)
    expect_match(wrn[1L], "B2")
    expect_match(wrn[2L], "12 study sample")
    expect_warning(
        expect_warning(
            qcMetrics(ex, qcSamples = early, verbose = FALSE),
            "no QC-role sample", class = "mastro_warning_requirement"
        ),
        "after the last", class = "mastro_warning_requirement"
    )
    prov <- provenance(bad)
    expect_length(prov$warnings[[nrow(prov)]], 2L)
})

test_that("reasons and flagged() name the statistic that was used", {
    ## 5 QCs at 60, 80, 100, 120, 140: mean 100, SD 31.62 -> RSD 31.6%;
    ## median 100, MAD 1.4826 * 20 = 29.65 -> robust RSD 29.7%.
    ## Study samples 50 ... 450: SD 158.1, MAD 1.4826 * 100 = 148.26
    ## -> D-ratio 20.0%, robust D-ratio 20.0%.
    mat <- rbind(F1 = c(60, 80, 100, 120, 140, 50, 150, 250, 350, 450))
    mat <- rbind(mat, F2 = c(100, 101, 100, 99, 100, 50, 150, 250, 350, 450))
    colnames(mat) <- c(paste0("QC", 1:5), paste0("S", 1:5))
    cd <- data.frame(
        sampleType = rep(c("pooledQC", "study"), each = 5L),
        row.names = colnames(mat)
    )
    x <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    rob <- qcMetrics(x, robust = TRUE, maxRSD = 25, verbose = FALSE)
    rd <- SummarizedExperiment::rowData(rob)
    expect_equal(rd$qcRobustRSD[1L], 100 * 1.4826 * 20 / 100)
    expect_equal(rd$qcRSD[1L], 100 * stats::sd(mat[1L, 1:5]) / 100)
    expect_identical(rd$qcFlagReason[1L], "qcRobustRSD 29.7% > 25.0%")
    fl <- flagged(rob, "features")
    expect_true(all(c("qcRobustRSD", "robustDRatio") %in% colnames(fl)))
    expect_false(any(c("qcRSD", "dRatio") %in% colnames(fl)))
    expect_equal(fl$qcRobustRSD, rd$qcRobustRSD[1L])
    summ <- results(rob, "qcMetrics")$featureSummary
    expect_identical(
        summ$statistic[summ$rule %in% c("qcRSD", "dRatio")],
        c("qcRobustRSD", "robustDRatio")
    )

    par <- qcMetrics(x, maxRSD = 25, verbose = FALSE)
    expect_identical(
        SummarizedExperiment::rowData(par)$qcFlagReason[1L],
        "qcRSD 31.6% > 25.0%"
    )
    flPar <- flagged(par, "features")
    expect_true(all(c("qcRSD", "dRatio") %in% colnames(flPar)))
    expect_false("qcRobustRSD" %in% colnames(flPar))
})

test_that("QC metrics are stored per batch and per feature", {
    skipIfFastTests()
    ## Two batches, each with 3 QCs and 3 study samples.
    ## F1: B1 QCs 100, 110, 90 -> SD 10 / mean 100 = 10%; B1 study 80, 100,
    ##     120 -> SD 20, D-ratio 100 * 10 / 20 = 50%.
    ##     B2 QCs 100, 150, 50 -> SD 50 / mean 100 = 50%; B2 study 60, 100,
    ##     140 -> SD 40, D-ratio 125%. Worst batch RSD = 50%.
    ## F2: B1 QCs 10, NA, 30 -> detection 2/3, RSD not assessable (< 3
    ##     values); B2 QCs 20, 20, 20 -> RSD 0%. Worst assessable = 0%.
    mat <- rbind(
        F1 = c(100, 110, 90, 80, 100, 120, 100, 150, 50, 60, 100, 140),
        F2 = c(10, NA, 30, 5, 6, 7, 20, 20, 20, 5, 6, 7)
    )
    colnames(mat) <- c(
        paste0("QCa", 1:3), paste0("Sa", 1:3),
        paste0("QCb", 1:3), paste0("Sb", 1:3)
    )
    cd <- data.frame(
        sampleType = rep(rep(c("pooledQC", "study"), each = 3L), 2L),
        batch = rep(c("B1", "B2"), each = 6L),
        row.names = colnames(mat)
    )
    x <- qcMetrics(
        MastroExperiment(mat, colData = cd, verbose = FALSE), verbose = FALSE
    )
    byBatch <- results(x, "qcMetricsByBatch")
    expect_identical(byBatch$featureId, c("F1", "F2", "F1", "F2"))
    expect_identical(byBatch$batch, c("B1", "B1", "B2", "B2"))
    expect_identical(byBatch$nQC, rep(3L, 4L))
    expect_equal(byBatch$qcDetectionRate, c(1, 2 / 3, 1, 1))
    expect_equal(byBatch$qcRSD, c(10, NA, 50, 0))
    expect_equal(byBatch$dRatio[c(1L, 3L)], c(50, 125))
    rd <- SummarizedExperiment::rowData(x)
    expect_equal(rd$worstBatchQCRSD, c(50, 0))
    ## The per-batch values raise no flag of their own.
    expect_false(
        any(grepl("Batch", colnames(rd)) & grepl("^flag", colnames(rd)))
    )
    expect_identical(
        results(x, "qcMetrics")$featureSummary$rule,
        c(
            "qcRSD", "dRatio", "qcDetection", "studyDetection",
            "blankRatio", "dilutionCor", "anyFeatureRule"
        )
    )

    ## Without a batch column the table is empty and the column is NA.
    cd$batch <- NULL
    y <- qcMetrics(
        MastroExperiment(mat, colData = cd, verbose = FALSE), verbose = FALSE
    )
    expect_identical(nrow(results(y, "qcMetricsByBatch")), 0L)
    expect_true(all(is.na(SummarizedExperiment::rowData(y)$worstBatchQCRSD)))
})

test_that("qcMetrics adds one provenance record and excludes nothing", {
    skipIfFastTests()
    ex <- exampleData()
    before <- nrow(provenance(ex))
    out <- qcMetrics(ex, verbose = FALSE)
    expect_identical(nrow(provenance(out)), before + 1L)
    expect_identical(provenance(out)$verb[before + 1L], "qcMetrics")
    ## Flags are raised, yet nothing is excluded and the data are untouched.
    expect_gt(sum(SummarizedExperiment::rowData(out)$qcFlagged), 0L)
    expect_true(all(MastroLab:::.activeFeatures(out)))
    expect_true(all(MastroLab:::.activeSamples(out)))
    expect_identical(
        SummarizedExperiment::assay(out, "raw"),
        SummarizedExperiment::assay(ex, "raw")
    )

    ## Excluded entries are ignored: metrics of the others equal the metrics
    ## computed on an object from which those entries were deleted.
    cd <- SummarizedExperiment::colData(ex)
    dropS <- colnames(ex)[which(cd$sampleType == "study")[1:2]]
    dropF <- rownames(ex)[c(3L, 7L)]
    marked <- filterSamples(
        filterFeatures(
            ex, useQCFlags = FALSE, exclude = dropF, verbose = FALSE
        ),
        useQCFlags = FALSE, exclude = dropS, verbose = FALSE
    )
    got <- qcMetrics(marked, verbose = FALSE)
    ref <- qcMetrics(
        ex[!rownames(ex) %in% dropF, !colnames(ex) %in% dropS],
        verbose = FALSE
    )
    keepF <- !rownames(ex) %in% dropF
    keepS <- !colnames(ex) %in% dropS
    for (col in c("qcRSD", "dRatio", "studyDetectionRate", "blankRatio")) {
        expect_equal(
            SummarizedExperiment::rowData(got)[[col]][keepF],
            SummarizedExperiment::rowData(ref)[[col]]
        )
    }
    for (col in c("sampleDetectionRate", "sampleOutlierPValue")) {
        expect_equal(
            SummarizedExperiment::colData(got)[[col]][keepS],
            SummarizedExperiment::colData(ref)[[col]]
        )
    }
    expect_true(all(is.na(SummarizedExperiment::rowData(got)$qcRSD[!keepF])))
    expect_false(any(SummarizedExperiment::rowData(got)$qcFlagged[!keepF]))
    expect_true(all(
        is.na(SummarizedExperiment::colData(got)$sampleDetectionRate[!keepS])
    ))
})

test_that("a zero kept as a measured value is not a detection", {
    ## Zeros declared as measured values at import (missingAs = "NA").
    ## F1 is 0 everywhere: detected nowhere. F2: QCs 10, 0, 12 -> 2/3;
    ## study 5, 0, 0, 7 -> 2/4. F3 is positive everywhere.
    mat <- rbind(
        F1 = c(0, 0, 0, 0, 0, 0, 0),
        F2 = c(10, 0, 12, 5, 0, 0, 7),
        F3 = c(100, 110, 90, 80, 64, 120, 95)
    )
    colnames(mat) <- c("QC1", "QC2", "QC3", "S1", "S2", "S3", "S4")
    cd <- data.frame(
        sampleType = c(rep("pooledQC", 3L), rep("study", 4L)),
        group = c(NA, NA, NA, "a", "a", "b", "b"),
        row.names = colnames(mat)
    )
    x <- MastroExperiment(mat, colData = cd, missingAs = "NA", verbose = FALSE)
    out <- qcMetrics(x, group = "group", verbose = FALSE)
    rd <- SummarizedExperiment::rowData(out)
    expect_equal(rd$qcDetectionRate, c(0, 2 / 3, 1))
    expect_equal(rd$studyDetectionRate, c(0, 0.5, 1))
    expect_equal(rd$maxGroupDetectionRate, c(0, 0.5, 1))
    expect_true(rd$flagQCDetection[1L])
    expect_true(rd$flagStudyDetection[1L])
    ## Sample side: the detection rate counts exactly the values the
    ## log-based metrics can use. S2 has one positive value (F3 = 64).
    outCd <- SummarizedExperiment::colData(out)
    expect_equal(outCd["S2", "sampleDetectionRate"], 1 / 3)
    expect_equal(outCd["S2", "sampleMedianLogIntensity"], log2(64))
    expect_equal(
        outCd$sampleDetectionRate, unname(colMeans(mat > 0))
    )
})

test_that("sample outlier check flags a failed and an under-injected run", {
    skipIfFastTests()
    cleanSim <- simulateMetabolomics(
        nFeatures = 80, nSamplesPerGroup = 12,
        mnarRate = 0.01, marRate = 0.01,
        seed = 42, verbose = FALSE
    )
    cleanSim <- qcMetrics(cleanSim, verbose = FALSE)
    cdClean <- SummarizedExperiment::colData(cleanSim)
    expect_identical(sum(cdClean$flagSampleOutlier), 0L)

    ## Plant a failed study injection (85% dropout + 30-fold signal collapse).
    badSim <- simulateMetabolomics(
        nFeatures = 80, nSamplesPerGroup = 12,
        mnarRate = 0.01, marRate = 0.01,
        seed = 42, verbose = FALSE
    )
    rawM <- SummarizedExperiment::assay(badSim, "raw")
    stFirst <- which(
        SummarizedExperiment::colData(badSim)$sampleType == "study"
    )[1L]
    rawM[1:68, stFirst] <- NA_real_
    rawM[69:80, stFirst] <- rawM[69:80, stFirst] / 30
    SummarizedExperiment::assay(badSim, "raw") <- rawM

    badSim <- qcMetrics(badSim, verbose = FALSE)
    cdBad <- SummarizedExperiment::colData(badSim)
    expect_true(cdBad$qcSampleFlagged[stFirst])
    expect_true(cdBad$flagSampleDetection[stFirst])
    expect_true(cdBad$flagSampleOutlier[stFirst])
    expect_lt(cdBad$sampleOutlierPValue[stFirst], 0.001)
    expect_match(cdBad$qcSampleFlagReason[stFirst], "outlierP")
    expect_equal(nrow(flagged(badSim, "samples")), sum(cdBad$qcSampleFlagged))

    ## Power: a 3.3-fold under-injected study sample, which a
    ## correlation check misses, is flagged in most of 20 simulated runs.
    hit <- vapply(seq_len(20L), function(seed) {
        sim <- simulateMetabolomics(
            nFeatures = 110, nSamplesPerGroup = 12, seed = seed
        )
        mat <- SummarizedExperiment::assay(sim, "raw")
        j <- which(SummarizedExperiment::colData(sim)$sampleType == "study")[5L]
        mat[, j] <- mat[, j] / 3.3
        SummarizedExperiment::assay(sim, "raw") <- mat
        SummarizedExperiment::colData(
            qcMetrics(sim, verbose = FALSE)
        )$flagSampleOutlier[j]
    }, logical(1))
    expect_gte(mean(hit), 0.8)
})

test_that("the sample outlier p-value over-flags as much as documented", {
    skipIfFastTests()
    ## Null calibration: the distance is referred to chi-square(k) although
    ## mean and covariance are estimated (on a trimmed subset), so the p-value
    ## is approximate. This test pins the false-flag rates quoted in
    ## ?qcMetrics (iid Gaussian summaries, k = 4; alpha 0.001: about 2.0% of
    ## samples at n = 16, 0.3% at n = 40, 0.1% at n = 100; alpha 0.01: about
    ## 2.8%, 0.8% and 0.7%). Nominal rates (0.1%, 1%) fail the n = 16 bounds.
    nullRate <- function(n, nSets, alpha) {
        pv <- unlist(lapply(seq_len(nSets), function(i) {
            sums <- withr::with_seed(
                7000L + i, matrix(stats::rnorm(n * 4L), nrow = n)
            )
            MastroLab:::.calcSampleOutlierDist(sums)$pval
        }))
        vapply(alpha, function(a) mean(pv < a), numeric(1))
    }
    r16 <- nullRate(16L, 1500L, c(0.001, 0.01))
    expect_gt(r16[1L], 0.014)
    expect_lt(r16[1L], 0.026)
    expect_gt(r16[2L], 0.024)
    expect_lt(r16[2L], 0.036)
    r100 <- nullRate(100L, 300L, c(0.001, 0.01))
    expect_lt(r100[1L], 0.003)
    expect_lt(r100[2L], 0.0085)

    r40 <- nullRate(40L, 5000L, c(0.001, 0.01))
    expect_gt(r40[1L], 0.002)
    expect_lt(r40[1L], 0.004)
    expect_lt(r40[2L], 0.0095)
    ## Clean simulated datasets of exampleData() size (16 study samples),
    ## through qcMetrics() at the stored default alpha (0.001).
    flags <- unlist(lapply(seq_len(600L), function(seed) {
        sim <- simulateMetabolomics(
            nFeatures = 110L, nSamplesPerGroup = 8L, qcEvery = 4L,
            nInternalStandards = 0L, seed = seed
        )
        out <- qcMetrics(sim, verbose = FALSE)
        expect_identical(
            results(out, "qcMetrics")$thresholds$outlierAlpha, 0.001
        )
        cd <- SummarizedExperiment::colData(out)
        cd$flagSampleOutlier[cd$sampleType == "study"]
    }))
    expect_gt(mean(flags), 0.014)
    expect_lt(mean(flags), 0.028)
})

test_that("clean runs are flagged at the documented rate at the stored alpha", {
    ## Null false-flag rate through qcMetrics(): 200 clean simulated runs of
    ## exampleData() size (16 study samples, no outlier planted), with a
    ## non-default outlierAlpha = 0.01 stored. ?qcMetrics documents about 3%
    ## of clean samples flagged at 0.01 with 16 study samples; a calibrated
    ## p-value would flag about 1% (32 of 3200), below the lower bound.
    ## Fast tier: the first run checks that the stored alpha is the one given
    ## and that the flag is that alpha applied to the stored p-value; the
    ## rate over 200 runs is the full tier (the worker's rates at n = 16 are
    ## checked in the fast part of the test above).
    nRuns <- if (isFullTests()) 200L else 1L
    runs <- lapply(seq_len(nRuns), function(seed) {
        sim <- simulateMetabolomics(
            nFeatures = 110L, nSamplesPerGroup = 8L, qcEvery = 4L,
            nInternalStandards = 0L, seed = 100L + seed
        )
        out <- qcMetrics(sim, outlierAlpha = 0.01, verbose = FALSE)
        cd <- SummarizedExperiment::colData(out)
        st <- cd$sampleType == "study"
        list(
            alpha = results(out, "qcMetrics")$thresholds$outlierAlpha,
            p = cd$sampleOutlierPValue[st], flag = cd$flagSampleOutlier[st]
        )
    })
    alpha <- unique(vapply(runs, function(r) r$alpha, numeric(1)))
    expect_identical(alpha, 0.01)
    pv <- unlist(lapply(runs, function(r) r$p))
    flags <- unlist(lapply(runs, function(r) r$flag))
    expect_false(anyNA(pv))
    ## The flag is the stored alpha applied to the stored p-value.
    expect_identical(flags, pv < alpha)
    skipIfFastTests()
    expect_gt(mean(flags), 0.02)
    expect_lt(mean(flags), 0.05)
})

test_that("a sample without usable summaries gets no outlier p-value", {
    skipIfFastTests()
    ## Property: a sample whose summaries cannot be computed is left out of
    ## the fit and does not change the distances of the others.
    sums <- withr::with_seed(11L, matrix(stats::rnorm(12L * 4L), nrow = 12L))
    withNA <- rbind(sums[1:5, ], c(0, NA, NA, 0), sums[6:12, ])
    ref <- MastroLab:::.calcSampleOutlierDist(sums)
    got <- MastroLab:::.calcSampleOutlierDist(withNA)
    expect_true(is.na(got$pval[6L]))
    expect_true(is.na(got$dist[6L]))
    expect_equal(got$pval[-6L], ref$pval)

    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    j <- which(SummarizedExperiment::colData(ex)$sampleType == "study")[3L]
    mat[, j] <- NA_real_
    SummarizedExperiment::assay(ex, "raw") <- mat
    cd <- SummarizedExperiment::colData(qcMetrics(ex, verbose = FALSE))
    expect_true(is.na(cd$sampleOutlierPValue[j]))
    expect_false(cd$flagSampleOutlier[j])
    expect_true(cd$flagSampleDetection[j])
    expect_match(cd$qcSampleNote[j], "outlier")
    expect_identical(unique(cd$qcSampleNote[-j]), "")
})

test_that("with 2 QCs the message says what is and is not computed", {
    skipIfFastTests()
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    keep <- cd$sampleType != "pooledQC" |
        colnames(ex) %in% colnames(ex)[cd$sampleType == "pooledQC"][1:2]
    two <- ex[, keep]
    msgs <- testthat::capture_messages(out <- qcMetrics(two))
    txt <- paste(msgs, collapse = " ")
    expect_match(txt, "2 active QC")
    expect_false(grepl("qcDetectionRate.*set to NA", txt))
    rd <- SummarizedExperiment::rowData(out)
    ## RSD and D-ratio need 3 QCs; the detection rate is what was measured.
    expect_true(all(is.na(rd$qcRSD)))
    expect_true(all(is.na(rd$dRatio)))
    expect_false(anyNA(rd$qcDetectionRate))
    expect_false(any(rd$flagQCDetection))
})

test_that("qcMetrics works without QCs/IS and respects layer scale rules", {
    skipIfFastTests()
    noQc <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    noQc <- qcMetrics(noQc, robust = TRUE, verbose = FALSE)
    rd <- SummarizedExperiment::rowData(noQc)
    expect_true(all(is.na(rd$qcRSD)))
    expect_true(all(is.na(rd$dRatio)))
    expect_false(any(is.na(rd$studyDetectionRate)))
    expect_identical(nrow(results(noQc, "qcMetrics")$internalStandards), 0L)

    ## Stepping back past a log layer works automatically when from = NULL,
    ## while explicit from = 'logLayer' throws mastro_error_order.
    ex <- exampleData()
    SummarizedExperiment::assay(ex, "logLayer") <-
        log2(SummarizedExperiment::assay(ex, "raw"))
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(ex, "internal_standards"), "raw"
    )
    ex <- declareLayer(
        ex, "logLayer", scale = "log", steps = "transformed",
        isValues = log2(isRaw), verbose = FALSE
    )
    exAuto <- qcMetrics(ex, verbose = FALSE)
    expect_identical(results(exAuto, "qcMetrics")$layer, "raw")
    expect_error(
        qcMetrics(ex, from = "logLayer"),
        class = "mastro_error_order"
    )
    expect_error(
        qcMetrics(ex, maxRSD = -5),
        class = "mastro_error_input"
    )
    expect_error(
        flagged(exampleData()),
        class = "mastro_error_input"
    )
})

test_that("a blank above the limit of quantification is not a clean blank", {
    role <- rep(c("study", "qc", "processBlank", "solventBlank"), c(3, 3, 2, 1))
    mat <- matrix(100, 4L, 9L)
    mat[, 7:9] <- NA
    mat[3L, 7L] <- 10
    mat[4L, 9L] <- 50
    status <- ifelse(is.na(mat), "notDetected", "measured")
    status[c(1L, 4L), 7:8] <- "aboveLOQ"
    masks <- list(
        actFeat = rep(TRUE, 4L), qc = role == "qc", study = role == "study",
        blank = role %in% c("processBlank", "solventBlank"),
        processBlank = role == "processBlank",
        solventBlank = role == "solventBlank"
    )
    res <- MastroLab:::.blankQCMetrics(mat, status, masks, limit = 0.2)
    expect_equal(res$processBlankRatio, c(NA, 0, 0.1, NA))
    expect_equal(res$solventBlankRatio, c(0, 0, 0, 0.5))
    expect_equal(res$blankRatio, c(NA, 0, 0.1, 0.5))
    expect_match(res$note[1L], "blank above the limit of quantification")
    expect_identical(res$note[2:4], rep("", 3L))
})
