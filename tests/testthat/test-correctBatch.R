test_that("correctBatch aligns batch shifts and guards label protection", {
    skipIfFastTests()
    ## Hand-computed 2-batch shift: Batch 2 QCs are 4x Batch 1 QCs.
    ## Equal-batch-weighted geometric mean of medians = sqrt(100 * 400) = 200.
    ## Batch 1 scaled by 200/100 = 2.0; Batch 2 scaled by 200/400 = 0.5.
    ## Both batches' QCs align at 200.
    mat <- cbind(
        QC1 = c(100, 50), S1 = c(120, 60), QC2 = c(100, 50),
        QC3 = c(400, 200), S2 = c(480, 240), QC4 = c(400, 200)
    )
    rownames(mat) <- c("M1", "M2")
    batches <- c("B1", "B1", "B1", "B2", "B2", "B2")
    qcIdx <- c(1L, 3L, 4L, 6L)

    res <- MastroLab:::.batchRatio(mat, fitOn = qcIdx, batchVec = batches)
    expect_equal(unname(res$values["M1", c("QC1", "QC3")]), c(200, 200))
    expect_equal(unname(res$values["M1", c("S1", "S2")]), c(240, 240))
    resEvenLog <- MastroLab:::.batchRatioLog(
        log2(mat), fitOn = qcIdx, batchVec = batches
    )
    expect_equal(2^resEvenLog$values, res$values, tolerance = 1e-10)

    ## Exact log-scale equivalence on odd QC count (single-element median).
    matOdd <- cbind(mat, QC5 = c(400, 200))
    batchesOdd <- c(batches, "B2")
    qcOdd <- c(1L, 3L, 4L, 6L, 7L)
    resOdd <- MastroLab:::.batchRatio(
        matOdd, fitOn = qcOdd, batchVec = batchesOdd
    )
    resLog <- MastroLab:::.batchRatioLog(
        log2(matOdd), fitOn = qcOdd, batchVec = batchesOdd
    )
    expect_equal(2^resLog$values, resOdd$values, tolerance = 1e-10)

    ## Verb contract checks on exampleData.
    ex <- exampleData()
    expect_error(correctBatch(ex), class = "mastro_error_input")

    bRat <- correctBatch(ex, method = "batchRatio", verbose = FALSE)
    expect_s4_class(bRat, "MastroExperiment")
    expect_s4_class(
        correctBatch(ex, method = "none", verbose = FALSE),
        "MastroExperiment"
    )

    ## limmaBatch refuses linear data, runs on log data, and warns and stamps
    ## usedLabels = TRUE when biological `group` is protected.
    expect_error(
        correctBatch(ex, method = "limmaBatch", verbose = FALSE),
        class = "mastro_error_order"
    )
    exLog <- transformValues(ex, method = "log", verbose = FALSE)
    bLimFree <- correctBatch(exLog, method = "limmaBatch", verbose = FALSE)
    expect_false(
        layers(bLimFree)$usesLabels[layers(bLimFree)$name == "batchCorrected"]
    )
    expect_warning(
        bLimGrp <- correctBatch(
            exLog, method = "limmaBatch", group = "group",
            name = "limmaProtected", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    expect_true(
        layers(bLimGrp)$usesLabels[layers(bLimGrp)$name == "limmaProtected"]
    )

    ## QC-free cohort can run batchRatio with explicit fitOn = "study".
    noQC <- exampleData(includeQCs = FALSE)
    expect_error(
        correctBatch(noQC, method = "batchRatio", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    bStudy <- correctBatch(
        noQC, method = "batchRatio", fitOn = "study", verbose = FALSE
    )
    expect_s4_class(bStudy, "MastroExperiment")

    ## Complete-matrix requirement for combat/ruvIS/ruvQC catches NAs first.
    expect_error(
        correctBatch(exLog, method = "combat", verbose = FALSE),
        class = "mastro_error_assumption"
    )

    ## Reference-material anchor (`fitOn = "reference"`) checks presence first.
    expect_error(
        correctBatch(
            ex, method = "batchRatio", fitOn = "reference", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    exRef <- ex
    st <- as.character(SummarizedExperiment::colData(exRef)$sampleType)
    qcPos <- which(st == "pooledQC")
    st[qcPos[c(1L, length(qcPos))]] <- "reference"
    SummarizedExperiment::colData(exRef)$sampleType <- st
    bRef <- correctBatch(
        exRef, method = "batchRatio", fitOn = "reference", verbose = FALSE
    )
    expect_s4_class(bRef, "MastroExperiment")
})

test_that("optional batch backends satisfy contracts on complete log data", {
    skipIfFastTests()
    ## 40 features, 20 per ion mode: batch methods run on each mode, and
    ## EigenMS needs at least 15 features in a mode.
    tiny <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 5L, nBatches = 2L,
        qcEvery = 3L, includeBlanks = FALSE, includeDilutionSeries = FALSE,
        batchShiftSD = 0.8, mnarRate = 0, marRate = 0,
        nInternalStandards = 4L, seed = 31L
    )
    tinyLog <- transformValues(tiny, method = "log", verbose = FALSE)

    if (requireNamespace("sva", quietly = TRUE)) {
        bCb <- suppressMessages(
            correctBatch(tinyLog, method = "combat", verbose = FALSE)
        )
        expect_s4_class(bCb, "MastroExperiment")
        expect_warning(
            bCbGrp <- suppressMessages(correctBatch(
                tinyLog, method = "combat", group = "group",
                name = "cbGrp", verbose = FALSE
            )),
            class = "mastro_warning_assumption"
        )
        expect_true(layers(bCbGrp)$usesLabels[layers(bCbGrp)$name == "cbGrp"])
    }
    if (requireNamespace("ruv", quietly = TRUE)) {
        bRuvIS <- correctBatch(
            tinyLog, method = "ruvIS", k = 1L, verbose = FALSE
        )
        expect_s4_class(bRuvIS, "MastroExperiment")
        expect_error(
            correctBatch(tinyLog, method = "ruvIS", k = 10L, verbose = FALSE),
            class = "mastro_error_requirement"
        )
        bRuvQC <- correctBatch(
            tinyLog, method = "ruvQC", k = 1L, verbose = FALSE
        )
        expect_s4_class(bRuvQC, "MastroExperiment")
        expect_error(
            correctBatch(tinyLog, method = "ruvQC", k = 50L, verbose = FALSE),
            class = "mastro_error_requirement"
        )
    }
    if (requireNamespace("ProteoMM", quietly = TRUE)) {
        bEig <- suppressMessages(suppressWarnings(
            correctBatch(
                tinyLog, method = "eigenMS", group = "group", verbose = FALSE
            )
        ))
        expect_s4_class(bEig, "MastroExperiment")
        expect_true(
            layers(bEig)$usesLabels[layers(bEig)$name == "batchCorrected"]
        )
    }
})

## Complete log2 matrix of 20 features x 20 samples in two batches: per batch
## 6 study samples (3 per group), 3 pooled QCs and 1 blank (3 log2 lower), with
## a per-feature shift between the batches.
makeBatchRun <- function() {
    withr::local_seed(41L)
    nF <- 20L
    roles <- rep(c(
        "pooledQC", "study", "study", "study", "pooledQC", "processBlank",
        "study", "study", "study", "pooledQC"
    ), times = 2L)
    batchVec <- rep(c("B1", "B2"), each = 10L)
    groupVec <- rep(NA_character_, 20L)
    groupVec[roles == "study"] <- rep(c("ctrl", "case"), times = 6L)
    logMat <- matrix(stats::rnorm(nF, 12, 1), nF, 20L) +
        matrix(stats::rnorm(nF * 20L, 0, 0.2), nF)
    logMat[, batchVec == "B2"] <- logMat[, batchVec == "B2"] +
        stats::rnorm(nF, 0, 0.6)
    logMat[, roles == "processBlank"] <- logMat[, roles == "processBlank"] - 3
    dimnames(logMat) <- list(
        sprintf("M%02d", seq_len(nF)), sprintf("X%02d", seq_len(20L))
    )
    list(
        values = logMat, roles = roles, batchVec = batchVec,
        groupVec = groupVec, qcIdx = which(roles == "pooledQC")
    )
}

test_that("batch wrappers equal their backends on data with blanks", {
    skipIfFastTests()
    run <- makeBatchRun()
    limmaRes <- MastroLab:::.batchLimma(run$values, batchVec = run$batchVec)
    expect_equal(
        limmaRes$values,
        limma::removeBatchEffect(run$values, batch = run$batchVec),
        ignore_attr = TRUE
    )
    if (requireNamespace("sva", quietly = TRUE)) {
        combatRes <- suppressMessages(
            MastroLab:::.batchCombat(run$values, batchVec = run$batchVec)
        )
        direct <- suppressMessages(sva::ComBat(
            dat = run$values, batch = as.factor(run$batchVec)
        ))
        expect_equal(combatRes$values, direct, ignore_attr = TRUE)
    }
    if (requireNamespace("ruv", quietly = TRUE)) {
        ruvRes <- MastroLab:::.batchRuvQC(
            run$values, fitOn = run$qcIdx, k = 1L
        )
        ids <- paste0("s", seq_len(20L))
        ids[run$qcIdx] <- "pool"
        direct <- ruv::RUVIII(
            Y = t(run$values), M = ruv::replicate.matrix(ids),
            ctl = seq_len(20L), k = 1L
        )
        expect_equal(ruvRes$values, t(direct), ignore_attr = TRUE)
    }
})

test_that("ruvIS is MastroLab's own RUV-2 and equals ruv::RUV2", {
    run <- makeBatchRun()
    isVals <- run$values[1:4, ] + 1
    rownames(isVals) <- paste0("IS", 1:4)
    res <- MastroLab:::.batchRuvIS(
        run$values[5:20, ], k = 1L, isValues = isVals
    )
    ## By hand: W = first left singular vector of the centered standards;
    ## result = Y - W (W'W)^-1 W'Y.
    yMat <- t(run$values[5:20, ])
    w <- svd(scale(t(isVals), scale = FALSE), nu = 1L, nv = 0L)$u
    byHand <- yMat - w %*% solve(crossprod(w), crossprod(w, yMat))
    expect_equal(res$values, t(byHand), ignore_attr = TRUE)
    ## The method is registered without a backend package.
    expect_length(MastroLab:::.method("batch", "ruvIS")$package, 0L)

    skip_if_not_installed("ruv")
    yAll <- t(rbind(run$values[5:20, ], isVals))
    ctl <- c(rep(FALSE, 16L), rep(TRUE, 4L))
    ruv2 <- ruv::RUV2(
        Y = yAll, X = matrix(seq_len(20L), ncol = 1L), ctl = ctl, k = 1L,
        Z = 1, do_projectionplot = FALSE
    )
    wRuv <- ruv2$W
    viaRuv <- yAll - wRuv %*% solve(
        crossprod(wRuv), crossprod(wRuv, scale(yAll, scale = FALSE))
    )
    expect_equal(res$values, t(viaRuv[, !ctl]), ignore_attr = TRUE)
})

test_that("batchRatio refuses batches without anchors", {
    run <- makeBatchRun()
    ## Anchors only in batch B1: batch B2 has no anchor and must be refused.
    expect_error(
        MastroLab:::.batchRatioLog(
            run$values, fitOn = run$qcIdx[1:3], batchVec = run$batchVec
        ),
        class = "mastro_error_requirement"
    )
    expect_error(
        MastroLab:::.batchRatio(
            2^run$values, fitOn = run$qcIdx[1:3], batchVec = run$batchVec
        ),
        class = "mastro_error_requirement"
    )
    ## The log form is invariant to log base: it only subtracts
    ## differences of log values.
    linear <- MastroLab:::.batchRatio(
        2^run$values, fitOn = run$qcIdx, batchVec = run$batchVec
    )$values
    for (base in c(2, 10, exp(1))) {
        logRes <- MastroLab:::.batchRatioLog(
            log(2^run$values, base), fitOn = run$qcIdx,
            batchVec = run$batchVec
        )$values
        expect_equal(base^logRes, linear, info = paste("base", base))
    }
    ## Hand calculation for M01: the median of the QCs is learned in each
    ## batch, their mean is the target, and each batch is shifted by its
    ## median minus the target; non-anchor samples do not enter.
    resLog <- MastroLab:::.batchRatioLog(
        run$values, fitOn = run$qcIdx, batchVec = run$batchVec
    )
    med1 <- stats::median(run$values["M01", run$qcIdx[1:3]])
    med2 <- stats::median(run$values["M01", run$qcIdx[4:6]])
    shift <- c(med1, med2) - mean(c(med1, med2))
    expect_equal(
        unname(resLog$values["M01", ]),
        unname(run$values["M01", ] - rep(shift, each = 10L))
    )
    pert <- run$values
    pert[, -run$qcIdx] <- pert[, -run$qcIdx] + 2
    resPert <- MastroLab:::.batchRatioLog(
        pert, fitOn = run$qcIdx, batchVec = run$batchVec
    )
    expect_equal(resPert$values - pert, resLog$values - run$values)
})

test_that("correctBatch warns about batch-group confounding", {
    skipIfFastTests()
    ## Batch B1 holds every control, batch B2 every case: fully confounded.
    run <- makeBatchRun()
    grp <- run$groupVec
    grp[run$roles == "study"] <- rep(c("ctrl", "case"), each = 6L)
    cd <- data.frame(
        sampleType = run$roles, batch = run$batchVec, group = grp,
        row.names = colnames(run$values)
    )
    obj <- MastroExperiment(
        assays = list(logged = run$values), colData = cd, scale = "log",
        verbose = FALSE
    )
    expect_warning(
        res <- correctBatch(obj, method = "limmaBatch", verbose = FALSE),
        class = "mastro_warning_assumption"
    )
    ## The correction still runs, and the warning is in the provenance.
    expect_true("batchCorrected" %in% SummarizedExperiment::assayNames(res))
    lastStep <- provenance(res)
    stepWarnings <- unlist(lastStep$warnings[nrow(lastStep)])
    ## Recorded once in step provenance warnings.
    expect_identical(sum(grepl("confounded", stepWarnings)), 1L)
    expect_warning(
        correctBatch(
            obj, method = "batchRatio", fitOn = "study", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    ## Anchored on pooled QCs the group effect is not touched: no warning.
    expect_no_warning(
        correctBatch(obj, method = "batchRatio", verbose = FALSE)
    )
    ## A balanced design does not warn either.
    cd$group <- run$groupVec
    balanced <- MastroExperiment(
        assays = list(logged = run$values), colData = cd, scale = "log",
        verbose = FALSE
    )
    expect_no_warning(
        correctBatch(balanced, method = "limmaBatch", verbose = FALSE)
    )
})

test_that("combat refuses a set with one feature as a requirement", {
    skip_if_not_installed("sva")
    ## ComBat pools across features: an ion mode with a single feature is
    ## refused as an unmet requirement, not as a zero-variance problem.
    run <- makeBatchRun()
    expect_error(
        MastroLab:::.batchCombat(
            run$values[1L, , drop = FALSE], batchVec = run$batchVec
        ),
        "at least 2 features",
        class = "mastro_error_requirement"
    )
})

test_that("combat with meanOnly accepts a one-sample batch", {
    skip_if_not_installed("sva")
    run <- makeBatchRun()
    ## Batch B3 holds one sample: its SD is NA, which the constant-feature
    ## guard handles.
    batchVec <- run$batchVec
    batchVec[20L] <- "B3"
    expect_error(
        MastroLab:::.batchCombat(run$values, batchVec = batchVec),
        class = "mastro_error_requirement"
    )
    res <- suppressMessages(MastroLab:::.batchCombat(
        run$values, meanOnly = TRUE, batchVec = batchVec
    ))
    direct <- suppressMessages(sva::ComBat(
        dat = run$values, batch = as.factor(batchVec), mean.only = TRUE
    ))
    expect_equal(res$values, direct, ignore_attr = TRUE)
})

## The batch run as a MastroExperiment with two ion modes (16 features each)
## and four internal standards (two per mode).
makeTwoModeBatchObject <- function() {
    run <- makeBatchRun()
    withr::local_seed(43L)
    extra <- run$values[1:12, ] + stats::rnorm(12L * 20L, 0, 0.3)
    logMat <- rbind(run$values, extra)
    rownames(logMat) <- sprintf("M%02d", seq_len(32L))
    isMat <- logMat[c(1L, 2L, 17L, 18L), ] + 1
    rownames(isMat) <- paste0("IS", 1:4)
    modes <- rep(c("positive", "negative"), each = 16L)
    isSe <- SummarizedExperiment::SummarizedExperiment(
        assays = list(logged = isMat),
        rowData = data.frame(
            ionMode = rep(c("positive", "negative"), each = 2L),
            row.names = rownames(isMat)
        )
    )
    cd <- data.frame(
        sampleType = run$roles, batch = run$batchVec, group = run$groupVec,
        row.names = colnames(logMat)
    )
    MastroExperiment(
        assays = list(logged = logMat), colData = cd,
        rowData = data.frame(ionMode = modes, row.names = rownames(logMat)),
        internalStandards = isSe, scale = "log", verbose = FALSE
    )
}

test_that("batch corrections are computed for each ion mode", {
    skipIfFastTests()
    obj <- makeTwoModeBatchObject()
    modes <- SummarizedExperiment::rowData(obj)$ionMode
    runBatch <- function(x, m) {
        grp <- if (identical(m, "eigenMS")) "group" else NULL
        out <- NULL
        utils::capture.output(out <- suppressMessages(suppressWarnings(
            correctBatch(x, method = m, group = grp, seed = 2L, verbose = FALSE)
        )))
        SummarizedExperiment::assay(out, "batchCorrected")
    }
    methods <- c(
        batchRatio = NA, limmaBatch = NA, combat = "sva", ruvIS = NA,
        ruvQC = "ruv", eigenMS = "ProteoMM"
    )
    for (m in names(methods)) {
        pkg <- methods[[m]]
        if (!is.na(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
            next
        }
        expect_true(MastroLab:::.method("batch", m)$perIonMode, info = m)
        both <- runBatch(obj, m)
        ## A mode's result is the same with or without the other mode's
        ## features in the object.
        for (mode in c("positive", "negative")) {
            alone <- runBatch(obj[modes == mode, ], m)
            expect_equal(
                both[modes == mode, ], alone, info = paste(m, mode)
            )
        }
    }
})

test_that("batch eigenMS is registered stochastic and refuses small modes", {
    skipIfFastTests()
    skip_if_not_installed("ProteoMM")
    expect_true(MastroLab:::.method("batch", "eigenMS")$stochastic)
    run <- makeBatchRun()
    study <- run$roles == "study"
    ## ProteoMM permutes residuals to decide how many trends to remove, so
    ## the worker consumes random numbers.
    withr::local_seed(1L)
    before <- .Random.seed
    out <- NULL
    utils::capture.output(out <- suppressMessages(suppressWarnings(
        MastroLab:::.batchEigenMS(
            run$values[, study], groupVec = run$groupVec[study]
        )
    )))
    expect_false(identical(.Random.seed, before))
    ## And the seed can change the result: on borderline data (20 features,
    ## two groups of 6, a weak shared shift in half the samples) the
    ## permutation test keeps one bias trend under seed 1 and none under
    ## seed 2, so the corrected values differ.
    border <- withr::with_seed(38L, {
        m <- matrix(
            stats::rnorm(240L, 12, 0.3), 20L,
            dimnames = list(paste0("F", 1:20), paste0("S", 1:12))
        )
        m[, c(1:3, 7:9)] <- m[, c(1:3, 7:9)] + stats::rnorm(20L, 0, 0.08)
        m
    })
    grp <- rep(c("a", "b"), each = 6L)
    eig <- function(seed) {
        out <- NULL
        utils::capture.output(out <- suppressMessages(suppressWarnings(
            withr::with_seed(seed, MastroLab:::.batchEigenMS(
                border, groupVec = grp
            ))
        )))
        out
    }
    one <- eig(1L)
    two <- eig(2L)
    expect_false(identical(one$learned$h_c, two$learned$h_c))
    expect_gt(max(abs(one$values - two$values)), 0)
    ## Fewer features than the registered minimum (15) in a set: refused.
    expect_error(
        MastroLab:::.batchEigenMS(
            run$values[1:5, study], groupVec = run$groupVec[study]
        ),
        class = "mastro_error_requirement"
    )
})

test_that("correctBatch reads the batch column the user names", {
    skipIfFastTests()
    ## The batch column is called "plate"; pre-flight must resolve the named
    ## batch column rather than looking only for "batch".
    run <- makeBatchRun()
    cd <- data.frame(
        sampleType = run$roles, plate = run$batchVec, group = run$groupVec,
        row.names = colnames(run$values)
    )
    obj <- MastroExperiment(
        assays = list(logged = run$values), colData = cd, scale = "log",
        logBase = 2, verbose = FALSE
    )
    res <- correctBatch(
        obj, method = "batchRatio", batch = "plate", verbose = FALSE
    )
    byHand <- MastroLab:::.batchRatioLog(
        run$values, fitOn = run$qcIdx, batchVec = run$batchVec
    )
    expect_equal(
        SummarizedExperiment::assay(res, "batchCorrected"), byHand$values
    )
    expect_s4_class(
        correctBatch(
            obj, method = "limmaBatch", batch = "plate", verbose = FALSE
        ),
        "MastroExperiment"
    )
})

test_that("correctBatch default equals fitOn = all pooled QCs", {
    skipIfFastTests()
    ## batchRatio and ruvQC learn from the pooled QCs by default; naming
    ## them explicitly gives the same layer, and samples outside fitOn
    ## (blanks, study samples) never change what is learned.
    obj <- makeTwoModeBatchObject()
    qcNames <- colnames(obj)[
        SummarizedExperiment::colData(obj)$sampleType == "pooledQC"
    ]
    methods <- c(batchRatio = NA, ruvQC = "ruv")
    for (m in names(methods)) {
        pkg <- methods[[m]]
        if (!is.na(pkg) && !requireNamespace(pkg, quietly = TRUE)) {
            next
        }
        runVerb <- function(...) {
            out <- suppressMessages(suppressWarnings(correctBatch(
                obj, method = m, verbose = FALSE, ...
            )))
            SummarizedExperiment::assay(out, "batchCorrected")
        }
        expect_equal(runVerb(), runVerb(fitOn = qcNames), info = m)
    }
})

test_that("a batch method on a single batch names the way forward", {
    ex <- exampleData()
    one <- ex[, ex$batch == unique(ex$batch)[1L]]
    flat <- function(e) gsub("[[:space:]]+", " ", conditionMessage(e))

    err <- expect_error(
        correctBatch(one, method = "batchRatio", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_match(flat(err), "at least 2 batches", fixed = TRUE)
    expect_match(
        flat(err),
        "leave this step out and continue from layer \"raw\"",
        fixed = TRUE
    )

    ## The route the message names runs: no batch step, feature metrics on
    ## the drift-corrected values.
    one <- correctDrift(one, method = "none", verbose = FALSE)
    one <- qcMetrics(one, from = "driftCorrected", verbose = FALSE)
    expect_true("qcRSD" %in% colnames(SummarizedExperiment::rowData(one)))

    ## The hint belongs to the single-batch case only: a refusal on two
    ## batches does not carry it.
    err2 <- expect_error(
        correctBatch(ex, method = "combat", verbose = FALSE),
        class = "mastro_error_order"
    )
    expect_no_match(flat(err2), "single batch", fixed = TRUE)

    ## Without a batch column the study may hold several batches, so the
    ## message does not advise leaving the step out.
    noCol <- ex
    SummarizedExperiment::colData(noCol)$batch <- NULL
    err3 <- expect_error(
        correctBatch(noCol, method = "batchRatio", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_match(flat(err3), "at least 2 batches", fixed = TRUE)
    expect_no_match(flat(err3), "single batch", fixed = TRUE)
})
