## Fast-tier tests of QC ownership across ion modes, candidate
## support thresholds, held-out QC sparsity reporting, nBoot = 1 intervals,
## compositional zero replacement, sample-exclusion advice, PCA/embedding
## missing coordinates, linear drift extrapolation, imputation caveats, and
## error-message clarity.

test_that("combineIonModes does not mark user column as QC-owned", {
    skipIfFastTests()
    o <- exampleData()
    pos <- o[SummarizedExperiment::rowData(o)$ionMode == "positive", ]
    neg <- o[SummarizedExperiment::rowData(o)$ionMode == "negative", ]
    SummarizedExperiment::rowData(neg)$qcNote <- "USER NOTE"

    cmb <- combineIonModes(
        qcMetrics(pos, verbose = FALSE), neg, verbose = FALSE
    )
    negIds <- rownames(neg)
    expect_true(
        all(SummarizedExperiment::rowData(cmb)[negIds, "qcNote"] == "USER NOTE")
    )
    owned <- S4Vectors::metadata(cmb)$mastroRecord$qcOwnedColumns$features
    expect_false("qcNote" %in% owned)

    err <- expect_error(
        qcMetrics(cmb, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(err), "qcNote", fixed = TRUE)
})

test_that("assessNormalization flags candidate with < 4 supported samples", {
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 16L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 42L, verbose = FALSE
    )
    cd <- SummarizedExperiment::colData(sim)
    stIdx <- which(cd$sampleType == "study")
    osm <- cd$osmolality
    cd$facAll <- osm * exp(stats::rnorm(nrow(cd), 0, 0.2))
    cd$facThree <- NA_real_
    cd$facThree[stIdx[seq_len(3L)]] <- osm[stIdx[seq_len(3L)]] * 1.005
    cd$facFour <- NA_real_
    cd$facFour[stIdx[seq_len(4L)]] <- osm[stIdx[seq_len(4L)]] * 1.005
    SummarizedExperiment::colData(sim) <- cd

    w3 <- character()
    out3 <- withCallingHandlers(
        assessNormalization(
            sim,
            candidates = list(
                three = list(
                    method = "measuredFactor", factorColumn = "facThree"
                ),
                all32 = list(
                    method = "measuredFactor", factorColumn = "facAll"
                )
            ),
            measuredFactor = "osmolality", nBoot = 20L, seed = 1L,
            verbose = FALSE
        ),
        warning = function(w) {
            w3 <<- c(w3, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    r3 <- results(out3, "assessNormalization")
    row3 <- r3$table[r3$table$candidate == "three", , drop = FALSE]
    expect_false(identical(row3$status, "ok"))
    expect_true(nzchar(row3$reason))
    expect_true(any(grepl("three", w3, fixed = TRUE)))
    expect_false(r3$ranked)
    expect_identical(suggested(out3, "assessNormalization"), NA_character_)
    expect_false(grepl("leads all alternatives", r3$summary, fixed = TRUE))

    out4 <- suppressWarnings(assessNormalization(
        sim,
        candidates = list(
            four = list(
                method = "measuredFactor", factorColumn = "facFour"
            ),
            all32 = list(
                method = "measuredFactor", factorColumn = "facAll"
            )
        ),
        measuredFactor = "osmolality", nBoot = 20L, seed = 1L,
        verbose = FALSE
    ))
    r4 <- results(out4, "assessNormalization")
    expect_identical(r3$ranked, r4$ranked)
    expect_identical(
        suggested(out3, "assessNormalization"),
        suggested(out4, "assessNormalization")
    )
})

test_that("assessPipelines reports sparse held-out QC name and ion mode", {
    skipIfFastTests()
    x <- simulateMetabolomics(
        nFeatures = 100L, nSamplesPerGroup = 10L, nBatches = 2L,
        qcEvery = 2L, qcBrackets = TRUE, seed = 7L, verbose = FALSE
    )
    raw <- SummarizedExperiment::assay(x, "raw")
    rd <- SummarizedExperiment::rowData(x)
    q <- colnames(x)[
        SummarizedExperiment::colData(x)$sampleType == "pooledQC"
    ][2L]
    posObs <- which(rd$ionMode == "positive" & !is.na(raw[, q]))
    negObs <- which(rd$ionMode == "negative" & !is.na(raw[, q]))
    ## Keep 2 high-detection positive features and 1 negative on held-out QC
    detAll <- rowMeans(!is.na(raw[, setdiff(colnames(x), q)])) >= 0.95
    keepPos <- intersect(posObs, which(detAll))[seq_len(2L)]
    keepNeg <- intersect(negObs, which(detAll))[1L]
    m <- raw
    m[setdiff(seq_len(nrow(m)), c(keepPos, keepNeg)), q] <- NA_real_
    SummarizedExperiment::assay(x, "raw") <- m

    warns <- character()
    out <- withCallingHandlers(
        assessPipelines(
            x, normalization = c("none", "mstus"), transformation = "log",
            nBoot = 20L, seed = 1L, verbose = FALSE
        ),
        warning = function(w) {
            warns <<- c(warns, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    res <- results(out, "assessPipelines")
    pMstus <- res$table[
        grepl("mstus", res$table$steps, fixed = TRUE), , drop = FALSE
    ]
    expect_true(any(grepl(q, warns, fixed = TRUE)))
    expect_true(any(grepl("positive|negative", warns)))
    expect_match(pMstus$reason, q, fixed = TRUE)
    expect_match(pMstus$reason, "positive|negative")

    ## Zero usable values in negative mode names both QC and negative mode.
    m0 <- raw
    m0[setdiff(seq_len(nrow(m0)), keepPos), q] <- NA_real_
    SummarizedExperiment::assay(x, "raw") <- m0
    err <- expect_error(
        MastroLab:::.applyHeldOutStep(
            x, "normalizeSamples", list(method = "median"), "raw", "ho",
            FALSE, 1L, q
        ),
        class = "mastro_error_assumption"
    )
    expect_match(conditionMessage(err), q, fixed = TRUE)
    expect_match(conditionMessage(err), "negative", fixed = TRUE)
})

test_that("nBoot = 1 returns NA interval bounds and an unranked result", {
    scores <- c(none = 10, a = 5, b = 4.9)
    comp <- c(none = 0L, a = 1L, b = 2L)
    boot1 <- matrix(
        c(10, 5.1, 4.9), nrow = 3L, ncol = 1L,
        dimnames = list(names(scores), NULL)
    )
    r <- MastroLab:::.applySelectionRule(
        scores, boot1, comp, unitLabel = "% RSD"
    )
    expect_false(r$ranked)
    expect_identical(r$suggested, NA_character_)
    expect_true(all(is.na(r$ciLower)))
    expect_true(all(is.na(r$ciUpper)))
})

test_that("cmultRepl runs on strictly positive data even with blanks present", {
    ex <- exampleData()
    raw <- SummarizedExperiment::assay(ex, "raw")
    raw[is.na(raw) | raw <= 0] <- 100
    SummarizedExperiment::assay(ex, "raw") <- raw
    ex <- MastroExperiment(
        assays = list(raw = raw),
        rowData = SummarizedExperiment::rowData(ex),
        colData = SummarizedExperiment::colData(ex),
        scale = "linear", verbose = FALSE
    )
    outC <- transformValues(
        ex, method = "clr", zeroMethod = "cmultRepl", verbose = FALSE
    )
    outM <- transformValues(
        ex, method = "clr", zeroMethod = "multiplicative", verbose = FALSE
    )
    expect_equal(
        SummarizedExperiment::assay(outC, "transformed"),
        SummarizedExperiment::assay(outM, "transformed"),
        tolerance = 1e-12
    )
})

test_that("unmeasurable-sample refusal gives working filterSamples advice", {
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[, 1L] <- NA_real_
    SummarizedExperiment::assay(ex, "raw") <- mat

    err <- expect_error(
        normalizeSamples(ex, "pqn", verbose = FALSE),
        class = "mastro_error_assumption"
    )
    msg <- conditionMessage(err)
    m <- regmatches(msg, regexpr("filterSamples\\([^`]+\\)", msg))
    expect_length(m, 1L)
    expect_true(nzchar(m))

    x <- ex
    cleaned <- eval(parse(text = m))
    expect_true(SummarizedExperiment::colData(cleaned)$excluded[1L])
    res <- suppressWarnings(normalizeSamples(cleaned, "pqn", verbose = FALSE))
    expect_true("normalized" %in% SummarizedExperiment::assayNames(res))
})

test_that("embedUMAP and embedTSNE name sample lacking PCA scores", {
    ex <- exampleData()
    ex <- transformValues(ex, "log", verbose = FALSE)
    mat <- SummarizedExperiment::assay(ex, "transformed")
    emptyId <- colnames(ex)[
        SummarizedExperiment::colData(ex)$sampleType == "study"
    ][2L]
    mat[, emptyId] <- NA_real_
    SummarizedExperiment::assay(ex, "transformed") <- mat
    ex <- suppressWarnings(fitPCA(ex, samples = "study", verbose = FALSE))

    for (fn in list(embedUMAP, embedTSNE)) {
        err <- expect_error(
            fn(ex, samples = "study", seed = 1L, verbose = FALSE),
            class = "mastro_error_requirement"
        )
        msg <- conditionMessage(err)
        expect_match(msg, emptyId, fixed = TRUE)
        expect_match(msg, "filterSamples(", fixed = TRUE)
        expect_false(grepl("fitPCA(", msg, fixed = TRUE))
    }
})

test_that("linear drift warns when study samples lie outside QC range", {
    skipIfFastTests()
    sim <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 10L, nBatches = 1L,
        qcEvery = 3L, qcBrackets = TRUE, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, seed = 9L, verbose = FALSE
    )
    cd <- SummarizedExperiment::colData(sim)
    qcIdx <- which(cd$sampleType == "pooledQC")
    stIdx <- which(cd$sampleType == "study")
    cd$injectionOrder <- seq_len(ncol(sim))
    cd$injectionOrder[qcIdx] <- seq_along(qcIdx)
    cd$injectionOrder[stIdx] <- length(qcIdx) + seq_along(stIdx)
    SummarizedExperiment::colData(sim) <- cd

    expect_warning(
        correctDrift(sim, method = "linear", verbose = FALSE),
        regexp = "extrapolating beyond the QC",
        class = "mastro_warning_assumption"
    )
})

test_that("assessImputation keeps optimism caveat when unranked", {
    sim <- simulateMetabolomics(
        nFeatures = 30L, nSamplesPerGroup = 8L, nBatches = 1L,
        nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0.08,
        seed = 15L, verbose = FALSE
    )
    sim <- transformValues(sim, "log", verbose = FALSE)
    out <- suppressWarnings(assessImputation(
        sim, candidates = c("halfMin", "median"),
        nRepeats = 5L, nBoot = 20L, seed = 1L, verbose = FALSE
    ))
    res <- results(out, "assessImputation")
    expect_false(res$ranked)
    expect_match(
        res$summary, "optimistic under analyte-specific detection limits",
        fixed = TRUE
    )
    mt <- paste(methodsText(out)$paragraphs, collapse = " ")
    expect_match(
        mt, "optimistic under analyte-specific detection limits",
        fixed = TRUE
    )
})

test_that("ALR refusal and partial-mode filterFeatures refusal read clearly", {
    ex <- exampleData()
    isExp <- SingleCellExperiment::altExp(ex, "internal_standards")
    posOnly <- SummarizedExperiment::rowData(isExp)$ionMode == "positive"
    SingleCellExperiment::altExp(ex, "internal_standards") <-
        isExp[posOnly, ]
    errAlr <- expect_error(
        transformValues(ex, "alr", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_match(
        conditionMessage(errAlr),
        paste(
            "Additive log-ratio (ALR) has no internal standards measured in",
            "negative mode."
        ),
        fixed = TRUE
    )

    pos <- ex[SummarizedExperiment::rowData(ex)$ionMode == "positive", ]
    neg <- ex[SummarizedExperiment::rowData(ex)$ionMode == "negative", ]
    cmb <- combineIonModes(
        qcMetrics(pos, verbose = FALSE), neg, verbose = FALSE
    )
    errFf <- expect_error(
        filterFeatures(cmb, verbose = FALSE),
        class = "mastro_error_input"
    )
    msgFf <- conditionMessage(errFf)
    expect_match(msgFf, "missing for 55 of 110", fixed = TRUE)
    expect_false(grepl("not generated by", msgFf, fixed = TRUE))
})

test_that("batch, totalSum, mdfc, and eigenMS advice works literally", {
    skipIfFastTests()
    extractCalls <- function(msg, pat) {
        flat <- gsub("\\s+", " ", msg)
        m <- gregexpr(pat, flat, perl = TRUE)
        unique(unlist(regmatches(flat, m)))
    }
    ex <- exampleData()
    exLog <- transformValues(ex, "log", verbose = FALSE)
    exImp <- suppressWarnings(imputeMissing(exLog, "halfMin", verbose = FALSE))

    ## Batch fitOn refusal on a layer with missing values: no `exclude = ...`,
    ## no `ruvQC` (which would stop on NAs), and every printed call runs.
    errBatchNA <- expect_error(
        correctBatch(exLog, "limmaBatch", fitOn = "pooledQC", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    msgBatchNA <- conditionMessage(errBatchNA)
    expect_false(grepl("exclude = ...", msgBatchNA, fixed = TRUE))
    expect_false(grepl("ruvQC", msgBatchNA, fixed = TRUE))
    callsNA <- extractCalls(msgBatchNA, "correctBatch\\([^`]+\\)")
    expect_gte(length(callsNA), 2L)
    x <- exLog
    for (exprTxt in callsNA) {
        expect_no_error(
            suppressWarnings(eval(parse(text = exprTxt))),
            message = exprTxt
        )
    }

    ## Complete log layer: `ruvQC` is offered too, and every printed call runs.
    errBatchOk <- expect_error(
        correctBatch(exImp, "limmaBatch", fitOn = "pooledQC", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    msgBatchOk <- conditionMessage(errBatchOk)
    expect_false(grepl("exclude = ...", msgBatchOk, fixed = TRUE))
    expect_match(msgBatchOk, "ruvQC", fixed = TRUE)
    callsOk <- extractCalls(msgBatchOk, "correctBatch\\([^`]+\\)")
    expect_gte(length(callsOk), 3L)
    x <- exImp
    for (exprTxt in callsOk) {
        expect_no_error(
            suppressWarnings(eval(parse(text = exprTxt))),
            message = exprTxt
        )
    }

    ## totalSum refusal when no feature is complete across active non-blank,
    ## non-dilution samples: printed filterSamples(...) + totalSum and printed
    ## normalizeSamples(...) calls both run directly on `exHole`, with no
    ## `exclude = ...`.
    exHole <- ex
    matH <- SummarizedExperiment::assay(exHole, "raw")
    actCols <- which(
        SummarizedExperiment::colData(exHole)$sampleType %in%
            c("study", "pooledQC")
    )
    diagIdx <- seq_len(min(nrow(matH), length(actCols)))
    matH[cbind(diagIdx, actCols[diagIdx])] <- NA_real_
    matH[seq.int(length(diagIdx) + 1L, nrow(matH)), actCols[1L]] <- NA_real_
    SummarizedExperiment::assay(exHole, "raw") <- matH
    errTs <- expect_error(
        normalizeSamples(exHole, "totalSum", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    msgTs <- conditionMessage(errTs)
    expect_false(grepl("exclude = ...", msgTs, fixed = TRUE))
    expect_false(grepl("qcMetrics(x)", msgTs, fixed = TRUE))
    fsCallsTs <- extractCalls(msgTs, "filterSamples\\([^`]+\\)")
    expect_length(fsCallsTs, 1L)
    x <- exHole
    xFiltTs <- suppressWarnings(eval(parse(text = fsCallsTs[1L])))
    expect_no_error(
        suppressWarnings(normalizeSamples(xFiltTs, "totalSum", verbose = FALSE))
    )
    nsCallsTs <- extractCalls(msgTs, "normalizeSamples\\([^`]+\\)")
    expect_length(nsCallsTs, 1L)
    for (exprTxt in nsCallsTs) {
        expect_no_error(
            suppressWarnings(eval(parse(text = exprTxt))),
            message = exprTxt
        )
    }

    ## mdfc refusal when one sample has zero observed values: printed
    ## filterSamples(...) call runs and makes mdfc succeed.
    exEmpty <- ex
    matE <- SummarizedExperiment::assay(exEmpty, "raw")
    matE[, "S001"] <- NA_real_
    SummarizedExperiment::assay(exEmpty, "raw") <- matE
    errMdfc <- expect_error(
        normalizeSamples(exEmpty, "mdfc", verbose = FALSE),
        class = "mastro_error_assumption"
    )
    msgMdfc <- conditionMessage(errMdfc)
    expect_false(grepl("exclude = ...", msgMdfc, fixed = TRUE))
    expect_false(grepl("qcMetrics(x)", msgMdfc, fixed = TRUE))
    fsCallsMdfc <- extractCalls(msgMdfc, "filterSamples\\([^`]+\\)")
    expect_length(fsCallsMdfc, 1L)
    x <- exEmpty
    exFixed <- suppressWarnings(eval(parse(text = fsCallsMdfc[1L])))
    expect_no_error(
        suppressWarnings(normalizeSamples(exFixed, "mdfc", verbose = FALSE))
    )

    ## eigenMS unlabeled-sample warning: printed filterSamples(...) runs and
    ## silences the unlabeled-sample warning in both verbs.
    if (requireNamespace("ProteoMM", quietly = TRUE)) {
        wEig <- testthat::capture_warnings(
            normalizeSamples(exImp, "eigenMS", group = "group", verbose = FALSE)
        )
        hitEig <- wEig[grepl("no group label", wEig, fixed = TRUE)]
        expect_length(hitEig, 1L)
        expect_false(grepl("exclude = ...", hitEig, fixed = TRUE))
        fsCallsEig <- extractCalls(hitEig[1L], "filterSamples\\([^`]+\\)")
        expect_length(fsCallsEig, 1L)
        x <- exImp
        xEig <- suppressWarnings(eval(parse(text = fsCallsEig[1L])))
        expect_no_error(
            suppressWarnings(
                normalizeSamples(
                    xEig, "eigenMS", group = "group", verbose = FALSE
                )
            )
        )
    }
})

test_that("nResamples at nBoot = 1 is 1 across drift, norm, and imputation", {
    sim <- simulateMetabolomics(
        nFeatures = 25L, nSamplesPerGroup = 6L, nBatches = 1L, qcEvery = 2L,
        qcBrackets = TRUE, nInternalStandards = 0L, includeBlanks = FALSE,
        includeDilutionSeries = FALSE, mnarRate = 0, marRate = 0.08,
        seed = 2027L, verbose = FALSE
    )
    rDr <- results(suppressWarnings(assessDrift(
        sim, candidates = c("none", "linear"), nBoot = 1L, seed = 1L,
        verbose = FALSE
    )), "assessDrift")
    rNm <- results(suppressWarnings(assessNormalization(
        sim, candidates = c("none", "pqn"), measuredFactor = "osmolality",
        nBoot = 1L, seed = 1L, verbose = FALSE
    )), "assessNormalization")
    simLog <- transformValues(sim, "log", verbose = FALSE)
    rIm <- results(suppressWarnings(assessImputation(
        simLog, candidates = c("halfMin", "median"), nRepeats = 20L,
        nBoot = 1L, seed = 1L, verbose = FALSE
    )), "assessImputation")
    expect_identical(rDr$nResamples, 1L)
    expect_identical(rNm$nResamples, 1L)
    expect_identical(rIm$nResamples, 1L)
    expect_false(rDr$ranked)
    expect_false(rNm$ranked)
    expect_false(rIm$ranked)
})

test_that("classQuantile and clr defaults run without optional backends", {
    skipIfFastTests()
    cq <- suppressMessages(methodInfo("classQuantile"))
    cl <- suppressMessages(methodInfo("clr"))
    expect_identical(cq$package, character())
    expect_identical(cl$package, character())
    cqCard <- paste(readLines(
        system.file("methods", cq$card, package = "MastroLab"), warn = FALSE
    ), collapse = "\n")
    clCard <- paste(readLines(
        system.file("methods", cl$card, package = "MastroLab"), warn = FALSE
    ), collapse = "\n")
    expect_match(cqCard, "useQsmooth = TRUE", fixed = TRUE)
    expect_match(cqCard, "`qsmooth`", fixed = TRUE)
    expect_match(clCard, 'zeroMethod = "cmultRepl"', fixed = TRUE)
    expect_match(clCard, "`zCompositions`", fixed = TRUE)

    ex <- exampleData()
    origReq <- base::requireNamespace
    testthat::local_mocked_bindings(
        requireNamespace = function(package, ..., quietly = FALSE) {
            if (package %in% c("qsmooth", "zCompositions")) {
                return(FALSE)
            }
            origReq(package, ..., quietly = quietly)
        },
        .package = "base"
    )
    expect_no_error(
        suppressWarnings(normalizeSamples(ex, "classQuantile", verbose = FALSE))
    )
    expect_no_error(
        suppressWarnings(transformValues(ex, "clr", verbose = FALSE))
    )
    an <- suppressWarnings(assessNormalization(
        ex, candidates = c("none", "classQuantile"), nBoot = 5L, seed = 1L,
        verbose = FALSE
    ))
    anTab <- results(an, "assessNormalization")$table
    expect_true("classQuantile" %in% anTab$method)
    expect_error(
        normalizeSamples(
            ex, "classQuantile", useQsmooth = TRUE, verbose = FALSE
        ),
        class = "mastro_error_backend"
    )
    expect_error(
        suppressWarnings(transformValues(
            ex, "clr", zeroMethod = "cmultRepl", verbose = FALSE
        )),
        class = "mastro_error_backend"
    )
})

test_that("kNN imputation fills >50% rows with exact column means", {
    skip_if_not_installed("impute")
    exLog <- transformValues(exampleData(), "log", verbose = FALSE)
    m <- SummarizedExperiment::assay(exLog, "transformed")
    exLog <- exLog[rowMeans(is.na(m)) <= 0.5, ]
    m <- SummarizedExperiment::assay(exLog, "transformed")

    for (nBad in 1:2) {
        m2 <- m
        full <- which(rowSums(is.na(m)) == 0L)[seq_len(nBad)]
        set.seed(1L)
        for (f in full) {
            m2[f, sample(ncol(m2), ceiling(0.6 * ncol(m2)))] <- NA_real_
        }
        y <- exLog
        SummarizedExperiment::assay(y, "transformed") <- m2
        warns <- character()
        cls <- list()
        out <- withCallingHandlers(
            imputeMissing(y, method = "knnFeature", verbose = FALSE),
            warning = function(w) {
                warns <<- c(warns, conditionMessage(w))
                cls <<- c(cls, list(class(w)))
                invokeRestart("muffleWarning")
            }
        )
        im <- SummarizedExperiment::assay(out, "imputed")
        fills <- im[full, , drop = FALSE][is.na(m2[full, , drop = FALSE])]
        expect_true(all(is.finite(fills)))
        expect_identical(sum(fills == 0), 0L)
        expect_gt(min(fills), 4)
        hit <- grepl("exceed 50% missingness in \"knnFeature\"", warns,
                     fixed = TRUE)
        expect_true(any(hit))
        expect_true(any(vapply(cls[hit], function(cc) {
            "mastro_warning_requirement" %in% cc
        }, logical(1L))))
        for (nm in rownames(exLog)[full]) {
            expect_match(warns[which(hit)[1L]], nm, fixed = TRUE)
        }
    }

    ## Both 1 sparse row and 2 sparse rows equal exact column means over the
    ## non-sparse rows, including column 1.
    for (nBad in 1:2) {
        subM <- m[seq_len(30L), seq_len(16L)]
        badIdx <- seq_len(nBad)
        subM[badIdx, seq_len(10L)] <- NA_real_
        oK <- MastroLab:::.runImputeKnnSafe(
            subM, "knnFeature", 1L, 5L, new.env(parent = emptyenv())
        )
        expected <- unname(
            colMeans(subM[-badIdx, seq_len(10L), drop = FALSE], na.rm = TRUE)
        )
        for (r in badIdx) {
            expect_equal(
                unname(oK[r, seq_len(10L)]), expected, tolerance = 1e-12
            )
        }
    }

    ## An all-sparse block stops with mastro_error_requirement.
    set.seed(4L)
    mAllF <- matrix(
        stats::rnorm(20L * 12L, 15, 1.5), nrow = 20L, ncol = 12L,
        dimnames = list(sprintf("F%02d", 1:20), sprintf("S%02d", 1:12))
    )
    for (i in seq_len(nrow(mAllF))) {
        mAllF[i, sample(ncol(mAllF), 7L)] <- NA_real_
    }
    expect_error(
        MastroLab:::.runImputeKnnSafe(
            mAllF, "knnFeature", 1L, 5L, new.env(parent = emptyenv())
        ),
        class = "mastro_error_requirement"
    )
    mAllS <- t(mAllF)
    expect_error(
        MastroLab:::.runImputeKnnSafe(
            mAllS, "knnSample", 2L, 5L, new.env(parent = emptyenv())
        ),
        class = "mastro_error_requirement"
    )

    ## knnSample with two >50% missing samples writes exact feature means
    ## (feature 1 included) and names both samples.
    mS <- m
    set.seed(1L)
    mS[sample(nrow(mS), ceiling(0.6 * nrow(mS))), 1L] <- NA_real_
    mS[sample(nrow(mS), ceiling(0.6 * nrow(mS))), 2L] <- NA_real_
    mS[1L, c(1L, 2L)] <- NA_real_
    yS <- exLog
    SummarizedExperiment::assay(yS, "transformed") <- mS
    wS <- character()
    outS <- withCallingHandlers(
        imputeMissing(yS, method = "knnSample", verbose = FALSE),
        warning = function(w) {
            wS <<- c(wS, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    imS <- SummarizedExperiment::assay(outS, "imputed")
    fillsS <- imS[is.na(mS[, 1L]), 1L]
    expect_identical(sum(fillsS == 0), 0L)
    expect_gt(min(fillsS), 4)
    studyCols <- which(
        as.character(SummarizedExperiment::colData(exLog)$sampleType) == "study"
    )
    nonSparseStudy <- setdiff(studyCols, c(1L, 2L))
    expect_equal(
        unname(imS[1L, 1L]),
        mean(mS[1L, nonSparseStudy], na.rm = TRUE),
        tolerance = 1e-12
    )
    hitS <- grepl("exceed 50% missingness in \"knnSample\"", wS, fixed = TRUE)
    expect_true(any(hitS))
    expect_match(wS[which(hitS)[1L]], colnames(exLog)[1L], fixed = TRUE)
    expect_match(wS[which(hitS)[1L]], colnames(exLog)[2L], fixed = TRUE)
})

test_that("hybrid randna requires active feature count and says so", {
    ex <- exampleData()
    ex <- qcMetrics(ex, verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    exLog <- transformValues(ex, "log", verbose = FALSE)
    nTot <- nrow(exLog)
    nAct <- sum(!SummarizedExperiment::rowData(exLog)$excluded)
    expect_lt(nAct, nTot)

    errTot <- expect_error(
        imputeMissing(
            exLog, method = "hybrid", randna = rep(TRUE, nTot), verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_match(
        conditionMessage(errTot), "one entry per active feature", fixed = TRUE
    )
    expect_no_error(
        imputeMissing(
            exLog, method = "hybrid", randna = rep(TRUE, nAct), verbose = FALSE
        )
    )
})

test_that("measuredFactor, specificGravity, and mixed-block advice runs", {
    skipIfFastTests()
    extractCalls <- function(msg, pat) {
        flat <- gsub("\\s+", " ", msg)
        m <- gregexpr(pat, flat, perl = TRUE)
        unique(unlist(regmatches(flat, m)))
    }
    ex <- exampleData()

    ## 1. measuredFactor with non-positive factor values
    xNonPos <- ex
    SummarizedExperiment::colData(xNonPos)$osmolality[1L] <- 0
    wNP <- testthat::capture_warnings(
        normalizeSamples(
            xNonPos, "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        )
    )
    hitNP <- wNP[grepl("no usable measured factor", wNP, fixed = TRUE)]
    expect_length(hitNP, 1L)
    expect_false(grepl("exclude = ...", hitNP, fixed = TRUE))
    fsNP <- extractCalls(hitNP[1L], "filterSamples\\([^`]+\\)")
    expect_length(fsNP, 1L)
    x <- xNonPos
    xNPFilt <- suppressWarnings(eval(parse(text = fsNP[1L])))
    expect_no_warning(
        normalizeSamples(
            xNPFilt, "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        )
    )

    ## 2. measuredFactor with missing factor values
    xMiss <- ex
    SummarizedExperiment::colData(xMiss)$osmolality[c(1L, 3L)] <- NA_real_
    wMiss <- testthat::capture_warnings(
        normalizeSamples(
            xMiss, "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        )
    )
    hitMiss <- wMiss[grepl("no usable measured factor", wMiss, fixed = TRUE)]
    expect_length(hitMiss, 1L)
    expect_false(grepl("exclude = ...", hitMiss, fixed = TRUE))
    fsMiss <- extractCalls(hitMiss[1L], "filterSamples\\([^`]+\\)")
    expect_length(fsMiss, 1L)
    x <- xMiss
    xMissFilt <- suppressWarnings(eval(parse(text = fsMiss[1L])))
    expect_no_warning(
        normalizeSamples(
            xMissFilt, "measuredFactor", factorColumn = "osmolality",
            verbose = FALSE
        )
    )

    ## 3. specificGravity == 1.000
    xSG <- ex
    sg <- rep(1.015, ncol(xSG))
    stIdx <- which(
        as.character(SummarizedExperiment::colData(xSG)$sampleType) == "study"
    )
    sg[stIdx[1L]] <- 1.000
    SummarizedExperiment::colData(xSG)$specificGravity <- sg
    wSG <- testthat::capture_warnings(
        normalizeSamples(
            xSG, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        )
    )
    hitSG <- wSG[grepl("SG - 1 = 0", wSG, fixed = TRUE)]
    expect_length(hitSG, 1L)
    expect_false(grepl("exclude = ...", hitSG, fixed = TRUE))
    fsSG <- extractCalls(hitSG[1L], "filterSamples\\([^`]+\\)")
    expect_length(fsSG, 1L)
    x <- xSG
    xSGFilt <- suppressWarnings(eval(parse(text = fsSG[1L])))
    expect_no_warning(
        normalizeSamples(
            xSGFilt, "measuredFactor", factorColumn = "specificGravity",
            verbose = FALSE
        )
    )

    ## 4. fitPLSDA() mixed single-class and paired blocks
    skip_if_not_installed("ropls")
    xBlk <- transformValues(ex, "log", verbose = FALSE)
    xBlk <- suppressWarnings(imputeMissing(xBlk, "halfMin", verbose = FALSE))
    stB <- which(
        as.character(SummarizedExperiment::colData(xBlk)$sampleType) == "study"
    )
    grpB <- as.character(SummarizedExperiment::colData(xBlk)$group[stB])
    ctrlB <- stB[grpB == "control"]
    trtB <- stB[grpB == "treated"]
    blkCol <- rep(NA_character_, ncol(xBlk))
    nPair <- min(length(ctrlB), length(trtB)) - 1L
    for (k in seq_len(nPair)) {
        blkCol[c(ctrlB[k], trtB[k])] <- sprintf("SUBJ%02d", k)
    }
    blkCol[ctrlB[nPair + 1L]] <- "SUBJ_SOLO_C"
    blkCol[trtB[nPair + 1L]] <- "SUBJ_SOLO_T"
    SummarizedExperiment::colData(xBlk)$subjectId <- blkCol
    errBlk <- expect_error(
        fitPLSDA(
            xBlk, group = "group", block = "subjectId",
            nFolds = 3L, nRepeats = 1L, nPerm = 19L, verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    msgBlk <- conditionMessage(errBlk)
    expect_false(grepl("exclude = ...", msgBlk, fixed = TRUE))
    fsBlk <- extractCalls(msgBlk, "filterSamples\\([^`]+\\)")
    expect_length(fsBlk, 1L)
    x <- xBlk
    xBlkFilt <- suppressWarnings(eval(parse(text = fsBlk[1L])))
    expect_no_error(
        suppressWarnings(fitPLSDA(
            xBlkFilt, group = "group", block = "subjectId",
            nFolds = 3L, nRepeats = 1L, nPerm = 19L, verbose = FALSE
        ))
    )

    ## No non-comment source line in R/ prints `exclude = ...`.
    rDir <- file.path(packageRoot(), "R")
    if (dir.exists(rDir)) {
        bad <- character()
        for (rf in list.files(rDir, pattern = "[.]R$", full.names = TRUE)) {
            lns <- readLines(rf, warn = FALSE)
            codeLns <- lns[!grepl("^\\s*#", lns)]
            hit <- grep("exclude = ...", codeLns, fixed = TRUE)
            if (length(hit) > 0L) {
                bad <- c(bad, paste0(basename(rf), ": ", codeLns[hit]))
            }
        }
        expect_identical(bad, character())
    }
})

test_that("kNN warns naming features or samples for every remaining NA", {
    skipIfFastTests()
    skip_if_not_installed("impute")

    ## 1. knnSample: features observed only in a >50% missing sample
    ## stay NA and are explicitly named in a warning.
    x0 <- transformValues(exampleData(), method = "log", verbose = FALSE)
    st <- which(
        as.character(SummarizedExperiment::colData(x0)$sampleType) == "study"
    )[1:5]
    x <- x0[, st]
    m <- SummarizedExperiment::assay(x, "transformed")
    set.seed(5L)
    keep <- which(rowSums(is.na(m)) == 0L)
    ok <- keep[1:2]
    m[sample(setdiff(seq_len(nrow(m)), ok), ceiling(0.6 * nrow(m))), 1L] <-
        NA_real_
    m[ok, 2:5] <- NA_real_
    SummarizedExperiment::assay(x, "transformed", withDimnames = FALSE) <- m
    wRep <- testthat::capture_warnings(
        rRep <- imputeMissing(x, method = "knnSample", verbose = FALSE)
    )
    vRep <- SummarizedExperiment::assay(rRep, "imputed")
    leftRep <- which(is.na(vRep) & rowSums(!is.na(m)) > 0L, arr.ind = TRUE)
    expect_gt(nrow(leftRep), 0L)
    allW <- paste(wRep, collapse = "\n")
    for (fid in rownames(m)[ok]) {
        expect_match(allW, fid, fixed = TRUE)
    }
    expect_match(allW, "stay `NA`", fixed = TRUE)

    ## 2. Property check: every NA left in knnSample or knnFeature output
    ## belongs to a feature or sample explicitly named in a warning.
    checkAllNAsNamed <- function(baseClean, meth, sd) {
        set.seed(200L + sd)
        y <- baseClean[seq_len(20L), ]
        my <- SummarizedExperiment::assay(y, "transformed")
        if (identical(meth, "knnSample")) {
            my[sample(seq_len(20L), 12L), 1L] <- NA_real_
            obsIn1 <- which(!is.na(my[, 1L]))
            target <- obsIn1[seq_len(min(2L, length(obsIn1)))]
            my[target, 2:5] <- NA_real_
        } else {
            my[1:5, sample(seq_len(5L), 3L)] <- NA_real_
            my[6:20, 1L] <- NA_real_
            my[1:5, 1L] <- 15
        }
        SummarizedExperiment::assay(
            y, "transformed", withDimnames = FALSE
        ) <- my
        wProp <- character()
        resProp <- tryCatch(
            withCallingHandlers(
                imputeMissing(y, method = meth, verbose = FALSE),
                warning = function(c) {
                    wProp <<- c(wProp, conditionMessage(c))
                    invokeRestart("muffleWarning")
                }
            ),
            error = function(e) e
        )
        if (inherits(resProp, "error")) {
            return(invisible(NULL))
        }
        vProp <- SummarizedExperiment::assay(resProp, "imputed")
        naIdx <- which(is.na(vProp), arr.ind = TRUE)
        wBlob <- paste(wProp, collapse = "\n")
        for (k in seq_len(nrow(naIdx))) {
            fNm <- rownames(vProp)[naIdx[k, 1L]]
            sNm <- colnames(vProp)[naIdx[k, 2L]]
            named <- grepl(fNm, wBlob, fixed = TRUE) ||
                grepl(sNm, wBlob, fixed = TRUE)
            expect_true(named, info = paste(meth, sd, fNm, sNm))
        }
    }
    baseMat <- SummarizedExperiment::assay(x0, "transformed")
    baseClean <- x0[rowSums(is.na(baseMat)) == 0L, st]
    for (meth in c("knnSample", "knnFeature")) {
        for (sd in 1:3) {
            checkAllNAsNamed(baseClean, meth, sd)
        }
    }
})

test_that("all-sparse kNN stop advice runs and returns an imputed layer", {
    skipIfFastTests()
    skip_if_not_installed("impute")
    extractCalls <- function(msg, pat) {
        flat <- gsub("\\s+", " ", msg)
        m <- gregexpr(pat, flat, perl = TRUE)
        unique(unlist(regmatches(flat, m)))
    }
    x0 <- transformValues(exampleData(), method = "log", verbose = FALSE)
    st <- which(
        as.character(SummarizedExperiment::colData(x0)$sampleType) == "study"
    )[1:5]
    baseMat <- SummarizedExperiment::assay(x0, "transformed")
    baseClean <- x0[rowSums(is.na(baseMat)) == 0L, st]

    set.seed(11L)
    xF <- baseClean[seq_len(20L), ]
    mF <- SummarizedExperiment::assay(xF, "transformed")
    for (i in seq_len(nrow(mF))) {
        mF[i, sample(ncol(mF), 3L)] <- NA_real_
    }
    SummarizedExperiment::assay(xF, "transformed", withDimnames = FALSE) <- mF
    errF <- expect_error(
        suppressWarnings(
            imputeMissing(xF, method = "knnFeature", verbose = FALSE)
        ),
        class = "mastro_error_requirement"
    )
    msgF <- conditionMessage(errF)
    expect_false(grepl("filterFeatures(x)", msgF, fixed = TRUE))
    impCallsF <- extractCalls(msgF, "imputeMissing\\([^`]+\\)")
    expect_gte(length(impCallsF), 1L)
    x <- xF
    for (exprTxt in impCallsF) {
        outF <- suppressWarnings(eval(parse(text = exprTxt)))
        expect_true("imputed" %in% SummarizedExperiment::assayNames(outF))
    }

    set.seed(12L)
    xS <- baseClean[seq_len(20L), ]
    mS <- SummarizedExperiment::assay(xS, "transformed")
    for (j in seq_len(ncol(mS))) {
        mS[sample(nrow(mS), 11L), j] <- NA_real_
    }
    SummarizedExperiment::assay(xS, "transformed", withDimnames = FALSE) <- mS
    errS <- expect_error(
        suppressWarnings(
            imputeMissing(xS, method = "knnSample", verbose = FALSE)
        ),
        class = "mastro_error_requirement"
    )
    msgS <- conditionMessage(errS)
    expect_false(grepl("filterSamples(x)", msgS, fixed = TRUE))
    impCallsS <- extractCalls(msgS, "imputeMissing\\([^`]+\\)")
    expect_gte(length(impCallsS), 1L)
    x <- xS
    for (exprTxt in impCallsS) {
        outS <- suppressWarnings(eval(parse(text = exprTxt)))
        expect_true("imputed" %in% SummarizedExperiment::assayNames(outS))
    }
})

test_that("internal worker args stay private and ruvQC refuses study fitOn", {
    skipIfFastTests()
    ex <- exampleData()

    ## Internal worker args (`factorNonPositiveMask`, `ionMode`) must not leak
    ## into provenance, methodsText, pipelineOf() hash, or user-arg errors.
    exMf <- ex
    osmo <- rep(300, ncol(exMf))
    osmo[3L] <- 0
    SummarizedExperiment::colData(exMf)$osmo <- osmo
    resMf <- suppressWarnings(normalizeSamples(
        exMf, method = "measuredFactor", factorColumn = "osmo", verbose = FALSE
    ))
    provLast <- provenance(resMf, asList = TRUE)
    provParams <- provLast[[length(provLast)]]$parameters
    expect_false("factorNonPositiveMask" %in% names(provParams))
    expect_false(grepl(
        "factorNonPositiveMask", methodsText(resMf, includeBibtex = FALSE)$text,
        fixed = TRUE
    ))
    canPipe <- mastroPipeline(
        normalizeSamples = list(
            method = "measuredFactor", factorColumn = "osmo"
        )
    )
    expect_identical(pipelineOf(resMf)$hash, canPipe$hash)

    errPqn <- expect_error(
        normalizeSamples(ex, method = "pqn", ionMode = "pos", verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errPqn), "Unknown argument", fixed = TRUE)
    errBogus <- expect_error(
        normalizeSamples(ex, method = "pqn", bogusArg = 1, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_false(grepl("ionMode", conditionMessage(errBogus), fixed = TRUE))

    ## correctBatch("combat", fitOn = "study") on QC-free complete log data must
    ## not advise ruvQC, and every printed call runs without error.
    exNoQC <- simulateMetabolomics(
        nFeatures = 30L, nSamplesPerGroup = 6L, nBatches = 2L,
        includeQCs = FALSE, includeBlanks = FALSE, nInternalStandards = 0L,
        mnarRate = 0, marRate = 0, seed = 42L
    )
    exNoQC <- transformValues(exNoQC, method = "log", verbose = FALSE)
    errStudy <- expect_error(
        correctBatch(
            exNoQC, method = "combat", fitOn = "study", verbose = FALSE
        ),
        class = "mastro_error_requirement"
    )
    msgStudy <- conditionMessage(errStudy)
    expect_false(grepl("ruvQC", msgStudy, fixed = TRUE))
    flat <- gsub("\\s+", " ", msgStudy)
    calls <- unique(unlist(regmatches(
        flat, gregexpr("correctBatch\\([^`]+\\)", flat, perl = TRUE)
    )))
    expect_gte(length(calls), 2L)
    x <- exNoQC
    for (exprTxt in calls) {
        expect_no_error(
            suppressWarnings(eval(parse(text = exprTxt))),
            message = exprTxt
        )
    }

    ## ruvQC must refuse fitOn = "study" even when pooled QCs exist.
    exImp <- suppressWarnings(imputeMissing(
        transformValues(ex, method = "log", verbose = FALSE),
        method = "halfMin", verbose = FALSE
    ))
    expect_error(
        correctBatch(exImp, method = "ruvQC", fitOn = "study", verbose = FALSE),
        regexp = "technical replicate|study samples",
        class = "mastro_error_assumption"
    )
})
