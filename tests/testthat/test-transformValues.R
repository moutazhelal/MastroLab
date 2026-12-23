test_that("transformValues methods satisfy invariants and IS sync", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)

    ## Missing method is refused with clear guidance.
    expect_error(transformValues(ex), class = "mastro_error_input")

    ## Log transformation uses identical offset per ion mode on analytes and IS.
    exLog <- transformValues(ex, method = "log", base = 2, verbose = FALSE)
    prov <- provenance(exLog)
    learnedModes <- prov$learned[[nrow(prov)]]
    isExp <- SingleCellExperiment::altExp(exLog, "internal_standards")
    posIS <- SummarizedExperiment::rowData(isExp)$ionMode == "positive"
    rawPosIS <- SummarizedExperiment::assay(isExp, "normalized")[posIS, ]
    expect_equal(
        SummarizedExperiment::assay(isExp, "transformed")[posIS, ],
        log2(rawPosIS + learnedModes$positive$offset)
    )

    ## Double transformation is refused unless allowInvalidOrder = TRUE.
    expect_error(
        transformValues(exLog, method = "log", verbose = FALSE),
        class = "mastro_error_order"
    )

    ## glog fits lambda on pooled QCs (or data floor without QCs).
    exGlog <- transformValues(
        ex, method = "glog", from = "normalized", verbose = FALSE
    )
    expect_identical(
        layers(exGlog)$scale[layers(exGlog)$name == "transformed"], "log"
    )
    exNoQC <- exampleData(includeQCs = FALSE)
    exGlogNoQC <- transformValues(exNoQC, method = "glog", verbose = FALSE)
    expect_s4_class(exGlogNoQC, "MastroExperiment")

    ## sqrt, cubeRoot, rankINT, none.
    exSqrt <- transformValues(
        ex, method = "sqrt", from = "normalized", verbose = FALSE
    )
    exCbrt <- transformValues(
        ex, method = "cubeRoot", from = "normalized", verbose = FALSE
    )
    exRint <- transformValues(
        ex, method = "rankINT", from = "normalized", verbose = FALSE
    )
    exNone <- transformValues(
        ex, method = "none", from = "normalized", verbose = FALSE
    )
    expect_equal(
        SummarizedExperiment::assay(exSqrt, "transformed")^2,
        SummarizedExperiment::assay(ex, "normalized")
    )
    expect_equal(
        SummarizedExperiment::assay(exCbrt, "transformed")^3,
        SummarizedExperiment::assay(ex, "normalized")
    )
    expect_identical(
        layers(exRint)$scale[layers(exRint)$name == "transformed"],
        "normalScore"
    )
    expect_s4_class(exNone, "MastroExperiment")

    ## Compositional CLR & ALR handle zeros and record zero replacement.
    exZero <- exampleData()
    rawMat <- SummarizedExperiment::assay(exZero, "raw")
    rawMat[1L, 2L] <- 0
    SummarizedExperiment::assay(exZero, "raw") <- rawMat
    expect_warning(
        exClr <- transformValues(exZero, method = "clr", verbose = FALSE),
        class = "mastro_warning_assumption"
    )
    expect_warning(
        exAlr <- transformValues(exZero, method = "alr", verbose = FALSE),
        class = "mastro_warning_assumption"
    )
    expect_s4_class(exClr, "MastroExperiment")
    expect_s4_class(exAlr, "MastroExperiment")

    ## Box-Cox and Yeo-Johnson store powers and warn about non-logFC scale.
    expect_warning(
        exBC <- transformValues(
            ex, method = "boxCox", from = "normalized", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    expect_warning(
        exYJ <- transformValues(
            ex, method = "yeoJohnson", from = "normalized", verbose = FALSE
        ),
        class = "mastro_warning_assumption"
    )
    expect_length(
        provenance(exBC)$learned[[nrow(provenance(exBC))]]$powers, nrow(ex)
    )
    expect_s4_class(exYJ, "MastroExperiment")

    ## ATNV requires NMR platform, yields positive values, and allows log.
    expect_error(
        transformValues(ex, method = "atnv", from = "normalized"),
        class = "mastro_error_requirement"
    )
    if (requireNamespace("mrbin", quietly = TRUE)) {
        nmrSim <- simulateMetabolomics(
            nFeatures = 30L, nSamplesPerGroup = 5L, platform = "NMR",
            seed = 7L
        )
        nmrRaw <- SummarizedExperiment::assay(nmrSim, "raw")
        nmrRaw[seq_len(5L), seq_len(3L)] <- -25
        SummarizedExperiment::assay(nmrSim, "raw") <- nmrRaw
        nmrPos <- transformValues(
            nmrSim, method = "atnv", name = "atnv", verbose = FALSE
        )
        valsAfter <- SummarizedExperiment::assay(nmrPos, "atnv")
        expect_true(all(valsAfter[!is.na(valsAfter)] > 0))
        nmrLog <- transformValues(nmrPos, method = "log", verbose = FALSE)
        expect_identical(
            layers(nmrLog)$scale[layers(nmrLog)$name == "transformed"], "log"
        )
    }

    ## ALR with explicit `referenceFeature`, glog explicit `lambda`, and guards.
    exAlrFeat <- transformValues(
        ex, method = "alr", from = "normalized",
        referenceFeature = rownames(ex)[1L], verbose = FALSE
    )
    expect_s4_class(exAlrFeat, "MastroExperiment")
    expect_error(
        transformValues(
            ex, method = "alr", from = "normalized",
            referenceFeature = "NO_SUCH_FEATURE", verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_s4_class(
        transformValues(
            ex, method = "glog", from = "normalized",
            lambda = 250, verbose = FALSE
        ),
        "MastroExperiment"
    )
    expect_error(
        transformValues(
            ex, method = "glog", from = "normalized",
            lambda = -1, verbose = FALSE
        ),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.transSqrt(matrix(c(-1, 4), nrow = 1L)),
        class = "mastro_error_assumption"
    )

    ## Optional backends: `vsn` and `zCompositions` (`cmultRepl`).
    if (requireNamespace("vsn", quietly = TRUE)) {
        exVsn <- suppressMessages(transformValues(
            ex, method = "vsn", from = "normalized", verbose = FALSE
        ))
        expect_s4_class(exVsn, "MastroExperiment")
        expect_error(
            transformValues(
                ex[seq_len(20L), ], method = "vsn",
                from = "normalized", verbose = FALSE
            ),
            class = "mastro_error_requirement"
        )
    }
    if (requireNamespace("zCompositions", quietly = TRUE)) {
        ## Compact complete positive matrix with one zero for `cmultRepl`.
        zcSim <- simulateMetabolomics(
            nFeatures = 24L, nSamplesPerGroup = 4L, nBatches = 1L,
            includeBlanks = FALSE, includeDilutionSeries = FALSE,
            mnarRate = 0, marRate = 0, seed = 61L
        )
        zMat <- SummarizedExperiment::assay(zcSim, "raw")
        zMat[1L, 1L] <- 0
        SummarizedExperiment::assay(zcSim, "raw") <- zMat
        expect_warning(
            exZc <- suppressMessages(transformValues(
                zcSim, method = "clr", zeroMethod = "cmultRepl",
                verbose = FALSE
            )),
            class = "mastro_warning_assumption"
        )
        expect_s4_class(exZc, "MastroExperiment")
    }
})

## ---- Every worker learns strictly from `fitOn` ----

test_that("fitted transformations learn from fitOn and apply to all", {
    d <- fitOnToyData()
    mat <- d$values
    sub <- c(1L, 3L, 5L, 7L, 9L)
    runWith <- function(worker) {
        function(cols, fitOn) {
            args <- list(mat[, cols], fitOn = fitOn)
            do.call(worker, Filter(Negate(is.null), args))
        }
    }
    ## Log: offset = 0 when all fitOn values are strictly positive; when a
    ## non-positive value enters fitOn, offset = half the 1st percentile of
    ## positive values in fitOn alone.
    expect_equal(
        MastroLab:::.transLog(mat, fitOn = sub)$values,
        log2(mat),
        tolerance = 1e-12
    )
    matZero <- mat
    matZero[1L, sub[1L]] <- 0
    posSub <- matZero[, sub]
    offset <- 0.5 * unname(stats::quantile(posSub[posSub > 0], probs = 0.01))
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(matZero[, cols], fitOn = fitOn)
            do.call(MastroLab:::.transLog, Filter(Negate(is.null), args))
        },
        ncol(matZero), sub,
        byHand = log2(matZero + offset)
    )
    ## glog: lambda fitted on the subset alone, then the formula for all.
    lam <- MastroLab:::.transGlog(mat[, sub])$learned$lambda
    expectFitOnContract(
        runWith(MastroLab:::.transGlog), ncol(mat), sub,
        byHand = log2(mat + sqrt(mat^2 + lam))
    )
    ## Box-Cox and Yeo-Johnson: one power per feature from the subset alone.
    bcPow <- suppressWarnings(
        MastroLab:::.transBoxCox(mat[, sub])
    )$learned$powers
    expectFitOnContract(
        runWith(MastroLab:::.transBoxCox), ncol(mat), sub,
        byHand = (mat^bcPow - 1) / bcPow
    )
    yjPow <- suppressWarnings(
        MastroLab:::.transYeoJohnson(mat[, sub])
    )$learned$powers
    expectFitOnContract(
        runWith(MastroLab:::.transYeoJohnson), ncol(mat), sub,
        byHand = ((mat + 1)^yjPow - 1) / yjPow
    )
    ## ATNV via mrbin::atnv(): fitOn samples never depend on samples outside
    ## fitOn, and each held-out sample is transformed independently with fitOn.
    if (requireNamespace("mrbin", quietly = TRUE)) {
        shifted <- mat - 300
        atnvHand <- shifted
        atnvHand[, sub] <- t(mrbin::atnv(t(shifted[, sub]), verbose = FALSE))
        for (j in setdiff(seq_len(ncol(shifted)), sub)) {
            one <- t(mrbin::atnv(t(shifted[, c(sub, j)]), verbose = FALSE))
            atnvHand[, j] <- one[, ncol(one)]
        }
        expectFitOnContract(
            function(cols, fitOn) {
                args <- list(shifted[, cols], fitOn = fitOn)
                do.call(MastroLab:::.transATNV, Filter(Negate(is.null), args))
            },
            ncol(mat), sub, byHand = atnvHand
        )
    }
})

test_that("rankINT scores every sample against the fitOn samples", {
    skipIfFastTests()
    ## Feature F1, fitOn = S1..S4 (values 10, 20, 30, 40; n = 4).
    ## Blom score = qnorm((r - 3/8) / (n + 1/4)).
    ## S5 = 25 lies between ranks 2 and 3: r = 2.5.
    ## S6 = 20 equals S2: r = 2, the same score as S2.
    ## S7 = 5 is below every reference value: r = 0.5.
    mat <- rbind(F1 = c(10, 20, 30, 40, 25, 20, 5))
    colnames(mat) <- paste0("S", seq_len(7L))
    res <- MastroLab:::.transRankINT(mat, fitOn = 1:4)$values
    blom <- function(r, n) stats::qnorm((r - 3 / 8) / (n + 1 / 4))
    expect_equal(
        unname(res[1L, ]), blom(c(1, 2, 3, 4, 2.5, 2, 0.5), 4)
    )
    expect_false(is.unsorted(res[1L, order(mat[1L, ])]))
    ## With every sample in fitOn it is the usual Blom transformation,
    ## average ranks for ties.
    expect_equal(
        unname(MastroLab:::.transRankINT(mat)$values[1L, ]),
        blom(unname(rank(mat[1L, ])), 7)
    )

    d <- fitOnToyData()
    sub <- c(1L, 3L, 5L, 7L, 9L)
    holes <- d$values
    holes[4L, c(1L, 2L)] <- NA
    expectFitOnContract(
        function(cols, fitOn) {
            args <- list(holes[, cols], fitOn = fitOn)
            do.call(MastroLab:::.transRankINT, Filter(Negate(is.null), args))
        },
        ncol(holes), sub
    )

    ## Registered `fitOn = "study"`: through the verb, the study samples get
    ## the scores of a transformation of the study samples alone.
    ex <- exampleData()
    study <- SummarizedExperiment::colData(ex)$sampleType == "study"
    viaVerb <- SummarizedExperiment::assay(
        transformValues(ex, method = "rankINT", verbose = FALSE),
        "transformed"
    )
    raw <- SummarizedExperiment::assay(ex, "raw")
    expect_equal(
        viaVerb[, study], MastroLab:::.transRankINT(raw[, study])$values
    )
})

## A feature with fewer than 2 observed values in the fitOn samples has no
## reference distribution: rankINT sets it to 0 in every observed sample
## (e.g., with fitOn = "study", a feature seen only in QCs receives all-zero
## scores), and a classed warning names the features in the log record.
test_that("rankINT says which features it could not rank", {
    mat <- rbind(
        F1 = c(10, 20, 30, 40, 25),
        F2 = c(NA, NA, NA, 15, 30),
        F3 = c(NA, NA, NA, NA, 12),
        F4 = c(5, 6, 7, 8, 9)
    )
    colnames(mat) <- paste0("S", seq_len(5L))
    expect_warning(
        res <- MastroLab:::.transRankINT(mat, fitOn = 1:4),
        "2 feature\\(s\\).*\"F2\", \"F3\"",
        class = "mastro_warning_requirement"
    )
    ## F2 (1 fitOn value) and F3 (none): 0 in every observed sample; F1 and
    ## F4 are ranked.
    expect_identical(unname(res$values["F2", ]), c(NA, NA, NA, 0, 0))
    expect_identical(unname(res$values["F3", ]), c(NA, NA, NA, NA, 0))
    expect_identical(res$learned$unrankedFeatures, c("F2", "F3"))
    expect_no_warning(MastroLab:::.transRankINT(mat[c("F1", "F4"), ]))
    ## Through the verb: the warning is in the step's log record.
    x <- MastroExperiment(mat, scale = "linear", verbose = FALSE)
    out <- suppressWarnings(
        transformValues(x, "rankINT", verbose = FALSE)
    )
    recs <- provenance(out, asList = TRUE)
    expect_match(
        recs[[length(recs)]]$warnings, "could not be ranked", all = FALSE
    )
})

test_that("VSN is silent on features missing in the calibrated samples", {
    skip_if_not_installed("vsn")
    mat <- fitOnToyData()$values
    sub <- c(1L, 3L, 5L, 7L, 9L)
    mat[1:2, -sub] <- NA_real_
    expect_no_warning(res <- suppressMessages(
        MastroLab:::.transVSN(mat, fitOn = sub)
    ))
    expect_true(all(is.na(res$values[1:2, -sub])))
    expect_false(anyNA(res$values[-(1:2), ]))
})

test_that("VSN is fitted on fitOn and calibrates the others towards it", {
    skip_if_not_installed("vsn")
    d <- fitOnToyData()
    mat <- d$values
    sub <- c(1L, 3L, 5L, 7L, 9L)
    rest <- setdiff(seq_len(ncol(mat)), sub)
    ## By hand: two direct vsn calls.
    fit <- vsn::vsn2(mat[, sub], verbose = FALSE)
    towards <- vsn::vsn2(mat[, rest], reference = fit, verbose = FALSE)
    byHand <- mat
    byHand[, sub] <- vsn::predict(fit, newdata = mat[, sub])
    byHand[, rest] <- vsn::predict(towards, newdata = mat[, rest])
    res <- suppressMessages(MastroLab:::.transVSN(mat, fitOn = sub))
    expect_equal(res$values, byHand)
    ## The stored calibration covers every sample, so it can be applied to
    ## other rows (the internal standards).
    again <- MastroLab:::.transVSN(mat[1:3, ], learned = res$learned)
    expect_equal(again$values, byHand[1:3, ])
    ## Default = all samples = a plain vsn2 fit.
    full <- vsn::vsn2(mat, verbose = FALSE)
    expect_equal(
        suppressMessages(MastroLab:::.transVSN(mat))$values,
        vsn::predict(full, newdata = mat), ignore_attr = TRUE
    )
    expect_equal(
        suppressMessages(MastroLab:::.transVSN(mat))$values,
        suppressMessages(
            MastroLab:::.transVSN(mat, fitOn = seq_len(ncol(mat)))
        )$values
    )
})

## ---- Nothing changes requested parameters silently ----

test_that("CLR with missing values warns and keeps its numbers", {
    ## Three identical samples; s3 misses its 15 lowest features of 50.
    base <- 2^seq(1, 10, length.out = 50L)
    mat <- cbind(s1 = base, s2 = base, s3 = base)
    rownames(mat) <- paste0("F", seq_len(50L))
    complete <- MastroLab:::.transCLR(mat)
    expect_no_warning(MastroLab:::.transCLR(mat))
    expect_identical(complete$learned$nMissing, 0L)
    mat[seq_len(15L), "s3"] <- NA
    expect_warning(
        res <- MastroLab:::.transCLR(mat),
        regexp = "15 value", class = "mastro_warning_assumption"
    )
    expect_identical(res$learned$nMissing, 15L)
    ## Each sample is centered on the mean log2 of its observed features.
    expect_equal(
        res$values[, "s3"],
        log2(mat[, "s3"]) - mean(log2(mat[16:50, "s3"]))
    )
    ## Applying a stored centering (the internal-standard pass) is silent.
    expect_no_warning(MastroLab:::.transCLR(mat, learned = res$learned))
})

test_that("power transformations name the features they could not fit", {
    ## F1 has two observed values, F3 is constant: no power can be fitted.
    mat <- rbind(
        F1 = c(5, 9, NA, NA, NA, NA),
        F2 = c(50, 400, 30, 900, 70, 2000),
        F3 = c(7, 7, 7, 7, 7, 7)
    )
    colnames(mat) <- paste0("S", seq_len(6L))
    yjWarn <- character()
    yj <- withCallingHandlers(
        MastroLab:::.transYeoJohnson(mat),
        mastro_warning_assumption = function(w) {
            yjWarn <<- c(yjWarn, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_match(yjWarn, "could not fit a power for 2", all = FALSE)
    expect_match(yjWarn, "\"F1\", \"F3\"", all = FALSE)
    expect_identical(yj$learned$fallbackFeatures, c("F1", "F3"))
    ## The numbers are unchanged: lambda = 1 leaves the values as they are.
    expect_equal(unname(yj$learned$powers[c("F1", "F3")]), c(1, 1))
    expect_equal(yj$values["F1", 1:2], mat["F1", 1:2])

    bcWarn <- character()
    bc <- withCallingHandlers(
        MastroLab:::.transBoxCox(mat),
        mastro_warning_assumption = function(w) {
            bcWarn <<- c(bcWarn, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    expect_match(bcWarn, "\"F1\", \"F3\"", all = FALSE)
    expect_identical(bc$learned$fallbackFeatures, c("F1", "F3"))
    ## lambda = 0 is the natural log.
    expect_equal(bc$values["F1", 1:2], log(mat["F1", 1:2]))
    expect_identical(
        suppressWarnings(
            MastroLab:::.transBoxCox(mat["F2", , drop = FALSE])
        )$learned$fallbackFeatures,
        character()
    )
})

test_that("atnv wraps mrbin::atnv() faithfully and preserves positives/NAs", {
    skipIfFastTests()
    skip_if_not_installed("mrbin")
    mat <- rbind(
        F1 = c(-30, -10, 0, 5, 20, 100, 500, 1000),
        F2 = c(10, 20, 30, 40, 50, 60, 70, 80)
    )
    colnames(mat) <- paste0("S", seq_len(8L))
    expect_no_warning(res <- MastroLab:::.transATNV(mat))
    ref <- t(mrbin::atnv(t(mat), verbose = FALSE))
    dimnames(ref) <- dimnames(mat)
    expect_equal(res$values, ref)
    expect_identical(res$values["F1", 4:8], mat["F1", 4:8])
    expect_identical(res$values["F2", ], mat["F2", ])
    expect_true(all(res$values > 0))
    expect_identical(rank(res$values["F1", 1:3]), rank(mat["F1", 1:3]))
    expect_identical(res$learned$backend, "mrbin")
    expect_identical(res$learned$nReplaced, 3L)

    ## Preserves NAs while keeping all observed positives untouched.
    matNA <- mat
    matNA["F1", 2L] <- NA_real_
    resNA <- MastroLab:::.transATNV(matNA)
    expect_true(is.na(resNA$values["F1", 2L]))
    expect_true(all(resNA$values[!is.na(matNA)] > 0))
    expect_identical(resNA$values["F1", 4:8], matNA["F1", 4:8])

    ## Accepts scalar or per-sample noiseLevels and rejects invalid values.
    resNoise <- MastroLab:::.transATNV(mat, noiseLevels = 2)
    refNoise <- t(mrbin::atnv(
        t(mat), noiseLevels = rep(2, ncol(mat)), verbose = FALSE
    ))
    dimnames(refNoise) <- dimnames(mat)
    expect_equal(resNoise$values, refNoise)
    expect_error(
        MastroLab:::.transATNV(mat, noiseLevels = -1),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.transATNV(mat, noiseLevels = c(1, 2)),
        class = "mastro_error_input"
    )

    ## Rejects matrices with no positive values to anchor the affine map.
    expect_error(
        MastroLab:::.transATNV(-abs(mat) - 1),
        class = "mastro_error_assumption"
    )

    ## The verb runs ATNV end to end without a warning.
    nmrSim <- simulateMetabolomics(
        nFeatures = 30L, nSamplesPerGroup = 5L, platform = "NMR", seed = 7L
    )
    expect_no_warning(
        nmrPos <- transformValues(
            nmrSim, method = "atnv", name = "atnv", verbose = FALSE
        )
    )
    expect_true(all(
        SummarizedExperiment::assay(nmrPos, "atnv")[
            !is.na(SummarizedExperiment::assay(nmrPos, "atnv"))
        ] > 0
    ))
})

## ---- Registry entries cite each method's own paper ----

test_that("Box-Cox and Yeo-Johnson cite their original papers", {
    ## Box & Cox (1964) J R Stat Soc B 26:211; Yeo & Johnson (2000)
    ## Biometrika 87:954.
    expect_identical(
        MastroLab:::.method("transformation", "boxCox")$citation,
        "doi:10.1111/j.2517-6161.1964.tb00553.x"
    )
    expect_identical(
        MastroLab:::.method("transformation", "yeoJohnson")$citation,
        "doi:10.1093/biomet/87.4.954"
    )
})

test_that("glog, CLR and ALR layers record the base of their logarithm", {
    skipIfFastTests()
    ## All three workers compute base-2 logarithms, so a doubling is one unit:
    ## glog2(x) = log2(x + sqrt(x^2 + lambda)) -> log2(2x) for x >> lambda,
    ## so glog2(2e6) - glog2(1e6) = 1 (lambda = 1);
    ## CLR: clr(8) - clr(2) within one sample = log2(8 / 2) = 2.
    big <- matrix(c(1e6, 2e6), nrow = 2L, ncol = 1L)
    g <- MastroLab:::.transGlog(big, lambda = 1)
    expect_equal(g$values[2L, 1L] - g$values[1L, 1L], 1, tolerance = 1e-9)
    expect_identical(g$learned$base, 2)
    comp <- matrix(c(8, 2, 4, 4), nrow = 4L, ncol = 1L)
    cl <- suppressWarnings(MastroLab:::.transCLR(comp))
    expect_equal(cl$values[1L, 1L] - cl$values[2L, 1L], 2)
    expect_identical(cl$learned$base, 2)

    ## Through the verb the layer carries the base, so a log-scale form that
    ## needs it (half-minimum imputation) runs instead of refusing.
    ex <- exampleData(includeIS = FALSE)
    for (m in c("glog", "clr")) {
        tr <- suppressWarnings(transformValues(ex, m, verbose = FALSE))
        expect_identical(layers(tr)$logBase, c(NA, 2), info = m)
    }
    exIS <- exampleData()
    al <- suppressWarnings(transformValues(exIS, "alr", verbose = FALSE))
    expect_identical(layers(al)$logBase, c(NA, 2))
    gl <- suppressWarnings(transformValues(ex, "glog", verbose = FALSE))
    imp <- suppressWarnings(imputeMissing(gl, "halfMin", verbose = FALSE))
    expect_identical(layers(imp)$logBase, c(NA, 2, 2))
})

test_that("log and vsn transformation fits exclude blank injections", {
    skipIfFastTests()
    ex <- exampleData()
    mat <- SummarizedExperiment::assay(ex, "raw")
    mat[!is.finite(mat)] <- stats::median(mat, na.rm = TRUE)
    SummarizedExperiment::assay(ex, "raw") <- mat
    blanks <- SummarizedExperiment::colData(ex)$sampleType %in%
        c("processBlank", "solventBlank")
    study <- SummarizedExperiment::colData(ex)$sampleType == "study"
    expect_true(any(blanks))

    exPert <- ex
    pMat <- SummarizedExperiment::assay(exPert, "raw")
    pMat[, blanks] <- pMat[, blanks] * 1e-5
    SummarizedExperiment::assay(exPert, "raw") <- pMat

    l1 <- transformValues(ex, "log", verbose = FALSE)
    l2 <- transformValues(exPert, "log", verbose = FALSE)
    expect_identical(
        SummarizedExperiment::assay(l1, "transformed")[, study],
        SummarizedExperiment::assay(l2, "transformed")[, study]
    )
    expect_identical(
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(l1, "internal_standards"),
            "transformed"
        )[, study],
        SummarizedExperiment::assay(
            SingleCellExperiment::altExp(l2, "internal_standards"),
            "transformed"
        )[, study]
    )

    skip_if_not_installed("vsn")
    v1 <- transformValues(ex, "vsn", verbose = FALSE)
    v2 <- transformValues(exPert, "vsn", verbose = FALSE)
    expect_equal(
        SummarizedExperiment::assay(v1, "transformed")[, study],
        SummarizedExperiment::assay(v2, "transformed")[, study],
        tolerance = 1e-12
    )
})
