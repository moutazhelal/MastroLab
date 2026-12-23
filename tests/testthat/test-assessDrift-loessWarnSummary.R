## Base-R stats::loess() numerical warnings from held-out trend smoothness
## checks are aggregated into one classed package warning
## (mastro_warning_backend) per call naming the count, methods, and batches,
## with bit-identical fitted values and scores and without silencing unrelated
## warnings.

captureAllWarnings <- function(expr) {
    warns <- list()
    val <- withCallingHandlers(
        expr,
        warning = function(w) {
            warns[[length(warns) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    list(value = val, warnings = warns)
}

makeLoessWarnCohort <- function(nFeat = 6L, nQCPerBatch = 6L, seed = 1010L) {
    nStudyPerBatch <- 4L
    nPerBatch <- nQCPerBatch + nStudyPerBatch
    nTot <- 2L * nPerBatch
    withr::with_seed(seed, {
        mat <- matrix(
            stats::rlnorm(nFeat * nTot, meanlog = 9, sdlog = 0.25),
            nrow = nFeat, ncol = nTot
        )
    })
    sType <- rep(
        c(
            "pooledQC", "study", "pooledQC", "study", "pooledQC",
            "study", "pooledQC", "study",
            rep("pooledQC", nQCPerBatch - 4L)
        ),
        times = 2L
    )
    batch <- rep(c("B1", "B2"), each = nPerBatch)
    ord <- rep(seq_len(nPerBatch), times = 2L)
    grp <- rep(NA_character_, nTot)
    grp[sType == "study"] <- rep(c("control", "treated"), length.out = 8L)
    dimnames(mat) <- list(
        sprintf("F%02d", seq_len(nFeat)),
        sprintf("S%02d", seq_len(nTot))
    )
    cd <- data.frame(
        sampleType = sType, batch = batch, injectionOrder = ord,
        group = grp, row.names = colnames(mat), stringsAsFactors = FALSE
    )
    MastroExperiment(mat, colData = cd, verbose = FALSE)
}

isRawLoessWarn <- function(w) {
    if (inherits(w, "mastro_warning")) {
        return(FALSE)
    }
    cl <- conditionCall(w)
    fn <- if (is.call(cl)) paste(deparse(cl[[1L]]), collapse = "") else ""
    fn %in% c("simpleLoess", "loess", "stats::loess", "predLoess") ||
        grepl(
            "pseudoinverse used|neighborhood radius|reciprocal condition",
            conditionMessage(w)
        )
}

test_that("assessDrift aggregates base-R loess warnings into 1 classed warn", {
    skipIfFastTests()
    sim <- makeLoessWarnCohort()
    cap <- captureAllWarnings(assessDrift(
        sim, candidates = c("none", "linear", "loess"),
        nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    rawLoess <- Filter(isRawLoessWarn, cap$warnings)
    pkgLoess <- Filter(
        function(w) inherits(w, "mastro_warning_backend"), cap$warnings
    )
    expect_length(rawLoess, 0L)
    expect_length(pkgLoess, 1L)
    if (length(pkgLoess) == 1L) {
        expect_s3_class(pkgLoess[[1L]], "mastro_warning")
        msg <- conditionMessage(pkgLoess[[1L]])
        expect_match(
            msg, "stats::loess\\(\\)`? raised [0-9]+ numerical warning"
        )
        nReported <- as.integer(sub(
            ".*raised ([0-9]+) numerical warning.*", "\\1", msg
        ))
        expect_gt(nReported, 5L)
        expect_match(msg, "\"none\"", fixed = TRUE)
        expect_match(msg, "\"linear\"", fixed = TRUE)
        expect_match(msg, "\"loess\"", fixed = TRUE)
        expect_match(msg, "\"B1\"", fixed = TRUE)
        expect_match(msg, "\"B2\"", fixed = TRUE)
    }

    tbl <- results(cap$value, "assessDrift")$table
    expect_true(all(is.finite(tbl$heldOutMedianRSD)))
    expect_true(all(is.finite(tbl$withinBatchTrendRSD)))
    expect_true(all(tbl$withinBatchTrendRSD >= 0))
})

test_that("assessPipelines emits at most 1 classed loess summary warning", {
    skipIfFastTests()
    sim <- makeLoessWarnCohort()
    cap <- captureAllWarnings(assessPipelines(
        sim,
        drift = c("none", "linear"),
        transformation = c("none", "log"),
        nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    rawLoess <- Filter(isRawLoessWarn, cap$warnings)
    pkgLoess <- Filter(
        function(w) inherits(w, "mastro_warning_backend"), cap$warnings
    )
    expect_length(rawLoess, 0L)
    expect_length(pkgLoess, 1L)

    if (length(pkgLoess) == 1L) {
        msg <- conditionMessage(pkgLoess[[1L]])
        expect_match(
            msg, "stats::loess\\(\\)`? raised [0-9]+ numerical warning"
        )
        expect_match(msg, "\"B1\"", fixed = TRUE)
        expect_match(msg, "\"B2\"", fixed = TRUE)
    }

    tbl <- results(cap$value, "assessPipelines")$table
    expect_true(all(is.finite(tbl$heldOutRmsRSD)))
})

test_that("non-loess and MastroLab warnings are never silenced", {
    wCustom <- simpleWarning("unrelated warning message")
    wMastro <- structure(
        list(message = "pseudoinverse used inside MastroLab note"),
        class = c("mastro_warning_assumption", "mastro_warning",
                  "warning", "condition")
    )
    wLoess <- simpleWarning("pseudoinverse used at 9")
    expect_false(MastroLab:::.isBaseLoessWarning(wCustom))
    expect_false(MastroLab:::.isBaseLoessWarning(wMastro))
    expect_true(MastroLab:::.isBaseLoessWarning(wLoess))

    ## A cohort without base-R loess warnings raises 0 mastro_warning_backend.
    simClean <- makeLoessWarnCohort(nFeat = 6L, nQCPerBatch = 5L, seed = 1011L)
    capClean <- captureAllWarnings(assessDrift(
        simClean, candidates = c("none", "linear"),
        nBoot = 10L, seed = 1L, verbose = FALSE
    ))
    pkgClean <- Filter(
        function(w) inherits(w, "mastro_warning_backend"), capClean$warnings
    )
    expect_length(pkgClean, 0L)
})

test_that("an undefined error of the smoother is counted, not leaked", {
    inj <- c(11, 17, 36, 39, 40)
    y <- c(102.8, 96.6, 96.5, 101.8, 103.8)
    direct <- captureAllWarnings(
        stats::loess(y ~ inj, span = 0.75, degree = 1L)
    )
    texts <- vapply(direct$warnings, conditionMessage, character(1))
    skip_if_not(any(grepl("NaNs produced", texts, fixed = TRUE)))
    tracker <- MastroLab:::.newLoessWarnTracker()
    run <- captureAllWarnings(MastroLab:::.batchLoessSmoothRSD(
        y, inj, loessTracker = tracker, methodId = "none", batchId = "B1"
    ))
    expect_length(run$warnings, 0L)
    expect_identical(tracker$count, length(direct$warnings))
    sm <- stats::fitted(direct$value)
    expect_equal(run$value, 100 * stats::sd(sm) / mean(sm))
})
