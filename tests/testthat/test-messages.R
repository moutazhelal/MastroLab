test_that("structured error and warning helpers attach condition classes", {
    expect_error(
        MastroLab:::.mastroAbort("Bad input.", class = "mastro_error_input"),
        class = "mastro_error_input"
    )
    expect_error(
        MastroLab:::.mastroAbort(
            "Missing QC.",
            class = "mastro_error_requirement"
        ),
        class = "mastro_error"
    )
    expect_warning(
        MastroLab:::.mastroWarn("Order note.", class = "mastro_warning_order"),
        class = "mastro_warning_order"
    )
    expect_silent(MastroLab:::.mastroInform("Quiet.", verbose = FALSE))
    expect_message(MastroLab:::.mastroInform("Loud.", verbose = TRUE), "Loud")
})

test_that(".formatExamples caps output at maxItems and counts remainder", {
    expect_identical(MastroLab:::.formatExamples(character()), "none")
    expect_identical(
        MastroLab:::.formatExamples(c("S1", "S2")),
        '"S1", "S2"'
    )
    seven <- paste0("S", seq_len(7))
    expect_identical(
        MastroLab:::.formatExamples(seven, maxItems = 3L),
        '"S1", "S2", "S3", and 4 more'
    )
})

## Errors must report the exported verb call rather than internal helpers.
test_that("errors are reported from the exported function the user called", {
    skipIfFastTests()
    calledFrom <- function(expr) {
        err <- tryCatch(expr, error = function(e) e)
        deparse(conditionCall(err)[[1L]])
    }
    ex <- exampleData()
    xLog <- transformValues(ex, "log", verbose = FALSE)
    ## .resolveLayer(), .method(), .methodArgs() and .preflight() raise these.
    expect_identical(
        calledFrom(normalizeSamples(xLog, "totalSum")), "normalizeSamples"
    )
    expect_identical(
        calledFrom(normalizeSamples(ex, "noSuchMethod")), "normalizeSamples"
    )
    expect_identical(
        calledFrom(normalizeSamples(ex, "pqn", refrence = "pooledQC")),
        "normalizeSamples"
    )
    expect_identical(
        calledFrom(transformValues(ex, "log", from = "noSuchLayer")),
        "transformValues"
    )
    bare <- MastroExperiment(
        SummarizedExperiment::assay(ex, "raw"), verbose = FALSE
    )
    expect_identical(calledFrom(correctDrift(bare, "loess")), "correctDrift")
    ## A namespaced call and a pipeline are reported from what was typed.
    expect_identical(
        calledFrom(MastroLab::normalizeSamples(xLog, "totalSum")),
        "MastroLab::normalizeSamples"
    )
    pipe <- mastroPipeline(normalizeSamples = "totalSum")
    expect_identical(
        calledFrom(pretreat(xLog, pipe, verbose = FALSE)), "pretreat"
    )
    shown <- tryCatch(
        normalizeSamples(xLog, "totalSum"),
        error = function(e) cli::ansi_strip(format(e))
    )
    expect_match(shown[1L], "Error in `normalizeSamples()`", fixed = TRUE)
    expect_no_match(shown, "resolveLayer", fixed = TRUE)
    ## A helper called directly (no exported function on the stack) reports
    ## the helper itself as the caller.
    expect_identical(
        calledFrom(MastroLab:::.method("normalization", "noSuchMethod")),
        "MastroLab:::.method"
    )
})

test_that(".mastroWarn records what it showed for the step's log record", {
    MastroLab:::.resetWarningLog()
    expect_warning(
        MastroLab:::.mastroWarn(
            "Note {1 + 1}.", class = "mastro_warning_order"
        ),
        class = "mastro_warning_order"
    )
    expect_identical(MastroLab:::.warningLog$messages, "Note 2.")
    MastroLab:::.resetWarningLog()
    expect_length(MastroLab:::.warningLog$messages, 0L)
})

test_that(".withoutWarning silences the named warning and no other", {
    backend <- function() {
        warning("2 variables will be removed")
        warning("the fit did not converge")
        "fit"
    }
    shown <- capture_warnings(
        res <- MastroLab:::.withoutWarning(backend(), "will be removed")
    )
    expect_identical(shown, "the fit did not converge")
    expect_identical(res, "fit")
    ## The text is compared as it is written, not as a pattern.
    expect_warning(
        MastroLab:::.withoutWarning(warning("zXdelete"), "z.delete"),
        "zXdelete"
    )
    ## The message can hold a name that is not valid in the session.
    expect_silent(MastroLab:::.withoutWarning(
        warning("variables will be removed: cr\xe8me"), "will be removed"
    ))
    expect_error(
        MastroLab:::.withoutWarning(stop("backend failed"), "backend"),
        "backend failed"
    )
})
