## The verbs that compare groups say when the compared samples come from several
## batches and batch is not in the model.

batchCohort <- function(batch, group = rep(c("control", "treated"), 8L)) {
    set.seed(11L)
    n <- length(group)
    mat <- matrix(
        2^stats::rnorm(20L * n, mean = 12, sd = 0.4), nrow = 20L, ncol = n,
        dimnames = list(sprintf("F%02d", 1:20), sprintf("S%02d", seq_len(n)))
    )
    cd <- data.frame(
        sampleType = "study", group = group, row.names = colnames(mat)
    )
    cd$batch <- batch
    x <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    transformValues(x, method = "log", verbose = FALSE)
}

## The text of the messages about batch (class "mastro_message_batch").
batchMessages <- function(expr) {
    out <- character()
    withCallingHandlers(expr, message = function(m) {
        if (inherits(m, "mastro_message_batch")) {
            out <<- c(out, gsub("\\s+", " ", conditionMessage(m)))
        }
        invokeRestart("muffleMessage")
    }, warning = function(w) invokeRestart("muffleWarning"))
    out
}

contrast <- c("treated", "control")
twoBatches <- rep(c("B1", "B2"), times = c(6L, 10L))

test_that("a test over several batches without batch in the model says so", {
    x <- batchCohort(twoBatches)
    msg <- batchMessages(testContrast(x, contrast = contrast))
    expect_length(msg, 1L)
    expect_match(msg, "come from 2 batches", fixed = TRUE)
    expect_match(msg, "Add `covariates = \"batch\"`", fixed = TRUE)
    ## Row-wise methods take no covariates, so the engine is named as well.
    msg <- batchMessages(testContrast(x, contrast = contrast, method = "welch"))
    expect_match(msg, "`method = \"limma\"` and `covariates", fixed = TRUE)
    msg <- batchMessages(testANOVA(x))
    expect_length(msg, 1L)
    expect_match(msg, "come from 2 batches", fixed = TRUE)
})

test_that("nothing is said when batch is in the model or there is one batch", {
    x <- batchCohort(twoBatches)
    expect_length(batchMessages(
        testContrast(x, contrast = contrast, covariates = "batch")
    ), 0L)
    expect_length(batchMessages(testANOVA(x, covariates = "batch")), 0L)
    expect_length(batchMessages(
        testContrast(x, contrast = contrast, verbose = FALSE)
    ), 0L)
    one <- batchCohort(rep("B1", 16L))
    expect_length(batchMessages(testContrast(one, contrast = contrast)), 0L)
    none <- batchCohort(NULL)
    expect_length(batchMessages(testContrast(none, contrast = contrast)), 0L)
    ## The compared groups lie in one batch, the third group in another.
    third <- batchCohort(
        rep(c("B1", "B2"), times = c(12L, 6L)),
        c(rep(contrast, 6L), rep("other", 6L))
    )
    expect_length(batchMessages(testContrast(third, contrast = contrast)), 0L)
})

test_that("batch and group that cannot be separated are named as such", {
    x <- batchCohort(rep(c("B1", "B2"), each = 8L), rep(contrast, each = 8L))
    msg <- batchMessages(testContrast(x, contrast = contrast))
    expect_match(msg, "cannot be separated in these samples", fixed = TRUE)
    expect_false(grepl("covariates", msg, fixed = TRUE))
})

test_that("assessRobustness() says it once for all pipelines", {
    x <- batchCohort(twoBatches)
    run <- function(...) {
        batchMessages(assessRobustness(
            x, contrast = contrast, from = "raw",
            normalization = c("none", "median"), transformation = "log", ...
        ))
    }
    msg <- run()
    expect_length(msg, 1L)
    expect_match(msg, "come from 2 batches", fixed = TRUE)
    expect_length(run(covariates = "batch"), 0L)
})
