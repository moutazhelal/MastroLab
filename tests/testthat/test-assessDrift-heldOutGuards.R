## Held-out pooled QC minimum guards: the minimum counts held-out QCs in
## total across batches rather than per batch; with five or more held-out
## QCs the check scores as expected; and the batch check is unaffected by
## the drift check's refusal.

## Batches of 5 and 4 pooled QCs: 3 + 2 held out, 5 in total, and fewer
## than the minimum in either batch.
inTotalRun <- function() {
    out <- suppressWarnings(assessDrift(
        qcRun(c(5L, 4L), seed = 41L), candidates = c("none", "linear", "loess"),
        nBoot = 200L, seed = 3L, verbose = FALSE
    ))
    results(out, "assessDrift")
}

test_that("the minimum counts held-out QCs in total, not per batch", {
    skipIfFastTests()
    res <- inTotalRun()
    expect_identical(res$diagnostics$nEvaluatedQCs, 5L)
    expect_true(res$ranked)
    expect_false(res$diagnostics$tooFewHeldOutQCs)
    expect_identical(res$nResamples, 200L)
    expect_no_match(flatText(res$summary), "too few", fixed = TRUE)
})

test_that("five or more held-out QCs produce the expected scores and margin", {
    skipIfFastTests()
    ## Known answer under within-batch pooled held-out QC RSD with
    ## deduplicated multi-batch bootstrap draws (5 held-out QCs across 2
    ## batches of 5 and 4 QCs): scores, intervals of the differences from
    ## the best, margin, and top group. The folds of the smaller batch fit
    ## LOESS on 3 QCs with a gap, where the noise gain is bounded.
    res <- inTotalRun()
    tbl <- res$table
    expect_identical(tbl$candidate, c("none", "linear", "loess"))
    expect_equal(
        tbl$primaryScore, c(17.76778142, 8.80505133, 14.07591148),
        tolerance = 1e-8
    )
    expect_equal(
        tbl$ciLower, c(7.2138632796, 0, 2.7013519573), tolerance = 1e-8
    )
    expect_equal(
        tbl$ciUpper, c(12.6067103305, 0, 7.6515973028), tolerance = 1e-8
    )
    expect_equal(res$marginAbs, 0.8962730085, tolerance = 1e-8)
    expect_identical(res$topGroup, "linear")
})

test_that("the batch check with three pooled QCs reports its scores", {
    ## Batches of 2 and 1 pooled QCs on log values: the batch check holds
    ## every QC out in turn and shows its numbers; the drift check's minimum
    ## does not apply to batch assessment.
    x <- transformValues(qcRun(c(2L, 1L), seed = 21L), "log", verbose = FALSE)
    res <- results(suppressWarnings(assessBatch(
        x, candidates = c("none", "limmaBatch"), nBoot = 50L, seed = 1L,
        verbose = FALSE
    )), "assessBatch")
    expect_identical(res$diagnostics$nEvaluatedQCs, 3L)
    expect_true(all(res$table$status == "ok"))
    expect_true(all(is.finite(res$table$primaryScore)))
    expect_true(res$diagnostics$numbersOnly)
    expect_null(res$diagnostics$tooFewHeldOutQCs)
    expect_null(res$diagnostics$minHeldOutQCs)
    expect_null(res$diagnostics$qcsPerBatchNeeded)
    expect_no_match(
        flatText(res$summary), "too few pooled QCs can be held out",
        fixed = TRUE
    )
})
