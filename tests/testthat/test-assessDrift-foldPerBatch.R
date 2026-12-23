## `assessDrift()` corrects a held-out pooled QC from the samples of its own
## batch where the method corrects every batch from its own QCs only. The
## value must be the one a run over all samples gives.

## Held-out values of `id` from runs over all samples, one per pooled QC.
allSampleHoldout <- function(x, id, qcPos) {
    spec <- MastroLab:::.method("drift", id)
    layer <- SummarizedExperiment::assayNames(x)[1L]
    ctx <- MastroLab:::.buildSampleContext(
        x, rep(TRUE, ncol(x)), "batch", "group"
    )
    worker <- MastroLab:::.resolveCandidateWorker(spec, "linear")$worker
    vals <- vapply(qcPos, function(q) {
        res <- suppressWarnings(MastroLab:::.runCandidateOnActive(
            x, spec, worker, layer, rep(TRUE, nrow(x)), rep(TRUE, ncol(x)),
            setdiff(qcPos, q), list(), ctx
        ))
        res$values[, q]
    }, numeric(nrow(x)))
    unname(vals)
}

## The same values as `assessDrift()` obtains them.
foldHoldout <- function(x, id, qcPos) {
    spec <- MastroLab:::.method("drift", id)
    layer <- SummarizedExperiment::assayNames(x)[1L]
    ctx <- MastroLab:::.buildSampleContext(
        x, rep(TRUE, ncol(x)), "batch", "group"
    )
    worker <- MastroLab:::.resolveCandidateWorker(spec, "linear")
    full <- suppressWarnings(MastroLab:::.runCandidateOnActive(
        x, spec, worker$worker, layer, rep(TRUE, nrow(x)), rep(TRUE, ncol(x)),
        qcPos, list(), ctx
    ))$values
    suppressWarnings(MastroLab:::.computeHoldoutQCMatrix(
        list(spec = spec, args = list()), x, worker,
        list(name = layer, scale = "linear"),
        rep(TRUE, nrow(x)), rep(TRUE, ncol(x)), qcPos, qcPos, ctx, full
    ))
}

test_that("a fold on its own batch gives the values of a full run", {
    x <- qcRun(c(6L, 5L, 7L), seed = 31L, nFeat = 8L)
    qcPos <- which(x$sampleType == "pooledQC")
    for (id in c("linear", "loess")) {
        got <- foldHoldout(x, id, qcPos)
        expect_identical(unname(got$values), allSampleHoldout(x, id, qcPos))
        expect_length(got$unadjusted, 0L)
    }
})

test_that("a batch left with too few QCs still runs over all samples", {
    batchVec <- rep(c("A", "B"), each = 6L)
    cand <- list(spec = list(step = "drift", id = "linear"), args = list())
    ## Batch A keeps three QCs without the held-out one, batch B two.
    fit <- c(1L, 3L, 5L, 7L, 9L)
    cols <- function(cand, left) {
        MastroLab:::.holdoutFoldColumns(cand, fit, left, batchVec)
    }
    expect_identical(cols(cand, 6L), 1:6)
    expect_identical(cols(cand, 12L), 1:12)
    cand$args$minFit <- 4L
    expect_identical(cols(cand, 6L), 1:12)
    ## A method that fits one model over the whole run needs all samples.
    expect_identical(
        cols(list(spec = list(step = "drift", id = "qcRFSC")), 6L), 1:12
    )
    expect_identical(
        cols(list(spec = list(step = "batch", id = "batchRatio")), 6L), 1:12
    )
})

test_that("the batches a fold leaves unadjusted are still reported", {
    x <- qcRun(c(6L, 3L), seed = 32L, nFeat = 6L)
    qcPos <- which(x$sampleType == "pooledQC")
    got <- foldHoldout(x, "linear", qcPos)
    expect_identical(unname(got$unadjusted), "B2")
})
