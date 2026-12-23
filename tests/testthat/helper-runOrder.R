## A study with a straight drift of one doubling over the run.

runOrderStudy <- function(order, batch = NULL) {
    n <- length(order)
    values <- withr::with_seed(21, {
        noise <- matrix(stats::rnorm(12L * n, 15, 0.1), nrow = 12L)
        2^(noise + rep(seq(0, 1, length.out = n), each = 12L))
    })
    dimnames(values) <- list(
        sprintf("F%02d", seq_len(12L)), sprintf("S%02d", seq_len(n))
    )
    type <- rep("study", n)
    type[c(1L, seq(4L, n, 4L))] <- "pooledQC"
    group <- rep(c("a", "b"), length.out = n)
    cd <- data.frame(
        sampleType = type, group = ifelse(type == "study", group, NA),
        injectionOrder = order, row.names = colnames(values)
    )
    cd$batch <- batch
    MastroExperiment(values, colData = cd, verbose = FALSE)
}

driftCorrected <- function(x) {
    x <- suppressWarnings(correctDrift(x, method = "linear", verbose = FALSE))
    SummarizedExperiment::assay(x, "driftCorrected")
}

injectionTimes <- function(n, minutes = 15, start = "2025-03-01 20:00:00") {
    as.POSIXct(start, tz = "UTC") + 60 * minutes * (seq_len(n) - 1L)
}
