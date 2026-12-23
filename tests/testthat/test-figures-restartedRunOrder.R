## Figures along the run when the run order starts again at 1 in every batch.

drawnData <- function(p) {
    layers <- suppressWarnings(suppressMessages(ggplot2::ggplot_build(p)$data))
    lapply(layers, function(d) lapply(as.list(d), as.vector))
}

## The example data with a run order that goes on over the batches, and with
## one that starts again.
continuedRun <- function() {
    x <- exampleData()
    x$injectionOrder <- rank(x$injectionOrder)
    x
}

restartedRun <- function(x = continuedRun()) {
    x$injectionOrder <- stats::ave(x$injectionOrder, x$batch, FUN = rank)
    x
}

## The same table with its batches in the column `plate` alone.
renamedBatch <- function(x) {
    x$plate <- x$batch
    x$batch <- NULL
    x
}

inLine <- "batches one after the other"

test_that("batches are placed one after the other", {
    on <- continuedRun()
    again <- restartedRun(on)
    expect_gt(length(unique(on$batch)), 1L)
    expect_gt(anyDuplicated(again$injectionOrder), 0L)
    figures <- list(
        plotFeatureOrder = function(x) plotFeatureOrder(x, 3L),
        corrected = function(x) {
            plotFeatureOrder(suppressWarnings(
                correctDrift(x, method = "loess", verbose = FALSE)
            ), 3L)
        },
        plotRLA = function(x) plotRLA(qcMetrics(x, verbose = FALSE)),
        plotInternalStandards = function(x) {
            plotInternalStandards(qcMetrics(x, verbose = FALSE))
        },
        assessedDrift = function(x) {
            plotAssessmentRLE(suppressWarnings(assessDrift(
                x, candidates = c("none", "linear"), nBoot = 50L, seed = 1L,
                verbose = FALSE
            )))
        },
        assessedNormalization = function(x) {
            plotAssessmentRLE(suppressWarnings(assessNormalization(
                x, candidates = c("none", "median"), nBoot = 50L, seed = 1L,
                verbose = FALSE
            )))
        }
    )
    for (name in names(figures)) {
        drawn <- figures[[name]](again)
        expected <- figures[[name]](on)
        expect_equal(drawnData(drawn), drawnData(expected), label = name)
        expect_match(drawn$labels$x, inLine, label = name)
        expect_identical(expected$labels$x, "Injection order", label = name)
    }
})

test_that("the batches are those of the correction and of the metrics", {
    on <- continuedRun()
    again <- renamedBatch(restartedRun(on))
    for (figure in list(plotRLA, plotInternalStandards)) {
        drawn <- figure(qcMetrics(again, batch = "plate", verbose = FALSE))
        expect_equal(
            drawnData(drawn), drawnData(figure(qcMetrics(on, verbose = FALSE)))
        )
        expect_match(drawn$labels$x, inLine)
    }
    correct <- function(x, ...) {
        suppressWarnings(
            correctDrift(x, method = "loess", verbose = FALSE, ...)
        )
    }
    ## The figure looks for the column `batch`, which does not exist.
    drawn <- plotFeatureOrder(correct(again, batch = "plate"), 3L)
    expect_match(drawn$labels$x, inLine)
    expect_equal(
        sort(unique(drawn$data$injectionOrder)),
        sort(as.numeric(on$injectionOrder))
    )
})

test_that("samples taken out of the analysis do not decide", {
    x <- continuedRun()
    inSecond <- x$batch == unique(x$batch)[2L]
    second <- which(inSecond & x$sampleType == "study")[1L]
    x$injectionOrder[second] <- x$injectionOrder[1L]
    expect_match(plotFeatureOrder(x, 3L)$labels$x, inLine)
    x$excluded <- seq_len(ncol(x)) == second
    expect_identical(plotFeatureOrder(x, 3L)$labels$x, "Injection order")
    expect_identical(
        plotRLA(qcMetrics(x, verbose = FALSE))$labels$x, "Injection order"
    )
})

test_that("the panels of the run order keep the order of the batches", {
    x <- restartedRun()
    x$excluded <- seq_len(ncol(x)) == which(
        x$batch == unique(x$batch)[1L] & x$injectionOrder == 1
    )
    panels <- function(x) {
        p <- plotRunOrder(qcMetrics(x, verbose = FALSE))
        as.character(ggplot2::ggplot_build(p)$layout$layout$batch)
    }
    expect_identical(panels(x), as.character(unique(x$batch)))
    ## Where the numbers go on, they decide and not the table.
    y <- continuedRun()[, rev(seq_len(ncol(x)))]
    expect_identical(panels(y), as.character(unique(x$batch)))
})

test_that("only a run order that starts again is changed", {
    batch <- rep(c("b", "a"), each = 4L)
    expect_identical(.runPositions(11:18, batch)$at, as.numeric(11:18))
    ## Two batches mixed in one run.
    mixed <- c(1, 3, 5, 7, 2, 4, 6, 8)
    expect_identical(.runPositions(mixed, batch)$at, mixed)
    ## Unequal batches, gaps, and a second batch that starts later.
    expect_identical(
        .runPositions(c(1, 2, 5, 3, 4, 5), rep(c("b", "a"), each = 3L))$at,
        c(1, 2, 5, 6, 7, 8)
    )
    ## A run order that goes on names the batch that was measured first; one
    ## that starts again leaves the batches as they come in the table.
    expect_equal(
        .runPositions(c(4:7, 1:4), rep(c("b", "a"), each = 4L))$at, c(5:8, 1:4)
    )
    expect_equal(.runPositions(c(1, 2, 1), c("b", "b", "a"))$at, 1:3)
    ## Without its first injection the first batch still comes first.
    expect_equal(
        .runPositions(c(2:4, 1:4), rep(c("b", "a"), c(3L, 4L)))$at, 1:7
    )
    expect_equal(.runPositions(c(1, 2, 1), c(NA, NA, "a"))$at, 1:3)
    ## A sample that does not count keeps its place next to its batch.
    expect_equal(
        .runPositions(c(1, 2, 3, 1, 2), c("b", "b", "b", "a", "a"), -3L)$at,
        c(1, 2, 3, 3, 4)
    )
    ## Without a batch column samples may share a number.
    expect_identical(.runPositions(c(1, 1, 2), rep("1", 3L))$at, c(1, 1, 2))
})
