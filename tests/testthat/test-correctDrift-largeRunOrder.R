## The straight line along the run when the run order holds large numbers.

test_that("the internal standards keep their trend for large run orders", {
    trend <- function(shift) {
        x <- exampleData()
        x$injectionOrder <- shift + x$injectionOrder
        x <- suppressWarnings(qcMetrics(x, verbose = FALSE))
        results(x, "qcMetrics")$internalStandards$driftSlopeLog2
    }
    expect_true(any(abs(trend(0)) > 0))
    expect_equal(trend(20250301000), trend(0), tolerance = 1e-5)
})

test_that("the straight line keeps its slope for large run orders", {
    expected <- driftCorrected(runOrderStudy(seq_len(24L)))
    ## A date with a counter on one day, and seconds since 1970.
    expect_equal(
        driftCorrected(runOrderStudy(20250301000 + seq_len(24L))), expected,
        tolerance = 1e-8
    )
    expect_equal(
        driftCorrected(runOrderStudy(as.numeric(injectionTimes(24L)))),
        expected, tolerance = 1e-8
    )
    line <- function(origin) {
        curve <- .linearBatchCurve(data.frame(
            injectionOrder = origin + seq_len(8L), value = c(1:7, 9),
            batch = "1", panel = "p"
        ))
        curve$value
    }
    ## Numbers of this size hold positions to about 4e-6.
    expect_equal(line(20250301000), line(0), tolerance = 1e-5)
})
