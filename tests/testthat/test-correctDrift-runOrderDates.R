## Run orders that hold dates.

asNumber <- function(times, format) as.numeric(format(times, format))

## The date followed by a counter that starts at 1 on every day, with leading
## zeros up to `digits`.
dailyCounter <- function(times, digits, format = "%Y%m%d") {
    day <- format(times, format)
    counter <- stats::ave(seq_along(day), day, FUN = seq_along)
    as.numeric(sprintf("%s%0*d", day, digits, counter))
}

adviceOf <- function(x, ...) {
    err <- expect_error(
        correctDrift(x, method = "linear", verbose = FALSE, ...),
        "holds dates", class = "mastro_error_requirement"
    )
    gsub("[[:space:]]+", " ", conditionMessage(err))
}

## Runs the call that the message names.
applyAdvice <- function(x, ...) {
    txt <- adviceOf(x, ...)
    found <- regexpr("(?<=injectionOrder <- )[^`]+", txt, perl = TRUE)
    x$injectionOrder <- eval(parse(text = regmatches(txt, found)), list(x = x))
    x
}

test_that("drift correction stops at dates and names the way to positions", {
    x <- runOrderStudy(asNumber(injectionTimes(24L), "%Y%m%d%H%M%S"))
    txt <- adviceOf(x)
    expect_match(txt, "20250301200000", fixed = TRUE)
    expect_match(txt, "positions in the run", fixed = TRUE)
    expect_no_match(txt, "Without an injection order")
    drift <- listMethods("drift", x = x)
    expect_identical(drift$id[drift$available], "none")
    expect_match(drift$reason[drift$id == "loess"], "holds dates")
    recs <- results(checkData(x, verbose = FALSE), "dataCheck")$recommendations
    expect_true(any(grepl(
        "x$injectionOrder <- rank(x$injectionOrder)", recs, fixed = TRUE
    )))
    expect_equal(
        driftCorrected(applyAdvice(x)),
        driftCorrected(runOrderStudy(seq_len(24L)))
    )
})

test_that("the positions follow the batches", {
    batch <- rep(c("one", "two"), each = 24L)
    times <- injectionTimes(48L)
    ## One batch after the other: the positions go on over the batches.
    x <- runOrderStudy(dailyCounter(times, 3L), batch)
    expect_match(adviceOf(x), "<- rank(x$injectionOrder)", fixed = TRUE)
    expect_equal(applyAdvice(x)$injectionOrder, seq_len(48L))
    ## Side by side on two instruments: the positions of each batch.
    x <- runOrderStudy(dailyCounter(injectionTimes(24L), 3L)[
        rep(seq_len(24L), 2L)
    ], batch)
    expect_match(adviceOf(x), "positions within each batch", fixed = TRUE)
    expect_equal(
        applyAdvice(x)$injectionOrder, rep(seq_len(24L), 2L)
    )
    ## The batches have another column.
    x$plate <- x$batch
    x$batch <- NULL
    expect_match(
        adviceOf(x, batch = "plate"), 'ave(x$injectionOrder, x[["plate"]]',
        fixed = TRUE
    )
    recs <- results(
        checkData(x, batch = "plate", verbose = FALSE), "dataCheck"
    )$recommendations
    expect_true(any(grepl('x[["plate"]], FUN = rank)', recs, fixed = TRUE)))
})

test_that("no call is named where the numbers do not follow the run", {
    noCall <- function(order, why) {
        txt <- adviceOf(runOrderStudy(order))
        expect_match(txt, why, fixed = TRUE)
        expect_match(txt, "Give the position of each sample", fixed = TRUE)
        expect_no_match(txt, "rank(", fixed = TRUE)
    }
    night <- injectionTimes(24L)
    noCall(asNumber(night, "%Y%m%d"), "Several samples share such a number")
    ## Counters without leading zeros, also on a single day, and one that
    ## passes 99.
    noCall(dailyCounter(night, 1L), "the same length")
    noCall(
        dailyCounter(injectionTimes(24L, minutes = 5), 1L), "the same length"
    )
    long <- injectionTimes(132L, minutes = 5, start = "2025-03-01 08:00:00")
    noCall(dailyCounter(long, 2L), "the same length")
})

test_that("the example is a date and samples without a batch are seen", {
    batch <- rep(c("one", "two"), each = 24L)
    x <- runOrderStudy(
        c(seq_len(24L), dailyCounter(injectionTimes(24L), 3L)), batch
    )
    expect_match(adviceOf(x), "(for example 20250301001)", fixed = TRUE)
    x <- runOrderStudy(rep(dailyCounter(injectionTimes(24L), 3L), 2L))
    x$plate <- replace(batch, 5:6, NA)
    txt <- adviceOf(x, batch = "plate")
    expect_match(txt, 'no value in `x[["plate"]]`', fixed = TRUE)
    expect_no_match(txt, "ave(", fixed = TRUE)
})

test_that("dates count only where they jump within a batch", {
    holds <- function(order, batch = NULL, ...) {
        .orderHoldsDates(runOrderStudy(order, batch), ...)
    }
    night <- injectionTimes(48L)
    day <- injectionTimes(48L, minutes = 10, start = "2025-03-01 08:00:00")
    formats <- c(
        "%Y%m%d%H%M%S", "%Y%m%d%H%M", "%y%m%d%H%M", "%y%m%d%H%M%S"
    )
    for (f in formats) {
        expect_true(holds(asNumber(night, f)), label = f)
        expect_false(holds(asNumber(day, f)), label = f)
    }
    expect_true(holds(asNumber(night, "%Y%m%d%H%M%S") + 0.5))
    expect_true(holds(asNumber(night, "%Y%m%d%H%M%S") * 1000 + 7))
    for (f in c("%Y%m%d", "%y%m%d", "%Y%m%d.")) {
        for (digits in 2:4) {
            expect_true(holds(dailyCounter(night, digits, f)), label = f)
            expect_false(holds(dailyCounter(day, digits, f)), label = f)
        }
        expect_true(holds(asNumber(night, sub(".", "", f, fixed = TRUE))))
    }
    ## Running numbers that begin with a year, or a year and a month.
    for (start in c(20250100, 202501100, 202503100, 2025012388, 2025030188)) {
        running <- start + seq_len(24L)
        expect_false(holds(running), label = format(start, digits = 15))
        expect_false(holds(running[-c(4L, 9L, 14L, 19L)]))
        ## Two samples with one number.
        expect_false(holds(running[c(1:4, 4L, 6:24)]))
    }
    expect_false(holds(250100 + c(1:4, 4L, 6:24)))
    ## One day per batch.
    twoDays <- c(20250301000 + seq_len(12L), 20250305000 + seq_len(12L))
    batch <- rep(c("one", "two"), each = 12L)
    expect_false(holds(twoDays, batch))
    x <- runOrderStudy(twoDays, batch)
    x$plate <- x$batch
    x$batch <- NULL
    expect_no_error(suppressWarnings(
        correctDrift(x, method = "linear", batch = "plate", verbose = FALSE)
    ))
    drift <- listMethods("drift", x = x, batch = "plate")
    expect_true(drift$available[drift$id == "linear"])
    checked <- results(
        checkData(x, batch = "plate", verbose = FALSE), "dataCheck"
    )$methodAvailability
    expect_true(checked$available[checked$id == "linear"])
    ## No dates: positions, running numbers, seconds, milliseconds, and the
    ## days of a spreadsheet.
    for (order in list(
        seq_len(24L), 100000 + seq_len(24L), 20240108 + seq_len(24L),
        as.numeric(night), 1000 * as.numeric(night) + 7,
        as.numeric(night) / 86400 + 25569,
        ## Seconds that look like years, months and days, with a break.
        1801010000 + 900 * c(seq_len(20L), 40 + seq_len(20L))
    )) {
        expect_false(holds(order), label = format(order[1L], digits = 15))
    }
    ## Samples taken out of the analysis do not count.
    x <- runOrderStudy(c(20250301000 + seq_len(23L), 20250302001))
    expect_true(.orderHoldsDates(x))
    x$excluded <- colnames(x) == "S24"
    expect_false(.orderHoldsDates(x))
})
