## The batch column that decides which methods can run.

test_that("methods are judged by the batch column that is named", {
    x <- exampleData()
    named <- x
    named$plate <- named$batch
    named$batch <- NULL
    can <- function(methods) methods$id[methods$available]
    expect_true("batchRatio" %in% can(listMethods("batch", x = x)))
    expect_false("batchRatio" %in% can(listMethods("batch", x = named)))
    expect_identical(
        can(listMethods(x = named, batch = "plate")), can(listMethods(x = x))
    )
    methods <- function(x, ...) {
        results(checkData(x, verbose = FALSE, ...), "dataCheck")
    }
    checked <- methods(named, batch = "plate")
    expect_identical(
        can(checked$methodAvailability), can(methods(x)$methodAvailability)
    )
    ## The calls that the messages name give the same list.
    expect_true(any(grepl(
        'listMethods(x = x, batch = "plate")', checked$recommendations,
        fixed = TRUE
    )))
    expect_true(any(grepl(
        "`listMethods(x = x)`", methods(x)$recommendations, fixed = TRUE
    )))
    expect_error(
        checkData(named, batch = "platte"), class = "mastro_error_input"
    )
    ## Too few QCs in the second batch.
    few <- named
    inSecond <- few$plate == unique(few$plate)[2L]
    few$sampleType[inSecond & few$sampleType == "pooledQC"] <- "study"
    err <- expect_error(
        correctDrift(few, "loess", batch = "plate", verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_match(
        gsub("[[:space:]]+", " ", conditionMessage(err)),
        'listMethods("drift", x, batch = "plate")', fixed = TRUE
    )
})

test_that("a batch left uncorrected points to its own batch column", {
    x <- exampleData()
    x <- x[rowData(x)$ionMode == "positive", ]
    x$plate <- x$batch
    x$batch <- "one"
    second <- which(x$plate == unique(x$plate)[2L])
    x$plate[second[-(1:2)]] <- unique(x$plate)[1L]
    say <- expect_warning(
        correctDrift(
            x, "linear", batch = "plate", fitOn = "study", group = "group",
            verbose = FALSE
        ),
        class = "mastro_warning_requirement"
    )
    expect_match(
        gsub("[[:space:]]+", " ", conditionMessage(say)),
        'listMethods("drift", x)` with the same `batch`', fixed = TRUE
    )
    small <- listMethods("drift", x, batch = "plate")
    expect_match(small$reason[small$id == "linear"], "per batch")
})
