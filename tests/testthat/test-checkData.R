test_that("checkData judges method availability on the named QC samples", {
    skipIfFastTests()
    ## No pooled QCs: QC-anchored methods are unavailable. Naming study samples
    ## spanning two groups via `qcSamples` keeps curve drift methods ("loess")
    ## unavailable while unlocking "linear" and "batchRatio"; naming physical
    ## substitute QCs (sampleType = "reference") unlocks "loess" as well, and
    ## checkData() matches listMethods() in both cases.
    x <- exampleData(includeQCs = FALSE)
    cd <- SummarizedExperiment::colData(x)
    qcIds <- unlist(lapply(c("B1", "B2"), function(b) {
        utils::head(colnames(x)[cd$batch == b], 3L)
    }))
    availOf <- function(chk) {
        tbl <- results(chk, "dataCheck")$methodAvailability
        stats::setNames(tbl$available, paste(tbl$step, tbl$id, sep = ":"))
    }
    without <- availOf(checkData(x, verbose = FALSE))
    withStudyQC <- availOf(checkData(x, qcSamples = qcIds, verbose = FALSE))
    expect_false(without[["drift:loess"]])
    expect_false(withStudyQC[["drift:loess"]])
    expect_true(withStudyQC[["drift:linear"]])
    expect_false(without[["batch:batchRatio"]])
    expect_true(withStudyQC[["batch:batchRatio"]])
    directStudy <- listMethods(x = x, qcSamples = qcIds)
    expect_identical(unname(withStudyQC), directStudy$available)
    chkStudy <- results(
        checkData(x, qcSamples = qcIds, verbose = FALSE), "dataCheck"
    )
    expect_identical(chkStudy$methodAvailability$reason, directStudy$reason)
    expect_identical(chkStudy$roles$counts[["pooledQC"]], 6L)

    ## Physical substitute QCs (role = "reference", group = NA) unlock loess.
    xRef <- x
    SummarizedExperiment::colData(xRef)$sampleType[
        colnames(xRef) %in% qcIds
    ] <- "reference"
    SummarizedExperiment::colData(xRef)$group[
        colnames(xRef) %in% qcIds
    ] <- NA_character_
    withRefQC <- availOf(checkData(xRef, qcSamples = qcIds, verbose = FALSE))
    expect_true(withRefQC[["drift:loess"]])
    expect_true(withRefQC[["batch:batchRatio"]])
    directRef <- listMethods(x = xRef, qcSamples = qcIds)
    expect_identical(unname(withRefQC), directRef$available)
})

test_that("checkData message points to recommendations when present", {
    msgs <- character()
    res <- withCallingHandlers(
        checkData(exampleData(), group = "group", verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    recs <- results(res, "dataCheck")$recommendations
    expect_gt(length(recs), 0L)
    blocked <- grep("currently unavailable", recs, value = TRUE)
    expect_length(blocked, 1L)
    expect_match(blocked, "`listMethods(x = x)` gives the reason", fixed = TRUE)
    expect_true(any(grepl(
        'results(x, "dataCheck")$recommendations',
        msgs,
        fixed = TRUE
    )))
})
