## Tests that testDetection("twoPart") does not offer from = "imputed" in its
## message or documentation and states its measured-values-by-design rule.

test_that("twoPart message and help do not offer from = 'imputed'", {
    x <- exampleData(includeIS = FALSE)[seq_len(12L), ]
    rawM <- SummarizedExperiment::assay(x, "raw")
    vsM <- as.matrix(SummarizedExperiment::assay(x, "valueStatus"))
    studyIdx <- which(x$sampleType == "study")
    rawM[1L, studyIdx[seq_len(2L)]] <- NA_real_
    vsM[1L, studyIdx[seq_len(2L)]] <- "missing"
    SummarizedExperiment::assay(x, "raw") <- rawM
    SummarizedExperiment::assay(x, "valueStatus") <- vsM

    xLog <- transformValues(x, method = "log", verbose = FALSE)
    xImp <- suppressWarnings(
        imputeMissing(xLog, method = "halfMin", verbose = FALSE)
    )

    msgs <- character()
    outDef <- withCallingHandlers(
        testDetection(
            xImp, contrast = c("treated", "control"), method = "twoPart",
            nPermutations = 49L, seed = 7L, verbose = TRUE
        ),
        message = function(m) {
            if (inherits(m, "mastro_message_layer")) {
                msgs <<- c(msgs, conditionMessage(m))
            }
            invokeRestart("muffleMessage")
        }
    )
    expect_length(msgs, 1L)
    expect_no_match(msgs, 'from = "imputed"', fixed = TRUE)
    expect_no_match(msgs, "To test the imputed values instead", fixed = TRUE)
    expect_match(
        msgs, "reads measured values and the detection pattern by design",
        fixed = TRUE
    )

    outExp <- suppressMessages(testDetection(
        xImp, contrast = c("treated", "control"), method = "twoPart",
        from = "imputed", nPermutations = 49L, seed = 7L, verbose = FALSE
    ))
    tDef <- as.data.frame(results(outDef, "treated_vs_control_detection"))
    tExp <- as.data.frame(results(outExp, "treated_vs_control_detection"))
    expect_identical(tDef, tExp)

    helpTxt <- helpPagePlainText("testDetection")
    expect_match(
        helpTxt,
        "reads measured values and the detection pattern by design",
        fixed = TRUE
    )
    expect_no_match(helpTxt, 'from = "imputed"', fixed = TRUE)
})

test_that("absent values are not put down to a filter", {
    ex <- simulateMetabolomics(nFeatures = 30L, seed = 3L)
    ex$osmolality <- 300 + seq_len(ncol(ex))
    ex$osmolality[which(ex$sampleType == "study")[2L]] <- NA
    ex <- suppressWarnings(normalizeSamples(
        ex, method = "measuredFactor", factorColumn = "osmolality",
        verbose = FALSE
    ))
    txt <- paste(testthat::capture_messages(testDetection(
        ex, contrast = c("treated", "control"), method = "twoPart",
        nPermutations = 99L
    )), collapse = " ")
    txt <- gsub("[[:space:]]+", " ", txt)
    expect_match(txt, "have no value in layer \"normalized\"", fixed = TRUE)
    expect_no_match(txt, "their features were set aside", fixed = TRUE)
})
