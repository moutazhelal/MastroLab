test_that("reportResults validates prerequisites, payload, and HTML export", {
    skipIfFastTests()
    ex0 <- exampleData()
    expect_error(
        reportResults(ex0, verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(reportResults(ex0, outputFile = ""), "single file path")

    ex <- filterFeatures(qcMetrics(ex0, verbose = FALSE), verbose = FALSE)
    ex <- suppressWarnings(pretreat(
        ex,
        pipeline = mastroPipeline(
            normalizeSamples = "pqn",
            transformValues = "log",
            imputeMissing = "halfMin",
            scaleFeatures = "pareto"
        ),
        verbose = FALSE
    ))
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    if (requireNamespace("ropls", quietly = TRUE)) {
        ex <- suppressWarnings(fitPLSDA(
            ex, group = "group", nPerm = 19L, nFolds = 3L,
            seed = 5L, verbose = FALSE
        ))
    }
    ex <- suppressWarnings(assessRobustness(
        ex,
        from = "raw",
        normalization = c("pqn", "totalSum"),
        transformation = "log",
        group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))

    exBefore <- ex
    repObj <- reportResults(ex, outputFile = NULL, verbose = FALSE)
    expect_identical(ex, exBefore)
    expect_s3_class(repObj, "mastroResultsReport")
    expect_gte(length(repObj$featureResults), 2L)
    expect_equal(length(repObj$robustness), 1L)
    expect_s3_class(repObj$methods, "mastroMethodsText")

    outTxt <- capture.output(res <- print(repObj))
    expect_identical(res, repObj)
    expect_true(any(grepl("mastroResultsReport:", outTxt)))

    skip_if_not_installed("rmarkdown")
    skip_if_not_installed("knitr")
    skip_if(!rmarkdown::pandoc_available(), "pandoc not available")

    htmlFile <- tempfile(fileext = ".html")
    on.exit(unlink(htmlFile), add = TRUE)
    outHtml <- reportResults(
        ex, outputFile = htmlFile, quiet = TRUE, verbose = FALSE
    )
    expect_true(file.exists(outHtml))
    expect_gt(file.info(outHtml)$size, 5000)
    htmlLines <- paste(readLines(outHtml, warn = FALSE), collapse = "\n")
    expect_match(htmlLines, "Methods text")
    expect_match(htmlLines, "Univariate analysis")
    expect_match(htmlLines, "Cross-pipeline robustness")
    expect_match(htmlLines, "BibTeX references")
    ## p- and q-values are in scientific notation, never 0.0000.
    expect_no_match(htmlLines, ">0\\.0000<")
    expect_match(htmlLines, "[0-9]\\.[0-9]{2}e-[0-9]{2}")
    ## Versions: the recorded ones are named apart from the generating one.
    expect_match(htmlLines, "recorded in the provenance log")
    expect_no_match(htmlLines, "could not be drawn")
    expect_no_match(htmlLines, "Flag for")
})

test_that("report tables print small p-values in scientific notation", {
    tbl <- data.frame(
        log2FC = c(1.23456789, -0.000123456),
        pValue = c(1e-12, 0.04321),
        adjPValue = c(2.5e-10, 0.5),
        pCVAnova = c(3e-7, 1),
        nNumerator = c(8L, 8L),
        status = c("ok", "ok"),
        stringsAsFactors = FALSE
    )
    out <- MastroLab:::.formatReportTable(tbl)
    ## knitr::kable(digits = 4) would print 1e-12 as 0.0000.
    expect_identical(out$pValue, c("1.00e-12", "4.32e-02"))
    expect_identical(out$adjPValue, c("2.50e-10", "5.00e-01"))
    expect_identical(out$pCVAnova, c("3.00e-07", "1.00e+00"))
    expect_identical(out$log2FC, c("1.235", "-0.0001235"))
    expect_identical(out$nNumerator, c(8L, 8L))
    expect_identical(out$status, c("ok", "ok"))
    expect_identical(
        MastroLab:::.isPValueColumn(
            c("pValue", "adjPValue", "pcPValue", "pcAdjPValue", "pQ2",
              "pipeline", "propSig", "predI")
        ),
        c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE)
    )
})

test_that("the report flags label use and forced order, and failed plots", {
    skipIfFastTests()
    ex <- filterFeatures(
        qcMetrics(exampleData(), verbose = FALSE), verbose = FALSE
    )
    con <- c("treated", "control")
    ## A label-using lineage tested directly, and a robustness run over two
    ## identical pipelines (its stageVariance plot cannot be drawn) that
    ## includes a forced-order pipeline.
    lbl <- suppressWarnings(pretreat(
        ex,
        mastroPipeline(
            normalizeSamples = "classQuantile", transformValues = "log"
        ),
        verbose = FALSE
    ))
    lbl <- suppressWarnings(testContrast(
        lbl, group = "group", contrast = con, name = "lblTest",
        verbose = FALSE
    ))
    pInv <- suppressWarnings(mastroPipeline(
        transformValues = "log", normalizeSamples = "totalSum",
        allowInvalidOrder = TRUE
    ))
    lbl <- suppressWarnings(assessRobustness(
        lbl, group = "group", contrast = con, from = "raw",
        pipelines = list(INV1 = pInv, INV2 = pInv), verbose = FALSE
    ))
    rep <- reportResults(lbl, verbose = FALSE)
    expect_match(
        rep$featureResults$lblTest$flagNote,
        "Flag for result \"lblTest\".*used the biological group labels"
    )
    expect_match(
        rep$notes$robustness$robustness$flagNote,
        "forced past a step order that MastroLab classes as invalid"
    )
    expect_identical(
        MastroLab:::.resultFlagNote(FALSE, FALSE, "result \"x\""), ""
    )

    skip_if_not_installed("rmarkdown")
    skip_if_not_installed("knitr")
    skip_if(!rmarkdown::pandoc_available(), "pandoc not available")
    htmlFile <- withr::local_tempfile(fileext = ".html")
    reportResults(lbl, outputFile = htmlFile, verbose = FALSE)
    html <- paste(readLines(htmlFile, warn = FALSE), collapse = " ")
    expect_match(html, "Flag for result")
    expect_match(html, "Flag for robustness result")
    ## The plot that cannot be drawn is named, with the reason.
    expect_match(html, "stageVariance</code> plot of.*could not be drawn")
    expect_match(html, "No varied preprocessing stages")
})

test_that("the results report shows a feature name in angle brackets", {
    skipIfFastTests()
    skip_if_not(rmarkdown::pandoc_available())
    withr::local_seed(1L)
    mat <- matrix(
        2^stats::rnorm(120L, 8, 0.4), 10L,
        dimnames = list(paste0("F", 1:10), paste0("S", 1:12))
    )
    rownames(mat)[1L] <- "name<met>"
    x <- MastroExperiment(
        mat, verbose = FALSE, colData = data.frame(
            sampleType = "study", group = rep(c("a", "b"), 6L),
            row.names = colnames(mat)
        )
    )
    x <- transformValues(x, method = "log", verbose = FALSE)
    x <- testContrast(x, contrast = c("a", "b"), verbose = FALSE)
    out <- withr::local_tempfile(fileext = ".html")
    reportResults(x, outputFile = out, verbose = FALSE)
    html <- paste(readLines(out, warn = FALSE), collapse = "\n")
    expect_match(html, "name&lt;met&gt;", fixed = TRUE)
    expect_no_match(html, "name<met>", fixed = TRUE)
})

test_that("the reports return the file that was written", {
    skip_if_not_installed("rmarkdown")
    ## render() adds ".html" to a name without an extension.
    testthat::local_mocked_bindings(
        render = function(...) {
            args <- list(...)
            file <- file.path(
                args$output_dir, paste0(args$output_file, ".html")
            )
            writeLines("<html></html>", file)
            file
        },
        .package = "rmarkdown"
    )
    dir <- withr::local_tempdir()
    written <- function(name) {
        normalizePath(file.path(dir, paste0(name, ".html")), mustWork = TRUE)
    }
    out <- MastroLab:::.renderResultsReportHTML(
        NULL, NULL, file.path(dir, "results"), "Results", TRUE
    )
    expect_identical(out, written("results"))
    out <- MastroLab:::.renderAssessmentReportHTML(
        NULL, file.path(dir, "assessment"), "Assessment", TRUE
    )
    expect_identical(out, written("assessment"))
    out <- MastroLab:::.renderQCReportHTML(
        NULL, NULL, file.path(dir, "qc"), "QC", "batch", TRUE
    )
    expect_identical(out, written("qc"))
})
