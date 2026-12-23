## Tests for multi-batch checkData run-order calibration,
## MS-DIAL feature annotation preservation, reportResults DOI links,
## nested patchwork plotData extraction, and show/print hygiene.

test_that("multi-batch checkData controls chance separation in small batches", {
    nF <- 8L
    makeMulti <- function(groups, batches) {
        nS <- length(groups)
        withr::local_seed(9201L)
        mat <- matrix(
            stats::rlnorm(nF * nS, 8, 0.2), nrow = nF, ncol = nS,
            dimnames = list(
                sprintf("F%02d", seq_len(nF)),
                sprintf("S%03d", seq_len(nS))
            )
        )
        cd <- data.frame(
            sampleType = rep("study", nS),
            group = groups,
            batch = batches,
            injectionOrder = seq_len(nS),
            row.names = colnames(mat),
            stringsAsFactors = FALSE
        )
        MastroExperiment(
            assays = list(raw = mat), colData = cd, verbose = FALSE
        )
    }

    ## 10 small 3v3 batches where only batch B01 happens to be block-separated
    ## while B02..B10 alternate cleanly: must NOT flag multi-batch confounding.
    grpOneHit <- c(
        rep(c("ctrl", "trt"), each = 3L),
        rep(rep(c("ctrl", "trt"), times = 3L), times = 9L)
    )
    bat10 <- rep(sprintf("B%02d", seq_len(10L)), each = 6L)
    roOne <- results(
        checkData(
            makeMulti(grpOneHit, bat10), group = "group", verbose = FALSE
        ),
        "dataCheck"
    )$runOrder
    expect_false(roOne$confounded)

    ## 3 of 5 small 3v3 batches completely separated: systematic across batches,
    ## must flag confounded = TRUE.
    grpThreeOfFive <- c(
        rep(rep(c("ctrl", "trt"), each = 3L), times = 3L),
        rep(rep(c("ctrl", "trt"), times = 3L), times = 2L)
    )
    bat5 <- rep(sprintf("B%02d", seq_len(5L)), each = 6L)
    roSys <- results(
        checkData(
            makeMulti(grpThreeOfFive, bat5), group = "group", verbose = FALSE
        ),
        "dataCheck"
    )$runOrder
    expect_true(roSys$confounded)
})

test_that("readMsdial preserves non-empty feature annotation columns", {
    fx <- test_path("fixtures", "msdial5_height.txt")
    x <- readMsdial(fx, missingAs = "NA", ionMode = "positive", verbose = FALSE)
    rd <- SummarizedExperiment::rowData(x)
    expect_true("Fill.." %in% colnames(rd))
    expect_true("Total.score" %in% colnames(rd))
    expect_true("Measured.terms" %in% colnames(rd))
    ## All-empty columns (e.g. Post curation result) are omitted.
    expect_false("Post.curation.result" %in% colnames(rd))
    ## Core columns stay intact.
    expect_equal(rd$mz, c(180.0634, 256.2402, 150.1))
    expect_identical(rd$ionMode, rep("positive", 3L))

    ## Colliding sanitized headers are disambiguated with a warning.
    tmp <- tempfile(fileext = ".txt")
    on.exit(unlink(tmp), add = TRUE)
    writeLines(c(
        "\t\t\t\t\t\tClass\tctrl\ttrt\tNA\tNA",
        "\t\t\t\t\t\tFile type\tSample\tSample\tNA\tNA",
        "\t\t\t\t\t\tInjection order\t1\t2\tNA\tNA",
        "\t\t\t\t\t\tBatch ID\t1\t1\tAverage\tStdev",
        paste(
            "Alignment ID", "Average Rt(min)", "Average Mz",
            "Metabolite name", "INCHIKEY", "Adduct type", "Adduct-type",
            "S1", "S2", "ctrl", "ctrl",
            sep = "\t"
        ),
        paste(
            "1", "2.1", "148.06", "Glutamate", "WHUUTDBJXJRKMK-UHFFFAOYSA-N",
            "[M+H]+", "alt1", "1000", "1200", "1100", "100",
            sep = "\t"
        ),
        paste(
            "2", "4.3", "180.06", "Glucose", "WQZGKKKJIJFFOK-UHFFFAOYSA-N",
            "[M+Na]+", "alt2", "2000", "2100", "2050", "50",
            sep = "\t"
        )
    ), tmp)
    expect_warning(
        y <- readMsdial(
            tmp, missingAs = "NA", ionMode = "positive", verbose = FALSE
        ),
        regexp = "collided after name sanitization",
        class = "mastro_warning_input"
    )
    rdy <- SummarizedExperiment::rowData(y)
    expect_identical(
        rdy$INCHIKEY,
        c("WHUUTDBJXJRKMK-UHFFFAOYSA-N", "WQZGKKKJIJFFOK-UHFFFAOYSA-N")
    )
    expect_true(all(c("Adduct.type", "Adduct.type_1") %in% colnames(rdy)))
})

test_that("asMastro refreshes silently and reportResults linkifies DOIs", {
    ex <- exampleData()
    outMsg <- utils::capture.output(
        refreshed <- MastroLab:::.asMastro(ex),
        type = "message"
    )
    expect_length(outMsg, 0L)
    expect_s4_class(refreshed, "MastroExperiment")

    txt <- paste(
        "Metric definitions (doi:10.1007/s11306-018-1367-3;",
        "doi:10.1021/ac051632c). Already linked:",
        "[doi:10.1002/cem.1420](https://doi.org/10.1002/cem.1420)."
    )
    linked <- MastroLab:::.linkifyReportDois(txt)
    doi1 <- "10.1007/s11306-018-1367-3"
    expect_match(
        linked,
        sprintf("[doi:%s](https://doi.org/%s)", doi1, doi1),
        fixed = TRUE
    )
    expect_match(
        linked,
        "[doi:10.1021/ac051632c](https://doi.org/10.1021/ac051632c)).",
        fixed = TRUE
    )
    expect_false(grepl("[[doi:", linked, fixed = TRUE))

    exQc <- qcMetrics(ex, verbose = FALSE)
    exLog <- suppressWarnings(transformValues(exQc, "log", verbose = FALSE))
    exRes <- suppressWarnings(testContrast(
        exLog, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    repObj <- reportResults(exRes, verbose = FALSE)
    expect_match(
        repObj$methodsMarkdown,
        "https://doi.org/10.1007/s11306-018-1367-3",
        fixed = TRUE
    )
    expect_false(grepl("https://doi.org/", repObj$methods$text, fixed = TRUE))
})

test_that("plotData unwraps nested patchworks and skips spacers", {
    skip_if_not_installed("patchwork")
    d1 <- data.frame(x = 1:3, y = 1:3)
    d2 <- data.frame(x = 1:4, y = 4:1)
    d3 <- data.frame(x = 1:2, y = c(10, 20))
    p1 <- ggplot2::ggplot(d1, ggplot2::aes(x, y)) + ggplot2::geom_point()
    p2 <- ggplot2::ggplot(d2, ggplot2::aes(x, y)) + ggplot2::geom_point()
    p3 <- ggplot2::ggplot(d3, ggplot2::aes(x, y)) + ggplot2::geom_point()

    nested <- (p1 | patchwork::plot_spacer() | p2) / p3
    pd <- plotData(nested)
    expect_true(is.list(pd))
    expect_identical(names(pd), c("panel1", "panel2", "panel3"))
    expect_identical(nrow(pd$panel1), 3L)
    expect_identical(nrow(pd$panel2), 4L)
    expect_identical(nrow(pd$panel3), 2L)
})

test_that("show(MastroExperiment) formats cleanly", {
    ex <- exampleData()
    outShow <- paste(utils::capture.output(show(ex)), collapse = "\n")
    expect_match(outShow, "class: MastroExperiment", fixed = TRUE)
    expect_match(outShow, "layers", fixed = TRUE)
})

test_that("run-order binomial counts only n >= 6 eligible batches", {
    ## 1 eligible batch (n = 8, R2 = 0.90) + 5 tiny batches (n = 4, R2 = 0.1):
    ## nElig == 1L triggers the single-eligible-batch rule.
    res <- MastroLab:::.classifyRunOrderBatches(
        batchR2 = c(0.90, 0.10, 0.10, 0.10, 0.10, 0.10),
        batchAdjP = c(0.12, 0.80, 0.80, 0.80, 0.80, 0.80),
        batchN = c(8L, 4L, 4L, 4L, 4L, 4L),
        batchP = c(0.06, 0.80, 0.80, 0.80, 0.80, 0.80)
    )
    expect_true(res$conf[1L])

    ## 2-of-2 opposite-direction 3v3 completely separated batches (exact
    ## binomial tail 0.10^2 = 0.01) must still flag confounded = TRUE.
    mat <- matrix(100, nrow = 10L, ncol = 12L)
    rownames(mat) <- paste0("F", 1:10)
    colnames(mat) <- paste0("S", 1:12)
    cd <- data.frame(
        sampleType = "study",
        group = c(rep("ctrl", 3L), rep("trt", 3L),
                  rep("trt", 3L), rep("ctrl", 3L)),
        batch = rep(c("B1", "B2"), each = 6L),
        injectionOrder = seq_len(12L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    exOpp <- MastroExperiment(mat, colData = cd, verbose = FALSE)
    cdOpp <- results(
        checkData(exOpp, group = "group", verbose = FALSE),
        "dataCheck"
    )
    expect_true(cdOpp$runOrder$confounded)
})

test_that("readMsdial parses comma decimals and duplicate extra headers", {
    f <- tempfile(fileext = ".txt")
    on.exit(unlink(f), add = TRUE)
    lines <- c(
        paste(c("", "", "", "", "", "", "Class", "ctrl", "ctrl"),
              collapse = "\t"),
        paste(c("Alignment ID", "Average Rt(min)", "Average Mz",
                "Metabolite name", "Score", "Score", "Fill %", "S1", "S2"),
              collapse = "\t"),
        paste(c("1", "1,25", "150,05", "MetA", "0,95", "8,5", "100,0",
                "1000,5", "1100,2"), collapse = "\t"),
        paste(c("2", "2,40", "220,10", "MetB", "0,80", "7,2", "90,5",
                "2000,1", "2100,4"), collapse = "\t")
    )
    writeLines(lines, f)
    sd <- data.frame(
        sampleId = c("S1", "S2"), sampleType = c("study", "study"),
        group = c("ctrl", "ctrl"), batch = c("B1", "B1"),
        injectionOrder = 1:2, stringsAsFactors = FALSE
    )
    ex <- suppressWarnings(readMsdial(
        f, sampleData = sd, ionMode = "positive", decimal = ",", verbose = FALSE
    ))
    rd <- SummarizedExperiment::rowData(ex)
    expect_true(is.numeric(rd$Score))
    expect_true("Score_1" %in% colnames(rd))
    expect_equal(rd$Score, c(0.95, 0.80))
    expect_equal(rd$Score_1, c(8.5, 7.2))
    expect_equal(rd$Fill.., c(100.0, 90.5))
})
