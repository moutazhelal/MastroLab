## Shared read-only QC fixture computed once per file.
sharedQC <- new.env(parent = emptyenv())
qcPlotFixture <- function() {
    if (is.null(sharedQC$ex)) {
        ex <- qcMetrics(exampleData(), verbose = FALSE)
        sharedQC$ex <- suppressWarnings(
            diagnoseMissingness(ex, verbose = FALSE)
        )
    }
    sharedQC$ex
}

## Text of the vertical threshold line and of the labels of a QC panel.
vlineAt <- function(p) {
    isV <- vapply(
        p$layers, function(l) inherits(l$geom, "GeomVline"), logical(1)
    )
    p$layers[[which(isV)[1L]]]$data$xintercept
}

test_that("the QC plots draw the stored thresholds and name the statistic", {
    ex <- exampleData()
    expect_error(plotRSD(ex), class = "mastro_error_input")
    expect_error(plotMissingness(ex), class = "mastro_error_input")

    ## Non-default thresholds: the line drawn and the label printed are the
    ## stored ones, not the defaults (30 and 50).
    qc <- qcMetrics(ex, maxRSD = 17, maxDRatio = 41, verbose = FALSE)
    rd <- SummarizedExperiment::rowData(qc)
    pRsd <- plotRSD(qc)
    expect_identical(vlineAt(pRsd), 17)
    okRsd <- rd$qcRSD[is.finite(rd$qcRSD)]
    expect_identical(
        pRsd$labels$subtitle,
        sprintf(
            "%.1f%% of %d assessable features <= 17.0%% RSD",
            100 * mean(okRsd <= 17), length(okRsd)
        )
    )
    expect_identical(pRsd$labels$x, "Pooled-QC RSD (%)")
    expect_equal(sort(pRsd$data$rsd), sort(okRsd))
    pDr <- plotDRatio(qc)
    expect_identical(vlineAt(pDr), 41)
    expect_match(pDr$labels$subtitle, "<= 41.0% D-ratio", fixed = TRUE)
    expect_identical(pDr$labels$x, "D-ratio: 100 * SD(QC) / SD(study) (%)")

    ## Robust statistics: the axis and the data name and hold the robust ones.
    rob <- qcMetrics(ex, robust = TRUE, verbose = FALSE)
    robRd <- SummarizedExperiment::rowData(rob)
    pRobDr <- plotDRatio(rob)
    expect_identical(
        pRobDr$labels$x, "Robust D-ratio: 100 * MAD(QC) / MAD(study) (%)"
    )
    expect_equal(
        sort(pRobDr$data$dRatio),
        sort(robRd$robustDRatio[is.finite(robRd$robustDRatio)])
    )
    expect_identical(
        plotRSD(rob)$labels$x, "Robust pooled-QC RSD (%)"
    )

    ## The flags panel shows the stored counts.
    pFlags <- plotFlags(qc)
    stored <- results(qc, "qcMetrics")$featureSummary
    expect_identical(
        pFlags$data$nFlagged[pFlags$data$target == "Features"],
        stored$nFlagged
    )
})

test_that("the other QC plots draw stored results and validate inputs", {
    ex <- qcPlotFixture()
    cd <- SummarizedExperiment::colData(ex)
    pRun <- plotRunOrder(ex)
    expect_equal(
        pRun$data$medianLog2,
        cd[pRun$data$sampleId, "sampleMedianLogIntensity"]
    )
    pRla <- plotRLA(ex)
    expect_equal(
        sort(pRla$data$rlaMedian),
        sort(cd$sampleRLAMedian[!is.na(cd$sampleRLAMedian)])
    )
    pIs <- plotInternalStandards(ex)
    expect_identical(
        sort(unique(pIs$data$standardId)),
        sort(rownames(SingleCellExperiment::altExp(ex, "internal_standards")))
    )
    expect_s3_class(plotMissingness(ex), "ggplot")

    ## Missing injectionOrder or internal_standards stops with a requirement
    ## error.
    noQcIs <- qcMetrics(
        exampleData(includeQCs = FALSE, includeIS = FALSE), verbose = FALSE
    )
    expect_error(
        plotRSD(noQcIs), class = "mastro_error_requirement"
    )
    expect_error(
        plotDRatio(noQcIs), class = "mastro_error_requirement"
    )
    expect_error(
        plotInternalStandards(noQcIs), class = "mastro_error_requirement"
    )
    SummarizedExperiment::colData(noQcIs)$injectionOrder <- NULL
    expect_error(
        plotRunOrder(noQcIs), class = "mastro_error_requirement"
    )
    pReady <- plotReadiness(exampleData())
    expect_s3_class(pReady, "ggplot")
    expect_equal(nrow(plotData(pReady)), nrow(listMethods(x = exampleData())))
})

test_that("the PCA panel draws the stored PCA and never fits one", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    ## No stored PCA: stop, with the call that stores one.
    err <- expect_error(
        plotQCScores(ex), class = "mastro_error_requirement"
    )
    expect_match(conditionMessage(err), "x <- fitPCA(x)", fixed = TRUE)

    ## Stored PCA with 40.0% and 21.5% variance: scores and labels are read.
    scores <- matrix(
        seq_len(ncol(ex) * 2L) / 10, ncol = 2L,
        dimnames = list(colnames(ex), c("PC1", "PC2"))
    )
    scores[2L, ] <- NA_real_
    SingleCellExperiment::reducedDim(ex, "PCA") <-
        SingleCellExperiment::LinearEmbeddingMatrix(
            sampleFactors = scores,
            featureLoadings = matrix(
                0, nrow = nrow(ex), ncol = 2L,
                dimnames = list(rownames(ex), c("PC1", "PC2"))
            ),
            factorData = S4Vectors::DataFrame(
                percentVar = c(40.0, 21.5), row.names = c("PC1", "PC2")
            )
        )
    pPca <- plotQCScores(ex)
    expect_identical(pPca$labels$x, "PC1 (40.0%)")
    expect_identical(pPca$labels$y, "PC2 (21.5%)")
    expect_identical(pPca$data$sampleId, colnames(ex)[-2L])
    expect_equal(pPca$data$PC1, unname(scores[-2L, 1L]))
    expect_equal(pPca$data$PC2, unname(scores[-2L, 2L]))

    ## End to end with fitPCA(): the panel shows exactly the stored scores.
    fitted <- suppressWarnings(fitPCA(ex, verbose = FALSE))
    emb <- as.matrix(SingleCellExperiment::reducedDim(fitted, "PCA"))
    pFit <- plotQCScores(fitted)
    expect_equal(pFit$data$PC1, unname(emb[pFit$data$sampleId, 1L]))
})

test_that("the lineage panel never assumes the base of a log layer", {
    skipIfFastTests()
    ex <- exampleData()
    exLog <- transformValues(
        suppressWarnings(normalizeSamples(ex, method = "pqn", verbose = FALSE)),
        method = "log", verbose = FALSE
    )
    pLin <- plotLineage(exLog)
    expect_s3_class(pLin, "ggplot")
    expect_identical(
        levels(pLin$data$layer), c("raw", "normalized", "transformed")
    )
    expect_null(pLin$labels$caption)

    ## A log layer added by hand has no recorded base: it is skipped and the
    ## caption says so.
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(exLog, "internal_standards"), "raw"
    )
    SummarizedExperiment::assay(exLog, "byHand") <-
        log10(SummarizedExperiment::assay(exLog, "raw"))
    exLog <- declareLayer(
        exLog, "byHand", scale = "log", steps = "transformed",
        isValues = log10(isRaw), verbose = FALSE
    )
    pSkip <- plotLineage(exLog)
    expect_false("byHand" %in% levels(pSkip$data$layer))
    expect_match(pSkip$labels$caption, "byHand")

    ## Once its base is declared, the layer is shown, back-transformed with
    ## that base: log10 of raw gives the QC RSD of raw.
    exLog <- declareLayer(
        exLog, "byHand", scale = "log", steps = "transformed", logBase = 10,
        verbose = FALSE
    )
    pBase <- plotLineage(exLog)
    expect_null(pBase$labels$caption)
    rsdBase <- pBase$data[pBase$data$metric == "Pooled-QC median RSD (%)", ]
    expect_equal(
        rsdBase$value[rsdBase$layer == "byHand"],
        rsdBase$value[rsdBase$layer == "raw"]
    )

    ## A glog layer records base 2 (its logarithm is log2), but its values are
    ## not log2 of the measurements: 2^glog2(y) = y + sqrt(y^2 + lambda), not
    ## y. It is never back-transformed as if it were log2; nor are CLR layers
    ## (log2 of a ratio to each sample's geometric mean).
    exGlog <- transformValues(ex, method = "glog", verbose = FALSE)
    expect_identical(layers(exGlog)$logBase, c(NA, 2))
    pGlog <- plotLineage(exGlog)
    expect_identical(levels(pGlog$data$layer), "raw")
    expect_match(pGlog$labels$caption, "transformed (glog)", fixed = TRUE)
    exClr <- suppressWarnings(transformValues(
        exampleData(includeIS = FALSE), method = "clr", verbose = FALSE
    ))
    pClr <- plotLineage(exClr)
    expect_identical(levels(pClr$data$layer), "raw")
    expect_match(pClr$labels$caption, "transformed (clr)", fixed = TRUE)
    ## A layer made from a glog layer inherits the base and is still glog.
    exGlogImp <- suppressWarnings(
        imputeMissing(exGlog, "halfMin", verbose = FALSE)
    )
    pGlogImp <- plotLineage(exGlogImp)
    expect_identical(levels(pGlogImp$data$layer), "raw")
    expect_match(pGlogImp$labels$caption, "imputed (glog)", fixed = TRUE)

    ## A natural-log layer is back-transformed with its own base: the QC RSD
    ## shown for it equals the one of the layer it was made from.
    exLn <- transformValues(
        ex, method = "log", base = exp(1), offset = 0, verbose = FALSE
    )
    pLn <- plotLineage(exLn)
    rsdRows <- pLn$data[pLn$data$metric == "Pooled-QC median RSD (%)", ]
    expect_equal(rsdRows$value[1L], rsdRows$value[2L])
})

test_that("the lineage panel back-transforms a log layer with its offset", {
    skipIfFastTests()
    ## On strictly positive data, default transformValues("log") uses offset 0.
    ## When non-positive values occur in each ion mode, transformValues("log")
    ## learns a data-driven offset per mode and stores log2(x + offset). The
    ## exact inverse, 2^y - offset in each mode, gives back the normalized
    ## values, so the log layer shows the precision of the layer it was made
    ## from: a logarithm changes no measurement.
    exNorm <- suppressWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    )
    exPosLog <- transformValues(exNorm, method = "log", verbose = FALSE)
    recPos <- S4Vectors::metadata(exPosLog)$mastroRecord
    posOff <- vapply(
        recPos$provenance[[length(recPos$provenance)]]$learned,
        `[[`, numeric(1), "offset"
    )
    expect_named(posOff, c("positive", "negative"))
    expect_identical(unname(posOff), c(0, 0))

    ## Introduce one zero in each ion mode so data-driven per-mode offsets are
    ## learned and inverted by plotLineage().
    exNonPos <- exNorm
    nMat <- SummarizedExperiment::assay(exNonPos, "normalized")
    im <- as.character(SummarizedExperiment::rowData(exNonPos)$ionMode)
    stMask <- SummarizedExperiment::colData(exNonPos)$sampleType == "study"
    stCol <- which(stMask)[1L]
    nMat[which(im == "positive")[1L], stCol] <- 0
    nMat[which(im == "negative")[1L], stCol] <- 0
    SummarizedExperiment::assay(exNonPos, "normalized") <- nMat

    expect_warning(
        exLog <- transformValues(exNonPos, method = "log", verbose = FALSE),
        regexp = "offset learned from the data", fixed = TRUE,
        class = "mastro_warning_assumption"
    )
    rec <- S4Vectors::metadata(exLog)$mastroRecord
    last <- length(rec$provenance)
    offsets <- vapply(
        rec$provenance[[last]]$learned, `[[`, numeric(1), "offset"
    )
    expect_named(offsets, c("positive", "negative"))
    expect_gt(min(offsets), 100)
    expect_gt(abs(diff(offsets)), 10)
    metricsOf <- function(p, layer) {
        d <- plotData(p)
        stats::setNames(d$value[d$layer == layer], d$metric[d$layer == layer])
    }
    pLog <- plotLineage(exLog)
    expect_length(metricsOf(pLog, "transformed"), 2L)
    expect_equal(
        metricsOf(pLog, "transformed"), metricsOf(pLog, "normalized"),
        tolerance = 1e-8
    )
    ## A layer made from the log layer inherits its base and offset: a batch
    ## step that changes no value shows the same precision again.
    exBatch <- correctBatch(exLog, method = "none", verbose = FALSE)
    pBatch <- plotLineage(exBatch)
    expect_equal(
        metricsOf(pBatch, "batchCorrected"), metricsOf(pBatch, "normalized"),
        tolerance = 1e-8
    )
    ## With offset = 0, 2^y is the measurement: nothing changes.
    exZero <- transformValues(
        exNorm, method = "log", offset = 0, verbose = FALSE
    )
    pZero <- plotLineage(exZero)
    expect_equal(
        metricsOf(pZero, "transformed"), metricsOf(pZero, "normalized"),
        tolerance = 1e-8
    )
    ## Without its learned offset the layer has no exact inverse: it is left
    ## out and named in the caption, never drawn as 2^y.
    rec$provenance[[last]]$learned <- lapply(
        rec$provenance[[last]]$learned, function(l) l["base"]
    )
    S4Vectors::metadata(exLog)$mastroRecord <- rec
    pNoOffset <- plotLineage(exLog)
    expect_identical(
        levels(pNoOffset$data$layer), c("raw", "normalized")
    )
    expect_match(pNoOffset$labels$caption, "transformed", fixed = TRUE)
})

test_that("the lineage panel shows only the layers a pipeline kept", {
    skipIfFastTests()
    ## keepLayers = "last" drops the intermediate layers' values; layers(x)
    ## still lists them (dropped = TRUE) for the lineage, but they have no
    ## assay to measure. The log layer kept is a log2 of the normalized
    ## values (its lineage holds a plain log), so it is shown.
    pipe <- mastroPipeline(
        normalizeSamples = "pqn", transformValues = "log",
        imputeMissing = "halfMin"
    )
    xl <- suppressWarnings(suppressMessages(
        pretreat(exampleData(), pipe, keepLayers = "last", verbose = FALSE)
    ))
    expect_identical(layers(xl)$dropped, c(FALSE, TRUE, TRUE, FALSE))
    pLast <- plotLineage(xl)
    expect_identical(levels(pLast$data$layer), c("raw", "imputed"))
    expect_null(pLast$labels$caption)
})

test_that("reportQC returns read-only mQACC summary and renders HTML", {
    skipIfFastTests()
    rawEx <- exampleData()
    provBefore <- nrow(provenance(rawEx))

    repSum <- reportQC(rawEx, group = "group", verbose = FALSE)
    expect_s3_class(repSum, "mastroQCReport")
    ## Caller's object is untouched.
    expect_identical(nrow(provenance(rawEx)), provBefore)
    expect_identical(repSum$layer, "raw")
    expect_true("qcRSD" %in% repSum$featureSummary$rule)
    expect_identical(nrow(repSum$filters), 0L)
    expect_identical(
        repSum$methodAvailability$id, listMethods(x = rawEx)$id
    )
    expect_error(reportQC(rawEx, outputFile = ""), class = "mastro_error_input")
})

test_that("the rendered QC report shows its tables, not only its headings", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    ex <- filterSamples(ex, excludeBlanks = TRUE, verbose = FALSE)
    nFeatOut <- sum(SummarizedExperiment::rowData(ex)$excluded)
    expect_gt(nFeatOut, 0L)
    repSum <- reportQC(ex, group = "group", verbose = FALSE)
    ## Filter counts are read from provenance: features, then 2 blanks + 1
    ## QC-flagged sample outlier.
    expect_identical(
        repSum$filters$filter, c("filterFeatures", "filterSamples")
    )
    expect_identical(repSum$filters$newlyExcluded, c(nFeatOut, 3L))

    outHtml <- tempfile(fileext = ".html")
    on.exit(unlink(outHtml), add = TRUE)
    renderedPath <- reportQC(
        ex, outputFile = outHtml, group = "group", verbose = FALSE
    )
    expect_true(file.exists(renderedPath))
    html <- paste(readLines(renderedPath, warn = FALSE), collapse = "\n")
    cell <- function(txt) sprintf("<td[^>]*>%s</td>", txt)
    ## A known internal standard is a row of the IS table.
    expect_match(html, cell("IS01"))
    expect_match(html, "Internal-standard precision and run-order drift")
    ## A batch id is a row of the per-batch QC RSD table.
    expect_match(html, "Pooled-QC RSD within each batch")
    expect_match(html, cell("B1"))
    expect_match(html, cell("B2"))
    ## The per-step method list gives the reason a method cannot run.
    avail <- repSum$methodAvailability
    expect_true("atnv" %in% avail$id[!avail$available])
    expect_match(html, cell("atnv"))
    expect_match(html, "applies only to NMR datasets")
    expect_match(html, cell("not available"))
    expect_match(html, "Methods for step: drift")
    ## Each filter that ran is listed with what it excluded.
    expect_match(html, cell("filterFeatures"))
    expect_match(html, cell(as.character(nFeatOut)))
    ## No PCA is stored: the report says how to get one instead of fitting.
    expect_match(html, "fitPCA")
    expect_false(grepl("QC PCA overview", html, fixed = TRUE))
})

test_that("the QC report renders without QCs, standards or run order", {
    skipIfFastTests()
    bare <- exampleData(includeQCs = FALSE, includeIS = FALSE)
    SummarizedExperiment::colData(bare)$injectionOrder <- NULL
    repBare <- reportQC(bare, verbose = FALSE)
    expect_s3_class(repBare, "mastroQCReport")
    outHtml <- tempfile(fileext = ".html")
    on.exit(unlink(outHtml), add = TRUE)
    expect_true(file.exists(
        reportQC(bare, outputFile = outHtml, verbose = FALSE)
    ))
    html <- paste(readLines(outHtml, warn = FALSE), collapse = "\n")
    expect_match(html, "No internal standards recorded")
    expect_match(html, "No filter has been run")
})

## QC plots, one function per plot (using `qcPlotFixture()` defined above).

## `x` with a stored PCA of known scores (sample k: k / 10 and (n + k) /
## 10, the second sample missing) and 40.0% and 21.5% variance.
withStoredPCA <- function(x) {
    scores <- matrix(
        seq_len(ncol(x) * 2L) / 10, ncol = 2L,
        dimnames = list(colnames(x), c("PC1", "PC2"))
    )
    scores[2L, ] <- NA_real_
    SingleCellExperiment::reducedDim(x, "PCA") <-
        SingleCellExperiment::LinearEmbeddingMatrix(
            sampleFactors = scores,
            featureLoadings = matrix(
                0, nrow = nrow(x), ncol = 2L,
                dimnames = list(rownames(x), c("PC1", "PC2"))
            ),
            factorData = S4Vectors::DataFrame(
                percentVar = c(40.0, 21.5), row.names = c("PC1", "PC2")
            )
        )
    x
}

## The objects each QC plot is drawn from in the shared tests.
qcPlotCalls <- function(ex) {
    list(
        plotRSD = ex, plotDRatio = ex, plotRunOrder = ex, plotRLA = ex,
        plotInternalStandards = ex, plotMissingness = ex,
        plotQCScores = withStoredPCA(ex), plotFlags = ex, plotReadiness = ex,
        plotLineage = ex
    )
}

test_that("plotRSD draws the stored QC RSD values unchanged", {
    skipIfFastTests()
    qc <- qcMetrics(exampleData(), maxRSD = 17, verbose = FALSE)
    stored <- SummarizedExperiment::rowData(qc)$qcRSD
    okRsd <- sort(stored[is.finite(stored)])
    p <- plotRSD(qc)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from the stored RSD: sorted, with the share of features
    ## at or below each value.
    expect_identical(
        d, data.frame(rsd = okRsd, ecdf = seq_along(okRsd) / length(okRsd))
    )
    expect_identical(vlineAt(p), 17)
    expect_identical(p$labels$title, "QC precision")
    expect_identical(
        p$labels$subtitle,
        sprintf(
            "%.1f%% of %d assessable features <= 17.0%% RSD",
            100 * mean(okRsd <= 17), length(okRsd)
        )
    )
    expect_identical(p$labels$x, "Pooled-QC RSD (%)")
    expect_identical(p$labels$y, "Cumulative features (%)")
    ## Robust RSD when it was stored.
    rob <- qcMetrics(exampleData(), robust = TRUE, verbose = FALSE)
    robRsd <- SummarizedExperiment::rowData(rob)$qcRobustRSD
    pRob <- plotRSD(rob)
    expect_identical(pRob$labels$x, "Robust pooled-QC RSD (%)")
    expect_equal(plotData(pRob)$rsd, sort(robRsd[is.finite(robRsd)]))
    expect_match(pRob$labels$subtitle, "% robust RSD$")
})

test_that("plotRSD colors its curve and threshold with package colors", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    p <- plotRSD(ex)
    built <- ggplot2::ggplot_build(p)
    ## The curve takes the first palette color, or the user's; the
    ## threshold is a dashed reference line in the light ink.
    expect_identical(unique(built$data[[1L]]$colour), mastroPalette()[1])
    expect_identical(
        unique(built$data[[2L]]$colour),
        MastroLab:::.reservedColors[["inkLight"]]
    )
    expect_identical(unique(built$data[[2L]]$linetype), "dashed")
    curveOf <- function(q) unique(ggplot2::ggplot_build(q)$data[[1L]]$colour)
    expect_identical(curveOf(plotRSD(ex, colors = "#000000")), "#000000")
    expect_identical(curveOf(plotRSD(ex, palette = "okabeIto")), "#0072B2")
    ## Defaults: a free panel shape; the curve is drawn at the style's line
    ## weight (Bold: 1.8 times the spec's).
    expect_null(p$theme$aspect.ratio)
    expect_equal(
        built$data[[1L]]$linewidth[1L], 0.6 * 1.8 / ggplot2::.pt
    )
    ## Errors: no stored QC metrics; no QCs to compute an RSD.
    expect_error(plotRSD(exampleData()), class = "mastro_error_input")
    noQc <- qcMetrics(exampleData(includeQCs = FALSE), verbose = FALSE)
    expect_error(plotRSD(noQc), class = "mastro_error_requirement")
})

test_that("plotDRatio draws the stored D-ratios unchanged", {
    skipIfFastTests()
    qc <- qcMetrics(exampleData(), maxDRatio = 41, verbose = FALSE)
    stored <- SummarizedExperiment::rowData(qc)$dRatio
    okDr <- sort(stored[is.finite(stored)])
    p <- plotDRatio(qc)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    expect_identical(
        d, data.frame(dRatio = okDr, ecdf = seq_along(okDr) / length(okDr))
    )
    expect_identical(vlineAt(p), 41)
    expect_identical(p$labels$title, "Dispersion ratio")
    expect_identical(
        p$labels$subtitle,
        sprintf(
            "%.1f%% of %d assessable features <= 41.0%% D-ratio",
            100 * mean(okDr <= 41), length(okDr)
        )
    )
    expect_identical(p$labels$x, "D-ratio: 100 * SD(QC) / SD(study) (%)")
    ## The robust D-ratio when it was stored.
    rob <- qcMetrics(exampleData(), robust = TRUE, verbose = FALSE)
    robDr <- SummarizedExperiment::rowData(rob)$robustDRatio
    pRob <- plotDRatio(rob)
    expect_identical(
        pRob$labels$x, "Robust D-ratio: 100 * MAD(QC) / MAD(study) (%)"
    )
    expect_equal(plotData(pRob)$dRatio, sort(robDr[is.finite(robDr)]))
    ## Colors: the first palette color, or the user's; the threshold in
    ## the light ink.
    built <- ggplot2::ggplot_build(p)
    expect_identical(unique(built$data[[1L]]$colour), mastroPalette()[1])
    expect_identical(
        unique(built$data[[2L]]$colour),
        MastroLab:::.reservedColors[["inkLight"]]
    )
    expect_identical(
        unique(ggplot2::ggplot_build(
            plotDRatio(qc, colors = "#123456")
        )$data[[1L]]$colour),
        "#123456"
    )
    expect_null(p$theme$aspect.ratio)
    noQc <- qcMetrics(exampleData(includeQCs = FALSE), verbose = FALSE)
    expect_error(plotDRatio(noQc), class = "mastro_error_requirement")
})

## Fill of each sample role in a built point layer.
fillByRole <- function(layerData, d) {
    tapply(layerData$fill, d$sampleType[layerData$rowId], unique)
}

test_that("plotRunOrder draws the stored sample medians unchanged", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    cd <- SummarizedExperiment::colData(ex)
    p <- plotRunOrder(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from colData: every sample with a run position and a
    ## stored median, in column order.
    ok <- !is.na(cd$injectionOrder) & !is.na(cd$sampleMedianLogIntensity)
    expect_identical(d$sampleId, colnames(ex)[ok])
    expect_equal(d$injectionOrder, as.numeric(cd$injectionOrder[ok]))
    expect_equal(d$medianLog2, cd$sampleMedianLogIntensity[ok])
    expect_identical(d$batch, as.character(cd$batch[ok]))
    expect_identical(
        p$labels$title, "Median log2 signal vs injection order"
    )
    expect_identical(p$labels$x, "Injection order")
    expect_identical(p$labels$y, "Sample median log2 intensity")
    ## One panel per batch; a batch column that does not exist gives one.
    expect_s3_class(p$facet, "FacetWrap")
    pOne <- plotRunOrder(ex, batch = "noSuchColumn")
    expect_s3_class(pOne$facet, "FacetNull")
    ## The study median is a dashed reference line in the light ink.
    hl <- layerOf(p, "GeomHline")[[1L]]
    expect_equal(
        hl$data$yintercept, stats::median(d$medianLog2[d$sampleType == "study"])
    )
    expect_identical(hl$aes_params$linetype, "dashed")
    expect_identical(
        hl$aes_params$colour, MastroLab:::.reservedColors[["inkLight"]]
    )
    SummarizedExperiment::colData(ex)$injectionOrder <- NULL
    expect_error(plotRunOrder(ex), class = "mastro_error_requirement")
})

test_that("the batch panels of plotRunOrder follow the run", {
    x <- exampleData()
    n <- ncol(x)
    x$injectionOrder <- seq_len(n)
    x$batch <- rep(c("b9", "b10", "b2"), times = c(12L, 10L, n - 22L))
    x <- qcMetrics(x, verbose = FALSE)
    built <- ggplot2::ggplot_build(plotRunOrder(x))
    expect_identical(
        as.character(built$layout$layout$batch), c("b9", "b10", "b2")
    )
    ## Four panels side by side have two ticks each, away from the borders.
    many <- x
    many$batch <- paste0("b", rep(1:11, each = 3L)[seq_len(n)])
    params <- ggplot2::ggplot_build(plotRunOrder(many))$layout$panel_params
    expect_length(params, length(unique(many$batch)))
    ticks <- vapply(params, function(q) {
        sum(is.finite(q$x$get_breaks()))
    }, 1L)
    expect_true(all(ticks <= 2L))
    ## The order of a factor's levels does not move the panels.
    x$batch <- factor(x$batch, levels = c("b2", "b9", "b10"))
    built <- ggplot2::ggplot_build(plotRunOrder(x))
    expect_identical(
        as.character(built$layout$layout$batch), c("b9", "b10", "b2")
    )
})

test_that("plotRunOrder colors sample roles with package colors", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    p <- plotRunOrder(ex)
    d <- plotData(p)
    built <- ggplot2::ggplot_build(p)
    pal <- mastroPalette()
    rc <- MastroLab:::.reservedColors
    ## Blanks first (layer 2), with the gray edge one step darker than their
    ## fill; the other roles on top (layer 3) with the Bold black edge.
    rowsOf <- function(k) {
        z <- built$data[[k]]
        z$rowId <- match(
            paste(z$x, z$y), paste(d$injectionOrder, d$medianLog2)
        )
        z
    }
    blanks <- rowsOf(2L)
    others <- rowsOf(3L)
    expect_true(all(d$sampleType[blanks$rowId] == "processBlank"))
    expect_identical(unique(blanks$fill), rc[["processBlank"]])
    expect_identical(unique(blanks$colour), "#908f89")
    expect_identical(unique(others$colour), "#000000")
    fills <- fillByRole(others, d)
    expect_identical(fills[["study"]], pal[1])
    expect_identical(fills[["dilutionQC"]], pal[3])
    expect_identical(fills[["pooledQC"]], rc[["pooledQC"]])
    expect_equal(nrow(blanks) + nrow(others), nrow(d))
    ## `colors` names roles; an unknown role is an input error.
    bCol <- ggplot2::ggplot_build(plotRunOrder(ex, colors = c(
        pooledQC = "#123456"
    )))$data[[3L]]
    expect_true("#123456" %in% bCol$fill)
    expect_error(
        plotRunOrder(ex, colors = c(nope = "#123456")), "nope",
        class = "mastro_error_input"
    )
    ## `samples` hides the other roles without changing plotData().
    pQc <- plotRunOrder(ex, samples = "pooledQC")
    expect_identical(plotData(pQc), d)
    bQc <- ggplot2::ggplot_build(pQc)
    expect_equal(nrow(bQc$data[[2L]]), 0L)
    expect_equal(nrow(bQc$data[[3L]]), sum(d$sampleType == "pooledQC"))
    expect_error(
        plotRunOrder(ex, samples = "nope"), class = "mastro_error_input"
    )
    ## Defaults: a free panel shape, the legend below, its title above the
    ## keys so that four roles fit a single journal column.
    expect_null(p$theme$aspect.ratio)
    expect_identical(p$theme$legend.position, "bottom")
    expect_identical(p$theme$legend.title.position, "top")
})

test_that("plotRLA draws the stored sample RLA summaries unchanged", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    cd <- SummarizedExperiment::colData(ex)
    p <- plotRLA(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from colData: the stored median and +/- half the stored
    ## IQR of every sample that has them, at its run position.
    ok <- !is.na(cd$sampleRLAMedian)
    half <- 0.5 * cd$sampleRLAIQR[ok]
    expect_equal(d$order, as.numeric(cd$injectionOrder[ok]))
    expect_equal(d$rlaMedian, cd$sampleRLAMedian[ok])
    expect_equal(d$rlaLow, cd$sampleRLAMedian[ok] - half)
    expect_equal(d$rlaHigh, cd$sampleRLAMedian[ok] + half)
    expect_identical(
        p$labels$title, "Relative log abundance summary"
    )
    expect_identical(
        p$labels$subtitle,
        "Points show sample median RLA; bars span +/- 0.5 IQR"
    )
    expect_identical(p$labels$x, "Injection order")
    expect_identical(p$labels$y, "Relative log2 abundance")
    ## Without a run order the samples are drawn by position.
    noOrder <- ex
    SummarizedExperiment::colData(noOrder)$injectionOrder <- NULL
    pPos <- plotRLA(noOrder)
    expect_identical(pPos$labels$x, "Active sample position")
    expect_equal(plotData(pPos)$order, which(ok))
    ## Zero is a dashed reference line.
    hl <- layerOf(p, "GeomHline")[[1L]]
    expect_identical(hl$data$yintercept, 0)
    expect_identical(hl$aes_params$linetype, "dashed")
})

test_that("plotRLA colors bars and points by role", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    p <- plotRLA(ex)
    d <- plotData(p)
    built <- ggplot2::ggplot_build(p)
    pal <- mastroPalette()
    rc <- MastroLab:::.reservedColors
    ## Layer 2: the bars, in the color of their role at the style's line
    ## weight; layers 3 and 4: blanks, then the other roles.
    bars <- built$data[[2L]]
    bars$rowId <- match(paste(bars$x, bars$ymin), paste(d$order, d$rlaLow))
    barCol <- tapply(bars$colour, d$sampleType[bars$rowId], unique)
    expect_identical(barCol[["study"]], pal[1])
    expect_identical(barCol[["pooledQC"]], rc[["pooledQC"]])
    expect_equal(unique(bars$linewidth), 0.6 * 1.8 / ggplot2::.pt)
    pts <- built$data[[4L]]
    pts$rowId <- match(paste(pts$x, pts$y), paste(d$order, d$rlaMedian))
    expect_identical(fillByRole(pts, d)[["study"]], pal[1])
    expect_equal(nrow(built$data[[3L]]) + nrow(pts), nrow(d))
    ## A white role (solvent blank) draws its bar in the blanks' darker
    ## gray, so that the bar stays visible; `colors` names roles.
    lines <- MastroLab:::.roleLineColors(
        MastroLab:::.figureOptions(list2env(c(
            stats::setNames(
                vector("list", length(MastroLab:::.figureOptionNames)),
                MastroLab:::.figureOptionNames
            )
        ))),
        "solventBlank"
    )
    expect_identical(lines[["solventBlank"]], "#908f89")
    bCol <- ggplot2::ggplot_build(
        plotRLA(ex, colors = c(study = "#123456"))
    )$data[[2L]]
    expect_true("#123456" %in% bCol$colour)
    ## `samples` hides roles in every layer, not in plotData().
    pSt <- plotRLA(ex, samples = "study")
    expect_identical(plotData(pSt), d)
    bSt <- ggplot2::ggplot_build(pSt)
    expect_equal(nrow(bSt$data[[2L]]), sum(d$sampleType == "study"))
    expect_equal(nrow(bSt$data[[4L]]), sum(d$sampleType == "study"))
    expect_null(p$theme$aspect.ratio)
})

test_that("plotInternalStandards draws the stored IS values unchanged", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    isExp <- SingleCellExperiment::altExp(ex, "internal_standards")
    cd <- SummarizedExperiment::colData(ex)
    p <- plotInternalStandards(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: log2 of each standard's raw values, one row per
    ## standard and sample, sorted by standard and run position.
    raw <- SummarizedExperiment::assay(isExp, "raw")
    expect_identical(sort(unique(d$standardId)), sort(rownames(raw)))
    expect_equal(nrow(d), nrow(raw) * ncol(raw))
    is1 <- d[d$standardId == "IS01", ]
    ord <- order(cd$injectionOrder)
    expect_equal(is1$injectionOrder, as.numeric(cd$injectionOrder[ord]))
    expect_equal(is1$log2Intensity, log2(as.numeric(raw["IS01", ord])))
    expect_identical(
        p$labels$title, "Internal-standard trajectories"
    )
    expect_identical(p$labels$x, "Injection order")
    expect_identical(p$labels$y, "log2 intensity")
    expect_s3_class(p$facet, "FacetWrap")
    ## The trace is a de-emphasized line (reserved light gray, never a mid
    ## gray) at the style's line weight; the points take their role colors.
    ## (The plot builds without a warning: ggplot2 warns of a number of
    ## breaks it cannot pass to breaks given as a function.)
    expect_no_warning(built <- ggplot2::ggplot_build(p))
    rc <- MastroLab:::.reservedColors
    expect_identical(unique(built$data[[1L]]$colour), rc[["notSignificant"]])
    expect_equal(unique(built$data[[1L]]$linewidth), 0.6 * 1.8 / ggplot2::.pt)
    expect_true(all(built$data[[2L]]$fill == rc[["processBlank"]]))
    expect_true(mastroPalette()[1] %in% built$data[[3L]]$fill)
    expect_true(rc[["pooledQC"]] %in% built$data[[3L]]$fill)
    expect_null(p$theme$aspect.ratio)
    ## About three y breaks per panel, so that the labels of ten small
    ## panels do not overlap at journal sizes. In the default style the
    ## axes float: the scale starts from three breaks, extends them until
    ## they cover the standard's values, and labels as many as fit.
    yScale <- p$scales$get_scales("y")
    expect_identical(yScale$mastroAsked, 3L)
    expect_null(yScale$n.breaks)
    first <- built$layout$panel_params[[1L]]$y
    at <- first$breaks[!is.na(first$breaks)]
    expect_gte(length(at), 2L)
    expect_lte(min(at), min(is1$log2Intensity, na.rm = TRUE))
    expect_gte(max(at), max(is1$log2Intensity, na.rm = TRUE))
    ## No standards, or no run order: a requirement error.
    noIs <- qcMetrics(exampleData(includeIS = FALSE), verbose = FALSE)
    expect_error(
        plotInternalStandards(noIs), class = "mastro_error_requirement"
    )
    SummarizedExperiment::colData(ex)$injectionOrder <- NULL
    expect_error(
        plotInternalStandards(ex), class = "mastro_error_requirement"
    )
})

test_that("plotMissingness draws the stored missingness diagnosis", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    miss <- results(ex, "missingness")
    p <- plotMissingness(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the stored per-feature table, features with a mean
    ## intensity and a missing rate.
    bf <- miss$byFeature
    ok <- !is.na(bf$meanLog2Intensity) & !is.na(bf$studyMissingRate)
    expect_identical(d, bf[ok, , drop = FALSE])
    expect_identical(p$labels$title, "Missingness vs abundance")
    expect_identical(
        p$labels$subtitle,
        sprintf(
            "n = %d features | Spearman rho = %.2f; %s",
            nrow(d),
            miss$intensityTrend$rho,
            MastroLab:::.readerLabel(miss$pattern$mechanism)
        )
    )
    expect_identical(p$labels$y, "Study-sample missing rate (%)")
    ## One class of points: the first palette color (or the user's), 70%
    ## opaque by default (many features share a missing rate of 0).
    built <- ggplot2::ggplot_build(p)
    expect_identical(unique(built$data[[1L]]$fill), mastroPalette()[1])
    expect_identical(unique(built$data[[1L]]$alpha), 0.7)
    expect_identical(unique(built$data[[1L]]$colour), "#000000")
    b2 <- ggplot2::ggplot_build(plotMissingness(
        ex, colors = "#123456", pointAlpha = 1
    ))$data[[1L]]
    expect_identical(unique(b2$fill), "#123456")
    expect_identical(unique(b2$alpha), 1)
    expect_null(p$theme$aspect.ratio)
    ## No stored diagnosis: say which verb stores it.
    expect_error(
        plotMissingness(qcMetrics(exampleData(), verbose = FALSE)),
        "diagnoseMissingness", class = "mastro_error_input"
    )
})

test_that("plotMissingness names the intensity scale the result stored", {
    skipIfFastTests()
    ## Values on log2 (a linear layer, logged by the diagnosis): "log2".
    ex <- qcPlotFixture()
    expect_true(results(ex, "missingness")$log2Intensities)
    expect_identical(
        plotMissingness(ex)$labels$x,
        "Mean observed log2 intensity (study samples)"
    )
    ## A layer declared on a log scale without its base: the diagnosis keeps
    ## the values as they are and stores log2Intensities = FALSE, so the
    ## axis must not say log2.
    exLn <- exampleData()
    raw <- SummarizedExperiment::assay(exLn, "raw")
    isRaw <- SummarizedExperiment::assay(
        SingleCellExperiment::altExp(exLn, "internal_standards"), "raw"
    )
    SummarizedExperiment::assay(exLn, "vendorLog") <- log(raw)
    exLn <- declareLayer(
        exLn, "vendorLog", scale = "log", isValues = log(isRaw),
        verbose = FALSE
    )
    exLn <- diagnoseMissingness(exLn, from = "vendorLog", verbose = FALSE)
    expect_false(results(exLn, "missingness")$log2Intensities)
    expect_identical(
        plotMissingness(exLn)$labels$x,
        "Mean observed log intensity, base not recorded (study samples)"
    )
})

test_that("plotQCScores draws the stored PCA scores unchanged", {
    ## The scores plot needs a stored PCA, not stored QC metrics.
    ex <- withStoredPCA(exampleData())
    n <- ncol(ex)
    p <- plotQCScores(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    expect_identical(d$sampleId, colnames(ex)[-2L])
    expect_equal(d$PC1, (seq_len(n) / 10)[-2L])
    expect_equal(d$PC2, ((n + seq_len(n)) / 10)[-2L])
    expect_identical(
        p$labels$title, "QC PCA overview (pooled QCs should cluster tightly)"
    )
    expect_identical(p$labels$x, "PC1 (40.0%)")
    expect_identical(p$labels$y, "PC2 (21.5%)")
    ## Zero on both axes is a dashed reference line; the panel is square.
    expect_identical(layerOf(p, "GeomHline")[[1L]]$data$yintercept, 0)
    expect_identical(layerOf(p, "GeomVline")[[1L]]$data$xintercept, 0)
    expect_equal(p$theme$aspect.ratio, 1)
    expect_null(plotQCScores(ex, aspect = FALSE)$theme$aspect.ratio)
    err <- expect_error(
        plotQCScores(exampleData()), class = "mastro_error_requirement"
    )
    expect_match(conditionMessage(err), "x <- fitPCA(x)", fixed = TRUE)
})

test_that("plotQCScores labels and hides samples by name and role", {
    skipIfFastTests()
    ex <- withStoredPCA(exampleData())
    p <- plotQCScores(ex)
    d <- plotData(p)
    ## Roles in their colors, blanks first.
    built <- ggplot2::ggplot_build(p)
    rc <- MastroLab:::.reservedColors
    expect_true(all(built$data[[3L]]$fill == rc[["processBlank"]]))
    expect_true(rc[["pooledQC"]] %in% built$data[[4L]]$fill)
    ## `labels` names samples; they are written next to their points.
    quality <- c("pooledQC", "dilutionQC", "processBlank")
    at <- which(d$sampleType %in% quality)[c(1L, 5L)]
    ids <- d$sampleId[at]
    pLab <- plotQCScores(ex, labels = ids, samples = quality)
    expect_identical(plotData(pLab), d)
    labLayer <- pLab$layers[[length(pLab$layers)]]
    expect_identical(labLayer$data$sampleId, ids)
    expect_equal(labLayer$data$PC1, d$PC1[at])
    ## With every role drawn in one piece, the default style names the roles
    ## on the plot, each in a pill of its color, in place of their legend;
    ## the scales hold the legend guide for a file too narrow for the names.
    ## The names of samples come last.
    ## (ggrepel places the pills; without it the legend is drawn.)
    if (requireNamespace("ggrepel", quietly = TRUE)) {
        expect_identical(
            geomsOf(pLab)[5:6], c("GeomLabelRepel", "GeomTextRepel")
        )
        pills <- pLab$layers[[5L]]
        role <- pills$data$label
        expect_setequal(
            role[nzchar(role)], MastroLab:::.readerLabel(quality)
        )
        expect_identical(
            pills$aes_params$fill[which(role == "Pooled QC")], rc[["pooledQC"]]
        )
        for (aesthetic in c("fill", "shape")) {
            scale <- pLab$scales$get_scales(aesthetic)
            expect_identical(scale$guide, "none", label = aesthetic)
            expect_identical(
                scale$mastroNarrowGuide, "legend", label = aesthetic
            )
        }
    }
    ## Samples have no ranking to label "the strongest": a count is refused,
    ## and so is a sample that is not drawn.
    expect_error(plotQCScores(ex, labels = 3), class = "mastro_error_input")
    expect_error(
        plotQCScores(ex, labels = "nope"), "nope",
        class = "mastro_error_input"
    )
    qcId <- d$sampleId[d$sampleType == "pooledQC"][1L]
    stId <- d$sampleId[d$sampleType == "study"][1L]
    expect_error(
        plotQCScores(ex, samples = "pooledQC", labels = stId), stId,
        class = "mastro_error_input"
    )
    ## `samples` draws only the named roles; plotData() keeps every sample.
    pQc <- plotQCScores(ex, samples = "pooledQC", labels = qcId)
    expect_identical(plotData(pQc), d)
    bQc <- ggplot2::ggplot_build(pQc)
    expect_equal(nrow(bQc$data[[3L]]), 0L)
    expect_equal(nrow(bQc$data[[4L]]), sum(d$sampleType == "pooledQC"))
    ## One role alone is not named (a single name says nothing).
    expect_length(layerOf(pQc, "GeomLabelRepel"), 0L)
})

test_that("plotFlags draws the stored flag counts unchanged", {
    skipIfFastTests()
    ex <- qcPlotFixture()
    qcInfo <- results(ex, "qcMetrics")
    p <- plotFlags(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the stored feature and sample summaries, one row per
    ## rule, rules in reverse order of appearance (top to bottom once
    ## flipped).
    fs <- qcInfo$featureSummary
    ss <- qcInfo$sampleSummary
    expect_identical(as.character(d$rule), c(fs$rule, ss$rule))
    expect_identical(d$nFlagged, c(fs$nFlagged, ss$nFlagged))
    expect_identical(
        d$target, rep(c("Features", "Samples"), c(nrow(fs), nrow(ss)))
    )
    expect_identical(levels(d$rule), rev(c(fs$rule, ss$rule)))
    expect_identical(p$labels$title, "QC rule flags summary")
    expect_identical(p$labels$x, "Rule")
    expect_identical(p$labels$y, "Flagged count")
    ## Features and samples take the first two palette colors (or the
    ## user's); the panel titles name them, so there is no legend.
    ## In the default style the bars are lollipops: a stem from zero and a
    ## dot at the count, in the color of the panel, on a value axis that
    ## starts at zero without a gap.
    expect_identical(
        geomsOf(p), c("GeomLinerange", "GeomWholePoint", "GeomText")
    )
    built <- ggplot2::ggplot_build(p)
    bars <- built$data[[2L]]
    expect_equal(bars$y, d$nFlagged)
    expect_equal(built$data[[1L]]$ymax, d$nFlagged)
    expect_true(all(built$data[[1L]]$ymin == 0))
    expect_equal(p$scales$get_scales("y")$expand[1:2], c(0, 0))
    pal <- mastroPalette()
    expect_identical(unique(bars$fill[bars$PANEL == 1L]), pal[1])
    expect_identical(p$theme$legend.position, "none")
    bCol <- ggplot2::ggplot_build(
        plotFlags(ex, colors = c(Features = "#123456"))
    )$data[[2L]]
    expect_identical(unique(bCol$fill[bCol$PANEL == 1L]), "#123456")
    expect_null(p$theme$aspect.ratio)
    expect_error(plotFlags(exampleData()), class = "mastro_error_input")
})

test_that("plotFlags says so in a panel where nothing is flagged", {
    skipIfFastTests()
    ## Relax outlierAlpha so no sample is flagged while feature rules still
    ## flag features: the Samples panel would otherwise be empty.
    ex <- qcMetrics(exampleData(), outlierAlpha = 1e-6, verbose = FALSE)
    ss <- results(ex, "qcMetrics")$sampleSummary
    expect_true(all(ss$nFlagged == 0L))
    p <- plotFlags(ex)
    note <- layerOf(p, "GeomText")
    expect_length(note, 1L)
    noteAt <- which(geomsOf(p) == "GeomText")
    built <- ggplot2::ggplot_build(p)
    nd <- built$data[[noteAt]]
    expect_identical(nd$label, "No samples flagged")
    samplesPanel <- built$layout$layout$PANEL[
        built$layout$layout$target == "Samples"
    ]
    expect_identical(as.character(nd$PANEL), as.character(samplesPanel))
    ## A rule that flagged nothing has no mark in any style: the lollipops
    ## of the default style draw a dot for each rule that flagged
    ## something, and none in the panel of the samples.
    dots <- ggplot2::layer_grob(p, 2L)
    fs <- results(ex, "qcMetrics")$featureSummary
    expect_length(dots[[1L]]$children[[1L]]$x, sum(fs$nFlagged > 0L))
    expect_s3_class(dots[[as.integer(samplesPanel)]], "zeroGrob")
    ## With a sample flagged there is nothing to say.
    strict <- qcMetrics(
        exampleData(), minSampleDetection = 0.99, verbose = FALSE
    )
    expect_gt(sum(results(strict, "qcMetrics")$sampleSummary$nFlagged), 0L)
    expect_equal(
        nrow(ggplot2::ggplot_build(plotFlags(strict))$data[[noteAt]]), 0L
    )
})

test_that("plotReadiness draws the method listing of x unchanged", {
    skipIfFastTests()
    ex <- exampleData()
    p <- plotReadiness(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: listMethods(x = x), one row per registered method, with
    ## its step as a factor (pipeline order, reversed for the flipped axis)
    ## and its status.
    lm <- listMethods(x = ex)
    expect_identical(d$id, lm$id)
    expect_identical(d$available, lm$available)
    expect_identical(
        d$status, ifelse(lm$available, "Available", "Unavailable")
    )
    expect_identical(
        levels(d$step),
        rev(c(
            "drift", "batch", "normalization", "transformation",
            "imputation", "scaling"
        ))
    )
    expect_identical(
        p$labels$title, "Study-design method readiness across 6 stages"
    )
    expect_identical(
        p$labels$subtitle,
        sprintf(
            "%d / %d registered methods available with current data",
            sum(lm$available), nrow(lm)
        )
    )
    ## Available methods in the first palette color, unavailable ones in
    ## the reserved light gray; `colors` names the two classes.
    built <- ggplot2::ggplot_build(p)$data[[1L]]
    rc <- MastroLab:::.reservedColors
    expect_setequal(
        unique(built$fill), c(mastroPalette()[1], rc[["notSignificant"]])
    )
    bCol <- ggplot2::ggplot_build(
        plotReadiness(ex, colors = c(Unavailable = "#123456"))
    )$data[[1L]]
    expect_setequal(unique(bCol$fill), c(mastroPalette()[1], "#123456"))
    expect_error(
        plotReadiness(ex, colors = c(nope = "#123456")), "nope",
        class = "mastro_error_input"
    )
    ## The legend keeps its title.
    expect_identical(p$scales$get_scales("fill")$name, "Readiness")
    expect_identical(p$theme$legend.position, "bottom")
    expect_null(p$theme$aspect.ratio)
})

test_that("plotLineage draws the layer metrics and colors them by metric", {
    ex <- exampleData()
    exLog <- transformValues(
        suppressWarnings(normalizeSamples(ex, method = "pqn", verbose = FALSE)),
        method = "log", verbose = FALSE
    )
    p <- plotLineage(exLog)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer for the raw layer: the median pooled-QC RSD of the raw
    ## values, by hand.
    raw <- SummarizedExperiment::assay(exLog, "raw")
    qcCols <- SummarizedExperiment::colData(exLog)$sampleType == "pooledQC"
    q <- raw[, qcCols]
    rsd <- apply(q, 1L, stats::sd, na.rm = TRUE) /
        rowMeans(q, na.rm = TRUE) * 100
    rsdRows <- d[d$metric == "Pooled-QC median RSD (%)", ]
    expect_equal(rsdRows$value[rsdRows$layer == "raw"], stats::median(rsd))
    expect_identical(levels(d$layer), c("raw", "normalized", "transformed"))
    expect_identical(
        p$labels$title, "Quality progression across assay layer lineage"
    )
    expect_identical(p$labels$x, "Assay layer sequence")
    expect_null(p$labels$caption)
    ## Each metric has its own color, the same whether or not the other is
    ## drawn: QC RSD the first palette color, study RLA the second.
    pal <- mastroPalette()
    built <- ggplot2::ggplot_build(p)
    lineCol <- tapply(built$data[[1L]]$colour, built$data[[1L]]$PANEL, unique)
    expect_identical(as.vector(lineCol), pal[1:2])
    noQc <- plotLineage(exampleData(includeQCs = FALSE))
    expect_identical(
        unique(as.character(plotData(noQc)$metric)),
        "Study RLA median dispersion (x100 log2)"
    )
    bNoQc <- ggplot2::ggplot_build(noQc)
    expect_identical(unique(bNoQc$data[[1L]]$colour), pal[2])
    expect_identical(unique(bNoQc$data[[2L]]$fill), pal[2])
    ## The panel titles name the metrics: no legend by default. Long panel
    ## titles are wrapped and layer names turned to 45 degrees, so that
    ## neither is cut nor overlaps at any size.
    expect_identical(p$theme$legend.position, "none")
    expect_equal(p$theme$axis.text.x$angle, 45)
    strip <- p$facet$params$labeller(
        data.frame(metric = "Study RLA median dispersion (x100 log2)")
    )
    expect_true(all(nchar(strsplit(strip[[1L]], "\n")[[1L]]) <= 24L))
    expect_identical(
        gsub("\n", " ", strip[[1L]]), "Study RLA median dispersion (x100 log2)"
    )
    expect_null(p$theme$aspect.ratio)
})

test_that("a role legend with a single entry is not drawn", {
    skipIfFastTests()
    ## Without QCs the RLA plot draws study samples only: a legend with one
    ## entry says nothing, so none is drawn unless asked for.
    noQc <- qcMetrics(exampleData(includeQCs = FALSE), verbose = FALSE)
    alone <- plotRLA(noQc)
    expect_identical(unique(plotData(alone)$sampleType), "study")
    expect_identical(alone$theme$legend.position, "none")
    expect_identical(
        plotRLA(noQc, legend = "bottom")$theme$legend.position, "bottom"
    )
    ## The same when `samples` leaves one role.
    ex <- qcPlotFixture()
    expect_identical(
        plotRunOrder(ex, samples = "pooledQC")$theme$legend.position, "none"
    )
    expect_identical(
        plotQCScores(withStoredPCA(ex), samples = "study")$theme$
            legend.position,
        "none"
    )
    expect_identical(
        plotRunOrder(ex, samples = c("study", "pooledQC"))$theme$
            legend.position,
        "bottom"
    )
})

test_that("every QC plot takes the universal options", {
    skipIfFastTests()
    calls <- qcPlotCalls(qcPlotFixture())
    for (fn in names(calls)) {
        f <- get(fn, mode = "function")
        obj <- calls[[fn]]
        p <- f(
            obj, title = "T", subtitle = FALSE, legend = "left",
            aspect = 0.5, ylim = c(0, 1)
        )
        expect_identical(p$labels$title, "T", label = fn)
        expect_null(p$labels$subtitle, label = fn)
        expect_identical(p$theme$legend.position, "left", label = fn)
        expect_equal(p$theme$aspect.ratio, 0.5, label = fn)
        expect_equal(p$coordinates$limits$y, c(0, 1), label = fn)
        ## The options change the drawing, never the data.
        expect_identical(plotData(p), plotData(f(obj)), label = fn)
        expect_error(
            f(obj, legend = "middle"), "legend", class = "mastro_error_input"
        )
        expect_error(
            f(obj, colors = "notAColor"), class = "mastro_error_input"
        )
    }
})
