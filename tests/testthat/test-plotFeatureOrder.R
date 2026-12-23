test_that("plotFeatureOrder draws before/after panels with held-out QC RSD", {
    skipIfFastTests()
    ex <- exampleData()
    ex <- suppressWarnings(correctDrift(
        ex, method = "loess", span = 0.75, verbose = FALSE
    ))
    feat <- rownames(ex)[1L]

    p <- plotFeatureOrder(ex, feature = feat)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    expect_true(all(c(
        "sampleId", "injectionOrder", "batch", "sampleType", "panel", "value"
    ) %in% names(d)))
    expect_equal(nlevels(d$panel), 2L)

    panels <- levels(d$panel)
    expect_match(panels[1L], "^Before correction: QC RSD [0-9.]+%$")
    expect_match(
        panels[2L],
        "^After correction: QC RSD [0-9.]+% \\(each QC left out in turn\\)$"
    )

    ## Verify the printed After QC RSD is strictly leave-one-QC-out (not the
    ## optimistically low in-sample fitted QC RSD).
    qcMask <- SummarizedExperiment::colData(ex)$sampleType == "pooledQC"
    afterVals <- as.numeric(
        SummarizedExperiment::assay(ex, "driftCorrected")[feat, qcMask]
    )
    inSampleRsd <- 100 * stats::sd(afterVals, na.rm = TRUE) /
        mean(afterVals, na.rm = TRUE)
    printedAfter <- as.numeric(sub(
        "^After correction: QC RSD ([0-9.]+)%.*$", "\\1", panels[2L]
    ))
    expect_true(is.finite(printedAfter))
    expect_false(isTRUE(all.equal(printedAfter, inSampleRsd, tolerance = 1e-2)))

    ## Pooled QCs are drawn in the last point layer so they stay visible.
    pts <- layerOf(p, "GeomPoint")
    expect_gte(length(pts), 2L)
    lastPt <- ggplot2::ggplot_build(p)$data[[which(vapply(
        p$layers, function(l) inherits(l$geom, "GeomPoint"), NA
    ))[length(pts)]]]
    expect_true(all(lastPt$fill == MastroLab:::.reservedColors[["pooledQC"]]))

    ## Layout switches from stacked (<= 115 mm) to side-by-side (> 115 mm).
    pNarrow <- plotFeatureOrder(
        ex, feature = feat,
        spec = figureSpec("nature", columns = "single", style = "journal")
    )
    pWide <- plotFeatureOrder(
        ex, feature = feat,
        spec = figureSpec("nature", columns = "double", style = "journal")
    )
    expect_identical(pNarrow$facet$params$ncol, 1L)
    expect_identical(pWide$facet$params$ncol, 2L)
})

test_that("plotFeatureOrder works uncorrected and via plotRunOrder", {
    skipIfFastTests()
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    pSingle <- plotFeatureOrder(ex)
    expect_s3_class(pSingle, "ggplot")
    expect_equal(nlevels(plotData(pSingle)$panel), 1L)
    expect_match(
        levels(plotData(pSingle)$panel)[1L],
        "^Before correction: QC RSD [0-9.]+%$"
    )

    ## plotRunOrder(features = ...) delegates to plotFeatureOrder().
    feat <- rownames(ex)[2L]
    pVia <- plotRunOrder(ex, features = feat)
    expect_identical(plotData(pVia), plotData(plotFeatureOrder(ex, feat)))

    ## Missing injectionOrder or unknown feature raises classed errors.
    expect_error(
        plotFeatureOrder(ex, feature = "NO_SUCH_FEATURE"),
        class = "mastro_error_input"
    )
    noOrd <- ex
    SummarizedExperiment::colData(noOrd)$injectionOrder <- NULL
    expect_error(
        plotFeatureOrder(noOrd, feature = feat),
        class = "mastro_error_requirement"
    )
})

test_that("plotFeatureOrder labels drift curves and honors fitOn", {
    skipIfFastTests()
    ex <- exampleData()
    feat <- rownames(ex)[1L]

    ## method = "none" omits a second panel and never prints "NONE".
    exNone <- suppressWarnings(correctDrift(
        ex, method = "none", verbose = FALSE
    ))
    pNone <- plotFeatureOrder(exNone, feature = feat)
    expect_identical(nlevels(plotData(pNone)$panel), 1L)
    subNone <- oneLine(pNone$labels$subtitle)
    expect_match(subNone, "LOESS", fixed = TRUE)
    expect_no_match(subNone, "NONE", fixed = TRUE)
    pNoneExp <- plotFeatureOrder(
        exNone, feature = feat, after = "driftCorrected"
    )
    expect_identical(nlevels(plotData(pNoneExp)$panel), 2L)
    expect_no_match(oneLine(pNoneExp$labels$subtitle), "NONE", fixed = TRUE)

    ## Non-LOESS, non-linear drift methods label the trend as a LOESS trend.
    if (requireNamespace("pmp", quietly = TRUE)) {
        exQcrsc <- suppressWarnings(correctDrift(
            ex, method = "qcRSC", verbose = FALSE
        ))
        subQcrsc <- oneLine(
            plotFeatureOrder(exQcrsc, feature = feat)$labels$subtitle
        )
        expect_match(subQcrsc, "LOESS trend", fixed = TRUE)
        expect_match(subQcrsc, "qcRSC", fixed = TRUE)
        expect_no_match(subQcrsc, "QCRSC", fixed = TRUE)
    }
    if (requireNamespace("notame", quietly = TRUE)) {
        exSpline <- suppressWarnings(correctDrift(
            ex, method = "notameSpline", verbose = FALSE
        ))
        subSpline <- oneLine(
            plotFeatureOrder(exSpline, feature = feat)$labels$subtitle
        )
        expect_match(subSpline, "LOESS trend", fixed = TRUE)
        expect_match(subSpline, "notameSpline", fixed = TRUE)
        expect_no_match(subSpline, "NOTAMESPLINE", fixed = TRUE)
    }

    ## linear with fitOn = "study" fits study samples even without pooled QCs.
    isQc <- SummarizedExperiment::colData(ex)$sampleType == "pooledQC"
    exNoQc <- ex[, !isQc]
    exStudy <- suppressWarnings(correctDrift(
        exNoQc, method = "linear", fitOn = "study", verbose = FALSE
    ))
    pStudy <- plotFeatureOrder(exStudy, feature = feat)
    subStudy <- oneLine(pStudy$labels$subtitle)
    expect_match(subStudy, "linear fit fitted to study samples", fixed = TRUE)
    expect_no_match(subStudy, "pooled QCs", fixed = TRUE)
    expect_true(length(layerOf(pStudy, "GeomLine")) >= 1L)

    ## linear with fitOn = "all" states all active samples.
    exAll <- suppressWarnings(correctDrift(
        ex, method = "linear", fitOn = "all", verbose = FALSE
    ))
    subAll <- oneLine(plotFeatureOrder(exAll, feature = feat)$labels$subtitle)
    expect_match(subAll, "all active samples", fixed = TRUE)
})

test_that("plotFeatureOrder guards holdout, log labels, imputed, and inputs", {
    skipIfFastTests()
    ex <- exampleData()

    ## Cross-feature TIGER holdout is skipped (unavailable) and keeps RNG state.
    exImp <- suppressWarnings(imputeMissing(
        ex, method = "halfMin", verbose = FALSE
    ))
    if (requireNamespace("TIGERr", quietly = TRUE)) {
        exSmall <- exImp[1:12, ]
        exT <- suppressWarnings(suppressMessages(correctDrift(
            exSmall, method = "tiger", seed = 42L, verbose = FALSE
        )))
        set.seed(123L)
        seedBefore <- .Random.seed
        pT <- plotFeatureOrder(exT, feature = 1L)
        expect_identical(.Random.seed, seedBefore)
        expect_match(
            levels(plotData(pT)$panel)[2L],
            "held-out QC RSD unavailable", fixed = TRUE
        )
    }

    ## Substitute QCs with boundary-sized batches match real pooledQC Before RSD
    if (requireNamespace("pmp", quietly = TRUE)) {
        cd <- SummarizedExperiment::colData(ex)
        qcIdx <- which(cd$sampleType == "pooledQC")
        b1Qc <- qcIdx[cd$batch[qcIdx] == "B1"][1:4]
        b2Qc <- qcIdx[cd$batch[qcIdx] == "B2"][1:4]
        keepQc <- c(b1Qc, b2Qc)
        ex4 <- ex[, setdiff(seq_len(ncol(ex)), setdiff(qcIdx, keepQc))]
        exReal <- suppressWarnings(correctDrift(
            ex4, method = "qcRSC", verbose = FALSE
        ))
        exSub <- ex4
        subMask <- SummarizedExperiment::colData(exSub)$sampleType == "pooledQC"
        subIds <- colnames(exSub)[subMask]
        SummarizedExperiment::colData(exSub)$sampleType[subMask] <- "dilutionQC"
        exSub <- suppressWarnings(correctDrift(
            exSub, method = "qcRSC", qcSamples = subIds, verbose = FALSE
        ))
        expect_identical(
            levels(plotData(plotFeatureOrder(exSub, feature = 1L))$panel)[1L],
            levels(plotData(plotFeatureOrder(exReal, feature = 1L))$panel)[1L]
        )
    }

    ## Log-scale y-axis label reflects the layer's recorded log base.
    exLog10 <- transformValues(ex, method = "log", base = 10, verbose = FALSE)
    yLog10 <- plotFeatureOrder(exLog10, feature = 1L, before = "transformed")
    expect_identical(yLog10$labels$y, "log10 intensity")
    exLn <- transformValues(ex, method = "log", base = exp(1), verbose = FALSE)
    expect_identical(
        plotFeatureOrder(exLn, feature = 1L, before = "transformed")$labels$y,
        "ln intensity"
    )

    ## Imputed note appears when imputed values occur only in the After panel.
    vs <- valueStatus(exImp)
    stCols <- SummarizedExperiment::colData(exImp)$sampleType == "study"
    impFeat <- rownames(vs)[which(rowSums(vs[, stCols] != "measured") > 0L)[1L]]
    pImp <- plotFeatureOrder(
        exImp, feature = impFeat, before = "raw", after = "imputed"
    )
    expect_match(
        oneLine(pImp$labels$subtitle), "imputed value\\(s\\) marked x"
    )

    ## LOESS reference curve honors recorded degree when n >= 8.
    exD <- ex[1L, SummarizedExperiment::colData(ex)$sampleType != "blank"]
    cdD <- SummarizedExperiment::colData(exD)
    cdD$batch <- "B1"
    SummarizedExperiment::colData(exD) <- cdD
    exD1 <- suppressWarnings(correctDrift(
        exD, method = "loess", span = 0.9, degree = 1L, verbose = FALSE
    ))
    exD2 <- suppressWarnings(correctDrift(
        exD, method = "loess", span = 0.9, degree = 2L, verbose = FALSE
    ))
    c1 <- layerOf(plotFeatureOrder(exD1, feature = 1L), "GeomLine")[[1L]]$data
    c2 <- layerOf(plotFeatureOrder(exD2, feature = 1L), "GeomLine")[[1L]]$data
    expect_gt(max(abs(c1$value - c2$value)), 1e-4)

    ## Fractional, overflowing, and vector layer arguments raise classed errors.
    expect_error(
        plotFeatureOrder(ex, feature = 1.7), class = "mastro_error_input"
    )
    expect_error(
        plotFeatureOrder(ex, feature = 1e20), class = "mastro_error_input"
    )
    expect_error(
        plotFeatureOrder(ex, feature = 1L, before = c("raw", "raw")),
        class = "mastro_error_input"
    )
})

test_that("plotFeatureOrder draws the LOESS curve the correction removed", {
    ## 65 injections with the QCs bunched at the start and one at the end:
    ## correctDrift() uses a wider span than requested there, and the figure
    ## must show that curve. Known answer: at every injection, what the
    ## correction removed is the curve less the median of the QC values.
    qc <- c(1L, 2L, 3L, 4L, 65L)
    logMat <- withr::with_seed(7L, matrix(
        stats::rnorm(2L * 65L, 14, 0.2), nrow = 2L,
        dimnames = list(c("F1", "F2"), sprintf("S%02d", 1:65))
    ))
    cd <- data.frame(
        sampleType = ifelse(seq_len(65L) %in% qc, "pooledQC", "study"),
        injectionOrder = seq_len(65L), row.names = colnames(logMat)
    )
    x <- MastroExperiment(2^logMat, colData = cd, verbose = FALSE)
    curveOf <- function(obj) {
        layerOf(plotFeatureOrder(obj, feature = "F1"), "GeomLine")[[1L]]$data
    }
    for (bound in c(1, Inf)) {
        done <- suppressWarnings(correctDrift(
            x, "loess", maxNoiseGain = bound, verbose = FALSE
        ))
        removed <- logMat["F1", ] - log2(
            SummarizedExperiment::assay(done, "driftCorrected")["F1", ]
        )
        drawn <- curveOf(done)
        expect_identical(drawn$injectionOrder, as.numeric(seq_len(65L)))
        expect_equal(
            drawn$value - stats::median(logMat["F1", qc]), unname(removed),
            tolerance = 1e-8
        )
        ## The panel before the correction stays the first one.
        built <- ggplot2::ggplot_build(plotFeatureOrder(done, feature = "F1"))
        panels <- as.character(built$layout$layout$panel)
        expect_match(panels[1L], "^Before correction")
        expect_match(panels[2L], "^After correction")
        ## A QC excluded after the correction was still part of it.
        later <- filterSamples(done, exclude = "S03", verbose = FALSE)
        xy <- c("injectionOrder", "value")
        expect_equal(curveOf(later)[, xy], drawn[, xy])
    }
})

test_that("plotFeatureOrder gives a group the color it has elsewhere", {
    ex <- exampleData()
    ex$group <- factor(ex$group, levels = c("treated", "control"))
    built <- ggplot2::ggplot_build(plotFeatureOrder(ex, rownames(ex)[1L]))
    fill <- built$plot$scales$get_scales("fill")
    want <- MastroLab:::.groupColors(levels(ex$group), "mastro", NULL)
    expect_identical(
        fill$map(c("treated", "control")), unname(want[c("treated", "control")])
    )
    expect_identical(
        intersect(fill$breaks, levels(ex$group)), c("treated", "control")
    )
})
