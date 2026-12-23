#' @include checkData.R
#' @include figureHelpers.R
NULL

## Quality-control figures drawn from stored QC results.
## One function per plot: plotRSD(), plotDRatio(), plotRunOrder(),
## plotRLA(), plotInternalStandards(), plotMissingness(), plotQCScores(),
## plotFlags(), plotReadiness(), plotLineage().

.requireStoredQC <- function(x) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    qcItem <- rec$results$qcMetrics
    hasFlagCol <- "qcFlagged" %in% colnames(SummarizedExperiment::rowData(x))
    if (is.null(qcItem) || !hasFlagCol) {
        .mastroAbort(c(
            "No stored QC metrics found on {.arg x}.",
            "i" = "Run {.code x <- qcMetrics(x)} before drawing this plot."
        ))
    }
    qcItem$value
}

## The finite stored values of a per-feature QC statistic over the active
## features, or a requirement error naming what the statistic needs.
.qcFeatureValues <- function(x, column, what, needs) {
    rd <- SummarizedExperiment::rowData(x)
    vals <- as.numeric(rd[[column]][.activeFeatures(x)])
    vals <- vals[is.finite(vals)]
    if (length(vals) == 0L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "No finite %s values available to plot.", what
                )),
                "i" = needs
            ),
            class = "mastro_error_requirement"
        )
    }
    vals
}

## Subtitle of a cumulative QC plot: the share of features at or below the
## stored threshold.
.qcPassSubtitle <- function(vals, cutoff, what) {
    sprintf(
        "%.1f%% of %d assessable features <= %.1f%% %s",
        100 * mean(vals <= cutoff), length(vals), cutoff, what
    )
}

## The cumulative curve of a QC statistic (first column of `df`, sorted;
## `ecdf` the share at or below it) with its stored threshold. One class:
## the curve takes the first color of the palette, or of `colors`.
.qcEcdfPlot <- function(df, cutoff, fo, curve) {
    colour <- .groupColors(curve, fo$spec$palette, fo$opts$colors)[[1L]]
    xCol <- names(df)[1L]
    ggplot2::ggplot(
        df, ggplot2::aes(x = .data[[xCol]], y = .data$ecdf * 100)
    ) +
        ggplot2::geom_step(linewidth = fo$sizes$line, colour = colour) +
        .referenceLines(fo, v = cutoff)
}

#' Cumulative distribution of the pooled-QC RSD of the features
#'
#' Draws, from the stored `qcMetrics()` result, the share of features whose
#' relative standard deviation (RSD) across pooled QCs is at or below each
#' value, with the stored `maxRSD` threshold as a dashed line. The robust
#' RSD is drawn when `qcMetrics(robust = TRUE)` stored it. Nothing is
#' recomputed.
#'
#' Defaults of this plot: a free panel shape; no legend (one curve, in the
#' first color of the palette, or of `colors`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     active feature with a finite RSD: `rsd` (sorted) and `ecdf`, the
#'     share of those features at or below it.
#'
#' @section What it needs:
#' - A `MastroExperiment` on which `qcMetrics()` has been run, with at least
#'   3 active pooled QCs.
#'
#' @references
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' @family qc
#' @seealso `qcMetrics()`, `plotDRatio()`, `figureOptions`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' plotRSD(ex)
plotRSD <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    qcInfo <- .requireStoredQC(x)
    robust <- isTRUE(qcInfo$robust)
    vals <- .qcFeatureValues(
        x, if (robust) "qcRobustRSD" else "qcRSD", "pooled-QC RSD",
        "At least 3 active QC samples are required for QC RSD."
    )
    cutoff <- qcInfo$thresholds$maxRSD
    df <- data.frame(rsd = sort(vals), ecdf = seq_along(vals) / length(vals))
    p <- .qcEcdfPlot(df, cutoff, fo, "RSD") +
        ggplot2::labs(
            title = "QC precision",
            subtitle = .qcPassSubtitle(
                vals, cutoff, if (robust) "robust RSD" else "RSD"
            ),
            x = if (robust) "Robust pooled-QC RSD (%)" else "Pooled-QC RSD (%)",
            y = "Cumulative features (%)"
        )
    .finishFigure(p, fo, "qc")
}

#' Cumulative distribution of the D-ratios of the features
#'
#' Draws, from the stored `qcMetrics()` result, the share of features whose
#' dispersion ratio (D-ratio: the spread across pooled QCs as a percentage
#' of the spread across study samples) is at or below each value. The stored
#' `maxDRatio` threshold is drawn as a dashed line. The robust D-ratio (MAD
#' instead of SD) is drawn when `qcMetrics(robust = TRUE)` stored it.
#' Nothing is recomputed.
#'
#' Defaults of this plot: a free panel shape; no legend (one curve, in the
#' first color of the palette, or of `colors`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     active feature with a finite D-ratio: `dRatio` (sorted) and `ecdf`,
#'     the share of those features at or below it.
#'
#' @section What it needs:
#' - A `MastroExperiment` on which `qcMetrics()` has been run, with at least
#'   3 active pooled QCs and 3 active study samples.
#'
#' @references
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' @family qc
#' @seealso `qcMetrics()`, `plotRSD()`, `figureOptions`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' plotDRatio(ex)
plotDRatio <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    qcInfo <- .requireStoredQC(x)
    robust <- isTRUE(qcInfo$robust)
    vals <- .qcFeatureValues(
        x, if (robust) "robustDRatio" else "dRatio", "D-ratio",
        paste(
            "D-ratio requires >= 3 active QC samples and >= 3",
            "active study samples."
        )
    )
    cutoff <- qcInfo$thresholds$maxDRatio
    df <- data.frame(dRatio = sort(vals), ecdf = seq_along(vals) / length(vals))
    p <- .qcEcdfPlot(df, cutoff, fo, "D-ratio") +
        ggplot2::labs(
            title = "Dispersion ratio",
            subtitle = .qcPassSubtitle(
                vals, cutoff, if (robust) "robust D-ratio" else "D-ratio"
            ),
            x = if (robust) {
                "Robust D-ratio: 100 * MAD(QC) / MAD(study) (%)"
            } else {
                "D-ratio: 100 * SD(QC) / SD(study) (%)"
            },
            y = "Cumulative features (%)"
        )
    .finishFigure(p, fo, "qc")
}

## The data of the run-order plot: every active sample with a run position
## and a stored median log2 intensity, with its role and batch.
.runOrderData <- function(x, batch) {
    cd <- SummarizedExperiment::colData(x)
    if (!"injectionOrder" %in% colnames(cd)) {
        .mastroAbort(
            c(
                "Run-order plot requires {.code colData(x)$injectionOrder}.",
                "x" = "MastroLab never guesses run order from column position.",
                "i" = "Set {.code colData(x)$injectionOrder} and re-run."
            ),
            class = "mastro_error_requirement"
        )
    }
    actS <- .activeSamples(x)
    bVec <- if (!is.null(batch) && batch %in% colnames(cd)) {
        as.character(cd[[batch]][actS])
    } else {
        rep("All", sum(actS))
    }
    df <- data.frame(
        sampleId = colnames(x)[actS],
        injectionOrder = as.numeric(cd$injectionOrder[actS]),
        medianLog2 = as.numeric(cd$sampleMedianLogIntensity[actS]),
        sampleType = .sampleRoles(x)[actS],
        batch = bVec,
        stringsAsFactors = FALSE
    )
    df[!is.na(df$injectionOrder) & !is.na(df$medianLog2), , drop = FALSE]
}

## Interior x-axis breaks for dense narrow multi-batch facets so ticks
## never collide with neighboring panel borders.
.interiorBreaks <- function(n = 2L) {
    function(lims) {
        span <- diff(lims)
        if (!is.finite(span) || span <= 0) {
            return(lims[1L])
        }
        pad <- 0.14 * span
        b <- pretty(lims, n = 4L)
        inner <- b[b >= lims[1L] + pad & b <= lims[2L] - pad]
        if (length(inner) >= n) {
            idx <- unique(round(seq(1, length(inner), length.out = n)))
            return(inner[idx])
        }
        unique(round(lims[1L] + c(0.25, 0.75) * span))
    }
}

#' Sample median signal against injection order
#'
#' Draws, from the stored `qcMetrics()` result, each sample's median log2
#' intensity against its position in the run (`colData(x)$injectionOrder`),
#' colored and shaped by sample role. The study-sample median appears as a
#' dashed line, with one panel per batch, in the order of the run or, when the
#' run order starts again in every batch, of the sample table. Drift, failed
#' injections and blanks stand out. Nothing is recomputed.
#'
#' Defaults of this plot: a free panel shape, opaque points, and the legend
#' below the panel (none when one role only is drawn). Sample roles take the
#' default role colors: study samples the first palette color, dilution QCs
#' the third, pooled QCs and blanks the reserved near-black and grays;
#' `colors` names roles.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param batch Character string naming a batch column in `colData(x)`
#'     (`"batch"` by default). With two or more batches the plot has one
#'     panel per batch; a column that does not exist gives one panel.
#' @param features Optional single feature ID or row index. When given,
#'     delegates to `plotFeatureOrder()` to plot that feature across injection
#'     order before and after drift correction.
#' @param scales Character string choosing whether multi-batch panels use
#'     independent x-axes (`"free_x"`, default) or a shared x-axis
#'     (`"fixed"`). Independent axes are noted in the subtitle.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     active sample with a run position and a stored median, whatever
#'     `samples` shows. Each row carries `sampleId`, `injectionOrder`, and
#'     `medianLog2`. Role and batch appear in `sampleType` and `batch`.
#'
#' @section What it needs:
#' - A `MastroExperiment` on which `qcMetrics()` has been run, with
#'   `colData(x)$injectionOrder`. Column position is not used as run order.
#'
#' @family qc
#' @seealso `qcMetrics()`, `plotFeatureOrder()`, `plotRLA()`,
#'     `plotInternalStandards()`, `figureOptions`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' plotRunOrder(ex)
#' plotRunOrder(ex, samples = c("study", "pooledQC"), style = "journal")
plotRunOrder <- function(
    x, batch = "batch", features = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    samples = NULL,
    scales = c("free_x", "fixed")
) {
    if (!is.null(features)) {
        if (length(features) != 1L) {
            .mastroAbort(
                "`features` in `plotRunOrder()` must name a single feature.",
                class = "mastro_error_input"
            )
        }
        return(plotFeatureOrder(
            x, feature = features, batch = batch,
            title = title, subtitle = subtitle, caption = caption,
            xlab = xlab, ylab = ylab, colors = colors, palette = palette,
            style = style, legend = legend, fontSize = fontSize,
            pointSize = pointSize, pointAlpha = pointAlpha,
            pointEdge = pointEdge, aspect = aspect, xlim = xlim, ylim = ylim,
            relabel = relabel, tag = tag, spec = spec, samples = samples
        ))
    }
    scales <- match.arg(scales)
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    .requireStoredQC(x)
    df <- .runOrderData(x, batch)
    keep <- .samplesKeep(df$sampleType, samples)
    nBatches <- length(unique(df$batch))
    medLine <- stats::median(
        df$medianLog2[df$sampleType == "study"], na.rm = TRUE
    )
    subTxt <- if (nBatches >= 2L && identical(scales, "free_x")) {
        "Batch panels use independent x-axes"
    } else {
        NULL
    }
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data$injectionOrder, y = .data$medianLog2)
    ) +
        .referenceLines(fo, h = medLine) +
        .rolePointLayers(fo, keep) +
        .roleScales(fo, keep(df)$sampleType) +
        ggplot2::labs(
            title = "Median log2 signal vs injection order",
            subtitle = subTxt,
            x = "Injection order",
            y = "Sample median log2 intensity"
        )
    if (nBatches >= 2L) {
        ## The panels follow the run ("b2" before "b10").
        inRun <- .batchesAlongRun(df$injectionOrder, df$batch)
        p <- p + ggplot2::facet_wrap(
            ggplot2::vars(batch = factor(.data$batch, levels = inRun)),
            scales = scales
        )
    }
    ## Four panels side by side are as narrow in a full-width figure as two
    ## or three are in a single column: two ticks each, clear of the borders.
    fourAcross <- ggplot2::wrap_dims(nBatches)[2L] >= 4L
    if (fourAcross || (nBatches >= 4L && fo$spec$width <= 115)) {
        p <- p +
            ggplot2::scale_x_continuous(
                breaks = .interiorBreaks(2L),
                expand = ggplot2::expansion(mult = c(0.08, 0.08))
            ) +
            ggplot2::theme(panel.spacing.x = grid::unit(6, "pt"))
    }
    .finishFigure(
        p, fo, "qc",
        defaults = list(legend = .singleClassLegend(keep(df)$sampleType))
    )
}

## The places of the samples along the run, by the batches that qcMetrics()
## was given.
.qcRunPositions <- function(x) {
    stored <- .requireStoredQC(x)
    .runPositionsOf(
        SummarizedExperiment::colData(x),
        if ("batchColumn" %in% names(stored)) stored$batchColumn else "batch",
        .activeSamples(x)
    )
}

## The data of the RLA plot: each active sample's stored median relative
## log abundance and +/- half its stored IQR, at its run position (or its
## position among the active samples when there is no run order).
.rlaData <- function(x) {
    cd <- SummarizedExperiment::colData(x)
    actS <- .activeSamples(x)
    run <- if ("injectionOrder" %in% colnames(cd)) {
        .qcRunPositions(x)
    } else {
        list(at = cumsum(actS), label = "Active sample position")
    }
    med <- as.numeric(cd$sampleRLAMedian[actS])
    iqrHalf <- 0.5 * as.numeric(cd$sampleRLAIQR[actS])
    df <- data.frame(
        order = run$at[actS],
        rlaMedian = med,
        rlaLow = med - iqrHalf,
        rlaHigh = med + iqrHalf,
        sampleType = .sampleRoles(x)[actS],
        stringsAsFactors = FALSE
    )
    list(df = df[!is.na(df$rlaMedian), , drop = FALSE], xLabel = run$label)
}

## IQR bars for plotRLA: pooled QCs always drawn last on top; on dense runs
## (> 60 samples) non-QC bars are drawn thinner and fainter underneath so QCs
## stay readable without merging into a solid block.
.rlaLineLayers <- function(fo, keep, nShown) {
    barAes <- ggplot2::aes(
        ymin = .data$rlaLow, ymax = .data$rlaHigh, colour = .data$sampleType
    )
    if (nShown <= 60L) {
        orderedKeep <- function(d) {
            d <- keep(d)
            d[order(d$sampleType == "pooledQC"), , drop = FALSE]
        }
        return(ggplot2::geom_linerange(
            barAes, data = orderedKeep, alpha = 0.65, linewidth = fo$sizes$line
        ))
    }
    list(
        ggplot2::geom_linerange(
            barAes,
            data = function(d) {
                d <- keep(d)
                d[d$sampleType != "pooledQC", , drop = FALSE]
            },
            alpha = 0.35, linewidth = 0.45 * fo$sizes$line
        ),
        ggplot2::geom_linerange(
            barAes,
            data = function(d) {
                d <- keep(d)
                d[d$sampleType == "pooledQC", , drop = FALSE]
            },
            alpha = 0.9, linewidth = fo$sizes$line
        )
    )
}

#' Relative log abundance of each sample over the run
#'
#' Draws, from the stored `qcMetrics()` result, each sample's median
#' relative log abundance (RLA: log2 intensity minus the feature's median)
#' as a point and half its interquartile range either side as a bar.
#' Samples are ordered by run position and colored and shaped by sample
#' role. A sample far from zero, or with a long bar, differs from the others
#' as a whole. Nothing is recomputed.
#'
#' Defaults of this plot: a free panel shape, opaque points with 65% opaque
#' bars, and the legend below the panel (none when one role only is drawn).
#' Sample roles take the default role colors (see `plotRunOrder()`);
#' `colors` names roles.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     active sample with a stored RLA median, whatever `samples` shows.
#'     Sample position and role are in `order` (run position) and
#'     `sampleType`. The RLA summary columns are `rlaMedian`, `rlaLow`, and
#'     `rlaHigh`.
#'
#' @section What it needs:
#' - A `MastroExperiment` on which `qcMetrics()` has been run. Samples are
#'   placed by `colData(x)$injectionOrder` when it exists, otherwise by
#'   their position among the active samples. When the run order starts again
#'   in every batch, the batches given to `qcMetrics()` are placed one after the
#'   other.
#'
#' @references
#' De Livera AM et al. (2012) Normalizing and integrating metabolomics data.
#' *Anal Chem* 84(24):10768-10776. \doi{10.1021/ac302748b}
#'
#' @family qc
#' @seealso `qcMetrics()`, `plotRunOrder()`, `figureOptions`,
#'     and `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' plotRLA(ex)
plotRLA <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    samples = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    .requireStoredQC(x)
    rd <- .rlaData(x)
    keep <- .samplesKeep(rd$df$sampleType, samples)
    shown <- keep(rd$df)$sampleType
    p <- ggplot2::ggplot(
        rd$df, ggplot2::aes(x = .data$order, y = .data$rlaMedian)
    ) +
        .referenceLines(fo, h = 0) +
        .rlaLineLayers(fo, keep, length(shown)) +
        .rolePointLayers(fo, keep) +
        .roleScales(fo, shown, lines = TRUE) +
        ggplot2::labs(
            title = "Relative log abundance summary",
            subtitle = "Points show sample median RLA; bars span +/- 0.5 IQR",
            x = rd$xLabel,
            y = "Relative log2 abundance"
        )
    .finishFigure(
        p, fo, "qc", defaults = list(legend = .singleClassLegend(shown))
    )
}

## The data of the internal-standard plot: log2 of each standard's values
## in the layer the QC metrics were computed on (values <= 0 missing), one
## row per standard and active sample, sorted by standard and run position.
.isTraceData <- function(x, qcInfo) {
    isExp <- .internalStandardsOf(x)
    if (is.null(isExp) || nrow(isExp) == 0L) {
        .mastroAbort(
            "No internal standards found in {.arg x}.",
            class = "mastro_error_requirement"
        )
    }
    cd <- SummarizedExperiment::colData(x)
    if (!"injectionOrder" %in% colnames(cd)) {
        .mastroAbort(
            paste(
                "Internal-standard trace plot needs",
                "{.code colData(x)$injectionOrder}."
            ),
            class = "mastro_error_requirement"
        )
    }
    actS <- .activeSamples(x)
    isMat <- as.matrix(SummarizedExperiment::assay(isExp, qcInfo$layer))[
        , actS, drop = FALSE
    ]
    isMat[!is.na(isMat) & isMat <= 0] <- NA_real_
    logIs <- log2(isMat)
    inj <- .qcRunPositions(x)$at[actS]
    roles <- .sampleRoles(x)[actS]
    rows <- lapply(seq_len(nrow(logIs)), function(i) {
        data.frame(
            standardId = rownames(logIs)[i],
            injectionOrder = inj,
            log2Intensity = as.numeric(logIs[i, ]),
            sampleType = roles,
            stringsAsFactors = FALSE
        )
    })
    df <- do.call(rbind, rows)
    df[order(df$standardId, df$injectionOrder), , drop = FALSE]
}

.isShortMode <- function(m) {
    if (is.na(m) || !nzchar(m)) {
        return("")
    }
    ml <- tolower(trimws(as.character(m)))
    if (ml %in% c("positive", "pos", "+")) {
        return("pos")
    }
    if (ml %in% c("negative", "neg", "-")) {
        return("neg")
    }
    as.character(m)
}

.isRowAnnotationParts <- function(rd, idx) {
    if (is.null(rd)) {
        return(character())
    }
    parts <- character()
    if ("lipidClass" %in% colnames(rd)) {
        lc <- trimws(as.character(rd$lipidClass[idx]))
        if (!is.na(lc) && nzchar(lc)) parts <- c(parts, lc)
    }
    if ("ionMode" %in% colnames(rd)) {
        md <- .isShortMode(rd$ionMode[idx])
        if (nzchar(md)) parts <- c(parts, md)
    }
    parts
}

.isNamedStandard <- function(id, rd, nameCol, idx) {
    if (is.null(nameCol)) {
        return(NULL)
    }
    nm <- trimws(as.character(rd[[nameCol]][idx]))
    if (!is.na(nm) && nzchar(nm) && !identical(nm, id)) {
        return(sprintf("%s: %s", id, nm))
    }
    NULL
}

.isOneStripLabel <- function(id, isExp, rd, nameCol, relabel) {
    if (!is.null(relabel) && id %in% names(relabel)) {
        return(unname(relabel[[id]]))
    }
    idx <- if (!is.null(isExp)) match(id, rownames(isExp)) else NA_integer_
    if (is.na(idx)) {
        return(id)
    }
    named <- .isNamedStandard(id, rd, nameCol, idx)
    if (!is.null(named)) {
        return(named)
    }
    parts <- .isRowAnnotationParts(rd, idx)
    if (length(parts) > 0L) {
        sprintf("%s (%s)", id, paste(parts, collapse = ", "))
    } else {
        id
    }
}

## Build informative facet strip labels for internal standards from rowData
## metadata (compound/standard name, lipidClass, and/or ionMode), while keeping
## raw standard IDs intact in plotData().
.isStandardStripLabels <- function(x, ids, relabel = NULL) {
    isExp <- .internalStandardsOf(x)
    rd <- if (!is.null(isExp)) SummarizedExperiment::rowData(isExp) else NULL
    nameCols <- intersect(
        c("standardName", "compound", "metabolite", "name"),
        if (!is.null(rd)) colnames(rd) else character()
    )
    nameCol <- if (length(nameCols) > 0L) nameCols[1L] else NULL
    out <- vapply(
        ids, .isOneStripLabel, character(1),
        isExp = isExp, rd = rd, nameCol = nameCol, relabel = relabel
    )
    stats::setNames(out, ids)
}

.hardWrapStripPiece <- function(piece, roomPt, sizePt, bold) {
    if (!nzchar(piece) || .textWidthPt(piece, sizePt, bold) <= roomPt) {
        return(piece)
    }
    chars <- strsplit(piece, "", fixed = TRUE)[[1L]]
    out <- character()
    cur <- ""
    for (ch in chars) {
        cand <- paste0(cur, ch)
        if (!nzchar(cur) || .textWidthPt(cand, sizePt, bold) <= roomPt) {
            cur <- cand
        } else {
            out <- c(out, cur)
            cur <- ch
        }
    }
    if (nzchar(cur)) {
        out <- c(out, cur)
    }
    out
}

.splitLongStripToken <- function(tok, roomPt, sizePt, bold) {
    if (.textWidthPt(tok, sizePt, bold) <= roomPt) {
        return(tok)
    }
    parts <- strsplit(tok, "(?<=[_:/-])", perl = TRUE)[[1L]]
    pieces <- unlist(
        lapply(
            parts, .hardWrapStripPiece,
            roomPt = roomPt, sizePt = sizePt, bold = bold
        ),
        use.names = FALSE
    )
    if (length(pieces) <= 1L) {
        return(pieces)
    }
    out <- character()
    cur <- pieces[1L]
    for (p in pieces[-1L]) {
        cand <- paste0(cur, p)
        if (.textWidthPt(cand, sizePt, bold) <= roomPt) {
            cur <- cand
        } else {
            out <- c(out, cur)
            cur <- p
        }
    }
    c(out, cur)
}

.wrapISStripLabel <- function(label, roomPt, sizePt, bold = FALSE) {
    if (!nzchar(label) || .textWidthPt(label, sizePt, bold) <= roomPt) {
        return(label)
    }
    words <- strsplit(label, " ", fixed = TRUE)[[1L]]
    pieces <- character()
    noLeadSpace <- logical()
    for (w in words) {
        subP <- .splitLongStripToken(w, roomPt, sizePt, bold)
        pieces <- c(pieces, subP)
        noLeadSpace <- c(noLeadSpace, FALSE, rep(TRUE, length(subP) - 1L))
    }
    lines <- character()
    cur <- ""
    for (i in seq_along(pieces)) {
        w <- pieces[i]
        if (!nzchar(cur)) {
            cur <- w
        } else {
            sep <- if (noLeadSpace[i]) "" else " "
            cand <- paste0(cur, sep, w)
            if (.textWidthPt(cand, sizePt, bold) <= roomPt) {
                cur <- cand
            } else {
                lines <- c(lines, cur)
                cur <- w
            }
        }
    }
    if (nzchar(cur)) {
        lines <- c(lines, cur)
    }
    paste(lines, collapse = "\n")
}

.isHasLongStrips <- function(x, stripLabs) {
    isExp <- .internalStandardsOf(x)
    rd <- if (!is.null(isExp)) SummarizedExperiment::rowData(isExp) else NULL
    hasNameCol <- !is.null(rd) && any(
        c("standardName", "compound", "metabolite", "name") %in% colnames(rd)
    )
    maxCh <- if (length(stripLabs) > 0L) max(nchar(stripLabs)) else 0L
    (hasNameCol && maxCh > 16L) || maxCh > 22L
}

.isWrapForNcol <- function(stripLabs, ncolVal, stripPt, widthMm) {
    pt <- 72.27 / 25.4
    panelWPt <- max(
        (widthMm * pt - 44 - 8 * (ncolVal - 1L)) / ncolVal,
        45
    )
    roomPt <- if (ncolVal == 1L) {
        0.84 * panelWPt
    } else if (widthMm <= 115) {
        0.70 * panelWPt
    } else {
        min(0.76 * panelWPt, 110)
    }
    effSize <- 1.15 * stripPt
    wrapped <- vapply(
        stripLabs, .wrapISStripLabel, character(1),
        roomPt = roomPt, sizePt = effSize, bold = FALSE
    )
    list(
        wrapped = wrapped,
        maxLines = max(vapply(wrapped, .lineCount, integer(1)), 1L),
        roomPt = roomPt
    )
}

.isLongAspect <- function(ncolVal, nRows, widthMm) {
    if (ncolVal == 1L && nRows >= 4L) {
        return(min(0.24, max(0.14, (120 / nRows - 4) / max(widthMm - 18, 40))))
    }
    if (nRows >= 3L) 0.34 else NULL
}

.isFacetLayout <- function(x, stripLabs, nStd, fo) {
    if (!.isHasLongStrips(x, stripLabs)) {
        ncolVal <- if (nStd >= 9L && nStd <= 10L && fo$spec$height < 75) {
            5L
        } else {
            NULL
        }
        return(list(
            ncol = ncolVal, labels = stripLabs, stripPt = NULL,
            aspect = NULL, hasLong = FALSE, maxLines = 1L
        ))
    }
    ncolVal <- min(2L, nStd)
    stripPt <- max(fo$spec$minSize, round(fo$spec$axisSize * 0.78, 2))
    fit <- .isWrapForNcol(stripLabs, ncolVal, stripPt, fo$spec$width)
    if (fo$spec$width < 100 && ncolVal > 1L && fit$maxLines > 2L) {
        ncolVal <- 1L
        fit <- .isWrapForNcol(stripLabs, ncolVal, stripPt, fo$spec$width)
    }
    nRows <- as.integer(ceiling(nStd / ncolVal))
    list(
        ncol = ncolVal,
        labels = stats::setNames(fit$wrapped, names(stripLabs)),
        stripPt = stripPt,
        aspect = .isLongAspect(ncolVal, nRows, fo$spec$width),
        hasLong = TRUE,
        maxLines = fit$maxLines
    )
}

#' Internal-standard intensities over the run
#'
#' Draws, for each internal standard in `altExp(x, "internal_standards")`,
#' its log2 intensity in every sample against run position, one panel per
#' standard. Points are colored and shaped by sample role over a light line
#' that joins them in run order. The layer drawn is the one the stored
#' `qcMetrics()` result was computed on. Nothing is recomputed.
#'
#' Defaults of this plot: a free panel shape, opaque points, and the legend
#' below the panel (none when one role only is drawn). Sample roles take the
#' default role colors (see `plotRunOrder()`); `colors` names roles.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param scales Character string choosing whether internal-standard panels
#'     share one y-axis (`"fixed"`, default) or use independent y-axes
#'     (`"free_y"`). Independent axes are noted in the subtitle.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     standard and active sample with `standardId`, `injectionOrder`, and
#'     `sampleType`. `log2Intensity` holds the plotted value (missing where
#'     the value is missing or not positive).
#'
#' @section What it needs:
#' - A `MastroExperiment` on which `qcMetrics()` has been run, with
#'   internal standards in `altExp(x, "internal_standards")` and
#'   `colData(x)$injectionOrder`. When the run order starts again in every
#'   batch, the batches given to `qcMetrics()` are placed one after the other.
#'
#' @family qc
#' @seealso `qcMetrics()`, `plotRunOrder()`, `figureOptions`,
#'     and the website article `r .articleLink("drift-and-batch-correction")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' plotInternalStandards(ex)
plotInternalStandards <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    scales = c("fixed", "free_y")
) {
    scales <- match.arg(scales)
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    qcInfo <- .requireStoredQC(x)
    df <- .isTraceData(x, qcInfo)
    stdIds <- unique(df$standardId)
    stripLabs <- .isStandardStripLabels(x, stdIds, fo$opts$relabel)
    nStd <- length(stdIds)
    lay <- .isFacetLayout(x, stripLabs, nStd, fo)
    labFn <- ggplot2::as_labeller(lay$labels)
    if (isTRUE(lay$hasLong)) {
        attr(labFn, "mastroNoEllipsis") <- TRUE
        attr(labFn, "mastroPreWrapped") <- TRUE
        attr(labFn, "mastroStripLines") <- lay$maxLines
    }
    subTxt <- if (nStd >= 2L && identical(scales, "free_y")) {
        "Panels use independent y-axes"
    } else {
        NULL
    }
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data$injectionOrder, y = .data$log2Intensity)
    ) +
        ggplot2::geom_line(
            colour = .reservedColors[["notSignificant"]],
            linewidth = fo$sizes$line, na.rm = FALSE
        ) +
        .rolePointLayers(fo, identity, na.rm = TRUE) +
        .roleScales(fo, df$sampleType) +
        ggplot2::scale_y_continuous(
            n.breaks = 3L,
            expand = ggplot2::expansion(mult = c(0.14, 0.14))
        ) +
        ggplot2::facet_wrap(
            ~standardId, scales = scales,
            ncol = lay$ncol,
            labeller = labFn
        ) +
        ggplot2::labs(
            title = "Internal-standard trajectories",
            subtitle = subTxt,
            x = .qcRunPositions(x)$label,
            y = "log2 intensity"
        )
    if (!is.null(lay$stripPt)) {
        p <- p + ggplot2::theme(
            strip.text = ggplot2::element_text(
                size = lay$stripPt, face = "plain", lineheight = 1.05
            ),
            panel.spacing.x = grid::unit(6, "pt")
        )
    }
    .finishFigure(
        p, fo, "qc",
        defaults = list(
            legend = .singleClassLegend(df$sampleType),
            aspect = lay$aspect
        )
    )
}

## The data of the missingness plot: the stored per-feature table of
## diagnoseMissingness(), features with a mean intensity and a missing rate;
## the subtitle names the stored intensity trend and mechanism.
.missingnessData <- function(x, relabel = NULL) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    missItem <- rec$results$missingness
    if (is.null(missItem)) {
        .mastroAbort(c(
            "No stored missingness diagnosis found on {.arg x}.",
            "i" = "Run {.code x <- diagnoseMissingness(x)} first."
        ))
    }
    missInfo <- missItem$value
    df <- missInfo$byFeature
    above <- missInfo$aboveLimit
    nStudyAbove <- if (!is.null(above)) {
        as.integer(sum(above$byFeature$studyCells))
    } else {
        0L
    }
    if (nStudyAbove > 0L && !is.null(above$trendMissingRate)) {
        df$studyMissingRate <- unname(
            above$trendMissingRate[match(
                df$featureId, names(above$trendMissingRate)
            )]
        )
    }
    df <- df[
        !is.na(df$meanLog2Intensity) & !is.na(df$studyMissingRate), ,
        drop = FALSE
    ]
    rhoVal <- missInfo$intensityTrend$rho
    mechTxt <- .readerLabel(missInfo$pattern$mechanism, relabel)
    subTxt <- if (is.na(rhoVal)) {
        sprintf("n = %d features | Mechanism: %s", nrow(df), mechTxt)
    } else {
        sprintf(
            "n = %d features | Spearman rho = %.2f; %s",
            nrow(df), rhoVal, mechTxt
        )
    }
    if (nStudyAbove > 0L) {
        subTxt <- sprintf(
            "%s (%d above-limit study %s left out)",
            subTxt, nStudyAbove, if (nStudyAbove == 1L) "gap" else "gaps"
        )
    }
    list(
        df = df, subtitle = subTxt,
        caption = .missingnessCaption(rhoVal, missInfo$log2Intensities),
        layer = missInfo$layer,
        xlab = .missingnessAxisTitle(missInfo$log2Intensities)
    )
}

## Caption noting that the x-axis plots mean observed intensities while the
## reported Spearman rho matches `diagnoseMissingness()` (median intensities);
## NULL when no Spearman rho is reported.
.missingnessCaption <- function(rhoVal, log2Intensities) {
    if (is.na(rhoVal)) {
        return(NULL)
    }
    scaleTxt <- if (isFALSE(log2Intensities)) "log" else "log2"
    sprintf(
        paste(
            "X-axis shows mean observed %s intensity; Spearman rho is",
            "computed on feature median %s intensities."
        ),
        scaleTxt, scaleTxt
    )
}

## The x axis title, from the stored scale of the intensities: log2, unless
## the result says the base of the layer's logarithm was not recorded
## (`log2Intensities = FALSE`: the values were kept as they were).
.missingnessAxisTitle <- function(log2Intensities) {
    if (isFALSE(log2Intensities)) {
        return(
            "Mean observed log intensity, base not recorded (study samples)"
        )
    }
    "Mean observed log2 intensity (study samples)"
}

#' Missing rate of the features against their abundance
#'
#' Draws, from the stored `diagnoseMissingness()` result, each feature's
#' missing rate in the study samples against its mean observed log2
#' intensity (on a log layer whose base is not recorded, the mean of its
#' values, and the axis says so). Missing values concentrated in
#' low-abundance features point to values below the limit of detection. The
#' subtitle gives the stored mechanism and Spearman rank correlation
#' (`intensityTrend$rho` from `diagnoseMissingness()`, computed on feature
#' median log2 intensities rather than the plotted x-axis mean intensities,
#' so it can differ slightly from a correlation on the plotted points, as
#' noted in the caption). When study gaps are recorded `"aboveLOQ"` in
#' `valueStatus(x)` (above the upper limit of quantification), plotted
#' points omit those gaps to match the intensity trend test, and the
#' subtitle counts how many were left out.
#' `results(x, "missingness")$byFeature$studyMissingRate` counts every empty
#' cell. Nothing is recomputed.
#'
#' Defaults of this plot: a free panel shape, no legend (one class of
#' points, in the first color of the palette, or of `colors`), and points
#' 70% opaque since many features share a missing rate of 0.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     per-feature table (`byFeature` of the stored result) for the features
#'     with a mean intensity and a missing rate.
#'
#' @section What it needs:
#' - A `MastroExperiment` on which `diagnoseMissingness()` has been run.
#'
#' @family qc
#' @seealso `diagnoseMissingness()`, `figureOptions`, and
#'     `vignette("missing-values", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- diagnoseMissingness(exampleData(), verbose = FALSE)
#' plotMissingness(ex)
plotMissingness <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    md <- .missingnessData(x, relabel = fo$opts$relabel)
    fill <- .groupColors("features", fo$spec$palette, fo$opts$colors)
    p <- ggplot2::ggplot(
        md$df,
        ggplot2::aes(
            x = .data$meanLog2Intensity, y = .data$studyMissingRate * 100
        )
    ) +
        .geomPoints(fo, fill = fill[[1L]], alpha = 0.7) +
        ggplot2::labs(
            title = "Missingness vs abundance",
            subtitle = md$subtitle,
            caption = md$caption,
            x = md$xlab,
            y = "Study-sample missing rate (%)"
        )
    .finishFigure(p, fo, "qc")
}

## Reads the stored PCA embedding (from fitPCA()) for the PCA panel. Plots
## read stored results and never compute statistics on the fly.
.storedPCAData <- function(x) {
    if (!"PCA" %in% .reducedDimNamesFast(x)) {
        .mastroAbort(
            c(
                "No stored PCA found on {.arg x}.",
                "x" = "{.fn plotQCScores} draws stored results and never
                    fits a PCA itself.",
                "i" = "Fit and store one first: {.code x <- fitPCA(x)}, then
                    {.code plotQCScores(x)}. {.fn fitPCA} says which layer
                    it used; transform and impute before it as
                    {.code ?fitPCA} describes."
            ),
            class = "mastro_error_requirement"
        )
    }
    emb <- SingleCellExperiment::reducedDim(x, "PCA")
    sc <- as.matrix(emb)
    if (ncol(sc) < 2L) {
        .mastroAbort(
            "The stored PCA has fewer than 2 components to plot.",
            class = "mastro_error_requirement"
        )
    }
    fd <- if (methods::is(emb, "LinearEmbeddingMatrix")) {
        SingleCellExperiment::factorData(emb)
    } else {
        NULL
    }
    pct <- if (!is.null(fd) && "percentVar" %in% colnames(fd)) {
        as.numeric(fd$percentVar[seq_len(2L)])
    } else {
        c(NA_real_, NA_real_)
    }
    keep <- .activeSamples(x) & !is.na(sc[, 1L]) & !is.na(sc[, 2L])
    list(
        df = data.frame(
            sampleId = colnames(x)[keep],
            PC1 = sc[keep, 1L],
            PC2 = sc[keep, 2L],
            sampleType = .sampleRoles(x)[keep],
            stringsAsFactors = FALSE
        ),
        pct = pct
    )
}

## Axis title of principal component `k`, with its stored percentage of
## variance when there is one.
.pcAxisLabel <- function(k, pct) {
    if (is.na(pct)) sprintf("PC%d", k) else sprintf("PC%d (%.1f%%)", k, pct)
}

## Which samples of the QC scores plot are labeled: `labels` names samples
## among those drawn (NULL: none). A count is refused: samples have no
## ranking to label "the strongest" by.
.qcScoreLabels <- function(labels, shown) {
    if (is.null(labels)) {
        return(character())
    }
    if (!is.character(labels) || length(labels) == 0L || anyNA(labels)) {
        .optionError("labels", "NULL or names of samples drawn", labels)
    }
    .checkPlotNames(labels, shown, "labels", "samples")
    unique(labels)
}

## The sample roles named on the QC scores plot, with the samples drawn
## (`shown`) of each: NULL when the plot draws its legend (.namedGroups()),
## or none because one role only is drawn.
.qcScoreNamedRoles <- function(fo, shown) {
    if (length(unique(shown$sampleType)) < 2L) {
        return(NULL)
    }
    .namedGroups(fo, data.frame(
        x = shown$PC1, y = shown$PC2, class = shown$sampleType,
        stringsAsFactors = FALSE
    ))
}

## Concise sample-count subtitle for plotQCScores().
.qcRoleCountSubtitle <- function(roles, relabel = NULL) {
    known <- c(
        "study", "pooledQC", "dilutionQC", "processBlank", "solventBlank"
    )
    lvls <- c(intersect(known, unique(roles)), setdiff(unique(roles), known))
    cnts <- vapply(lvls, function(r) sum(roles == r), integer(1))
    labs <- tolower(.readerLabel(lvls, relabel))
    labs <- sub("^study sample$", "study", labs)
    labs <- gsub("pooled qc", "pooled QC", labs, fixed = TRUE)
    labs <- gsub("dilution qc", "dilution QC", labs, fixed = TRUE)
    sprintf(
        "n = %d samples (%s)",
        length(roles),
        paste(sprintf("%d %s", cnts, labs), collapse = ", ")
    )
}

#' Scores of the stored PCA, colored by sample role
#'
#' Draws the first two principal components of the PCA stored by
#' `fitPCA()`, each sample colored and shaped by its role: pooled QCs
#' should cluster tightly near the center of the study samples, and blanks
#' or failed injections stand apart. The plot never fits a PCA. The axis
#' titles give the stored percentages of variance.
#'
#' Defaults of this plot: a square panel (`aspect = 1`), opaque points, no
#' labels, and the legend below the panel (none when one role only is
#' drawn). Sample roles take the default role colors (see
#' `plotRunOrder()`); `colors` names roles. In the house styles the roles
#' are named on the plot, each in a pill of its color, in place of their
#' legend (see `figureOptions` for when the legend is drawn instead).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param labels Optional character vector of sample names (column names of
#'     `x`) written next to their points; they must be among the samples
#'     drawn. `NULL` (default): none. Unlike feature plots and `plotScores()`,
#'     a numeric count is not accepted here; supply explicit sample names.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     active sample with both scores, whatever `samples` shows. Columns
#'     are `sampleId`, `PC1`, `PC2`, and `sampleType`.
#'
#' @section What it needs:
#' - A `MastroExperiment` with a PCA stored by `x <- fitPCA(x)` (two
#'   components or more).
#'
#' @family qc
#' @seealso `fitPCA()`, `plotScores()`, `figureOptions`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- filterFeatures(qcMetrics(exampleData(), verbose = FALSE),
#'     verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- imputeMissing(ex, method = "halfMin", verbose = FALSE)
#' ex <- fitPCA(ex, verbose = FALSE)
#' plotQCScores(ex)
#' plotQCScores(ex, samples = c("study", "pooledQC"))
plotQCScores <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    labels = NULL, samples = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    pcaData <- .storedPCAData(x)
    df <- pcaData$df
    keep <- .samplesKeep(df$sampleType, samples)
    shownDf <- keep(df)
    ids <- .qcScoreLabels(labels, shownDf$sampleId)
    named <- .qcScoreNamedRoles(fo, shownDf)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$PC1, y = .data$PC2)) +
        .referenceLines(fo, h = 0, v = 0) +
        .rolePointLayers(fo, keep) +
        .roleScales(fo, shownDf$sampleType, named = !is.null(named)) +
        ggplot2::labs(
            title = "QC PCA overview (pooled QCs should cluster tightly)",
            subtitle = .qcRoleCountSubtitle(
                shownDf$sampleType, fo$opts$relabel
            ),
            x = .pcAxisLabel(1L, pcaData$pct[1L]),
            y = .pcAxisLabel(2L, pcaData$pct[2L])
        )
    if (!is.null(named)) {
        p <- p + .groupNamePills(
            fo, named, .roleLineColors(fo, named$class)
        )
    }
    if (length(ids) > 0L) {
        p <- p + .featureLabelLayer(
            df[match(ids, df$sampleId), , drop = FALSE],
            ggplot2::aes(x = .data$PC1, y = .data$PC2, label = .data$sampleId),
            fo
        )
    }
    .finishFigure(p, fo, "qc", defaults = list(
        aspect = 1, legend = .singleClassLegend(shownDf$sampleType)
    ))
}

## The data of the flags plot: the stored counts of flagged features and
## samples per rule, rules in reverse order of appearance (top to bottom
## once the axes are flipped).
.flagsData <- function(qcInfo) {
    fSum <- qcInfo$featureSummary
    sSum <- qcInfo$sampleSummary
    fSum$target <- "Features"
    sSum$target <- "Samples"
    df <- rbind(fSum, sSum)
    df$rule <- factor(df$rule, levels = rev(unique(df$rule)))
    df
}

## A note for each panel in which no rule flagged anything ("No samples
## flagged"), placed in the middle of that panel, so that an empty panel
## says why it is empty. A function of the plot's data, for layer data.
.flagsEmptyNote <- function(d, narrow = FALSE) {
    empty <- vapply(
        split(d$nFlagged, d$target), function(v) all(v == 0), logical(1)
    )
    fmt <- if (isTRUE(narrow)) "No %s\nflagged" else "No %s flagged"
    rows <- lapply(names(empty)[empty], function(tg) {
        rules <- as.character(sort(unique(d$rule[d$target == tg])))
        data.frame(
            target = tg, rule = rules[ceiling(length(rules) / 2)],
            nFlagged = 0.5, label = sprintf(fmt, tolower(tg)),
            stringsAsFactors = FALSE
        )
    })
    if (length(rows) == 0L) {
        return(data.frame(
            target = character(), rule = character(), nFlagged = numeric(),
            label = character()
        ))
    }
    do.call(rbind, rows)
}

## The count a bar holds where the style prints it (the rounded end of a
## bar): none for a rule that flagged nothing, whose bar is not drawn.
.flagsBarLabel <- ggplot2::aes(
    label = ifelse(.data$nFlagged > 0, as.character(.data$nFlagged), "")
)

## Denominator subtitle for plotFlags().
.flagsSubtitle <- function(qcInfo, x) {
    nFeat <- if (!is.null(qcInfo$nActiveFeatures)) {
        as.integer(qcInfo$nActiveFeatures)
    } else {
        sum(.activeFeatures(x))
    }
    nSamp <- if (!is.null(qcInfo$roleCounts)) {
        as.integer(sum(qcInfo$roleCounts))
    } else {
        sum(.activeSamples(x))
    }
    fAny <- qcInfo$featureSummary$nFlagged[
        qcInfo$featureSummary$rule == "anyFeatureRule"
    ]
    sAny <- qcInfo$sampleSummary$nFlagged[
        qcInfo$sampleSummary$rule == "anySampleRule"
    ]
    fFlag <- if (length(fAny) == 1L) as.integer(fAny) else 0L
    sFlag <- if (length(sAny) == 1L) as.integer(sAny) else 0L
    sprintf(
        "%d of %d features flagged | %d of %d samples flagged",
        fFlag, nFeat, sFlag, nSamp
    )
}

## Choose 1 vs 2 facet columns for plotFlags() so long relabeled rule names
## at narrow widths never squeeze facet strips into ellipsized titles.
.flagsFacetNcol <- function(df, fo) {
    if (fo$spec$width > 115) {
        return(2L)
    }
    labFn <- .labelFn(fo$opts$relabel)
    fLabs <- labFn(as.character(unique(df$rule[df$target == "Features"])))
    sLabs <- labFn(as.character(unique(df$rule[df$target == "Samples"])))
    pt <- 72.27 / 25.4
    figPt <- fo$spec$width * pt
    fW <- .widestLinePt(fLabs, fo$spec$axisSize)
    sW <- .widestLinePt(sLabs, fo$spec$axisSize)
    stripMin <- max(
        .textWidthPt(c("Features", "Samples"), fo$spec$baseSize, TRUE)
    )
    if (max(fW, sW) + stripMin + 14 > 0.50 * figPt) 1L else 2L
}

#' Counts of flagged features and samples per QC rule
#'
#' Draws, from the stored `qcMetrics()` result, how many features and how
#' many samples each QC rule flagged, one panel for features and one for
#' samples, with the rule that flags any of them last. A panel in which no
#' rule flagged anything says so. Nothing is recomputed.
#'
#' The axes are turned so `x` is the vertical axis of rules (`xlim` and
#' `xlab` act on the rules). `ylim` and `ylab` act on the horizontal axis of
#' counts.
#'
#' Defaults of this plot: a free panel shape and no legend. The panel titles
#' name the two colors (features the first palette color, samples the
#' second), and `colors` names `"Features"` and `"Samples"`. `"mastro"`
#' draws the bars as lollipops and `"ring"` with a rounded end that holds
#' the count; in both they start at the axis (see `figureOptions`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     feature and sample summaries (`featureSummary`, `sampleSummary`), one
#'     row per rule. It adds `target` (`"Features"` or `"Samples"`) and
#'     `rule` as a factor in plotting order.
#'
#' @section What it needs:
#' - A `MastroExperiment` on which `qcMetrics()` has been run.
#'
#' @family qc
#' @seealso `qcMetrics()`, `flagged()`, `filterFeatures()`,
#'     `filterSamples()`, `figureOptions`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' plotFlags(ex)
plotFlags <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    qcInfo <- .requireStoredQC(x)
    df <- .flagsData(qcInfo)
    cols <- .groupColors(
        c("Features", "Samples"), fo$spec$palette, fo$opts$colors
    )
    facetNcol <- .flagsFacetNcol(df, fo)
    p <- ggplot2::ggplot(
        df,
        ggplot2::aes(x = .data$rule, y = .data$nFlagged, fill = .data$target)
    ) +
        .seriesBars(fo, width = 0.65, label = .flagsBarLabel) +
        ggplot2::geom_text(
            ggplot2::aes(
                x = .data$rule, y = .data$nFlagged, label = .data$label
            ),
            data = function(d) {
                .flagsEmptyNote(d, fo$spec$width <= 115 && facetNcol == 2L)
            },
            inherit.aes = FALSE, size = fo$sizes$text,
            colour = .reservedColors[["inkLight"]]
        ) +
        ggplot2::coord_flip() +
        ggplot2::scale_x_discrete(labels = .labelFn(fo$opts$relabel)) +
        ggplot2::scale_y_continuous(
            limits = function(lim) c(0, max(1, lim[2])),
            breaks = function(lim) unique(round(pretty(c(0, max(1, lim[2]))))),
            expand = .barBaseExpand(fo)
        ) +
        .scaleGroupColors(cols, aesthetics = "fill", name = "Dimension") +
        ggplot2::facet_wrap(~target, scales = "free", ncol = facetNcol) +
        ggplot2::labs(
            title = "QC rule flags summary",
            subtitle = .flagsSubtitle(qcInfo, x),
            x = "Rule", y = "Flagged count"
        )
    .finishFigure(p, fo, "qc", defaults = list(legend = "none"))
}

## The data of the readiness plot: listMethods(x = x), with the step as a
## factor in pipeline order (reversed for the flipped axis) and the status.
.readinessData <- function(x) {
    mDf <- listMethods(x = x)
    stageOrd <- c(
        "drift", "batch", "normalization",
        "transformation", "imputation", "scaling"
    )
    mDf$step <- factor(mDf$step, levels = rev(stageOrd))
    mDf$status <- ifelse(mDf$available, "Available", "Unavailable")
    mDf
}

## Pick crisp white or dark ink text on top of a filled bar color.
.barTextColors <- function(cols) {
    rgbMat <- grDevices::col2rgb(cols) / 255
    lum <- 0.2126 * rgbMat[1L, ] + 0.7152 * rgbMat[2L, ] +
        0.0722 * rgbMat[3L, ]
    stats::setNames(
        ifelse(lum < 0.45, "#ffffff", .reservedColors[["ink"]]),
        names(cols)
    )
}

## Count rows per step and status for non-color bar labels in plotReadiness().
.readinessCounts <- function(d) {
    tab <- as.data.frame(
        table(step = d$step, status = d$status),
        stringsAsFactors = FALSE
    )
    tab <- tab[tab$Freq > 0L, , drop = FALSE]
    tab$step <- factor(tab$step, levels = levels(d$step))
    tab
}

#' How many registered methods can run on x, per processing step
#'
#' Draws, for each processing step, how many registered methods can run on
#' `x` and how many cannot, as `listMethods(x = x)` reports them. Nothing
#' is run.
#'
#' Availability is judged on the newest layer of `x`, as `listMethods()`
#' judges it: the step-order and scale rules, the data requirements and the
#' metadata. On an object whose newest layer is scaled every method is
#' unavailable, since no step may follow scaling.
#'
#' The axes are turned so `x` is the vertical axis of processing steps
#' (`xlim` and `xlab` act on the steps). `ylim` and `ylab` act on the
#' horizontal axis of method counts.
#'
#' Defaults of this plot: a free panel shape; legend below the panel.
#' Available methods take the first palette color, unavailable ones the
#' reserved light gray; `colors` names `"Available"` and `"Unavailable"`.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns
#'     `listMethods(x = x)`, one row per registered method. `step` is a
#'     factor in plotting order and `status` is `"Available"` or
#'     `"Unavailable"`.
#'
#' @section What it needs:
#' - A `MastroExperiment`; no stored result.
#'
#' @family qc
#' @seealso `listMethods()`, `checkData()`, `figureOptions`,
#'     and `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' plotReadiness(exampleData())
plotReadiness <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    mDf <- .readinessData(x)
    cols <- .classColors(
        c(
            Available = .groupColors("Available", fo$spec$palette)[[1L]],
            Unavailable = .reservedColors[["notSignificant"]]
        ),
        fo$opts$colors, "readiness classes", .groupLevels(mDf$status)
    )
    txtCols <- .barTextColors(cols)
    p <- ggplot2::ggplot(
        mDf, ggplot2::aes(x = .data$step, fill = .data$status)
    ) +
        ggplot2::geom_bar(width = 0.62) +
        ggplot2::geom_text(
            data = .readinessCounts,
            ggplot2::aes(
                x = .data$step, y = .data$Freq, group = .data$status,
                label = .data$Freq, colour = .data$status
            ),
            position = ggplot2::position_stack(vjust = 0.5),
            size = fo$sizes$text, show.legend = FALSE, inherit.aes = FALSE
        ) +
        ggplot2::coord_flip() +
        ggplot2::scale_x_discrete(labels = .labelFn(fo$opts$relabel)) +
        .scaleGroupColors(cols, aesthetics = "fill", name = "Readiness") +
        ggplot2::scale_colour_manual(values = txtCols, guide = "none") +
        ggplot2::labs(
            title = "Study-design method readiness across 6 stages",
            subtitle = sprintf(
                "%d / %d registered methods available with current data",
                sum(mDf$available), nrow(mDf)
            ),
            x = "Preprocessing stage",
            y = "Registered methods (count)"
        )
    .finishFigure(p, fo, "qc")
}

## The two measures of a layer, from its values on the linear scale
## (`linMat`, back-transformed for a log layer): the QC RSD on them, the
## study RLA on their log2 (values <= 0 have no logarithm and are left out).
.layerPairMetrics <- function(linMat, qcMask, stMask) {
    logMat <- linMat
    logMat[!is.finite(logMat) | logMat <= 0] <- NA_real_
    logMat <- log2(logMat)
    medRsd <- if (sum(qcMask) >= 3L) {
        qSub <- linMat[, qcMask, drop = FALSE]
        sds <- MatrixGenerics::rowSds(qSub, na.rm = TRUE)
        mns <- MatrixGenerics::rowMeans2(qSub, na.rm = TRUE)
        stats::median(sds / mns * 100, na.rm = TRUE)
    } else {
        NA_real_
    }
    rlaSd <- if (sum(stMask) >= 2L) {
        stSub <- logMat[, stMask, drop = FALSE]
        rla <- stSub - MatrixGenerics::rowMedians(stSub, na.rm = TRUE)
        stats::IQR(
            MatrixGenerics::colMedians(rla, na.rm = TRUE), na.rm = TRUE
        ) * 100
    } else {
        NA_real_
    }
    c(qcMedianRSD = medRsd, studyRLAIQRx100 = rlaSd)
}

## How a layer is brought back to the measurements for the lineage panel:
## `toLinear`, and `why` it cannot be ("" when it can). A linear layer is
## taken as it is. A log layer is a plain logarithm only when the
## transformation that set its scale is "log" (glog, CLR, ALR and VSN
## record base 2, but 2^value is not the measured value), or when none did
## and its base was declared. It is then inverted exactly, as the
## assessments invert it (`.layerScaleSpec()`, R/criteria.R):
## x = base^y - offset, with the base and offset transformValues() learned
## in each ion mode, which the layers made from it inherit; x = base^y for
## a declared base. Without a recorded base or offset there is no exact
## inverse: the layer is left out, never assumed to be on log2.
.lineageInverse <- function(x, tbl, layerName) {
    if (identical(tbl$scale[tbl$name == layerName], "linear")) {
        return(list(toLinear = identity, why = ""))
    }
    method <- .scaleSettingMethod(tbl, layerName)
    if (!is.na(method) && !identical(method, "log")) {
        return(list(why = sprintf("%s (%s)", layerName, method)))
    }
    toLinear <- .layerScaleSpec(x, layerName)$toLinear
    list(toLinear = toLinear, why = if (is.null(toLinear)) layerName else "")
}

.computeLayerLineageMetrics <- function(x) {
    lTbl <- layers(x)
    keep <- !lTbl$dropped & lTbl$scale %in% c("linear", "log") &
        !grepl("scaled", lTbl$steps)
    keepLay <- lTbl[keep, , drop = FALSE]
    inv <- lapply(keepLay$name, function(nm) .lineageInverse(x, lTbl, nm))
    why <- vapply(inv, `[[`, character(1), "why")
    skipped <- why[nzchar(why)]
    actF <- .activeFeatures(x)
    actS <- .activeSamples(x)
    cd <- SummarizedExperiment::colData(x)
    hasRole <- "sampleType" %in% colnames(cd)
    qcMask <- actS & hasRole & cd$sampleType == "pooledQC"
    stMask <- actS & (!hasRole | cd$sampleType == "study")
    use <- which(!nzchar(why))
    rows <- lapply(use, function(i) {
        nm <- keepLay$name[i]
        mat <- SummarizedExperiment::assay(x, nm)[actF, , drop = FALSE]
        vals <- .layerPairMetrics(inv[[i]]$toLinear(mat), qcMask, stMask)
        data.frame(
            seqOrder = i, layer = nm,
            qcMedianRSD = unname(vals["qcMedianRSD"]),
            studyRLAIQRx100 = unname(vals["studyRLAIQRx100"]),
            stringsAsFactors = FALSE
        )
    })
    list(metrics = do.call(rbind, rows), skipped = skipped)
}

## The two metrics of the lineage plot, in the order they are drawn and
## colored (each keeps its color when the other is not drawn).
.lineageMetrics <- c(
    "Pooled-QC median RSD (%)", "Study RLA median dispersion (x100 log2)"
)

.lineageLongTable <- function(mDf) {
    mDf$layer <- factor(mDf$layer, levels = mDf$layer)
    longRows <- list()
    if (any(is.finite(mDf$qcMedianRSD))) {
        longRows[[1L]] <- data.frame(
            layer = mDf$layer, seqOrder = mDf$seqOrder,
            metric = .lineageMetrics[1L],
            value = mDf$qcMedianRSD, stringsAsFactors = FALSE
        )
    }
    if (any(is.finite(mDf$studyRLAIQRx100))) {
        longRows[[length(longRows) + 1L]] <- data.frame(
            layer = mDf$layer, seqOrder = mDf$seqOrder,
            metric = .lineageMetrics[2L],
            value = mDf$studyRLAIQRx100, stringsAsFactors = FALSE
        )
    }
    do.call(rbind, longRows)
}

## The data of the lineage plot: QC RSD and study RLA dispersion of each
## layer that can be shown, and the caption naming the layers left out.
.lineageData <- function(x) {
    lineage <- .computeLayerLineageMetrics(x)
    if (is.null(lineage$metrics) || nrow(lineage$metrics) == 0L) {
        .mastroAbort(
            c(
                "No layer can be shown in the lineage panel.",
                "i" = "It needs linear layers, or plain log layers whose base
                    is recorded (made by
                    {.code transformValues(x, \"log\")}
                    or declared with
                    {.code declareLayer(x, layer, scale = \"log\",
                    logBase = 2)})."
            ),
            class = "mastro_error_requirement"
        )
    }
    noteTxt <- if (length(lineage$skipped) > 0L) {
        sprintf(
            paste(
                "Not shown (not a plain logarithm, named in brackets, or",
                "base or offset of the logarithm not recorded): %s."
            ),
            paste(lineage$skipped, collapse = ", ")
        )
    } else {
        NULL
    }
    list(df = .lineageLongTable(lineage$metrics), caption = noteTxt)
}

#' Precision of each layer of the lineage
#'
#' Draws, for each layer of `x` that holds values, the median RSD of
#' features across pooled QCs and the spread of study samples' median
#' relative log abundance. One panel is drawn per measure so each step's
#' effect on precision can be read along the lineage. A log layer is
#' back-transformed exactly to the measurements before it is measured: a layer
#' made by `transformValues(method = "log")`, or made from one, uses
#' `base^value - offset` with the base and offset that transformation learned
#' in each ion mode. A log layer declared with its base uses `base^value`. A
#' logarithm changes no measurement, so such a layer shows the precision of the
#' layer it was made from. A log layer whose base or offset is not recorded, or
#' whose values are not a plain logarithm (glog, CLR, ALR, VSN), is left out
#' and named in the caption. Scaled layers are left out.
#'
#' Unlike the other QC plots, this one computes its two measures from the
#' layers when it is drawn (no verb stores them).
#'
#' Defaults of this plot: a free panel shape, opaque points, and no legend.
#' The panel titles name the measures (QC RSD in the first palette color,
#' study RLA in the second), and `colors` names them as the panel titles
#' do.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param scales Character string choosing whether metric panels use
#'     independent y-axes (`"free_y"`, default, because the two metrics have
#'     different units) or a shared y-axis (`"fixed"`). Both start at zero;
#'     independent axes are noted in the subtitle.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     layer shown and measure, with `layer` as a factor in lineage order.
#'     The remaining columns are `seqOrder`, `metric`, and `value`. A
#'     measure that cannot be computed on any layer (no pooled QCs, fewer
#'     than two study samples) is not drawn.
#'
#' @section What it needs:
#' - A `MastroExperiment` with linear layers, or plain log layers whose base
#'   (and offset, if any) is recorded; pooled QCs for the QC RSD.
#'
#' @references
#' De Livera AM et al. (2012) Normalizing and integrating metabolomics data.
#' *Anal Chem* 84(24):10768-10776. \doi{10.1021/ac302748b}
#'
#' @family qc
#' @seealso `layers()`, `plotRSD()`, `plotRLA()`,
#'     `figureOptions`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- transformValues(exampleData(), method = "log", verbose = FALSE)
#' plotLineage(ex)
plotLineage <- function(
    x,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    scales = c("free_y", "fixed")
) {
    scales <- match.arg(scales)
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    ld <- .lineageData(x)
    cols <- .groupColors(.lineageMetrics, fo$spec$palette, fo$opts$colors)
    nMetrics <- length(unique(ld$df$metric))
    subTxt <- if (nMetrics >= 2L && identical(scales, "free_y")) {
        "Lower is tighter; panels use independent y-axes from 0"
    } else {
        "Lower is tighter; y-axis starts at 0"
    }
    p <- ggplot2::ggplot(
        ld$df,
        ggplot2::aes(
            x = .data$layer, y = .data$value, group = 1L,
            colour = .data$metric
        )
    ) +
        ggplot2::geom_line(linewidth = fo$sizes$line) +
        .geomPoints(fo, ggplot2::aes(fill = .data$metric)) +
        ggplot2::scale_y_continuous(
            limits = c(0, NA),
            expand = ggplot2::expansion(mult = c(0, 0.08))
        ) +
        ggplot2::facet_wrap(
            ~metric, scales = scales,
            labeller = ggplot2::label_wrap_gen(width = 24L)
        ) +
        .scaleGroupColors(
            cols, aesthetics = c("colour", "fill"), name = NULL
        ) +
        ggplot2::labs(
            title = "Quality progression across assay layer lineage",
            subtitle = subTxt,
            x = "Assay layer sequence", y = NULL, caption = ld$caption
        ) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(
                angle = 45, hjust = 1, vjust = 1
            )
        )
    .finishFigure(p, fo, "qc", defaults = list(legend = "none"))
}
