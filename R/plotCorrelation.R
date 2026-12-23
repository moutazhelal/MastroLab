#' @include figureHelpers.R
#' @include plotHeatmap.R
NULL

## Sample-by-sample or feature-by-feature correlation heatmap built purely on
## ggplot2 and stats::hclust() so all shared ?figureOptions arguments apply.

.corSelectMatrix <- function(x, layInfo, by, features, topN, samples) {
    actF <- .activeFeatures(x)
    actS <- .activeSamples(x)
    cd <- as.data.frame(SummarizedExperiment::colData(x))
    roles <- .sampleRoles(x)
    if (is.null(samples)) {
        roleKeep <- if (identical(by, "features")) {
            roles == "study"
        } else {
            !roles %in% c("processBlank", "solventBlank")
        }
        sIdx <- which(actS & roleKeep)
        if (length(sIdx) < 2L) {
            sIdx <- which(actS)
        }
    } else {
        sIdx <- which(actS & .samplesShown(roles, samples))
    }
    fullMat <- as.matrix(
        SummarizedExperiment::assay(x, layInfo$layer)
    )[, sIdx, drop = FALSE]
    fIdx <- which(actF)
    if (identical(by, "features")) {
        sel <- .corPickFeatures(x, fullMat, fIdx, features, topN)
        mat <- fullMat[sel, , drop = FALSE]
        return(list(
            mat = t(mat), vars = rownames(mat), cd = NULL,
            nOther = ncol(mat)
        ))
    }
    if (!is.null(features)) {
        fIds <- .resolveFeatureSelection(x, features)
        fullMat <- fullMat[fIds, , drop = FALSE]
    } else {
        fullMat <- fullMat[fIdx, , drop = FALSE]
    }
    list(
        mat = fullMat, vars = colnames(fullMat),
        cd = cd[sIdx, , drop = FALSE], nOther = nrow(fullMat)
    )
}

.corPickFeatures <- function(x, fullMat, fIdx, features, topN) {
    if (!is.null(features)) {
        return(.resolveFeatureSelection(x, features))
    }
    nPick <- .checkTopN(topN)
    sub <- fullMat[fIdx, , drop = FALSE]
    vars <- apply(sub, 1L, stats::var, na.rm = TRUE)
    vars[!is.finite(vars)] <- -1
    ord <- order(-vars)
    rownames(sub)[ord[seq_len(min(nPick, length(ord)))]]
}

.corComputeAndOrder <- function(mat, method, cluster) {
    if (ncol(mat) < 2L || nrow(mat) < 2L) {
        .mastroAbort(
            paste(
                "Correlation heatmap needs at least 2 variables and",
                "2 observations."
            ),
            class = "mastro_error_requirement"
        )
    }
    ## A constant variable has no correlation: NA, drawn in gray.
    corMat <- suppressWarnings(stats::cor(
        mat, use = "pairwise.complete.obs", method = method
    ))
    corMat <- pmin(pmax(corMat, -1), 1)
    nVar <- ncol(corMat)
    ord <- seq_len(nVar)
    if (isTRUE(cluster) && nVar >= 3L) {
        dMat <- 1 - corMat
        dMat[!is.finite(dMat)] <- 1
        diag(dMat) <- 0
        hc <- stats::hclust(stats::as.dist(dMat), method = "ward.D2")
        ord <- hc$order
    }
    corOrd <- corMat[ord, ord, drop = FALSE]
    nms <- colnames(corOrd)
    grid <- expand.grid(
        var1 = nms, var2 = nms,
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    grid$correlation <- as.vector(corOrd)
    grid$var1 <- factor(grid$var1, levels = nms)
    grid$var2 <- factor(grid$var2, levels = rev(nms))
    list(grid = grid, ord = ord, nVar = nVar)
}

.corTitles <- function(by, method, nVar, nOther, cluster, layInfo) {
    methCap <- if (identical(method, "pearson")) "Pearson" else "Spearman"
    byTitle <- if (identical(by, "samples")) {
        "Sample-by-sample"
    } else {
        "Feature-by-feature"
    }
    varWord <- if (identical(by, "samples")) "samples" else "features"
    othWord <- if (identical(by, "samples")) "features" else "samples"
    clustTxt <- if (isTRUE(cluster)) "Ward clustering" else "unclustered"
    list(
        title = sprintf("%s %s correlation", byTitle, methCap),
        subtitle = sprintf(
            "%d %s across %d %s (%s layer) | %s",
            nVar, varWord, nOther, othWord, layInfo$scale, clustTxt
        ),
        scaleName = if (identical(method, "pearson")) {
            "Pearson r"
        } else {
            "Spearman rho"
        }
    )
}

.checkCorLimits <- function(limits) {
    if (is.null(limits)) {
        return(NULL)
    }
    numOk <- is.numeric(limits) && length(limits) == 2L &&
        all(is.finite(limits))
    rngOk <- numOk && limits[1L] < limits[2L] &&
        limits[1L] >= -1 && limits[2L] <= 1
    if (!rngOk) {
        .optionError(
            "limits",
            paste(
                "NULL or a numeric vector c(min, max) within [-1, 1]",
                "with min < max"
            ),
            limits
        )
    }
    as.numeric(limits)
}

.squishRange <- function(x, range = c(0, 1)) {
    pmin(pmax(x, range[1L]), range[2L])
}

.corPrecisionDigits <- function(brks) {
    fin <- brks[is.finite(brks)]
    if (length(fin) <= 1L) {
        return(2L)
    }
    for (d in 2L:6L) {
        labs <- sprintf(paste0("%.", d, "f"), fin)
        if (!anyDuplicated(labs)) {
            return(d)
        }
    }
    6L
}

.corDistinctLabeller <- function(brks) {
    d <- .corPrecisionDigits(brks)
    fmt <- paste0("%.", d, "f")
    fin <- brks[is.finite(brks)]
    if (length(fin) > 1L && anyDuplicated(sprintf(fmt, fin))) {
        return(function(x) formatC(x, digits = 6L, format = "g"))
    }
    function(x) sprintf(fmt, x)
}

.corIsConstant <- function(vals, limits) {
    if (!is.null(limits)) {
        return(FALSE)
    }
    fin <- vals[is.finite(vals)]
    length(fin) > 0L && diff(range(fin)) < 1e-6
}

.corConstantFillScale <- function(v0, scaleName) {
    singleCol <- if (v0 > 0) {
        "#7f0000"
    } else if (v0 < 0) {
        "#08306b"
    } else {
        "#f7f7f7"
    }
    ggplot2::scale_fill_gradientn(
        colors = c(singleCol, singleCol),
        limits = c(v0, v0),
        breaks = v0,
        labels = function(x) sprintf("%.2f", x),
        oob = .squishRange,
        na.value = "#d9d9d9",
        name = scaleName,
        guide = "none"
    )
}

.corDivergingFillScale <- function(lim, limits, narrow, barW, scaleName, fo) {
    if (is.null(limits)) {
        m <- min(1, max(abs(lim)))
        lim <- c(-m, m)
    }
    brks <- if (isTRUE(all.equal(lim, c(-1, 1)))) {
        if (narrow) c(-1, 0, 1) else c(-1, -0.5, 0, 0.5, 1)
    } else if (narrow) {
        c(lim[1L], 0, lim[2L])
    } else {
        c(lim[1L], lim[1L] / 2, 0, lim[2L] / 2, lim[2L])
    }
    ggplot2::scale_fill_gradient2(
        low = "#3b6fb6", mid = "#f7f7f7", high = "#b2182b",
        midpoint = 0, limits = lim,
        breaks = brks, labels = .corDistinctLabeller(brks),
        oob = .squishRange,
        na.value = "#d9d9d9", name = scaleName,
        guide = .colorBar(barW, fo = fo, order = 1L)
    )
}

## Adaptive correlation color scale: diverging symmetric about 0 when the
## range crosses zero, single-hue sequential over the observed range when all
## correlations lie on one side of zero, constant single-value fill when all
## finite correlations are identical, or explicit fixed `limits`.
.corFillScale <- function(vals, limits, scaleName, fo) {
    fin <- vals[is.finite(vals)]
    obs <- if (length(fin) > 0L) range(fin) else c(-1, 1)
    barW <- min(32, max(18, 0.32 * fo$spec$width))
    narrow <- fo$spec$width <= 105
    if (.corIsConstant(vals, limits)) {
        return(.corConstantFillScale(obs[1L], scaleName))
    }
    lim <- if (is.null(limits)) obs else limits
    if (lim[1L] < 0 && lim[2L] > 0) {
        return(.corDivergingFillScale(
            lim, limits, narrow, barW, scaleName, fo
        ))
    }
    nBrk <- if (narrow) 3L else 4L
    brks <- seq(lim[1L], lim[2L], length.out = nBrk)
    dPrec <- .corPrecisionDigits(brks)
    if (dPrec >= 4L) {
        brks <- c(lim[1L], lim[2L])
        barW <- max(barW, min(46, 0.36 * fo$spec$width))
    } else if (dPrec == 3L && length(brks) > 3L) {
        brks <- seq(lim[1L], lim[2L], length.out = 3L)
        barW <- max(barW, min(40, 0.34 * fo$spec$width))
    }
    seqCols <- if (lim[1L] >= 0) {
        c("#fff5f0", "#fcae91", "#fb6a4a", "#cb181d", "#7f0000")
    } else {
        c("#08306b", "#2171b5", "#6baed6", "#bdd7e7", "#f7fbff")
    }
    ggplot2::scale_fill_gradientn(
        colors = seqCols, limits = lim,
        breaks = brks, labels = .corDistinctLabeller(brks),
        oob = .squishRange,
        na.value = "#d9d9d9", name = scaleName,
        guide = .colorBar(barW, fo = fo, order = 1L)
    )
}

## Decide which variable names to draw on the correlation axes without silent
## dropping or overprinting.
.corAxisLabelPlan <- function(varLvls, showNames, nameCap, fo) {
    nVar <- length(varLvls)
    if (isFALSE(showNames)) {
        return(list(
            xBreaks = NULL, xLabels = NULL, yBreaks = NULL, yLabels = NULL,
            shown = FALSE, note = NULL
        ))
    }
    if (is.null(showNames) && nVar > nameCap) {
        return(list(
            xBreaks = NULL, xLabels = NULL, yBreaks = NULL, yLabels = NULL,
            shown = FALSE,
            note = sprintf(
                "Variable names hidden (> %d variables at this width).", nameCap
            )
        ))
    }
    lblPt <- max(fo$spec$minSize, round(fo$spec$axisSize * 0.72, 2))
    estSidePt <- max(
        (min(fo$spec$width, fo$spec$height) - 36) * (72.27 / 25.4), 55
    )
    maxFit <- max(10L, as.integer(floor(estSidePt / (lblPt * 1.25))))
    if (is.null(showNames) && nVar > maxFit) {
        step <- as.integer(ceiling(nVar / maxFit))
        idx <- seq.int(1L, nVar, by = step)
        return(list(
            xBreaks = idx, xLabels = varLvls[idx],
            yBreaks = idx, yLabels = rev(varLvls)[idx],
            shown = TRUE,
            note = sprintf(
                "Showing %d of %d variable names (spaced to avoid overlap).",
                length(idx), nVar
            )
        ))
    }
    list(
        xBreaks = seq_len(nVar), xLabels = varLvls,
        yBreaks = seq_len(nVar), yLabels = rev(varLvls),
        shown = TRUE, note = NULL
    )
}

.corBuildPlot <- function(
    corRes, tracks, heads, lblPlan, limits, fo
) {
    nVar <- corRes$nVar
    trOut <- .heatmapTrackLayers(tracks, corRes$ord, nVar, nVar, fo)
    xMin <- .heatmapTrackLeftMin(
        tracks, 0.5, nVar, fo,
        rightLabels = if (lblPlan$shown) lblPlan$yLabels else character()
    )
    constNote <- if (.corIsConstant(corRes$grid$correlation, limits)) {
        fin <- corRes$grid$correlation[is.finite(corRes$grid$correlation)]
        v0 <- stats::median(fin)
        rng <- diff(range(fin))
        if (rng <= 1e-12) {
            sprintf("All finite pairwise correlations equal %.2f.", v0)
        } else {
            sprintf(
                paste(
                    "All finite pairwise correlations are effectively constant",
                    "at %.2f (range %.1e)."
                ),
                v0, rng
            )
        }
    }
    capParts <- c(constNote, lblPlan$note)
    capTxt <- if (length(capParts) > 0L) {
        paste(capParts, collapse = " ")
    } else {
        NULL
    }
    p <- ggplot2::ggplot(
        corRes$grid,
        ggplot2::aes(
            x = as.integer(.data$var1),
            y = as.integer(.data$var2),
            fill = .data$correlation
        )
    ) +
        ggplot2::geom_tile(width = 1, height = 1, colour = NA) +
        trOut$layers +
        .corFillScale(corRes$grid$correlation, limits, heads$scaleName, fo) +
        .heatmapTrackKeyLayers(trOut$tracks, fo) +
        ggplot2::scale_x_continuous(
            breaks = lblPlan$xBreaks,
            labels = lblPlan$xLabels,
            guide = ggplot2::guide_axis(check.overlap = FALSE),
            expand = ggplot2::expansion(mult = c(0.01, 0.01))
        ) +
        ggplot2::scale_y_continuous(
            position = "right",
            breaks = lblPlan$yBreaks,
            labels = lblPlan$yLabels,
            guide = ggplot2::guide_axis(check.overlap = FALSE),
            expand = ggplot2::expansion(mult = c(0.01, 0.01))
        ) +
        ggplot2::coord_cartesian(
            xlim = c(xMin, nVar + 0.5),
            ylim = c(0.5, trOut$topY),
            clip = "off"
        ) +
        .heatMapFrame() +
        ggplot2::labs(
            title = heads$title, subtitle = heads$subtitle,
            caption = capTxt, x = NULL, y = NULL
        )
    legBox <- if (
        identical(fo$spec$style, "prism") ||
            fo$spec$width <= 115 ||
            length(trOut$tracks) >= 2L
    ) {
        "vertical"
    } else {
        "horizontal"
    }
    p <- p + ggplot2::theme(
        legend.box = legBox,
        plot.caption.position = "plot",
        plot.caption = ggplot2::element_text(hjust = 0)
    )
    if (lblPlan$shown) {
        lblPt <- max(fo$spec$minSize, round(fo$spec$axisSize * 0.72, 2))
        p <- p + ggplot2::theme(
            axis.text.x = ggplot2::element_text(
                angle = 90, hjust = 1, vjust = 0.5, size = lblPt
            ),
            axis.text.y.right = ggplot2::element_text(size = lblPt)
        )
    }
    p
}

#' Sample-by-sample or feature-by-feature correlation heatmap
#'
#' Draws a symmetric pairwise correlation heatmap from a stored assay layer of
#' `x`, using Pearson or Spearman correlation. By default (`limits = NULL`),
#' the color scale covers the observed correlation range and the legend shows
#' its limits: when the range crosses zero, a diverging blue-white-red scale
#' symmetric about zero is used; when all correlations lie on one side of zero,
#' a single-hue sequential scale over the observed range is used. Set
#' `limits = c(-1, 1)` to fix the full diverging scale across figures compared
#' side by side. Variables are ordered by Ward hierarchical clustering on
#' `1 - r` when `cluster = TRUE`.
#'
#' For `by = "samples"` (default), sample annotation bars (`group`, `batch`,
#' `sampleType`) are drawn along the top when present in `colData(x)` with a
#' legend covering every drawn track. For `by = "features"`, the top `topN`
#' most variable active features are correlated unless `features` is given
#' explicitly. Variable names are shown while they fit cleanly; when spaced or
#' hidden at narrow widths, the caption notes how many labels are shown.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param by Character string choosing whether to correlate `"samples"`
#'     (default) or `"features"`.
#' @param method Correlation coefficient: `"pearson"` (default) or
#'     `"spearman"`.
#' @param from Optional assay layer name in `layers(x)` (`NULL` uses the newest
#'     layer, stepping back past `"scaled"` layers).
#' @param features Optional character vector of feature IDs or integer row
#'     indices (`NULL` uses all active features for `by = "samples"`, or the
#'     top `topN` most variable active features for `by = "features"`).
#' @param topN Positive integer number of most variable features selected when
#'     `by = "features"` and `features = NULL` (`40L` by default).
#' @param annotate Character vector of `colData(x)` columns drawn as top sample
#'     annotation bars when `by = "samples"` (`c("group", "batch",
#'     "sampleType")` by default).
#' @param limits Optional length-2 numeric vector `c(min, max)` within `[-1, 1]`
#'     fixing the color scale limits (`NULL`, default, adapts to the observed
#'     correlation range; pass `c(-1, 1)` for a fixed diverging scale).
#' @param cluster Logical scalar (`TRUE` by default): order rows and columns
#'     symmetrically by Ward hierarchical clustering on `1 - r`.
#' @param showNames Logical scalar or `NULL` (default): show variable labels on
#'     the axes. `NULL` shows labels up to 20 variables at widths up to 115 mm
#'     and up to 60 variables at wider widths (spacing labels with a caption
#'     note when needed to avoid overlap).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns a tidy `data.frame`
#'     with one row per variable pair and columns `var1`, `var2`, and
#'     `correlation`.
#'
#' @section What it needs:
#' - A `MastroExperiment` with at least one assay layer, two active variables,
#'   and two observations. Uses base `stats::cor()`, `stats::hclust()`, and
#'   `ggplot2` only.
#'
#' @family statistics
#' @seealso `plotHeatmap()`, `plotScores()`, `figureOptions`, and the
#'     website article `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' plotCorrelation(ex, by = "samples", method = "pearson")
plotCorrelation <- function(
    x, by = c("samples", "features"), method = c("pearson", "spearman"),
    from = NULL, features = NULL, topN = 40L,
    annotate = c("group", "batch", "sampleType"), limits = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    samples = NULL,
    cluster = TRUE, showNames = NULL
) {
    fo <- .figureOptions(environment())
    byMode <- .matchFigureChoice(
        if (identical(by, c("samples", "features"))) "samples" else by,
        c("samples", "features"), "by"
    )
    meth <- .matchFigureChoice(
        if (identical(method, c("pearson", "spearman"))) "pearson" else method,
        c("pearson", "spearman"), "method"
    )
    limVal <- .checkCorLimits(limits)
    .checkFlag(cluster, "cluster")
    if (!is.null(showNames)) {
        .checkFlag(showNames, "showNames")
    }
    x <- .asMastro(x, requireRecord = FALSE)
    layInfo <- .resolveLayer(x, from = from, stepBackScaled = TRUE)
    sel <- .corSelectMatrix(x, layInfo, byMode, features, topN, samples)
    corRes <- .corComputeAndOrder(sel$mat, meth, cluster)
    nameCap <- if (fo$spec$width <= 115) 20L else 60L
    lblPlan <- .corAxisLabelPlan(
        levels(corRes$grid$var1), showNames, nameCap, fo
    )
    tracks <- if (identical(byMode, "samples") && !is.null(sel$cd)) {
        .heatmapAnnotCols(sel$cd, annotate, fo)
    } else {
        list()
    }
    heads <- .corTitles(
        byMode, meth, corRes$nVar, sel$nOther, cluster, layInfo
    )
    p <- .corBuildPlot(corRes, tracks, heads, lblPlan, limVal, fo)
    .finishFigure(p, fo, "contrast", defaults = list(
        aspect = 1, legend = "bottom"
    ))
}
