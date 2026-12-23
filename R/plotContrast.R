#' @include testANOVA.R
#' @include figureHelpers.R
NULL

## Stored-result univariate contrast and omnibus figures: volcano,
## confidence-interval forest, and p-value calibration plots drawn strictly
## from stored results. One function per plot: plotVolcano(), plotEffects(),
## plotPValues().

## ---- Checks of the plots' own arguments --------------------------------

## Shared by the contrast, robustness and model plots, as the universal
## options are checked (`.optionError()`): a value a plot cannot use stops
## with mastro_error_input, saying what is accepted and what was given.

## `alpha`: NULL (the cutoff stored with the result) or one number strictly
## between 0 and 1, as testContrast() takes it.
.checkPlotAlpha <- function(alpha) {
    inside <- function(a) .isSingleNumber(a) && a > 0 && a < 1
    if (!(is.null(alpha) || inside(alpha))) {
        .optionError(
            "alpha", "NULL or one number strictly between 0 and 1", alpha
        )
    }
    alpha
}

## `topN`: one whole number of at least 1.
.checkTopN <- function(topN) {
    if (!(.isSingleNumber(topN) && topN >= 1 && topN == round(topN))) {
        .optionError("topN", "one whole number of at least 1", topN)
    }
    as.integer(topN)
}

## `effectThreshold`: NULL (the default of the effect's scale) or one
## number of at least 0.
.checkEffectThreshold <- function(effectThreshold) {
    ok <- is.null(effectThreshold) ||
        (.isSingleNumber(effectThreshold) && effectThreshold >= 0)
    if (!ok) {
        .optionError(
            "effectThreshold", "NULL or one number of at least 0",
            effectThreshold
        )
    }
    effectThreshold
}

.resolveStoredContrastTbl <- function(x, name) {
    rd <- SummarizedExperiment::rowData(x)
    hasMr <- "mastroResults" %in% colnames(rd) &&
        methods::is(rd$mastroResults, "DataFrame") &&
        ncol(rd$mastroResults) > 0L
    if (!hasMr) {
        .mastroAbort(c(
            "No per-feature statistical results found in `x`.",
            "i" = "Run `x <- testContrast(x, contrast = c(...))` first."
        ))
    }
    mr <- rd$mastroResults
    if (is.null(name)) {
        contrastCols <- Filter(function(nm) {
            identical(S4Vectors::metadata(mr[[nm]])$verb, "testContrast")
        }, colnames(mr))
        if (length(contrastCols) == 0L) {
            .mastroAbort(c(
                "No `testContrast()` result found in `mastroResults`.",
                "i" = "Pass `name` explicitly or run `testContrast(x, ...)`."
            ))
        }
        name <- contrastCols[1L]
    }
    if (!name %in% colnames(mr)) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Result \"%s\" not found in `rowData(x)$mastroResults`.",
                name
            )),
            "i" = .cliLiteral(sprintf(
                "Stored feature results: %s.",
                .formatExamples(colnames(mr))
            ))
        ))
    }
    meta <- S4Vectors::metadata(mr[[name]])
    .refuseDetectionResult(name, meta)
    list(name = name, tbl = mr[[name]], meta = meta)
}

## A detection result (testDetection()) holds counts of detected samples,
## not effects or a calibrated p-value histogram: the contrast plots refuse
## it and name the plot that draws it.
.refuseDetectionResult <- function(name, meta) {
    if (!identical(meta$verb, "testDetection")) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "Result \"%s\" is a `testDetection()` result.", name
            )),
            "x" = paste(
                "It holds how many samples of each group detect each",
                "feature, not an effect: this plot cannot draw it."
            ),
            "i" = .cliLiteral(sprintf(
                "Draw it with `plotDetection(x, name = \"%s\")`.", name
            ))
        ),
        class = "mastro_error_input"
    )
}

.prepareVolcanoData <- function(resName, tbl, meta, effectThreshold, alpha) {
    if (!identical(meta$verb, "testContrast")) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Result \"%s\" is not a `testContrast()` table.", resName
            )),
            "i" = "Use `plotPValues()` for omnibus `testANOVA()` results."
        ))
    }
    effCol <- meta$effectColumn
    alphaUse <- if (is.null(alpha)) meta$alpha else alpha
    thrUse <- if (is.null(effectThreshold)) {
        if (identical(effCol, "log2FC")) 1.0 else 0.0
    } else {
        as.numeric(effectThreshold)
    }
    ok <- tbl$status %in% c("ok", "ciNotEstimable") &
        is.finite(tbl$pValue) & is.finite(tbl[[effCol]])
    df <- as.data.frame(tbl[ok, , drop = FALSE])
    df$eff <- df[[effCol]]
    df$negLog10P <- -log10(pmax(df$pValue, 1e-300))
    upLab <- paste("Up in", meta$numerator)
    dnLab <- paste("Down in", meta$numerator)
    isUp <- df$adjPValue < alphaUse & df$eff >= thrUse
    isDn <- df$adjPValue < alphaUse & df$eff <= -thrUse
    df$direction <- ifelse(
        isUp, upLab, ifelse(isDn, dnLab, "Not significant")
    )
    list(
        df = df, effCol = effCol, alphaUse = alphaUse, thrUse = thrUse,
        upLab = upLab, dnLab = dnLab
    )
}

## Volcano subtitle. The count for the adjusted-p criterion is the stored
## `nSignificant` (the plot re-counts stored adjusted p-values only when the
## caller asks for a different `alpha`). The features that also pass the effect
## threshold are counted separately, with the threshold and its scale named,
## so the subtitle never contradicts the stored result.
.volcanoSubtitle <- function(vd, meta) {
    df <- vd$df
    useStored <- !is.null(meta$nSignificant) && !is.null(meta$alpha) &&
        isTRUE(all.equal(vd$alphaUse, meta$alpha))
    nSig <- if (useStored) {
        as.integer(meta$nSignificant)
    } else {
        sum(df$adjPValue < vd$alphaUse, na.rm = TRUE)
    }
    txt <- sprintf(
        "Layer: %s | %s < %.2f: %d of %d tested features",
        meta$layer, meta$adjustMethod, vd$alphaUse, nSig, nrow(df)
    )
    if (vd$thrUse > 0) {
        txt <- sprintf(
            "%s | %d also with |%s| >= %s", txt,
            sum(df$direction != "Not significant"), vd$effCol,
            format(vd$thrUse)
        )
    }
    txt
}

## The points of the volcano: "not significant" first, with their gray edge,
## then the colored classes on top. Both layers subset the plot's data, so
## plotData() returns it whole. The two effect cut-offs are drawn in the
## form of the style (lines, or a band between them).
.volcanoBase <- function(vd, meta, cols, fo, counts = TRUE) {
    isNs <- function(d) d[d$direction == "Not significant", , drop = FALSE]
    isSig <- function(d) d[d$direction != "Not significant", , drop = FALSE]
    vLines <- if (vd$thrUse > 0) c(-vd$thrUse, vd$thrUse) else 0
    yCut <- .countCeiling(fo, vd$df$negLog10P, counts)
    numLbl <- .readerLabel(meta$numerator, fo$opts$relabel)
    denLbl <- .readerLabel(meta$denominator, fo$opts$relabel)
    dirLabs <- stats::setNames(
        c(paste("Up in", numLbl), paste("Down in", numLbl), "Not significant"),
        c(vd$upLab, vd$dnLab, "Not significant")
    )
    ggplot2::ggplot(
        vd$df,
        ggplot2::aes(
            x = .data$eff, y = .data$negLog10P, fill = .data$direction
        )
    ) +
        .thresholdLayers(fo, vLines, ymax = yCut) +
        .geomPoints(fo, data = isNs, quiet = "notSignificant") +
        .geomPoints(fo, data = isSig) +
        .scaleGroupColors(
            cols, aesthetics = "fill", name = NULL, breaks = names(cols),
            labels = dirLabs
        ) +
        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0.03, 0.12))
        ) +
        ggplot2::labs(
            title = sprintf("%s vs %s (%s)", numLbl, denLbl, meta$method),
            subtitle = .volcanoSubtitle(vd, meta),
            x = sprintf("%s (%s - %s)", vd$effCol, numLbl, denLbl),
            y = "-log10(p-value)"
        )
}

.volcanoCountLabels <- function(vd, meta, relabel = NULL) {
    nUp <- sum(vd$df$direction == vd$upLab)
    nDn <- sum(vd$df$direction == vd$dnLab)
    numLbl <- .readerLabel(meta$numerator, relabel)
    c(
        sprintf("%d lower in %s", nDn, numLbl),
        sprintf("%d higher in %s", nUp, numLbl)
    )
}

## How many features are up and down, in the top corners, each in its
## class color.
.volcanoCountLayers <- function(vd, meta, cols, fo) {
    .cornerCounts(
        fo, .volcanoCountLabels(vd, meta, fo$opts$relabel),
        c(cols[[vd$dnLab]], cols[[vd$upLab]])
    )
}

#' Volcano plot of a stored two-group contrast
#'
#' Draws the effect of each feature against its p-value from a stored
#' `testContrast()` result, without re-running any test. Features that pass the
#' adjusted-p and the effect criterion are colored: "up" with the numerator
#' group's color and "down" with the denominator group's, so a group has one
#' color in every figure. The strongest features are labeled and the counts
#' up and down are printed in the top corners. Axis titles, the comparison
#' direction and the thresholds are read from the stored result.
#'
#' Defaults of this plot: a square panel (`aspect = 1`), opaque points, and
#' no legend while counts are printed since they name the colors (below the
#' panel otherwise). In the house styles the counts stand in pills; when all
#' requested feature names fit cleanly, house styles place them in a column
#' toward the middle of the plot (or freely beside their points), and when
#' names do not fit (for example narrow columns or long feature identifiers),
#' features are marked with bold numbers and a wrapped key below the panel.
#' In `"ring"` a shaded band joins the two effect cut-offs, which the other
#' styles draw as dashed lines (see `figureOptions`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `testContrast()`
#'     result in `rowData(x)$mastroResults` (`NULL` selects the first one).
#' @param effectThreshold Optional effect-size threshold, one number of at least
#'     0, on the scale of the stored effect column. When `NULL`, uses `1.0` only
#'     when that column is `log2FC` (a two-fold change), and `0` (no effect
#'     threshold) on every other scale. Points are colored
#'     when they pass both the adjusted-p and the effect criterion; the
#'     subtitle gives the stored number significant by adjusted p and,
#'     separately, how many of them also pass the effect threshold.
#' @param alpha Optional significance cutoff for the adjusted p-values, one
#'     number strictly between 0 and 1 (`NULL` reads the `alpha` stored
#'     with the result).
#' @param labels Which features are labeled: a number (how many of the
#'     colored features with the smallest p-values; `10` by default, `0`
#'     for none) or a character vector of feature names. Names are drawn
#'     directly when all fit cleanly with `ggrepel` (otherwise bold numbers
#'     with a wrapped key below the panel, or non-overlapping plain numbers
#'     with a key when `ggrepel` is absent; see `figureOptions`).
#' @param highlight Optional character vector of feature names, ringed in
#'     black on top of their points.
#' @param order Optional order of the groups of the grouping column, which
#'     sets their colors (the first group takes the first color).
#' @param counts Logical scalar (`TRUE` by default): print how many features
#'     are up and down.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     estimable feature: the stored table with the plotted effect (`eff`),
#'     `negLog10P` and `direction`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `testContrast()` result.
#'   Labels are placed by `ggrepel` when it is installed (`Suggests`).
#'
#' @references
#' Idkowiak J et al. (2025) Best practices and tools in R and Python for
#' statistical processing and visualization of lipidomics and metabolomics data.
#' *Nat Commun* 16(1):8714. \doi{10.1038/s41467-025-63751-1}
#'
#' @family statistics
#' @seealso `testContrast()`, `plotEffects()`, `plotPValues()`,
#'     `plotFeature()`, `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch", verbose = FALSE
#' )
#' plotVolcano(ex)
#' plotVolcano(ex, labels = 3, style = "journal", highlight = "M0001")
plotVolcano <- function(
    x, name = NULL, effectThreshold = NULL, alpha = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    labels = 10L, highlight = NULL, order = NULL, counts = TRUE
) {
    fo <- .figureOptions(environment())
    .checkFlag(counts, "counts")
    .checkPlotAlpha(alpha)
    .checkEffectThreshold(effectThreshold)
    x <- .asMastro(x, requireRecord = FALSE)
    hit <- .resolveStoredContrastTbl(x, name)
    vd <- .prepareVolcanoData(
        hit$name, hit$tbl, hit$meta, effectThreshold, alpha
    )
    cols <- .contrastColors(x, hit$meta, fo, order, vd$upLab, vd$dnLab)
    sig <- vd$df[vd$df$direction != "Not significant", , drop = FALSE]
    p <- .addFeatureMarks(
        .volcanoBase(vd, hit$meta, cols, fo, counts = counts),
        .featureMarkLayers(
            vd$df, c("eff", "negLog10P"), rownames(sig)[order(sig$pValue)],
            fo, labels, highlight, underCounts = counts, inward = TRUE,
            scatterAvoid = list(
                v = if (vd$thrUse > 0) c(-vd$thrUse, vd$thrUse) else 0,
                yExpand = c(0.03, 0.12)
            )
        )
    )
    stackedCounts <- FALSE
    if (counts) {
        cntLabels <- .volcanoCountLabels(vd, hit$meta, fo$opts$relabel)
        stackedCounts <- .countsWouldTouch(fo, cntLabels)
        p <- p + .volcanoCountLayers(vd, hit$meta, cols, fo)
    }
    .finishFigure(p, fo, "contrast", defaults = list(
        aspect = 1, legend = if (counts) "none",
        headroom = if (counts) .countHeadroom(fo, 1, stacked = stackedCounts)
    ))
}

## Title text for the plotted intervals, built from the confidence level
## stored with each plotted feature (`ciLevel`), never assumed: one level gives
## "97.1% CI"; several give "CI, achieved level 95.9%-97.0%". A result without
## `ciLevel` gives a bare "CI".
.ciTitleLabel <- function(df) {
    hasCI <- is.finite(df$ciLow) & is.finite(df$ciHigh)
    if (!any(hasCI)) {
        return("no confidence interval available")
    }
    if (!"ciLevel" %in% colnames(df)) {
        return("CI")
    }
    pct <- sort(unique(round(100 * df$ciLevel[hasCI], 1L)))
    pct <- pct[is.finite(pct)]
    if (length(pct) == 0L) {
        return("CI")
    }
    if (length(pct) == 1L) {
        return(sprintf("%s%% CI", format(pct, nsmall = 0L)))
    }
    sprintf(
        "CI, achieved level %.1f%%-%.1f%%", pct[1L], pct[length(pct)]
    )
}

## The data of the interval plot: the `topN` estimable features with the
## smallest p-values, their stored effect and interval, and whether their
## adjusted p-value passes `alpha`.
.effectsData <- function(tbl, meta, topN, alpha) {
    if (!identical(meta$verb, "testContrast")) {
        .mastroAbort(c(
            "The effects plot requires a `testContrast()` result.",
            "i" = "Use `plotPValues()` for omnibus `testANOVA()` results."
        ))
    }
    effCol <- meta$effectColumn
    alphaUse <- if (is.null(alpha)) meta$alpha else alpha
    ok <- tbl$status %in% c("ok", "ciNotEstimable") &
        is.finite(tbl$pValue) & is.finite(tbl[[effCol]])
    df <- as.data.frame(tbl[ok, , drop = FALSE])
    df$feature <- rownames(df)
    ord <- order(df$pValue)[seq_len(min(as.integer(topN), nrow(df)))]
    subDf <- df[ord, , drop = FALSE]
    subDf$eff <- subDf[[effCol]]
    sigLab <- sprintf("%s < %.2f", meta$adjustMethod, alphaUse)
    subDf$sig <- ifelse(subDf$adjPValue < alphaUse, sigLab, "NS")
    subDf$feature <- factor(subDf$feature, levels = rev(subDf$feature))
    list(df = subDf, effCol = effCol, sigLab = sigLab)
}

## The class of each interval, computed in the mapping so the plot's data
## stay as stored: significant up, significant down, or not significant.
.effectClass <- function(sig, eff, classes) {
    ifelse(sig == "NS", classes[3L], ifelse(eff > 0, classes[1L], classes[2L]))
}

## Intervals and points of the effects plot: not-significant points first,
## with their gray edge, then the significant ones.
.effectsBase <- function(ed, cols, fo) {
    classes <- names(cols)
    isNs <- function(d) d[d$sig == "NS", , drop = FALSE]
    isSig <- function(d) d[d$sig != "NS", , drop = FALSE]
    byClass <- ggplot2::aes(
        fill = .effectClass(.data$sig, .data$eff, classes)
    )
    ggplot2::ggplot(ed$df, ggplot2::aes(x = .data$eff, y = .data$feature)) +
        .referenceLines(fo, v = 0) +
        ggplot2::geom_errorbar(
            ggplot2::aes(
                xmin = .data$ciLow, xmax = .data$ciHigh,
                colour = .effectClass(.data$sig, .data$eff, classes)
            ),
            width = 0.25, orientation = "y", na.rm = TRUE,
            linewidth = fo$sizes$line
        ) +
        .geomPoints(fo, byClass, data = isNs, quiet = "notSignificant") +
        .geomPoints(fo, byClass, data = isSig) +
        .scaleGroupColors(cols, name = ed$sigLab, breaks = classes)
}

#' Interval plot of the effects of the top features of a stored contrast
#'
#' Draws the stored effect and confidence interval of the features with the
#' smallest p-values of a `testContrast()` result, without re-running any test.
#' Significant features are colored by direction: "up" with the numerator
#' group's color and "down" with the denominator group's. The title states the
#' confidence level stored with the intervals (`ciLevel`), which for exact
#' Wilcoxon intervals is the
#' level achieved rather than 95%.
#'
#' Defaults of this plot: a free panel shape, legend below the panel, and
#' opaque points.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `testContrast()`
#'     result in `rowData(x)$mastroResults` (`NULL` selects the first one).
#' @param alpha Optional significance cutoff for the adjusted p-values, one
#'     number strictly between 0 and 1 (`NULL` reads the `alpha` stored
#'     with the result).
#' @param topN One whole number of at least 1: how many features are shown,
#'     those with the smallest p-values (`15L` by default).
#' @param order Optional order of the groups of the grouping column, which
#'     sets their colors (the first group takes the first color).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     feature shown: the stored table with `feature` (a factor in plotting
#'     order), the plotted effect `eff`, and `sig`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `testContrast()` result.
#'
#' @family statistics
#' @seealso `testContrast()`, `plotVolcano()`, `plotPValues()`,
#'     `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch", verbose = FALSE
#' )
#' plotEffects(ex, topN = 10L)
plotEffects <- function(
    x, name = NULL, alpha = NULL, topN = 15L,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    order = NULL
) {
    fo <- .figureOptions(environment())
    .checkPlotAlpha(alpha)
    topN <- .checkTopN(topN)
    x <- .asMastro(x, requireRecord = FALSE)
    hit <- .resolveStoredContrastTbl(x, name)
    meta <- hit$meta
    ed <- .effectsData(hit$tbl, meta, topN, alpha)
    cols <- .contrastColors(
        x, meta, fo, order, paste("Up in", meta$numerator),
        paste("Down in", meta$numerator)
    )
    numLbl <- .readerLabel(meta$numerator, fo$opts$relabel)
    denLbl <- .readerLabel(meta$denominator, fo$opts$relabel)
    p <- .effectsBase(ed, cols, fo) +
        ggplot2::labs(
            title = sprintf(
                "Top %d features: %s vs %s (%s)", nrow(ed$df),
                numLbl, denLbl, .ciTitleLabel(ed$df)
            ),
            subtitle = sprintf(
                "Layer: %s | Method: %s", meta$layer, meta$method
            ),
            x = sprintf("%s (%s - %s)", ed$effCol, numLbl, denLbl),
            y = NULL
        )
    .finishFigure(p, fo, "contrast")
}

#' Histogram of the stored p-values of a contrast or omnibus test
#'
#' Draws the raw p-values of every estimable feature from a stored
#' `testContrast()` or `testANOVA()` result without re-running any test, using
#' 20 bins of width 0.05 from 0 to 1. The dashed line marks the expected count
#' per bin if no feature differed (a twentieth of the features), checking test
#' calibration.
#'
#' Defaults of this plot: a free panel shape and no legend (one color). The
#' bars take the first color of the palette, or of `colors`.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored result in
#'     `rowData(x)$mastroResults` from `testContrast()` or `testANOVA()`.
#'     `NULL` selects the first `testContrast()` result.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the raw
#'     p-values (`pValue`) of the estimable features.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `testContrast()` or
#'   `testANOVA()` result.
#'
#' @family statistics
#' @seealso `testContrast()`, `testANOVA()`, `plotVolcano()`,
#'     `plotEffects()`, `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch", verbose = FALSE
#' )
#' plotPValues(ex)
plotPValues <- function(
    x, name = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    hit <- .resolveStoredContrastTbl(x, name)
    ok <- hit$tbl$status %in% c("ok", "ciNotEstimable") &
        is.finite(hit$tbl$pValue)
    df <- data.frame(pValue = as.numeric(hit$tbl$pValue[ok]))
    ## Fixed bins from 0 to 1, never cut from the data's range: under a
    ## uniform null every bin of width w expects n * w p-values, here n / 20.
    binWidth <- 0.05
    expCount <- nrow(df) * binWidth
    barFill <- .groupColors("p-values", fo$spec$palette, fo$opts$colors)
    resLbl <- .formatContrastLabel(hit$name, hit$meta, fo$opts$relabel)
    p <- ggplot2::ggplot(df, ggplot2::aes(x = .data$pValue)) +
        ggplot2::geom_histogram(
            breaks = seq(0, 1, by = binWidth), fill = barFill[[1L]],
            colour = "white", alpha = 0.85,
            linewidth = fo$spec$lineWidth / ggplot2::.pt
        ) +
        .referenceLines(fo, h = expCount, read = TRUE) +
        ggplot2::labs(
            title = sprintf(
                "P-value calibration: %s (%s)", resLbl, hit$meta$method
            ),
            subtitle = sprintf(
                "%d estimable features (dashed line = uniform null %.1f/bin)",
                nrow(df), expCount
            ),
            x = "Raw p-value",
            y = "Feature count"
        )
    .finishFigure(p, fo, "contrast")
}
