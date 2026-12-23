#' @include assessRobustness.R
#' @include figureHelpers.R
NULL

## Publication-ready cross-pipeline robustness and multiverse sensitivity
## figures drawn strictly from stored results.

## Redundant shape coding: every class has its own point shape as well as
## its own color, in fillable shapes (21 to 25) so the style's point edge
## applies.
.robustnessClassShapes <- c(
    "Robust" = 21L,
    "Pipeline-sensitive" = 24L,
    "Janus reversal" = 22L,
    "Non-significant" = 23L
)

.specCurveSigShapes <- c(
    "Significant (+)" = 24L,
    "Significant (-)" = 22L,
    "Significant" = 21L,
    "Not significant" = 23L
)

.robustnessClassLabels <- c(
    "robust" = "Robust",
    "pipelineSensitive" = "Pipeline-sensitive",
    "janus" = "Janus reversal",
    "nonSignificant" = "Non-significant"
)

.resolveStoredRobustness <- function(x, name) {
    rec <- S4Vectors::metadata(x)$mastroRecord$results
    if (is.null(rec) || length(rec) == 0L) {
        .mastroAbort(
            c(
                "No stored whole-dataset results found in `x`.",
                "i" = "Run `x <- assessRobustness(x, ...)` first."
            ),
            class = "mastro_error_requirement"
        )
    }
    if (is.null(name)) {
        robNames <- Filter(function(nm) {
            inherits(rec[[nm]]$value, "mastroRobustness")
        }, names(rec))
        if (length(robNames) == 0L) {
            .mastroAbort(
                c(
                    "No `assessRobustness()` result found in `results(x)`.",
                    "i" = "Run `x <- assessRobustness(x, ...)` first."
                ),
                class = "mastro_error_requirement"
            )
        }
        name <- robNames[1L]
    }
    if (!name %in% names(rec) ||
            !inherits(rec[[name]]$value, "mastroRobustness")) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Stored robustness result \"%s\" not found in `x`.", name
                )),
                "i" = "Run `x <- assessRobustness(x, ...)` first."
            ),
            class = "mastro_error_requirement"
        )
    }
    rec[[name]]$value
}

## A result from fewer than two distinct analyses classified nothing: the
## plots of shares, classes and overlaps do not draw it.
## (`plotStageVariance()` refuses it with its own reason: one analysis varies
## no stage.)
.refuseNotAssessed <- function(robObj, name = robObj$name) {
    if (is.null(robObj$notAssessed)) {
        return(robObj)
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Robustness was not assessed in result \"%s\": one",
                    "distinct analysis ran."
                ),
                name
            )),
            "i" = paste(
                "A robustness plot needs at least two different analyses:",
                "pipelines that differ in a step that changes the univariate",
                "test (`results(x, name)$notAssessed`)."
            )
        ),
        class = "mastro_error_requirement"
    )
}

## A feature of the table that the multiverse did not assess (status
## "excluded": excluded before it ran; "insufficientN": no pipeline could
## test it; "noMeasuredGroup" / "insufficientMeasuredSupport": withheld as
## unassessable due to < 2 measured values in a group) has no curve to draw.
.refuseUnassessedFeature <- function(id, status) {
    if (status %in% c("noMeasuredGroup", "insufficientMeasuredSupport")) {
        why <- if (identical(status, "noMeasuredGroup")) {
            paste(
                "It had zero original measured observations in at least one",
                "compared group, so abundance robustness was withheld as",
                "unassessable."
            )
        } else {
            paste(
                "It had only 1 original measured observation (< 2 required) in",
                "at least one compared group, so abundance robustness was",
                "withheld as unassessable."
            )
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "`feature` \"%s\" was not assessed: its status is \"%s\".",
                    id, status
                )),
                "x" = why,
                "i" = paste(
                    "Choose a feature whose status is \"ok\" in the stored",
                    "`featureSummary`, or use `testDetection()` to test",
                    "non-detect differences."
                )
            ),
            class = "mastro_error_input"
        )
    }
    why <- if (identical(status, "excluded")) {
        "It was excluded before the multiverse ran, so no pipeline tested it."
    } else {
        "No pipeline had the values to test it."
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "`feature` \"%s\" was not assessed: its status is \"%s\".",
                id, status
            )),
            "x" = why,
            "i" = paste(
                "Choose a feature whose status is \"ok\" in the stored",
                "`featureSummary`, or bring an excluded one back with",
                "`includeFeatures()` and run `assessRobustness()` again."
            )
        ),
        class = "mastro_error_input"
    )
}

## `feature`: one feature, by name or by row index.
.checkFeatureArg <- function(feature) {
    oneName <- is.character(feature) && length(feature) == 1L &&
        !is.na(feature) && nzchar(feature)
    oneIndex <- .isSingleNumber(feature) && feature == round(feature)
    if (!(oneName || oneIndex)) {
        .optionError(
            "feature", "NULL or one feature: its name or its row index",
            feature
        )
    }
    feature
}

.resolveExplicitFeature <- function(fs, feature) {
    .checkFeatureArg(feature)
    rNames <- rownames(fs)
    idx <- if (is.numeric(feature)) {
        match(as.integer(feature), seq_along(rNames))
    } else {
        match(as.character(feature), rNames)
    }
    if (!(length(idx) == 1L && !is.na(idx))) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "`feature` \"%s\" not found in robustness table.", feature
            )),
            class = "mastro_error_input"
        )
    }
    if (!identical(fs$status[idx], "ok")) {
        .refuseUnassessedFeature(rNames[idx], fs$status[idx])
    }
    rNames[idx]
}

.pickSpecCurveFeature <- function(robObj, feature) {
    fs <- robObj$featureSummary
    if (!is.null(feature)) {
        return(.resolveExplicitFeature(fs, feature))
    }
    ok <- which(fs$status == "ok" & is.finite(fs$pcPValue))
    if (length(ok) == 0L) {
        .mastroAbort(
            "No estimable features to show in `plotSpecCurve()`.",
            class = "mastro_error_requirement"
        )
    }
    scoreUse <- if (isTRUE(robObj$useWeights)) {
        fs$weightedPropSig[ok]
    } else {
        fs$propSig[ok]
    }
    ord <- order(-scoreUse, fs$pcPValue[ok], fs$medianRank[ok])
    rownames(fs)[ok[ord[1L]]]
}

.buildSpecCurveTopData <- function(robObj, featId, alphaUse) {
    isCon <- identical(robObj$analysis, "contrast")
    allComm <- isCon &&
        (robObj$nCommensuratePipelines == length(robObj$okPipelines))
    mats <- robObj$matrices
    yVec <- if (allComm) {
        as.numeric(mats$estimate[featId, ])
    } else {
        as.numeric(mats$statistic[featId, ])
    }
    naVec <- rep(NA_real_, length(yVec))
    loVec <- if (allComm) as.numeric(mats$ciLow[featId, ]) else naVec
    hiVec <- if (allComm) as.numeric(mats$ciHigh[featId, ]) else naVec
    qVec <- as.numeric(mats$adjPValue[featId, ])
    sVec <- as.numeric(mats$statistic[featId, ])
    sigStatus <- rep("Not significant", length(yVec))
    isSig <- !is.na(qVec) & (qVec < alphaUse)
    if (isCon) {
        sigStatus[isSig & sVec >= 0] <- "Significant (+)"
        sigStatus[isSig & sVec < 0] <- "Significant (-)"
    } else {
        sigStatus[isSig] <- "Significant"
    }
    ord <- order(yVec, na.last = TRUE)
    pipesOrd <- robObj$okPipelines[ord]
    df <- data.frame(
        pipeline = factor(pipesOrd, levels = pipesOrd),
        specIdx = seq_along(pipesOrd),
        yVal = yVec[ord], ciLow = loVec[ord], ciHigh = hiVec[ord],
        sigStatus = sigStatus[ord], stringsAsFactors = FALSE
    )
    yLab <- if (allComm) {
        sprintf(
            "%s (%s - %s)",
            robObj$effectColumn, robObj$contrast[1L], robObj$contrast[2L]
        )
    } else if (isCon) {
        sprintf(
            "Test statistic (%s - %s)",
            robObj$contrast[1L], robObj$contrast[2L]
        )
    } else {
        "Omnibus test statistic"
    }
    list(df = df, allComm = allComm, yLab = yLab, pipesOrd = pipesOrd)
}

## The design of the pipelines in curve order: one row per option of each
## varied stage ("norm: pqn") and pipeline, `active` where the pipeline
## uses that option.
.specCurveStageData <- function(robObj, pipesOrd) {
    stDf <- robObj$stageDesign[pipesOrd, , drop = FALSE]
    varied <- Filter(function(col) {
        length(unique(stDf[[col]])) >= 2L
    }, colnames(stDf))
    if (length(varied) == 0L) {
        varied <- colnames(stDf)
    }
    shortSt <- c(
        correctDrift = "drift", correctBatch = "batch",
        normalizeSamples = "norm", transformValues = "transform",
        imputeMissing = "impute", scaleFeatures = "scale"
    )
    rows <- list()
    optOrder <- character()
    for (col in varied) {
        sPrefix <- if (col %in% names(shortSt)) shortSt[[col]] else col
        opts <- sort(unique(as.character(stDf[[col]])))
        for (opt in opts) {
            rowLbl <- sprintf("%s: %s", sPrefix, opt)
            optOrder <- c(optOrder, rowLbl)
            rows[[length(rows) + 1L]] <- data.frame(
                specIdx = seq_along(pipesOrd),
                option = rowLbl,
                stage = sPrefix,
                active = as.character(stDf[[col]]) == opt,
                stringsAsFactors = FALSE
            )
        }
    }
    gridDf <- do.call(rbind, rows)
    gridDf$option <- factor(gridDf$option, levels = rev(optOrder))
    gridDf
}

## The stage panel: the option each pipeline uses in the ink, the others in
## the light gray of de-emphasized marks (palette colors are reserved for
## groups); the pipelines named on the x axis.
.specCurveStagePanel <- function(robObj, pipesOrd, fo) {
    used <- function(d) d[d$active, , drop = FALSE]
    unused <- function(d) d[!d$active, , drop = FALSE]
    ggplot2::ggplot(
        .specCurveStageData(robObj, pipesOrd),
        ggplot2::aes(x = .data$specIdx, y = .data$option)
    ) +
        .geomPoints(
            fo, data = unused, sizeScale = 0.8, quiet = "notSignificant",
            fill = .reservedColors[["notSignificant"]]
        ) +
        .geomPoints(
            fo, data = used, sizeScale = 1.3,
            fill = .reservedColors[["ink"]]
        ) +
        ggplot2::scale_x_continuous(
            breaks = seq_along(pipesOrd), labels = pipesOrd,
            expand = c(0.03, 0.03)
        ) +
        ggplot2::labs(x = "Ordered pipeline specification", y = NULL) +
        ggplot2::theme(
            panel.grid.major.y = ggplot2::element_blank(),
            axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
        )
}

## Colors of the classes of the curve. For a two-group contrast "(+)"
## (higher in the numerator group) takes the numerator group's color and
## "(-)" the denominator group's; for an omnibus test "Significant" takes the
## palette's first color (or `colors`). "Not significant" takes the
## reserved light gray.
.specCurveColors <- function(x, robObj, fo, order) {
    if (!identical(robObj$analysis, "contrast")) {
        return(c(
            .groupColors("Significant", fo$spec$palette, fo$opts$colors),
            "Not significant" = .reservedColors[["notSignificant"]]
        ))
    }
    meta <- list(
        group = robObj$group, numerator = robObj$contrast[1L],
        denominator = robObj$contrast[2L]
    )
    .contrastColors(
        x, meta, fo, order, "Significant (+)", "Significant (-)"
    )
}

## The curve: the effect (or statistic) of the feature in each pipeline,
## sorted, with its interval where every pipeline has one on one scale.
## Not-significant points first, with their gray edge. The legend is the
## full key of the analysis's classes, one shape each.
.specCurvePanel <- function(td, cols, fo) {
    classes <- names(cols)
    isNs <- function(d) d[d$sigStatus == "Not significant", , drop = FALSE]
    isSig <- function(d) d[d$sigStatus != "Not significant", , drop = FALSE]
    byClass <- ggplot2::aes(fill = .data$sigStatus, shape = .data$sigStatus)
    ci <- if (td$allComm && any(is.finite(td$df$ciLow))) {
        ggplot2::geom_linerange(
            ggplot2::aes(
                ymin = .data$ciLow, ymax = .data$ciHigh,
                colour = .data$sigStatus
            ),
            linewidth = 1.5 * fo$sizes$line, alpha = 0.75, show.legend = FALSE
        )
    }
    ggplot2::ggplot(td$df, ggplot2::aes(x = .data$specIdx, y = .data$yVal)) +
        .referenceLines(fo, h = 0) + ci +
        .geomPoints(
            fo, byClass, isNs, shape = NULL, sizeScale = 1.3,
            quiet = "notSignificant"
        ) +
        .geomPoints(fo, byClass, isSig, shape = NULL, sizeScale = 1.3) +
        .scaleGroupColors(
            cols, name = NULL, breaks = classes, limits = classes
        ) +
        ggplot2::scale_shape_manual(
            values = .specCurveSigShapes[classes], breaks = classes,
            limits = classes, name = NULL
        ) +
        ggplot2::scale_x_continuous(
            breaks = td$df$specIdx, labels = td$pipesOrd,
            expand = c(0.03, 0.03)
        ) +
        ggplot2::labs(x = NULL, y = td$yLab)
}

## Pipeline-count text when candidate pipelines failed during
## `assessRobustness()` (NULL when none failed).
.failedPipelineCount <- function(robObj) {
    nFail <- if (is.null(robObj$failedPipelines)) {
        0L
    } else {
        nrow(robObj$failedPipelines)
    }
    nSucc <- if (!is.null(robObj$allSucceededPipelines)) {
        length(robObj$allSucceededPipelines)
    } else {
        length(robObj$okPipelines)
    }
    nAtt <- if (is.null(robObj$nPipelinesAttempted)) {
        nSucc + nFail
    } else {
        as.integer(robObj$nPipelinesAttempted)
    }
    if (nFail <= 0L && nAtt <= nSucc) {
        return(NULL)
    }
    nFailEff <- max(nFail, nAtt - nSucc)
    nDist <- length(robObj$okPipelines)
    if (nDist < nSucc) {
        sprintf(
            "%d of %d pipelines (%d failed, %d distinct)",
            nSucc, nAtt, nFailEff, nDist
        )
    } else {
        sprintf("%d of %d pipelines (%d failed)", nDist, nAtt, nFailEff)
    }
}

## The generated title and subtitle of the curve. The class (title) and the
## share are the stored ones, at the stored `alpha`; nothing is recomputed.
## When the points are drawn at another cutoff, the subtitle names both
## cutoffs (`%g`: 0.05, 0.0001, never rounded to "0.00").
.specCurveHeadings <- function(robObj, featId, alphaUse) {
    fRow <- robObj$featureSummary[featId, , drop = FALSE]
    share <- if (isTRUE(robObj$useWeights)) {
        sprintf(
            "Weighted sig share = %.0f%% (unweighted %.0f%%)",
            100 * fRow$weightedPropSig, 100 * fRow$propSig
        )
    } else {
        sprintf(
            "Sig share = %.0f%% (weighted %.0f%%)",
            100 * fRow$propSig, 100 * fRow$weightedPropSig
        )
    }
    if (!isTRUE(all.equal(alphaUse, robObj$alpha))) {
        share <- sprintf(
            "Points: %s < %g | class and share at the stored %s < %g: %s",
            robObj$adjustMethod, alphaUse, robObj$adjustMethod,
            robObj$alpha, share
        )
    }
    failTxt <- .failedPipelineCount(robObj)
    if (!is.null(failTxt)) {
        share <- sprintf("%s | %s", share, failTxt)
    }
    list(
        title = sprintf(
            "Specification curve: %s (%s)", featId,
            .robustnessClassLabels[[fRow$classification]]
        ),
        subtitle = share
    )
}

## The curve above the stage panel, which names the pipelines, as one
## figure: the title is the figure's own (plot_annotation()) and the legend
## is collected out of the space between the panels.
.specCurveFigure <- function(pCurve, pStages, heads) {
    pCurve <- pCurve + ggplot2::theme(
        axis.text.x = ggplot2::element_blank(),
        axis.ticks.x = ggplot2::element_blank()
    )
    patchwork::wrap_plots(
        pCurve, pStages, ncol = 1L, heights = c(2.1, 1.2), guides = "collect"
    ) +
        patchwork::plot_annotation(
            title = heads$title, subtitle = heads$subtitle
        )
}

## Without patchwork: the curve alone, its x axis naming the pipelines by
## their label.
.specCurveAlone <- function(pCurve, robObj, td, heads) {
    pTbl <- robObj$pipelineTable
    lbls <- pTbl$label[match(td$pipesOrd, pTbl$pipeline)]
    pCurve +
        ggplot2::scale_x_continuous(
            breaks = td$df$specIdx, labels = lbls, expand = c(0.03, 0.03)
        ) +
        ggplot2::labs(
            title = heads$title, subtitle = heads$subtitle,
            x = "Ordered pipeline specification"
        ) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
        )
}

#' Specification curve of one feature across a stored multiverse
#'
#' Draws, for one feature of a stored `assessRobustness()` result, its
#' effect with its interval when every pipeline estimates it on one scale,
#' otherwise its test statistic, sorted across candidate pipelines, without
#' re-running any pipeline. Below it sits the grid of varied preprocessing stage
#' options each pipeline used (Simonsohn et al. 2020). By default the
#' feature with the strongest cross-pipeline consensus is shown.
#'
#' Defaults of this plot: free panel shapes, opaque points, and one legend
#' for both panels below the figure. For a two-group contrast, pipelines
#' where the feature is significantly higher in the numerator group take that
#' group's color, and lower the denominator group's; for an omnibus test,
#' significant pipelines take the palette's first
#' color. Not-significant pipelines take the light gray of de-emphasized
#' marks; each class has its own point shape. In the stage panel the
#' option each pipeline used is drawn in black.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `mastroRobustness`
#'     entry in `results(x)` (`"robustness"` by default). `NULL` selects the
#'     first stored `mastroRobustness` result.
#' @param feature Optional feature: one name or one row index of the stored
#'     feature summary, of a feature the multiverse assessed (`NULL`
#'     selects the feature with the strongest consensus).
#' @param alpha Optional cutoff for the adjusted p-values that make a
#'     pipeline's point significant, one number strictly between 0 and 1
#'     (`NULL` uses the `alpha` stored with the result). It classes the
#'     points only: the feature's class (title) and share of significant
#'     pipelines (subtitle) are those stored at the result's `alpha`, and
#'     the subtitle then names both cutoffs.
#' @param order Optional order of the groups of the grouping column for a
#'     two-group contrast, which sets their colors (the first group takes
#'     the first color).
#'
#' @return A two-panel `patchwork` object (a `ggplot2::ggplot`; one panel
#'     when `patchwork` is not installed). `plotData()` returns a list with
#'     two tables:
#' - `panel1`: one row per pipeline with `pipeline` (in curve order) and
#'   `specIdx`. The plotted value (effect or test statistic), its interval,
#'   and status are in `yVal`, `ciLow`, `ciHigh`, and `sigStatus`.
#' - `panel2`: one row per stage option and pipeline. Columns are `specIdx`,
#'   `option`, `stage`, and `active`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `assessRobustness()` result.
#'   The stage panel needs `patchwork` (`Suggests`).
#' - The result comes from at least two distinct analyses (otherwise
#'   robustness was not assessed, `results(x, name)$notAssessed`, and the plot
#'   refuses it).
#'
#' @references
#' Simonsohn U, Simmons JP, Nelson LD (2020) Specification curve analysis.
#' *Nat Hum Behav* 4(11):1208-1214. \doi{10.1038/s41562-020-0912-z}
#'
#' @family robustness
#' @seealso `assessRobustness()`, `plotRobustnessVolcano()`,
#'     `plotStageVariance()`, `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- assessRobustness(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch",
#'     normalization = c("pqn", "median"),
#'     transformation = c("log", "cubeRoot"),
#'     verbose = FALSE
#' )
#' plotSpecCurve(ex)
plotSpecCurve <- function(
    x, name = "robustness", feature = NULL, alpha = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    order = NULL
) {
    fo <- .figureOptions(environment())
    .checkPlotAlpha(alpha)
    x <- .asMastro(x, requireRecord = TRUE)
    robObj <- .refuseNotAssessed(.resolveStoredRobustness(x, name))
    alphaUse <- if (is.null(alpha)) robObj$alpha else alpha
    featId <- .pickSpecCurveFeature(robObj, feature)
    td <- .buildSpecCurveTopData(robObj, featId, alphaUse)
    pCurve <- .specCurvePanel(
        td, .specCurveColors(x, robObj, fo, order), fo
    )
    heads <- .specCurveHeadings(robObj, featId, alphaUse)
    p <- if (.hasPatchwork()) {
        .specCurveFigure(
            pCurve, .specCurveStagePanel(robObj, td$pipesOrd, fo), heads
        )
    } else {
        .specCurveAlone(pCurve, robObj, td, heads)
    }
    .finishFigure(p, fo, "robustness")
}

.prepareRobVolcanoDf <- function(robObj) {
    if (!identical(robObj$analysis, "contrast")) {
        .mastroAbort(
            c(
                "`plotRobustnessVolcano()` needs `analysis = \"contrast\"`.",
                "i" = paste(
                    "For `analysis = \"anova\"`, use `plotSpecCurve()`,",
                    "`plotRobustnessHeatmap()`, `plotPipelineOverlap()` or",
                    "`plotStageVariance()`."
                )
            ),
            class = "mastro_error_input"
        )
    }
    fs <- robObj$featureSummary
    ok <- fs$status == "ok" &
        is.finite(fs$medianEffect) & is.finite(fs$pcPValue)
    df <- fs[ok, , drop = FALSE]
    df$negLog10PC <- -log10(pmax(df$pcPValue, 1e-300))
    df$clsLabel <- factor(
        .robustnessClassLabels[df$classification],
        levels = unname(.robustnessClassLabels)
    )
    df
}

.volcanoEffectLabel <- function(robObj) {
    scaleTxt <- if (is.null(robObj$effectScale) || is.na(robObj$effectScale)) {
        ""
    } else {
        sprintf(", %s scale", robObj$effectScale)
    }
    sprintf(
        "Median %s%s (%s - %s) over %d of %d pipelines [bars: min..max]",
        robObj$effectColumn, scaleTxt, robObj$contrast[1L],
        robObj$contrast[2L], robObj$nCommensuratePipelines,
        length(robObj$okPipelines)
    )
}

## The four consensus classes in their fixed order. They are states of a
## feature across the pipelines, not groups: the first three take palette
## colors by position (or `colors`, named by class); "Non-significant"
## takes the reserved light gray of de-emphasized marks.
.consensusAppearance <- function(fo) {
    cls <- unname(.robustnessClassLabels)
    fills <- c(
        .groupColors(cls[seq_len(3L)], fo$spec$palette, fo$opts$colors),
        stats::setNames(.reservedColors[["notSignificant"]], cls[4L])
    )
    list(fill = fills, shape = .robustnessClassShapes[cls])
}

## Range bars and points of the robustness volcano: the de-emphasized
## points first, with their darker gray edge, then the other classes; one
## legend for fill and shape, listing the classes drawn in class order.
.robVolcanoMarks <- function(df, fo, showRange) {
    app <- .consensusAppearance(fo)
    isNs <- function(d) d[d$clsLabel == "Non-significant", , drop = FALSE]
    isCls <- function(d) d[d$clsLabel != "Non-significant", , drop = FALSE]
    byClass <- ggplot2::aes(fill = .data$clsLabel, shape = .data$clsLabel)
    drawn <- intersect(levels(df$clsLabel), as.character(df$clsLabel))
    list(
        if (showRange) {
            ggplot2::geom_errorbar(
                ggplot2::aes(
                    xmin = .data$minEffect, xmax = .data$maxEffect,
                    colour = .data$clsLabel
                ),
                orientation = "y", width = 0, alpha = 0.35,
                linewidth = fo$sizes$line, show.legend = FALSE
            )
        },
        .geomPoints(fo, byClass, isNs, shape = NULL, quiet = "notSignificant"),
        .geomPoints(fo, byClass, isCls, shape = NULL),
        .scaleGroupColors(
            app$fill, name = "Consensus", breaks = drawn, limits = drawn
        ),
        ggplot2::scale_shape_manual(
            values = app$shape, name = "Consensus", breaks = drawn,
            limits = drawn
        )
    )
}

.volcanoEffectNote <- function(robObj) {
    scaleTxt <- if (is.null(robObj$effectScale) || is.na(robObj$effectScale)) {
        ""
    } else {
        sprintf("%s scale; ", robObj$effectScale)
    }
    sprintf(
        "Effect: %sover %d of %d pipelines; bars: min..max",
        scaleTxt, robObj$nCommensuratePipelines, length(robObj$okPipelines)
    )
}

.robVolcanoLabels <- function(robObj, df, fo = NULL) {
    failTxt <- .failedPipelineCount(robObj)
    st <- robObj$featureSummary$status
    nZero <- sum(st == "noMeasuredGroup", na.rm = TRUE)
    nOne <- sum(st == "insufficientMeasuredSupport", na.rm = TRUE)
    nLow <- nZero + nOne
    noMeasTxt <- if (nLow == 0L) {
        ""
    } else if (nOne == 0L) {
        sprintf(" | %d unassessable (0 measured in a group)", nZero)
    } else {
        sprintf(" | %d unassessable (< 2 measured in a group)", nLow)
    }
    agrTxt <- .rankAgreementText(robObj)
    subTxt <- if (is.null(failTxt)) {
        sprintf(
            "%d pipelines%s | %d robust, %d Janus%s",
            length(robObj$okPipelines),
            if (nzchar(agrTxt)) sprintf(" (%s)", agrTxt) else "",
            sum(df$classification == "robust"),
            sum(df$classification == "janus"),
            noMeasTxt
        )
    } else {
        sprintf(
            "%s%s | %d robust, %d Janus%s",
            failTxt, if (nzchar(agrTxt)) paste0(" | ", agrTxt) else "",
            sum(df$classification == "robust"),
            sum(df$classification == "janus"),
            noMeasTxt
        )
    }
    narrow <- !is.null(fo) && isTRUE(fo$spec$width <= 115)
    capTxt <- if (narrow) .volcanoEffectNote(robObj) else NULL
    ggplot2::labs(
        title = sprintf(
            "Vibration-of-effects volcano: %s vs %s",
            robObj$contrast[1L], robObj$contrast[2L]
        ),
        subtitle = subTxt,
        caption = capTxt,
        x = .volcanoEffectLabel(robObj),
        y = sprintf(
            "-log10 partial-conjunction p (>= %.0f%% pipelines)",
            100 * robObj$minProp
        )
    )
}

.robVolcanoCountLabels <- function(df, robObj) {
    robust <- df$medianEffect[df$classification == "robust"]
    num <- robObj$contrast[1L]
    c(
        sprintf("%d robust\nlower in %s", sum(robust < 0), num),
        sprintf("%d robust\nhigher in %s", sum(robust > 0), num)
    )
}

## How many robust features are higher and lower in the numerator group, in
## the top corners: the features classed "robust", split by the sign of their
## median effect across the commensurate pipelines, both counts in the color
## of the "Robust" class. Counted from the stored summary; nothing is tested
## here.
.robVolcanoCountLayers <- function(df, robObj, fo) {
    colour <- .consensusAppearance(fo)$fill[["Robust"]]
    .cornerCounts(fo, .robVolcanoCountLabels(df, robObj), c(colour, colour))
}

#' Vibration-of-effects volcano of a stored multiverse
#'
#' Draws, for every estimable feature of a stored two-group
#' `assessRobustness()` result, its median effect across commensurate
#' pipelines against its partial-conjunction p-value (significant in at
#' least `minProp` of pipelines), without re-running any pipeline.
#' Points are colored and shaped by consensus class (Patel et al. 2015); a
#' horizontal bar shows each feature's effect range across pipelines. The
#' strongest features are labeled, and the top corners print how many robust
#' features are lower and higher in the numerator group (the features classed
#' "robust", by the sign of their median effect).
#' In the house styles the counts stand in pills; when all requested feature
#' names fit cleanly, house styles place them clear of the points, and when
#' names do not fit (for example narrow columns or long feature identifiers),
#' features are marked with bold numbers and a wrapped key below the panel
#' (see `figureOptions`).
#'
#' Defaults of this plot: a square panel (`aspect = 1`), legend below the
#' panel, opaque points, and range bars at 0.35 opacity. The consensus
#' classes are states, not groups: "Robust", "Pipeline-sensitive" and "Janus
#' reversal" take the first three palette colors in that order (or
#' `colors`, named by class), "Non-significant" the light gray of
#' de-emphasized marks. Each class has its own point shape.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `mastroRobustness`
#'     entry in `results(x)` (`"robustness"` by default). `NULL` selects the
#'     first stored `mastroRobustness` result.
#' @param showRange Logical scalar (`TRUE` by default): draw horizontal
#'     `[minEffect, maxEffect]` vibration bars.
#' @param labels Which features are labeled: a number (how many of the
#'     colored features, those not "Non-significant", with the smallest
#'     partial-conjunction p-values; `10` by default, `0` for none) or a
#'     character vector of feature names. Names are drawn directly when all
#'     fit cleanly with `ggrepel` (otherwise bold numbers with a wrapped key
#'     below the panel, or non-overlapping plain numbers with a key when
#'     `ggrepel` is absent; see `figureOptions`).
#' @param highlight Optional character vector of feature names, ringed in
#'     black on top of their points.
#' @param counts Logical scalar (`TRUE` by default): print how many robust
#'     features are lower and higher in the numerator group.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     estimable feature: the stored feature summary with `negLog10PC` and
#'     the class label `clsLabel`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `assessRobustness()` result of
#'   a two-group contrast (`analysis = "contrast"`). Labels are placed by
#'   `ggrepel` when it is installed (`Suggests`).
#' - The result comes from at least two distinct analyses (otherwise
#'   robustness was not assessed, `results(x, name)$notAssessed`, and the plot
#'   refuses it).
#'
#' @references
#' Patel CJ, Burford B, Ioannidis JPA (2015) Assessment of vibration of effects
#' due to model specification can demonstrate the instability of observational
#' associations. *J Clin Epidemiol* 68(9):1046-1058.
#' \doi{10.1016/j.jclinepi.2015.05.029}
#'
#' @family robustness
#' @seealso `assessRobustness()`, `plotSpecCurve()`,
#'     `plotRobustnessHeatmap()`, `plotVolcano()`, `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- assessRobustness(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch",
#'     normalization = c("pqn", "median"),
#'     transformation = c("log", "cubeRoot"),
#'     verbose = FALSE
#' )
#' plotRobustnessVolcano(ex, labels = 5)
plotRobustnessVolcano <- function(
    x, name = "robustness", showRange = TRUE,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    labels = 10L, highlight = NULL, counts = TRUE
) {
    fo <- .figureOptions(environment())
    .checkFlag(showRange, "showRange")
    .checkFlag(counts, "counts")
    x <- .asMastro(x, requireRecord = TRUE)
    robObj <- .refuseNotAssessed(.resolveStoredRobustness(x, name))
    df <- .prepareRobVolcanoDf(robObj)
    colored <- df[df$classification != "nonSignificant", , drop = FALSE]
    ranked <- rownames(colored)[order(colored$pcPValue)]
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data$medianEffect, y = .data$negLog10PC)
    ) +
        .thresholdLayers(
            fo, v = 0, ymax = .countCeiling(fo, df$negLog10PC, counts)
        ) +
        .robVolcanoMarks(df, fo, showRange) +
        .robVolcanoLabels(robObj, df, fo)
    p <- .addFeatureMarks(
        p,
        .featureMarkLayers(
            df, c("medianEffect", "negLog10PC"), ranked, fo, labels, highlight,
            underCounts = counts, inward = TRUE, rise = 0,
            scatterAvoid = list(
                v = 0, yExpand = c(0.03, 0.20),
                xExtra = if (isTRUE(showRange)) {
                    c(df$minEffect, df$maxEffect)
                }
            )
        )
    )
    stackedCounts <- FALSE
    if (counts) {
        stackedCounts <- .countsWouldTouch(
            fo, .robVolcanoCountLabels(df, robObj)
        )
        ## Room above the points for the two lines of each count; the
        ## finisher fits it to the height of the panel.
        p <- p + ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0.03, 0.2))
        ) + .robVolcanoCountLayers(df, robObj, fo)
    }
    .finishFigure(
        p, fo, "robustness",
        defaults = list(
            aspect = 1,
            headroom = if (counts) {
                .countHeadroom(fo, 2, stacked = stackedCounts)
            }
        )
    )
}

.buildHeatmapLongDf <- function(robObj, topIds, alphaUse) {
    isCon <- identical(robObj$analysis, "contrast")
    qSub <- robObj$matrices$adjPValue[topIds, , drop = FALSE]
    sSub <- robObj$matrices$statistic[topIds, , drop = FALSE]
    mag <- pmin(-log10(pmax(qSub, 1e-300)), 10)
    scoreMat <- if (isCon) sign(sSub) * mag else mag
    pipes <- colnames(qSub)
    grid <- expand.grid(
        feature = topIds, pipeline = pipes,
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    grid$score <- as.vector(scoreMat)
    qVec <- as.vector(qSub)
    grid$sigMark <- ifelse(!is.na(qVec) & qVec < alphaUse, "*", "")
    grid$feature <- factor(grid$feature, levels = rev(topIds))
    grid$pipeline <- factor(grid$pipeline, levels = pipes)
    grid
}

## The `topN` estimable features with the strongest consensus: weighted
## share of pipelines significant, then partial-conjunction p, then median
## rank.
.heatmapFeatures <- function(robObj, topN) {
    fs <- robObj$featureSummary
    ok <- which(fs$status == "ok" & is.finite(fs$pcPValue))
    if (length(ok) == 0L) {
        .mastroAbort(
            "No estimable features to show in `plotRobustnessHeatmap()`.",
            class = "mastro_error_requirement"
        )
    }
    scoreUse <- if (isTRUE(robObj$useWeights)) {
        fs$weightedPropSig[ok]
    } else {
        fs$propSig[ok]
    }
    ord <- order(-scoreUse, fs$pcPValue[ok], fs$medianRank[ok])
    rownames(fs)[ok[ord[seq_len(min(as.integer(topN), length(ok)))]]]
}

.squishToRange <- function(x, range) {
    pmin(pmax(x, range[1L]), range[2L])
}

## Signed -log10(q) of a contrast on the signed scale (plum, near-white,
## teal) with fixed symmetric limits so all-capped tiles keep their full
## saturated color; -log10(q) of an omnibus test in the color map of
## ordered values on [0, 10].
.heatmapFill <- function(isContrast, fo) {
    if (isContrast) {
        sc <- .signedScaleColors
        return(ggplot2::scale_fill_gradient2(
            low = sc[["low"]], mid = sc[["mid"]], high = sc[["high"]],
            midpoint = 0, limits = c(-10, 10),
            breaks = c(-10, -5, 0, 5, 10), oob = .squishToRange,
            name = "Signed -log10(q) (cap +/-10)", guide = .colorBar()
        ))
    }
    .scaleOrdered(
        fo, limits = c(0, 10), breaks = c(0, 2.5, 5, 7.5, 10),
        oob = .squishToRange, name = "-log10(q) (cap 10)", guide = .colorBar()
    )
}

## The width of the disc of a cell, as a share of its cell, where the
## style draws discs: from 0.56 for a q-value of 1 to 0.92 at the cap of
## the scale (-log10(q) of 10), whatever the sign; no disc for a cell
## without a q-value.
.heatmapDiscShare <- function(score) {
    share <- 0.56 + 0.36 * pmin(abs(score), 10) / 10
    share[is.na(share)] <- 0
    share
}

## What the asterisks mean, or, when every cell passes and none is drawn,
## that every cell passes. The cutoff is printed with its significant
## digits (`%g`: 0.05, 1e-04 as 0.0001), never rounded to "0.00".
.heatmapSubtitle <- function(robObj, grid, alphaUse) {
    base <- if (all(grid$sigMark == "*")) {
        sprintf(
            "Every feature shown has %s < %g in every pipeline",
            robObj$adjustMethod, alphaUse
        )
    } else {
        sprintf(
            "Asterisk (*) marks %s < %g within that pipeline",
            robObj$adjustMethod, alphaUse
        )
    }
    failTxt <- .failedPipelineCount(robObj)
    if (is.null(failTxt)) base else sprintf("%s | %s", base, failTxt)
}

#' Significance of the top features in every pipeline of a stored multiverse
#'
#' Draws, for the features with the strongest cross-pipeline consensus of a
#' stored `assessRobustness()` result, each pipeline's adjusted p-value as
#' `-log10(q)` (capped at 10), without re-running any pipeline. For a
#' two-group contrast, values are signed by the direction of the effect. An
#' asterisk marks the cells below `alpha`.
#'
#' Defaults of this plot: a free panel shape; the color bar below the
#' panel. A contrast takes the signed scale, from plum (negative: lower in
#' the numerator group) through near-white to teal (positive). An omnibus
#' test takes plasma (viridis with `palette = "viridis"`). When every cell
#' is below `alpha`, no asterisk is drawn and the subtitle says so once.
#' Asterisks are drawn in dark charcoal or white, whichever reads better on
#' their tile. `colors` and the other palettes have no effect (a continuous
#' scale).
#' `"mastro"` draws the tiles as separate cards and `"ring"` as discs whose
#' size repeats the strength of the q-value, whatever its sign (see
#' `figureOptions`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `mastroRobustness`
#'     entry in `results(x)` (`"robustness"` by default). `NULL` selects the
#'     first stored `mastroRobustness` result.
#' @param topN One whole number of at least 1: how many features are shown,
#'     those with the strongest consensus (`20L` by default, or `12L` when the
#'     spec height is below 85 mm without an explicit `height`).
#' @param alpha Optional cutoff for the adjusted p-values marked with an
#'     asterisk, one number strictly between 0 and 1 (`NULL` uses the
#'     `alpha` stored with the result).
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     feature and pipeline with `feature` and `pipeline` as factors in
#'     plotting order: the plotted score in `score`, the mark in `sigMark`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `assessRobustness()` result.
#' - The result comes from at least two distinct analyses (otherwise
#'   robustness was not assessed, `results(x, name)$notAssessed`, and the plot
#'   refuses it).
#'
#' @family robustness
#' @seealso `assessRobustness()`, `plotRobustnessVolcano()`,
#'     `plotSpecCurve()`, `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- assessRobustness(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch",
#'     normalization = c("pqn", "median"),
#'     transformation = c("log", "cubeRoot"),
#'     verbose = FALSE
#' )
#' plotRobustnessHeatmap(ex, topN = 10L)
plotRobustnessHeatmap <- function(
    x, name = "robustness", topN = 20L, alpha = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    .checkPlotAlpha(alpha)
    if (missing(topN) && fo$spec$height < 85 &&
            !isTRUE(attr(fo$spec, "heightExplicit"))) {
        topN <- 12L
    }
    topN <- .checkTopN(topN)
    x <- .asMastro(x, requireRecord = TRUE)
    robObj <- .refuseNotAssessed(.resolveStoredRobustness(x, name))
    alphaUse <- if (is.null(alpha)) robObj$alpha else alpha
    grid <- .buildHeatmapLongDf(
        robObj, .heatmapFeatures(robObj, topN), alphaUse
    )
    fill <- .heatmapFill(identical(robObj$analysis, "contrast"), fo)
    marked <- !all(grid$sigMark == "*")
    marks <- if (marked) {
        .tileTextLayer(fo, .data$sigMark, .inkOnScale(.data$score, fill))
    }
    p <- ggplot2::ggplot(
        grid,
        ggplot2::aes(x = .data$pipeline, y = .data$feature, fill = .data$score)
    ) +
        .heatCells(
            fo, share = .heatmapDiscShare(.data$score), gap = c(0.88, 0.84),
            text = marked
        ) +
        marks + fill +
        ggplot2::labs(
            title = sprintf(
                "Cross-pipeline stability heatmap (top %d features)",
                nlevels(grid$feature)
            ),
            subtitle = .heatmapSubtitle(robObj, grid, alphaUse),
            x = "Candidate pipeline", y = NULL
        ) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
        )
    .finishFigure(p, fo, "robustness")
}

## The stored Jaccard matrix, one row per pair of pipelines, column by
## column; the first pipeline at the top of the y axis. Text color drawn is
## computed from each tile's fill (.inkOnScale()).
.overlapData <- function(robObj) {
    jMat <- robObj$jaccardMatrix
    pipes <- colnames(jMat)
    grid <- expand.grid(
        pipeA = pipes, pipeB = pipes,
        KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
    )
    grid$jaccard <- as.vector(jMat)
    grid$label <- sprintf("%.2f", grid$jaccard)
    grid$pipeA <- factor(grid$pipeA, levels = pipes)
    grid$pipeB <- factor(grid$pipeB, levels = rev(pipes))
    offDiag <- jMat[upper.tri(jMat)]
    medJac <- if (length(offDiag) > 0L) stats::median(offDiag) else 1
    list(grid = grid, pipes = pipes, medJac = medJac)
}

## Each pipeline's stored number of discoveries (`pipelineTable`, at the
## stored alpha), by pipeline: the axis labels read "P01 (22)".
.overlapCounts <- function(robObj, pipes) {
    pTbl <- robObj$pipelineTable
    stats::setNames(pTbl$nSignificant[match(pipes, pTbl$pipeline)], pipes)
}

## The subtitle: the number of pipelines, the median rank correlation of
## their statistics and the median pairwise index, as stored. When
## pipelines found nothing it says how many: the stored index of two empty
## sets is 1, which says nothing about agreement.
.overlapSubtitle <- function(robObj, od, nSig) {
    failTxt <- .failedPipelineCount(robObj)
    agrTxt <- .rankAgreementText(robObj)
    agrTxt <- if (nzchar(agrTxt)) paste0(" | ", agrTxt) else ""
    txt <- if (is.null(failTxt)) {
        sprintf(
            "%d pipelines%s | median pairwise Jaccard = %.2f",
            length(od$pipes), agrTxt, od$medJac
        )
    } else {
        sprintf(
            "%s%s | median pairwise Jaccard = %.2f",
            failTxt, agrTxt, od$medJac
        )
    }
    nEmpty <- sum(nSig == 0L, na.rm = TRUE)
    if (nEmpty == 0L) {
        return(txt)
    }
    sprintf(
        paste(
            "%s | %d of %d pipelines with no discovery (the index of two",
            "empty sets carries no information)"
        ),
        txt, nEmpty, length(nSig)
    )
}

#' Overlap of the discoveries of the pipelines of a stored multiverse
#'
#' Draws the pairwise Jaccard index of significant feature sets across the
#' candidate pipelines of a stored `assessRobustness()` result, without
#' re-running any pipeline. The matrix prints each value on its tile. For a
#' two-group contrast the sets hold the significant features with their
#' direction, so a feature significant in two pipelines with opposite signs
#' counts as a disagreement; for an omnibus test, the significant features.
#' Each pipeline is named with its stored number of discoveries ("P01 (22)").
#' The subtitle gives the number of pipelines, the median rank correlation
#' of their per-feature statistics and the median pairwise index, and says
#' how many pipelines found nothing:
#' the stored index of two empty sets is 1, which says nothing about
#' agreement.
#'
#' Defaults of this plot: square tiles with the color bar below the panel.
#' The axes keep a 1:1 ratio whatever the panel's size (`aspect = FALSE`
#' frees them, and a number sets the panel's shape). Tiles in plasma from 0
#' to 1 (viridis with `palette = "viridis"`); each number in dark charcoal or
#' white, whichever reads better on its tile. `colors` and the other
#' palettes have no effect (a continuous scale). `"mastro"` draws the tiles
#' as separate cards and `"ring"` as discs whose size repeats the index (see
#' `figureOptions`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `mastroRobustness`
#'     entry in `results(x)` (`"robustness"` by default). `NULL` selects the
#'     first stored `mastroRobustness` result.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per pair
#'     of pipelines with `pipeA` and `pipeB` as factors in plotting order.
#'     Values are in the stored `jaccard`; the printed text in `label`.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `assessRobustness()` result.
#' - The result comes from at least two distinct analyses (otherwise
#'   robustness was not assessed, `results(x, name)$notAssessed`, and the plot
#'   refuses it).
#'
#' @family robustness
#' @seealso `assessRobustness()`, `plotRobustnessHeatmap()`,
#'     `plotStageVariance()`, `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- assessRobustness(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch",
#'     normalization = c("pqn", "median"),
#'     transformation = c("log", "cubeRoot"),
#'     verbose = FALSE
#' )
#' plotPipelineOverlap(ex)
plotPipelineOverlap <- function(
    x, name = "robustness",
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    robObj <- .refuseNotAssessed(.resolveStoredRobustness(x, name))
    od <- .overlapData(robObj)
    nSig <- .overlapCounts(robObj, od$pipes)
    named <- stats::setNames(sprintf("%s (%d)", od$pipes, nSig), od$pipes)
    compactX <- length(od$pipes) > 6L && fo$spec$width <= 115
    xLabs <- if (compactX) stats::setNames(od$pipes, od$pipes) else named
    fill <- .scaleOrdered(
        fo, limits = c(0, 1), name = "Jaccard", guide = .colorBar(fo = fo)
    )
    panelPt <- max(fo$spec$width - 28, 30) * 72.27 / 25.4
    tilePt <- panelPt / max(1L, length(od$pipes))
    numPt <- .textWidthPt(
        "0.00", fo$sizes$text * ggplot2::.pt, identical(fo$sizes$face, "bold")
    )
    showNums <- tilePt >= 1.15 * numPt
    ## Square tiles unless the call sets or frees the panel shape.
    tiles <- if (!is.null(fo$opts$aspect)) NULL else ggplot2::coord_fixed()
    txtLayer <- if (showNums) {
        .tileTextLayer(fo, .data$label, .inkOnScale(.data$jaccard, fill))
    }
    capTxt <- if (!showNums) {
        "Tile values omitted at this width; read from color bar."
    }
    p <- ggplot2::ggplot(
        od$grid,
        ggplot2::aes(x = .data$pipeA, y = .data$pipeB, fill = .data$jaccard)
    ) +
        .heatCells(fo, share = 0.56 + 0.36 * .data$jaccard, text = showNums) +
        txtLayer + fill + tiles +
        ggplot2::scale_x_discrete(labels = xLabs) +
        ggplot2::scale_y_discrete(labels = named) +
        ggplot2::labs(
            title = "Pairwise pipeline discovery overlap (Jaccard)",
            subtitle = .overlapSubtitle(robObj, od, nSig),
            caption = capTxt,
            x = NULL, y = NULL
        ) +
        ggplot2::theme(
            axis.text.x = ggplot2::element_text(
                angle = if (compactX) 45 else 30, hjust = 1
            )
        )
    .finishFigure(p, fo, "robustness")
}

.stageVarianceCollinear <- function(robObj) {
    sc <- robObj$stageCollinearity
    if (!is.null(sc) && isTRUE(sc$collinear)) {
        return(sc)
    }
    sv <- robObj$stepVariance
    if (!is.null(sv) && isTRUE(attr(sv, "collinear"))) {
        return(list(
            collinear = TRUE,
            collinearStages = as.character(attr(sv, "collinearStages"))
        ))
    }
    NULL
}

## The stored stage variance table with what the bars show: the residual
## at the bottom of the axis, the varied stages above it by share, and the
## printed share (`lbl`). Non-identifiable collinear stages keep `NA` in
## `eta2Percent` and are labeled `"NA (collinear)"`.
.stageVarianceData <- function(robObj) {
    sv <- robObj$stepVariance
    sc <- .stageVarianceCollinear(robObj)
    noData <- is.null(sv) || nrow(sv) == 0L ||
        (is.null(sc) && all(!is.finite(sv$eta2Percent)))
    if (noData) {
        .mastroAbort(
            c(
                "No varied preprocessing stages for `plotStageVariance()`.",
                "i" = paste(
                    "At least one preprocessing stage must vary across",
                    "candidate pipelines to decompose stage variance."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    df <- sv
    df$isResid <- df$stage == "residualInteraction"
    df$role <- ifelse(df$isResid, "Residual / interaction", "Varied stage")
    ord <- order(df$isResid, -df$eta2Percent, na.last = TRUE)
    df$stage <- factor(df$stage, levels = rev(df$stage[ord]))
    isFin <- is.finite(df$eta2Percent)
    df$lbl <- ifelse(
        isFin, sprintf("%.1f%%", df$eta2Percent),
        ifelse(df$isResid, "NA (0 residual df)", "NA (collinear)")
    )
    df
}

.stageGridDesc <- function(robObj, relabel = NULL) {
    stDf <- robObj$stageDesign[robObj$okPipelines, , drop = FALSE]
    if (is.null(stDf) || ncol(stDf) == 0L) {
        return("")
    }
    counts <- vapply(
        colnames(stDf), function(col) length(unique(stDf[[col]])), integer(1)
    )
    varied <- counts[counts >= 2L]
    if (length(varied) == 0L) {
        return("")
    }
    parts <- sprintf(
        "%d %s", unname(varied),
        tolower(.readerLabel(names(varied), relabel))
    )
    sprintf(" [%s]", paste(parts, collapse = " x "))
}

.stageVarianceSubtitle <- function(robObj, relabel = NULL) {
    failTxt <- .failedPipelineCount(robObj)
    gridTxt <- .stageGridDesc(robObj, relabel)
    base <- if (is.null(failTxt)) {
        sprintf(
            paste(
                "Variance explained (eta squared) across %d pipelines%s",
                "(%s via %s)"
            ),
            length(robObj$okPipelines), gridTxt, robObj$analysis, robObj$method
        )
    } else {
        sprintf(
            "Variance explained (eta squared) across %s%s | %s via %s",
            failTxt, gridTxt, robObj$analysis, robObj$method
        )
    }
    sc <- .stageVarianceCollinear(robObj)
    if (is.null(sc) || length(sc$collinearStages) == 0L) {
        return(base)
    }
    sprintf(
        "%s | Collinear stages: %s (NA)",
        base, paste(.readerLabel(sc$collinearStages, relabel), collapse = ", ")
    )
}

#' Variance of a stored multiverse explained by each preprocessing stage
#'
#' Draws, for each preprocessing stage that varies across candidate
#' pipelines of a stored `assessRobustness()` result, the share of
#' cross-pipeline test-statistic variance it explains (marginal Type-II
#' `eta^2`). The residual share left to interactions is also shown, without
#' re-running any pipeline. When custom pipelines vary two or more stages in
#' lockstep (collinear stages), non-identifiable stage shares are labeled
#' `"NA (collinear)"` and noted in the subtitle rather than plotted as 0%.
#' When a multi-stage design leaves zero residual degrees of freedom,
#' `residualInteraction` is reported as `NA` and labeled
#' `"NA (0 residual df)"`.
#'
#' Defaults of this plot: a free panel shape; legend below the panel. The
#' bars of the varied stages take the first color of the palette, or of
#' `colors` (`c("Varied stage" = ...)`); the residual takes the light gray
#' of de-emphasized marks. `"mastro"` draws the bars as lollipops, with
#' each share printed past its dot, and `"ring"` with a rounded end that
#' holds the share (see `figureOptions`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `mastroRobustness`
#'     entry in `results(x)` (`"robustness"` by default). `NULL` selects the
#'     first stored `mastroRobustness` result.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored stage
#'     table (`stage` as a factor in plotting order, `nLevels`, `eta2Percent`,
#'     `isResid`, `role`, and the printed share `lbl`).
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `assessRobustness()` result
#'   whose candidate pipelines vary at least one preprocessing stage.
#'
#' @family robustness
#' @seealso `assessRobustness()`, `plotSpecCurve()`, `plotPipelineOverlap()`,
#'     `figureOptions`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- assessRobustness(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch",
#'     normalization = c("pqn", "median"),
#'     transformation = c("log", "cubeRoot"),
#'     verbose = FALSE
#' )
#' plotStageVariance(ex)
plotStageVariance <- function(
    x, name = "robustness",
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = TRUE)
    robObj <- .resolveStoredRobustness(x, name)
    df <- .stageVarianceData(robObj)
    fills <- c(
        .groupColors("Varied stage", fo$spec$palette, fo$opts$colors),
        "Residual / interaction" = .reservedColors[["notSignificant"]]
    )
    finMask <- is.finite(df$eta2Percent)
    hasFin <- any(finMask)
    hasNa <- any(!finMask)
    finDf <- if (hasNa) df[finMask, , drop = FALSE] else NULL
    finLbls <- if (hasNa) df$lbl[finMask] else df$lbl
    xMax <- if (hasFin) max(df$eta2Percent[finMask]) * 1.18 + 2 else 100
    barLayers <- if (hasFin) {
        list(
            .seriesBars(
                fo, ggplot2::aes(fill = .data$role), width = 0.65, alpha = 0.9,
                along = "x", label = ggplot2::aes(label = .data$lbl),
                data = finDf
            ),
            .seriesBarText(
                fo, ggplot2::aes(label = .data$lbl), finLbls, data = finDf
            ),
            .scaleGroupColors(
                fills, aesthetics = "fill", name = NULL, breaks = names(fills)
            )
        )
    }
    naLayer <- if (hasNa) {
        ggplot2::geom_text(
            data = df[!finMask, , drop = FALSE],
            mapping = ggplot2::aes(x = 0, y = .data$stage, label = .data$lbl),
            hjust = -0.1, size = fo$sizes$text, fontface = "italic",
            colour = .reservedColors[["ink"]], inherit.aes = FALSE
        )
    }
    yScale <- ggplot2::scale_y_discrete(
        drop = !hasNa, labels = .labelFn(fo$opts$relabel)
    )
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data$eta2Percent, y = .data$stage)
    ) +
        barLayers + naLayer + yScale +
        ggplot2::scale_x_continuous(
            limits = c(0, xMax), expand = c(0, 0)
        ) +
        ggplot2::labs(
            title = "Preprocessing stage variance attribution",
            subtitle = .stageVarianceSubtitle(robObj, fo$opts$relabel),
            x = "Share of cross-pipeline statistic variance (%)", y = NULL
        )
    .finishFigure(p, fo, "robustness")
}
