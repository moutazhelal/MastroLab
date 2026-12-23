#' @include assessPipelines.R
#' @include figureHelpers.R
NULL

## Accessible ggplot2 assessment figures drawn strictly from stored
## `mastroAssessment` objects.
## One function per plot: plotAssessmentSummary(),
## plotAssessmentDifferences(), plotAssessmentRLE(), plotAssessmentRSD(),
## plotMeanSD(), plotSymmetry(), plotDisagreement().

## The states of a candidate, in the order they take the palette's colors:
## they are states of a method, not groups of samples. "Passing" (the gate of
## an unranked step) is the unranked counterpart of "Top group" and takes its
## color; "Other" takes the reserved gray of de-emphasized marks. Shapes are
## fillable (21 to 25), so the point edge of every style applies.
.candidateStates <- c(
    "Suggested", "Top group", "Reference / labels", "Passing", "Other"
)
.candidateShapes <- c(
    "Suggested" = 24L, "Top group" = 21L, "Reference / labels" = 22L,
    "Passing" = 21L, "Other" = 21L
)
.candidateJournalShapes <- c(
    "Suggested" = 24L, "Top group" = 23L, "Reference / labels" = 22L,
    "Passing" = 23L, "Other" = 21L
)

## The fill of each candidate state: the palette's first three colors for
## the suggested method, the top group and the references, in that order
## (or the user's unnamed `colors`), then the user's named `colors` on top
## of any state.
.candidateStateColors <- function(fo) {
    user <- fo$opts$colors
    named <- !is.null(names(user))
    gc <- .groupColors(
        utils::head(.candidateStates, 3L), fo$spec$palette, if (!named) user
    )
    fills <- c(
        gc, Passing = gc[["Top group"]],
        Other = .reservedColors[["notSignificant"]]
    )
    if (named) {
        .checkClassNames(names(user), names(fills), "states of a candidate")
        fills[names(user)] <- unname(user)
    }
    fills
}

## The points of the candidates, by state: "Other" first, with the gray edge
## of de-emphasized points, then the others on top; fill and shape share one
## legend. Both layers subset the plot's data, so plotData() returns it whole.
.candidatePointLayers <- function(
    fo, cols, name, sizeScale, aesthetics = "fill"
) {
    isOther <- function(d) d[d$role == "Other", , drop = FALSE]
    isShown <- function(d) d[d$role != "Other", , drop = FALSE]
    byRole <- ggplot2::aes(fill = .data$role, shape = .data$role)
    list(
        .geomPoints(
            fo, byRole, data = isOther, shape = NULL, sizeScale = sizeScale,
            quiet = "notSignificant"
        ),
        .geomPoints(
            fo, byRole, data = isShown, shape = NULL, sizeScale = sizeScale
        ),
        .scaleGroupColors(
            cols, aesthetics = aesthetics, name = name, breaks = names(cols)
        ),
        ggplot2::scale_shape_manual(
            values = if (identical(fo$spec$style, "journal")) {
                .candidateJournalShapes
            } else {
                .candidateShapes
            },
            name = name, breaks = names(cols)
        )
    )
}

.classifyCandidateRole <- function(tbl, suggestedId, ranked) {
    n <- nrow(tbl)
    out <- rep("Other", n)
    notSugg <- if ("suggestable" %in% names(tbl)) {
        !is.na(tbl$suggestable) & !as.logical(tbl$suggestable)
    } else {
        rep(FALSE, n)
    }
    isRef <- tbl$usesLabels | tbl$baselineOnly | notSugg
    out[isRef] <- "Reference / labels"
    if (isTRUE(ranked)) {
        out[tbl$inTopGroup & !isRef] <- "Top group"
        if (!is.na(suggestedId)) {
            out[tbl$candidate == suggestedId] <- "Suggested"
        }
    } else {
        hasGate <- "passing" %in% names(tbl)
        passing <- if (hasGate) tbl$passing else tbl$inTopGroup
        out[passing & !isRef] <- "Passing"
    }
    out
}

## Row order of an unranked step: the method catalog's (registry) order,
## so that no criterion is presented as a ranking. Pipelines keep the
## order they were given in.
.catalogOrder <- function(df, step) {
    if (identical(step, "pipelines") || !"method" %in% names(df)) {
        return(seq_len(nrow(df)))
    }
    ids <- vapply(.registryEntries(step), `[[`, character(1), "id")
    order(match(df$method, ids), seq_len(nrow(df)), na.last = TRUE)
}

.rankedSummaryData <- function(assessObj) {
    tbl <- assessObj$table
    ok <- tbl$status == "ok" & is.finite(tbl$primaryScore)
    df <- tbl[ok, , drop = FALSE]
    if (nrow(df) == 0L) {
        .mastroAbort(
            "No finite candidate scores available to plot.",
            class = "mastro_error_requirement"
        )
    }
    df$role <- .classifyCandidateRole(df, assessObj$suggested, TRUE)
    df$displayLabel <- sprintf("%s (T%d)", df$candidate, df$complexity)
    ord <- order(df$primaryScore, decreasing = TRUE)
    df$displayLabel <- factor(df$displayLabel, levels = df$displayLabel[ord])
    df
}

## Points of the candidates of a summary, one row each, by state.
.candidateSummaryPlot <- function(df, mapping, fo, legendName) {
    ggplot2::ggplot(df, mapping) +
        .candidatePointLayers(
            fo, .candidateStateColors(fo), legendName, sizeScale = 1.45
        )
}

.rankedSummaryPlot <- function(assessObj, fo) {
    df <- .rankedSummaryData(assessObj)
    rel <- fo$opts$relabel
    isStaged <- isTRUE(assessObj$diagnostics$stagedCriteria$applied)
    isWb <- .isWithinBatchDriftAssessment(assessObj)
    xLab <- if (isStaged) {
        paste(
            .readerMetricLabel("measuredFactorAgreement", relabel = rel),
            "(stage 2 after QC RSD)"
        )
    } else {
        .readerMetricLabel(
            assessObj$primaryCriterion, assessObj$primaryUnit,
            relabel = rel, withinBatch = isWb
        )
    }
    stepLbl <- .readerLabel(assessObj$step, rel)
    .candidateSummaryPlot(
        df, ggplot2::aes(x = .data$primaryScore, y = .data$displayLabel), fo,
        "Selection status"
    ) +
        ggplot2::labs(
            title = sprintf("Assessment summary: %s", stepLbl),
            subtitle = assessObj$summary,
            x = xLab,
            y = "Candidate (complexity tier)"
        )
}

## The diagnostic drawn on the x axis of an unranked summary: the first
## column of this list that holds a finite value (for imputation, the stored
## masked-value error; for the transformation, its decile SD CV).
.pickUnrankedMetricColumn <- function(tbl) {
    candidates <- c(
        "heldOutRmsRSD", "studyRLEOffset", "qcRSD", "decileSDCV",
        "studySkewness", "trainingQCRSD", "batchR2", "medianFeatureLog2RMSE"
    )
    for (col in candidates) {
        if (col %in% colnames(tbl) && any(is.finite(tbl[[col]]))) {
            return(col)
        }
    }
    NULL
}

.scalingTradeoffData <- function(assessObj) {
    tbl <- assessObj$table
    ok <- tbl$status == "ok" &
        is.finite(tbl$pc12VarPct) & is.finite(tbl$loadingGini)
    df <- tbl[ok, , drop = FALSE]
    if (nrow(df) == 0L) {
        .mastroAbort(
            "No scaling diagnostics available to plot.",
            class = "mastro_error_requirement"
        )
    }
    df
}

## The scaling trade-off: one point per candidate, in one color (the
## palette's first or the user's), each named next to its point.
.scalingTradeoffPlot <- function(assessObj, fo) {
    df <- .scalingTradeoffData(assessObj)
    fill <- .groupColors("candidates", fo$spec$palette, fo$opts$colors)
    xy <- ggplot2::aes(x = .data$loadingGini, y = .data$pc12VarPct)
    ggplot2::ggplot(df, xy) +
        .geomPoints(fo, sizeScale = 1.45, fill = fill[[1L]]) +
        .featureLabelLayer(
            df,
            ggplot2::aes(
                x = .data$loadingGini, y = .data$pc12VarPct,
                label = .data$candidate
            ),
            fo
        ) +
        ggplot2::labs(
            title = "Scaling trade-off (unranked)",
            subtitle = paste(
                "Higher Gini concentrates PC1 on abundant features;",
                "lower Gini equalizes weights"
            ),
            x = paste(
                "PC1 loading Gini concentration",
                "(0 = equal, 1 = single feature)"
            ),
            y = "Variance explained by PC1 + PC2 (%)"
        )
}

.unrankedSummaryData <- function(assessObj) {
    tbl <- assessObj$table
    metricCol <- .pickUnrankedMetricColumn(tbl)
    if (is.null(metricCol)) {
        .mastroAbort(
            "No finite secondary diagnostic available for summary plot.",
            class = "mastro_error_requirement"
        )
    }
    ok <- tbl$status == "ok" & is.finite(tbl[[metricCol]])
    df <- tbl[ok, , drop = FALSE]
    df$metricValue <- df[[metricCol]]
    df$metricColumn <- metricCol
    df$role <- .classifyCandidateRole(df, NA_character_, FALSE)
    df$displayLabel <- sprintf("%s (T%d)", df$candidate, df$complexity)
    ord <- rev(.catalogOrder(df, assessObj$step))
    df$displayLabel <- factor(df$displayLabel, levels = df$displayLabel[ord])
    list(df = df, metricCol = metricCol)
}

.unrankedSummaryPlot <- function(assessObj, fo) {
    ud <- .unrankedSummaryData(assessObj)
    rel <- fo$opts$relabel
    isWbCol <- isTRUE(assessObj$diagnostics$withinBatchRSD) &&
        ud$metricCol %in% c("heldOutRmsRSD", "heldOutMedianRSD")
    metLbl <- .readerMetricLabel(
        ud$metricCol, relabel = rel, withinBatch = isWbCol
    )
    xLab <- sprintf("%s (diagnostic only -- does not rank)", metLbl)
    stepLbl <- .readerLabel(assessObj$step, rel)
    .candidateSummaryPlot(
        ud$df, ggplot2::aes(x = .data$metricValue, y = .data$displayLabel),
        fo, "Status"
    ) +
        ggplot2::labs(
            title = sprintf("Diagnostic summary: %s (unranked)", stepLbl),
            subtitle = assessObj$summary,
            x = xLab,
            y = "Candidate (complexity tier)"
        )
}

#' Summary of a method assessment: each candidate's stored criterion
#'
#' Draws the stored result of a method assessment, one point per candidate,
#' without re-running any candidate. The plot follows what the assessment
#' stored.
#'
#' - A ranked assessment plots each candidate's primary criterion, best on
#'   top, colored by state. States are the suggested method, the rest of
#'   the top group, candidates excluded from ranking (group labels or
#'   baseline only), and the others.
#' - An unranked assessment plots a stored diagnostic in catalog order
#'   with the stored reason as subtitle. The diagnostic is masked-value
#'   error for imputation, decile SD CV for transformation, and held-out QC
#'   RSD for the batch check.
#' - A scaling assessment (always unranked) plots the trade-off between the
#'   concentration of the first component's loadings and the variance
#'   explained by the first two components. Each candidate is named next to
#'   its point.
#'
#' Defaults of this plot: a free panel shape, opaque points, and the legend
#' below the panel (none when every candidate is in one state, and none for
#' the scaling trade-off, whose points are named). The states take the
#' palette's first three colors in the order suggested, top group,
#' reference ("Passing", the gate of an unranked step, takes the top
#' group's color); "Other" takes the reserved light gray. The title and
#' subtitle are wrapped to the width of the figure.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param x A `MastroExperiment` or `SummarizedExperiment` holding a stored
#'     assessment, or a `mastroAssessment` object.
#' @param result Optional character string naming a stored assessment in
#'     `results(x)`. `NULL` (default): the newest assessment on `x`.
#' @param colors Colors of the candidate states: a vector named by state
#'     or an unnamed vector for the first three in order (`"Suggested"`,
#'     `"Top group"`, `"Reference / labels"`). Unranked passing candidates
#'     use `"Passing"` and remaining ones `"Other"`. For the scaling
#'     trade-off, one color for its points. Overrides `palette`.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     candidate drawn: the stored table with its state (`role`) and axis
#'     label (`displayLabel`, a factor in plotting order). For an unranked
#'     step it also includes the diagnostic drawn (`metricValue`,
#'     `metricColumn`).
#'
#' @section What it needs:
#' - A stored assessment on `x` or a `mastroAssessment` object. Supported
#'   producers are `assessStep()`, `assessDrift()`, `assessBatch()`,
#'   `assessNormalization()`, `assessTransformation()`, `assessImputation()`,
#'   `assessScaling()`, and `assessPipelines()`.
#' - Names are placed by `ggrepel` when it is installed (`Suggests`).
#'
#' @references
#' Wiesenfarth M et al. (2021) Methods and open-source toolkit for analyzing
#' and visualizing challenge results. *Sci Rep* 11(1):2369.
#' \doi{10.1038/s41598-021-82017-6}
#'
#' @family assessment
#' @seealso `plotAssessmentDifferences()`, `suggested()`, `assessStep()`,
#'     `reportAssessment()`, `figureOptions`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessTransformation(
#'     exampleData(), candidates = c("none", "sqrt", "log", "glog"),
#'     nBoot = 40L, verbose = FALSE
#' )
#' plotAssessmentSummary(ex)
#' plotAssessmentSummary(ex, style = "journal", legend = "right")
plotAssessmentSummary <- function(
    x, result = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    assessObj <- .extractAssessmentObject(x, result = result)
    p <- if (isTRUE(assessObj$ranked)) {
        .rankedSummaryPlot(assessObj, fo)
    } else if (identical(assessObj$step, "scaling")) {
        .scalingTradeoffPlot(assessObj, fo)
    } else {
        .unrankedSummaryPlot(assessObj, fo)
    }
    .finishFigure(
        p, fo, "assessment",
        defaults = list(legend = .singleClassLegend(p$data$role))
    )
}

## An unranked imputation assessment (the expected outcome under below-limit
## missingness) stores its masked-value scores only: no RLE, RSD or decile
## data, and no intervals that rank. Only the summary can draw it. `what`
## names the plot asked for and `use` the one that works, as the caller
## spells them.
.checkUnrankedImputation <- function(assessObj, what, use) {
    drawable <- !identical(assessObj$step, "imputation") ||
        isTRUE(assessObj$ranked)
    if (drawable) {
        return(invisible(NULL))
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "Can't draw %s: this imputation assessment is unranked.", what
            )),
            "i" = .cliLiteral(assessObj$summary),
            "i" = paste(
                sprintf("Use %s: it draws the stored masked-value", use),
                "error of every candidate as evidence that does not rank."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.differencesData <- function(assessObj) {
    if (!isTRUE(assessObj$ranked)) {
        .mastroAbort(
            c(
                paste(
                    "Difference-interval plot requires a ranked assessment",
                    "(`ranked == TRUE`)."
                ),
                "i" = .cliLiteral(assessObj$summary)
            ),
            class = "mastro_error_requirement"
        )
    }
    tbl <- assessObj$table
    ok <- tbl$status == "ok" & is.finite(tbl$diffFromBest) &
        is.finite(tbl$ciLower) & is.finite(tbl$ciUpper)
    df <- tbl[ok, , drop = FALSE]
    df$role <- .classifyCandidateRole(df, assessObj$suggested, TRUE)
    df$displayLabel <- sprintf("%s (T%d)", df$candidate, df$complexity)
    ord <- order(df$primaryScore, decreasing = TRUE)
    df$displayLabel <- factor(df$displayLabel, levels = df$displayLabel[ord])
    df
}

## Intervals and points of the differences plot, in the color of each
## candidate's state; zero (the best) dotted, the margin dashed in ink: the
## line the intervals are read against.
.differencesBase <- function(df, assessObj, fo) {
    cols <- .candidateStateColors(fo)
    ggplot2::ggplot(
        df, ggplot2::aes(x = .data$diffFromBest, y = .data$displayLabel)
    ) +
        .referenceLines(fo, v = 0, linetype = "dotted") +
        .referenceLines(fo, v = assessObj$marginAbs, read = TRUE) +
        ggplot2::geom_linerange(
            ggplot2::aes(
                xmin = .data$ciLower, xmax = .data$ciUpper,
                colour = .data$role
            ),
            linewidth = fo$sizes$line
        ) +
        .candidatePointLayers(
            fo, cols, "Selection status", sizeScale = 1.35,
            aesthetics = c("colour", "fill")
        )
}

#' Intervals of the differences of each candidate method from the best
#'
#' Draws, for a ranked method assessment, the stored paired-bootstrap
#' difference of each candidate's primary criterion from the best
#' candidate's, with its 95% interval. The dashed line marks the selection
#' rule's margin, without re-running any candidate. Each candidate is colored
#' by its state: the suggested method, the rest of the top group, candidates
#' excluded from ranking (group labels or baseline only) and the others.
#'
#' Defaults of this plot: a free panel shape, opaque points, and the legend
#' below the panel. The states take the palette's first three colors in
#' the order suggested, top group, reference; "Other" takes the reserved
#' light gray.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param x A `MastroExperiment` or `SummarizedExperiment` holding a stored
#'     assessment, or a `mastroAssessment` object.
#' @param result Optional character string naming a stored assessment in
#'     `results(x)`. `NULL` (default): the newest assessment on `x`.
#' @param colors Colors of the candidate states: a vector named by state
#'     (`"Suggested"`, `"Top group"`, `"Reference / labels"`, `"Other"`) or an
#'     unnamed vector for the first three in order. Overrides `palette`.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     candidate with a finite interval: the stored table with its state
#'     (`role`) and the axis label (`displayLabel`, a factor in plotting
#'     order).
#'
#' @section What it needs:
#' - A ranked assessment (`ranked == TRUE`) on `x` or given as a
#'   `mastroAssessment`. Supported step assessments are `assessStep()`,
#'   `assessDrift()`, `assessNormalization()` (with a measured factor), and
#'   `assessImputation()`. `assessPipelines()` is also supported when
#'   ranked. `assessBatch()` and `assessTransformation()` show numbers only
#'   and never rank, so they have no differences to draw.
#'
#' @references
#' Wiesenfarth M et al. (2021) Methods and open-source toolkit for analyzing
#' and visualizing challenge results. *Sci Rep* 11(1):2369.
#' \doi{10.1038/s41598-021-82017-6}
#'
#' @family assessment
#' @seealso `plotAssessmentSummary()`, `suggested()`, `assessStep()`,
#'     `figureOptions`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessDrift(
#'     exampleData()[1:20, ], candidates = c("none", "linear", "loess"),
#'     nBoot = 40L, verbose = FALSE
#' )
#' plotAssessmentDifferences(ex, "assessDrift")
plotAssessmentDifferences <- function(
    x, result = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    assessObj <- .extractAssessmentObject(x, result = result)
    .checkUnrankedImputation(
        assessObj, "`plotAssessmentDifferences()`", "`plotAssessmentSummary()`"
    )
    df <- .differencesData(assessObj)
    nRes <- as.integer(assessObj$nResamples)
    resWord <- if (length(nRes) == 1L && !is.na(nRes) && nRes == 1L) {
        "resample"
    } else {
        "resamples"
    }
    isWb <- .isWithinBatchDriftAssessment(assessObj)
    isStaged <- isTRUE(assessObj$diagnostics$stagedCriteria$applied)
    subPrefix <- if (isWb) {
        "Within-batch held-out QC RSD; "
    } else if (isStaged) {
        "Staged criteria (first QC, then measured factor); "
    } else {
        ""
    }
    rel <- fo$opts$relabel
    xLab <- if (isStaged) {
        sprintf(
            "Difference from best in %s (95%% CI; stage 2)",
            .metricInClause(
                .readerMetricLabel("measuredFactorAgreement", relabel = rel)
            )
        )
    } else {
        sprintf(
            "Difference from best in %s (95%% CI)",
            .metricInClause(.readerMetricLabel(
                assessObj$primaryCriterion, assessObj$primaryUnit,
                relabel = rel, withinBatch = isWb
            ))
        )
    }
    stepLbl <- tolower(.readerLabel(assessObj$step, rel))
    p <- .differencesBase(df, assessObj, fo) +
        ggplot2::labs(
            title = sprintf(
                "Paired bootstrap differences from best (%s)", stepLbl
            ),
            subtitle = sprintf(
                "%s%d %s; dashed line = %d%% margin (%.3g %s)%s",
                subPrefix, nRes, resWord, round(100 * assessObj$margin),
                assessObj$marginAbs, assessObj$primaryUnit,
                .halvesPhrase(assessObj)
            ),
            x = xLab,
            y = "Candidate (complexity tier)"
        )
    .finishFigure(
        p, fo, "assessment",
        defaults = list(legend = .singleClassLegend(df$role))
    )
}

.unverifiedHalvesPhrase <- function(assessObj) {
    if (isTRUE(assessObj$cannotTell)) {
        return("; no suggestion: cannot tell with these data")
    }
    nRes <- assessObj$nResamples
    few <- length(nRes) == 1L && is.finite(nRes) && nRes > 0L && nRes < 4L
    if (!few) {
        return("")
    }
    if (length(assessObj$suggested) == 1L && is.na(assessObj$suggested)) {
        "; no suggestion: halves not checked (< 4 resamples)"
    } else {
        "; halves not checked (< 4 resamples)"
    }
}

.refInTopGroupPhrase <- function(assessObj) {
    if (isTRUE(assessObj$diagnostics$stagedCriteria$applied)) {
        return(paste(
            "; no suggestion: reference (outside the grid) stayed in",
            "both stage-1 and stage-2 top groups"
        ))
    }
    paste(
        "; no suggestion: reference (outside the grid) stayed in the top",
        "group"
    )
}

## What the two halves of the resamples named, for a subtitle: that both
## named the method, that no single method was named and what each half (and
## all resamples together) named, or that halves were not checked when fewer
## than 4 resamples were drawn.
.halvesPhrase <- function(assessObj) {
    if (!isTRUE(assessObj$ranked)) {
        return("")
    }
    ag <- assessObj$agreement
    if (is.null(ag)) {
        return(.unverifiedHalvesPhrase(assessObj))
    }
    if (isTRUE(ag$referenceInTopGroup)) {
        return(.refInTopGroupPhrase(assessObj))
    }
    if (isTRUE(ag$agreed)) {
        if (isTRUE(ag$outsideGrid)) {
            return(sprintf(
                paste(
                    "; drift check's halves both named \"%s\"",
                    "(outside the grid)"
                ),
                ag$whole
            ))
        }
        return(sprintf("; both halves named \"%s\"", ag$whole))
    }
    named <- ifelse(
        is.na(ag$suggested), "no method", sprintf("\"%s\"", ag$suggested)
    )
    if (!anyNA(ag$suggested) &&
            identical(ag$suggested[[1L]], ag$suggested[[2L]])) {
        return(sprintf(
            paste0(
                "; no single method: both halves named %s, ",
                "all resamples named \"%s\""
            ),
            named[[1L]], ag$whole
        ))
    }
    sprintf(
        "; no single method: the halves named %s and %s", named[[1L]],
        named[[2L]]
    )
}

.rleData <- function(assessObj) {
    df <- assessObj$plotData$rleSummary
    if (is.null(df) || nrow(df) == 0L) {
        .mastroAbort(
            "No stored RLE summaries found on this assessment.",
            class = "mastro_error_requirement"
        )
    }
    df
}

## Intervals and points of the RLE plot, by sample role: blanks first, in
## their reserved gray with its darker edge, then the other roles; the
## intervals in the roles' colors (.roleLineColors()). `keep` subsets
## every layer to the samples shown; the plot's data stay whole.
.rleLayers <- function(fo, keep, drawn, dense = FALSE) {
    orderedKeep <- function(d) {
        d <- keep(d)
        if (nrow(d) > 1L) {
            d <- d[order(d$sampleType == "pooledQC"), , drop = FALSE]
        }
        d
    }
    if (!isTRUE(dense)) {
        return(list(
            ggplot2::geom_linerange(
                ggplot2::aes(
                    ymin = .data$rleLow, ymax = .data$rleHigh,
                    colour = .data$sampleType
                ),
                data = orderedKeep, alpha = 0.55, linewidth = fo$sizes$line
            ),
            .rolePointLayers(fo, keep, sizeScale = 0.75),
            .roleScales(fo, drawn, lines = TRUE)
        ))
    }
    pickQc <- function(isQc) {
        function(d) {
            d <- keep(d)
            d[(d$sampleType == "pooledQC") == isQc, , drop = FALSE]
        }
    }
    list(
        ggplot2::geom_linerange(
            ggplot2::aes(
                ymin = .data$rleLow, ymax = .data$rleHigh,
                colour = .data$sampleType
            ),
            data = pickQc(FALSE), alpha = 0.35,
            linewidth = 0.45 * fo$sizes$line
        ),
        ggplot2::geom_linerange(
            ggplot2::aes(
                ymin = .data$rleLow, ymax = .data$rleHigh,
                colour = .data$sampleType
            ),
            data = pickQc(TRUE), alpha = 0.9, linewidth = fo$sizes$line
        ),
        .rolePointLayers(fo, keep, sizeScale = 0.7),
        .roleScales(fo, drawn, lines = TRUE)
    )
}

#' Relative log expression of every sample under each candidate method
#'
#' Draws, for each candidate of a method assessment, the stored median
#' relative log expression (RLE) of every sample and its spread (median
#' plus or minus half the interquartile range) along injection order. No
#' candidate is re-run. A good candidate leaves
#' the samples centered on zero with a small spread. RLE is a visual check
#' and never ranks a candidate.
#'
#' Defaults of this plot: a free panel shape, legend below the panel, opaque
#' points, and intervals 0.55 opaque. Samples take the colors and shapes of
#' their roles: study samples the palette's first color, dilution QCs the
#' third, pooled QCs and blanks the reserved colors.
#'
#' @inheritParams figureOptions
#' @inheritParams plotAssessmentSummary
#' @inheritParams mastroParams
#' @param colors Colors of the sample roles: a vector named by role or an
#'     unnamed vector in role order. The first three roles are `"study"`,
#'     `"pooledQC"`, and `"processBlank"`. The remaining three are
#'     `"solventBlank"`, `"dilutionQC"`, and `"reference"`. Overrides
#'     `palette`.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     summaries, one row per sample and candidate (`method`), with
#'     `sampleType` and `injectionOrder` (the place along the run: when the
#'     run order starts again in every batch, the batches of the assessment are
#'     placed one after the other; `assessNormalization()` takes them from the
#'     column `batch`). The RLE summary columns are `rleMedian`, `rleLow`, and
#'     `rleHigh`.
#'
#' @section What it needs:
#' - An assessment that stored RLE summaries on `x` or given as a
#'   `mastroAssessment`. Supported assessments are `assessDrift()`,
#'   `assessBatch()`, and `assessNormalization()`. Without a recorded
#'   injection order the samples are drawn by column index, and the axis
#'   says so.
#'
#' @references
#' Gandolfo LC, Speed TP (2018) RLE plots: visualizing unwanted variation in
#' high dimensional data. *PLoS ONE* 13(2):e0191629.
#' \doi{10.1371/journal.pone.0191629}
#'
#' @family assessment
#' @seealso `plotAssessmentSummary()`, `assessDrift()`,
#'     `assessNormalization()`, `figureOptions`, and the website article
#'     `r .articleLink("drift-and-batch-correction")`.
#' @export
#' @examples
#' ex <- assessNormalization(
#'     exampleData(), candidates = c("none", "median", "pqn"), verbose = FALSE
#' )
#' plotAssessmentRLE(ex)
#' plotAssessmentRLE(ex, samples = c("study", "pooledQC"))
plotAssessmentRLE <- function(
    x, result = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    samples = NULL
) {
    fo <- .figureOptions(environment())
    assessObj <- .extractAssessmentObject(x, result = result)
    .checkUnrankedImputation(
        assessObj, "`plotAssessmentRLE()`", "`plotAssessmentSummary()`"
    )
    df <- .rleData(assessObj)
    keep <- .samplesKeep(df$sampleType, samples)
    drawn <- keep(df)$sampleType
    byRun <- "injectionOrder" %in% names(df) &&
        all(is.finite(df$injectionOrder))
    xCol <- if (byRun) "injectionOrder" else "sampleIndex"
    nPerPanel <- nrow(keep(df)) / max(1L, length(unique(df$method)))
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data[[xCol]], y = .data$rleMedian)
    ) +
        .referenceLines(fo, h = 0) +
        .rleLayers(fo, keep, drawn, dense = nPerPanel > 60) +
        ggplot2::facet_wrap(~method) +
        ggplot2::labs(
            title = sprintf(
                "Relative Log Expression across candidates (%s)",
                assessObj$step
            ),
            subtitle = "Sample median RLE +/- 0.5 IQR",
            x = if (byRun) {
                .orDefault(df$runLabel[1L], "Injection order")
            } else {
                "Sample (column index; no injection order recorded)"
            },
            y = "Relative log2 expression"
        )
    .finishFigure(
        p, fo, "assessment",
        defaults = list(legend = .singleClassLegend(drawn))
    )
}

## The QC RSD drawn as the dashed line of the cumulative curves: 30%, the
## pooled-QC RSD limit for untargeted assays (Broadhurst et al. 2018,
## doi:10.1007/s11306-018-1367-3), reported in the mQACC recommendations
## (Kirwan et al. 2022, doi:10.1007/s11306-022-01926-3); also the default
## `maxRSD` of qcMetrics(). A reference line, not the user's `maxRSD`.
.assessmentRSDLimit <- 30

.rsdData <- function(assessObj) {
    curves <- assessObj$plotData$rsdCurves
    if (is.null(curves) || length(curves) == 0L) {
        .mastroAbort(
            "No feature QC RSD curves stored on this assessment.",
            class = "mastro_error_requirement"
        )
    }
    rows <- lapply(names(curves), function(nm) {
        v <- curves[[nm]]
        if (length(v) == 0L) return(NULL)
        data.frame(
            candidate = nm,
            rsd = v,
            ecdfPct = 100 * seq_along(v) / length(v),
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, Filter(Negate(is.null), rows))
}

#' Cumulative distributions of the QC RSD of the features under each candidate
#'
#' Draws, for each candidate of a method assessment, the stored relative
#' standard deviation of every feature across pooled QCs as a cumulative
#' curve (the share of features at or below each RSD). No candidate is
#' re-run. A curve further to the left keeps more
#' features precise. On run-wide QC RSD curves (single-batch
#' `assessDrift()`, `assessBatch()`, and `assessNormalization()`), a dashed
#' vertical line marks the 30% mQACC untargeted RSD threshold. On
#' multi-batch `assessDrift()` results, stored curves show within-batch
#' pooled held-out QC RSD (excluding between-batch offsets), so the title,
#' axis, and subtitle state `"within-batch"`. The run-wide 30% mQACC line
#' is omitted because that threshold is defined on run-wide QC RSD.
#'
#' Defaults of this plot: a free panel shape; legend below the panel (none
#' for a single candidate). The candidates take the palette's colors by
#' position in their sorted names; beyond the palette's length the colors
#' repeat, with a warning: give `colors` or choose `palette = "plasma"` or
#' `palette = "viridis"`.
#'
#' @inheritParams figureOptions
#' @inheritParams plotAssessmentSummary
#' @inheritParams mastroParams
#' @param colors Colors of the candidates: a vector named by candidate, or
#'     an unnamed one in the order of their sorted names. Overrides
#'     `palette`.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     feature and candidate: its QC RSD (`rsd`, in %) and the cumulative
#'     share of features up to it (`ecdfPct`).
#'
#' @section What it needs:
#' - An assessment that stored QC RSD curves on `x` or given as a
#'   `mastroAssessment`. Supported assessments are `assessDrift()`,
#'   `assessBatch()`, and `assessNormalization()`.
#'
#' @family assessment
#' @seealso `plotAssessmentSummary()`, `assessDrift()`,
#'     `assessNormalization()`, `figureOptions`, and the website article
#'     `r .articleLink("drift-and-batch-correction")`.
#' @export
#' @examples
#' ex <- assessNormalization(
#'     exampleData(), candidates = c("none", "median", "pqn"), verbose = FALSE
#' )
#' plotAssessmentRSD(ex)
plotAssessmentRSD <- function(
    x, result = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    assessObj <- .extractAssessmentObject(x, result = result)
    .checkUnrankedImputation(
        assessObj, "`plotAssessmentRSD()`", "`plotAssessmentSummary()`"
    )
    df <- .rsdData(assessObj)
    cols <- .groupColors(
        .groupLevels(df$candidate), fo$spec$palette, fo$opts$colors
    )
    isWb <- isTRUE(assessObj$diagnostics$withinBatchRSD)
    isJournal <- identical(fo$spec$style, "journal")
    map <- if (isJournal) {
        ggplot2::aes(
            x = .data$rsd, y = .data$ecdfPct,
            colour = .data$candidate, linetype = .data$candidate
        )
    } else {
        ggplot2::aes(
            x = .data$rsd, y = .data$ecdfPct, colour = .data$candidate
        )
    }
    p <- ggplot2::ggplot(df, map) +
        ggplot2::geom_step(linewidth = fo$sizes$line)
    if (!isWb) {
        p <- p + .referenceLines(fo, v = .assessmentRSDLimit)
    }
    ltScale <- if (isJournal) {
        ltyVals <- rep(
            c("solid", "dashed", "dotted", "dotdash", "longdash", "twodash"),
            length.out = length(cols)
        )
        ggplot2::scale_linetype_manual(
            values = stats::setNames(ltyVals, names(cols)),
            name = "Candidate", breaks = names(cols)
        )
    }
    p <- p +
        ggplot2::coord_cartesian(xlim = c(0, min(100, max(df$rsd, 35)))) +
        .scaleGroupColors(cols, aesthetics = "colour", name = "Candidate") +
        ltScale +
        ggplot2::labs(
            title = sprintf(
                if (isWb) {
                    "Cumulative within-batch QC RSD distribution (%s)"
                } else {
                    "Cumulative QC RSD distribution (%s)"
                },
                assessObj$step
            ),
            subtitle = if (isWb) {
                sprintf(
                    paste(
                        "Within-batch held-out QC RSD (excludes batch",
                        "offsets; %g%% mQACC threshold applies to run-wide",
                        "QC RSD)"
                    ),
                    .assessmentRSDLimit
                )
            } else {
                sprintf(
                    "Dashed line marks %g%% mQACC untargeted RSD threshold",
                    .assessmentRSDLimit
                )
            },
            x = if (isWb) "Within-batch QC RSD (%)" else "QC RSD (%)",
            y = "Cumulative features (%)"
        )
    .finishFigure(
        p, fo, "assessment",
        defaults = list(legend = .singleClassLegend(df$candidate))
    )
}

.meanSDData <- function(assessObj) {
    df <- assessObj$plotData$decileProfiles
    if (is.null(df) || nrow(df) == 0L) {
        .mastroAbort(
            paste(
                "`plotMeanSD()` requires stored transformation decile",
                "profiles (`assessTransformation()` with >= 3 QCs)."
            ),
            class = "mastro_error_requirement"
        )
    }
    df
}

## Ticks of the decile axis: the first and last decile and two between
## them (1, 4, 7, 10), so that the numbers of the small panels do not run
## into each other; the axis title says which end is which.
.decileBreaks <- function(deciles) {
    dec <- sort(unique(deciles))
    dec[unique(round(seq(1L, length(dec), length.out = min(4L, length(dec)))))]
}

#' Held-out QC standard deviation across abundance deciles, per candidate
#'
#' Draws, for each candidate transformation, the stored median standard
#' deviation of held-out pooled QCs in each decile of raw QC abundance
#' (cross-fitted, from `assessTransformation()`), one panel per candidate,
#' without re-running any candidate. A flat profile
#' means the transformation has stabilized the variance across abundance.
#'
#' Defaults of this plot: a free panel shape, opaque points, and no legend
#' (one color). Lines and points take the palette's first color, or
#' `colors`. By default, panels share a relative y-axis (`scales = "fixed"`).
#'
#' @inheritParams figureOptions
#' @inheritParams plotAssessmentSummary
#' @inheritParams mastroParams
#'
#' @param scales Facet y-axis scaling: `"fixed"` (default) scales each
#'     candidate relative to its own median on one shared y-axis so flatness
#'     can be compared directly; `"free_y"` plots raw transformed-scale SD with
#'     an independent y-axis per panel.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     profiles: one row per candidate (`method`) and abundance `decile`,
#'     with `medianQCSD`.
#'
#' @section What it needs:
#' - A stored `assessTransformation()` result with decile profiles (at least
#'   three pooled QCs), on `x` or given as a `mastroAssessment`.
#'
#' @family assessment
#' @seealso `plotAssessmentSummary()`, `assessTransformation()`,
#'     `figureOptions`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessTransformation(
#'     exampleData(), candidates = c("none", "log", "glog"), nBoot = 50L,
#'     verbose = FALSE
#' )
#' plotMeanSD(ex)
plotMeanSD <- function(
    x, result = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    scales = c("fixed", "free_y")
) {
    fo <- .figureOptions(environment())
    scales <- .matchFigureChoice(
        if (identical(scales, c("fixed", "free_y"))) "fixed" else scales,
        c("fixed", "free_y"), "scales"
    )
    assessObj <- .extractAssessmentObject(x, result = result)
    .checkUnrankedImputation(
        assessObj, "`plotMeanSD()`", "`plotAssessmentSummary()`"
    )
    df <- .meanSDData(assessObj)
    col <- .groupColors("profile", fo$spec$palette, fo$opts$colors)[[1L]]
    relSd <- function(sd, m) {
        med <- stats::ave(
            sd, m, FUN = function(z) stats::median(z, na.rm = TRUE)
        )
        ifelse(is.finite(med) & med > 0, sd / med, sd)
    }
    isFixed <- identical(scales, "fixed")
    map <- if (isFixed) {
        ggplot2::aes(
            x = .data$decile, y = relSd(.data$medianQCSD, .data$method)
        )
    } else {
        ggplot2::aes(x = .data$decile, y = .data$medianQCSD)
    }
    p <- ggplot2::ggplot(df, map)
    if (isFixed) {
        p <- p + .referenceLines(fo, h = 1)
    }
    p <- p +
        ggplot2::geom_line(linewidth = fo$sizes$line, colour = col) +
        .geomPoints(fo, fill = col) +
        ggplot2::scale_x_continuous(breaks = .decileBreaks(df$decile)) +
        ggplot2::facet_wrap(~method, scales = scales) +
        ggplot2::labs(
            title = "Cross-fitted QC SD across raw-abundance deciles",
            subtitle = if (isFixed) {
                paste(
                    "Each candidate scaled to its own median (dashed = 1);",
                    "flat = stabilized variance"
                )
            } else {
                paste(
                    "Panels use independent y-axes;",
                    "flat profile indicates stabilized variance"
                )
            },
            x = "Raw QC abundance decile (1 = lowest, 10 = highest)",
            y = if (isFixed) {
                "Relative held-out QC SD (median = 1)"
            } else {
                "Median held-out QC SD (transformed units)"
            }
        )
    if (isFixed) {
        p <- p + ggplot2::expand_limits(y = 0)
    }
    .finishFigure(p, fo, "assessment")
}

.symmetryData <- function(assessObj) {
    df <- assessObj$plotData$symmetryData
    if (is.null(df) || nrow(df) == 0L) {
        .mastroAbort(
            c(
                "`plotSymmetry()` requires `assessNormalization()` results.",
                "i" = "Run {.code x <- assessNormalization(x)} first."
            ),
            class = "mastro_error_requirement"
        )
    }
    df$sampleOrder <- seq_len(nrow(df))
    outside <- as.logical(df$outside)
    states <- .symmetryStates()
    df$flagged <- ifelse(outside, states[2L], states[1L])
    df
}

## The two states of the symmetry check, matching `.computeSymmetryStats()`
## and `normalizeSamples()`, in palette order (circle then triangle).
.symmetryStates <- function() {
    c("Balanced", "Outside expected band")
}

.symmetryPoints <- function(fo, position = NULL) {
    states <- .symmetryStates()
    cols <- .groupColors(states, fo$spec$palette, fo$opts$colors)
    name <- "Symmetry check"
    pts <- if (is.null(position)) {
        .geomPoints(
            fo, ggplot2::aes(fill = .data$flagged, shape = .data$flagged),
            shape = NULL, sizeScale = 1.15
        )
    } else {
        .geomPoints(
            fo, ggplot2::aes(fill = .data$flagged, shape = .data$flagged),
            shape = NULL, sizeScale = 1.15, position = position
        )
    }
    list(
        pts,
        .scaleGroupColors(
            cols, aesthetics = "fill", name = name, breaks = names(cols)
        ),
        ggplot2::scale_shape_manual(
            values = stats::setNames(c(21L, 24L), states),
            name = name, breaks = names(cols)
        )
    )
}

.symmetryGroupSubtitleClause <- function(assessObj) {
    sbg <- assessObj$diagnostics$symmetryByGroup
    if (is.null(sbg)) {
        return("")
    }
    modeTag <- function(m) {
        if (!is.null(m) && nzchar(m)) sprintf(" (%s mode)", m) else ""
    }
    if (isTRUE(sbg$strong)) {
        return(sprintf(
            "; group symmetry differs%s (eta^2 = %.2f, p = %.2g)",
            modeTag(sbg$mode), sbg$etaSquared, sbg$pValue
        ))
    }
    bim <- sbg$bimodalShift
    if (!is.null(bim) && isTRUE(bim$detected)) {
        return(sprintf(
            "; bimodal group shift detected%s (gap %.2f log2)",
            modeTag(bim$mode), bim$peakGapLog2
        ))
    }
    ""
}

## The study groups of a symmetry figure in the order every plot gives them:
## the levels of the grouping column where `x` is the data object, and the
## sorted labels where `x` is a stored assessment, which holds no column.
.symmetryGroupLevels <- function(x, gName, groups) {
    lvls <- if (!is.null(gName) && methods::is(x, "SummarizedExperiment")) {
        .groupLevels(SummarizedExperiment::colData(x)[[gName]])
    }
    union(intersect(lvls, groups), .groupLevels(groups))
}

#' Symmetry factor of each study sample before normalization
#'
#' Draws the stored kernel-density symmetry factor of each study sample
#' (Low et al. 2024): ratio of kernel-density area above against below the
#' sample's modal log2 ratio to the reference, before any normalization,
#' without re-running anything. When an object
#' contains multiple ion modes, symmetry is computed separately per ion mode
#' (matching `normalizeSamples()`) and each study sample displays its most
#' asymmetric mode (`ionMode` in `plotData()`). The shaded band shows each
#' sample's distribution-free expected symmetric band (at least 0.80 to
#' 1.25), matching the band used by `assessNormalization()` and the
#' `normalizeSamples()` warning. Three limits apply: (1) the false-alarm rate
#' can exceed 5% (up to about 7%) under flat or two-peaked symmetric noise
#' with about 60 features or fewer; (2) a moderate shift (around 1 log2)
#' affecting 40% or more of features is often not flagged; and (3) when
#' roughly half (about 50%--55%) of a sample's features are shifted together,
#' even strongly (e.g., 4-fold), the two halves look symmetric around their
#' midpoint and the sample is usually not flagged while its PQN factor is
#' biased.
#'
#' Defaults of this plot: a free panel shape, opaque points, and the legend
#' below the panel (none when every sample is in one state). The two states
#' take the palette's first two colors, balanced then outside.
#'
#' @inheritParams figureOptions
#' @inheritParams plotAssessmentSummary
#' @inheritParams mastroParams
#' @param colors Colors of the two states: a vector named by state
#'     (`"Balanced"`, `"Outside expected band"`), or an unnamed one
#'     in that order. Overrides `palette`.
#' @param byGroup Logical scalar (`FALSE` by default). When `TRUE`, groups the
#'     study samples by their stored group label with per-group medians so
#'     group-linked shifts in symmetry factors are visible directly.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     factors: one row per study sample, with its position (`sampleOrder`),
#'     expected band (`expectedLower`, `expectedUpper`), and state (`flagged`).
#'
#' @section What it needs:
#' - A stored `assessNormalization()` result, on `x` or given as a
#'   `mastroAssessment`.
#'
#' @references
#' Low B, Wang Y, Zhao T, Yu H, Huan T (2024) Closing the knowledge gap of
#' post-acquisition sample normalization in untargeted metabolomics. *ACS
#' Meas Sci Au* 4(6):702-711. \doi{10.1021/acsmeasuresciau.4c00047}
#'
#' @family assessment
#' @seealso `plotDisagreement()`, `plotAssessmentSummary()`,
#'     `assessNormalization()`, `figureOptions`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessNormalization(
#'     exampleData(), candidates = c("none", "median", "pqn"), verbose = FALSE
#' )
#' plotSymmetry(ex)
plotSymmetry <- function(
    x, result = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL, byGroup = FALSE
) {
    fo <- .figureOptions(environment())
    .checkFlag(byGroup, "byGroup")
    assessObj <- .extractAssessmentObject(x, result = result)
    .checkUnrankedImputation(
        assessObj, "`plotSymmetry()`", "`plotAssessmentSummary()`"
    )
    dfAll <- .symmetryData(assessObj)
    df <- dfAll
    if (isTRUE(byGroup)) {
        hasGrp <- "group" %in% names(df) &&
            any(!is.na(df$group) & nzchar(as.character(df$group)))
        if (!hasGrp) {
            .mastroAbort(
                paste(
                    "`plotSymmetry(byGroup = TRUE)` requires stored study",
                    "group labels from `assessNormalization()`."
                ),
                class = "mastro_error_requirement"
            )
        }
        df <- df[!is.na(df$group) & nzchar(as.character(df$group)), ,
            drop = FALSE
        ]
    }
    medLo <- stats::median(df$expectedLower, na.rm = TRUE)
    medHi <- stats::median(df$expectedUpper, na.rm = TRUE)
    bandTxt <- if (is.finite(medLo) && is.finite(medHi)) {
        sprintf(" (median band %.2f-%.2f)", medLo, medHi)
    } else {
        ""
    }
    nOut <- if (nrow(df) == nrow(dfAll)) {
        assessObj$diagnostics$symmetry$nOutside
    } else {
        sum(
            df$symmetryFactor < df$expectedLower |
                df$symmetryFactor > df$expectedUpper,
            na.rm = TRUE
        )
    }
    subTxt <- paste0(
        sprintf(
            "%d of %d study sample(s) outside expected symmetric band%s",
            nOut, nrow(df), bandTxt
        ),
        .symmetryGroupSubtitleClause(assessObj)
    )
    if (isTRUE(byGroup)) {
        gName <- assessObj$diagnostics$symmetryByGroup$groupColumn
        df$groupFactor <- factor(
            df$group, levels = .symmetryGroupLevels(x, gName, df$group)
        )
        xLab <- if (!is.null(gName) && nzchar(gName)) gName else "Study group"
        p <- ggplot2::ggplot(
            df,
            ggplot2::aes(x = .data$groupFactor, y = .data$symmetryFactor)
        ) +
            ggplot2::annotate(
                "rect", xmin = -Inf, xmax = Inf, ymin = medLo, ymax = medHi,
                fill = "#94A3B8", alpha = 0.16, colour = NA
            ) +
            .referenceLines(fo, h = c(medLo, medHi)) +
            .referenceLines(fo, h = 1.0, linetype = "dotted") +
            ggplot2::stat_summary(
                fun = stats::median, geom = "crossbar", width = 0.45,
                linewidth = 0.5, colour = "#0F172A", na.rm = TRUE
            ) +
            .symmetryPoints(
                fo,
                position = ggplot2::position_jitter(
                    width = 0.14, height = 0, seed = 1L
                )
            ) +
            ggplot2::labs(
                title = paste(
                    "Sample symmetry factor by group before normalization",
                    "(Low et al. 2024)"
                ),
                subtitle = subTxt,
                x = xLab,
                y = "Symmetry factor (above / below modal log2 ratio)"
            )
    } else {
        p <- ggplot2::ggplot(
            df, ggplot2::aes(x = .data$sampleOrder, y = .data$symmetryFactor)
        ) +
            ggplot2::geom_ribbon(
                ggplot2::aes(
                    ymin = .data$expectedLower, ymax = .data$expectedUpper
                ),
                fill = "#94A3B8", alpha = 0.16, colour = NA
            ) +
            .referenceLines(fo, h = c(medLo, medHi)) +
            .referenceLines(fo, h = 1.0, linetype = "dotted") +
            .symmetryPoints(fo) +
            ggplot2::labs(
                title = paste(
                    "Sample symmetry factor before normalization",
                    "(Low et al. 2024)"
                ),
                subtitle = subTxt,
                x = "Study sample index",
                y = "Symmetry factor (above / below modal log2 ratio)"
            )
    }
    drawn <- df$flagged[!is.na(df$symmetryFactor)]
    .finishFigure(
        p, fo, "assessment",
        defaults = list(legend = .singleClassLegend(drawn))
    )
}

.disagreementData <- function(assessObj) {
    df <- assessObj$plotData$disagreementData
    if (is.null(df) || nrow(df) == 0L) {
        .mastroAbort(
            paste(
                "`plotDisagreement()` requires >= 2 scale-based",
                "candidates in `assessNormalization()`."
            ),
            class = "mastro_error_requirement"
        )
    }
    df$sampleOrder <- seq_len(nrow(df))
    df
}

#' Disagreement between the normalization factors of each study sample
#'
#' Draws, for each study sample, the stored range of the sample factors
#' that the scale-based normalization candidates estimate (each centered on
#' its median), in percent, without re-running any candidate. Without a
#' measured factor normalization is
#' unranked; a large disagreement says that the choice of method matters
#' for these samples. The dashed line is the stored median.
#'
#' Defaults of this plot: a free panel shape, opaque points, and no legend
#' (one color). The points take the palette's first color, or `colors`.
#'
#' @inheritParams figureOptions
#' @inheritParams plotAssessmentSummary
#' @inheritParams mastroParams
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns the stored
#'     disagreement: one row per study sample (`sampleId`,
#'     `disagreementPct`), with its position (`sampleOrder`).
#'
#' @section What it needs:
#' - A stored `assessNormalization()` result on `x` or given as a
#'   `mastroAssessment`. It must include at least two scale-based
#'   candidates (such as `"totalSum"`, `"median"`, `"pqn"`).
#'
#' @family assessment
#' @seealso `plotSymmetry()`, `plotAssessmentSummary()`,
#'     `assessNormalization()`, `figureOptions`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessNormalization(
#'     exampleData(), candidates = c("totalSum", "median", "pqn"),
#'     verbose = FALSE
#' )
#' plotDisagreement(ex)
plotDisagreement <- function(
    x, result = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    assessObj <- .extractAssessmentObject(x, result = result)
    .checkUnrankedImputation(
        assessObj, "`plotDisagreement()`", "`plotAssessmentSummary()`"
    )
    df <- .disagreementData(assessObj)
    medPct <- assessObj$diagnostics$methodDisagreement$medianPct
    fill <- .groupColors("samples", fo$spec$palette, fo$opts$colors)
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data$sampleOrder, y = .data$disagreementPct)
    ) +
        .referenceLines(fo, h = medPct) +
        .geomPoints(fo, sizeScale = 1.1, fill = fill[[1L]]) +
        ggplot2::labs(
            title = "Per-sample disagreement across normalization factors",
            subtitle = sprintf("Median disagreement = %.1f%%", medPct),
            x = "Study sample index",
            y = "Range across centered factors (%)"
        )
    .finishFigure(p, fo, "assessment")
}
