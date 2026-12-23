#' @include testDetection.R
#' @include plotContrast.R
NULL

## The stored testDetection() result as a single-panel grid of counts: how many
## features fall at each pair of detecting-sample counts in the two groups,
## with framed squares for called features marked by numbered badges [1]..[k]
## and keyed in a wrapped caption below the panel.

## The stored detection result a plot draws: `name`, or the first stored
## testDetection() result.
.resolveStoredDetection <- function(x, name) {
    if (!is.null(name) && !.isSingleString(name)) {
        .optionError("name", "NULL or one result name", name)
    }
    mr <- SummarizedExperiment::rowData(x)$mastroResults
    stored <- if (methods::is(mr, "DataFrame")) colnames(mr) else character()
    isDet <- vapply(stored, function(nm) {
        identical(S4Vectors::metadata(mr[[nm]])$verb, "testDetection")
    }, logical(1))
    if (is.null(name) && !any(isDet)) {
        .mastroAbort(c(
            "No `testDetection()` result found in `x`.",
            "i" = "Run `x <- testDetection(x, contrast = c(...))` first."
        ))
    }
    name <- if (is.null(name)) stored[isDet][1L] else name
    if (!name %in% stored) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Result \"%s\" not found in `rowData(x)$mastroResults`.",
                name
            )),
            "i" = .cliLiteral(sprintf(
                "Stored feature results: %s.", .formatExamples(stored)
            ))
        ))
    }
    if (!isDet[[name]]) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Result \"%s\" is not a `testDetection()` result.", name
            )),
            "i" = paste(
                "Draw a `testContrast()` result with `plotVolcano()` or",
                "`plotEffects()`."
            )
        ))
    }
    list(name = name, tbl = mr[[name]], meta = S4Vectors::metadata(mr[[name]]))
}

## One row per square of the grid that holds a tested feature: the numbers
## of detecting samples in the denominator and the numerator group, how
## many features fall on the square and how many of them are called (the
## stored column `called`: adjusted p-value at most the stored alpha).
## Untestable features (`pValue` NA or an empty effective group under
## `excludeMissing = TRUE`) are kept separate from testable squares, with
## `NA` in the empty group's count and `testable = FALSE`.
.detectionGridData <- function(tbl, meta) {
    t <- as.data.frame(tbl[tbl$tested, , drop = FALSE])
    emptyDen <- t$nDenominator <= 0L
    emptyNum <- t$nNumerator <= 0L
    testable <- !is.na(t$pValue) & !emptyDen & !emptyNum
    detDen <- ifelse(
        emptyDen | (!testable & !emptyNum), NA_integer_,
        as.integer(t$detectedDenominator)
    )
    detNum <- ifelse(
        emptyNum | (!testable & !emptyDen), NA_integer_,
        as.integer(t$detectedNumerator)
    )
    called <- testable & t$called
    key <- paste(detDen, detNum, testable)
    first <- !duplicated(key)
    out <- data.frame(
        detectedDenominator = as.integer(detDen[first]),
        detectedNumerator = as.integer(detNum[first]),
        nFeatures = as.integer(table(factor(key, levels = key[first]))),
        nCalled = as.integer(tapply(called, factor(key, levels = key[first]),
                                    sum)),
        stringsAsFactors = FALSE
    )
    out$called <- out$nCalled > 0L
    out$testable <- testable[first]
    out$label <- as.character(out$nFeatures)
    out <- out[order(
        out$detectedDenominator, out$detectedNumerator, na.last = FALSE
    ), ]
    rownames(out) <- NULL
    out
}

## The features selected for the caption key: by default up to `labels` called
## features (smallest adjusted p-value first), or the tested features named in
## `labels`, with a formatted summary line per feature ("F01: treated 6 of 6,
## control 0 of 6; adjusted p 0.0038").
.detectionListData <- function(tbl, meta, labels) {
    t <- as.data.frame(tbl[tbl$tested, , drop = FALSE])
    called <- t$called
    ranked <- rownames(t)[called][
        order(t$adjPValue[called], t$pValue[called])
    ]
    ids <- .labeledFeatures(labels, ranked, rownames(t))
    sub <- t[ids, , drop = FALSE]
    untestable <- is.na(sub$pValue) | sub$nNumerator <= 0L |
        sub$nDenominator <= 0L
    adj <- ifelse(
        untestable, "not testable",
        ifelse(
            is.na(sub$adjPValue), "not counted",
            paste("adjusted p", trimws(
                formatC(sub$adjPValue, digits = 2L, format = "g")
            ))
        )
    )
    data.frame(
        feature = factor(ids, levels = rev(ids)),
        line = sprintf(
            "%s: %s %d of %d, %s %d of %d; %s", ids, meta$numerator,
            sub$detectedNumerator, sub$nNumerator, meta$denominator,
            sub$detectedDenominator, sub$nDenominator, adj
        ),
        stringsAsFactors = FALSE
    )
}

## Breaks of a color bar of counts: whole numbers only. The limits come
## back from the square-root scale with rounding errors (8.0000000000000018
## for 8), so they are rounded first. Up to six counts, every count is a
## break; beyond, a few round numbers. The numbers of a count above 100 are
## wide, and the square-root scale moves large counts together, so there they
## are chosen by their distance on the bar.
.wholeBreaks <- function(limits) {
    if (length(limits) < 2L || !all(is.finite(limits))) {
        return(numeric())
    }
    lo <- ceiling(round(limits[1L], 6L))
    hi <- floor(round(limits[2L], 6L))
    if (hi < lo) {
        return(numeric())
    }
    if (hi - lo < 6) {
        return(as.numeric(seq(lo, hi)))
    }
    if (hi > 100) {
        return(.spacedBreaks(lo, hi))
    }
    b <- pretty(c(lo, hi), n = 3L)
    b[b >= lo & b <= hi]
}

## Round numbers (1, 2 or 5 times a power of ten) from the largest downwards,
## each at least a quarter of the square-root color bar below the last; the
## largest count itself where no round number lies on the bar.
.spacedBreaks <- function(lo, hi) {
    b <- sort(
        outer(c(1, 2, 5), 10^seq.int(0L, floor(log10(hi)))), decreasing = TRUE
    )
    b <- b[b >= lo & b <= hi]
    if (!length(b)) {
        return(hi)
    }
    gap <- (sqrt(hi) - sqrt(lo)) / 4
    kept <- b[1L]
    for (value in b[-1L]) {
        if (sqrt(kept[length(kept)]) - sqrt(value) >= gap) {
            kept <- c(kept, value)
        }
    }
    rev(kept)
}

## What a square of the grid has room for at the sizes figures are saved at,
## from the larger of the two groups: its count and the number of its frame
## ("key", up to 12 samples), the count alone ("count", up to 24), or no text
## at all ("point"): the squares are then narrower than a digit, and points
## take their place.
.detectionRoom <- function(meta) {
    n <- max(meta$nDenominator, meta$nNumerator)
    if (n <= 12L) {
        "key"
    } else if (n <= 24L) {
        "count"
    } else {
        "point"
    }
}

## Where the "NA" margin of an empty group lies on an axis of `n` samples:
## one square below zero, and in a figure of points far enough below it for
## a point.
.detectionNaAt <- function(n, room) {
    if (identical(room, "point")) -0.08 * n else -1
}

## The scale of an axis of counts: every count where the squares have room
## for its label, every second one or a few round numbers where they do not.
.detectionAxisScale <- function(n, hasEmpty, room = "key") {
    counts <- switch(room,
        key = seq.int(0L, n),
        count = seq.int(0L, n, by = 2L),
        {
            b <- pretty(c(0, n), n = 5L)
            as.integer(b[b <= n & b == round(b)])
        }
    )
    pad <- if (identical(room, "point")) 0.04 * n else 0.5
    if (!hasEmpty) {
        return(list(
            breaks = counts, limits = c(-pad, n + pad), expand = c(0, 0)
        ))
    }
    margin <- .detectionNaAt(n, room)
    list(
        breaks = c(margin, counts),
        labels = c("NA", as.character(counts)),
        limits = c(margin - pad, n + pad),
        expand = c(0, 0)
    )
}

.detectionAxisLabel <- function(group, n, excludeMissing) {
    if (isTRUE(excludeMissing)) {
        return(sprintf("Samples of %s with a peak (of up to %d)", group, n))
    }
    sprintf("Samples of %s with a peak (of %d)", group, n)
}

.detectionMarginRules <- function(
    hasEmptyDen, hasEmptyNum, fo, at = c(-0.5, -0.5)
) {
    rules <- list()
    col <- .reservedColors[["inkLight"]]
    lw <- fo$sizes$line
    if (hasEmptyDen) {
        rules <- c(rules, list(ggplot2::geom_vline(
            xintercept = at[1L], colour = col, linetype = "dashed",
            linewidth = lw
        )))
    }
    if (hasEmptyNum) {
        rules <- c(rules, list(ggplot2::geom_hline(
            yintercept = at[2L], colour = col, linetype = "dashed",
            linewidth = lw
        )))
    }
    rules
}

## The cells of the grid: one per square in the form of the style's heatmap
## cells, each one unit wide and high (the squares held need not be
## adjacent), the count in it, the squares holding a called feature framed.
.detectionTiles <- function(fo, fill, maxTest) {
    list(
        .heatCells(
            fo,
            share = ifelse(
                .data$testable,
                0.56 + 0.36 * sqrt(.data$nFeatures / maxTest), 0
            ),
            text = TRUE, unit = 1
        ),
        .detectionFrame(fo),
        .tileTextLayer(
            fo, .data$label,
            .inkOnScale(
                ifelse(.data$testable, .data$nFeatures, NA_real_), fill
            )
        )
    )
}

## The same squares as points of one size, for groups whose squares are too
## narrow for a count: a dark ring stands around the points that hold a
## called feature, which are drawn last.
.detectionPoints <- function(fo) {
    pick <- function(called) {
        function(d) {
            d[(d$called & d$testable) == called, , drop = FALSE]
        }
    }
    list(
        .geomPoints(fo, data = pick(FALSE), sizeScale = 0.8),
        ggplot2::geom_point(
            data = pick(TRUE), shape = 21L, fill = "white",
            colour = .reservedColors[["ink"]],
            size = 1.45 * fo$sizes$point, stroke = 0.5
        ),
        .geomPoints(fo, data = pick(TRUE), sizeScale = 0.8)
    )
}

## The panel of the grid. Untestable squares (`testable = FALSE`) sit on the
## gray "NA" margin below zero and are never framed.
.detectionGridPanel <- function(gd, meta, fo) {
    room <- .detectionRoom(meta)
    points <- identical(room, "point")
    margin <- c(
        .detectionNaAt(meta$nDenominator, room),
        .detectionNaAt(meta$nNumerator, room)
    )
    hasTestable <- any(gd$testable)
    hasEmptyDen <- any(is.na(gd$detectedDenominator))
    hasEmptyNum <- any(is.na(gd$detectedNumerator))
    maxTest <- if (hasTestable) max(gd$nFeatures[gd$testable]) else 1L
    fill <- .scaleOrdered(
        fo, transform = "sqrt", name = "Features",
        guide = if (hasTestable) .colorBar(fo = fo) else "none",
        breaks = .wholeBreaks,
        na.value = .reservedColors[["notSignificant"]]
    )
    ## Square cells unless the call sets or frees the panel shape.
    tiles <- if (points || !is.null(fo$opts$aspect)) {
        NULL
    } else {
        ggplot2::coord_fixed()
    }
    excl <- isTRUE(meta$excludeMissing)
    ggplot2::ggplot(gd, ggplot2::aes(
        x = ifelse(
            is.na(.data$detectedDenominator), margin[1L],
            .data$detectedDenominator
        ),
        y = ifelse(
            is.na(.data$detectedNumerator), margin[2L],
            .data$detectedNumerator
        ),
        fill = ifelse(.data$testable, .data$nFeatures, NA_real_)
    )) +
        (if (points) {
            .detectionPoints(fo)
        } else {
            .detectionTiles(fo, fill, maxTest)
        }) +
        .detectionMarginRules(hasEmptyDen, hasEmptyNum, fo, margin / 2) +
        fill + tiles +
        do.call(
            ggplot2::scale_x_continuous,
            .detectionAxisScale(meta$nDenominator, hasEmptyDen, room)
        ) +
        do.call(
            ggplot2::scale_y_continuous,
            .detectionAxisScale(meta$nNumerator, hasEmptyNum, room)
        ) +
        ggplot2::labs(
            x = .detectionAxisLabel(meta$denominator, meta$nDenominator, excl),
            y = .detectionAxisLabel(meta$numerator, meta$nNumerator, excl)
        )
}

## The frame of the squares that hold a called feature, in the form of the
## style's cells (.cellForm()): around separate cards or discs it stands on
## the paper, a line in the ink; tiles touch, so around a tile it lies on
## the cells, a white line under a line in the ink, which shows on dark
## cells and on light ones. The style's line weight sets its width.
.detectionFrame <- function(fo) {
    frame <- function(colour, weight) {
        ggplot2::geom_tile(
            data = function(d) d[d$called & d$testable, , drop = FALSE],
            fill = NA, colour = colour, width = 0.94, height = 0.94,
            linewidth = weight * fo$sizes$line
        )
    }
    ink <- frame(.reservedColors[["ink"]], 2)
    if (identical(.cellForm(fo, TRUE), "tile")) {
        return(list(frame("white", 4.5), ink))
    }
    list(ink)
}

## The title and subtitle, from the stored metadata.
.detectionHeadings <- function(tbl, meta) {
    test <- if (!identical(meta$method, "fisher")) {
        "two-part permutation test"
    } else if (is.null(meta$nBatches)) {
        "Fisher's exact test"
    } else {
        sprintf("Fisher's exact test within %d batches", meta$nBatches)
    }
    nUntestable <- sum(
        tbl$tested & (
            is.na(tbl$pValue) | tbl$nNumerator <= 0L | tbl$nDenominator <= 0L
        )
    )
    testedText <- if (nUntestable > 0L) {
        sprintf(
            "%d tested features (%d not testable, gray NA margin)",
            sum(tbl$tested), nUntestable
        )
    } else {
        sprintf("%d tested features", sum(tbl$tested))
    }
    list(
        title = sprintf(
            "Detection: %s vs %s (%s)", meta$numerator, meta$denominator, test
        ),
        subtitle = sprintf(
            paste(
                "%s, %d counted, %d called at %s-adjusted",
                "p <= %s (%s) | smallest possible p %s"
            ),
            testedText, sum(tbl$counted), sum(tbl$called),
            meta$adjustMethod, format(meta$alpha),
            if (identical(.detectionRoom(meta), "point")) {
                "ringed"
            } else {
                "framed"
            },
            .formatSmallP(meta$minPValueDesign)
        )
    )
}

## The heading of the listed features: the features named, the called
## ones, or, when fewer are listed than are called, "the first N of M".
.detectionListHeading <- function(meta, nListed, nCalled, labels) {
    if (is.character(labels)) {
        return("Features named")
    }
    level <- sprintf(
        "called at %s-adjusted p <= %s", meta$adjustMethod, format(meta$alpha)
    )
    if (nListed < nCalled) {
        return(sprintf("The first %d of %d %s", nListed, nCalled, level))
    }
    paste0("C", substring(level, 2L))
}

## Numbered caption key tying each framed grid square [1], [2], ... directly
## to the called/listed features inside it, at all figure widths.
.detectionKeyCaption <- function(gd, tbl, meta, ld, labels, heading = NULL) {
    if (nrow(ld) == 0L) {
        return(NULL)
    }
    framed <- gd[gd$called & gd$testable, , drop = FALSE]
    if (nrow(framed) == 0L) {
        return(.detectionCaption(ld, heading %||% "Called features", labels))
    }
    t <- as.data.frame(tbl[tbl$tested, , drop = FALSE])
    ids <- rev(levels(ld$feature))
    entries <- character()
    matched <- character()
    for (k in seq_len(nrow(framed))) {
        den <- framed$detectedDenominator[k]
        num <- framed$detectedNumerator[k]
        hit <- ids[
            !is.na(t[ids, "pValue"]) &
                t[ids, "nNumerator"] > 0L &
                t[ids, "nDenominator"] > 0L &
                !is.na(t[ids, "detectedDenominator"]) &
                !is.na(t[ids, "detectedNumerator"]) &
                t[ids, "detectedDenominator"] == den &
                t[ids, "detectedNumerator"] == num
        ]
        if (length(hit) > 0L) {
            matched <- c(matched, hit)
            entries <- c(
                entries, sprintf("[%d] %s", k, paste(hit, collapse = ", "))
            )
        }
    }
    if (length(entries) == 0L) {
        return(.detectionCaption(ld, heading %||% "Called features", labels))
    }
    prefix <- if (!is.null(heading) && startsWith(heading, "The first ")) {
        paste0(heading, "; framed cells: ")
    } else {
        "Framed cells: "
    }
    unmatched <- setdiff(ids, matched)
    extra <- if (length(unmatched) > 0L) {
        uUntest <- is.na(t[unmatched, "pValue"]) |
            t[unmatched, "nNumerator"] <= 0L |
            t[unmatched, "nDenominator"] <= 0L
        uLabs <- ifelse(
            uUntest, paste0(unmatched, " (not testable)"), unmatched
        )
        sprintf(" | Other named: %s", paste(uLabs, collapse = ", "))
    } else {
        ""
    }
    sprintf("%s%s.%s", prefix, paste(entries, collapse = "; "), extra)
}

## Small cell index badges ([1], [2], ...) overlaid on framed squares to match
## `.detectionKeyCaption()`, colored for contrast on the tile.
.detectionCellBadges <- function(gd, fillScale, fo) {
    framed <- gd[gd$called & gd$testable, , drop = FALSE]
    if (nrow(framed) == 0L) {
        return(NULL)
    }
    sc <- fillScale$clone()
    sc$train(gd$nFeatures[gd$testable])
    framed$idxLab <- sprintf("[%d]", seq_len(nrow(framed)))
    framed$inkCol <- .readableInk(sc$map(framed$nFeatures))
    ggplot2::geom_text(
        data = framed,
        ggplot2::aes(
            x = .data$detectedDenominator - 0.40,
            y = .data$detectedNumerator + 0.40,
            label = .data$idxLab,
            colour = .data$inkCol
        ),
        hjust = 0, vjust = 1,
        size = max(fo$spec$minSize, fo$spec$axisSize * 0.72) / ggplot2::.pt,
        fontface = "bold",
        inherit.aes = FALSE, show.legend = FALSE
    )
}

## The figure: full-width grid panel with numbered badges [1]..[k] on framed
## squares and a matching caption key linking each badge to its features.
## Where the squares have no room for a badge, the caption names the features.
.detectionSinglePanel <- function(grid, ld, heads, fo, labels, gd, tbl, meta) {
    hasKey <- !is.null(gd) && !is.null(tbl) && !is.null(meta) &&
        identical(.detectionRoom(meta), "key")
    cap <- if (hasKey) {
        .detectionKeyCaption(gd, tbl, meta, ld, labels, heading = heads$list)
    } else {
        .detectionCaption(ld, heads$list, labels)
    }
    p <- grid + ggplot2::labs(
        title = heads$title, subtitle = heads$subtitle, caption = cap
    )
    if (hasKey && nrow(ld) > 0L) {
        fillSc <- grid$scales$get_scales("fill")
        p <- p + .detectionCellBadges(gd, fillSc, fo)
    }
    p
}

.detectionFigure <- function(
    grid, ld, heads, fo, labels, gd = NULL, tbl = NULL, meta = NULL
) {
    listed <- !(is.numeric(labels) && length(labels) == 1L && labels == 0)
    if (!listed) {
        return(grid + ggplot2::labs(
            title = heads$title, subtitle = heads$subtitle
        ))
    }
    .detectionSinglePanel(grid, ld, heads, fo, labels, gd, tbl, meta)
}

## Plain feature-list caption used when no framed testable square matches the
## selected features (or when grid metadata are omitted); NULL when `ld` is
## empty.
.detectionCaption <- function(ld, heading, labels) {
    if (nrow(ld) == 0L) {
        return(NULL)
    }
    sprintf(
        "%s%s: %s.", heading,
        if (is.character(labels)) "" else ", the smallest adjusted p first",
        paste(rev(levels(ld$feature)), collapse = ", ")
    )
}

#' Grid of counts of a stored detection result
#'
#' Draws a stored `testDetection()` result without running any test: a grid
#' with the number of samples of the denominator group that detect a feature
#' across, and of the numerator group up. Each square shows how many features
#' fall on it, and the squares that hold a called feature (the stored column
#' `called`: adjusted p-value at most the `alpha` stored with the result) are
#' framed and numbered (`[1]`, `[2]`, ...) with a matching key in the caption
#' linking each framed square to at most `labels` listed features (smallest
#' adjusted p-value first). When fewer are listed than are called, the caption
#' says "The first N of M called". A feature that did not count in the
#' adjustment sits in the grid like any other. Under `excludeMissing = TRUE`,
#' a feature that could not be tested (zero known samples in at least one
#' group, `pValue = NA`) is drawn separately on a gray `"NA"` margin and is
#' never framed as called. Every label is read from the stored result.
#'
#' The more samples a group has, the smaller the squares. With more than 12
#' samples in a group the frames carry no number and the caption names the
#' listed features alone. With more than 24, the squares are too narrow for a
#' count: each occupied square is drawn as a point in the color of its count,
#' with a dark ring around those that hold a called feature. `plotData()`
#' returns the counts in every case.
#'
#' In small groups, detected or not has few possible outcomes per feature, so
#' many features fall on one square: a point per feature would hide the
#' others, which is why the result is drawn as counts.
#'
#' Defaults of this plot: square cells, or a square panel of points
#' (`aspect = FALSE` frees either), and the color bar below the panel with
#' whole numbers (every count up to six, a few round numbers beyond). Cells
#' and points in plasma, by the square root of the count
#' (viridis with `palette = "viridis"`); each count in dark charcoal or white,
#' whichever reads better on its cell. Around separate cards or discs, the
#' frame is a dark charcoal outline. On touching tiles, where it lies on the
#' cells, it is a dark charcoal outline over a wider white outline so it shows
#' on both dark and light cells. `colors` has no effect (a continuous scale).
#' `"mastro"` draws the cells as separate cards and
#' `"ring"` as discs whose size repeats the count (see `figureOptions`).
#'
#' The level is the one stored with the result, so `plotDetection()` has no
#' `alpha`: which features count in the adjustment, and so the adjusted
#' p-values, depend on it (see `testDetection()`).
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param name Optional character string naming a stored `testDetection()`
#'     result in `rowData(x)$mastroResults` (`NULL` selects the first one).
#' @param labels Which features are keyed in the caption: a number (how
#'     many of the called features, the smallest adjusted p-value first;
#'     `10` by default, `0` for none) or a character vector of names of
#'     tested features.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per
#'     occupied grid square with `detectedDenominator`, `detectedNumerator`,
#'     `nFeatures`, `nCalled`, `called`, `testable`, and the printed `label`.
#'     Untestable features have `testable = FALSE` and `NA` in an empty group's
#'     count.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing a stored `testDetection()` result.
#'
#' @family statistics
#' @seealso `testDetection()`, `plotVolcano()`, `figureOptions`.
#' @export
#' @examples
#' file <- system.file(
#'     "extdata", "D1_detection_two_groups.csv", package = "MastroLab"
#' )
#' x <- readTable(
#'     file, samplesIn = "columns", steps = character(), headerRows = 2,
#'     sampleIdRow = 1, sampleInfoRows = c(group = 2), featureId = 1,
#'     values = 2:13, tokens = c(ND = "notDetected", "<LOQ" = "belowLOQ"),
#'     verbose = FALSE
#' )
#' x <- testDetection(x, contrast = c("treated", "control"), verbose = FALSE)
#' plotDetection(x)
plotDetection <- function(
    x, name = NULL,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    labels = 10L
) {
    fo <- .figureOptions(environment())
    x <- .asMastro(x, requireRecord = FALSE)
    hit <- .resolveStoredDetection(x, name)
    gd <- .detectionGridData(hit$tbl, hit$meta)
    ld <- .detectionListData(hit$tbl, hit$meta, labels)
    heads <- .detectionHeadings(hit$tbl, hit$meta)
    heads$list <- .detectionListHeading(
        hit$meta, nrow(ld), sum(hit$tbl$called), labels
    )
    p <- .detectionFigure(
        .detectionGridPanel(gd, hit$meta, fo), ld, heads, fo, labels,
        gd = gd, tbl = hit$tbl, meta = hit$meta
    )
    ## Points stand in a square panel whatever the sizes of the groups.
    square <- identical(.detectionRoom(hit$meta), "point")
    .finishFigure(p, fo, "contrast", defaults = list(
        legend = "bottom", aspect = if (square) 1
    ))
}
