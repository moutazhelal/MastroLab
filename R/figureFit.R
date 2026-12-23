#' @include figureSpec.R
NULL

## Text and legends that fit the figure. The finisher of every plot function
## and saveFigure() call .fitFigure(): the title, subtitle and caption are
## wrapped to the width of the figure, the axis titles to the panel, and a
## legend above or below the panel is laid out in as many rows as its width
## needs. The room is estimated from the size of the figure (the spec), the
## text sizes of the plot's theme and the plot as built (tick labels, facets,
## legend entries); no graphics device is opened. Text is broken between
## words only, so the words stay the generated ones. The estimates err on the
## narrow side: widths are Helvetica's, and `.fitSlack` of the room is left
## unused for fonts that run wider.

.fitSlack <- 0.93

## Advance widths of the characters of Helvetica, in thousandths of the
## font size (Adobe font metrics); Arial and Liberation Sans share them.
## Other characters count 600.
.charWidths <- local({
    groups <- c(
        "191" = "'", "222" = "ijl", "260" = "|",
        "278" = " !,./:;I[\\]ft", "333" = "()-`r", "334" = "{}",
        "355" = "\"", "389" = "*", "469" = "^", "500" = "Jckvxyzs",
        "556" = "#$0123456789?L_abdeghnopqu", "584" = "+<=>~",
        "611" = "FTZ", "667" = "&ABEKPSVXY", "722" = "CDHNRUw",
        "778" = "GOQ", "833" = "Mm", "889" = "%", "944" = "W",
        "1015" = "@"
    )
    chars <- strsplit(groups, "", fixed = TRUE)
    stats::setNames(
        rep(as.numeric(names(groups)), lengths(chars)),
        unlist(chars, use.names = FALSE)
    )
})

## Estimated width in points of each string of `x` on one line, at `size`
## points; bold text runs about 9% wider.
.textWidthPt <- function(x, size, bold = FALSE) {
    one <- function(s) {
        w <- .charWidths[strsplit(s, "", fixed = TRUE)[[1L]]]
        w[is.na(w)] <- 600
        sum(w)
    }
    widths <- vapply(as.character(x), one, numeric(1), USE.NAMES = FALSE)
    widths / 1000 * size * if (bold) 1.09 else 1
}

## The widest line of a text of several lines, in points.
.widestLinePt <- function(x, size, bold = FALSE) {
    lines <- unlist(strsplit(as.character(x), "\n", fixed = TRUE))
    if (length(lines) == 0L) {
        return(0)
    }
    max(.textWidthPt(lines, size, bold))
}

.lineCount <- function(text) {
    if (is.null(text) || !is.character(text) || length(text) != 1L) {
        return(0L)
    }
    max(length(strsplit(text, "\n", fixed = TRUE)[[1L]]), 1L)
}

.mergeInfixMinus <- function(rawWords) {
    out <- character()
    for (w in rawWords) {
        if (identical(w, "-") && length(out) > 0L) {
            out[length(out)] <- paste(out[length(out)], w)
        } else {
            out <- c(out, w)
        }
    }
    out
}

## One line of text broken between words so that no line is wider than
## `room` points (a single word wider than the room stays whole).
.wrapLine <- function(line, room, size, bold) {
    words <- .mergeInfixMinus(strsplit(line, " ", fixed = TRUE)[[1L]])
    if (length(words) < 2L) {
        return(line)
    }
    widths <- .textWidthPt(words, size, bold)
    space <- .textWidthPt(" ", size, bold)
    out <- character()
    cur <- words[1L]
    curWidth <- widths[1L]
    for (k in seq_along(words)[-1L]) {
        if (curWidth + space + widths[k] > room) {
            out <- c(out, cur)
            cur <- words[k]
            curWidth <- widths[k]
        } else {
            cur <- paste(cur, words[k])
            curWidth <- curWidth + space + widths[k]
        }
    }
    paste(c(out, cur), collapse = "\n")
}

## Text wrapped to `room` points at `size` points. Each line of the text is
## wrapped on its own, so line breaks the text already has are kept.
.wrapText <- function(text, room, size, bold = FALSE) {
    if (!is.character(text) || length(text) != 1L || is.na(text)) {
        return(text)
    }
    lines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
    wrapped <- vapply(
        lines, .wrapLine, character(1), room = max(room, 4 * size),
        size = size, bold = bold, USE.NAMES = FALSE
    )
    paste(wrapped, collapse = "\n")
}

## Protect short key-value phrases inside a statement so word wrapping never
## splits "perm p = 0.05", "AUROC = 1.000", "BER = 0.000", "Q2 = 0.91", or
## "11 also with ..." across lines.
.protectSubtitlePhrases <- function(line) {
    glue <- "\u00a0"
    pats <- c(
        "(?:perm|CV|BH|FDR|adj\\.)\\s+[A-Za-z0-9._-]+\\s*[=<>]+\\s*[^,;\\s]+",
        "[A-Za-z0-9._-]+\\s*[=<>]+\\s*[^,;\\s]+",
        "\\b[0-9]+\\s+(?:of|also with|permutations?)\\b"
    )
    out <- line
    for (pat in pats) {
        m <- gregexpr(pat, out, perl = TRUE)
        hits <- regmatches(out, m)[[1L]]
        if (length(hits) > 0L) {
            regmatches(out, m) <- list(gsub(" ", glue, hits, fixed = TRUE))
        }
    }
    out
}

.wrapSubtitleClauses <- function(stmts, sep, room, size, bold) {
    trail <- trimws(sep, which = "right")
    out <- character()
    cur <- stmts[1L]
    for (k in seq_along(stmts)[-1L]) {
        cand <- paste0(cur, sep, stmts[k])
        if (.textWidthPt(cand, size, bold) <= room) {
            cur <- cand
        } else {
            out <- c(out, paste0(cur, trail))
            cur <- stmts[k]
        }
    }
    out <- c(out, cur)
    wrapped <- vapply(out, function(s) {
        prot <- .protectSubtitlePhrases(s)
        gsub("\u00a0", " ", .wrapLine(prot, room, size, bold), fixed = TRUE)
    }, character(1), USE.NAMES = FALSE)
    paste(wrapped, collapse = "\n")
}

.wrapSubtitleOne <- function(ln, room, size, bold) {
    if (.textWidthPt(ln, size, bold) <= room) {
        return(ln)
    }
    stmts <- strsplit(ln, " | ", fixed = TRUE)[[1L]]
    if (length(stmts) > 1L) {
        return(.wrapSubtitleClauses(stmts, " | ", room, size, bold))
    }
    prot <- .protectSubtitlePhrases(ln)
    gsub("\u00a0", " ", .wrapLine(prot, room, size, bold), fixed = TRUE)
}

## Wrap a subtitle by breaking preferentially between statements separated by
## " | " or "; ", and keeping key = value clauses glued when an individual
## statement still needs wrapping, preserving the statement separators.
.wrapSubtitle <- function(text, room, size, bold = FALSE) {
    if (!is.character(text) || length(text) != 1L || is.na(text)) {
        return(text)
    }
    room <- max(room, 4 * size)
    rawLines <- strsplit(text, "\n", fixed = TRUE)[[1L]]
    paste(
        vapply(
            rawLines, .wrapSubtitleOne, character(1),
            room = room, size = size, bold = bold, USE.NAMES = FALSE
        ),
        collapse = "\n"
    )
}

## Concise axis titles used automatically below narrow panel widths when the
## generated axis title would otherwise wrap to multiple lines.
.shortAxisTitleTable <- c(
    "Sample median log2 intensity" = "Median log2 intensity",
    "Median held-out QC SD (transformed units)" = "Median held-out QC SD",
    "Raw QC abundance decile (1 = lowest, 10 = highest)" =
        "Raw abundance decile",
    "Abundance (log scale)" = "Log abundance",
    "Abundance (linear scale)" = "Abundance",
    "Predictive loading correlation p(corr)1" = "p(corr)1 (reliability)",
    "Predictive loading p1 (covariance)" = "Loading p1 (covariance)",
    "Correlation loading p(corr)[1] (reliability)" = "p(corr)[1] (reliability)",
    "Symmetry factor (above / below mode)" = "Symmetry factor",
    "Symmetry factor (above / below modal log2 ratio)" = "Symmetry factor",
    "Mean observed log2 intensity (study samples)" = "Mean log2 intensity",
    "Mean observed log intensity, base not recorded (study samples)" =
        "Mean log intensity",
    "Study-sample missing rate (%)" = "Missing rate (%)",
    "Label similarity with unpermuted study groups" = "Label similarity",
    "Variable Importance in Projection (VIP)" = "VIP score",
    "Out-of-fold predictive score (cvScore1)" = "Out-of-fold score (comp 1)",
    "Out-of-fold predictive score" = "Out-of-fold score",
    "Out-of-fold score (component 1)" = "Out-of-fold score (comp 1)",
    "Candidate (complexity tier)" = "Candidate"
)

.shortAxisPattern <- function(text) {
    if (grepl("^Median effect across pipelines", text)) {
        return("Median effect (min-max)")
    }
    if (grepl("^Median .+ over [0-9]+ of [0-9]+ pipelines", text)) {
        return(sub(
            "^Median ([^,(]+?)(?:, [^()]+)? \\(([^)]+)\\) over .*$",
            "Median \\1 (\\2)", text
        ))
    }
    if (grepl("^-log10 partial-conjunction p", text)) {
        return("-log10(conj. p)")
    }
    if (grepl("^Samples of .+ with a peak \\(", text)) {
        return(sub(
            "^Samples of (.+) with a peak \\((.+)\\)$",
            "\\1 detected (\\2)", text
        ))
    }
    text
}

.shortAxisTitle <- function(text, room, size, bold = FALSE) {
    if (!is.character(text) || length(text) != 1L || is.na(text)) {
        return(text)
    }
    if (.textWidthPt(text, size, bold) <= room) {
        return(text)
    }
    hit <- .shortAxisTitleTable[text]
    if (!is.na(hit)) unname(hit) else .shortAxisPattern(text)
}

## Truncate a single line with an ellipsis when it cannot fit `room` points
## (for example a long unbreakable feature ID in a narrow facet strip).
.ellipsizeLine <- function(line, room, size, bold = FALSE) {
    if (.textWidthPt(line, size, bold) <= room) {
        return(line)
    }
    ell <- "..."
    ellW <- .textWidthPt(ell, size, bold)
    if (room <= ellW) {
        return(ell)
    }
    chars <- strsplit(line, "", fixed = TRUE)[[1L]]
    lo <- 1L
    hi <- length(chars)
    best <- 0L
    while (lo <= hi) {
        mid <- (lo + hi) %/% 2L
        cand <- paste0(paste(chars[seq_len(mid)], collapse = ""), ell)
        if (.textWidthPt(cand, size, bold) <= room) {
            best <- mid
            lo <- mid + 1L
        } else {
            hi <- mid - 1L
        }
    }
    if (best == 0L) {
        ell
    } else {
        paste0(paste(chars[seq_len(best)], collapse = ""), ell)
    }
}

.ellipsizeText <- function(text, room, size, bold = FALSE) {
    if (!is.character(text) || length(text) != 1L || is.na(text)) {
        return(text)
    }
    room <- max(room, 4 * size)
    wrapped <- .wrapText(text, room, size, bold)
    lines <- strsplit(wrapped, "\n", fixed = TRUE)[[1L]]
    trimmed <- vapply(
        lines, .ellipsizeLine, character(1), room = room, size = size,
        bold = bold, USE.NAMES = FALSE
    )
    paste(trimmed, collapse = "\n")
}

## A unit of absolute size in points, without a graphics device (a "line"
## is 14.4 pt, grid's default); anything else gives `fallback`.
.unitPt <- function(u, fallback = 0) {
    if (is.null(u) || !grid::is.unit(u)) {
        return(fallback)
    }
    per <- c(
        points = 1, bigpts = 72.27 / 72, mm = 72.27 / 25.4,
        cm = 72.27 / 2.54, inches = 72.27, lines = 14.4
    )
    out <- as.numeric(u) * unname(per[grid::unitType(u)])
    out[is.na(out)] <- fallback
    out
}

## The complete theme of a panel, with a memory for what the fit reads
## from it: resolving an element (calc_element()) is slow, and the fit
## reads the same ones in every pass.
.fitTheme <- function(pn) {
    thm <- ggplot2::theme_get() + pn$theme
    attr(thm, "mastroMemo") <- new.env(parent = emptyenv())
    thm
}

## `compute()` once for each `key` of a theme that has a memory.
.memoized <- function(thm, key, compute) {
    memo <- attr(thm, "mastroMemo")
    if (is.null(memo)) {
        return(compute())
    }
    if (!exists(key, envir = memo, inherits = FALSE)) {
        assign(key, compute(), envir = memo)
    }
    get(key, envir = memo, inherits = FALSE)
}

## Size, face, angle and horizontal justification of a text element of a
## theme, and the height of the family mark drawn above it (a title in a
## house style); NULL when the element is not drawn.
.textElement <- function(thm, name) {
    .memoized(thm, paste("text", name), function() {
        el <- tryCatch(
            ggplot2::calc_element(name, thm), error = function(e) NULL
        )
        blank <- is.null(el) || inherits(el, "element_blank") ||
            is.null(el$size)
        if (blank) {
            return(NULL)
        }
        mark <- attr(el, "mastroMark")
        list(
            size = el$size,
            bold = isTRUE(el$face %in% c("bold", "bold.italic")),
            angle = if (is.null(el$angle)) 0 else el$angle,
            hjust = if (is.null(el$hjust)) 0.5 else el$hjust,
            mark = if (!is.null(mark)) .titleMarkDims(el$size, mark)$height
        )
    })
}

## Height in points of `n` lines of text of a theme element, with `pad`
## points of margin and the family mark a title carries; 0 when there is no
## text.
.blockHeight <- function(el, n, pad) {
    if (is.null(el) || n == 0L) {
        return(0)
    }
    mark <- if (is.null(el$mark)) 0 else el$mark
    el$size * (1.15 + 0.9 * (n - 1L)) + pad + mark
}

.themeUnitPt <- function(thm, name, fallback) {
    u <- .memoized(thm, paste("unit", name), function() {
        tryCatch(ggplot2::calc_element(name, thm), error = function(e) NULL)
    })
    .unitPt(u, fallback)
}

## A plot built without its warnings and messages (they belong to the
## drawing) and without moving the caller's random numbers.
.quietBuild <- function(pn) {
    attr(pn, "mastroSkipBuildHook") <- TRUE
    withr::with_preserve_seed(
        tryCatch(
            suppressWarnings(suppressMessages(ggplot2::ggplot_build(pn))),
            error = function(e) NULL
        )
    )
}

.unwrapScaleLabels <- function(own) {
    if (inherits(own, "ggproto_method")) {
        fn <- environment(own)$f
        if (is.function(fn) && !("self" %in% names(formals(fn)))) {
            return(fn)
        }
    }
    own
}

.rawScaleLabels <- function(sc, breaks) {
    if (is.null(sc) || length(breaks) == 0L) {
        return(character())
    }
    if (is.null(sc$mastroLabels) && is.null(sc$labels)) {
        return(rep("", length(breaks)))
    }
    given <- sc$mastroLabels %||% .unwrapScaleLabels(sc$labels)
    out <- tryCatch(
        if (is.function(given)) {
            given(breaks)
        } else if (inherits(given, "waiver")) {
            sc$get_transformation()$format(breaks)
        } else if (is.character(given)) {
            given
        } else {
            as.character(breaks)
        },
        error = function(e) as.character(breaks)
    )
    as.character(out)
}

.validRange2 <- function(x) {
    is.numeric(x) && length(x) == 2L && all(is.finite(x)) && diff(x) > 0
}

.builtColorbarOne <- function(sc) {
    if (.isPositionScale(sc) || !inherits(sc$guide, "GuideColourbar")) {
        return(NULL)
    }
    br <- tryCatch(sc$get_breaks(), error = function(e) numeric())
    br <- br[is.finite(br)]
    lims <- tryCatch(sc$get_limits(), error = function(e) NULL)
    if (!.validRange2(lims)) {
        lims <- if (length(br) >= 2L) range(br) else NULL
    }
    list(
        aesthetics = sc$aesthetics, breaks = br, lims = lims,
        labels = .rawScaleLabels(sc, br)
    )
}

.builtColorbars <- function(built) {
    lapply(built$plot$scales$scales, .builtColorbarOne)
}

.builtAxisSpec <- function(first, sc, isNum) {
    empty <- list(breaks = NULL, lims = NULL, rawTicks = NULL)
    if (!isTRUE(isNum) || is.null(first) || is.null(sc)) {
        return(empty)
    }
    br <- tryCatch(first$breaks, error = function(e) NULL)
    if (!is.numeric(br) || length(br) == 0L) {
        return(empty)
    }
    br <- br[is.finite(br)]
    lims <- tryCatch(first$continuous_range, error = function(e) NULL)
    if (!.validRange2(lims)) {
        lims <- if (length(br) >= 2L) range(br) else NULL
    }
    list(breaks = br, lims = lims, rawTicks = .rawScaleLabels(sc, br))
}

## The tick labels of one axis over all panels of a built plot.
.builtTickLabels <- function(built, axis) {
    labs <- lapply(built$layout$panel_params, function(pp) {
        tryCatch(
            as.character(pp[[axis]]$get_labels()),
            error = function(e) character()
        )
    })
    labs <- unique(unlist(labs))
    labs[!is.na(labs)]
}

## Unthinned tick labels of one axis over all panels of a built plot, preserving
## the original labels of scales thinned by `.coverAxes()`.
.builtRawTickLabels <- function(built, axis, fallback = character()) {
    grid <- built$layout$layout
    scales <- built$layout[[sprintf("panel_scales_%s", axis)]]
    col <- if (identical(axis, "x")) "SCALE_X" else "SCALE_Y"
    labs <- lapply(seq_along(built$layout$panel_params), function(i) {
        pp <- built$layout$panel_params[[i]][[axis]]
        sc <- scales[[grid[[col]][i]]]
        isNum <- tryCatch(isFALSE(pp$is_discrete()), error = function(e) FALSE)
        br <- if (isNum) tryCatch(pp$breaks, error = function(e) NULL)
        if (!is.numeric(br) || length(br) == 0L || !.hasCover(sc)) {
            return(character())
        }
        .rawScaleLabels(sc, br[is.finite(br)])
    })
    labs <- unique(c(fallback, unlist(labs)))
    labs[!is.na(labs)]
}

.isPositionScale <- function(sc) {
    any(sc$aesthetics %in% c("x", "y"))
}

.guideIsNone <- function(guide) {
    identical(guide, "none") || isFALSE(guide) || inherits(guide, "GuideNone")
}

## The legends of a built plot: one entry per non-position scale with a
## guide, scales with the same title and labels merged as ggplot2 merges
## them. `discrete` legends have keys that can be laid out in rows.
.builtLegends <- function(built) {
    scales <- Filter(function(sc) {
        !.isPositionScale(sc) && !.guideIsNone(sc$guide)
    }, built$plot$scales$scales)
    entries <- lapply(scales, function(sc) {
        labs <- tryCatch(
            as.character(sc$get_labels()), error = function(e) character()
        )
        name <- sc$name
        if (inherits(name, "waiver")) {
            name <- built$plot$labels[[sc$aesthetics[1L]]]
        }
        list(
            aesthetics = sc$aesthetics, guide = sc$guide,
            discrete = isTRUE(sc$is_discrete()), labels = labs[!is.na(labs)],
            title = if (is.character(name)) name[1L] else NULL
        )
    })
    key <- vapply(entries, function(e) {
        paste(c(e$title, e$labels), collapse = "\r")
    }, character(1))
    lapply(split(entries, factor(key, unique(key))), function(grp) {
        first <- grp[[1L]]
        first$aesthetics <- unique(unlist(lapply(grp, `[[`, "aesthetics")))
        first$guides <- lapply(grp, function(e) {
            list(aesthetics = e$aesthetics, guide = e$guide)
        })
        first
    })
}

## The panel shape a fixed coordinate ratio gives (coord_fixed()): the
## ratio times the range of y over the range of x. NULL without one.
.coordAspect <- function(pn, built) {
    ratio <- pn$coordinates$ratio
    pp <- built$layout$panel_params[[1L]]
    ok <- is.numeric(ratio) && length(ratio) == 1L && is.finite(ratio) &&
        is.numeric(pp$x.range) && is.numeric(pp$y.range)
    if (!ok) {
        return(NULL)
    }
    ratio * diff(pp$y.range) / diff(pp$x.range)
}

## What the fit needs to know of a panel as it will be drawn: tick labels
## (whether the x axis is discrete, how many labels one panel has, and
## which axes are continuous), the facet grid, a fixed coordinate ratio,
## the legends and the position scales (`scales`, by aesthetic). NULL when
## the plot cannot be built.
.builtPanelInfo <- function(pn) {
    built <- .quietBuild(pn)
    if (is.null(built)) {
        return(NULL)
    }
    grid <- built$layout$layout
    free <- pn$facet$params$free
    first <- built$layout$panel_params[[1L]]$x
    isNumbers <- function(axis) {
        sc <- built$layout$panel_params[[1L]][[axis]]
        tryCatch(isFALSE(sc$is_discrete()), error = function(e) FALSE)
    }
    xNum <- isNumbers("x")
    yNum <- isNumbers("y")
    xSc <- built$layout$panel_scales_x[[1L]]
    ySc <- built$layout$panel_scales_y[[1L]]
    xSpec <- .builtAxisSpec(first, xSc, xNum)
    ySpec <- .builtAxisSpec(built$layout$panel_params[[1L]]$y, ySc, yNum)
    ySpanFrac <- if (length(ySpec$breaks) >= 2L && !is.null(ySpec$lims)) {
        diff(range(ySpec$breaks)) / diff(ySpec$lims)
    }
    yTicks <- .builtTickLabels(built, "y")
    list(
        xTicks = .builtTickLabels(built, "x"),
        yTicks = yTicks,
        xRawTicks = xSpec$rawTicks,
        yRawTicks = .builtRawTickLabels(built, "y", yTicks),
        xBreaks = xSpec$breaks, xLims = xSpec$lims,
        ySpanFrac = ySpanFrac,
        xDiscrete = tryCatch(
            isTRUE(first$is_discrete()), error = function(e) FALSE
        ),
        xNumbers = xNum, yNumbers = yNum,
        xCount = tryCatch(
            length(first$get_labels()), error = function(e) 0L
        ),
        nCol = max(grid$COL, 1L), nRow = max(grid$ROW, 1L),
        strips = !inherits(pn$facet, "FacetNull"),
        freeX = isTRUE(free$x), freeY = isTRUE(free$y),
        aspect = .coordAspect(pn, built), legends = .builtLegends(built),
        cbScales = .builtColorbars(built),
        scales = list(x = xSc, y = ySc),
        reach = list(x = .ticksReach(built, "x"), y = .ticksReach(built, "y"))
    )
}

## Whether the ticks of a drawn axis ("x": the horizontal one) reach the
## lower and the upper end of what is drawn along it, in every panel: the
## first tick is at or before the lowest mark in view, the last at or
## after the highest. Names on a discrete axis always do.
.ticksReach <- function(built, axis) {
    ends <- vapply(built$layout$panel_params, function(pp) {
        view <- pp[[axis]]
        marks <- tryCatch(view$scale$range$range, error = function(e) NULL)
        shown <- view$continuous_range
        if (!is.numeric(marks) || !is.numeric(shown)) {
            return(c(TRUE, TRUE))
        }
        at <- view$breaks[is.finite(view$breaks)]
        if (length(at) == 0L) {
            return(c(FALSE, FALSE))
        }
        tol <- 1e-6 * diff(shown)
        c(
            min(at) <= max(marks[1L], shown[1L]) + tol,
            max(at) >= min(marks[2L], shown[2L]) - tol
        )
    }, logical(2))
    c(lower = all(ends[1L, ]), upper = all(ends[2L, ]))
}

## The extent in points of an axis across its direction: ticks, tick labels
## (as rotated by the theme) and their margin; 0 when the labels are hidden.
.axisExtent <- function(thm, axis, ticks) {
    el <- .textElement(thm, sprintf("axis.text.%s", axis))
    if (is.null(el) || length(ticks) == 0L) {
        return(0)
    }
    nLines <- max(vapply(ticks, .lineCount, integer(1)), 1L)
    wide <- .widestLinePt(ticks, el$size, el$bold)
    tall <- el$size * (1.15 + 0.9 * (nLines - 1L))
    rad <- el$angle * pi / 180
    across <- if (identical(axis, "x")) {
        abs(sin(rad)) * wide + abs(cos(rad)) * tall
    } else {
        abs(cos(rad)) * wide + abs(sin(rad)) * tall
    }
    .themeUnitPt(thm, "axis.ticks.length", 2.75) + across + 0.4 * el$size
}

## Extra height in points taken by a house-style family mark above a title.
.titleMarkExtraPt <- function(thm, elTitle) {
    mark <- attr(thm$plot.title, "mastroMark")
    if (is.null(mark) || is.null(elTitle)) {
        return(0)
    }
    .titleMarkDims(elTitle$size, mark)$height
}

## The estimated layout of one panel (or facet grid) in a cell of
## `cell$width` x `cell$height` points, given the number of lines of each
## label (`lines`) and the room its legends take (`legend`): the width and
## height of the panel area, how far a fixed panel shape moves the plot in
## from the left (`inset`), the width inside the plot's margins, and the
## horizontal span of the panel area (.panelSpan()).
.panelLayout <- function(info, thm, cell, lines, legend) {
    base <- .textElement(thm, "text")$size
    half <- base / 2
    m <- .themeUnitPt(thm, "plot.margin", half)
    el <- function(name) .textElement(thm, name)
    markH <- if (isTRUE(cell$inPatchwork) && lines[["title"]] > 0L) {
        .titleMarkExtraPt(thm, el("plot.title"))
    } else {
        0
    }
    top <- markH + .blockHeight(el("plot.title"), lines[["title"]], half) +
        .blockHeight(el("plot.subtitle"), lines[["subtitle"]], half)
    bottom <- .blockHeight(el("plot.caption"), lines[["caption"]], half)
    xAxis <- .axisExtent(thm, "x", info$xTicks)
    yAxis <- .axisExtent(thm, "y", info$yRawTicks %||% info$yTicks)
    xTitle <- .blockHeight(el("axis.title.x"), lines[["x"]], half / 2)
    yTitle <- .blockHeight(el("axis.title.y"), lines[["y"]], half / 2)
    strip <- if (info$strips) .blockHeight(el("strip.text"), 1L, 0.8 * base)
    strip <- if (is.null(strip)) 0 else strip
    inner <- cell$width - m[2L] - m[4L]
    width <- inner - yTitle - legend$side - (info$nCol - 1L) * half -
        yAxis * if (info$freeY) info$nCol else 1L
    chromeNoCap <- m[1L] + m[3L] + top + xTitle +
        legend$stack + (info$nRow - 1L) * half + strip * info$nRow +
        xAxis * if (info$freeX) info$nRow else 1L
    height <- cell$height - chromeNoCap - bottom
    if (!is.null(cell$rowPanelHeight) && is.finite(cell$rowPanelHeight)) {
        height <- min(height, cell$rowPanelHeight)
    }
    lay <- .measuredOrShaped(
        thm, info, cell, inner, max(width, base), max(height, base)
    )
    lay$chromeNoCap <- chromeNoCap
    lay$inPatchwork <- isTRUE(cell$inPatchwork)
    lay$yChrome <- yTitle + yAxis
    .panelSpan(lay, thm, info, legend, yTitle + yAxis)
}

## Where the panel area starts and ends from the left margin (`panelLeft`,
## `panelRight`): a legend beside it is outside it, and `axis` points of y
## axis and its title are on its left.
.panelSpan <- function(lay, thm, info, legend, axis) {
    side <- .legendSide(thm, info$legends)
    beside <- function(where) if (identical(side, where)) legend$side else 0
    lay$panelLeft <- lay$inset + beside("left") + axis
    lay$panelRight <- lay$inner - lay$inset - beside("right")
    lay
}

.measuredOrShaped <- function(thm, info, cell, inner, width, height) {
    shaped <- .shapedLayout(thm, info, inner, width, height)
    measured <- isTRUE(cell$inPatchwork) && isTRUE(cell$measuredW > 0) &&
        isTRUE(cell$measuredH > 0)
    if (!measured) {
        return(shaped)
    }
    wUse <- cell$measuredW * info$nCol
    hUse <- cell$measuredH * info$nRow
    ## Never increase `inset` above the layout estimate: doing so shrinks
    ## .titleRoom() for fixed-aspect panels, wrapping titles taller and
    ## collapsing the panel height further.
    list(
        inner = inner, width = wUse, height = hUse,
        inset = min(max((width - wUse) / 2, 0), shaped$inset),
        measured = TRUE
    )
}

## A fixed panel shape (theme `aspect.ratio`, or a fixed coordinate ratio)
## leaves part of the width or of the height unused; ggplot2 then centers
## the whole plot, titles included, so the plot starts `inset` points in
## from the left margin.
.shapedLayout <- function(thm, info, inner, width, height) {
    aspect <- thm$aspect.ratio
    if (is.null(aspect)) {
        aspect <- info$aspect
    }
    inset <- 0
    if (is.numeric(aspect) && length(aspect) == 1L && is.finite(aspect)) {
        w <- width / info$nCol
        h <- height / info$nRow
        if (h / w > aspect) {
            height <- w * aspect * info$nRow
        } else {
            inset <- (width - h / aspect * info$nCol) / 2
            width <- width - 2 * inset
        }
    }
    list(inner = inner, width = width, height = height, inset = inset)
}

.hasThemeElement <- function(name) {
    name %in% names(ggplot2::get_element_tree())
}

## The width in points of one legend laid out in one row, and of its widest
## entry (key, gap and label), from the theme's key and text sizes.
.legendEntryWidths <- function(lg, thm) {
    text <- .textElement(thm, "legend.text")
    key <- .themeUnitPt(thm, "legend.key.size", 17.28)
    size <- if (is.null(text)) 0 else text$size
    if (!lg$discrete) {
        own <- if (inherits(lg$guide, "Guide")) {
            lg$guide$params$theme$legend.key.width
        }
        return(list(entry = .unitPt(own, 5 * key) + 2 * size, n = 1L))
    }
    labs <- if (is.null(text)) {
        0
    } else {
        vapply(
            lg$labels, .widestLinePt, numeric(1), size = size,
            bold = text$bold
        )
    }
    list(entry = key + 0.8 * size + max(labs, 0), n = length(lg$labels))
}

## How the legends of a panel fit `room` points above or below it: the rows
## each discrete legend needs and the height of the stack of legends.
.stackedLegends <- function(legends, thm, room, inPatchwork = FALSE) {
    base <- .textElement(thm, "text")$size
    gap <- .themeUnitPt(thm, "legend.key.spacing", base / 2)
    rowGap <- .themeUnitPt(thm, "legend.key.spacing.y", gap)
    key <- .themeUnitPt(thm, "legend.key.size", 17.28)
    margin <- sum(.themeUnitPt(thm, "legend.margin", base / 2)[c(1L, 3L)])
    title <- .textElement(thm, "legend.title")
    text <- .textElement(thm, "legend.text")
    keyHeight <- max(key, if (is.null(text)) 0 else 1.15 * text$size)
    rows <- integer(length(legends))
    height <- .themeUnitPt(thm, "legend.box.spacing", base)
    for (k in seq_along(legends)) {
        w <- .legendEntryWidths(legends[[k]], thm)
        perRow <- max(floor((room + gap) / (w$entry + gap)), 1L)
        rows[k] <- as.integer(ceiling(w$n / perRow))
        hasTitle <- !is.null(legends[[k]]$title) && !is.null(title)
        height <- height + rows[k] * keyHeight + (rows[k] - 1L) * rowGap +
            margin + if (hasTitle) .blockHeight(title, 1L, gap) else 0
        if (!legends[[k]]$discrete && !is.null(text)) {
            barExtra <- if (isTRUE(inPatchwork)) 2 * base else 0
            height <- height + 1.15 * text$size + gap + barExtra
        }
    }
    list(rows = rows, height = height)
}

## The width a legend beside the panel takes.
.sideLegendWidth <- function(legends, thm) {
    base <- .textElement(thm, "text")$size
    title <- .textElement(thm, "legend.title")
    widths <- vapply(legends, function(lg) {
        entry <- if (lg$discrete) {
            .legendEntryWidths(lg, thm)$entry
        } else {
            own <- if (inherits(lg$guide, "Guide")) {
                lg$guide$params$theme$legend.key.width
            }
            max(
                .themeUnitPt(thm, "legend.key.size", 17.28),
                .unitPt(own, 0)
            ) + 4 * base
        }
        titleWidth <- if (is.null(title) || is.null(lg$title)) {
            0
        } else {
            .widestLinePt(lg$title, title$size, title$bold)
        }
        max(entry, titleWidth)
    }, numeric(1))
    max(widths, 0) + 2 * base
}

## The side of the panel its legends are drawn on; NULL when it draws none
## there (no legend, `"none"`, or a position inside the panel).
.legendSide <- function(thm, legends) {
    pos <- thm$legend.position
    sides <- c("bottom", "top", "left", "right")
    drawn <- length(legends) > 0L && is.character(pos) &&
        length(pos) == 1L && pos %in% sides
    if (drawn) pos else NULL
}

## The room the legends of a panel take, by their position: `side` points
## of width beside the panel, or `stack` points of height above or below
## it, with the rows of each legend and whether the legends need the whole
## width of the plot (`wide`: they do not fit centered on the panel).
.legendRoom <- function(info, thm, cell, panelRoom) {
    pos <- .legendSide(thm, info$legends)
    none <- list(side = 0, stack = 0, rows = NULL, wide = FALSE)
    if (is.null(pos)) {
        return(none)
    }
    if (pos %in% c("left", "right")) {
        if (is.null(cell$collected)) {
            none$side <- .sideLegendWidth(info$legends, thm)
        }
        return(none)
    }
    if (!is.null(cell$collected)) {
        ## A patchwork draws the collected legends of its panels once,
        ## outside them, across the figure.
        none$rows <- .stackedLegends(
            info$legends, thm, .fitSlack * cell$collected
        )$rows
        return(none)
    }
    inPw <- isTRUE(cell$inPatchwork)
    fit <- .stackedLegends(info$legends, thm, .fitSlack * panelRoom, inPw)
    wide <- any(fit$rows > 1L) && .hasThemeElement("legend.location")
    if (wide) {
        fit <- .stackedLegends(info$legends, thm, .fitSlack * cell$inner, inPw)
    }
    list(side = 0, stack = fit$height, rows = fit$rows, wide = wide)
}

## A guide like `guide` laid out in `nrow` rows, filled by row. Guides that
## are not legends of keys (a color bar) are returned as they are.
.guideInRows <- function(guide, nrow) {
    if (identical(guide, "legend") || inherits(guide, "waiver")) {
        return(ggplot2::guide_legend(nrow = nrow, byrow = TRUE))
    }
    if (!inherits(guide, "GuideLegend")) {
        return(NULL)
    }
    params <- guide$params
    params$nrow <- nrow
    params["ncol"] <- list(NULL)
    params$byrow <- TRUE
    ggplot2::ggproto(NULL, guide, params = params)
}

## The guides that lay out the legends of a panel in the rows
## .legendRoom() found, by aesthetic. A guide the user gave the plot after
## it was made (one that is not the guide the last fit set, `mine`) is
## left alone.
.fittedGuides <- function(legends, rows, given, mine) {
    out <- list()
    isKeys <- vapply(legends, `[[`, logical(1), "discrete")
    for (k in which(isKeys)) {
        for (g in legends[[k]]$guides) {
            fitted <- .guideInRows(g$guide, rows[k])
            users <- vapply(g$aesthetics, function(aes) {
                !is.null(given[[aes]]) && !identical(given[[aes]], mine[[aes]])
            }, logical(1))
            free <- g$aesthetics[!users]
            out[free] <- rep(list(fitted), length(free))
        }
    }
    Filter(Negate(is.null), out)
}

## A legend guide laid out in `ncol` columns.
.guideInCols <- function(guide, ncol = 1L) {
    if (!inherits(guide, "Guide")) {
        return(ggplot2::guide_legend(ncol = ncol))
    }
    params <- guide$params
    params["nrow"] <- list(NULL)
    params$ncol <- ncol
    params$byrow <- FALSE
    ggplot2::ggproto(NULL, guide, params = params)
}

.resetLegendGuides <- function(pn, record) {
    reset <- list()
    for (aes in names(record$guides)) {
        cur <- pn$guides$guides[[aes]]
        if (identical(cur, record$guides[[aes]])) {
            reset[[aes]] <- .guideInCols(cur, 1L)
        }
    }
    if (length(reset) > 0L) {
        pn <- pn + do.call(ggplot2::guides, reset)
    }
    if (.hasThemeElement("legend.location") && isTRUE(record$wide)) {
        pn <- pn + ggplot2::theme(legend.location = "panel")
    }
    list(panel = pn, guides = reset, wide = FALSE)
}

## The legends of a panel laid out as .legendRoom() found: each discrete
## legend in its rows, and the legends centered on the whole plot when they
## need its width (and back on the panel when a later fit no longer needs
## it). Returns the panel, the guides set and whether the legends are
## centered on the plot, for the next fit (`record` is the last one's).
.applyLegendFit <- function(pn, legends, room, record) {
    wasWide <- isTRUE(record$wide)
    if (is.null(room$rows)) {
        if (length(record$guides) > 0L) {
            return(.resetLegendGuides(pn, record))
        }
        return(list(panel = pn, guides = record$guides, wide = wasWide))
    }
    guides <- .fittedGuides(
        legends, room$rows, pn$guides$guides, record$guides
    )
    if (length(guides) > 0L) {
        pn <- pn + do.call(ggplot2::guides, guides)
    }
    if (.hasThemeElement("legend.location") && (room$wide || wasWide)) {
        where <- if (room$wide) "plot" else "panel"
        pn <- pn + ggplot2::theme(legend.location = where)
    }
    list(panel = pn, guides = guides, wide = room$wide)
}

.labelNames <- c("title", "subtitle", "caption", "x", "y")

## The labels of a panel as they were before any wrapping: the label the
## panel has now, unless it is still the one the last fit wrote, in which
## case it is the text that fit was given (so a plot can be fitted again at
## another size, and a label changed since with labs() is kept).
.rawLabels <- function(current, record) {
    out <- lapply(.labelNames, function(nm) {
        now <- current[[nm]]
        if (!is.character(now) || length(now) != 1L || is.na(now)) {
            return(NULL)
        }
        if (identical(now, record$fitted[[nm]])) record$raw[[nm]] else now
    })
    stats::setNames(out, .labelNames)
}

## Width slack factor for wrapping label `nm` in layout `lay`.
.labelWrapSlack <- function(nm, lay) {
    if (nm %in% c("x", "y") && isTRUE(lay$measured)) 1 else .fitSlack
}

## The labels wrapped to the room of a layout: title, subtitle and caption
## to the room they have where the theme places them (.titleRoom()); the y
## axis title to the height of the panel area; the x axis title, which is
## centered on the panel area, to the width it has on both sides of that
## center (`lay$around`).
.wrapLabels <- function(raw, lay, thm, userAxis = NULL, narrow = FALSE) {
    element <- c(
        title = "plot.title", subtitle = "plot.subtitle",
        caption = "plot.caption", x = "axis.title.x", y = "axis.title.y"
    )
    titles <- thm$plot.title.position %||% "panel"
    position <- c(
        title = titles, subtitle = titles,
        caption = thm$plot.caption.position %||% "panel"
    )
    out <- lapply(.labelNames, function(nm) {
        el <- .textElement(thm, element[[nm]])
        if (is.null(raw[[nm]]) || is.null(el)) {
            return(raw[[nm]])
        }
        room <- switch(
            nm, x = lay$around, y = lay$height,
            .titleRoom(lay, position[[nm]], el$hjust)
        )
        slack <- .labelWrapSlack(nm, lay)
        txt <- raw[[nm]]
        if (nm %in% c("x", "y") && !isTRUE(userAxis[[nm]])) {
            wrappedRaw <- .wrapText(txt, slack * room, el$size, el$bold)
            if (isTRUE(narrow) || .lineCount(wrappedRaw) >= 3L) {
                txt <- .shortAxisTitle(txt, slack * room, el$size, el$bold)
            }
        }
        if (identical(nm, "subtitle")) {
            return(.wrapSubtitle(txt, .fitSlack * room, el$size, el$bold))
        }
        .wrapText(txt, slack * room, el$size, el$bold)
    })
    stats::setNames(out, .labelNames)
}

## The room in points of a title, subtitle or caption justified by
## `hjust`. Placed on the plot (`position = "plot"`, as MastroLab's own
## styles place them) it starts where the plot starts and may run to the
## right margin. Placed on the panel (ggplot2's and ggprism's default) it
## is justified within the panel area (`panelLeft` to `panelRight`) and may
## run around that point from the left to the right margin, as titles
## placed on the plot do (over the y axis and a legend beside the panel): a
## title justified left starts at the panel, a caption justified right
## ends at the panel's right edge.
.titleRoom <- function(lay, position, hjust) {
    if (!identical(position, "panel")) {
        if (isTRUE(lay$inPatchwork) && lay$inner < 360) {
            return(max(0.82 * (lay$inner - 2 * lay$inset), 40))
        }
        return(lay$inner - lay$inset)
    }
    at <- lay$panelLeft + hjust * (lay$panelRight - lay$panelLeft)
    min(c(
        if (hjust < 1) (lay$inner - at) / (1 - hjust),
        if (hjust > 0) at / hjust
    ))
}

## The layout of a panel and its labels wrapped to it. Wrapping a label
## changes the room of the others (a second line of the title lowers the
## panel), so the layout is estimated three times, from the labels as last
## wrapped.
.fitPanelLabels <- function(info, thm, cell, raw, userAxis = NULL) {
    fit <- raw
    cell$inner <- cell$width - sum(.themeUnitPt(
        thm, "plot.margin", .textElement(thm, "text")$size / 2
    )[c(2L, 4L)])
    legend <- list(side = 0, stack = 0, rows = NULL, wide = FALSE)
    figW <- cell$figWidth %||% cell$width
    narrow <- isTRUE(figW <= 115 * 72.27 / 25.4)
    for (pass in seq_len(3L)) {
        lines <- vapply(fit, .lineCount, integer(1))
        lay <- .panelLayout(info, thm, cell, lines, legend)
        center <- lay$inner - lay$inset - lay$width / 2
        panelRoom <- 2 * min(center, lay$inner - center)
        legend <- .legendRoom(info, thm, cell, panelRoom)
        lay$around <- panelRoom
        fit <- .wrapLabels(
            raw, lay, thm, userAxis = userAxis, narrow = narrow
        )
    }
    list(
        labels = fit, legend = legend, panelWidth = lay$width + lay$inset,
        facetWidth = lay$width / info$nCol,
        facetHeight = lay$height / info$nRow,
        chromeNoCap = lay$chromeNoCap,
        yChrome = lay$yChrome,
        left = cell$width - cell$inner + lay$inner - lay$width - lay$inset
    )
}

## The tick labels of a discrete x axis that would run into each other
## (each has the panel's width divided by their number) are turned by 45
## degrees, or by 90 when a label turned by 45 would reach past the left
## edge of the figure or, having several lines, into the next label;
## labels the plot itself turned are left alone.
## `wasTurned` is the angle the last fit turned them by (0: not turned):
## they are set upright again, to be fitted anew, unless the user has
## turned them otherwise since (.stillTurned()). Returns the panel, the
## angle its labels are turned by (0: upright), `crowded` when even turned
## by 90 degrees they do not fit, and (when the theme is unchanged) `theme`.
.fitTickLabels <- function(pn, info, cell, raw, wasTurned) {
    upright <- ggplot2::element_text(angle = 0, hjust = 0.5, vjust = 1)
    if (.stillTurned(pn, wasTurned)) {
        pn <- pn + ggplot2::theme(axis.text.x = upright)
    }
    thm <- .fitTheme(pn)
    el <- .textElement(thm, "axis.text.x")
    asIs <- list(panel = pn, turned = 0, crowded = NULL, theme = thm)
    if (!info$xDiscrete || is.null(el) || el$angle != 0) {
        return(asIs)
    }
    lay <- .fitPanelLabels(info, thm, cell, raw)
    widest <- .widestLinePt(info$xTicks, el$size, el$bold)
    step <- lay$facetWidth / max(info$xCount, 1L)
    if (widest + 0.6 * el$size <= step) {
        return(asIs)
    }
    nLines <- max(vapply(info$xTicks, .lineCount, integer(1)), 1L)
    tall <- el$size * (1.15 + 0.9 * (nLines - 1L))
    slanted <- widest * cos(pi / 4) <= .fitSlack * lay$left + step / 2 &&
        tall <= .fitSlack * step * sin(pi / 4)
    angle <- if (slanted) 45 else 90
    pn <- pn + ggplot2::theme(axis.text.x = .turnedTickText(angle))
    crowded <- if (angle == 90) .turnedTickRoom(pn, info, cell, raw, tall)
    list(panel = pn, turned = angle, crowded = crowded)
}

## Whether the names of the x axis are still turned as the last fit turned
## them (`angle` degrees; 0 when it did not): an angle or justification
## the user has set with `+` since is the user's.
.stillTurned <- function(pn, angle) {
    if (!isTRUE(angle > 0)) {
        return(FALSE)
    }
    el <- tryCatch(
        ggplot2::calc_element("axis.text.x", ggplot2::theme_get() + pn$theme),
        error = function(e) NULL
    )
    fit <- .turnedTickText(angle)
    now <- c(el$angle, el$hjust, el$vjust)
    isTRUE(all.equal(now, c(fit$angle, fit$hjust, fit$vjust)))
}

## The tick text of names turned by `angle` degrees (45 or 90).
.turnedTickText <- function(angle) {
    if (angle == 45) {
        return(ggplot2::element_text(angle = 45, hjust = 1, vjust = 1))
    }
    ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5)
}

## Names turned by 90 degrees take the height of their lines (`tall`
## points) across the axis. NULL when that fits their step in the layout
## with the names turned (which is taller at the bottom, so a panel of
## fixed shape is narrower); else the room needed and the room there is.
.turnedTickRoom <- function(pn, info, cell, raw, tall) {
    lay <- .fitPanelLabels(info, .fitTheme(pn), cell, raw)
    step <- lay$facetWidth / max(info$xCount, 1L)
    if (tall <= step) NULL else c(need = tall, room = step)
}

## Names of a discrete x axis that do not fit even turned by 90 degrees
## are drawn into each other: the fit does not drop or shorten them, so it
## says so, once for the figure, with what would make them fit.
.warnCrowdedTicks <- function(p) {
    panels <- if (inherits(p, "patchwork")) {
        c(p$patches$plots, list(p))
    } else {
        list(p)
    }
    crowded <- lapply(panels, function(pn) attr(pn, "mastroLabels")$crowded)
    crowded <- Filter(Negate(is.null), crowded)
    if (length(crowded) == 0L) {
        return(invisible(NULL))
    }
    mm <- crowded[[1L]] * 25.4 / 72.27
    .mastroWarn(
        c(
            "The names on the x axis do not fit the figure.",
            "x" = sprintf(
                paste(
                    "Turned by 90 degrees, each name is %.1f mm wide across",
                    "the axis but has %.1f mm, so neighboring names are",
                    "drawn over each other."
                ),
                mm[["need"]], mm[["room"]]
            ),
            "i" = paste(
                "Draw or save the figure wider or taller (`figureSpec(width",
                "= , height = )`), show fewer features or groups (for",
                "example a smaller `topN`), or use shorter names."
            )
        ),
        class = "mastro_warning_input"
    )
}

## Which axes of a panel float: the style caps its axes (`cap` is "both"),
## the axis has a line (a heatmap and the Modern style have none) and no
## guide of its own yet (the plot's, the user's, or the one of an earlier
## fit, which is kept).
.floatingAxes <- function(pn, thm, cap) {
    vapply(c(x = "x", y = "y"), function(axis) {
        line <- .memoized(thm, paste("line", axis), function() {
            ggplot2::calc_element(sprintf("axis.line.%s", axis), thm)
        })
        identical(cap, "both") && !inherits(line, "element_blank") &&
            is.null(pn$guides$guides[[axis]])
    }, logical(1))
}

## The scale each drawn axis shows: on a flipped panel the horizontal
## axis shows the y scale.
.shownScales <- function(pn) {
    if (inherits(pn$coordinates, "CoordFlip")) {
        c(x = "y", y = "x")
    } else {
        c(x = "x", y = "y")
    }
}

## Where a floating axis is cut back to its ticks: at both ends when its
## scale is given the cover (.coverAxes()) and the panel is not zoomed
## along it, since its ticks then cover its marks. Any other floating
## axis (a scale with limits or breaks of its own, a log axis, a zoomed
## panel) is cut back only at the ends its ticks reach (`reach`,
## .ticksReach()): where a mark lies beyond the last tick, the line runs
## on to the edge of the panel, so that no mark is beyond its axis.
.axisCap <- function(pn, info, axis) {
    aes <- .shownScales(pn)[[axis]]
    whole <- .isCoverable(info$scales[[aes]]) &&
        is.null(pn$coordinates$limits[[aes]])
    reach <- info$reach[[axis]]
    if (whole || all(reach)) {
        return("both")
    }
    if (reach[["lower"]]) "lower" else if (reach[["upper"]]) "upper" else "none"
}

## Whether the guide of a drawn axis thins its tick labels: numbers,
## except on the vertical axis of a covered scale, which the scale thins
## to the labels it has room for (.coverLabels()): the guide would count
## the labels left out as text and drop their neighbors.
.guideThins <- function(pn, info, floats, axis) {
    isNumbers <- c(x = info$xNumbers, y = info$yNumbers)
    byScale <- identical(axis, "y") && floats[["y"]] &&
        .isCoverable(info$scales[[.shownScales(pn)[["y"]]]])
    isNumbers[[axis]] && !byScale
}

## The guide of each axis: the tick labels of continuous axes are thinned
## where they would run into each other (the axis draws the labels that
## fit, the outer ones first; names on a discrete axis are never dropped;
## .guideThins()), and a floating axis (`floats`) stops at its first and
## last tick (.axisCap()). One guide does both. An axis that already has
## a guide keeps it.
.fitAxisGuides <- function(pn, info, floats) {
    isNumbers <- c(x = info$xNumbers, y = info$yNumbers)
    guides <- list()
    for (axis in c("x", "y")) {
        wanted <- isNumbers[[axis]] || floats[[axis]]
        if (wanted && is.null(pn$guides$guides[[axis]])) {
            g <- ggplot2::guide_axis(
                check.overlap = .guideThins(pn, info, floats, axis),
                cap = if (floats[[axis]]) .axisCap(pn, info, axis) else "none"
            )
            attr(g, "mastroFitAxisGuide") <- TRUE
            guides[[axis]] <- g
        }
    }
    if (length(guides) == 0L) {
        return(pn)
    }
    pn + do.call(ggplot2::guides, guides)
}

## The breaks of a continuous axis extended by whole steps until they
## cover the range `r` of the data, so that no mark lies beyond the end of
## a floating axis. `breaksFun` gives the breaks ggplot2 would draw for a
## range and, as its second argument, for a number of breaks asked for
## (`n` is the number the scale asks for). A range with fewer than two
## breaks is asked for more, so that the axis has a line. NULL when there
## is nothing to cover.
.coveringBreaks <- function(r, breaksFun, n = 5L) {
    if (length(r) != 2L || !all(is.finite(r)) ||
            r[2L] - r[1L] <= 1e-12 * max(abs(r))) {
        return(NULL)
    }
    b <- breaksFun(r)
    more <- n
    while (length(unique(b[is.finite(b)])) < 2L && more < n + 4L) {
        more <- more + 1L
        b <- breaksFun(r, more)
    }
    b <- sort(unique(b[is.finite(b)]))
    if (length(b) < 2L) {
        return(NULL)
    }
    step <- b[2L] - b[1L]
    last <- b[length(b)]
    below <- max(ceiling((b[1L] - r[1L]) / step - 1e-8), 0)
    above <- max(ceiling((r[2L] - last) / step - 1e-8), 0)
    c(b[1L] - step * rev(seq_len(below)), b, last + step * seq_len(above))
}

## The breaks ggplot2 would draw on a scale, as .coveringBreaks() asks
## for them: for a range, with the number of breaks the scale asked for
## (`mastroAsked`: its `n.breaks`, kept by .withCover()) or with another
## number.
.scaleBreaksFun <- function(sc) {
    own <- sc$get_transformation()$breaks
    takesN <- "n" %in% names(formals(own))
    function(r, n = sc$mastroAsked) {
        if (is.null(n) || !takesN) own(r) else own(r, n = n)
    }
}

## The covering breaks of a scale whose axis floats, for a range, from
## the number of breaks the scale asked for.
.scaleCover <- function(sc, range) {
    asked <- sc$mastroAsked
    asked <- if (is.null(asked)) 5L else as.integer(asked)
    .coveringBreaks(range, .scaleBreaksFun(sc), asked)
}

.zeroBreakIndices <- function(vals) {
    if (length(vals) == 0L || !all(is.finite(vals))) {
        return(integer())
    }
    which(abs(vals) <= 1e-12 * max(1, max(abs(vals))))
}

.strideBeats <- function(k, both, bestLen, bestBoth) {
    k > bestLen || (k == bestLen && both && !bestBoth)
}

.pickBestStride <- function(n, most, z0) {
    seqN <- seq_len(n)
    best <- NULL
    bestLen <- 0L
    bestBoth <- FALSE
    for (step in seq.int(2L, n - 1L)) {
        idx <- which((seqN - z0) %% step == 0L)
        k <- length(idx)
        if (k < 2L || k > most) {
            next
        }
        both <- idx[1L] == 1L && idx[k] == n
        if (.strideBeats(k, both, bestLen, bestBoth)) {
            best <- idx
            bestLen <- k
            bestBoth <- both
        }
    }
    best
}

## Choose at most `most` evenly spaced indices from 1..n. When zero is a tick
## (`zeroIdx`), anchor the stride at zero so zero stays labeled. A stride need
## not end on the last tick; among ties with the most labels, prefer one that
## hits both ends, then the smallest stride.
.coverPickIndices <- function(n, most, zeroIdx = integer()) {
    if (is.null(most) || n <= most) {
        return(seq_len(n))
    }
    if (most < 2) {
        return(1L)
    }
    if (n == 2L) {
        return(c(1L, 2L))
    }
    z0 <- if (length(zeroIdx) > 0L) zeroIdx[1L] else 1L
    best <- .pickBestStride(n, most, z0)
    if (!is.null(best)) {
        return(best)
    }
    if (z0 == 1L) c(1L, n) else if (z0 - 1L >= n - z0) c(1L, z0) else c(z0, n)
}

.coverPickOrder <- function(rawVals, most) {
    vals <- as.numeric(rawVals)
    n <- length(rawVals)
    ord <- if (length(vals) == n && all(is.finite(vals))) {
        order(vals)
    } else {
        seq_len(n)
    }
    keep <- .coverPickIndices(n, most, .zeroBreakIndices(vals[ord]))
    ord[keep]
}

## The tick labels of a scale whose axis is thinned, as a method of the
## scale: the scale's own (`mastroLabels`: its labeling function, or
## ggplot2's), of which an axis with room for `mastroMost` labels only
## (.tickRoom() or .tickRoomX()) writes an evenly spaced subset via
## .coverPickIndices(), keeping zero when it is a tick. The ticks stay, so
## a floating axis still covers its data without reaching further than it must.
.coverLabels <- function(self, breaks) {
    given <- self$mastroLabels
    text <- if (is.function(given)) {
        given(breaks)
    } else {
        self$get_transformation()$format(breaks)
    }
    most <- self$mastroMost
    ok <- !is.na(breaks)
    n <- sum(ok)
    if (is.null(most) || n <= most) {
        return(text)
    }
    keep <- .coverPickOrder(breaks[ok], most)
    keepPos <- which(ok)[keep]
    text[setdiff(seq_along(text), keepPos)] <- ""
    text
}

## Limits and breaks of a scale whose axis floats, as methods of the scale
## (ggplot2 binds `self`; free facets give each panel its own copy): the
## limits are the covering breaks' range, and the breaks are those breaks
## unless the panel is zoomed inside them, where ggplot2's own are drawn.
.coverLimits <- function(self, range) {
    full <- .scaleCover(self, range)
    if (is.null(full)) range else range(c(full, range))
}

.coverBreaks <- function(self, limits) {
    full <- .scaleCover(self, self$range$range)
    zoomed <- is.null(full) || limits[1L] > full[1L] ||
        limits[2L] < full[length(full)]
    br <- if (zoomed) .scaleBreaksFun(self)(limits) else full
    if (!isTRUE(self$mastroDropBlankBreaks)) {
        return(br)
    }
    most <- self$mastroMost
    ok <- !is.na(br)
    if (is.null(most) || sum(ok) <= most) {
        return(br)
    }
    keep <- sort(.coverPickOrder(br[ok], most))
    br[which(ok)[keep]]
}

## A position scale the cover can be given: continuous numbers on their
## own scale (no log or date axis), with the limits and breaks ggplot2
## chooses (a scale the plot or the user gave limits or breaks keeps them;
## a number of breaks asked for, `n.breaks`, is kept as the number the
## cover starts from).
.isCoverable <- function(sc) {
    inherits(sc, "ScaleContinuousPosition") && is.null(sc$limits) &&
        inherits(sc$breaks, "waiver") &&
        identical(sc$get_transformation()$name, "identity")
}

## Whether a scale has the cover of an earlier fit (a plot is fitted
## again when it is saved at another size): its axis keeps the guide of
## that fit, and the scale is told the room of the new size.
.hasCover <- function(sc) {
    limits <- sc$limits
    inherits(limits, "ggproto_method") &&
        identical(environment(limits)$f, .coverLimits)
}

## How many tick labels the vertical axis of a panel `height` points
## tall has room for, at 1.6 times the size of its labels each (at least
## two inside combined figures, where sizes too tight for two labels are
## refused, and at least one on single plots so tiny unrefused facet rows
## do not stack two labels on top of each other).
.tickRoom <- function(thm, height, spanFrac = NULL, inPatchwork = FALSE) {
    el <- .textElement(thm, "axis.text.y")
    if (is.null(el)) {
        return(Inf)
    }
    floorN <- if (isTRUE(inPatchwork)) 2 else 1
    if (is.numeric(spanFrac) && isTRUE(spanFrac > 0 && spanFrac <= 1)) {
        return(max(floor(height * spanFrac / (1.25 * el$size + 1.5)) + 1, 2))
    }
    max(floor(height / (1.6 * el$size)), floorN)
}

.pairMinGapPt <- function(pos, widths, idx) {
    if (length(idx) < 2L) {
        return(Inf)
    }
    idx <- idx[order(pos[idx])]
    m <- length(idx)
    left <- idx[-m]
    right <- idx[-1L]
    min(pos[right] - pos[left] - (widths[left] + widths[right]) / 2)
}

.normTickInputs <- function(breaks, labels, lims) {
    labs <- trimws(as.character(labels))
    if (is.numeric(breaks) && length(breaks) == length(labs)) {
        ok <- is.finite(breaks) & nzchar(labs)
        ord <- order(breaks[ok])
        b <- breaks[ok][ord]
        labs <- labs[ok][ord]
    } else {
        labs <- labs[nzchar(labs)]
        b <- seq_along(labs)
        lims <- NULL
    }
    if (length(labs) < 2L) {
        return(NULL)
    }
    if (is.numeric(lims) && length(lims) == 2L && all(is.finite(lims))) {
        lims <- sort(lims)
    }
    if (!.validRange2(lims)) {
        lims <- range(b)
    }
    if (!.validRange2(lims)) {
        return(NULL)
    }
    list(b = b, labs = labs, lims = lims)
}

.twoLabelFallback <- function(inp, pos, w, zIdx) {
    idx2 <- .coverPickIndices(length(inp$labs), 2L, zIdx)
    g2 <- .pairMinGapPt(pos, w, idx2)
    frac <- (inp$b[idx2[2L]] - inp$b[idx2[1L]]) / diff(inp$lims)
    halfW <- (w[idx2[1L]] + w[idx2[2L]]) / 2
    need2 <- if (frac > 0) (halfW + 1.5) / frac else 0
    list(most = 2L, tooTight = isTRUE(g2 < 1.5), minTwoSpan = need2)
}

.findFittingTickCount <- function(pos, w, zIdx, gap) {
    n <- length(pos)
    for (k in seq.int(n, 2L, by = -1L)) {
        idx <- .coverPickIndices(n, k, zIdx)
        if (.pairMinGapPt(pos, w, idx) >= gap) {
            return(if (length(idx) == n) Inf else length(idx))
        }
    }
    NULL
}

## Largest subset chosen by .coverPickIndices() whose adjacent centered labels
## stay at least `gap` points apart across `spanPt`. Returns `most` (Inf when
## all fit, else >= 2), `tooTight` (TRUE when even two labels fall below 1.5 pt
## apart), and `minTwoSpan` (minimum `spanPt` for those two labels to clear).
.fitTickCount <- function(
    breaks, labels, spanPt, el, gap, lims = NULL, bold = FALSE
) {
    none <- list(most = Inf, tooTight = FALSE, minTwoSpan = 0)
    if (is.null(el) || !isTRUE(spanPt > 0) || length(labels) < 2L) {
        return(none)
    }
    inp <- .normTickInputs(breaks, labels, lims)
    if (is.null(inp)) {
        return(none)
    }
    pos <- (inp$b - inp$lims[1L]) / diff(inp$lims) * spanPt
    w <- .textWidthPt(inp$labs, el$size, bold)
    zIdx <- .zeroBreakIndices(inp$b)
    hit <- .findFittingTickCount(pos, w, zIdx, gap)
    if (!is.null(hit)) {
        return(list(most = hit, tooTight = FALSE, minTwoSpan = 0))
    }
    .twoLabelFallback(inp, pos, w, zIdx)
}

.fitColorbarRange <- function(origPt, targetPt, cb, el, canThin) {
    gap <- max(2.5, 0.35 * el$size)
    fit <- .fitTickCount(cb$breaks, cb$labels, targetPt, el, gap, cb$lims)
    if (is.finite(fit$most) && !isTRUE(canThin)) {
        return(list(targetPt = origPt, most = NULL))
    }
    if (isTRUE(fit$tooTight) && fit$minTwoSpan > targetPt) {
        targetPt <- min(origPt, fit$minTwoSpan)
        fit <- .fitTickCount(cb$breaks, cb$labels, targetPt, el, gap, cb$lims)
    }
    list(targetPt = targetPt, most = if (is.finite(fit$most)) fit$most)
}

.colorbarTarget <- function(origPt, capPt, cb, el, canThin) {
    targetPt <- min(origPt, capPt)
    if (is.null(cb) || is.null(el) || targetPt >= origPt - 0.1) {
        return(list(targetPt = targetPt, most = NULL))
    }
    .fitColorbarRange(origPt, targetPt, cb, el, canThin)
}

.capColorbarGuide <- function(
    g, capPt, pos, cb = NULL, el = NULL, canThin = TRUE
) {
    if (!inherits(g, "GuideColourbar") || pos %in% c("left", "right")) {
        return(NULL)
    }
    kw <- g$params$theme$legend.key.width
    curPt <- if (is.null(kw)) NA_real_ else .unitPt(kw, NA_real_)[1L]
    if (!isTRUE(curPt > 0)) {
        return(NULL)
    }
    origPt <- attr(kw, "mastroOrigPt") %||% curPt
    tgt <- .colorbarTarget(origPt, capPt, cb, el, canThin)
    guide <- if (abs(tgt$targetPt - curPt) >= 0.1) {
        newKw <- grid::unit(tgt$targetPt * 25.4 / 72.27, "mm")
        attr(newKw, "mastroOrigPt") <- origPt
        g2 <- ggplot2::ggproto(NULL, g)
        g2$params$theme$legend.key.width <- newKw
        g2
    }
    list(guide = guide, most = tgt$most)
}

.applyColorbarFit <- function(sc, res) {
    if (!is.null(res$guide)) {
        sc$guide <- res$guide
    }
    if (isTRUE(sc$mastroCbThinned) || !is.null(res$most)) {
        if (!isTRUE(sc$mastroCbThinned)) {
            sc$mastroLabels <- .unwrapScaleLabels(sc$labels)
            sc$labels <- .coverLabels
            sc$mastroCbThinned <- TRUE
        }
        sc$mastroMost <- res$most
    }
    sc
}

.colorbarScaleUpdate <- function(sc, cb, capPt, pos, el) {
    thinned <- isTRUE(sc$mastroCbThinned)
    canThin <- inherits(sc$labels, "waiver") || is.function(sc$labels) ||
        thinned
    res <- .capColorbarGuide(sc$guide, capPt, pos, cb, el, canThin)
    if (is.null(res)) {
        return(NULL)
    }
    if (!is.null(res$guide) || !is.null(res$most) || thinned) res
}

.fitColorbarWidth <- function(pn, thm, widthPt, inPatchwork, cbScales = NULL) {
    pos <- thm$legend.position %||% "right"
    skip <- !isTRUE(inPatchwork) || !isTRUE(widthPt > 0) ||
        !is.character(pos) || length(pos) != 1L
    if (skip) {
        return(pn)
    }
    capPt <- max(18 * 72.27 / 25.4, widthPt - 3 * 72.27 / 25.4)
    el <- .textElement(thm, "legend.text")
    nSc <- length(pn$scales$scales)
    reps <- lapply(seq_len(nSc), function(i) {
        cb <- if (i <= length(cbScales)) cbScales[[i]]
        .colorbarScaleUpdate(pn$scales$scales[[i]], cb, capPt, pos, el)
    })
    hit <- which(!vapply(reps, is.null, logical(1)))
    if (length(hit) == 0L) {
        return(pn)
    }
    scales <- pn$scales$clone()
    for (i in hit) {
        scales$scales[[i]] <- .applyColorbarFit(
            scales$scales[[i]]$clone(), reps[[i]]
        )
    }
    pn$scales <- scales
    pn
}

.tickRoomXElement <- function(thm, width, inPatchwork, isNumbers) {
    if (!isTRUE(inPatchwork) || !isTRUE(isNumbers)) {
        return(list(done = TRUE, out = list(most = NULL, tooTight = FALSE)))
    }
    el <- .textElement(thm, "axis.text.x")
    if (is.null(el) || !isTRUE(width > 0) || !isTRUE(el$angle == 0)) {
        return(list(done = TRUE, out = list(most = Inf, tooTight = FALSE)))
    }
    list(done = FALSE, el = el)
}

.tickRoomXInfo <- function(
    thm, width, ticks, inPatchwork, isNumbers, breaks = NULL, lims = NULL
) {
    chk <- .tickRoomXElement(thm, width, inPatchwork, isNumbers)
    if (chk$done) {
        return(chk$out)
    }
    gap <- max(2.5, 0.35 * chk$el$size)
    if (is.numeric(breaks) && length(breaks) == length(ticks) &&
            !is.null(lims)) {
        return(.fitTickCount(breaks, ticks, width, chk$el, gap, lims))
    }
    shown <- ticks[nzchar(trimws(as.character(ticks)))]
    if (length(shown) < 2L) {
        return(list(most = Inf, tooTight = FALSE))
    }
    .fitTickCount(NULL, shown, width / 1.1, chk$el, gap)
}

## How many tick labels a continuous horizontal floating axis inside a combined
## figure has room for without neighboring labels touching (at least two, or
## NULL outside combined figures / continuous axes so all labels stay).
.tickRoomX <- function(
    thm, width, ticks, inPatchwork, isNumbers, breaks = NULL, lims = NULL
) {
    .tickRoomXInfo(
        thm, width, ticks, inPatchwork, isNumbers, breaks, lims
    )$most
}

## A scale with the cover of a floating axis: limits and breaks that
## cover its data (.coverLimits(), .coverBreaks()), and labels of which
## its axis writes as many as it has room for (.coverLabels(); `most`,
## NULL for all). What the scale had is kept from the first fit on: the
## number of breaks it asked for (`n.breaks`, which ggplot2 would refuse
## to pass to breaks given as a function) and its labeling; labels
## given as text are left as they are.
.withCover <- function(sc, most) {
    if (!.hasCover(sc)) {
        sc$mastroAsked <- sc$n.breaks
        sc$n.breaks <- NULL
        own <- sc$labels
        if (inherits(own, "waiver") || is.function(own)) {
            sc$mastroLabels <- own
            sc$labels <- .coverLabels
        }
        sc$limits <- .coverLimits
        sc$breaks <- .coverBreaks
    }
    sc$mastroMost <- most
    sc
}

.hasUserOverlapGuide <- function(pn, sc, axis) {
    g <- pn$guides$guides[[axis]]
    if (inherits(g, "GuideAxis") &&
            !isTRUE(attr(g, "mastroFitAxisGuide"))) {
        return(isTRUE(g$params$check.overlap))
    }
    sg <- if (!is.null(sc)) sc$guide
    inherits(sg, "GuideAxis") && !isTRUE(attr(sg, "mastroFitAxisGuide")) &&
        isTRUE(sg$params$check.overlap)
}

## Adds `sc` to a plot's scales in place of the scale of the same aesthetics,
## which is taken out first: `add()` would do the same and announce it.
.replaceScale <- function(scales, sc) {
    scales$scales <- scales$scales[!scales$find(sc$aesthetics)]
    scales$add(sc)
    invisible(scales)
}

## Omit blank-labeled breaks at build time when a user-supplied axis guide sets
## check.overlap = TRUE, without altering the guide (grid stops drawing labels
## after the first "" when check.overlap is TRUE).
.syncUserOverlapBreaks <- function(pn) {
    shown <- tryCatch(.shownScales(pn), error = function(e) NULL)
    if (is.null(shown) || is.null(pn$scales)) {
        return(pn)
    }
    changed <- FALSE
    scales <- pn$scales$clone()
    for (axis in c("x", "y")) {
        sc <- scales$get_scales(shown[[axis]])
        if (is.null(sc) || !.hasCover(sc)) {
            next
        }
        want <- .hasUserOverlapGuide(pn, sc, axis)
        if (!identical(isTRUE(sc$mastroDropBlankBreaks), want)) {
            cp <- sc$clone()
            cp$mastroDropBlankBreaks <- want
            .replaceScale(scales, cp)
            changed <- TRUE
        }
    }
    if (changed) {
        pn$scales <- scales
    }
    pn
}

## Disable check.overlap on a fit-owned horizontal axis guide while
## .coverLabels() is actively thinning it: ggplot2 drops all labels when the
## first label is "" and check.overlap is TRUE.
.syncAxisGuideOverlap <- function(pn, axis, thinByScale) {
    g <- pn$guides$guides[[axis]]
    if (!inherits(g, "GuideAxis") || !isTRUE(attr(g, "mastroFitAxisGuide"))) {
        return(pn)
    }
    want <- !isTRUE(thinByScale)
    if (identical(isTRUE(g$params$check.overlap), want)) {
        return(pn)
    }
    g2 <- ggplot2::ggproto(NULL, g)
    g2$params$check.overlap <- want
    attr(g2, "mastroFitAxisGuide") <- TRUE
    pn + do.call(ggplot2::guides, stats::setNames(list(g2), axis))
}

## The scales of the floating axes of a panel, covering their data, and
## the scales an earlier fit covered. The axes are the drawn ones: on a
## flipped panel the horizontal axis shows the y scale. The scale of the
## vertical axis is told how many labels it has room for (`most`). Scales
## are copied before they change.
.coverAxes <- function(pn, info, floats, most = Inf, mostX = NULL) {
    shown <- .shownScales(pn)
    covered <- Filter(function(axis) {
        sc <- info$scales[[shown[[axis]]]]
        .hasCover(sc) || (floats[[axis]] && .isCoverable(sc))
    }, c("x", "y"))
    if (length(covered) == 0L) {
        return(pn)
    }
    scales <- pn$scales$clone()
    for (axis in covered) {
        aes <- shown[[axis]]
        sc <- pn$scales$get_scales(aes)
        sc <- if (!is.null(sc)) {
            sc$clone()
        } else if (identical(aes, "x")) {
            ggplot2::scale_x_continuous()
        } else {
            ggplot2::scale_y_continuous()
        }
        sc <- .withCover(sc, if (identical(axis, "y")) most else mostX)
        .replaceScale(scales, sc)
    }
    pn$scales <- scales
    if ("x" %in% covered) {
        pn <- .syncAxisGuideOverlap(pn, "x", isTRUE(is.finite(mostX)))
    }
    if (inherits(pn, "ggplot") && !inherits(pn, "mastroPlot")) {
        pn <- .asMastroPlot(pn)
        attr(pn, "mastroCoverOnly") <- TRUE
    }
    pn
}

## Facet titles wrapped to the width of their panel: the facet's labeller
## is followed by the wrapping (the labeller it was given is kept, for the
## next fit).
.fitStrips <- function(pn, thm, width) {
    labeller <- pn$facet$params$labeller
    el <- .textElement(thm, "strip.text")
    if (inherits(pn$facet, "FacetNull") || is.null(el)) {
        return(pn)
    }
    given <- attr(labeller, "mastroLabeller")
    if (is.null(given)) {
        given <- labeller
    }
    if (isTRUE(attr(given, "mastroPreWrapped"))) {
        return(pn)
    }
    apply <- if (is.character(given)) {
        get(given, envir = asNamespace("ggplot2"))
    } else {
        given
    }
    noEllip <- isTRUE(attr(given, "mastroNoEllipsis"))
    stripLines <- attr(given, "mastroStripLines")
    fitFn <- if (noEllip) .wrapText else .ellipsizeText
    wrapped <- function(labels, ...) {
        lapply(apply(labels, ...), function(col) {
            if (!is.character(col)) {
                return(col)
            }
            vapply(
                col, fitFn, character(1), room = .fitSlack * width,
                size = el$size, bold = el$bold, USE.NAMES = FALSE
            )
        })
    }
    attr(wrapped, "mastroLabeller") <- given
    if (noEllip) attr(wrapped, "mastroNoEllipsis") <- TRUE
    if (!is.null(stripLines)) attr(wrapped, "mastroStripLines") <- stripLines
    ## ggproto() reads its parent when a member is first fetched: it must
    ## not be read from `pn` after the copy has taken its place there.
    parent <- pn$facet
    facet <- ggplot2::ggproto(NULL, parent)
    facet$params$labeller <- wrapped
    pn$facet <- facet
    pn
}

## How far the y axis must run past the data so that `lines` lines of text
## of `size` points, drawn at the top of a panel `height` points tall, stay
## clear of the highest mark: the share of the panel the text takes (never
## more than 0.6), as an expansion of the data range, which already has
## 0.03 below.
.headroomExpansion <- function(lines, size, height) {
    share <- min(size * (1.2 * lines + 0.6) / height, 0.6)
    1.03 * share / (1 - share)
}

## Room at the top of the panel for text the plot prints there (the counts
## of a volcano, the bracket of a feature plot): `lines` of it, at the
## size of the text on the data. The y scale is copied before it changes.
## `was` is the expansion the last fit set: a y scale that no longer has
## it was replaced by the user and is left alone. Returns the panel and
## the expansion set.
.fitHeadroom <- function(pn, thm, lines, height, was) {
    el <- .textElement(thm, "axis.text")
    sc <- pn$scales$get_scales("y")
    users <- !is.null(was) && !is.null(sc) && !identical(sc$expand, was)
    if (is.null(lines) || is.null(el) || users) {
        return(list(panel = pn, expand = was))
    }
    sc <- if (is.null(sc)) ggplot2::scale_y_continuous() else sc$clone()
    if (isTRUE(sc$is_discrete())) {
        return(list(panel = pn, expand = was))
    }
    below <- if (is.numeric(sc$expand)) sc$expand[1L] else 0.03
    sc$expand <- ggplot2::expansion(
        mult = c(below, .headroomExpansion(lines, el$size, height))
    )
    scales <- pn$scales$clone()
    .replaceScale(scales, sc)
    pn$scales <- scales
    list(panel = pn, expand = sc$expand)
}

.ySpanWithExpand <- function(info, expand) {
    ok <- is.numeric(expand) && length(expand) >= 3L &&
        all(is.finite(expand[c(1L, 3L)]))
    if (ok) {
        expFrac <- 1 / (1 + expand[1L] + expand[3L])
        if (isTRUE(expFrac > 0 && expFrac <= 1)) {
            return(expFrac)
        }
    }
    info$ySpanFrac
}

.fitPanelAxes <- function(pn, info, floats, thm, fit, cell, expand = NULL) {
    xLabelsIn <- info$xRawTicks %||% info$xTicks
    mostX <- .tickRoomX(
        thm, fit$facetWidth, xLabelsIn, cell$inPatchwork, info$xNumbers,
        info$xBreaks, info$xLims
    )
    xTight <- isTRUE(.tickRoomXInfo(
        thm, fit$facetWidth, xLabelsIn, cell$inPatchwork, info$xNumbers,
        info$xBreaks, info$xLims
    )$tooTight)
    elY <- .textElement(thm, "axis.text.y")
    yTight <- isTRUE(cell$inPatchwork) && isTRUE(info$yNumbers) &&
        !is.null(elY) && isTRUE(fit$facetHeight < 2 * elY$size + 1)
    inPw <- isTRUE(cell$inPatchwork)
    yFrac <- if (inPw) .ySpanWithExpand(info, expand)
    mostY <- .tickRoom(
        thm, fit$facetHeight, spanFrac = yFrac, inPatchwork = inPw
    )
    pn <- .coverAxes(pn, info, floats, mostY, mostX = mostX)
    list(panel = pn, tickTooTight = xTight || yTight)
}

## One panel fitted to its cell: crowded tick labels turned (names) or
## thinned (numbers), labels and facet titles wrapped, legends laid out,
## and room left at the top for the text the plot prints there
## (`cell$headroom` lines). The panel keeps a record of the fit
## (`mastroLabels`): the labels it was given and what the fit set (turned
## tick labels, legend guides and place, the y expansion), so that the
## next fit starts from the text as generated and leaves alone whatever
## the user has changed since.
.fitPanel <- function(pn, cell) {
    info <- .builtPanelInfo(pn)
    if (is.null(info)) {
        return(pn)
    }
    record <- attr(pn, "mastroLabels")
    raw <- .rawLabels(pn$labels, record)
    userAxis <- attr(pn, "mastroUserAxis")
    hasScatter <- any(vapply(
        pn$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))
    rawForFit <- raw
    if (hasScatter) {
        rawForFit["caption"] <- list(
            .scatterResolveBaseCaption(pn, raw$caption)
        )
    }
    ticks <- .fitTickLabels(pn, info, cell, rawForFit, record$turned)
    pn <- ticks$panel
    thm <- if (is.null(ticks$theme)) .fitTheme(pn) else ticks$theme
    fit <- .fitPanelLabels(info, thm, cell, rawForFit, userAxis = userAxis)
    changed <- Filter(Negate(is.null), fit$labels)
    if (length(changed) > 0L) {
        pn <- pn + do.call(ggplot2::labs, changed)
    }
    legend <- .applyLegendFit(pn, info$legends, fit$legend, record)
    pn <- .fitColorbarWidth(
        legend$panel, thm, fit$facetWidth, cell$inPatchwork, info$cbScales
    )
    floats <- .floatingAxes(pn, thm, cell$axisCap)
    pn <- .fitAxisGuides(pn, info, floats)
    pn <- .fitStrips(pn, thm, fit$facetWidth)
    panelHeadroom <- cell$headroom %||%
        attr(pn, "mastroFigure")$defaults$headroom
    countW <- if (isTRUE(cell$inPatchwork)) fit$facetWidth else fit$panelWidth
    cc <- .fitCornerCounts(
        pn, countW, panelHeadroom,
        inPatchwork = isTRUE(cell$inPatchwork)
    )
    top <- .fitHeadroom(
        cc$panel, thm, cc$headroom, fit$facetHeight, record$expand
    )
    ax <- .fitPanelAxes(
        top$panel, info, floats, thm, fit, cell, expand = top$expand
    )
    pn <- ax$panel
    sc <- .fitScatterLabels(
        pn, fit$facetWidth, fit$facetHeight, cell, thm, raw, fit$labels,
        chromeNoCap = fit$chromeNoCap,
        inPatchwork = isTRUE(cell$inPatchwork)
    )
    pn <- sc$panel
    attr(pn, "mastroLabels") <- list(
        raw = sc$raw, fitted = sc$fitted, panelWidth = fit$panelWidth,
        panelHeight = fit$facetHeight, facetWidth = fit$facetWidth,
        yChrome = fit$yChrome,
        rowSpan = fit$facetHeight + (fit$chromeNoCap %||% 60) +
            .scatterKeyHeightPt(sc$fitted$caption, 8, 8),
        turned = ticks$turned, crowded = ticks$crowded,
        guides = legend$guides, wide = legend$wide, expand = top$expand,
        tickTooTight = ax$tickTooTight
    )
    if (isTRUE(cell$inPatchwork)) {
        cell$measuredW <- NULL
        cell$measuredH <- NULL
        attr(pn, "mastroFitCell") <- cell
    }
    pn
}

## The title, subtitle and caption of a patchwork (plot_annotation())
## wrapped to the width of the figure.
.fitAnnotation <- function(p, cell) {
    ann <- p$patches$annotation
    thm <- ggplot2::theme_get() + ann$theme
    base <- .textElement(thm, "text")$size
    inner <- cell$width - sum(
        .themeUnitPt(thm, "plot.margin", base / 2)[c(2L, 4L)]
    )
    raw <- .rawLabels(ann, attr(p, "mastroAnnotation"))
    lay <- list(
        inner = inner, inset = 0, around = inner, height = inner,
        panelLeft = 0, panelRight = inner
    )
    fit <- .wrapLabels(raw, lay, thm)
    for (nm in c("title", "subtitle", "caption")) {
        if (!is.null(fit[[nm]])) {
            p$patches$annotation[[nm]] <- fit[[nm]]
        }
    }
    attr(p, "mastroAnnotation") <- list(raw = raw, fitted = fit)
    p
}

.isPatchworkContainer <- function(x) {
    inherits(x, "patchwork") && length(x$patches$plots) > 0L
}

.patchworkGrid <- function(n, lay) {
    des <- lay$design
    if (is.list(des) && all(c("t", "l", "b", "r") %in% names(des)) &&
            length(des$t) > 0L) {
        return(list(
            nrow = as.integer(max(des$b, na.rm = TRUE)),
            ncol = as.integer(max(des$r, na.rm = TRUE)),
            design = des, byrow = TRUE
        ))
    }
    dims <- ggplot2::wrap_dims(n, nrow = lay$nrow, ncol = lay$ncol)
    list(
        nrow = as.integer(dims[1L]), ncol = as.integer(dims[2L]),
        design = NULL, byrow = !isFALSE(lay$byrow)
    )
}

.patchworkCellPos <- function(k, grid) {
    des <- grid$design
    if (!is.null(des) && k <= length(des$t)) {
        return(list(
            t = as.integer(des$t[k]), b = as.integer(des$b[k]),
            l = as.integer(des$l[k]), r = as.integer(des$r[k])
        ))
    }
    if (isTRUE(grid$byrow)) {
        row <- (k - 1L) %/% grid$ncol + 1L
        col <- (k - 1L) %% grid$ncol + 1L
    } else {
        col <- (k - 1L) %/% grid$nrow + 1L
        row <- (k - 1L) %% grid$nrow + 1L
    }
    list(t = row, b = row, l = col, r = col)
}

.patchworkLeafPanels <- function(p) {
    if (!.isPatchworkContainer(p)) {
        return(if (inherits(p, "plot_filler")) list() else list(p))
    }
    kids <- unlist(
        lapply(p$patches$plots, .patchworkLeafPanels),
        recursive = FALSE
    )
    if (inherits(p, "plot_filler")) {
        return(kids)
    }
    tail <- p
    tail$patches <- NULL
    class(tail) <- setdiff(class(tail), "patchwork")
    c(kids, list(tail))
}

## The cell of each panel of a patchwork laid out in a grid: the figure
## less the annotation's titles and the collected legend, divided by the
## layout's relative widths and heights.
.patchCells <- function(p, cell) {
    hasTail <- !inherits(p, "plot_filler")
    n <- length(p$patches$plots) + if (hasTail) 1L else 0L
    lay <- p$patches$layout
    grid <- .patchworkGrid(n, lay)
    share <- function(rel, k) {
        ## Sizes that are not all numbers count as equal ones.
        rel <- suppressWarnings(as.numeric(rel))
        rel <- if (length(rel) == 0L || anyNA(rel)) 1 else rel
        rel <- rep_len(rel, k)
        rel / sum(rel)
    }
    thm <- ggplot2::theme_get() + p$patches$annotation$theme
    el <- function(name) .textElement(thm, name)
    half <- el("text")$size / 2
    ann <- p$patches$annotation
    used <- .blockHeight(el("plot.title"), .lineCount(ann$title), half) +
        .blockHeight(el("plot.subtitle"), .lineCount(ann$subtitle), half) +
        .blockHeight(el("plot.caption"), .lineCount(ann$caption), half)
    if (identical(lay$guides, "collect")) {
        used <- used + 6 * half + .themeUnitPt(thm, "legend.key.size", 17.28)
    }
    widths <- share(lay$widths, grid$ncol) * cell$width
    heights <- share(lay$heights, grid$nrow) * (cell$height - used)
    lapply(seq_len(n), function(k) {
        pos <- .patchworkCellPos(k, grid)
        wSpan <- sum(widths[seq.int(pos$l, min(pos$r, grid$ncol))])
        hSpan <- sum(heights[seq.int(pos$t, min(pos$b, grid$nrow))])
        list(
            width = wSpan, height = hSpan,
            figWidth = cell$figWidth %||% cell$width,
            axisCap = cell$axisCap,
            inPatchwork = TRUE,
            row = pos$t, rowEnd = pos$b, col = pos$l, colEnd = pos$r
        )
    })
}

## Every panel of a patchwork fitted to its cell: its axis titles and
## legends, and its own title, subtitle and caption (those of plots
## composed with `+` or wrap_plots()), which are drawn in its cell.
.fitPatchPanels <- function(p, cells) {
    n <- length(p$patches$plots)
    for (k in seq_len(n)) {
        child <- p$patches$plots[[k]]
        p$patches$plots[[k]] <- if (.isPatchworkContainer(child)) {
            .fitPatchwork(child, cells[[k]])
        } else {
            .fitPanel(child, cells[[k]])
        }
    }
    if (inherits(p, "plot_filler")) p else .fitPanel(p, cells[[n + 1L]])
}
.refitPatchRow <- function(p, cells, idx, pHeights, n) {
    minH <- min(pHeights[idx])
    for (k in idx) {
        if (pHeights[k] > minH + 4) {
            cl <- c(cells[[k]], list(rowPanelHeight = minH))
            if (k <= n) {
                p$patches$plots[[k]] <- .fitPanel(p$patches$plots[[k]], cl)
            } else {
                p <- .fitPanel(p, cl)
            }
        }
    }
    p
}

.patchLeafHeight <- function(pn, isLeaf) {
    h <- if (isLeaf) attr(pn, "mastroLabels")$panelHeight
    if (is.null(h) || !is.finite(h)) NA_real_ else h
}

## When two or more single-row panels share a row in a patchwork, patchwork
## gives every panel in that row the shortest panel height, which also narrows
## any fixed-aspect sibling. Refit taller siblings in that row to match.
.syncPatchRowHeights <- function(p, cells) {
    n <- length(p$patches$plots)
    hasTail <- !inherits(p, "plot_filler")
    nAll <- n + if (hasTail) 1L else 0L
    panels <- if (hasTail) c(p$patches$plots, list(p)) else p$patches$plots
    rows <- vapply(cells, function(cl) {
        if (identical(cl$row, cl$rowEnd)) as.integer(cl$row) else NA_integer_
    }, integer(1))
    isLeaf <- vapply(seq_len(nAll), function(k) {
        (hasTail && k == nAll) || !.isPatchworkContainer(panels[[k]])
    }, logical(1))
    pHeights <- vapply(seq_len(nAll), function(k) {
        .patchLeafHeight(panels[[k]], isLeaf[k])
    }, numeric(1))
    for (r in unique(rows[!is.na(rows)])) {
        idx <- which(rows == r & isLeaf & is.finite(pHeights))
        if (length(idx) >= 2L) {
            p <- .refitPatchRow(p, cells, idx, pHeights, n)
        }
    }
    p
}

.patchLeafColSpan <- function(pn, isLeaf) {
    lbl <- if (isLeaf) attr(pn, "mastroLabels")
    fw <- lbl$facetWidth
    if (is.null(fw) || !is.finite(fw)) {
        return(NA_real_)
    }
    fw + (lbl$yChrome %||% 24) + 12
}

.patchLeafRowSpan <- function(pn, isLeaf) {
    lbl <- if (isLeaf) attr(pn, "mastroLabels")
    rs <- lbl$rowSpan
    if (is.null(rs) || !is.finite(rs)) NA_real_ else rs
}

.refitNestedDim <- function(p, cells, nestIdx, limVal, dimNm) {
    for (k in nestIdx) {
        if (cells[[k]][[dimNm]] > limVal + 12) {
            cl <- cells[[k]]
            cl[[dimNm]] <- max(limVal, 80)
            p$patches$plots[[k]] <- .fitPatchwork(p$patches$plots[[k]], cl)
        }
    }
    p
}

.syncPatchNestedAxis <- function(p, cells, groups, isLeaf, spans, n, dimNm) {
    for (gIdx in unique(groups[!is.na(groups)])) {
        leafSpans <- spans[groups == gIdx & isLeaf & is.finite(spans)]
        nestIdx <- which(groups == gIdx & !isLeaf & seq_along(groups) <= n)
        if (length(leafSpans) > 0L && length(nestIdx) > 0L) {
            p <- .refitNestedDim(p, cells, nestIdx, min(leafSpans), dimNm)
        }
    }
    p
}

## A nested patchwork sharing a column or row with a narrower/shorter
## fixed-aspect leaf panel (e.g. `(p | p) / p` or `p | (p / p)`) is compressed
## to that leaf panel's span by patchwork; refit the nested child to match.
.syncPatchNestedWidths <- function(p, cells) {
    n <- length(p$patches$plots)
    hasTail <- !inherits(p, "plot_filler")
    nAll <- n + if (hasTail) 1L else 0L
    panels <- if (hasTail) c(p$patches$plots, list(p)) else p$patches$plots
    isLeaf <- vapply(seq_len(nAll), function(k) {
        (hasTail && k == nAll) || !.isPatchworkContainer(panels[[k]])
    }, logical(1))
    cols <- vapply(cells, function(cl) {
        if (identical(cl$col, cl$colEnd)) as.integer(cl$col) else NA_integer_
    }, integer(1))
    rows <- vapply(cells, function(cl) {
        if (identical(cl$row, cl$rowEnd)) as.integer(cl$row) else NA_integer_
    }, integer(1))
    cSpans <- vapply(seq_len(nAll), function(k) {
        .patchLeafColSpan(panels[[k]], isLeaf[k])
    }, numeric(1))
    rSpans <- vapply(seq_len(nAll), function(k) {
        .patchLeafRowSpan(panels[[k]], isLeaf[k])
    }, numeric(1))
    p <- .syncPatchNestedAxis(p, cells, cols, isLeaf, cSpans, n, "width")
    .syncPatchNestedAxis(p, cells, rows, isLeaf, rSpans, n, "height")
}

## A patchwork fitted: its own titles to the figure, each panel to its
## cell. Collected legends are drawn once, centered on the panel areas,
## which patchwork aligns: their room is the narrowest panel area of a
## first fit, and the panels are fitted again with it.
.fitPatchwork <- function(p, cell) {
    p <- .fitAnnotation(p, cell)
    cells <- .patchCells(p, cell)
    p <- .fitPatchPanels(p, cells)
    p <- .syncPatchRowHeights(p, cells)
    p <- .syncPatchNestedWidths(p, cells)
    if (!identical(p$patches$layout$guides, "collect")) {
        return(p)
    }
    widths <- vapply(.patchworkLeafPanels(p), function(pn) {
        w <- attr(pn, "mastroLabels")$panelWidth
        if (is.null(w)) NA_real_ else w
    }, numeric(1))
    room <- min(widths, na.rm = TRUE)
    cells <- lapply(cells, function(cl) c(cl, list(collected = room)))
    p <- .fitPatchPanels(p, cells)
    p <- .syncPatchRowHeights(p, cells)
    .syncPatchNestedWidths(p, cells)
}

.naturalAspectOf <- function(p, info, thm) {
    aspect <- thm$aspect.ratio
    if (is.null(aspect)) {
        aspect <- info$aspect
    }
    ok <- is.numeric(aspect) && length(aspect) == 1L &&
        is.finite(aspect) && aspect > 0
    if (ok) aspect else NULL
}

.naturalUprightXAxis <- function(thm, info, record, availW, xAxis) {
    if (is.null(record) || !isTRUE(record$turned > 0) || !info$xDiscrete) {
        return(xAxis)
    }
    elX <- .textElement(thm, "axis.text.x")
    if (is.null(elX)) {
        return(xAxis)
    }
    wTick <- .widestLinePt(info$xTicks, elX$size, elX$bold)
    step <- (availW / info$nCol) / max(info$xCount, 1L)
    if (wTick + 0.6 * elX$size > step) {
        return(xAxis)
    }
    nLn <- max(vapply(info$xTicks, .lineCount, integer(1)), 1L)
    tall <- elX$size * (1.15 + 0.9 * (nLn - 1L))
    .themeUnitPt(thm, "axis.ticks.length", 2.75) + tall + 0.4 * elX$size
}

.naturalScatterCaptionLines <- function(p, thm, cell, sp, fallback) {
    idx <- which(vapply(
        p$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))
    if (length(idx) == 0L) {
        return(fallback)
    }
    lay <- p$layers[[idx[1L]]]
    prev <- lay$mastroScatterFitted
    directDrawn <- !isTRUE(prev$numbered) && length(prev$keptIds) > 0L
    if (is.null(prev) || directDrawn) {
        return(fallback)
    }
    spec <- lay$mastroScatterSpec
    win <- .scatterVisibleWindow(p, spec)
    visIds <- .scatterInWindowIds(
        spec$df, spec$xy, spec$ids, win$xlim, win$ylim
    )
    kFull <- .scatterLabelCap(length(visIds), sp$width)
    if (kFull == 0L) {
        return(fallback)
    }
    elCap <- .textElement(thm, "plot.caption")
    capSize <- if (is.null(elCap)) 7 else elCap$size
    capBold <- isTRUE(elCap$bold)
    capRoom <- max(0.88 * cell$inner, 50)
    fullKey <- .wrapScatterKey(
        visIds[seq_len(kFull)], length(spec$ids),
        roomPt = capRoom, sizePt = capSize, bold = capBold
    )
    baseCap <- .scatterResolveBaseCaption(p)
    baseWrapped <- if (!is.null(baseCap) && nzchar(baseCap)) {
        .wrapText(baseCap, capRoom, capSize, capBold)
    } else {
        NULL
    }
    fullCap <- .scatterCombineCaption(baseWrapped, fullKey)
    max(fallback, .lineCount(fullCap))
}

.naturalChromePt <- function(p, info, thm, sp, pt) {
    cell <- list(
        width = sp$width * pt, height = sp$height * pt,
        inner = sp$width * pt
    )
    record <- attr(p, "mastroLabels")
    raw <- .rawLabels(p$labels, record)
    base <- .textElement(thm, "text")$size
    half <- base / 2
    m <- .themeUnitPt(thm, "plot.margin", half)
    cell$inner <- cell$width - m[2L] - m[4L]
    el <- function(name) .textElement(thm, name)
    lblSrc <- if (is.null(record$fitted)) raw else record$fitted
    lines <- stats::setNames(
        vapply(.labelNames, function(nm) .lineCount(lblSrc[[nm]]), integer(1)),
        .labelNames
    )
    lines[["caption"]] <- .naturalScatterCaptionLines(
        p, thm, cell, sp, lines[["caption"]]
    )
    legend <- .legendRoom(info, thm, cell, cell$inner)
    yAxis <- .axisExtent(thm, "y", info$yRawTicks %||% info$yTicks)
    yTitle <- .blockHeight(el("axis.title.y"), lines[["y"]], half / 2)
    availW <- cell$inner - yTitle - legend$side - (info$nCol - 1L) * half -
        yAxis * if (info$freeY) info$nCol else 1L
    if (!is.finite(availW) || availW <= base) {
        return(NULL)
    }
    xAxis <- .naturalUprightXAxis(
        thm, info, record, availW, .axisExtent(thm, "x", info$xTicks)
    )
    stripLn <- attr(p$facet$params$labeller, "mastroStripLines") %||% 1L
    strip <- if (info$strips) {
        .blockHeight(el("strip.text"), stripLn, 0.8 * base)
    } else {
        0
    }
    top <- .blockHeight(el("plot.title"), lines[["title"]], half) +
        .blockHeight(el("plot.subtitle"), lines[["subtitle"]], half)
    bottom <- .blockHeight(el("plot.caption"), lines[["caption"]], half) +
        .blockHeight(el("axis.title.x"), lines[["x"]], half / 2)
    chromeH <- m[1L] + m[3L] + top + bottom + legend$stack +
        (info$nRow - 1L) * half + strip * info$nRow +
        xAxis * if (info$freeX) info$nRow else 1L
    list(availW = availW, chromeH = chromeH)
}

.naturalHeightValue <- function(aspect, met, info, sp, pt) {
    neededPanelH <- aspect * (met$availW / info$nCol) * info$nRow
    hMm <- round((neededPanelH + met$chromeH) / pt, 1)
    maxH <- if (!is.null(sp$maxHeight) && is.finite(sp$maxHeight)) {
        sp$maxHeight
    } else if (identical(sp$preset, "nature")) {
        170
    } else {
        220
    }
    if (!is.finite(hMm) || hMm <= sp$height + 1) {
        return(NULL)
    }
    min(hMm, maxH)
}

## Natural file height (mm) for a fixed-aspect single-panel (or faceted) plot
## when the user did not fix `height` or `aspectRatio` on `spec`: expands the
## saved height so a square (or fixed-ratio) panel fills the column width
## instead of leaving wide blank left/right margins in a landscape file.
.naturalPanelHeight <- function(p, sp) {
    if (isTRUE(attr(sp, "heightExplicit")) ||
            (inherits(p, "patchwork") && length(p$patches$plots) > 0L)) {
        return(NULL)
    }
    info <- .builtPanelInfo(p)
    if (is.null(info)) {
        return(NULL)
    }
    thm <- .fitTheme(p)
    aspect <- .naturalAspectOf(p, info, thm)
    if (is.null(aspect)) {
        return(NULL)
    }
    pt <- 72.27 / 25.4
    met <- .naturalChromePt(p, info, thm, sp, pt)
    if (is.null(met)) {
        return(NULL)
    }
    .naturalHeightValue(aspect, met, info, sp, pt)
}

.leafDimMatches <- function(leaf, d, tol = 4) {
    lbl <- attr(leaf, "mastroLabels")
    if (!isTRUE(d[["w"]] > 0) || !isTRUE(d[["h"]] > 0) || is.null(lbl)) {
        return(TRUE)
    }
    dw <- abs((lbl$facetWidth %||% NA_real_) - d[["w"]])
    dh <- abs((lbl$panelHeight %||% NA_real_) - d[["h"]])
    !is.na(dw) && !is.na(dh) && dw <= tol && dh <= tol
}

.fitOneMeasuredLeaf <- function(pn, dims, st, tol = 4) {
    if (inherits(pn, "plot_filler")) {
        return(pn)
    }
    st$i <- st$i + 1L
    d <- dims[[st$i]]
    cl <- attr(pn, "mastroFitCell")
    if (is.null(cl) || .leafDimMatches(pn, d, tol)) {
        return(pn)
    }
    .fitPanel(pn, c(cl, list(measuredW = d[["w"]], measuredH = d[["h"]])))
}

.applyMeasuredLeaves <- function(p, dims, st, tol = 4) {
    if (!.isPatchworkContainer(p)) {
        return(.fitOneMeasuredLeaf(p, dims, st, tol))
    }
    for (k in seq_along(p$patches$plots)) {
        p$patches$plots[[k]] <- .applyMeasuredLeaves(
            p$patches$plots[[k]], dims, st, tol
        )
    }
    .fitOneMeasuredLeaf(p, dims, st, tol)
}

.patchDimsConverged <- function(leaves, leafPt, tol = 4) {
    all(vapply(seq_along(leaves), function(i) {
        .leafDimMatches(leaves[[i]], leafPt[[i]], tol)
    }, logical(1)))
}

## Re-fit combined-figure leaves to the panel rectangles patchwork actually
## draws at `wMm` x `hMm`, stopping once every leaf matches within 4 pt.
.syncPatchMeasured <- function(p, wMm, hMm, initial = NULL, maxIter = 2L) {
    res <- initial
    for (iter in seq_len(maxIter)) {
        if (is.null(res)) {
            res <- .patchworkPanelDimsPt(p, wMm, hMm)
        }
        leaves <- .patchworkLeafPanels(p)
        if (is.null(res) || length(res$leafPt) != length(leaves)) {
            break
        }
        if (.patchDimsConverged(leaves, res$leafPt)) {
            break
        }
        st <- new.env(parent = emptyenv())
        st$i <- 0L
        p <- .applyMeasuredLeaves(p, res$leafPt, st)
        res <- .patchworkPanelDimsPt(p, wMm, hMm)
    }
    list(plot = p, dims = res)
}

## A figure fitted to the size of `sp`: text wrapped, legends laid out, the
## axes given the guide of the style of `sp`.
## Called by the finisher and again by saveFigure() for the size it saves
## at. `headroom` is the number of lines of text the plot prints at the top
## of its panel (a plot's default; NULL for none). A figure that cannot be
## measured is returned as it is. Names that do not fit even turned are
## reported once the figure is fitted (.warnCrowdedTicks()).
.fitFigure <- function(p, sp, headroom = NULL, measurePanels = TRUE) {
    pt <- 72.27 / 25.4
    cell <- list(
        width = sp$width * pt, height = sp$height * pt, headroom = headroom,
        axisCap = .styleOf(sp)$axisCap,
        heightFixed = isTRUE(attr(sp, "heightExplicit"))
    )
    nested <- inherits(p, "patchwork") && length(p$patches$plots) > 0L
    fitted <- tryCatch(
        if (nested) .fitPatchwork(p, cell) else .fitPanel(p, cell),
        error = function(e) NULL
    )
    if (is.null(fitted)) {
        return(p)
    }
    if (nested && isTRUE(measurePanels)) {
        fitted <- .syncPatchMeasured(fitted, sp$width, sp$height)$plot
    }
    .warnCrowdedTicks(fitted)
    fitted
}
