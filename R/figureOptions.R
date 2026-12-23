#' @include figureSpec.R
#' @include figureLabels.R
NULL

## The options shared by every plot function: one help topic for
## `@inheritParams figureOptions`, the validation and resolution of the
## options (`.figureOptions()`), the finisher every plot function calls last
## (`.finishFigure()`), and the helpers of the options that only some plots
## honor (order, labels, highlight, samples).

#' Options shared by every MastroLab plot function
#'
#' Every MastroLab plot function has the styling and layout arguments below
#' (`title` through `spec`) with these names and default `NULL`, meaning "the
#' default of the style and of the plot". The last four arguments (`order`,
#' `labels`, `highlight`, and `samples`) appear only on plots where they apply,
#' and a plot's default for `labels` is stated on its own help page (`10L`,
#' `0L`, or `NULL`). The plot stays a `ggplot2` or `patchwork` object, so
#' further layers and themes can be added with `+`.
#'
#' @param title,subtitle,caption Text above and below the figure. `NULL`
#'     (default): the text the plot generates. A string: that text. `FALSE`:
#'     none. On a figure of several panels they are the figure's own. Text
#'     wider than the figure is wrapped between words (see "Text and
#'     legends that fit").
#' @param xlab,ylab Axis titles, by the same rule. On a figure of several
#'     panels they apply to every panel.
#' @param colors Colors of the groups or classes of the plot: a named
#'     vector (by group) or an unnamed one (in group order). Overrides
#'     `palette`. Plots of a two-group contrast color "up" with the
#'     numerator group's color and "down" with the denominator group's.
#' @param palette A palette for this plot only (see `mastroPalette()`). Named
#'     palettes are `"mastro"`, `"okabeIto"`, and `"tolBright"`. Color-map
#'     palettes are `"plasma"` and `"viridis"`.
#'     `NULL`: the spec's palette. Groups take colors by position in the
#'     levels of the grouping column, so a group has one color in every
#'     figure. Ordered values (a color bar) are drawn in plasma, or in
#'     viridis with `palette = "viridis"`.
#' @param style A style for this plot only (see `figureSpec()`). House styles
#'     are `"mastro"` and `"ring"`. Plain styles are `"bold"`, `"modern"`,
#'     `"journal"`, and `"prism"`. `NULL`:
#'     the spec's style (`"mastro"` unless changed).
#' @param legend Position of the legend: `"right"`, `"bottom"`, `"top"`, or
#'     `"left"`. Pass `"none"` to hide the legend. `NULL`: the plot's default
#'     (its help page says it), else the style's (below the panel). Above or
#'     below the panel
#'     the keys take as many rows as the width of the figure needs, with
#'     the legend's title above them. A plot that names its groups on the
#'     plot (see "The house styles") draws its legend again when `legend`
#'     is given.
#' @param fontSize Base text size in points; the title is 1.1 times and axis
#'     text 0.9 times it. `NULL`: the spec's base size.
#' @param pointSize Size of the points (`ggplot2` size). Other points of the
#'     plot keep their proportion to it. `NULL`: the style's size (the spec's
#'     base text size / 5, times 1.35 in Mastro, Ring, and Bold, 1.15 in
#'     Modern, and 1 in Journal and Prism).
#' @param pointAlpha Opacity of the points, from 0 to 1. `NULL`: the plot's
#'     default (opaque unless its help page says otherwise). It is not
#'     called `alpha` because `alpha` is the significance cutoff of the plots
#'     that have one.
#' @param pointEdge Edge of the points. `NULL` uses the style's default.
#'     Mastro and Bold draw a thin black edge (half the spec's line weight).
#'     Ring draws a ring of the point's own color (3.3 times the line weight)
#'     around a disc of that color at 0.3 opacity. Modern, Journal and Prism
#'     use none. A color draws an edge of that color, in place of the ring
#'     too. `FALSE`: none. De-emphasized points (light gray, such as "not
#'     significant") keep a gray edge one step darker than their fill whenever
#'     points have an edge.
#' @param aspect Shape of the panel: its height divided by its width. `NULL`:
#'     the plot's default, given on its help page (square, 1, for scatter
#'     plots and the feature box plots; free for series over injection order,
#'     cumulative curves, bar charts, interval plots, histograms and
#'     heatmaps). A number: that shape. `FALSE`: free. This is not
#'     `figureSpec(aspectRatio =)`, which sets the height of a saved file
#'     from its width.
#' @param xlim,ylim Two increasing numbers: the range shown on the x or y
#'     axis. Zooms without dropping data (box plots and other summaries
#'     still use every value). `NULL`: the range of the data.
#' @param relabel Optional named character vector replacing displayed labels on
#'     axes, legends, facet strips, or contrast titles (`c(old = "New")`)
#'     without changing `plotData()`. `NULL` uses the built-in reader-facing
#'     labels.
#' @param tag Optional single string (such as `"a"`, `"b"`, or `"(A)"`) adding
#'     a panel label in the top-left corner styled for the journal preset (8 pt
#'     bold upright for `"nature"`). `NULL` or `FALSE`: no panel tag.
#' @param spec A `figureSpec()` or preset name for this plot. `NULL`: the
#'     session default (`setFigureDefaults()`).
#' @param order The order of the groups, in plots with a group axis or group
#'     colors: a character vector of group names; the named groups come
#'     first, in that order, and the others follow. Colors follow the order:
#'     the first group takes the first color.
#' @param labels Which features are labeled on scatter plots: a whole number
#'     (how many of the strongest features; `0` for none) or a character
#'     vector of feature names. When `ggrepel` is installed and all requested
#'     names fit cleanly inside the panel without colliding with points or
#'     each other (including up to three long names with a white halo on
#'     figures at least 110 mm wide), names are drawn directly at their points.
#'     Otherwise, features are marked with bold white-halo numbers placed by
#'     `ggrepel` (or non-overlapping plain numbers without `ggrepel`) and a
#'     wrapped numbered key below the panel; when panel size or `xlim`/`ylim`
#'     leaves room for fewer features, the key states how many of the
#'     requested features are shown. `saveFigure()` draws combined figures
#'     without feature labels or keys, unless `applyTheme = FALSE`; single
#'     plots keep them. A combined figure that is printed, knitted or saved
#'     with `ggplot2::ggsave()` keeps the labels and keys of its plots.
#' @param highlight Optional character vector of feature names, drawn on top
#'     with a black ring.
#' @param samples Which sample types to draw, in plots of samples: a
#'     character vector of sample types (such as `c("study", "pooledQC")`).
#'     `NULL`: every sample the plot draws. The plot's data (`plotData()`)
#'     keep every sample.
#'
#' @section Precedence:
#' Lowest to highest: the style, the session default
#' (`setFigureDefaults()`), `spec`, and the arguments of the call.
#'
#' @section The house styles:
#' `"mastro"` (the default) and `"ring"` share Bold's weights and add forms of
#' their own.
#'
#' - Axes stop at the first and last tick. Continuous axis breaks extend to
#'   cover the data, plus room for group names where groups are named on the
#'   plot. Where they
#'   cannot be (an axis with limits or breaks of its own, a zoomed plot)
#'   and a mark lies beyond the last tick, the line runs on to the edge of
#'   the panel at that end. On a short vertical axis every second or third
#'   tick is labeled, so that the labels do not touch. A heatmap has no
#'   axis lines in any style.
#' - The plot's family ("Quality control", "Assessment", "Comparison of
#'   groups", "Model" or "Robustness") stands above the title in plum. Mastro
#'   places it under a short rule and Ring places it in a tag. `title = FALSE`
#'   removes it with the title.
#' - Counts printed on a plot stand in pills of their class color. Groups on
#'   a scores plot, and sample roles on the QC scores plot, are named on the
#'   plot in color pills beside their points (placed by `ggrepel`). When
#'   feature names are drawn directly on a scatter plot (rather than as
#'   numbered points with a key below), they keep clear of every point.
#' - Mastro draws the values of a feature per group as a median bar with a
#'   line from the first to the third quartile, bars of one series as
#'   lollipops and heatmaps as separate cards.
#' - Ring draws points as a tinted disc inside a ring of their color and two
#'   cut-offs as a shaded band. It draws per-group feature values as a rain
#'   cloud (points, median and quartiles, half the density of the points),
#'   bars with a rounded end holding the value, and heatmaps as discs
#'   whose size repeats the value.
#'
#' A form that needs room falls back to what Bold draws. In a figure
#' narrower than 100 mm (the single columns of the journal presets) counts
#' are plain text, groups are in the legend, feature labels use bold numbers
#' with a wrapped key below when direct names do not fit, and the values of
#' a heatmap stand on cards.
#' Groups also move to the legend without `ggrepel`, with more than six
#' groups, when the call gives `legend`, or when a group is scattered over
#' the plot (for example across many islands of an embedding). They also move
#' to the legend when no
#' placement keeps every name inside the panel, clear of all points, and
#' nearer its own group than any other. A name stands beside the largest clump
#' of its group (points less than a quarter of the plot's range from the next
#' one), which must hold at least a third of the group. A group that lies
#' in two places (two batches) is named beside the larger one. A group
#' without a point inside `xlim` and `ylim` has no name. A rain cloud
#' needs at least 8 values in every group and 10 mm of figure width for
#' each group; otherwise it is a median bar. A bar of zero has no mark in
#' any style. The data behind a plot (`plotData()`)
#' are the same in every style.
#'
#' @section Text and legends that fit:
#' Every plot is fitted to the width and height of `spec`. The title,
#' subtitle, and caption wrap to the figure width (in `"prism"`, which places
#' them on the panel, to the room available from the panel), while axis and
#' facet titles wrap to the panel. A legend above or below the panel is laid
#' out in rows. Overlapping tick labels on a discrete x axis are turned by
#' 45 or 90 degrees, and plots that print text at the top of the panel (such
#' as volcano counts) leave room for it. Text is broken between words only.
#' The room is estimated from the figure size and the text sizes, with the
#' character widths of Helvetica; a plot printed in a window of another size
#' than its `spec` is fitted to the `spec`, not to the window. What cannot
#' fit a small figure (twenty feature names on an axis 40 mm tall) is not
#' shrunk: give the figure more height (`figureSpec(height = )` or
#' `aspectRatio`). Names on the x axis that still overlap when turned by 90
#' degrees are not dropped or shortened. Instead, a `mastro_warning_input`
#' reports the overlap and what would make them fit (a wider or taller
#' figure, fewer features or groups, or shorter names).
#'
#' @section Saving:
#' The plot keeps a record of its spec and options. `saveFigure()` takes the
#' sizes of the file (width, height, text size, line weight, resolution) from
#' its own `spec`, and keeps the plot's style, palette and options; `fontSize`
#' and `pointSize` given in the plot call are kept too. Text and legends are
#' fitted again for the size of the file, from the text as generated, so a
#' plot drawn at one size can be saved at another. In plots composed side by
#' side or stacked (`p1 + p2`, `patchwork::wrap_plots()`), each panel's own
#' title, subtitle and caption are fitted to that panel's part of the file.
#' When a house-style plot made at a larger size is saved to a file narrower
#' than 100 mm, it switches to the compact forms as if made at that size.
#' Counts become plain text, groups move to the legend, feature labels use
#' bold numbers with a wrapped key below when direct names do not fit, and
#' heatmap values stand on cards; only a rain cloud stays as drawn.
#'
#' @usage
#' ## Arguments of the MastroLab plot functions, passed for example as
#' ## plotVolcano(x, style = "journal", legend = "bottom")
#'
#' @return No value; this page documents arguments.
#'
#' @family figures
#' @seealso `figureSpec()`, `setFigureDefaults()`, `mastroPalette()`,
#'     `saveFigure()`, and the website article
#'     `r .articleLink("figures-and-reporting")`.
#' @name figureOptions
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch", verbose = FALSE
#' )
#' plotVolcano(ex, title = "Treated vs control", style = "journal",
#'     legend = "bottom", labels = 5)
NULL

## The universal plot arguments in canonical order (with `pointAlpha` and
## `pointEdge` next to `pointSize`).
.figureOptionNames <- c(
    "title", "subtitle", "caption", "xlab", "ylab", "colors", "palette",
    "style", "legend", "fontSize", "pointSize", "pointAlpha", "pointEdge",
    "aspect", "xlim", "ylim", "relabel", "tag", "spec"
)

.legendPositions <- c("right", "bottom", "top", "left", "none")

## How a value is shown in an error message.
.describeValue <- function(v) {
    if (is.null(v)) {
        return("NULL")
    }
    if (is.atomic(v) && length(v) >= 1L && length(v) <= 3L) {
        shown <- if (is.character(v)) sprintf("\"%s\"", v) else format(v)
        return(paste(shown, collapse = ", "))
    }
    sprintf("a %s of length %d", class(v)[1L], length(v))
}

.optionError <- function(name, accepted, value) {
    .mastroAbort(
        c(
            .cliLiteral(sprintf("`%s` must be %s.", name, accepted)),
            "x" = .cliLiteral(sprintf("You gave %s.", .describeValue(value)))
        ),
        class = "mastro_error_input"
    )
}

## A plot's own logical option (`counts`, `bracket`, ...).
.checkFlag <- function(value, argName) {
    if (!(is.logical(value) && length(value) == 1L && !is.na(value))) {
        .optionError(argName, "TRUE or FALSE", value)
    }
    value
}

.isSingleNumber <- function(v) {
    is.numeric(v) && length(v) == 1L && is.finite(v)
}

.isColorString <- function(v) {
    is.character(v) && length(v) == 1L && !is.na(v) && !inherits(
        tryCatch(grDevices::col2rgb(v), error = identity), "error"
    )
}

.isLabelOption <- function(v) {
    isFALSE(v) || .isSingleString(v)
}

.isLimits <- function(v) {
    is.numeric(v) && length(v) == 2L && all(is.finite(v)) && v[1L] < v[2L]
}

.isPositiveNumber <- function(v) {
    .isSingleNumber(v) && v > 0
}

.isWholeCount <- function(v) {
    .isSingleNumber(v) && v >= 0 && v == round(v)
}

## The accepted values of each universal option, as a test and its wording.
.optionRules <- function() {
    text <- list(.isLabelOption, "NULL, FALSE or a single string")
    lim <- list(.isLimits, "NULL or two increasing numbers")
    pos <- list(.isPositiveNumber, "NULL or a positive number")
    list(
        title = text, subtitle = text, caption = text, xlab = text,
        ylab = text, xlim = lim, ylim = lim, fontSize = pos, pointSize = pos,
        legend = list(
            function(v) .isSingleString(v) && v %in% .legendPositions,
            sprintf("NULL or one of %s", .formatExamples(.legendPositions))
        ),
        pointAlpha = list(
            function(v) .isSingleNumber(v) && v >= 0 && v <= 1,
            "NULL or a number from 0 to 1"
        ),
        pointEdge = list(
            function(v) isFALSE(v) || .isColorString(v),
            "NULL, FALSE or a color such as \"black\" or \"#2b2b2b\""
        ),
        aspect = list(
            function(v) isFALSE(v) || .isPositiveNumber(v),
            "NULL, FALSE or a positive number"
        ),
        relabel = list(
            .isRelabelMap,
            "NULL or a named character vector with unique non-empty names"
        ),
        tag = text
    )
}

.validateFigureOptions <- function(opts) {
    rules <- .optionRules()
    for (nm in names(rules)) {
        v <- opts[[nm]]
        if (!is.null(v) && !isTRUE(rules[[nm]][[1L]](v))) {
            .optionError(nm, rules[[nm]][[2L]], v)
        }
    }
    if (!is.null(opts$colors)) {
        .checkColorValues(opts$colors)
    }
    if (!is.null(opts$palette)) {
        .matchFigureChoice(opts$palette, .paletteNames, "palette")
    }
    if (!is.null(opts$style)) {
        .matchFigureChoice(opts$style, names(.styleTable()), "style")
    }
    invisible(opts)
}

## The spec with its text sizes rebuilt from another base size (`fontSize`).
.specWithFontSize <- function(sp, fontSize) {
    sp$baseSize <- fontSize
    sp$titleSize <- .specTitleSize(fontSize, sp$maxSize)
    sp$axisSize <- round(fontSize * 0.9, 2)
    sp$legendSize <- round(fontSize * 0.9, 2)
    sp
}

## The spec a plot is drawn with: the call's `spec` (or the session default),
## then the call's style, palette and font size.
.resolveFigureSpec <- function(opts) {
    sp <- .coerceFigureSpec(opts$spec)
    if (!is.null(opts$style)) {
        sp$style <- opts$style
    }
    if (!is.null(opts$palette)) {
        sp$palette <- opts$palette
    }
    if (!is.null(opts$fontSize)) {
        sp <- .specWithFontSize(sp, opts$fontSize)
    }
    sp
}

## Mark sizes of the style, with the call's point options on top.
.resolveGeomSizes <- function(sp, opts) {
    gs <- .specGeomSizes(sp)
    if (!is.null(opts$pointSize)) {
        gs$point <- opts$pointSize
    }
    gs$alpha <- opts$pointAlpha
    if (isFALSE(opts$pointEdge)) {
        gs$edge <- NA
    } else if (is.character(opts$pointEdge)) {
        gs$edge <- opts$pointEdge
    }
    if (!is.null(opts$pointEdge)) {
        ## The call's edge replaces the ring of a style that draws one, using
        ## the thin edge weight of the mastro style rather than the ring stroke.
        if (identical(gs$points, "ring")) {
            gs$stroke <- sp$lineWidth * .styleTable()$mastro$edgeScale * 2 /
                ggplot2::.stroke
        }
        gs$points <- "edge"
    }
    gs
}

## The universal options of a plot call, read from the plot function's own
## environment (`environment()`), validated, and resolved by precedence:
## `opts` as given, `spec` the spec to draw with, `sizes` its mark sizes.
## Every plot function calls it first.
.figureOptions <- function(env) {
    opts <- mget(.figureOptionNames, envir = env, inherits = FALSE)
    .validateFigureOptions(opts)
    sp <- .resolveFigureSpec(opts)
    list(opts = opts, spec = sp, sizes = .resolveGeomSizes(sp, opts))
}

## Points through one helper, so that every plot draws them alike: fillable
## shapes (21 to 25) with the group color mapped to `fill`, the size of the
## style (times `sizeScale`), the edge of the style. `quiet` names the
## reserved light gray of de-emphasized points ("notSignificant",
## "processBlank"); their edge is one step darker than that fill, not black.
## `alpha` is the plot's own default opacity; `pointAlpha` overrides it.
## Without an edge the outline is transparent and 0 wide (ggplot2 drops
## points whose color is NA). In the ring form of a style the point is a
## disc of its fill color at low opacity inside a ring of that color, and a
## de-emphasized point a gray ring (.ringPointProto); `pointEdge` given in
## the call replaces the ring by that edge. `shape = NULL` leaves the shape
## to a mapping (use .fillableShapes).
.geomPoints <- function(
    fo, mapping = NULL, data = NULL, shape = 21L, sizeScale = 1,
    alpha = 1, quiet = NULL, ...
) {
    gs <- fo$sizes
    hasEdge <- !is.na(gs$edge)
    edge <- if (!hasEdge) {
        "transparent"
    } else if (is.null(quiet)) {
        gs$edge
    } else {
        unname(gs$quietEdge[[quiet]])
    }
    params <- list(
        mapping = mapping, data = data, size = gs$point * sizeScale,
        alpha = if (is.null(gs$alpha)) alpha else gs$alpha,
        colour = edge, stroke = if (hasEdge) gs$stroke else 0, ...
    )
    if (!is.null(shape)) {
        params$shape <- shape
    }
    if (hasEdge && identical(gs$points, "ring")) {
        params$geom <- .ringPointGeom(gs$ringFill, is.null(quiet))
        return(do.call(ggplot2::stat_identity, params))
    }
    do.call(ggplot2::geom_point, params)
}

## The fillable point shapes, in the order groups take them (circle,
## triangle, square, diamond, triangle down), so the edge applies wherever a
## plot maps shape to a variable.
.fillableShapes <- c(21L, 24L, 22L, 23L, 25L)

## Sample roles in plots colored by role: study samples take the first
## palette color and dilution QCs the third; pooled QCs and blanks take
## reserved colors. The role shapes are used in their fillable form, so the
## point edge applies: circle, triangle, square, diamond; the open square of
## solvent blanks is a white square, and the plus of reference samples (no
## fillable form) a downward triangle. `quiet` names the reserved gray whose
## darker edge the role takes: draw those roles in their own .geomPoints()
## layer with `quiet =`.
.roleAppearance <- function(palette = "mastro") {
    pal <- .paletteFor(palette, 4L)
    rc <- .reservedColors
    data.frame(
        role = c(
            "study", "pooledQC", "processBlank", "solventBlank",
            "dilutionQC", "reference"
        ),
        fill = c(
            pal[1L], rc[["pooledQC"]], rc[["processBlank"]], "#ffffff",
            pal[3L], pal[4L]
        ),
        shape = c(21L, 24L, 22L, 22L, 23L, 25L),
        quiet = c(NA, NA, "processBlank", "processBlank", NA, NA),
        stringsAsFactors = FALSE
    )
}

## A manual scale for colors from .groupColors() (or for classes derived
## from them, plus reserved colors). Without `name` the legend title is the
## plot's (`labs()`, else the mapping); `name = NULL` draws none.
.scaleGroupColors <- function(
    values, aesthetics = c("colour", "fill"), name = ggplot2::waiver(), ...
) {
    ggplot2::scale_colour_manual(
        values = values, aesthetics = aesthetics, name = name, ...
    )
}

## The levels of a grouping column as plots color them: factor levels, or
## the sorted values of any other column.
.groupLevels <- function(values) {
    if (is.factor(values)) {
        return(levels(values))
    }
    sort(unique(as.character(values[!is.na(values)])))
}

## `fun` applied to every panel of a figure: a ggplot is one panel; a
## patchwork is walked panel by panel, nested patchworks included (adding to
## a patchwork with `+` reaches only its last panel).
.forEachPanel <- function(p, fun, ...) {
    if (inherits(p, "patchwork") && !is.null(p$patches)) {
        p$patches$plots <- lapply(
            p$patches$plots, .forEachPanel, fun = fun, ...
        )
    }
    if (inherits(p, "plot_filler")) p else fun(p, ...)
}

## The style's complete theme goes under the plot's own theme, so that
## settings the plot made (rotated labels, hidden axes) are kept. A
## patchwork's own title, subtitle and caption (plot_annotation()) are drawn
## with the annotation's theme, which gets the style too.
.applyStyleTheme <- function(p, thm) {
    p <- .forEachPanel(p, function(pn) {
        pn$theme <- thm + pn$theme
        pn
    })
    .addAnnotationTheme(p, thm, under = TRUE)
}

## A theme added to a patchwork's annotation theme: under it (the style) or
## on top of it (sizes when saving). Other plots are returned as they are.
.addAnnotationTheme <- function(p, thm, under = FALSE) {
    if (!inherits(p, "patchwork") || is.null(p$patches$annotation)) {
        return(p)
    }
    old <- p$patches$annotation$theme
    if (!inherits(old, "theme")) {
        old <- ggplot2::theme()
    }
    p$patches$annotation$theme <- if (under) thm + old else old + thm
    p
}

## Titles and axis titles: `NULL` keeps the generated text, a string
## replaces it, `FALSE` removes it. On a patchwork the title, subtitle and
## caption are the figure's own (plot_annotation()); axis titles go to every
## panel.
.applyFigureLabels <- function(p, opts) {
    asLabel <- function(v) if (isFALSE(v)) NULL else v
    fig <- Filter(Negate(is.null), opts[c("title", "subtitle", "caption")])
    axes <- Filter(Negate(is.null), list(x = opts$xlab, y = opts$ylab))
    isPatch <- inherits(p, "patchwork")
    if (length(fig) > 0L && isPatch) {
        p <- p + do.call(patchwork::plot_annotation, lapply(fig, asLabel))
    }
    if (length(fig) > 0L && !isPatch) {
        p <- p + do.call(ggplot2::labs, lapply(fig, asLabel))
    }
    if (length(axes) > 0L) {
        axisLabs <- do.call(ggplot2::labs, lapply(axes, asLabel))
        userAx <- c(x = !is.null(opts$xlab), y = !is.null(opts$ylab))
        p <- .forEachPanel(p, function(pn) {
            pn <- pn + axisLabs
            attr(pn, "mastroUserAxis") <- userAx
            pn
        })
    }
    p
}

## Legend position and panel shape: the call's option, else the plot's own
## default (`defaults$legend`, `defaults$aspect`), else the style's.
## `aspect = FALSE` leaves the panel free. The legend position reaches every
## panel and a patchwork's annotation, where collected legends are placed.
.applyFigureLayout <- function(p, opts, defaults) {
    legend <- if (is.null(opts$legend)) defaults$legend else opts$legend
    aspect <- if (is.null(opts$aspect)) defaults$aspect else opts$aspect
    args <- list()
    if (!is.null(legend)) {
        args$legend.position <- legend
    }
    if (!is.null(aspect) && !isFALSE(aspect)) {
        args$aspect.ratio <- aspect
    }
    if (length(args) == 0L) {
        return(p)
    }
    thm <- do.call(ggplot2::theme, args)
    p <- .forEachPanel(p, function(pn) pn + thm)
    if (is.null(legend)) {
        return(p)
    }
    ## Patchwork places collected legends by its annotation's theme.
    .addAnnotationTheme(p, ggplot2::theme(legend.position = legend))
}

## Which aesthetic axes of a panel are discrete: fast path from explicit
## scales, falling back to one build only when a scale is implicit.
.panelAxisDiscrete <- function(p) {
    axes <- c("x", "y")
    explicit <- stats::setNames(
        lapply(axes, function(ax) p$scales$get_scales(ax)), axes
    )
    built <- if (any(vapply(explicit, is.null, logical(1)))) {
        .quietBuild(p)
    }
    vapply(axes, function(ax) {
        sc <- explicit[[ax]]
        if (!is.null(sc)) {
            return(isTRUE(sc$is_discrete()))
        }
        if (is.null(built)) {
            return(FALSE)
        }
        panelScales <- if (identical(ax, "x")) {
            built$layout$panel_scales_x
        } else {
            built$layout$panel_scales_y
        }
        length(panelScales) > 0L && isTRUE(panelScales[[1L]]$is_discrete())
    }, logical(1))
}

## A breaks function keeping only the categories positioned inside `lim`
## (1-based positions along the discrete axis), preserving any existing
## breaks rule (`oldBreaks`). Returns NULL when no category lies inside.
.discreteZoomBreaks <- function(lim, oldBreaks) {
    if (is.null(oldBreaks)) {
        return(NULL)
    }
    function(limits) {
        base <- if (inherits(oldBreaks, "waiver")) {
            limits
        } else if (is.function(oldBreaks)) {
            oldBreaks(limits)
        } else {
            intersect(limits, oldBreaks)
        }
        pos <- match(base, limits)
        keep <- base[!is.na(pos) & pos >= lim[1L] & pos <= lim[2L]]
        if (length(keep) == 0L) NULL else keep
    }
}

## Restrict a discrete axis's tick labels to the categories inside `lim`,
## cloning any existing scale so custom labels, guides and expansions stay
## intact without triggering ggplot2's scale-replacement message.
.clipDiscreteAxis <- function(p, axis, lim) {
    existing <- p$scales$get_scales(axis)
    if (!is.null(existing)) {
        if (!isTRUE(existing$is_discrete())) {
            return(p)
        }
        sc <- existing$clone()
        sc$breaks <- .discreteZoomBreaks(lim, sc$breaks)
        p$scales <- p$scales$clone()
        idx <- which(vapply(p$scales$scales, function(s) {
            axis %in% s$aesthetics
        }, logical(1)))
        p$scales$scales[[idx[1L]]] <- sc
        return(p)
    }
    fn <- .discreteZoomBreaks(lim, ggplot2::waiver())
    scaleFn <- if (identical(axis, "x")) {
        ggplot2::scale_x_discrete
    } else {
        ggplot2::scale_y_discrete
    }
    p + scaleFn(breaks = fn)
}

## Zoom one panel: its coordinate system rebuilt with the limits, so that no
## data are dropped (scale limits would drop them before box plots and other
## summaries are computed). Limits the panel had on the other axis are kept,
## and so are a fixed ratio (coord_fixed() is a CoordCartesian with a
## `ratio`) and a reversed axis. On a discrete axis, tick labels outside the
## limits are omitted so none draw outside the panel.
.zoomPanel <- function(p, xlim, ylim) {
    cc <- p$coordinates
    lx <- if (is.null(xlim)) cc$limits$x else xlim
    ly <- if (is.null(ylim)) cc$limits$y else ylim
    newCoord <- if (inherits(cc, "CoordFlip")) {
        ggplot2::coord_flip(
            xlim = lx, ylim = ly, expand = cc$expand, clip = cc$clip
        )
    } else if (inherits(cc, "CoordCartesian")) {
        .cartesianLike(cc, lx, ly)
    } else {
        .mastroAbort(
            c(
                "`xlim` and `ylim` zoom plots with x and y axes only.",
                "x" = .cliLiteral(sprintf(
                    "This plot uses `%s`.", class(cc)[1L]
                ))
            ),
            class = "mastro_error_input"
        )
    }
    disc <- .panelAxisDiscrete(p)
    p$coordinates <- newCoord
    if (!is.null(xlim) && isTRUE(disc[["x"]])) {
        p <- .clipDiscreteAxis(p, "x", xlim)
    }
    if (!is.null(ylim) && isTRUE(disc[["y"]])) {
        p <- .clipDiscreteAxis(p, "y", ylim)
    }
    p
}

## A Cartesian coordinate system like `cc` with other limits. `ratio` and
## `reverse` exist in coord_cartesian() from ggplot2 4.0 on; they are passed
## only where the installed ggplot2 has them.
.cartesianLike <- function(cc, lx, ly) {
    args <- list(
        xlim = lx, ylim = ly, expand = cc$expand, clip = cc$clip,
        default = isTRUE(cc$default)
    )
    has <- names(formals(ggplot2::coord_cartesian))
    if ("ratio" %in% has) {
        args$ratio <- cc$ratio
    }
    if ("reverse" %in% has && !is.null(cc$reverse)) {
        args$reverse <- cc$reverse
    }
    do.call(ggplot2::coord_cartesian, args)
}

## Collect every leaf panel of a figure into a flat list (for inspecting
## which axes are discrete across a patchwork).
.allPanels <- function(p) {
    if (inherits(p, "patchwork") && !is.null(p$patches)) {
        return(c(
            unlist(lapply(p$patches$plots, .allPanels), recursive = FALSE),
            list(p)
        ))
    }
    list(p)
}

## Zoom one panel of a patchwork, skipping an axis when it is discrete and
## another panel of the patchwork has a continuous axis on that side.
.zoomPatchPanel <- function(pn, xlim, ylim, skipX, skipY) {
    d <- .panelAxisDiscrete(pn)
    px <- if (skipX && isTRUE(d[["x"]])) NULL else xlim
    py <- if (skipY && isTRUE(d[["y"]])) NULL else ylim
    if (is.null(px) && is.null(py)) pn else .zoomPanel(pn, px, py)
}

## Zoom a figure. In a multi-panel patchwork where at least one panel has a
## continuous axis on x or y (such as plotSpecCurve()'s curve and stage
## panels), numeric limits on that axis skip panels whose axis is discrete.
.zoomFigure <- function(p, xlim, ylim) {
    if (is.null(xlim) && is.null(ylim)) {
        return(p)
    }
    if (!inherits(p, "patchwork") || is.null(p$patches)) {
        return(.zoomPanel(p, xlim, ylim))
    }
    discs <- lapply(.allPanels(p), .panelAxisDiscrete)
    skipX <- any(!vapply(discs, `[[`, logical(1), "x"))
    skipY <- any(!vapply(discs, `[[`, logical(1), "y"))
    .forEachPanel(
        p, .zoomPatchPanel, xlim = xlim, ylim = ylim,
        skipX = skipX, skipY = skipY
    )
}

## Panel label tag (`"a"`, `"b"`, `"(A)"`) styled for the preset: bold 8 pt
## upright for Nature, 10 pt bold for PLOS, `max(titleSize, 8)` pt otherwise.
.applyFigureTag <- function(p, opts, sp) {
    if (is.null(opts$tag)) {
        return(p)
    }
    tagVal <- if (isFALSE(opts$tag)) NULL else opts$tag
    tagSize <- if (identical(sp$preset, "nature")) {
        8
    } else if (identical(sp$preset, "plos")) {
        10
    } else {
        max(sp$titleSize, 8)
    }
    tagThm <- ggplot2::theme(
        plot.tag = ggplot2::element_text(
            size = tagSize, face = "bold", colour = "black",
            hjust = 0, vjust = 1
        ),
        plot.tag.position = "topleft"
    )
    if (inherits(p, "patchwork") && length(p$patches$plots) > 0L) {
        p$patches$plots[[1L]] <- p$patches$plots[[1L]] +
            ggplot2::labs(tag = tagVal) + tagThm
        return(p)
    }
    p + ggplot2::labs(tag = tagVal) + tagThm
}

## Apply user `relabel` overrides to discrete scales on a panel that do not
## already transform labels through `relabel`, without altering `plotData()`.
.relabelScaleLabels <- function(old, relabel) {
    if (inherits(old, "waiver")) {
        return(function(x) {
            chr <- as.character(x)
            hit <- chr %in% names(relabel)
            chr[hit] <- unname(relabel[chr[hit]])
            chr
        })
    }
    if (is.function(old)) {
        return(function(x) {
            out <- old(x)
            chr <- as.character(out)
            hit <- chr %in% names(relabel)
            chr[hit] <- unname(relabel[chr[hit]])
            chr
        })
    }
    if (is.character(old)) {
        hit <- old %in% names(relabel)
        old[hit] <- unname(relabel[old[hit]])
        return(old)
    }
    old
}

.applyPanelRelabel <- function(pn, relabel) {
    if (is.null(relabel) || length(pn$scales$scales) == 0L) {
        return(pn)
    }
    scales <- pn$scales$clone()
    for (i in seq_along(scales$scales)) {
        sc <- scales$scales[[i]]
        if (isTRUE(sc$is_discrete())) {
            cp <- sc$clone()
            cp$labels <- .relabelScaleLabels(cp$labels, relabel)
            scales$scales[[i]] <- cp
        }
    }
    pn$scales <- scales
    pn
}

## The finisher every plot function calls last. Applied in canonical order:
## the style and spec (with `fontSize`), the titles, the tag, `relabel`, the
## legend, the panel shape and the zoom; then the family mark of the style
## (`family` names the plot's family, .familyKickers), and the text and the
## legends are fitted to the size of the figure (.fitFigure()), which also
## gives the axes the guide of the style. Colors, palette, `order` and the
## point options (`pointSize`, `pointAlpha`, `pointEdge`) are applied while
## the plot is built, through .groupColors() and .geomPoints(), which read
## the same resolved options. `defaults` holds the plot's own defaults:
## `legend` (a position), `aspect` (a number; absent for a free panel) and
## `headroom` (the lines of text the plot prints at the top of its panel, for
## which the fit leaves room). The plot keeps a record of its spec, options
## and family for saveFigure().
.finishFigure <- function(p, fo, family, defaults = list()) {
    .checkFamily(family)
    p <- .applyStyleTheme(p, themeMastro(fo$spec))
    p <- .applyFigureLabels(p, fo$opts)
    p <- .applyFigureTag(p, fo$opts, fo$spec)
    if (!is.null(fo$opts$relabel)) {
        p <- .forEachPanel(p, .applyPanelRelabel, relabel = fo$opts$relabel)
    }
    p <- .applyFigureLayout(p, fo$opts, defaults)
    p <- .zoomFigure(p, fo$opts$xlim, fo$opts$ylim)
    p <- .applyFamilyMark(p, fo$spec, family)
    p <- .fitFigure(p, fo$spec, defaults$headroom)
    attr(p, "mastroFigure") <- list(
        spec = fo$spec, options = fo$opts, defaults = defaults,
        family = family
    )
    p
}

.hasGgrepel <- function() {
    requireNamespace("ggrepel", quietly = TRUE)
}

## Whether the labels of a figure keep clear of every point: the style's
## form, with ggrepel to place them, in a figure with room.
.labelsKeepClear <- function(fo) {
    .hasGgrepel() && isTRUE(fo$sizes$labelsAvoid) && .hasRoom(fo)
}

.applyStartPlacement <- function(out, start, fo, yTop, rise, roomy) {
    if (!is.null(attr(start, "xlim"))) {
        out$xlim <- attr(start, "xlim")
    }
    if (isTRUE(attr(start, "free"))) {
        out$aside <- list(
            nudge_x = start$nudge, nudge_y = start$nudgeY,
            direction = "both", force = attr(start, "force") %||% 4,
            force_pull = attr(start, "forcePull") %||% 0.15,
            max.iter = 30000L, max.time = 2
        )
        out$boxPad <- attr(start, "boxPad") %||% 0.35
        return(out)
    }
    if (!any(start$nudge != 0)) {
        return(out)
    }
    out$aside <- list(
        nudge_x = start$nudge, hjust = start$hjust, direction = "y",
        force = attr(start, "force") %||% 6
    )
    if (!is.null(start$nudgeY)) {
        out$aside$nudge_y <- start$nudgeY
    }
    if (roomy && .labelsKeepClear(fo) && !is.null(yTop)) {
        out$yTop <- yTop + rise
    }
    if (!is.null(attr(start, "yLow"))) {
        out$yLow <- attr(start, "yLow")
    }
    out
}

.padAsideForOthers <- function(aside, nOthers, isFree) {
    aside$point.padding <- if (isFree) 0.35 else 0.28
    padCols <- c("nudge_x", "nudge_y", "hjust")
    for (nm in intersect(names(aside), padCols)) {
        aside[[nm]] <- c(aside[[nm]], numeric(nOthers))
    }
    aside
}

## How ggrepel places labels in the styles whose labels keep clear of the
## points (`labelsAvoid`; the other styles leave it to ggrepel's defaults),
## where the figure has the room for it (.hasRoom(); `roomy = FALSE` gives
## the placement of a figure without room, which is ggrepel's own):
## `others`, the other points of the plot (the columns of the labels'
## data, their label empty), are given to ggrepel too; and `start` (for
## each label its `nudge` on x and the side it is aligned on, `hjust`;
## .inwardStarts()) starts each label that far from its point and lets it
## move along y only, so that the names of a volcano stand in the empty
## middle of the plot, where they may rise `rise` above `yTop`. Returns
## the extra arguments (`aside`), the points to add to the data and the
## ceiling.
.clearLabelArgs <- function(
    fo, others, start, yTop, rise, roomy = TRUE, avoidOthers = FALSE
) {
    alwaysStart <- isTRUE(attr(start, "always"))
    roomClear <- roomy && .labelsKeepClear(fo)
    keepOthers <- isTRUE(avoidOthers) || alwaysStart || roomClear
    out <- list(
        aside = list(), others = if (keepOthers) others else NULL,
        yLow = NA_real_, yTop = yTop, xlim = NULL, boxPad = 0.35
    )
    if (!is.null(start) && (alwaysStart || roomClear)) {
        out <- .applyStartPlacement(out, start, fo, yTop, rise, roomy)
    }
    if (!is.null(out$others) && nrow(out$others) > 0L) {
        out$aside <- .padAsideForOthers(
            out$aside, nrow(out$others), isTRUE(attr(start, "free"))
        )
    }
    out
}

## Feature labels next to their points: placed by ggrepel when it is
## installed (Suggests), plain text that skips overlapping labels otherwise.
## The layer has its own data, so plotData() is unchanged. Labels are drawn
## at the axis text size, in the style's face. `yTop` is given by plots
## that print text at the top of the panel (the counts of a volcano): no
## label is placed above it, so a name is never drawn over that text.
## `others`, `start` and `rise` go to .clearLabelArgs().
.featureLabelLayer <- function(
    data, mapping, fo, yTop = NULL, others = NULL, start = NULL, rise = 0,
    avoidOthers = FALSE, ...
) {
    gs <- fo$sizes
    repelled <- function(place) {
        top <- if (is.null(place$yTop)) NA_real_ else place$yTop
        aside <- place$aside
        aside[c("point.padding", "force", "max.iter")] <- NULL
        limArgs <- list(ylim = c(place$yLow, top))
        if (!is.null(place$xlim)) {
            limArgs$xlim <- place$xlim
        }
        do.call(ggrepel::geom_text_repel, c(aside, limArgs, list(
            mapping = mapping, data = rbind(data, place$others),
            size = gs$text, fontface = gs$face,
            colour = .reservedColors[["ink"]], inherit.aes = FALSE,
            show.legend = FALSE, ..., min.segment.length = 0,
            box.padding = max(place$boxPad, 0.35),
            point.padding = max(place$aside$point.padding %||% 0.25, 0.25),
            force = max(place$aside$force %||% 4, 4),
            max.iter = max(place$aside$max.iter %||% 20000L, 20000L),
            max.overlaps = if (is.null(place$others)) 10L else Inf, seed = 1L,
            segment.colour = .reservedColors[["inkLight"]],
            segment.size = gs$line / 2
        )))
    }
    if (.hasGgrepel()) {
        place <- function(roomy) {
            .clearLabelArgs(
                fo, others, start, yTop, rise, roomy, avoidOthers = avoidOthers
            )
        }
        layer <- repelled(place(TRUE))
        ## Labels placed for a figure with room are placed as in a figure
        ## without when the plot is saved narrow.
        if (!.labelsKeepClear(fo)) {
            return(layer)
        }
        return(.withNarrow(layer, list(repelled(place(FALSE)))))
    }
    ggplot2::geom_text(
        mapping = mapping, data = data, size = gs$text, fontface = gs$face,
        colour = .reservedColors[["ink"]], inherit.aes = FALSE,
        show.legend = FALSE, ..., check_overlap = TRUE,
        vjust = if (is.null(yTop)) -0.8 else 1.8
    )
}

## Which features (or samples, `what`) to label: `labels` is a count of
## the strongest (`ranked` is ordered strongest first) or a vector of names
## among `available`.
.labeledFeatures <- function(labels, ranked, available, what = "features") {
    if (is.null(labels)) {
        return(character())
    }
    if (.isWholeCount(labels)) {
        return(as.character(utils::head(ranked, labels)))
    }
    if (is.character(labels) && length(labels) > 0L && !anyNA(labels)) {
        .checkPlotNames(labels, available, "labels", what)
        return(unique(labels))
    }
    noun <- sub("s$", "", what)
    .optionError(
        "labels",
        sprintf("a whole number of at least 0 or %s names", noun), labels
    )
}

## Names given to an option (`argName`) must be among the features or
## samples (`what`) the plot draws (`available`).
.checkPlotNames <- function(ids, available, argName, what = "features") {
    unknown <- setdiff(ids, available)
    if (length(unknown) > 0L) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "`%s` must name %s drawn in the plot.", argName, what
                )),
                "x" = .cliLiteral(sprintf(
                    "Not drawn: %s.", .formatExamples(unknown)
                ))
            ),
            class = "mastro_error_input"
        )
    }
    invisible(ids)
}

## Features to highlight: names among `available`.
.checkHighlight <- function(highlight, available) {
    if (is.null(highlight)) {
        return(character())
    }
    if (!is.character(highlight) || anyNA(highlight)) {
        .optionError("highlight", "NULL or feature names", highlight)
    }
    .checkPlotNames(highlight, available, "highlight")
    unique(highlight)
}

## A ring around highlighted features, drawn on top of their points.
.highlightLayer <- function(data, mapping, fo) {
    gs <- fo$sizes
    ggplot2::geom_point(
        mapping = mapping, data = data, inherit.aes = FALSE,
        shape = 21L, fill = NA, colour = .reservedColors[["highlight"]],
        size = gs$point * 1.7, stroke = 2 * fo$spec$lineWidth /
            ggplot2::.stroke, show.legend = FALSE
    )
}

## Which samples to draw: `samples` names sample types (NULL: all). Plots
## draw the subset through layer data, so plotData() keeps every sample.
.samplesShown <- function(types, samples) {
    types <- as.character(types)
    if (is.null(samples)) {
        return(rep(TRUE, length(types)))
    }
    known <- union(unique(types[!is.na(types)]), .roleAppearance()$role)
    ok <- is.character(samples) && length(samples) > 0L && !anyNA(samples)
    if (!ok || !all(samples %in% known)) {
        .optionError(
            "samples",
            sprintf("NULL or sample types among %s", .formatExamples(known)),
            samples
        )
    }
    !is.na(types) & types %in% samples
}
