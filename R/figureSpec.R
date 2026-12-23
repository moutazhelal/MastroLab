#' @include messages.R
NULL

## Journal-grade figure specifications in mm/pt, the styles, palettes and
## session defaults of the figure system, point-plus-summary feature
## geometry, and tidy plot-data extraction.

## The Okabe-Ito colors (Okabe & Ito 2008, "Color Universal Design") in the
## order MastroLab uses. The "okabeIto" palette is the first seven: black is
## left out because near-black is reserved for pooled QCs.
.okabeItoPalette <- c(
    "#0072B2", "#D55E00", "#009E73", "#CC79A7",
    "#E69F00", "#56B4E9", "#F0E442", "#000000"
)

## Group palettes. "mastro" (the default): plum and teal, followed by six
## colors chosen by farthest-point search in OKLab under protanopia and
## deuteranopia simulation to stay separated for color-blind readers.
## "tolBright": Paul Tol's bright scheme (Tol 2021, SRON/EPS/TN/09-002).
## "plasma" and "viridis" have no fixed length; they are computed for the
## number of groups (.colorMapEnd).
.paletteColors <- list(
    mastro = c(
        "#93389a", "#12a08c", "#e26b1b", "#a791fa",
        "#4b6209", "#2c6acf", "#ef73b7", "#bd364c"
    ),
    okabeIto = .okabeItoPalette[seq_len(7L)],
    tolBright = c(
        "#4477AA", "#EE6677", "#228833", "#CCBB44",
        "#66CCEE", "#AA3377", "#BBBBBB"
    )
)
.paletteNames <- c("mastro", "okabeIto", "tolBright", "plasma", "viridis")

## The two color maps offered as palettes, with where each stops. Plasma
## stops at 0.85 of its range, before its yellow end, so its last color is
## amber. Viridis stops at 0.95 as a palette of groups, so that its last
## color is not the palest yellow.
.colorMapEnd <- c(plasma = 0.85, viridis = 0.95)

## The color map of ordered values (fold stability, a Jaccard index,
## -log10(q) of an omnibus test, a numeric `colorBy`): plasma by default,
## or viridis with `palette = "viridis"`.
.orderedOption <- function(palette) {
    if (identical(palette, "viridis")) "viridis" else "plasma"
}

## The fill scale of ordered values; `...` goes to the scale. Plasma stops
## before its yellow end, as it does as a palette; viridis, when asked for,
## keeps its whole range.
.scaleOrdered <- function(fo, ...) {
    option <- .orderedOption(fo$spec$palette)
    end <- if (identical(option, "plasma")) .colorMapEnd[["plasma"]] else 1
    ggplot2::scale_fill_viridis_c(option = option, end = end, ...)
}

## Reserved colors, the same in every figure, so that palette colors mean a
## group: pooled QCs, "not significant" and other de-emphasized marks,
## process blanks. `ink` and `inkLight` are the colors of text and reference
## lines drawn on the data; `highlight` rings the features named in
## `highlight =`.
.reservedColors <- c(
    pooledQC = "#2b2b2b", notSignificant = "#c9c8c2",
    processBlank = "#b5b4ae", ink = "#1a1a1a", inkLight = "#5f5e5a",
    highlight = "#000000"
)

## The signed scale (values with a sign, such as the robustness heatmap):
## plum through near-white to teal.
.signedScaleColors <- c(low = "#93389a", mid = "#f4f3ef", high = "#12a08c")

## All plot styles defined in one place. A style is a row; plot functions
## read its fields through the shared helpers and never test its name. Every
## number is a multiplier of the figure spec's sizes, never an absolute size,
## so that each journal preset stays within its limits.
##   pointScale  point size, times the spec's (base text size / 5)
##   lineScale   lines drawn on the data, times the spec's line weight
##   axisLine    axis lines and ticks, times the line weight (0: none)
##   edge        point edge color (NA: none; the point is its fill color)
##   edgeScale   width of the edge, times the line weight
##   quietEdge   edge of de-emphasized points (light gray fills): one step
##               darker than the fill (OKLab lightness 0.12 lower), not black
##   ellipseFill opacity of the fill of group ellipses (0: not filled)
##   ellipseLine whether group ellipses have a dashed outline
##   face        font face of text drawn on the data (labels, counts)
##   labelsAvoid whether feature labels keep clear of every point of the
##               plot, not only of the labeled ones
##   theme       the theme the style is drawn with (themeMastro())
## Nine visual forms shared across styles, each drawn by one helper:
##   axisCap     "both": axes stop at the first and last tick (.axisCap())
##   titleMark   the family mark above the title: "rule", "tag" or "none"
##   points      "edge", or "ring": a disc at `ringFill` opacity inside a
##               ring of its own color (.geomPoints())
##   threshold   two cut-offs as "lines" or a shaded "band"
##   counts      counts on the plot as "text" or in a "pill"
##   groupNames  groups named in the "legend" or on the "plot"
##   spread      one feature per group: "box", "medianBar" or "rainCloud"
##   bars        bars of one series: "bar", "lollipop" or "round"
##   cells       heatmap cells: "tile", "card" or "disc"
.styleTable <- function() {
    plain <- list(
        pointScale = 1, lineScale = 1, axisLine = 1, edge = NA,
        edgeScale = 0.5, ellipseFill = 0, ellipseLine = TRUE,
        quietEdge = c(notSignificant = "#a3a29c", processBlank = "#908f89"),
        face = "plain", theme = "journal", axisCap = "none",
        titleMark = "none", points = "edge", ringFill = 1,
        labelsAvoid = FALSE,
        threshold = "lines", counts = "text", groupNames = "legend",
        spread = "box", bars = "bar", cells = "tile"
    )
    row <- function(from, ...) utils::modifyList(from, list(...))
    bold <- row(
        plain, pointScale = 1.35, lineScale = 1.8, axisLine = 1.8,
        edge = "#000000", face = "bold", theme = "bold"
    )
    ## What the two house styles share: Bold's weights, floating axes,
    ## pills, groups named on the plot, group ellipses as a soft area.
    house <- row(
        bold, axisCap = "both", counts = "pill", groupNames = "plot",
        ellipseFill = 0.13, ellipseLine = FALSE, labelsAvoid = TRUE
    )
    list(
        mastro = row(
            house, titleMark = "rule", spread = "medianBar",
            bars = "lollipop", cells = "card"
        ),
        ring = row(
            house, titleMark = "tag", points = "ring", edgeScale = 3.3,
            ringFill = 0.3, threshold = "band", spread = "rainCloud",
            bars = "round", cells = "disc"
        ),
        bold = bold,
        modern = row(
            plain, pointScale = 1.15, axisLine = 0, ellipseFill = 0.12,
            theme = "modern"
        ),
        journal = plain,
        prism = row(plain, theme = "prism")
    )
}

## The default style of the package.
.defaultStyle <- "mastro"

## The row of a spec's style (Journal's for a style the table lacks).
.styleOf <- function(sp) {
    st <- .styleTable()[[sp$style]]
    if (is.null(st)) .styleTable()$journal else st
}

## One value of a fixed set, or a classed error naming what was given and
## what is accepted.
.matchFigureChoice <- function(value, choices, argName) {
    ok <- is.character(value) && length(value) == 1L && !is.na(value) &&
        value %in% choices
    if (!ok) {
        given <- if (is.character(value) && length(value) == 1L) {
            sprintf("\"%s\"", value)
        } else {
            sprintf("a %s of length %d", class(value)[1L], length(value))
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "`%s` must be one of %s.", argName,
                    .formatExamples(choices, maxItems = 10L)
                )),
                "x" = .cliLiteral(sprintf("You gave %s.", given))
            ),
            class = "mastro_error_input"
        )
    }
    value
}

## An argument of figureSpec() whose default lists its choices, matched as
## match.arg() matches it but with a classed error: unset (the whole list)
## or NULL is the first choice; anything else must be one of them exactly.
.matchSpecArg <- function(value, argName, as = argName) {
    choices <- eval(formals(figureSpec)[[argName]])
    if (is.null(value) || identical(value, choices)) {
        return(choices[1L])
    }
    .matchFigureChoice(value, choices, as)
}

## The session default spec (setFigureDefaults()), kept in a package-internal
## environment: the user's global environment and options are never touched.
.figureDefaults <- new.env(parent = emptyenv())
.figureDefaults$args <- list()
.figureDefaults$spec <- NULL

## Style and palette of the session default, read without building a spec
## (figureSpec() takes its unset style and palette from here).
.sessionLook <- function() {
    sp <- .figureDefaults$spec
    if (is.null(sp)) {
        return(list(style = .defaultStyle, palette = "mastro"))
    }
    list(style = sp$style, palette = sp$palette)
}

.sessionFigureSpec <- function() {
    if (is.null(.figureDefaults$spec)) {
        return(figureSpec())
    }
    .figureDefaults$spec
}

## `n` colors of a named palette, repeating with a warning beyond its
## length. `needed` gives the positions that take a palette color; the
## warning is raised only when one of them repeats.
.paletteFor <- function(palette, n, needed = seq_len(n)) {
    if (palette %in% names(.colorMapEnd)) {
        return(ggplot2::scale_colour_viridis_d(
            option = palette, end = .colorMapEnd[[palette]]
        )$palette(n))
    }
    pal <- .paletteColors[[palette]]
    if (any(needed > length(pal))) {
        .warnColorsRepeat(
            n, length(pal), sprintf("the \"%s\" palette", palette)
        )
    }
    rep(pal, length.out = n)
}

.warnColorsRepeat <- function(n, nColors, source) {
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "%d groups to color, but %s has %d colors.", n, source,
                nColors
            )),
            "x" = "Colors repeat, so two groups look alike.",
            "i" = paste(
                "Split the groups into facets, or give one color per group",
                "with `colors =`."
            )
        ),
        class = "mastro_warning_input"
    )
}

## The levels in the user's `order`: the named levels first, in that order,
## then the others in their own order.
.orderLevels <- function(levels, order = NULL) {
    levels <- as.character(levels)
    if (is.null(order)) {
        return(levels)
    }
    ok <- is.character(order) && length(order) > 0L && !anyNA(order) &&
        !anyDuplicated(order)
    unknown <- if (ok) setdiff(order, levels) else character()
    if (!ok || length(unknown) > 0L) {
        .mastroAbort(
            c(
                "`order` must name groups of the plot, each once.",
                "x" = if (length(unknown) > 0L) .cliLiteral(sprintf(
                    "Not a group of the plot: %s.", .formatExamples(unknown)
                )) else "You gave no names, a missing value or a repeat.",
                "i" = .cliLiteral(sprintf(
                    "The groups are %s.", .formatExamples(levels)
                ))
            ),
            class = "mastro_error_input"
        )
    }
    c(order, setdiff(levels, order))
}

.checkColorValues <- function(colors) {
    bad <- if (is.character(colors) && length(colors) > 0L) {
        colors[vapply(colors, function(z) {
            is.na(z) || inherits(
                tryCatch(grDevices::col2rgb(z), error = identity), "error"
            )
        }, logical(1))]
    } else {
        "(not a character vector)"
    }
    if (length(bad) > 0L) {
        .mastroAbort(
            c(
                "`colors` must be color names or hex codes.",
                "x" = .cliLiteral(sprintf(
                    "Not a color: %s.", .formatExamples(bad)
                )),
                "i" = "For example `colors = c(control = \"#2c6acf\")`."
            ),
            class = "mastro_error_input"
        )
    }
    invisible(colors)
}

## The colors of a set of groups: by position in `levels` (after the user's
## `order`), from `palette`, with the user's `colors` on top (named: by
## group; unnamed: in group order). Every plot gets its group colors here.
## Returns a vector named by group, in order.
.groupColors <- function(
    levels, palette = "mastro", colors = NULL, order = NULL
) {
    lv <- .orderLevels(unique(as.character(levels)), order)
    n <- length(lv)
    if (is.null(colors)) {
        return(stats::setNames(.paletteFor(palette, n), lv))
    }
    .checkColorValues(colors)
    if (is.null(names(colors))) {
        if (length(colors) < n) {
            .warnColorsRepeat(n, length(colors), "`colors`")
        }
        return(stats::setNames(rep(unname(colors), length.out = n), lv))
    }
    unknown <- setdiff(names(colors), lv)
    if (length(unknown) > 0L) {
        .mastroAbort(
            c(
                "The names of `colors` must be groups of the plot.",
                "x" = .cliLiteral(sprintf(
                    "Not a group: %s.", .formatExamples(unknown)
                )),
                "i" = .cliLiteral(sprintf(
                    "The groups are %s.", .formatExamples(lv)
                ))
            ),
            class = "mastro_error_input"
        )
    }
    out <- stats::setNames(
        .paletteFor(palette, n, which(!lv %in% names(colors))), lv
    )
    out[names(colors)] <- unname(colors)
    out
}

## Journal presets. `minSize`, `maxSize`, `minLineWidth`, `maxHeight`, and
## `formats` encode publisher artwork rules where verified. `default` is a
## screen and manuscript-draft layout not tied to a single journal.
.journalPresetTable <- function() {
    list(
        default = list(
            widths = c(single = 150, oneHalf = 165, double = 180),
            baseSize = 10, lineWidth = 0.6, dpi = 300L, minLineWidth = 0.25
        ),
        nature = list(
            widths = c(single = 89, oneHalf = 120, double = 183),
            baseSize = 7, lineWidth = 0.5, dpi = 600L,
            minSize = 5, maxSize = 7, minLineWidth = 0.25, maxHeight = 170
        ),
        metabolomics = list(
            widths = c(single = 84, oneHalf = 129, double = 174),
            baseSize = 8, lineWidth = 0.5, dpi = 600L,
            minSize = 6, minLineWidth = 0.3
        ),
        analchem = list(
            widths = c(single = 84.7, oneHalf = 130, double = 177.8),
            baseSize = 8, lineWidth = 0.5, dpi = 600L,
            minLineWidth = 0.5, maxHeight = 232.8
        ),
        elsevier = list(
            widths = c(single = 90, oneHalf = 140, double = 190),
            baseSize = 7, lineWidth = 0.5, dpi = 600L,
            minSize = 6, minLineWidth = 0.25
        ),
        plos = list(
            widths = c(single = 85, oneHalf = 132, double = 190.5),
            baseSize = 9, lineWidth = 0.5, dpi = 600L,
            minSize = 8, maxSize = 12, minLineWidth = 0.25,
            maxHeight = 222.3, formats = c("tiff", "eps")
        ),
        bioinformatics = list(
            widths = c(single = 86, oneHalf = 132, double = 178),
            baseSize = 8, lineWidth = 0.5, dpi = 350L, minLineWidth = 0.25
        ),
        cell = list(
            widths = c(single = 85, oneHalf = 114, double = 174),
            baseSize = 7, lineWidth = 0.5, dpi = 300L, minLineWidth = 0.25
        )
    )
}

## Session-cached font family resolution: prefer Arial or Helvetica when
## installed; otherwise leave ggplot2 family empty (system default sans) and
## report the resolved font family name.
.figureFontCache <- new.env(parent = emptyenv())

.firstNonEmptyString <- function(x) {
    if (is.character(x) && length(x) >= 1L && !is.na(x[1L]) && nzchar(x[1L])) {
        x[1L]
    } else {
        ""
    }
}

.probeFontSystemfonts <- function(name) {
    if (!requireNamespace("systemfonts", quietly = TRUE)) {
        return("")
    }
    info <- tryCatch(systemfonts::match_fonts(name), error = function(e) NULL)
    path <- if (is.list(info)) .firstNonEmptyString(info$path) else ""
    if (!nzchar(path)) {
        return("")
    }
    idx <- if (length(info$index) >= 1L && !is.na(info$index[1L])) {
        info$index[1L]
    } else {
        0L
    }
    fam <- tryCatch(
        systemfonts::font_info(path = path, index = idx)$family,
        error = function(e) ""
    )
    .firstNonEmptyString(fam)
}

.probeFontFcMatch <- function(name) {
    fc <- Sys.which("fc-match")
    if (!nzchar(fc)) {
        return("")
    }
    out <- tryCatch(
        system2(fc, c("-f", "%{family}", name), stdout = TRUE, stderr = FALSE),
        error = function(e) character()
    )
    if (length(out) > 0L && nzchar(out[1L])) trimws(out[1L]) else ""
}

.probeFontFamily <- function(name) {
    fam <- .probeFontSystemfonts(name)
    if (nzchar(fam)) fam else .probeFontFcMatch(name)
}

.resolveFigureFont <- function() {
    if (!is.null(.figureFontCache$font)) {
        return(.figureFontCache$font)
    }
    arial <- .probeFontFamily("Arial")
    helv <- .probeFontFamily("Helvetica")
    res <- if (grepl("^arial", arial, ignore.case = TRUE)) {
        list(family = "Arial", resolved = arial)
    } else if (grepl("^helvetica", helv, ignore.case = TRUE)) {
        list(family = "Helvetica", resolved = helv)
    } else {
        fb <- if (nzchar(arial)) {
            arial
        } else if (nzchar(helv)) {
            helv
        } else {
            "sans"
        }
        list(family = "", resolved = fb)
    }
    .figureFontCache$font <- res
    res
}

## Title size: 1.1 times the base size, capped at the preset's maximum text
## size when the base size itself respects that maximum.
.specTitleSize <- function(baseSize, maxSize) {
    title <- round(baseSize * 1.1, 2)
    if (!is.na(maxSize) && baseSize <= maxSize) {
        title <- min(title, maxSize)
    }
    title
}

## Sizes for drawn marks, all derived from the figure spec and its style
## (.styleTable()) so that one spec drives the whole figure: geom text at the
## axis text size, lines at the spec's stroke weight times the style's
## multiplier (points converted to ggplot2's mm with `ggplot2::.pt`), points
## in proportion to the base text size (2 at the 10 pt default) times the
## style's multiplier, and the point edge: its color, and its width as a
## ggplot2 `stroke`, which is drawn `stroke * .stroke / 2` wide where a line
## is drawn `linewidth * .pt` wide.
.specGeomSizes <- function(sp) {
    st <- .styleOf(sp)
    forms <- c(
        "axisCap", "titleMark", "points", "ringFill", "threshold", "counts",
        "groupNames", "spread", "bars", "cells", "ellipseLine",
        "labelsAvoid"
    )
    c(
        list(
            text = sp$axisSize / ggplot2::.pt,
            line = sp$lineWidth * st$lineScale / ggplot2::.pt,
            point = sp$baseSize / 5 * st$pointScale,
            stroke = sp$lineWidth * st$edgeScale * 2 / ggplot2::.stroke,
            edge = st$edge, quietEdge = st$quietEdge,
            ellipseFill = st$ellipseFill, face = st$face
        ),
        st[forms]
    )
}

.presetTextLimits <- function(preset) {
    pRow <- .journalPresetTable()[[preset]]
    list(
        minSize = if (is.null(pRow$minSize)) 5 else pRow$minSize,
        maxSize = if (is.null(pRow$maxSize)) NA_real_ else pRow$maxSize,
        minLineWidth = if (is.null(pRow$minLineWidth)) {
            0.25
        } else {
            pRow$minLineWidth
        },
        maxHeight = if (is.null(pRow$maxHeight)) NA_real_ else pRow$maxHeight,
        formats = pRow$formats
    )
}

.checkPosNum <- function(val, nm) {
    ok <- is.numeric(val) && length(val) == 1L && is.finite(val) && val > 0
    if (!ok) {
        .mastroAbort(.cliLiteral(sprintf(
            "`%s` must be a single positive number.", nm
        )))
    }
    as.numeric(val)
}

.warnTextSizeLimits <- function(sp) {
    lim <- if (is.null(sp$minSize)) {
        .presetTextLimits(sp$preset)
    } else {
        list(minSize = sp$minSize, maxSize = sp$maxSize)
    }
    sizes <- c(sp$baseSize, sp$titleSize, sp$axisSize, sp$legendSize)
    if (min(sizes) < lim$minSize) {
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "The smallest text of this figure is %.3g pt",
                        "(`baseSize = %.3g`), below the %g pt minimum of the",
                        "\"%s\" preset."
                    ),
                    min(sizes), sp$baseSize, lim$minSize, sp$preset
                )),
                "x" = "Text below the minimum may be rejected or unreadable.",
                "i" = "Raise `baseSize` in `figureSpec()`."
            ),
            class = "mastro_warning_assumption"
        )
    }
    if (!is.na(lim$maxSize) && max(sizes) > lim$maxSize) {
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "The largest text of this figure is %.3g pt",
                        "(`baseSize = %.3g`), above the %g pt maximum of the",
                        "\"%s\" preset."
                    ),
                    max(sizes), sp$baseSize, lim$maxSize, sp$preset
                )),
                "x" = "Text above the maximum does not meet the preset.",
                "i" = "Lower `baseSize` in `figureSpec()`."
            ),
            class = "mastro_warning_assumption"
        )
    }
}

## Minimum-size and maximum-height check of a figure specification: text
## against the preset's own minimum and maximum, line weight against the
## preset's minimum (0.5 pt for ACS, 0.3 pt for Metabolomics, 0.25 pt
## otherwise), height against the preset's maximum where defined, width >= 30
## mm, and, for raster output only, dpi >= 300.
.warnFigureLegibility <- function(sp, raster = TRUE) {
    .warnTextSizeLimits(sp)
    minLw <- if (!is.null(sp$minLineWidth)) sp$minLineWidth else 0.25
    if (sp$lineWidth < minLw) {
        .mastroWarn(
            sprintf(
                paste(
                    "`lineWidth = %.2g` pt is below the %.2g pt minimum",
                    "line weight of the \"%s\" preset."
                ),
                sp$lineWidth, minLw, sp$preset
            ),
            class = "mastro_warning_assumption"
        )
    }
    if (!is.null(sp$maxHeight) && !is.na(sp$maxHeight) &&
            sp$height > sp$maxHeight) {
        .mastroWarn(
            sprintf(
                paste(
                    "`height = %.1f` mm exceeds the %.1f mm maximum height",
                    "of the \"%s\" preset."
                ),
                sp$height, sp$maxHeight, sp$preset
            ),
            class = "mastro_warning_assumption"
        )
    }
    if (isTRUE(raster) && sp$dpi < 300) {
        .mastroWarn(
            sprintf("`dpi = %d` is below 300 dpi print standard.", sp$dpi),
            class = "mastro_warning_assumption"
        )
    }
    if (sp$width < 30) {
        .mastroWarn(
            sprintf("`width = %.1f` mm is narrower than 30 mm.", sp$width),
            class = "mastro_warning_assumption"
        )
    }
}

.resolvePresetDims <- function(
    pRow, columns, width, height, ar, baseSize, lineWidth, dpi
) {
    wMm <- if (is.null(width)) {
        unname(pRow$widths[[columns]])
    } else {
        .checkPosNum(width, "width")
    }
    hMm <- if (is.null(height)) {
        round(wMm * ar, 1)
    } else {
        .checkPosNum(height, "height")
    }
    bPt <- if (is.null(baseSize)) {
        pRow$baseSize
    } else {
        .checkPosNum(baseSize, "baseSize")
    }
    lwPt <- if (is.null(lineWidth)) {
        pRow$lineWidth
    } else {
        .checkPosNum(lineWidth, "lineWidth")
    }
    dpiVal <- if (is.null(dpi)) {
        pRow$dpi
    } else {
        as.integer(round(.checkPosNum(dpi, "dpi")))
    }
    list(
        width = wMm, height = hMm, baseSize = bPt,
        lineWidth = lwPt, dpi = dpiVal
    )
}

#' Create a figure specification in mm and pt
#'
#' Defines physical dimensions in mm, font sizes and stroke weights in pt,
#' raster resolution in dpi, color-vision-safe palette family, and theme style
#' for MastroLab figures. Built-in presets cover *Metabolomics* (Springer),
#' *Nature*, *Analytical Chemistry* (ACS), *Elsevier*, *PLOS*, *Bioinformatics*
#' (OUP), and *Cell Press*. The `"default"` preset is a general screen and
#' manuscript-draft layout (150 / 165 / 180 mm at 10 pt and 300 dpi), not tied
#' to a single publisher.
#'
#' @details
#' Raster resolution defaults to 600 dpi for journal presets with lines and
#' text (`"nature"`, `"metabolomics"`, `"analchem"`, `"elsevier"`, `"plos"`).
#' For pure monochrome line art without shading, *Analytical Chemistry* (ACS)
#' and *Metabolomics* request 1200 dpi (`figureSpec("analchem", dpi = 1200)`),
#' or vector export (`"pdf"` / `"eps"`). All outputs are written in RGB color
#' mode, matching *Nature*, *Elsevier*, and *PLOS* guidance (no CMYK conversion
#' is performed). Where installed, Arial or Helvetica is used automatically;
#' otherwise the system sans-serif family is used and reported by
#' `saveFigure()`. Use the shared `tag` option on any plot function (see
#' `?figureOptions`) to add panel labels (`"a"`, `"b"`, ...).
#'
#' @param preset Journal preset: `"default"`, `"metabolomics"`, `"nature"`,
#'     `"analchem"`, `"elsevier"`, `"plos"`, `"bioinformatics"`, or `"cell"`.
#' @param columns Column span for journal presets: `"single"` (default),
#'     `"oneHalf"`, or `"double"`.
#' @param width,height Optional positive numbers giving exact figure width and
#'     height in millimeters (`NULL` uses the preset width and
#'     `width * aspectRatio`). Heights above a preset's published maximum
#'     (`"nature"`: 170 mm, `"plos"`: 222.3 mm, `"analchem"`: 232.8 mm) raise a
#'     `mastro_warning_assumption`.
#' @param aspectRatio Numeric height-to-width ratio used when `height = NULL`
#'     (`0.72` by default).
#' @param baseSize Optional base font size in points (`NULL` uses preset).
#'     Titles are 1.1 times and axis and legend text 0.9 times the base size;
#'     the title is capped at the preset's maximum text size where the preset
#'     has one (7 pt for `"nature"`, 12 pt for `"plos"`). A text size outside
#'     the preset's limits (`"nature"`: 5 to 7 pt, `"metabolomics"` and
#'     `"elsevier"`: at least 6 pt, `"plos"`: 8 to 12 pt, all others: at least
#'     5 pt) raises a `mastro_warning_assumption`.
#' @param lineWidth Optional stroke weight in points (`NULL` uses preset).
#'     Values below the preset's minimum line weight (`"analchem"`: 0.5 pt,
#'     `"metabolomics"`: 0.3 pt, all others: 0.25 pt) raise a
#'     `mastro_warning_assumption`.
#' @param dpi Optional integer dots per inch for raster export (`NULL` uses
#'     preset: 600 dpi for journal presets, 300 dpi for `"default"` and
#'     `"cell"`, 350 dpi for `"bioinformatics"`). Pass `dpi = 1200` for pure
#'     line-art raster export where required (e.g. ACS).
#' @param palette Color palette of the groups:
#' - `"mastro"`: MastroLab's own palette, plum and teal first, eight
#'   colors kept apart for color-blind readers.
#' - `"okabeIto"`: seven colors, without black.
#' - `"tolBright"`: Paul Tol's bright scheme, seven colors.
#' - `"plasma"` or `"viridis"`: continuous color maps.
#'
#' `NULL` (the default) takes the session default (`setFigureDefaults()`)
#' in force when the spec is made, which is `"mastro"` unless changed. See
#' `mastroPalette()`. Ordered values (a color bar) are drawn in plasma
#' whatever the palette, stopping before its yellow end, except with
#' `"viridis"`, which draws them in viridis.
#' @param style Look of the figure. The two house styles share Bold's weights
#'     and differ in their forms:
#' - `"mastro"` (the default): axes that stop at the first and last tick,
#'   a short plum rule, and the plot's family above the title. Counts and
#'   group names sit in pills, with median bars, lollipops, and heatmaps of
#'   separate cards.
#' - `"ring"`: the same axes and pills, the family in a plum tag, points
#'   as a tinted disc in a ring of their color, a shaded band between two
#'   cut-offs, rain clouds, rounded bars, and heatmaps of discs.
#'
#' The four plain styles:
#' - `"bold"`: thick axis lines, bold axis text, and larger points with a
#'   thin black edge (for talks and posters).
#' - `"modern"`: no axis lines, a light horizontal grid, and gray secondary
#'   text.
#' - `"journal"`: thin axis lines and plain text.
#' - `"prism"`: delegates to `ggprism::theme_prism()` when `ggprism` is
#'   installed.
#'
#' Every style takes its sizes from the spec, so each preset stays within
#' its text limits. `NULL` (the default) takes the session default in force
#' when the spec is made, which is `"mastro"` unless changed. See
#' `figureOptions` for the forms and where they fall back.
#'
#' @return An S3 `mastroFigureSpec` list. Besides the sizes it holds
#'     `minSize` and `maxSize`, the preset's smallest and largest accepted
#'     text size in points (`maxSize` is `NA` when the preset states none).
#'
#' @section What it needs:
#' - Base R only (`style = "prism"` requires `ggprism` in `Suggests` when
#'   rendered via `themeMastro()`).
#'
#' @references
#' Rougier NP, Droettboom M, Bourne PE (2014) Ten simple rules for better
#' figures. *PLoS Comput Biol* 10(9):e1003833.
#' \doi{10.1371/journal.pcbi.1003833}
#'
#' Crameri F, Shephard GE, Heron PJ (2020) The misuse of colour in science
#' communication. *Nat Commun* 11(1):5444. \doi{10.1038/s41467-020-19160-7}
#'
#' @family figures
#' @seealso `themeMastro()`, `setFigureDefaults()`, `mastroPalette()`,
#'     `saveFigure()`, `plotFeature()`, `plotData()`, and the website article
#'     `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' spec <- figureSpec("metabolomics", columns = "single")
#' spec
#' figureSpec("nature", style = "journal", palette = "okabeIto")
figureSpec <- function(
    preset = c(
        "default", "metabolomics", "nature",
        "analchem", "elsevier", "plos", "bioinformatics", "cell"
    ),
    columns = c("single", "oneHalf", "double"),
    width = NULL, height = NULL, aspectRatio = 0.72,
    baseSize = NULL, lineWidth = NULL, dpi = NULL,
    palette = NULL, style = NULL
) {
    preset <- .matchSpecArg(preset, "preset")
    columns <- .matchSpecArg(columns, "columns")
    look <- .sessionLook()
    palette <- .matchFigureChoice(
        if (is.null(palette)) look$palette else palette, .paletteNames,
        "palette"
    )
    style <- .matchFigureChoice(
        if (is.null(style)) look$style else style, names(.styleTable()),
        "style"
    )
    ar <- .checkPosNum(aspectRatio, "aspectRatio")
    pRow <- .journalPresetTable()[[preset]]
    dm <- .resolvePresetDims(
        pRow, columns, width, height, ar, baseSize, lineWidth, dpi
    )
    lim <- .presetTextLimits(preset)
    sp <- structure(
        list(
            preset = preset, columns = columns,
            width = dm$width, height = dm$height,
            baseSize = dm$baseSize,
            titleSize = .specTitleSize(dm$baseSize, lim$maxSize),
            axisSize = round(dm$baseSize * 0.9, 2),
            legendSize = round(dm$baseSize * 0.9, 2),
            lineWidth = dm$lineWidth, dpi = dm$dpi,
            minSize = lim$minSize, maxSize = lim$maxSize,
            minLineWidth = lim$minLineWidth, maxHeight = lim$maxHeight,
            formats = lim$formats,
            palette = palette, style = style
        ),
        class = "mastroFigureSpec",
        heightExplicit = !is.null(height) || !missing(aspectRatio)
    )
    .warnFigureLegibility(sp)
    sp
}

#' @export
print.mastroFigureSpec <- function(x, ...) {
    cat(sprintf(
        "mastroFigureSpec [%s, %s]: %.1f x %.1f mm | %.1f pt text | %d dpi\n",
        x$preset, x$columns, x$width, x$height, x$baseSize, x$dpi
    ))
    cat(sprintf(
        "  Stroke: %.2f pt | Palette: %s | Style: %s\n",
        x$lineWidth, x$palette, x$style
    ))
    invisible(x)
}

## A spec from `spec =`: `NULL` is the session default (setFigureDefaults()),
## a string is a preset, a `mastroFigureSpec` is used as it is.
.coerceFigureSpec <- function(spec) {
    if (is.null(spec)) {
        return(.sessionFigureSpec())
    }
    if (inherits(spec, "mastroFigureSpec")) {
        return(spec)
    }
    if (is.character(spec) && length(spec) == 1L) {
        return(figureSpec(preset = .matchSpecArg(spec, "preset", "spec")))
    }
    .mastroAbort(
        c(
            "`spec` must be a `mastroFigureSpec` object or preset name.",
            "x" = .cliLiteral(sprintf("You gave a %s.", class(spec)[1L])),
            "i" = "Use `figureSpec()`, a preset such as \"nature\", or `NULL`."
        ),
        class = "mastro_error_input"
    )
}

#' Build a ggplot2 theme from a MastroLab figure specification
#'
#' Translates a `mastroFigureSpec` (or journal preset string) into the
#' `ggplot2` theme of its style, with exact point typography and stroke weights.
#' Every style takes its text sizes from the spec (title, base and axis text)
#' and its line weights as multiples of the spec's, so each journal preset stays
#' within its text limits.
#'
#' - `"bold"`: axis lines and ticks 1.8 times the line weight, no grid or
#'   panel box, bold black axis text and titles, and a bold title.
#' - `"mastro"` and `"ring"`: Bold's theme. What sets the two house styles
#'   apart is drawn by the plot functions (floating axes, the family mark
#'   above the title, pills, the forms of points, bars and heatmap cells), so
#'   the theme alone does not give a plot their look.
#' - `"modern"`: no axis lines or box and a light horizontal grid only. Title
#'   is bold, subtitle and axis text are gray, and facet titles are bold and
#'   left-aligned without background.
#' - `"journal"`: thin axis lines at the spec line weight, no grid or box, and
#'   plain black text. Facet titles are bold and left-aligned without
#'   background.
#' - `"prism"`: `ggprism::theme_prism()`, with the spec's text sizes.
#'
#' The legend sits below the panel unless a plot or the user places it.
#' Added to a MastroLab plot with `+`, the theme replaces the plot's own,
#' the family mark of the house styles included; to restyle such a plot,
#' give it `style` or `spec`.
#'
#' @param spec A `mastroFigureSpec` object from `figureSpec()`, a preset
#'     character string (e.g. `"metabolomics"` or `"nature"`), or `NULL` (the
#'     default) for the session default (`setFigureDefaults()`).
#'
#' @return A complete `ggplot2::theme` object.
#'
#' @section What it needs:
#' - `ggplot2` (Imports). `style = "prism"` also requires `ggprism`
#'   (Suggests).
#'
#' @references
#' Rougier NP, Droettboom M, Bourne PE (2014) Ten simple rules for better
#' figures. *PLoS Comput Biol* 10(9):e1003833.
#' \doi{10.1371/journal.pcbi.1003833}
#'
#' @family figures
#' @seealso `figureSpec()`, `setFigureDefaults()`, `saveFigure()`, and the
#'     website article `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' p <- plotRSD(qcMetrics(exampleData(), verbose = FALSE))
#' p + themeMastro("metabolomics")
#' p + themeMastro(figureSpec(style = "journal"))
themeMastro <- function(spec = NULL) {
    sp <- .coerceFigureSpec(spec)
    ## A theme depends on the style and the sizes of the spec only, and
    ## building one is a tenth of the time of a plot call: each is built
    ## once in a session.
    key <- paste(
        sp$style, sp$baseSize, sp$titleSize, sp$axisSize, sp$legendSize,
        sp$lineWidth
    )
    if (is.null(.themeCache[[key]])) {
        base <- switch(
            .styleOf(sp)$theme,
            bold = .themeBold(sp),
            modern = .themeModern(sp),
            journal = .themeJournal(sp),
            prism = .themePrism(sp)
        )
        .themeCache[[key]] <- base + .themeTextSizes(sp)
    }
    .themeCache[[key]]
}

## The themes built in this session, by style and sizes (themeMastro()).
.themeCache <- new.env(parent = emptyenv())

## The legend title above the keys, so that a legend below the panel has
## the whole width for its keys, and facet titles drawn whole when a word
## is wider than its panel. The elements exist from ggplot2 3.5.0 and
## 3.4.0 on; older versions keep the title beside the keys and clip.
.themeNewerElements <- function() {
    has <- names(ggplot2::get_element_tree())
    args <- list()
    if ("legend.title.position" %in% has) {
        args$legend.title.position <- "top"
    }
    if ("strip.clip" %in% has) {
        args$strip.clip <- "off"
    }
    do.call(ggplot2::theme, args)
}

## A compact legend, sized in proportion to the spec like every size of a
## style, as theme elements by name: keys 1.4 times the base text size, no
## margin around the legend, rows of keys close together, and the legend
## 0.6 of a base size from the plot. A legend of two rows below a
## single-column figure otherwise takes a third of its height.
.legendCompactElements <- function(sp) {
    b <- sp$baseSize
    args <- list(
        legend.key.size = ggplot2::unit(1.4 * b, "pt"),
        legend.margin = ggplot2::margin(0, 0, 0, 0),
        legend.box.spacing = ggplot2::unit(0.6 * b, "pt")
    )
    if ("legend.key.spacing.y" %in% names(ggplot2::get_element_tree())) {
        args$legend.key.spacing.y <- ggplot2::unit(0.1 * b, "pt")
    }
    args
}

## The spacing of every MastroLab style that follows the base text size
## and is not text, as theme elements by name: the compact legend, and the
## plot's margins (half a base size; one on the right, so that the last
## tick label of the x axis is not cut). saveFigure() sets them again for
## the size it saves at.
.spacingElements <- function(sp) {
    half <- sp$baseSize / 2
    c(.legendCompactElements(sp), list(
        plot.margin = ggplot2::margin(half, 2 * half, half, half)
    ))
}

.themeSpacing <- function(sp) {
    do.call(ggplot2::theme, .spacingElements(sp))
}

## What every style shares: a white panel without grid or box, a compact
## legend below with its title above the keys, the title aligned with the
## plot's left edge, facet strips without background.
.themeCommon <- function(sp) {
    lwMm <- sp$lineWidth / ggplot2::.pt
    ggplot2::theme_grey(
        base_size = sp$baseSize, base_family = "",
        base_line_size = lwMm, base_rect_size = lwMm
    ) +
        .themeNewerElements() +
        .themeSpacing(sp) +
        ggplot2::theme(
            text = ggplot2::element_text(colour = "black"),
            panel.background = ggplot2::element_rect(
                fill = "white", colour = NA
            ),
            panel.border = ggplot2::element_blank(),
            panel.grid = ggplot2::element_blank(),
            strip.background = ggplot2::element_blank(),
            legend.key = ggplot2::element_blank(),
            legend.position = "bottom",
            legend.box = "vertical",
            plot.title.position = "plot"
        )
}

## The text sizes of every style, from the spec only: the title at the
## spec's title size, axis titles and facet titles at the base size, the rest
## at the axis text size.
.themeTextSizes <- function(sp) {
    txt <- function(size, ...) ggplot2::element_text(size = size, ...)
    ggplot2::theme(
        text = txt(sp$baseSize),
        title = txt(sp$baseSize),
        plot.title = txt(sp$titleSize, face = "bold", hjust = 0),
        plot.subtitle = txt(sp$axisSize, hjust = 0),
        plot.caption = txt(sp$axisSize),
        plot.tag = txt(sp$titleSize),
        axis.title = txt(sp$baseSize),
        axis.text = txt(sp$axisSize),
        strip.text = txt(sp$baseSize),
        legend.title = txt(sp$axisSize),
        legend.text = txt(sp$legendSize)
    )
}

.themeAxisLines <- function(mult, colour = "black") {
    ggplot2::theme(
        axis.line = ggplot2::element_line(
            colour = colour, linewidth = ggplot2::rel(mult)
        ),
        axis.ticks = ggplot2::element_line(
            colour = colour, linewidth = ggplot2::rel(mult)
        )
    )
}

.themeBold <- function(sp) {
    bold <- ggplot2::element_text(colour = "black", face = "bold")
    .themeCommon(sp) +
        .themeAxisLines(.styleOf(sp)$axisLine) +
        .themeBoldTicks(sp) +
        ggplot2::theme(
            axis.text = bold,
            axis.title = bold,
            strip.text = ggplot2::element_text(face = "bold")
        )
}

## Bold's longer ticks, in proportion to the base text size.
.themeBoldTicks <- function(sp) {
    ggplot2::theme(
        axis.ticks.length = ggplot2::unit(0.35 * sp$baseSize, "pt")
    )
}

.themeModern <- function(sp) {
    grey <- ggplot2::element_text(colour = .reservedColors[["inkLight"]])
    .themeCommon(sp) +
        ggplot2::theme(
            axis.line = ggplot2::element_blank(),
            axis.ticks = ggplot2::element_blank(),
            panel.grid.major.y = ggplot2::element_line(
                colour = "#e8e7e2", linewidth = ggplot2::rel(0.6)
            ),
            axis.text = grey,
            axis.title = grey,
            plot.subtitle = grey,
            strip.text = ggplot2::element_text(face = "bold", hjust = 0)
        )
}

.themeJournal <- function(sp) {
    plain <- ggplot2::element_text(colour = "black", face = "plain")
    .themeCommon(sp) +
        .themeAxisLines(.styleOf(sp)$axisLine) +
        ggplot2::theme(
            axis.text = plain,
            axis.title = plain,
            strip.text = ggplot2::element_text(face = "bold", hjust = 0)
        )
}

.themePrism <- function(sp) {
    if (!requireNamespace("ggprism", quietly = TRUE)) {
        .mastroAbort(
            c(
                "`style = \"prism\"` requires package `ggprism`.",
                "i" = "Install it with `install.packages(\"ggprism\")`."
            ),
            class = "mastro_error_backend"
        )
    }
    ggprism::theme_prism(base_size = sp$baseSize)
}

#' Colors of a MastroLab palette
#'
#' Returns the colors of one of the group palettes that MastroLab figures
#' use. Plots give groups their colors by position in the levels of the
#' grouping column, so the first color goes to the first group in every figure.
#'
#' @param name Palette name:
#' - `"mastro"` (default): plum and teal, then six colors chosen so that
#'   every pair stays apart for color-blind readers.
#' - `"okabeIto"`: Okabe and Ito (2008), seven colors, without black
#'   (which is reserved for pooled QCs).
#' - `"tolBright"`: Paul Tol's bright scheme, seven colors.
#' - `"plasma"` or `"viridis"`: the two color maps, cut into as many
#'   colors as asked for.
#'
#' As colors of groups the two color maps suit few groups: for readers
#' with red-green color blindness neighboring plasma colors are hard to
#' tell apart beyond four groups, and viridis colors beyond six.
#' @param n Optional number of colors. `NULL` (default) gives the whole
#'     palette (eight colors for `"plasma"` and `"viridis"`). Beyond a
#'     palette's length the colors repeat, with a `mastro_warning_input`
#'     warning.
#'
#' @return A character vector of hex colors.
#'
#' @section What it needs:
#' - Nothing beyond `ggplot2` (`Imports`), which computes `"plasma"` and
#'   `"viridis"`.
#'
#' @references
#' Okabe M, Ito K (2008) Color Universal Design (CUD): how to make figures
#' and presentations that are friendly to colorblind people.
#' <https://jfly.uni-koeln.de/color/>
#'
#' Machado GM, Oliveira MM, Fernandes LAF (2009) A physiologically-based
#' model for simulation of color vision deficiency. *IEEE Trans Vis Comput
#' Graph* 15(6):1291-1298. \doi{10.1109/TVCG.2009.113}
#'
#' @family figures
#' @seealso `figureSpec()`, `setFigureDefaults()`, and the website article
#'     `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' mastroPalette()
#' mastroPalette("okabeIto", n = 3)
mastroPalette <- function(name = "mastro", n = NULL) {
    name <- .matchFigureChoice(name, .paletteNames, "name")
    if (is.null(n)) {
        n <- if (name %in% names(.colorMapEnd)) 8L else
            length(.paletteColors[[name]])
    }
    ok <- is.numeric(n) && length(n) == 1L && is.finite(n) && n >= 1 &&
        n == round(n)
    if (!ok) {
        .mastroAbort(
            c(
                "`n` must be a single whole number of at least 1.",
                "x" = .cliLiteral(sprintf(
                    "You gave %s.", paste(format(n), collapse = ", ")
                ))
            ),
            class = "mastro_error_input"
        )
    }
    unname(.groupColors(as.character(seq_len(n)), name))
}

#' Set the figure defaults of the session
#'
#' Sets the figure specification that every MastroLab plot function uses when
#' its `spec` is `NULL`: the style, the palette, the journal preset and the
#' other arguments of `figureSpec()`. Each call changes only the arguments it
#' names. The defaults last until the R session ends or `reset = TRUE`; they are
#' kept inside the package and never written to the global environment or to an
#' options file.
#'
#' Precedence, lowest to highest: the style's own defaults, the session
#' default set here, the `spec` given to a plot function, and the arguments of
#' the plot call. A `figureSpec()` made without `style` or `palette` takes
#' them from the session default in force when it is made. A spec made before
#' a call to `setFigureDefaults()` keeps the style and palette it was made
#' with, and a plot given that spec draws them.
#'
#' @param ... Named arguments of `figureSpec()`, for example
#'     `style = "journal"`, `palette = "okabeIto"`, `preset = "nature"`.
#'     Setting one to `NULL` returns it to the package default.
#' @param reset Logical scalar (`FALSE` by default). `TRUE` restores the
#'     package defaults before applying `...`. Those defaults come from
#'     `figureSpec()`: `"mastro"` style, the MastroLab palette, and `"default"`
#'     preset.
#'
#' @return With no arguments, the current default `mastroFigureSpec`. With
#'     arguments, the previous default, invisibly (so that it can be restored
#'     with `setFigureDefaults(reset = TRUE)` and the previous arguments).
#'
#' @section What it needs:
#' - Nothing; it changes only the session's figure defaults.
#'
#' @family figures
#' @seealso `figureSpec()`, `themeMastro()`, `mastroPalette()`, and the website
#'     article `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' setFigureDefaults()
#' ## Plain journal boxes with the Okabe-Ito palette:
#' old <- setFigureDefaults(style = "journal", palette = "okabeIto")
#' setFigureDefaults()$style
#' setFigureDefaults(reset = TRUE)
setFigureDefaults <- function(..., reset = FALSE) {
    args <- list(...)
    old <- .sessionFigureSpec()
    if (length(args) == 0L && !isTRUE(reset)) {
        return(old)
    }
    .checkFigureDefaultArgs(args)
    ## The new default is built (and so checked) before anything is
    ## stored: a call that fails leaves the session default as it was.
    merged <- utils::modifyList(
        if (isTRUE(reset)) list() else .figureDefaults$args, args
    )
    sp <- NULL
    if (length(merged) > 0L) {
        ## From the package defaults, not the current ones: an argument set
        ## back to NULL returns to the package default.
        base <- list(style = .defaultStyle, palette = "mastro")
        sp <- do.call(figureSpec, utils::modifyList(base, merged))
    }
    .figureDefaults$args <- merged
    .figureDefaults$spec <- sp
    invisible(old)
}

.checkFigureDefaultArgs <- function(args) {
    nms <- names(args)
    if (length(args) > 0L && (is.null(nms) || any(!nzchar(nms)))) {
        .mastroAbort(
            c(
                "Every argument of `setFigureDefaults()` must be named.",
                "i" = "For example `setFigureDefaults(style = \"journal\")`."
            ),
            class = "mastro_error_input"
        )
    }
    unknown <- setdiff(nms, names(formals(figureSpec)))
    if (length(unknown) > 0L) {
        .mastroAbort(
            c(
                "`setFigureDefaults()` takes the arguments of `figureSpec()`.",
                "x" = .cliLiteral(sprintf(
                    "Not one of them: %s.", .formatExamples(unknown)
                )),
                "i" = .cliLiteral(sprintf(
                    "They are %s.",
                    .formatExamples(names(formals(figureSpec)), 10L)
                ))
            ),
            class = "mastro_error_input"
        )
    }
    invisible(args)
}

.findStoredStatAnnotation <- function(x, result) {
    rd <- SummarizedExperiment::rowData(x)
    hasMr <- "mastroResults" %in% colnames(rd) &&
        methods::is(rd$mastroResults, "DataFrame") &&
        ncol(rd$mastroResults) > 0L
    if (!hasMr) {
        if (!is.null(result)) {
            .mastroAbort(.cliLiteral(sprintf(
                "Result \"%s\" not found in `rowData(x)$mastroResults`.",
                result
            )))
        }
        return(NULL)
    }
    mr <- rd$mastroResults
    if (!is.null(result)) {
        cand <- if (result %in% colnames(mr)) {
            result
        } else if (paste0(result, "_features") %in% colnames(mr)) {
            paste0(result, "_features")
        } else {
            .mastroAbort(.cliLiteral(sprintf(
                "Result \"%s\" not found in `rowData(x)$mastroResults`.",
                result
            )))
        }
        return(list(name = cand, tbl = mr[[cand]]))
    }
    ## Without a name: the first stored result that is not a detection
    ## result (testDetection()), so that one stored beside the others never
    ## changes which features are drawn.
    isDet <- vapply(colnames(mr), function(nm) {
        identical(S4Vectors::metadata(mr[[nm]])$verb, "testDetection")
    }, logical(1))
    if (all(isDet)) {
        return(NULL)
    }
    first <- colnames(mr)[!isDet][1L]
    list(name = first, tbl = mr[[first]])
}

.selectPlotFeatures <- function(x, features, statHit, topN) {
    if (!is.null(features)) {
        return(.resolveFeatureSelection(x, features))
    }
    rNames <- rownames(x)
    actNames <- rNames[.activeFeatures(x)]
    if (length(actNames) == 0L) {
        .mastroAbort(
            "No active features available to draw in `plotFeature()`.",
            class = "mastro_error_requirement"
        )
    }
    if (!is.null(statHit)) {
        tbl <- statHit$tbl
        pCol <- if ("pcPValue" %in% colnames(tbl)) "pcPValue" else "pValue"
        if (pCol %in% colnames(tbl)) {
            pSub <- as.numeric(tbl[actNames, pCol])
            ord <- order(pSub, na.last = TRUE)
            k <- min(as.integer(topN), length(actNames))
            return(actNames[ord[seq_len(k)]])
        }
    }
    actNames[seq_len(min(as.integer(topN), length(actNames)))]
}

.formatFeatureFacetLabels <- function(featIds, statHit) {
    if (is.null(statHit)) {
        return(stats::setNames(featIds, featIds))
    }
    tbl <- statHit$tbl
    vapply(featIds, function(id) {
        qCol <- if ("pcAdjPValue" %in% colnames(tbl)) {
            "pcAdjPValue"
        } else if ("adjPValue" %in% colnames(tbl)) {
            "adjPValue"
        } else {
            NULL
        }
        if (is.null(qCol) || !is.finite(tbl[id, qCol])) {
            return(id)
        }
        extra <- if ("classification" %in% colnames(tbl)) {
            sprintf(", %s", tbl[id, "classification"])
        } else {
            ""
        }
        sprintf("%s (q = %.2g%s)", id, tbl[id, qCol], extra)
    }, character(1))
}

.deterministicSpread <- function(grpVec, width = 0.15) {
    off <- numeric(length(grpVec))
    for (lvl in unique(grpVec)) {
        idx <- which(grpVec == lvl)
        k <- length(idx)
        if (k > 1L) {
            off[idx] <- seq(-width, width, length.out = k)
        }
    }
    off
}

.buildFeatureLongDf <- function(
    x, layName, featIds, group, fLabels, order = NULL
) {
    cd <- SummarizedExperiment::colData(x)
    if (!group %in% colnames(cd)) {
        .mastroAbort(.cliLiteral(sprintf(
            "Column \"%s\" not found in `colData(x)`.", group
        )))
    }
    sMask <- .selectSampleMask(x, samples = "study")
    mat <- SummarizedExperiment::assay(x, layName)[featIds, sMask, drop = FALSE]
    rawG <- cd[[group]][sMask]
    gLvls <- if (is.factor(rawG)) {
        levels(droplevels(rawG))
    } else {
        sort(unique(as.character(rawG[!is.na(rawG)])))
    }
    shownOrder <- intersect(order, gLvls)
    if (length(shownOrder) > 0L) {
        gLvls <- .orderLevels(gLvls, shownOrder)
    }
    grpChr <- as.character(rawG)
    sIds <- colnames(mat)
    rows <- lapply(featIds, function(fid) {
        vals <- as.numeric(mat[fid, ])
        keep <- is.finite(vals) & !is.na(grpChr)
        gSub <- factor(grpChr[keep], levels = gLvls)
        cnts <- table(gSub)
        dispLvls <- sprintf("%s\n(n = %d)", gLvls, as.integer(cnts[gLvls]))
        gDisp <- factor(
            sprintf("%s\n(n = %d)", as.character(gSub), as.integer(cnts[gSub])),
            levels = dispLvls
        )
        ## The position on the feature's own axis, which holds only the
        ## groups that have a value for it.
        gNum <- as.integer(droplevels(gDisp))
        data.frame(
            feature = fid,
            featureFacet = unname(fLabels[[fid]]),
            sample = sIds[keep],
            group = gSub,
            groupDisplay = gDisp,
            xJitter = gNum + .deterministicSpread(as.character(gSub)),
            abundance = vals[keep],
            stringsAsFactors = FALSE
        )
    })
    df <- do.call(rbind, rows)
    df$featureFacet <- factor(df$featureFacet, levels = unname(fLabels))
    df$groupDisplay <- .displayLevelsInGroupOrder(df)
    df
}

## The axis texts of all features in group order. Features can differ in
## their group sizes ("control (n = 7)" and "control (n = 8)"); joining their
## rows puts the texts in order of appearance, which would draw one feature's
## boxes over another group's position; when the sizes agree, the order is
## that of appearance.
.displayLevelsInGroupOrder <- function(df) {
    disp <- as.character(df$groupDisplay)
    factor(disp, levels = unique(disp[order(as.integer(df$group))]))
}

## The stored adjusted p-value column of a feature table, as the facet titles
## read it.
.storedQColumn <- function(tbl) {
    if ("pcAdjPValue" %in% colnames(tbl)) {
        return("pcAdjPValue")
    }
    if ("adjPValue" %in% colnames(tbl)) {
        return("adjPValue")
    }
    NULL
}

## One bracket per feature between the two groups of a stored two-group
## contrast: from the denominator to the numerator group, 8% of the feature's
## range above its highest value, labeled with the stored adjusted p-value.
## NULL when the result is not a two-group contrast of groups in the plot.
.featureBrackets <- function(df, statHit) {
    if (is.null(statHit)) {
        return(NULL)
    }
    meta <- S4Vectors::metadata(statHit$tbl)
    qCol <- .storedQColumn(statHit$tbl)
    pair <- c(meta$denominator, meta$numerator)
    lv <- levels(df$group)
    isPair <- identical(meta$verb, "testContrast") && !is.null(qCol) &&
        length(pair) == 2L && all(pair %in% lv)
    if (!isPair) {
        return(NULL)
    }
    feats <- unique(df$feature)
    q <- as.numeric(statHit$tbl[feats, qCol])
    ## Each feature's axis holds the groups that have a value for it: the
    ## bracket joins the pair where they are on that axis, and is not
    ## drawn when one of the two has no value.
    at <- vapply(feats, function(f) {
        present <- levels(droplevels(df$group[df$feature == f]))
        as.numeric(match(pair, present))
    }, numeric(2))
    keep <- is.finite(q) & !is.na(at[1L, ]) & !is.na(at[2L, ])
    feats <- feats[keep]
    if (length(feats) == 0L) {
        return(NULL)
    }
    top <- vapply(feats, function(f) {
        v <- df$abundance[df$feature == f]
        max(v) + 0.08 * diff(range(v))
    }, numeric(1))
    data.frame(
        feature = feats,
        featureFacet = df$featureFacet[match(feats, df$feature)],
        x = at[1L, keep], xend = at[2L, keep],
        y = unname(top), label = sprintf("q = %.2g", q[keep]),
        stringsAsFactors = FALSE
    )
}

.bracketLayers <- function(br, fo) {
    if (is.null(br)) {
        return(list())
    }
    ink <- .reservedColors[["ink"]]
    list(
        ggplot2::geom_segment(
            ggplot2::aes(
                x = .data$x, xend = .data$xend, y = .data$y, yend = .data$y
            ),
            data = br, inherit.aes = FALSE, colour = ink,
            linewidth = fo$sizes$line
        ),
        ggplot2::geom_text(
            ggplot2::aes(
                x = (.data$x + .data$xend) / 2, y = .data$y,
                label = .data$label
            ),
            data = br, inherit.aes = FALSE, vjust = -0.5, colour = ink,
            size = fo$sizes$text, fontface = fo$sizes$face
        )
    )
}

## Strip text: the feature alone where a bracket carries its q-value, the
## stored facet text otherwise. A labeller, so the data keep `featureFacet`.
.featureStripLabeller <- function(df, br) {
    if (is.null(br)) {
        return("label_value")
    }
    lv <- levels(df$featureFacet)
    ids <- df$feature[match(lv, df$featureFacet)]
    ggplot2::as_labeller(
        stats::setNames(ifelse(ids %in% br$feature, ids, lv), lv)
    )
}

## Logical vector flagging which rows of `df` come from imputed cells (finite
## in the plotted layer while recorded as non-measured in `valueStatus(x)`).
.featureImputedMask <- function(x, df) {
    if (nrow(df) == 0L) {
        return(logical())
    }
    vs <- .valueStatusOf(x)
    rIdx <- match(df$feature, rownames(vs))
    cIdx <- match(df$sample, colnames(vs))
    valid <- !is.na(rIdx) & !is.na(cIdx)
    out <- rep(FALSE, nrow(df))
    if (any(valid)) {
        st <- vs[cbind(rIdx[valid], cIdx[valid])]
        out[valid] <- !is.na(st) & st != "measured"
    }
    out
}

## The form of the summary of a feature plot: the style's, with the
## fallbacks of .spreadForm() from the smallest number of values a drawn
## group has for a feature and from the number of groups that stand side
## by side (the groups of one facet times the columns of facets).
.featureSpreadForm <- function(df, fo) {
    if (nrow(df) == 0L) {
        return("box")
    }
    n <- table(df$feature, df$group)
    pos <- n[n > 0L]
    if (length(pos) == 0L) {
        return("box")
    }
    cols <- ggplot2::wrap_dims(nrow(n))[2L]
    .spreadForm(fo, pos, across = cols * ncol(n))
}

.featureBase <- function(df, cols, fo, group, br, form, impMask = NULL) {
    hasImputed <- !is.null(impMask) && any(impMask)
    byGroup <- ggplot2::aes(colour = .data$group, fill = .data$group)
    relabel <- fo$opts$relabel
    dispLab <- function(x) {
        if (is.null(relabel)) {
            return(x)
        }
        vapply(as.character(x), function(s) {
            parts <- strsplit(s, "\n", fixed = TRUE)[[1L]]
            if (length(parts) >= 1L) {
                parts[1L] <- .readerLabel(parts[1L], relabel)
            }
            paste(parts, collapse = "\n")
        }, character(1), USE.NAMES = FALSE)
    }
    grpTitle <- .relabelColumnTitle(group, relabel)
    if (!hasImputed) {
        shapes <- stats::setNames(
            rep(.fillableShapes, length.out = length(cols)), names(cols)
        )
        spread <- .spreadLayers(fo, form, byGroup)
        points <- list(
            fo,
            ggplot2::aes(
                x = .data$xJitter, fill = .data$group, shape = .data$group
            ),
            shape = NULL
        )
        if (spread$nudge != 0) {
            points$position <- ggplot2::position_nudge(x = spread$nudge)
        }
        return(
            ggplot2::ggplot(
                df, ggplot2::aes(x = .data$groupDisplay, y = .data$abundance)
            ) +
                spread$under +
                do.call(.geomPoints, points) +
                spread$over +
                .scaleGroupColors(
                    cols, name = grpTitle, labels = .labelFn(relabel)
                ) +
                ggplot2::scale_shape_manual(
                    values = shapes, name = grpTitle,
                    labels = .labelFn(relabel)
                ) +
                ggplot2::facet_wrap(
                    ~featureFacet, scales = "free",
                    labeller = .featureStripLabeller(df, br)
                ) +
                ggplot2::scale_x_discrete(
                    labels = dispLab,
                    expand = ggplot2::expansion(add = 0.65)
                ) +
                ggplot2::scale_y_continuous(
                    expand = ggplot2::expansion(mult = c(0.05, 0.15))
                )
        )
    }
    measDf <- df[!impMask, , drop = FALSE]
    impDf <- df[impMask, , drop = FALSE]
    lvOrig <- c("Measured", "Imputed")
    measDf$valueOrigin <- factor(rep("Measured", nrow(measDf)), levels = lvOrig)
    impDf$valueOrigin <- factor(rep("Imputed", nrow(impDf)), levels = lvOrig)
    spread <- if (nrow(measDf) > 0L) {
        .spreadLayers(fo, form, byGroup, data = measDf)
    } else {
        list(under = NULL, over = NULL, nudge = 0)
    }
    posArg <- if (spread$nudge != 0) {
        list(position = ggplot2::position_nudge(x = spread$nudge))
    } else {
        list()
    }
    measLayer <- if (nrow(measDf) > 0L) {
        do.call(.geomPoints, c(list(
            fo,
            ggplot2::aes(
                x = .data$xJitter, fill = .data$group,
                shape = .data$valueOrigin
            ),
            data = measDf, shape = NULL
        ), posArg))
    }
    impAlpha <- if (is.null(fo$sizes$alpha)) 0.85 else fo$sizes$alpha
    impLayer <- do.call(ggplot2::geom_point, c(list(
        ggplot2::aes(
            x = .data$xJitter, colour = .data$group, shape = .data$valueOrigin
        ),
        data = impDf, size = fo$sizes$point * 0.9, alpha = impAlpha,
        stroke = max(fo$sizes$line * 1.4, 0.35)
    ), posArg))
    ink <- .reservedColors[["ink"]]
    ggplot2::ggplot(
        df, ggplot2::aes(x = .data$groupDisplay, y = .data$abundance)
    ) +
        spread$under +
        measLayer +
        impLayer +
        spread$over +
        .scaleGroupColors(cols, name = grpTitle, guide = "none") +
        ggplot2::scale_shape_manual(
            values = c(Measured = 21L, Imputed = 4L),
            breaks = lvOrig, drop = FALSE, name = "Value",
            guide = ggplot2::guide_legend(
                override.aes = list(fill = c(ink, NA), colour = c(ink, ink))
            )
        ) +
        ggplot2::facet_wrap(
            ~featureFacet, scales = "free",
            labeller = .featureStripLabeller(df, br)
        ) +
        ggplot2::scale_x_discrete(
            labels = dispLab,
            expand = ggplot2::expansion(add = 0.65)
        ) +
        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0.05, 0.15))
        )
}

.storedResultLayer <- function(statHit) {
    if (is.null(statHit)) {
        return(NULL)
    }
    meta <- S4Vectors::metadata(statHit$tbl)
    cand <- if (!is.null(meta$valueLayer)) meta$valueLayer else meta$layer
    ok <- is.character(cand) && length(cand) == 1L && !is.na(cand) &&
        nzchar(cand)
    if (ok) cand else NULL
}

#' Plot metabolite distributions with individual observations and summaries
#'
#' Displays individual study-sample intensities with the median and
#' interquartile range of each group (avoiding bare mean/SE bar graphs;
#' Weissgerber et al. 2015). Plain styles (`"bold"`, `"modern"`, `"journal"`,
#' `"prism"`) draw a box plot. `"mastro"` draws a median bar with a line from
#' the first to the third quartile. `"ring"` draws a rain cloud (points,
#' median and quartiles, half the density of the points), which needs at least
#' 8 values in every group and room for it (see `figureOptions`). The subtitle
#' names the marks drawn. Prints exact per-group sample counts (`n`), and
#' shows stored FDR / consensus annotations from `results(x)` without running
#' statistical tests. The adjusted p-value of a stored two-group contrast is
#' drawn as a bracket between its two groups; other results keep it in the
#' facet title. Groups take their colors by position in the levels of the
#' grouping column, so a group has one color in every figure.
#'
#' Defaults of this plot: square facets (`aspect = 1`), no legend (the axis
#' names the groups), and opaque points.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param from Optional layer name in `layers(x)`. When `NULL` (default), reads
#'     the layer used by the selected stored test `result` (matching the tested
#'     values); without a stored test result, steps back past `"scaled"` layers
#'     while keeping imputed layers if present.
#' @param features Optional character or integer vector of feature IDs to plot
#'     (`NULL` selects the top `topN` features from `result`).
#' @param result Optional character string naming a stored feature result in
#'     `rowData(x)$mastroResults` (`NULL` uses the first stored table if
#'     present).
#' @param topN Integer number of features plotted when `features = NULL` (`4L`
#'     by default).
#' @param order Optional order of the groups, on the axis and in the colors
#'     (the first group takes the first color). Changes the order of the
#'     groups in `plotData()` too.
#' @param bracket Logical scalar (`TRUE` by default): draw the stored
#'     adjusted p-value of a two-group `testContrast()` result as a bracket
#'     between its two groups, in place of the value in the facet title.
#'     `FALSE` keeps the value in the facet title.
#'
#' @return A `ggplot2::ggplot` object. `plotData()` returns one row per sample
#'     and feature with columns `feature`, `featureFacet` (facet text with the
#'     stored q-value), `sample`, `group`, `groupDisplay`, `xJitter`, and
#'     `abundance`.
#'
#' @section What it needs:
#' - A `MastroExperiment` with a grouping column in `colData(x)`. When
#'   `from = NULL` and a stored test result is present, `plotFeature()` draws
#'   the layer that the stored test result read so the points shown match the
#'   values tested. Without a stored result, it steps back past `"scaled"`
#'   layers when `from = NULL` so y-axis units remain interpretable.
#'
#' @references
#' Weissgerber TL, Milic NM, Winham SJ, Garovic VD (2015) Beyond bar and line
#' graphs: time for a new data presentation paradigm. *PLoS Biol*
#' 13(4):e1002128. \doi{10.1371/journal.pbio.1002128}
#'
#' @family figures
#' @seealso `figureSpec()`, `figureOptions`, `saveFigure()`, `plotData()`,
#'     `plotVolcano()`, and the website article
#'     `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' p <- plotFeature(ex, features = rownames(ex)[1:2], group = "group")
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch", verbose = FALSE
#' )
#' plotFeature(ex, topN = 2L, style = "journal")
plotFeature <- function(
    x, features = NULL, group = "group", result = NULL, from = NULL,
    topN = 4L,
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL,
    order = NULL, bracket = TRUE
) {
    fo <- .figureOptions(environment())
    .checkFlag(bracket, "bracket")
    topN <- .checkTopN(topN)
    x <- .asMastro(x, requireRecord = TRUE)
    statHit <- .findStoredStatAnnotation(x, result)
    resolvedFrom <- if (is.null(from)) .storedResultLayer(statHit) else from
    layInfo <- .resolveLayer(x, from = resolvedFrom, stepBackScaled = TRUE)
    featIds <- .selectPlotFeatures(x, features, statHit, topN)
    fLabels <- .formatFeatureFacetLabels(featIds, statHit)
    df <- .buildFeatureLongDf(
        x, layInfo$layer, featIds, group, fLabels, order
    )
    cols <- .groupColors(
        .groupLevels(SummarizedExperiment::colData(x)[[group]]),
        fo$spec$palette, fo$opts$colors, order
    )[levels(df$group)]
    br <- if (bracket) .featureBrackets(df, statHit) else NULL
    impMask <- .featureImputedMask(x, df)
    hasImputed <- any(impMask)
    measDf <- if (hasImputed) df[!impMask, , drop = FALSE] else df
    form <- .featureSpreadForm(measDf, fo)
    subTxt <- if (!hasImputed) {
        sprintf("Points = individual study samples; %s", .spreadText[[form]])
    } else if (nrow(measDf) > 0L) {
        sprintf(
            paste0(
                "Points = study samples (%d imputed marked x); ",
                "%s (measured values only)"
            ),
            sum(impMask), .spreadText[[form]]
        )
    } else {
        sprintf(
            "All %d plotted study values are imputed (no measured summary)",
            sum(impMask)
        )
    }
    p <- .featureBase(df, cols, fo, group, br, form, impMask = impMask) +
        .bracketLayers(br, fo) +
        ggplot2::labs(
            title = "Feature distributions",
            subtitle = subTxt,
            x = .relabelColumnTitle(group, fo$opts$relabel),
            y = sprintf("Abundance (%s scale)", layInfo$scale)
        )
    out <- .finishFigure(p, fo, "contrast", defaults = list(
        aspect = 1, legend = if (hasImputed) "bottom" else "none",
        headroom = if (!is.null(br)) 1
    ))
    attr(out, "mastroFigure")$layer <- layInfo$layer
    out
}

#' Extract the tidy data frame behind any MastroLab plot
#'
#' Returns the underlying tidy `data.frame` stored inside a `ggplot2::ggplot`
#' object (or a named list of panel `data.frame`s for a multi-panel `patchwork`
#' figure) for transparent inspection, tabular export, or custom re-plotting.
#'
#' @param plot A `ggplot2::ggplot` (or `patchwork`) object returned by a
#'     `plot*()` function.
#'
#' @return A `data.frame` (or a named `list` of `data.frame`s for multi-panel
#'     `patchwork` plots).
#'
#' @section What it needs:
#' - Any `ggplot2::ggplot` object.
#'
#' @family figures
#' @seealso `figureOptions`, `plotFeature()`, `saveFigure()`, and the website
#'     article `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' p <- plotRSD(ex)
#' head(plotData(p))
plotData <- function(plot) {
    if (!inherits(plot, "ggplot")) {
        .mastroAbort("`plot` must be a `ggplot2::ggplot` object.")
    }
    if (inherits(plot, "patchwork")) {
        leaves <- Filter(
            function(sp) {
                !inherits(sp, "spacer") && !inherits(sp$data, "waiver")
            },
            .patchworkLeafPanels(plot)
        )
        if (length(leaves) > 1L) {
            nms <- paste0("panel", seq_along(leaves))
            out <- lapply(leaves, function(sp) as.data.frame(sp$data))
            return(stats::setNames(out, nms))
        }
        if (length(leaves) == 1L) {
            return(as.data.frame(leaves[[1L]]$data))
        }
    }
    as.data.frame(plot$data)
}
