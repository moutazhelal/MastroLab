## A scatter plot with long generated text and a legend of `n` classes,
## finished like every MastroLab plot.
fitPlot <- function(n = 4L, ..., defaults = list()) {
    df <- data.frame(
        x = seq_len(2L * n), y = rev(seq_len(2L * n)),
        g = rep(sprintf("Class %02d", seq_len(n)), 2L)
    )
    fo <- miniOptions(...)
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        MastroLab:::.geomPoints(
            fo, ggplot2::aes(fill = .data$g, shape = .data$g), shape = NULL
        ) +
        ggplot2::scale_shape_manual(
            values = rep(MastroLab:::.fillableShapes, 3L)[seq_len(n)]
        ) +
        ggplot2::labs(
            title = "A generated title longer than one column of a journal",
            subtitle = paste(
                "A subtitle of several clauses | with counts 12 of 345 |",
                "and thresholds |log2FC| >= 1 | that never fitted a column"
            ),
            caption = paste(
                "A caption that says in many words what the dashed line",
                "of the panel is and why it is where it is"
            ),
            x = "An x axis title with its unit and the contrast (a - b)",
            y = "A y axis title that is longer than the panel is tall"
        )
    MastroLab:::.finishFigure(p, fo, "model", defaults)
}

test_that("text widths are Helvetica's, bold 9% wider", {
    w <- MastroLab:::.textWidthPt
    ## "il": 222 + 222 thousandths of 10 pt; "M0": 833 + 556; a character
    ## without a width counts 600.
    expect_equal(w("il", 10), 4.44)
    expect_equal(w("M0", 10), 13.89)
    expect_equal(w("é", 10), 6)
    expect_equal(w(c("il", "M0"), 20), c(8.88, 27.78))
    expect_equal(w("il", 10, bold = TRUE), 4.44 * 1.09)
    expect_equal(w("", 10), 0)
    ## Against the PDF device's own Helvetica metrics: within 4%.
    txt <- c(
        "Layer: imputed | BH < 0.05: 19 of 70 tested features",
        "Median log2FC, log scale (treated - control)", "processBlank"
    )
    grDevices::pdf(NULL)
    withr::defer(grDevices::dev.off())
    grid::pushViewport(grid::viewport(gp = grid::gpar(fontsize = 10)))
    measured <- grid::convertWidth(grid::stringWidth(txt), "pt", TRUE)
    grid::popViewport()
    expect_lt(max(abs(w(txt, 10) / measured - 1)), 0.04)
})

test_that("text is wrapped between words, each line on its own", {
    wrap <- MastroLab:::.wrapText
    ## "aaaa" is 4 x 5.56 = 22.24 pt at 10 pt and a space 2.78 pt: two
    ## words (47.26 pt) fit 50 pt, three (72.28 pt) do not.
    expect_identical(wrap("aaaa aaaa aaaa", 50, 10), "aaaa aaaa\naaaa")
    expect_identical(wrap("aaaa aaaa aaaa", 80, 10), "aaaa aaaa aaaa")
    ## Bold runs wider: 2 x 24.24 + 3.03 = 51.5 pt exceeds 50 pt.
    expect_identical(
        wrap("aaaa aaaa aaaa", 50, 10, bold = TRUE), "aaaa\naaaa\naaaa"
    )
    ## A line break the text has is kept; each line is wrapped on its own.
    expect_identical(
        wrap("aaaa aaaa aaaa\naaaa", 50, 10), "aaaa aaaa\naaaa\naaaa"
    )
    ## A word wider than the room stays whole, and so does anything that
    ## is not one string.
    long <- strrep("a", 40L)
    expect_identical(wrap(paste(long, "aaaa"), 50, 10), paste0(long, "\naaaa"))
    expect_null(wrap(NULL, 50, 10))
    expect_identical(wrap(NA_character_, 50, 10), NA_character_)
    ## The words never change.
    txt <- "12 of 345 tested | |log2FC| >= 1 (treated - control)"
    expect_identical(oneLine(wrap(txt, 60, 10)), txt)
})

test_that("absolute units are read in points without a device", {
    pt <- MastroLab:::.unitPt
    expect_equal(pt(grid::unit(2, "pt")), 2)
    expect_equal(pt(grid::unit(25.4, "mm")), 72.27)
    expect_equal(pt(grid::unit(1, "inches")), 72.27)
    expect_equal(pt(grid::unit(1.2, "lines")), 17.28)
    expect_equal(pt(grid::unit(c(1, 2), "cm")), c(72.27, 144.54) / 2.54)
    expect_equal(pt(NULL, 7), 7)
    expect_equal(pt(grid::unit(1, "npc"), 7), 7)
    expect_null(grDevices::dev.list())
})

test_that("titles, axis titles and legend fit a single column in every style", {
    skipIfFastTests()
    ## Unfitted, the same plot runs off the figure at every journal preset
    ## (title, subtitle, caption and legend clip or collide); the fit makes
    ## them fit. The full tier draws Prism too: at 8 pt, ggprism's
    ## legend of four classes (its own key sizes, at the right) is taller
    ## than the panel and reaches up beside the subtitle, whose box (not
    ## its text) it meets.
    styles <- c("bold", "modern", "journal")
    if (isFullTests() && requireNamespace("ggprism", quietly = TRUE)) {
        styles <- c(styles, "prism")
    }
    tallLegend <- c("metabolomics", "analchem", "bioinformatics")
    for (preset in journalPresets) {
        for (style in styles) {
            sp <- figureSpec(preset, style = style)
            p <- fitPlot(spec = sp)
            known <- if (style == "prism" && preset %in% tallLegend) {
                "overlap: guide-box-right and subtitle"
            } else {
                character()
            }
            expect_identical(
                figureMisfits(p, sp), known, label = paste(preset, style)
            )
        }
    }
    ## The words are the generated ones; only line breaks were added.
    p <- fitPlot(spec = "metabolomics")
    wide <- fitPlot()
    for (nm in c("title", "subtitle", "caption", "x", "y")) {
        expect_match(p$labels[[nm]], "\n", fixed = TRUE, label = nm)
        expect_identical(
            oneLine(p$labels[[nm]]), oneLine(wide$labels[[nm]]), label = nm
        )
    }
    ## What fits is left on one line.
    expect_no_match(wide$labels$title, "\n", fixed = TRUE)
    expect_no_match(wide$labels$x, "\n", fixed = TRUE)
})

test_that("Prism's titles and caption are wrapped to the room they have", {
    skipIfFastTests()
    ## ggprism draws the title, subtitle and caption on the panel
    ## (`plot.title.position = "panel"`): the title starts at the panel's
    ## left edge and the caption ends at its right edge, before the legend.
    ## Wrapped as if they spanned the figure, the caption would run off the
    ## left edge. Prism's look is kept: they stay on the panel.
    skip_if_not_installed("ggprism")
    sp <- figureSpec("nature", style = "prism")
    p <- fitPlot(spec = sp)
    expect_identical(figureMisfits(p, sp), character())
    thm <- ggplot2::theme_get() + p$theme
    expect_identical(thm$plot.title.position, "panel")
    expect_identical(thm$plot.caption.position, "panel")
    ## Known answer: inside 200 pt, a panel from 40 to 150 pt. On the
    ## panel, text justified left has 200 - 40 = 160 pt, justified right
    ## 150 pt, centered on 95 pt 2 x 95 = 190 pt; on the plot it has all
    ## 200 pt.
    lay <- list(inner = 200, inset = 0, panelLeft = 40, panelRight = 150)
    room <- MastroLab:::.titleRoom
    expect_equal(room(lay, "panel", 0), 160)
    expect_equal(room(lay, "panel", 1), 150)
    expect_equal(room(lay, "panel", 0.5), 190)
    expect_equal(room(lay, "plot", 1), 200)
})

test_that("a legend is laid out in the rows its width needs", {
    skipIfFastTests()
    ## Five entries: one row at 150 mm, more at 84 mm, where one row is
    ## wider than the figure; fill and shape stay one legend, its title
    ## above the keys.
    wide <- fitPlot(5L)
    expect_identical(legendRows(wide, "fill"), 1L)
    small <- fitPlot(5L, spec = "metabolomics")
    expect_gt(legendRows(small, "fill"), 1L)
    expect_identical(legendRows(small, "shape"), legendRows(small, "fill"))
    expect_identical(small$theme$legend.title.position, "top")
    expect_identical(figureMisfits(small, "metabolomics"), character())
    ## More entries, more rows; fifteen still fit 150 mm.
    many <- fitPlot(15L)
    expect_gt(legendRows(many, "fill"), 1L)
    cutOff <- grep("^cut", figureMisfits(many, figureSpec()), value = TRUE)
    expect_identical(cutOff, character())
    ## Beside the panel the keys stay one column; `legend = "none"` and a
    ## color bar are left alone.
    expect_null(legendRows(fitPlot(legend = "right"), "fill"))
    expect_null(legendRows(fitPlot(legend = "none"), "fill"))
})

test_that("a square panel's titles start where the plot starts", {
    ## A fixed panel shape leaves width unused and ggplot2 centers the
    ## plot, titles included: the title of a square plot has less room
    ## than the figure is wide, and must not be cut at the right edge.
    sp <- figureSpec("nature")
    square <- fitPlot(spec = sp, defaults = list(aspect = 1))
    expect_identical(figureMisfits(square, sp), character())
    ## Known answer: a panel area of 150 x 60 pt inside 200 pt. Square, it
    ## is 60 pt wide and the plot moves in by (150 - 60) / 2 = 45 pt; at
    ## 0.2 it keeps its width and is 150 x 0.2 = 30 pt tall.
    one <- list(nCol = 1L, nRow = 1L)
    shape <- function(aspect) {
        MastroLab:::.shapedLayout(
            ggplot2::theme(aspect.ratio = aspect), one, 200, 150, 60
        )
    }
    expect_identical(
        shape(1), list(inner = 200, width = 60, height = 60, inset = 45)
    )
    expect_identical(
        shape(0.2), list(inner = 200, width = 150, height = 30, inset = 0)
    )
    ## Two columns of facets share the width: each 75 pt wide, 60 tall.
    two <- MastroLab:::.shapedLayout(
        ggplot2::theme(aspect.ratio = 1), list(nCol = 2L, nRow = 1L),
        200, 150, 60
    )
    expect_equal(two$inset, 15)
    ## A free panel uses all of it.
    expect_identical(
        MastroLab:::.shapedLayout(ggplot2::theme(), one, 200, 150, 60)$inset, 0
    )
})

test_that("fitting a plot neither warns nor moves the random numbers", {
    ## The fit builds the plot once; what the build says belongs to the
    ## drawing, and a jittered layer must not advance the caller's stream.
    fo <- miniOptions()
    df <- data.frame(x = c(1, 2, NA), y = c(1, 2, 3))
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        ggplot2::geom_jitter()
    withr::local_seed(11)
    before <- .Random.seed
    expect_no_warning(out <- MastroLab:::.finishFigure(p, fo, "model"))
    expect_identical(.Random.seed, before)
    expect_s3_class(out, "ggplot")
    ## A plot that cannot be built is returned as it is.
    broken <- ggplot2::ggplot(df, ggplot2::aes(.data$nope, .data$y)) +
        ggplot2::geom_point()
    expect_s3_class(MastroLab:::.fitFigure(broken, figureSpec()), "ggplot")
})

test_that("saveFigure() fits the text again for the size it saves at", {
    skipIfFastTests()
    ## Drawn for 150 mm, the title fits on one line; saved at 84 mm, the saved
    ## plot is wrapped for 84 mm from the generated text, and its legend takes
    ## more rows.
    p <- fitPlot(5L)
    sp <- figureSpec("metabolomics")
    saved <- MastroLab:::.saveReadyPlot(p, sp)$plot
    expect_identical(figureMisfits(saved, sp), character())
    expect_identical(MastroLab:::.lineCount(p$labels$title), 1L)
    expect_gt(MastroLab:::.lineCount(saved$labels$title), 1L)
    expect_identical(oneLine(saved$labels$subtitle), oneLine(p$labels$subtitle))
    expect_gt(legendRows(saved, "fill"), legendRows(p, "fill"))
    ## The same lines as the plot drawn at 84 mm in the first place.
    direct <- fitPlot(5L, spec = sp)
    expect_identical(saved$labels$subtitle, direct$labels$subtitle)
    expect_identical(saved$labels$y, direct$labels$y)
    ## And back: a plot drawn for 84 mm and saved at 150 mm is unwrapped.
    back <- MastroLab:::.saveReadyPlot(direct, figureSpec())$plot
    expect_identical(back$labels$title, p$labels$title)
    ## A label the user changed afterwards is the one that is wrapped.
    own <- p + ggplot2::labs(subtitle = "My own subtitle")
    expect_identical(
        MastroLab:::.saveReadyPlot(own, sp)$plot$labels$subtitle,
        "My own subtitle"
    )
    ## The caller's plot is not changed, and `applyTheme = FALSE` draws it
    ## as it is.
    expect_identical(p$labels$subtitle, fitPlot(5L)$labels$subtitle)
    asIs <- MastroLab:::.saveReadyPlot(p, sp, applyTheme = FALSE)$plot
    expect_identical(asIs$labels$subtitle, p$labels$subtitle)
})

test_that("a patchwork's titles and collected legend fit the figure", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    sp <- figureSpec("metabolomics")
    fo <- miniOptions(spec = sp)
    df <- data.frame(
        x = 1:6, y = 6:1, g = sprintf("A class with a long name %d", 1:6)
    )
    panel <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        MastroLab:::.geomPoints(fo, ggplot2::aes(fill = .data$g)) +
        ggplot2::labs(y = "A y axis title longer than half the figure is tall")
    pw <- patchwork::wrap_plots(panel, panel, ncol = 1L, guides = "collect") +
        patchwork::plot_annotation(
            title = paste(
                "The figure's own title, which is longer than a single",
                "column is wide"
            )
        )
    out <- MastroLab:::.finishFigure(pw, fo, "model")
    expect_match(out$patches$annotation$title, "\n", fixed = TRUE)
    expect_gt(legendRows(out$patches$plots[[1L]], "fill"), 1L)
    cutOff <- grep("^cut", figureMisfits(out, sp), value = TRUE)
    ## On cairo_pdf() (matching saveFigure()), the collected legend's taller
    ## glyphs extend 0.34 mm past the bottom of this 84 x 60.5 mm page.
    expectedCut <- if (checkUsesCairo()) "cut: guide-box" else character()
    expect_identical(cutOff, expectedCut)
    ## Fitted again for a wider figure, the title is back on one line.
    wide <- MastroLab:::.fitFigure(out, figureSpec())
    expect_no_match(wide$patches$annotation$title, "\n", fixed = TRUE)
})

test_that("crowded tick labels of a discrete x axis are turned", {
    skipIfFastTests()
    ## Six names of 20 characters on the x axis: at 84 mm each has about
    ## 30 pt for 75 pt of text, so upright labels would run into each other.
    sp <- figureSpec("metabolomics")
    bars <- function(fo, angle = NULL, name = "A long group name %02d") {
        df <- data.frame(x = sprintf(name, 1:6), y = c(3, 1, 4, 1, 5, 9))
        p <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
            ggplot2::geom_col() +
            ggplot2::theme(axis.text.x = ggplot2::element_text(angle = angle))
        MastroLab:::.finishFigure(p, fo, "model")
    }
    angleOf <- function(p) {
        ggplot2::calc_element(
            "axis.text.x", ggplot2::theme_get() + p$theme
        )$angle
    }
    small <- bars(miniOptions(spec = sp))
    ## Turned by 45 degrees these labels (75 pt, 53 pt to the left of
    ## their tick) would leave the figure on the left: they are upright.
    expect_equal(angleOf(small), 90)
    expect_identical(figureMisfits(small, sp), character())
    ## Shorter names at 150 mm (69 pt of text for 63 pt each) have the
    ## room to their left: 45 degrees.
    mid <- bars(miniOptions(), name = "Group name 00%02d")
    expect_equal(angleOf(mid), 45)
    expect_identical(figureMisfits(mid, figureSpec()), character())
    ## A figure wide enough keeps them upright; saved wide, the turned
    ## labels are upright again; saved small, they are turned.
    wide <- bars(miniOptions(spec = figureSpec(width = 300)))
    expect_equal(angleOf(wide), 0)
    wideSpec <- figureSpec(width = 300)
    expect_equal(
        angleOf(MastroLab:::.saveReadyPlot(small, wideSpec)$plot), 0
    )
    expect_equal(angleOf(MastroLab:::.saveReadyPlot(wide, sp)$plot), 90)
    ## An angle the plot chose itself is kept at every size.
    own <- bars(miniOptions(spec = figureSpec(width = 300)), angle = 30)
    expect_equal(angleOf(own), 30)
    expect_equal(angleOf(MastroLab:::.saveReadyPlot(own, sp)$plot), 30)
    ## So is an angle the user gave with `+` after the fit turned the
    ## names, saved at the same size or a wider one.
    mine <- small + ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 30, hjust = 1)
    )
    expect_equal(angleOf(MastroLab:::.saveReadyPlot(mine, sp)$plot), 30)
    expect_equal(
        angleOf(MastroLab:::.saveReadyPlot(mine, wideSpec)$plot), 30
    )
    ## A continuous axis is left alone.
    expect_equal(angleOf(fitPlot(spec = sp)), 0)
})

test_that("the misfit measure sees turned tick labels run into each other", {
    ## Three labels 1 inch apart, turned by 90 degrees as the fit turns
    ## them: across the axis each takes the height of its text, about
    ## 0.36 in for one line of 36 pt (fits) and 0.36 + 2 x 1.2 x 0.5 =
    ## 1.8 in for three lines (runs into its neighbors).
    grDevices::pdf(NULL, width = 4, height = 3)
    withr::defer(grDevices::dev.off())
    crowded <- function(labels, at, angle, size, hjust = 1, vjust = 0.5) {
        tg <- grid::textGrob(
            labels, x = grid::unit(at, "in"), y = grid::unit(2, "in"),
            rot = angle, hjust = hjust, vjust = vjust,
            gp = grid::gpar(fontsize = size)
        )
        xy <- grid::grobCoords(tg, closed = TRUE)[[1L]]
        box <- data.frame(
            cell = "axis-b", x0 = min(xy$x), x1 = max(xy$x),
            y0 = min(xy$y), y1 = max(xy$y)
        )
        crowdedLabels(tg, box)
    }
    expect_false(crowded(c("a", "b", "c"), 1:3, 90, 36))
    expect_true(crowded(rep("a\nb\nc", 3L), 1:3, 90, 36))
    ## Turned by 45 degrees, long labels 1 in apart are 0.71 in apart
    ## across the text, which is 0.1 in tall at 10 pt; 0.1 in apart they
    ## are 0.07 in apart and overlap.
    long <- rep("A long tick label", 3L)
    expect_false(crowded(long, 1 + 0:2, 45, 10, vjust = 1))
    expect_true(crowded(long, 1 + 0:2 / 10, 45, 10, vjust = 1))
    ## Upright labels are measured directly against available width.
    expect_false(crowded(c("a", "b", "c"), 1:3, 0, 36, hjust = 0.5))
    expect_true(crowded(long, 1:3, 0, 36, hjust = 0.5))
})

## The example data with four groups of study samples (`dose`).
fourGroups <- function() {
    ex <- exampleData()
    study <- which(ex$sampleType == "study")
    ex$dose <- NA_character_
    ex$dose[study] <- rep(
        c("control", "lowDose", "midDose", "highDose"),
        length.out = length(study)
    )
    ex
}

test_that("the names of four groups turned by 90 degrees are seen to collide", {
    skipIfFastTests()
    ## Crowded facet labels: four groups with their counts, in each of four
    ## facets, at a Nature single column. Turned by 90 degrees the names
    ## (two lines each) are wider across the axis than their step.
    p <- suppressWarnings(plotFeature(
        fourGroups(), features = rownames(exampleData())[1:4],
        group = "dose", spec = "nature"
    ))
    expect_identical(
        figureMisfits(p, figureSpec("nature", height = 64)), "ticks: axis-b"
    )
    expect_identical(figureMisfits(p, "nature"), character())
})

test_that("names that do not fit even turned by 90 degrees are reported", {
    skipIfFastTests()
    ## The fit turns crowded names and never drops or shortens them. When
    ## turned by 90 degrees they still run into each other, it says so,
    ## once for the figure, and says what would make them fit.
    ex <- fourGroups()
    ids <- rownames(ex)[1:4]
    raised <- list()
    p <- withCallingHandlers(
        plotFeature(ex, features = ids, group = "dose", spec = "nature"),
        mastro_warning_input = function(w) {
            raised[[length(raised) + 1L]] <<- w
            invokeRestart("muffleWarning")
        }
    )
    expect_length(raised, 1L)
    expect_match(
        conditionMessage(raised[[1L]]),
        "names on the x axis do not fit.*wider or taller.*shorter names"
    )
    thm <- ggplot2::theme_get() + p$theme
    expect_equal(ggplot2::calc_element("axis.text.x", thm)$angle, 90)
    ## Saved large enough, they fit; saved at Nature again, they do not.
    big <- figureSpec(width = 250, height = 250)
    expect_no_warning(MastroLab:::.saveReadyPlot(p, big))
    expect_warning(
        MastroLab:::.saveReadyPlot(p, figureSpec("nature")),
        "do not fit", class = "mastro_warning_input"
    )
    ## Two groups in six facets in Bold (no house-style header above the
    ## title): turned, the names fit, and nothing is said.
    boldNat <- figureSpec("nature", style = "bold")
    expect_no_warning(two <- plotFeature(
        ex, features = rownames(ex)[1:6], group = "group", spec = boldNat
    ))
    expect_identical(figureMisfits(two, boldNat), character())
})

test_that("facet titles are wrapped to the width of their panel", {
    skipIfFastTests()
    ## Four facets in a row at 84 mm: an unwrapped title of five words
    ## would run over its neighbors' titles.
    sp <- figureSpec("metabolomics")
    fo <- miniOptions(spec = sp)
    df <- data.frame(
        x = rep(1:2, 4L), y = rep(2:1, 4L),
        f = rep(sprintf("A facet title of five words %d", 1:4), each = 2L)
    )
    faceted <- function(...) {
        ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
            MastroLab:::.geomPoints(fo) +
            ggplot2::scale_x_continuous(breaks = 1:2) +
            ggplot2::facet_wrap(~f, nrow = 1L, ...)
    }
    p <- MastroLab:::.finishFigure(faceted(), fo, "model")
    expect_identical(figureMisfits(p, sp), character())
    strip <- p$facet$params$labeller(data.frame(f = df$f[1L]))[[1L]]
    expect_match(strip, "\n", fixed = TRUE)
    expect_identical(oneLine(strip), df$f[1L])
    ## The plot's own labeller is applied first, and found again when the
    ## figure is fitted for another size.
    shout <- function(labels) lapply(labels, toupper)
    own <- MastroLab:::.finishFigure(
        faceted(labeller = shout), fo, "model"
    )
    strip <- own$facet$params$labeller(data.frame(f = df$f[1L]))[[1L]]
    expect_identical(oneLine(strip), toupper(df$f[1L]))
    wide <- MastroLab:::.fitFigure(own, figureSpec(width = 400))
    expect_identical(
        wide$facet$params$labeller(data.frame(f = df$f[1L]))[[1L]],
        toupper(df$f[1L])
    )
})

test_that("text at the top of a panel gets the room its height needs", {
    skipIfFastTests()
    ## Two lines of 10 pt text need 10 x (1.2 x 2 + 0.6) = 30 pt: a tenth
    ## of a panel 300 pt tall, so the axis runs 1.03 x 0.1 / 0.9 = 0.1144
    ## of the data range past the data; a third of a panel 90 pt tall
    ## (0.515); never more than 0.6 of the panel (1.545).
    room <- MastroLab:::.headroomExpansion
    expect_equal(room(2, 10, 300), 1.03 * 0.1 / 0.9)
    expect_equal(room(2, 10, 90), 1.03 / 2)
    expect_equal(room(2, 10, 30), 1.03 * 0.6 / 0.4)
    ## A plot that prints text there (`headroom`) gets more of it in a
    ## small figure than in a large one, without a replacement-scale message,
    ## keeps what its scale had below; other plots keep their scale.
    top <- function(p) p$scales$get_scales("y")$expand
    counted <- function(...) fitPlot(..., defaults = list(headroom = 2))
    ## (In the default style the y scale is there to cover the data of a
    ## floating axis; its expansion is ggplot2's.)
    expect_null(fitPlot(style = "bold")$scales$get_scales("y"))
    expect_s3_class(fitPlot()$scales$get_scales("y")$expand, "waiver")
    expect_no_message(big <- counted())
    small <- counted(spec = "nature")
    expect_gt(top(small)[3L], top(big)[3L])
    expect_equal(top(big)[c(1L, 2L, 4L)], c(0.03, 0, 0))
    ## Saved at another size, the room follows the file's size (the style
    ## is the plot's own, so it is the plot drawn at that size in Bold).
    saved <- MastroLab:::.saveReadyPlot(big, figureSpec("nature"))$plot
    expect_gt(top(saved)[3L], top(big)[3L])
    expect_equal(top(saved)[3L], top(small)[3L], tolerance = 0.05)
})

test_that("numbers on an axis are thinned, names never", {
    ## The tick labels of a continuous axis that would run into each other
    ## are drawn only where they fit; the names of a discrete axis are all
    ## drawn (turned when crowded, see above).
    sp <- figureSpec("metabolomics")
    fo <- miniOptions(spec = sp)
    df <- data.frame(x = c(1000000, 9000000), y = c("first", "second"))
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        MastroLab:::.geomPoints(fo) +
        ggplot2::scale_x_continuous(breaks = seq(1, 9, 0.5) * 1e6)
    out <- MastroLab:::.finishFigure(p, fo, "model")
    expect_true(out$guides$guides$x$params$check.overlap)
    ## The names' axis has the guide of the default style (floating axes),
    ## which never drops a name.
    expect_false(out$guides$guides$y$params$check.overlap)
    expect_identical(figureMisfits(out, sp), character())
    ## Without the fit the seventeen numbers run into each other.
    plain <- p + themeMastro(sp)
    expect_identical(figureMisfits(plain, sp), "ticks: axis-b")
})

test_that("saving keeps what the user changed after the plot was made", {
    skipIfFastTests()
    ## The fit and the save spec set margins, legend keys, legend rows,
    ## axis guides and the room at the top of the panel; whatever the user
    ## set with `+` afterwards is theirs and stays (saveFigure()'s help:
    ## "whatever was added with `+` stay").
    sp <- figureSpec("metabolomics")
    p <- fitPlot(5L, defaults = list(headroom = 2))
    own <- p +
        ggplot2::theme(
            plot.margin = ggplot2::margin(20, 20, 20, 20),
            legend.key.size = ggplot2::unit(30, "pt"),
            axis.ticks.length = ggplot2::unit(1, "mm")
        ) +
        ggplot2::guides(
            x = ggplot2::guide_axis(angle = 90),
            fill = ggplot2::guide_legend(ncol = 1L),
            shape = ggplot2::guide_legend(ncol = 1L)
        ) +
        ggplot2::scale_y_continuous(expand = c(0, 0))
    saved <- MastroLab:::.saveReadyPlot(own, sp)$plot
    thm <- ggplot2::theme_get() + saved$theme
    expect_equal(
        as.numeric(ggplot2::calc_element("plot.margin", thm)), rep(20, 4L)
    )
    expect_equal(
        as.numeric(ggplot2::calc_element("legend.key.size", thm)), 30
    )
    expect_equal(saved$guides$guides$x$params$angle, 90)
    expect_identical(saved$guides$guides$fill$params$ncol, 1L)
    expect_null(saved$guides$guides$fill$params$nrow)
    expect_identical(saved$scales$get_scales("y")$expand, c(0, 0))
    ## The user's tick length on a Bold plot stays, saved at another spec
    ## or at the one it was drawn with (not overwritten with 0.35 base
    ## sizes).
    tickPt <- function(out) {
        MastroLab:::.unitPt(ggplot2::calc_element(
            "axis.ticks.length", ggplot2::theme_get() + out$theme
        ))
    }
    mm <- 72.27 / 25.4
    expect_equal(tickPt(saved), mm)
    same <- MastroLab:::.saveReadyPlot(own, figureSpec())$plot
    expect_equal(tickPt(same), mm)
    ## Without such changes the same plot takes the save spec's spacing,
    ## rows and room: margins of half and one base size (8 pt), keys of
    ## 1.4 base sizes, Bold's ticks of 0.35 base sizes.
    plain <- MastroLab:::.saveReadyPlot(p, sp)$plot
    expect_equal(tickPt(plain), 0.35 * 8)
    thm <- ggplot2::theme_get() + plain$theme
    expect_equal(
        as.numeric(ggplot2::calc_element("plot.margin", thm)), c(4, 8, 4, 4)
    )
    expect_equal(
        as.numeric(ggplot2::calc_element("legend.key.size", thm)), 11.2
    )
    expect_gt(legendRows(plain, "fill"), 1L)
    expect_true(plain$guides$guides$x$params$check.overlap)
    expect_gt(plain$scales$get_scales("y")$expand[3L], 0)
    ## The legend the user moved to the whole plot stays there.
    moved <- fitPlot() + ggplot2::theme(legend.location = "plot")
    kept <- MastroLab:::.saveReadyPlot(moved, figureSpec())$plot
    expect_identical(kept$theme$legend.location, "plot")
})

test_that(".replaceScale takes the place of the scale of the same axis", {
    p <- ggplot2::ggplot(
        data.frame(x = 1:3, y = 1:3), ggplot2::aes(x = x, y = y)
    ) +
        ggplot2::scale_y_continuous(name = "before") +
        ggplot2::scale_x_continuous(name = "kept")
    after <- ggplot2::scale_y_continuous(name = "after")
    scales <- p$scales$clone()
    expect_silent(MastroLab:::.replaceScale(scales, after))
    ## ggplot2 leaves the same scales, but announces the replacement.
    byAdd <- p$scales$clone()
    suppressMessages(byAdd$add(after))
    titles <- function(s) vapply(s$scales, function(sc) sc$name, "")
    expect_identical(titles(scales), c("kept", "after"))
    expect_identical(titles(scales), titles(byAdd))
    ## The plot itself keeps its own scale.
    expect_identical(titles(p$scales), c("before", "kept"))
})
