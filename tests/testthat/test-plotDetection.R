## plotDetection(): stored detection results as a grid of counts.
## Fixtures: helper-detection.R. The figure is tested through its
## data (plotData()) and its layers, as the package's other plots are; no
## picture is stored.

## The example table tested at alpha = 0.10, and its figure, made once.
## At 0.10 eight features are called, on four squares, and two more count
## in the adjustment without being called, on two other squares; at 0.05
## only six are called, on three squares.
example10 <- function() {
    cached("example10", testDetection(
        detectionExample(), contrast = c("treated", "control"),
        alpha = 0.10, verbose = FALSE
    ))
}
drawn <- function() {
    cached("drawn10", plotDetection(example10()))
}

## The grid data of a drawn figure.
gridOf <- function(p) {
    d <- plotData(p)
    if (is.data.frame(d)) d else d[[1L]]
}

## The squares of a grid as "across up" (control, then treated).
squares <- function(g) paste(g$detectedDenominator, g$detectedNumerator)

## The layers of the frame (tiles without a fill) and the squares each
## draws on.
frameLayers <- function(panel) {
    Filter(function(l) identical(l$aes_params$fill, NA), panel$layers)
}

## Figure options of a style, resolved as a plot function resolves them.
styleOptions <- function(style) {
    env <- list2env(stats::setNames(
        rep(list(NULL), length(MastroLab:::.figureOptionNames)),
        MastroLab:::.figureOptionNames
    ))
    env$style <- style
    MastroLab:::.figureOptions(env)
}

test_that("the frames are drawn on the squares of the called features", {
    skipIfFastTests()
    p <- drawn()
    g <- gridOf(p)
    ## Control across, treated up. Called at 0.10: (0, 6), (1, 6), (2, 6)
    ## and (6, 0), holding 3, 2, 2 and 1 features. Counted but not called:
    ## (3, 5) and (4, 3), one feature each, not framed.
    called <- c("0 6", "1 6", "2 6", "6 0")
    expect_identical(g$nFeatures[match(called, squares(g))], c(3L, 2L, 2L, 1L))
    expect_identical(g$nCalled[match(called, squares(g))], c(3L, 2L, 2L, 1L))
    expect_identical(g$called[match(c("3 5", "4 3"), squares(g))],
                     c(FALSE, FALSE))
    expect_identical(squares(g)[g$called], called)
    ## The frame (a line in the ink around the cards of the default style)
    ## is drawn on those four squares only.
    frames <- frameLayers(figurePanels(p)[[1L]])
    expect_length(frames, 1L)
    for (f in frames) {
        expect_identical(squares(f$data(g)), called)
    }
    ## The level is the one stored with the result.
    sub <- oneLine(p$labels$subtitle)
    expect_match(sub, paste(
        "40 tested features, 10 counted, 8 called at BH-adjusted p <= 0.1",
        "(framed)"
    ), fixed = TRUE)
})

test_that("each square counts the features detected that often", {
    skipIfFastTests()
    p <- drawn()
    g <- gridOf(p)
    tbl <- as.data.frame(stored(example10()))
    tested <- tbl[tbl$tested, ]
    want <- table(paste(tested$detectedDenominator, tested$detectedNumerator))
    expect_identical(g$nFeatures, as.integer(want[squares(g)]))
    expect_identical(sum(g$nFeatures), 40L)
    expect_identical(g$nFeatures[squares(g) == "6 6"], 13L)
    ## Each square prints its count; a feature that did not count is in the
    ## grid like any other (detected in every sample: 6 of 6 and 6 of 6).
    expect_identical(g$label, as.character(g$nFeatures))
    expect_false(any(tested$counted[tested$detectedDenominator == 6L &
                                        tested$detectedNumerator == 6L]))
    ## The cells are those squares, in plotData()'s order.
    cells <- ggplot2::layer_data(figurePanels(p)[[1L]], 1L)
    expect_identical(paste(cells$x, cells$y), squares(g))
})

test_that("framed cells carry numbered badges keyed in the caption", {
    p <- drawn()
    expect_false(inherits(p, "patchwork"))
    cap <- oneLine(p$labels$caption)
    expect_match(cap, "Framed cells: \\[1\\] M01, M02, M03")
    expect_match(cap, "\\[2\\] M05, M07")
    expect_match(cap, "\\[3\\] M06, M27")
    expect_match(cap, "\\[4\\] M04")
    ## Helper .detectionListData() orders called features by adjusted p-value
    ## and formats per-feature summary lines.
    tbl <- stored(example10())
    meta <- S4Vectors::metadata(tbl)
    listData <- function(labels) {
        MastroLab:::.detectionListData(tbl, meta, labels)
    }
    lst <- listData(10L)
    expect_identical(rev(levels(lst$feature)), c(
        "M01", "M02", "M03", "M04", "M05", "M07", "M06", "M27"
    ))
    expect_identical(lst$line[c(1L, 5L, 8L)], c(
        "M01: treated 6 of 6, control 0 of 6; adjusted p 0.0054",
        "M05: treated 6 of 6, control 1 of 6; adjusted p 0.025",
        "M27: treated 6 of 6, control 2 of 6; adjusted p 0.076"
    ))
    expect_identical(nrow(listData(2L)), 2L)
    expect_identical(nrow(listData(0L)), 0L)
    notCounted <- rownames(tbl)[tbl$tested & !tbl$counted][1L]
    named <- listData(c(notCounted, "M16"))
    expect_identical(sort(as.character(named$feature)),
                     sort(c(notCounted, "M16")))
    expect_match(named$line[named$feature == notCounted], "not counted",
                 fixed = TRUE)
    expect_match(named$line[named$feature == "M16"], "adjusted p 1",
                 fixed = TRUE)
    expect_error(plotDetection(example10(), labels = "F99"), "labels",
                 class = "mastro_error_input")
    ## Fewer listed than called: the heading says which.
    heading <- function(labels) {
        MastroLab:::.detectionListHeading(meta, nrow(listData(labels)),
                                          sum(tbl$called), labels)
    }
    expect_identical(heading(10L), "Called at BH-adjusted p <= 0.1")
    expect_identical(heading(3L),
                     "The first 3 of 8 called at BH-adjusted p <= 0.1")
    expect_identical(heading(c("M16", "M01")), "Features named")
})

test_that("the color bar of counts has whole numbers that match them", {
    ## Limits come back from the square-root scale with rounding errors
    ## (8.0000000000000018 for 8): small maxima show every count.
    wholeBreaks <- MastroLab:::.wholeBreaks
    expect_identical(wholeBreaks(c(1, sqrt(8)^2)), c(2, 4, 6, 8))
    expect_identical(wholeBreaks(c(1, sqrt(5)^2)), c(1, 2, 3, 4, 5))
    expect_identical(wholeBreaks(c(1, sqrt(2)^2)), c(1, 2))
    ## (2.9999999999999996 and 5.9999999999999991 for 3 and 6.)
    expect_identical(wholeBreaks(c(1, sqrt(3)^2)), c(1, 2, 3))
    expect_identical(wholeBreaks(c(1, sqrt(6)^2)), c(1, 2, 3, 4, 5, 6))
    expect_identical(wholeBreaks(c(1, 1)), 1)
    expect_identical(wholeBreaks(c(1, 13)), c(5, 10))
    expect_identical(wholeBreaks(c(1, 50)), c(20, 40))
    built <- ggplot2::ggplot_build(figurePanels(drawn())[[1L]])
    fill <- built$plot$scales$get_scales("fill")
    expect_identical(fill$get_labels(), c("5", "10"))
})

test_that("the numbers of a color bar of large counts keep their distance", {
    ## The square-root scale moves large counts together: 1000 and 1500 ran
    ## into each other below the bar.
    wholeBreaks <- MastroLab:::.wholeBreaks
    expect_identical(wholeBreaks(c(1, 1584)), c(10, 200, 1000))
    expect_identical(wholeBreaks(c(1, 836)), c(50, 200, 500))
    for (top in c(101, 250, 999, 1000, 4321, 98765)) {
        b <- wholeBreaks(c(1, top))
        expect_true(length(b) >= 2L && length(b) <= 4L)
        expect_true(all(b >= 1 & b <= top & b == round(b)))
        expect_true(all(diff(sqrt(b)) >= (sqrt(top) - 1) / 4))
    }
    ## Counts that start high, no round number on the bar, and one count.
    expect_identical(wholeBreaks(c(900, 1100)), 1000)
    expect_identical(wholeBreaks(c(150, 160)), 160)
    expect_identical(wholeBreaks(c(500, 500)), 500)
})

## A result whose occupied squares are not adjacent: three features on/off
## (6 of 6 against 0 of 6) and two off/on, so only (0, 6) and (6, 0) hold
## features.
onOffOnly <- function() {
    cached("onOffOnly", {
        g <- rep(c(TRUE, FALSE), each = 6L)
        det <- rbind(matrix(rep(g, 3L), 3L, byrow = TRUE),
                     matrix(rep(!g, 2L), 2L, byrow = TRUE))
        vals <- ifelse(det, 1000, NA_real_)
        dimnames(vals) <- list(sprintf("F%d", 1:5), sprintf("S%02d", 1:12))
        x <- MastroExperiment(vals, colData = data.frame(
            group = rep(c("treated", "control"), each = 6L),
            row.names = colnames(vals)
        ), verbose = FALSE)
        testDetection(x, contrast = c("treated", "control"), verbose = FALSE)
    })
}

test_that("in every style: cells of one unit, and a frame that shows", {
    skipIfFastTests()
    ## Without a size, tiles take theirs from the spacing of the data: 6
    ## units here, and no cell is drawn past the axes.
    tbl <- stored(onOffOnly())
    meta <- S4Vectors::metadata(tbl)
    g <- MastroLab:::.detectionGridData(tbl, meta)
    expect_identical(squares(g), c("0 6", "6 0"))
    ## The size and the frame follow the form of the cells (cards, discs,
    ## tiles): one style of each form in the fast tier, every style in the
    ## full tier.
    styles <- names(MastroLab:::.styleTable())
    forms <- vapply(styles, function(st) {
        MastroLab:::.cellForm(styleOptions(st), TRUE)
    }, "")
    expect_setequal(forms, c("card", "disc", "tile"))
    if (!isFullTests()) {
        styles <- styles[!duplicated(forms)]
    }
    for (st in styles) {
        fo <- styleOptions(st)
        panel <- MastroLab:::.detectionGridPanel(g, meta, fo)
        ## The frame: separate cards and discs stand on the paper, a line
        ## in the ink around them; tiles touch, so the frame lies on the
        ## cells, a white line under the ink (visible on light and dark).
        frames <- frameLayers(panel)
        colors <- unname(vapply(frames, function(l) l$aes_params$colour, ""))
        onCells <- identical(MastroLab:::.cellForm(fo, TRUE), "tile")
        want <- if (onCells) c("white", "#1a1a1a") else "#1a1a1a"
        expect_identical(colors, want, label = st)
        if (onCells) {
            widths <- unname(vapply(frames, function(l) {
                l$aes_params$linewidth
            }, 1))
            expect_gt(widths[1L], widths[2L])
        }
        built <- expect_no_warning(ggplot2::ggplot_build(panel))
        for (d in built$data) {
            if (!all(c("xmin", "xmax", "ymin", "ymax") %in% names(d))) next
            ## Cells (tiles, the cells behind discs, discs) are one unit;
            ## cards and frames are a share of it.
            expect_identical(nrow(d), 2L, label = st)
            expect_true(all(d$xmax - d$xmin <= 1 + 1e-9), label = st)
            expect_true(all(d$ymax - d$ymin <= 1 + 1e-9), label = st)
            expect_equal((d$xmin + d$xmax) / 2, g$detectedDenominator)
        }
        cell <- built$data[[1L]]
        unit <- if (identical(MastroLab:::.cellForm(fo, TRUE), "card")) {
            0.86
        } else {
            1
        }
        expect_equal(cell$xmax - cell$xmin, rep(unit, 2L), label = st)
        expect_equal(cell$ymax - cell$ymin, rep(unit, 2L), label = st)
    }
})

test_that("the level is the stored alpha: plotDetection() has no alpha", {
    expect_false("alpha" %in% names(formals(plotDetection)))
    ## The figure at 0.10 frames four squares; the same table tested at
    ## 0.05 calls features on three of them only.
    tbl <- stored(example05())
    g <- MastroLab:::.detectionGridData(tbl, S4Vectors::metadata(tbl))
    expect_identical(squares(g)[g$called], c("0 6", "1 6", "6 0"))
    expect_identical(sum(gridOf(drawn())$called), 4L)
})

test_that("every label of the figure comes from the stored result", {
    p <- drawn()
    grid <- figurePanels(p)[[1L]]
    ## (Text is wrapped to fit the figure: read it on one line.)
    expect_identical(oneLine(grid$labels$x),
                     "Samples of control with a peak (of 6)")
    expect_identical(oneLine(grid$labels$y),
                     "Samples of treated with a peak (of 6)")
    ann <- lapply(p$labels[c("title", "subtitle")], oneLine)
    expect_match(ann$title, "treated vs control", fixed = TRUE)
    expect_match(ann$title, "Fisher's exact test", fixed = TRUE)
    expect_match(ann$subtitle, "smallest possible p 0.0022", fixed = TRUE)
    expect_identical(attr(p, "mastroFigure")$family, "contrast")
})

test_that("plotDetection() finds its result and refuses any other", {
    y <- example10()
    ## Without a name: the first stored detection result.
    two <- MastroLab:::.storeFeatureResult(
        y, "second", stored(y), S4Vectors::metadata(stored(y))
    )
    expect_identical(MastroLab:::.resolveStoredDetection(two, NULL)$name,
                     detectionName)
    expect_error(plotDetection(detectionExample()), "testDetection",
                 class = "mastro_error_input")
    expect_error(plotDetection(y, name = "nope"), "nope",
                 class = "mastro_error_input")
    skipIfFastTests()
    con <- suppressWarnings(testContrast(
        y, contrast = c("treated", "control"), method = "welch",
        verbose = FALSE
    ))
    err <- expect_error(plotDetection(con, name = "treated_vs_control"),
                        class = "mastro_error_input")
    expect_match(conditionMessage(err), "plotVolcano", fixed = TRUE)
})

test_that("narrow and single-column figures key features in the caption", {
    skipIfFastTests()
    ## 105 mm wide with labels = 3: first 3 of 8 called features in caption.
    sp <- figureSpec(width = 105, height = 90)
    p <- plotDetection(example10(), spec = sp, labels = 3L)
    expect_s3_class(plotData(p), "data.frame")
    expect_match(oneLine(p$labels$caption), paste(
        "The first 3 of 8 called at BH-adjusted p <= 0.1;",
        "framed cells: [1] M01, M02, M03."
    ), fixed = TRUE)
    expect_identical(gridOf(p), gridOf(drawn()))
    ## A journal's single column: numbered framed cells keyed in the caption.
    narrow <- plotDetection(example10(), spec = "nature")
    expect_match(oneLine(narrow$labels$caption), "Framed cells: \\[1\\]")
    expect_identical(gridOf(narrow), gridOf(p))
})

test_that("the plot's defaults: square cells, the color bar below", {
    p <- drawn()
    expect_identical(attr(p, "mastroFigure")$defaults$legend, "bottom")
    grid <- figurePanels(p)[[1L]]
    expect_identical(
        grid$scales$get_scales("fill")$get_transformation()$name, "sqrt"
    )
    ## With `labels = 0`, the figure is a single ggplot panel and `plotData()`
    ## returns a data.frame.
    tbl <- stored(example10())
    ld <- MastroLab:::.detectionListData(tbl, S4Vectors::metadata(tbl), 0L)
    alone <- MastroLab:::.detectionFigure(
        grid, ld, list(list = ""), styleOptions("mastro"), 0L
    )
    expect_false(inherits(alone, "patchwork"))
    skipIfFastTests()
    expect_s3_class(plotData(plotDetection(example10(), labels = 0L)),
                    "data.frame")
    expect_identical(grid$coordinates$ratio, 1)
    free <- figurePanels(plotDetection(example10(), aspect = FALSE))[[1L]]
    expect_null(free$coordinates$ratio)
    ## Mastro draws cards; Ring draws discs that repeat the count.
    expect_false("GeomDisc" %in% geomsOf(grid))
    ring <- figurePanels(plotDetection(example10(), style = "ring"))[[1L]]
    expect_true("GeomDisc" %in% geomsOf(ring))
})

test_that("plotDetection() draws the results testDetection() does not refuse", {
    skipIfFastTests()
    ## A complete table, a result with nothing called, a group of one: at
    ## the default size and in a journal's single column.
    full <- testDetection(detectionFixture()[sprintf("F%02d", 9:18), ],
                          contrast = c("treated", "control"),
                          verbose = FALSE)
    oneSample <- testDetection(
        filterSamples(detectionFixture(), exclude = sprintf("S%02d", 8:12),
                      verbose = FALSE),
        contrast = c("treated", "control"), verbose = FALSE
    )
    for (y in list(full, oneSample)) {
        for (sp in list(NULL, "nature")) {
            p <- plotDetection(y, spec = sp)
            g <- gridOf(p)
            expect_identical(sum(g$nFeatures), sum(stored(y)$tested))
            expect_false(any(g$called))
            expect_identical(figureMisfits(p, if (is.null(sp)) {
                figureSpec()
            } else {
                sp
            }), character())
        }
    }
    ## Nothing called: no framed-cell caption key is drawn.
    expect_null(plotDetection(full)$labels$caption)
})

## A stored result of two groups of `n` samples: ten features seen in every
## treated and in one control sample (called), and twenty seen in about two
## thirds of either group. `gap`: the last feature is unknown ("missing", no
## count) in every control sample.
detectionOfSize <- function(n, gap = FALSE) {
    cached(paste0("detectionOfSize", n, gap), {
        g <- rep(c("treated", "control"), each = n)
        withr::local_seed(4L)
        det <- rbind(
            matrix(g == "treated" | seq_len(2L * n) == 2L * n, 10L, 2L * n,
                   byrow = TRUE),
            matrix(stats::runif(40L * n) < 0.67, 20L)
        )
        vals <- ifelse(det, 1000, NA_real_)
        dimnames(vals) <- list(sprintf("F%02d", 1:30),
                               sprintf("S%03d", seq_len(2L * n)))
        status <- ifelse(det, "measured", "notDetected")
        dimnames(status) <- dimnames(vals)
        if (gap) {
            vals[30L, g == "control"] <- NA_real_
            status[30L, g == "control"] <- "missing"
        }
        x <- MastroExperiment(vals, colData = data.frame(
            group = g, row.names = colnames(vals)
        ), verbose = FALSE)
        SummarizedExperiment::assay(x, "valueStatus") <- status
        testDetection(x, contrast = c("treated", "control"),
                      excludeMissing = gap, verbose = FALSE)
    })
}

test_that("squares without room for text lose the number, then the count", {
    skipIfFastTests()
    room <- function(a, b) {
        MastroLab:::.detectionRoom(list(nDenominator = a, nNumerator = b))
    }
    expect_identical(room(12L, 6L), "key")
    expect_identical(room(6L, 13L), "count")
    expect_identical(room(24L, 24L), "count")
    expect_identical(room(25L, 6L), "point")
    texts <- function(p) {
        built <- ggplot2::ggplot_build(figurePanels(p)[[1L]])$data
        unlist(lapply(built, function(d) as.character(d$label)))
    }
    ## Up to 12 samples per group: counts and numbered frames.
    small <- plotDetection(detectionOfSize(12L))
    expect_true(all(c("10", "[1]") %in% texts(small)))
    expect_match(oneLine(small$labels$caption), "Framed cells: [1] F01",
                 fixed = TRUE)
    ## Up to 24: the counts alone; the caption names the features.
    middle <- plotDetection(detectionOfSize(20L))
    expect_identical(texts(middle), gridOf(middle)$label)
    expect_identical(oneLine(middle$labels$caption), paste0(
        "Called at BH-adjusted p <= 0.05, the smallest adjusted p first: ",
        paste(sprintf("F%02d", 1:10), collapse = ", "), "."
    ))
})

test_that("large groups are drawn as points, the called ones ringed", {
    skipIfFastTests()
    p <- plotDetection(detectionOfSize(40L))
    g <- gridOf(p)
    built <- ggplot2::ggplot_build(figurePanels(p)[[1L]])
    ## No text and no cells: one point per square, and a ring around the
    ## square of the ten called features.
    expect_null(unlist(lapply(built$data, function(d) d$label)))
    at <- lapply(built$data, function(d) paste(d$x, d$y))
    expect_setequal(c(at[[1L]], at[[3L]]), squares(g))
    expect_identical(at[[2L]], squares(g)[g$called])
    expect_identical(at[[2L]], "1 40")
    expect_identical(unique(built$data[[2L]]$colour), "#1a1a1a")
    expect_gt(built$data[[2L]]$size, built$data[[3L]]$size)
    expect_identical(g$nFeatures[g$called], 10L)
    expect_match(oneLine(p$labels$subtitle), "p <= 0.05 (ringed)",
                 fixed = TRUE)
    expect_match(oneLine(p$labels$caption), "first: F01, F02", fixed = TRUE)
    ## Round numbers on the axes, in a square panel that `aspect` frees.
    axis <- built$layout$panel_params[[1L]]$x$get_labels()
    expect_identical(axis, c("0", "10", "20", "30", "40"))
    expect_identical(p$theme$aspect.ratio, 1)
    expect_null(plotDetection(
        detectionOfSize(40L), aspect = FALSE
    )$theme$aspect.ratio)
    ## A feature without a known control sample stands on the margin.
    m <- plotDetection(detectionOfSize(40L, gap = TRUE))
    mb <- ggplot2::ggplot_build(figurePanels(m)[[1L]])
    expect_identical(mb$layout$panel_params[[1L]]$x$get_labels()[1L], "NA")
    out <- mb$data[[1L]]
    expect_identical(sum(out$x < 0), 1L)
    expect_identical(out$fill[out$x < 0],
                     MastroLab:::.reservedColors[["notSignificant"]])
})
