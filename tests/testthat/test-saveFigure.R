savedQCEnv <- new.env(parent = emptyenv())
savedQCFixture <- function() {
    if (is.null(savedQCEnv$ex)) {
        savedQCEnv$ex <- qcMetrics(exampleData(), verbose = FALSE)
    }
    savedQCEnv$ex
}

test_that("saveFigure exports vector and raster journal formats", {
    skipIfFastTests()
    ex <- savedQCFixture()
    p <- plotRSD(ex)
    sp <- figureSpec("metabolomics", columns = "single")
    tmpDir <- file.path(withr::local_tempdir(), "mastro_savefig_test")

    exts <- c("pdf", "eps", "png", "tiff", "tif")
    if (MastroLab:::.hasWorkingCairo()) {
        exts <- c("pdf", "svg", "eps", "png", "tiff", "tif")
    }
    for (ext in exts) {
        fPath <- file.path(tmpDir, paste0("fig_test.", ext))
        out <- saveFigure(p, fPath, spec = sp, verbose = FALSE)
        expect_true(file.exists(out))
        expect_gt(file.info(out)$size, 200)
    }

    fRaw <- file.path(tmpDir, "custom_no_theme.pdf")
    expect_message(
        saveFigure(
            p, fRaw, spec = "nature", format = "pdf",
            applyTheme = FALSE, verbose = TRUE
        ),
        "Saved PDF figure"
    )
    expect_true(file.exists(fRaw))

    expect_error(
        saveFigure(p, fRaw, overwrite = FALSE, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        saveFigure(p, file.path(tmpDir, "bad.bmp"), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        saveFigure(p, fRaw, format = "gif", verbose = FALSE),
        "must be one of"
    )
    expect_error(saveFigure("not_ggplot", fRaw), "ggplot")
    expect_error(saveFigure(p, ""), "non-empty file path")
})

test_that("saveFigure reports missing or unsupported extensions with format", {
    p <- ggplot2::ggplot()
    tmpDir <- withr::local_tempdir()

    errBmp <- expect_error(
        saveFigure(p, file.path(tmpDir, "bad.bmp"), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errBmp), "format")

    errNoExt <- expect_error(
        saveFigure(p, file.path(tmpDir, "volcano_noext"), verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_match(conditionMessage(errNoExt), "no file extension")
    expect_match(conditionMessage(errNoExt), "format")

    outPdf <- saveFigure(
        p, file.path(tmpDir, "volcano_noext"),
        format = "pdf", verbose = FALSE
    )
    expect_true(file.exists(outPdf))
    expect_gt(file.info(outPdf)$size, 0)
})

## Largest text size (pt) drawn by a plot: every theme text element that is
## not blank, and every text or label geom.
maxTextSizes <- function(p) {
    thm <- ggplot2::theme_get() + p$theme
    nms <- union(names(ggplot2::theme_grey()), names(thm))
    themeSizes <- unlist(lapply(nms, function(nm) {
        el <- tryCatch(
            ggplot2::calc_element(nm, thm), error = function(e) NULL
        )
        isText <- inherits(el, "element_text") &&
            !inherits(el, "element_blank")
        if (isText) el$size else NULL
    }))
    built <- ggplot2::ggplot_build(p)
    geomSizes <- unlist(lapply(seq_along(p$layers), function(i) {
        isText <- any(grepl("Text|Label", class(p$layers[[i]]$geom)))
        if (isText) built$data[[i]]$size * ggplot2::.pt else NULL
    }))
    list(theme = max(themeSizes), geom = max(c(geomSizes, 0)))
}

exportPanels <- function(p) {
    if (inherits(p, "patchwork")) {
        c(p$patches$plots, list(p))
    } else {
        list(p)
    }
}

robustnessPlotFixture <- function() {
    ex <- qcMetrics(exampleData(), verbose = FALSE)
    ex <- filterFeatures(ex, verbose = FALSE)
    suppressWarnings(assessRobustness(
        ex, group = "group", contrast = c("treated", "control"),
        normalization = c("pqn", "mdfc"), transformation = c("log", "glog"),
        verbose = FALSE
    ))
}

test_that("the figure spec drives every panel, text element and text geom", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    ex <- robustnessPlotFixture()
    sp <- figureSpec("nature")
    ## Plots drawn with the default spec, exported under the 7 pt spec.
    pw <- plotSpecCurve(ex)
    hm <- plotRobustnessHeatmap(ex)
    expect_s3_class(pw, "patchwork")

    outPw <- MastroLab:::.applySpecToPlot(pw, sp)
    panels <- exportPanels(outPw)
    expect_length(panels, 2L)
    for (pn in panels) {
        mx <- maxTextSizes(pn)
        expect_lte(mx$theme, 7)
        expect_lte(mx$geom, 7)
    }
    ## Before the spec is applied the first panel is not at 7 pt: adding a
    ## theme with `+` would have left it so.
    expect_gt(maxTextSizes(exportPanels(pw)[[1L]])$theme, 7)

    outHm <- MastroLab:::.applySpecToPlot(hm, sp)
    mxHm <- maxTextSizes(outHm)
    expect_lte(mxHm$theme, 7)
    expect_lte(mxHm$geom, 7)
    ## The plot's own non-size settings survive: rotated axis labels.
    thm <- ggplot2::theme_get() + outHm$theme
    expect_equal(ggplot2::calc_element("axis.text.x.bottom", thm)$angle, 30)
    expect_equal(ggplot2::calc_element("axis.text.x.bottom", thm)$size, 6.3)
    expect_equal(ggplot2::calc_element("plot.title", thm)$size, 7)
    ## Line weight: 0.5 pt in ggplot2's mm.
    expect_equal(
        ggplot2::calc_element("line", thm)$linewidth, 0.5 / ggplot2::.pt
    )

    ## A hard-coded text geom (5 mm = 14.2 pt) is brought to the axis text
    ## size (6.3 pt); the caller's plot is not changed; hidden text stays
    ## hidden.
    df <- data.frame(a = 1:3, b = 1:3, l = c("x", "y", "z"))
    p0 <- ggplot2::ggplot(df, ggplot2::aes(a, b, label = l)) +
        ggplot2::geom_text(size = 5) +
        ggplot2::theme_bw(base_size = 11) +
        ggplot2::theme(axis.text.y = ggplot2::element_blank())
    p1 <- MastroLab:::.applySpecToPlot(p0, sp)
    expect_equal(
        ggplot2::ggplot_build(p1)$data[[1L]]$size * ggplot2::.pt,
        rep(6.3, 3L)
    )
    expect_identical(p0$layers[[1L]]$aes_params$size, 5)
    blank <- ggplot2::calc_element(
        "axis.text.y.left", ggplot2::theme_get() + p1$theme
    )
    expect_s3_class(blank, "element_blank")

    ## And the exporter writes both without error.
    tmpDir <- withr::local_tempdir()
    expect_true(file.exists(saveFigure(
        pw, file.path(tmpDir, "pw.png"), spec = sp, verbose = FALSE
    )))
    expect_true(file.exists(saveFigure(
        hm, file.path(tmpDir, "hm.pdf"), spec = sp, verbose = FALSE
    )))
})

test_that("saveFigure checks minimum sizes on the spec it uses", {
    skipIfFastTests()
    ex <- savedQCFixture()
    p <- plotRSD(ex)
    tmpDir <- withr::local_tempdir()
    big <- suppressWarnings(figureSpec("nature", baseSize = 12))
    expect_warning(
        saveFigure(
            p, file.path(tmpDir, "big.pdf"), spec = big, verbose = FALSE
        ),
        "above the 7 pt maximum", class = "mastro_warning_assumption"
    )
    small <- suppressWarnings(figureSpec("metabolomics", baseSize = 5))
    expect_warning(
        saveFigure(
            p, file.path(tmpDir, "s.pdf"), spec = small, verbose = FALSE
        ),
        "below the 6 pt minimum", class = "mastro_warning_assumption"
    )
    ## dpi matters for raster output only.
    lowDpi <- suppressWarnings(figureSpec(dpi = 150))
    muffleNoCairo <- function(expr) {
        if (MastroLab:::.hasWorkingCairo()) {
            return(expr)
        }
        withCallingHandlers(
            expr,
            mastro_warning_backend = function(w) invokeRestart("muffleWarning")
        )
    }
    expect_no_warning(muffleNoCairo(saveFigure(
        p, file.path(tmpDir, "v.pdf"), spec = lowDpi, verbose = FALSE
    )))
    expect_warning(
        saveFigure(
            p, file.path(tmpDir, "r.png"), spec = lowDpi, verbose = FALSE
        ),
        "below 300 dpi", class = "mastro_warning_assumption"
    )
    expect_no_warning(muffleNoCairo(saveFigure(
        p, file.path(tmpDir, "ok.pdf"), spec = "nature", verbose = FALSE
    )))
})

test_that("exported PDF and EPS embed their fonts at the spec's page size", {
    skipIfFastTests()
    skip_if_not(
        MastroLab:::.hasWorkingCairo(),
        "working cairo graphics not available"
    )
    skip_if(
        !nzchar(Sys.which("pdffonts")),
        "poppler-utils 'pdffonts' command not installed on this system"
    )
    skip_if(
        !nzchar(Sys.which("pdfinfo")),
        "poppler-utils 'pdfinfo' command not installed on this system"
    )
    ex <- savedQCFixture()
    p <- plotRSD(ex)
    sp <- figureSpec("nature", columns = "single")
    tmpDir <- withr::local_tempdir()
    out <- saveFigure(p, file.path(tmpDir, "f.pdf"), spec = sp, verbose = FALSE)

    fonts <- system2("pdffonts", shQuote(out), stdout = TRUE)
    rows <- fonts[-(1:2)]
    expect_gte(length(rows), 1L)
    ## Columns: name type encoding emb sub uni object-ID; "emb" must be yes.
    emb <- vapply(strsplit(trimws(rows), "[[:space:]]+"), function(f) {
        f[length(f) - 4L]
    }, character(1))
    expect_true(all(emb == "yes"))

    info <- system2("pdfinfo", shQuote(out), stdout = TRUE)
    size <- grep("^Page size:", info, value = TRUE)
    pts <- as.numeric(regmatches(size, gregexpr("[0-9.]+", size))[[1L]][1:2])
    ## 89 mm x 64.1 mm in points (1 pt = 1/72 inch).
    expect_equal(pts, c(sp$width, sp$height) / 25.4 * 72, tolerance = 0.01)

    eps <- saveFigure(p, file.path(tmpDir, "f.eps"), spec = sp, verbose = FALSE)
    head <- readLines(eps, n = 30L, warn = FALSE)
    expect_true(any(grepl("^%%Creator: cairo", head)))
})

test_that("without cairo the export still works and says fonts are missing", {
    skipIfFastTests()
    ex <- savedQCFixture()
    p <- plotRSD(ex)
    sp <- figureSpec("nature")
    tmpDir <- withr::local_tempdir()
    for (fmt in c("pdf", "eps")) {
        f <- file.path(tmpDir, paste0("base.", fmt))
        expect_warning(
            MastroLab:::.openExportDevice(
                f, fmt, sp$width / 25.4, sp$height / 25.4, sp,
                useCairo = FALSE
            ),
            "Fonts are not embedded", class = "mastro_warning_backend"
        )
        print(p)
        grDevices::dev.off()
        expect_gt(file.info(f)$size, 200)
    }
})

savedContrastEnv <- new.env(parent = emptyenv())
savedContrastFixture <- function() {
    if (is.null(savedContrastEnv$ex)) {
        ex <- suppressWarnings(
            normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
        )
        ex <- transformValues(ex, method = "log", verbose = FALSE)
        savedContrastEnv$ex <- testContrast(
            ex, group = "group", contrast = c("treated", "control"),
            verbose = FALSE
        )
    }
    savedContrastEnv$ex
}

savedEl <- function(p, nm) {
    ggplot2::calc_element(nm, ggplot2::theme_get() + p$theme)
}

test_that("saveFigure keeps a MastroLab plot's legend, style and palette", {
    skipIfFastTests()
    ex <- savedContrastFixture()
    p <- plotVolcano(ex, legend = "none", counts = FALSE, palette = "okabeIto")
    p <- p + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30))
    ## A spec of another style and palette: only its sizes are used.
    sp <- figureSpec("nature", style = "journal", palette = "mastro")
    out <- MastroLab:::.saveReadyPlot(p, sp)$plot
    expect_identical(savedEl(out, "legend.position"), "none")
    expect_equal(savedEl(out, "axis.text.x.bottom")$angle, 30)
    ## Bold axis lines: 1.8 x the spec's line weight.
    expect_equal(
        savedEl(out, "axis.line.x.bottom")$linewidth,
        1.8 * sp$lineWidth / ggplot2::.pt
    )
    expect_identical(savedEl(out, "axis.text.x.bottom")$face, "bold")
    expect_equal(savedEl(out, "axis.text.x.bottom")$size, 6.3)
    expect_equal(savedEl(out, "plot.title")$size, 7)
    expect_equal(out$theme$aspect.ratio, 1)
    ## The palette and the data stay.
    fills <- unique(ggplot2::ggplot_build(out)$data[[3L]]$fill)
    expect_true(all(fills %in% mastroPalette("okabeIto")[1:2]))
    expect_identical(plotData(out), plotData(p))
    ## Marks scale with the spec: points by 7/10, lines by 0.5/0.6.
    expect_equal(
        out$layers[[3L]]$aes_params$size,
        p$layers[[3L]]$aes_params$size * 7 / 10
    )
    expect_equal(
        out$layers[[3L]]$aes_params$stroke,
        p$layers[[3L]]$aes_params$stroke * 0.5 / 0.6
    )
    ## The caller's plot is unchanged.
    expect_equal(p$layers[[3L]]$aes_params$size, 10 / 5 * 1.35)
    ## And the file is written.
    f <- file.path(withr::local_tempdir(), "v.png")
    expect_true(file.exists(saveFigure(p, f, spec = sp, verbose = FALSE)))
})

test_that("unusable relative sizes of a composition are named", {
    skipIfFastTests()
    skip_if_not_installed("patchwork")
    p <- ggplot2::ggplot(data.frame(x = 1:3, y = 1:3), ggplot2::aes(x, y)) +
        ggplot2::geom_point()
    save <- function(...) {
        saveFigure(
            patchwork::wrap_plots(p, p, ...),
            withr::local_tempfile(fileext = ".png"), verbose = FALSE
        )
    }
    for (sizes in list(c("2", "a"), c(0, 0), c(1, Inf))) {
        err <- expect_error(save(widths = sizes), class = "mastro_error_input")
        msg <- oneLine(conditionMessage(err))
        expect_match(msg, paste("widths =", deparse1(sizes)), fixed = TRUE)
        expect_no_match(msg, "too small", fixed = TRUE)
    }
    expect_error(save(heights = "a", ncol = 1), "`heights = \"a\"`")
    ## Usable sizes are saved, also numbers written as text.
    expect_no_error(save(widths = c("2", "1")))
    expect_no_error(save(widths = grid::unit(c(2, 1), "null")))
})

test_that("saving plots composed side by side refits each panel's titles", {
    skipIfFastTests()
    ## A composition of MastroLab plots (`+`, wrap_plots(), as the figures
    ## tutorial composes them) keeps each panel's own title, subtitle and
    ## caption, wrapping each to its own cell width at single-column size.
    skip_if_not_installed("patchwork")
    ex <- savedContrastFixture()
    pv <- plotVolcano(ex)
    pp <- plotPValues(ex)
    pw <- patchwork::wrap_plots(pv, pp)
    sp <- figureSpec("nature")
    out <- MastroLab:::.saveReadyPlot(pw, sp)$plot
    expect_identical(figureMisfits(out, sp), character())
    panels <- c(out$patches$plots, list(out))
    lines <- MastroLab:::.lineCount
    expect_gt(lines(panels[[1L]]$labels$subtitle), lines(pv$labels$subtitle))
    expect_identical(
        oneLine(panels[[1L]]$labels$subtitle), oneLine(pv$labels$subtitle)
    )
    expect_identical(
        oneLine(panels[[2L]]$labels$title), oneLine(pp$labels$title)
    )
    ## Saved wide, in two cells of the size the plots were drawn at (150 x
    ## 108 mm), each panel's titles are the ones it was drawn with.
    twoCells <- figureSpec(width = 300, height = 108)
    wide <- MastroLab:::.saveReadyPlot(pw, twoCells)
    for (k in 1:2) {
        drawn <- list(pv, pp)[[k]]
        saved <- c(wide$plot$patches$plots, list(wide$plot))[[k]]
        expect_identical(
            saved$labels[c("title", "subtitle", "caption")],
            drawn$labels[c("title", "subtitle", "caption")]
        )
    }
})

test_that("saveFigure keeps fontSize and pointSize given to the plot", {
    skipIfFastTests()
    ex <- savedContrastFixture()
    p <- plotVolcano(ex, fontSize = 9, pointSize = 3, labels = 0)
    sp <- figureSpec("metabolomics")
    out <- MastroLab:::.saveReadyPlot(p, sp)$plot
    expect_equal(savedEl(out, "axis.title.x.bottom")$size, 9)
    expect_equal(savedEl(out, "axis.text.x.bottom")$size, 8.1)
    expect_equal(out$layers[[3L]]$aes_params$size, 3)
    ## The sizes checked are those drawn: 9 pt is above Nature's 7 pt.
    f <- file.path(withr::local_tempdir(), "v.pdf")
    expect_warning(
        saveFigure(p, f, spec = "nature", verbose = FALSE),
        "above the 7 pt maximum", class = "mastro_warning_assumption"
    )
    ## applyTheme = FALSE draws the plot as it is.
    asIs <- MastroLab:::.saveReadyPlot(p, sp, applyTheme = FALSE)$plot
    expect_identical(asIs, p)
})

test_that("saveFigure takes its spec from the session default", {
    skipIfFastTests()
    on.exit(setFigureDefaults(reset = TRUE), add = TRUE)
    setFigureDefaults(preset = "nature")
    ex <- savedContrastFixture()
    p <- plotPValues(ex)
    f <- file.path(withr::local_tempdir(), "p.pdf")
    expect_message(
        saveFigure(p, f), "89.0 x 64.1 mm, 7.0 pt", fixed = TRUE
    )
})

test_that("facet strips: axis text size on other plots, base size on ours", {
    skipIfFastTests()
    sp <- figureSpec("nature")
    df <- data.frame(x = 1:4, y = 1:4, f = rep(c("a", "b"), 2L))
    foreign <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        ggplot2::geom_point() + ggplot2::facet_wrap(~f)
    out <- MastroLab:::.saveReadyPlot(foreign, sp)$plot
    expect_equal(savedEl(out, "strip.text.x.top")$size, 6.3)
    ex <- savedContrastFixture()
    ours <- MastroLab:::.saveReadyPlot(plotFeature(ex, topN = 2L), sp)$plot
    expect_equal(savedEl(ours, "strip.text.x.top")$size, 7)
})

test_that("saveFigure falls back to base pdf/eps when cairo fails to open", {
    skipIfFastTests()
    df <- data.frame(x = 1:3, y = 1:3)
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$x, .data$y)) +
        ggplot2::geom_point()
    tmpDir <- withr::local_tempdir()

    ## Keep an active caller device open to verify saveFigure never closes it.
    grDevices::pdf(file = file.path(tmpDir, "caller.pdf"))
    callerDev <- grDevices::dev.cur()
    on.exit(
        if (callerDev %in% grDevices::dev.list()) {
            grDevices::dev.off(which = callerDev)
        },
        add = TRUE
    )

    testthat::local_mocked_bindings(
        .openCairoVector = function(outAbs, fmt, wIn, hIn, sp) {
            warning("unable to load shared object cairo.so")
            invisible(NULL)
        },
        .package = "MastroLab"
    )

    pdfPath <- file.path(tmpDir, "fallback.pdf")
    expect_warning(
        outPdf <- saveFigure(
            p, pdfPath, spec = "metabolomics", verbose = FALSE
        ),
        "Fonts are not embedded", class = "mastro_warning_backend"
    )
    expect_true(file.exists(outPdf))
    expect_gt(file.info(outPdf)$size, 200)
    expect_true(callerDev %in% grDevices::dev.list())

    epsPath <- file.path(tmpDir, "fallback.eps")
    expect_warning(
        outEps <- saveFigure(
            p, epsPath, spec = "metabolomics", verbose = FALSE
        ),
        "Fonts are not embedded", class = "mastro_warning_backend"
    )
    expect_true(file.exists(outEps))
    expect_gt(file.info(outEps)$size, 200)
    expect_true(callerDev %in% grDevices::dev.list())

    svgPath <- file.path(tmpDir, "fallback.svg")
    expect_error(
        saveFigure(p, svgPath, spec = "metabolomics", verbose = FALSE),
        class = "mastro_error_backend"
    )
    expect_true(callerDev %in% grDevices::dev.list())
})

test_that("font-embedding warning names XQuartz only on macOS", {
    wMac <- testthat::capture_condition(
        MastroLab:::.warnFontsNotEmbedded("pdf", "fig.pdf", sysname = "Darwin")
    )
    expect_s3_class(wMac, "mastro_warning_backend")
    expect_match(conditionMessage(wMac), "Fonts are not embedded")
    expect_match(conditionMessage(wMac), "XQuartz")
    expect_match(
        conditionMessage(wMac), "https://www.xquartz.org", fixed = TRUE
    )

    for (osName in c("Linux", "Windows")) {
        wOther <- testthat::capture_condition(
            MastroLab:::.warnFontsNotEmbedded(
                "pdf", "fig.pdf", sysname = osName
            )
        )
        expect_s3_class(wOther, "mastro_warning_backend")
        expect_match(conditionMessage(wOther), "Fonts are not embedded")
        expect_false(grepl("XQuartz", conditionMessage(wOther), fixed = TRUE))
    }
})
