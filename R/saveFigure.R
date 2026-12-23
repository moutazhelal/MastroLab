#' @include figureSpec.R
NULL

## Journal-grade vector and raster figure exporter (`saveFigure`).

.resolveExportFormat <- function(file, format) {
    validFmts <- c("pdf", "svg", "eps", "png", "tiff")
    if (!is.null(format)) {
        fmt <- tolower(as.character(format)[1L])
        if (identical(fmt, "tif")) fmt <- "tiff"
        if (!fmt %in% validFmts) {
            .mastroAbort(.cliLiteral(sprintf(
                "`format` must be one of: %s.", .formatExamples(validFmts)
            )))
        }
        return(fmt)
    }
    ext <- tolower(tools::file_ext(file))
    if (identical(ext, "tif")) ext <- "tiff"
    if (!ext %in% validFmts) {
        lead <- if (!nzchar(ext)) {
            "Figure path has no file extension."
        } else {
            .cliLiteral(sprintf(
                "Unsupported figure file extension \".%s\".", ext
            ))
        }
        .mastroAbort(
            c(
                lead,
                "i" = paste(
                    "Use a `.pdf`, `.svg`, `.eps`, `.png`, or `.tiff`",
                    "extension, or pass `format` explicitly (for example",
                    "`format = \"pdf\"`)."
                )
            ),
            class = "mastro_error_input"
        )
    }
    ext
}

.cairoFamilyArg <- function() {
    fam <- .resolveFigureFont()$family
    if (nzchar(fam)) list(family = fam) else list()
}

## Opens a cairo vector device (`svg`, `pdf`, `eps`).
.openCairoVector <- function(outAbs, fmt, wIn, hIn, sp) {
    famArg <- .cairoFamilyArg()
    if (identical(fmt, "svg")) {
        return(do.call(grDevices::svg, c(list(
            filename = outAbs, width = wIn, height = hIn,
            pointsize = sp$baseSize
        ), famArg)))
    }
    if (identical(fmt, "pdf")) {
        return(do.call(grDevices::cairo_pdf, c(list(
            filename = outAbs, width = wIn, height = hIn,
            pointsize = sp$baseSize, onefile = TRUE
        ), famArg)))
    }
    do.call(grDevices::cairo_ps, c(list(
        filename = outAbs, width = wIn, height = hIn,
        pointsize = sp$baseSize, onefile = FALSE,
        fallback_resolution = sp$dpi
    ), famArg))
}

## Attempts to open a cairo vector device and confirms that a new graphics
## device actually became active. On macOS builds compiled against XQuartz,
## `capabilities("cairo")` can be TRUE while `cairo_pdf()`/`cairo_ps()`/`svg()`
## warn and leave `dev.cur()` unchanged when XQuartz is not installed.
.tryOpenCairoVector <- function(outAbs, fmt, wIn, hIn, sp) {
    prevDev <- grDevices::dev.cur()
    tryCatch(
        withCallingHandlers(
            {
                .openCairoVector(outAbs, fmt, wIn, hIn, sp)
                !identical(grDevices::dev.cur(), prevDev)
            },
            warning = function(w) invokeRestart("muffleWarning")
        ),
        error = function(e) FALSE
    )
}

## Probes whether cairo vector graphics actually open in this R session
## (unlike `capabilities("cairo")`, which can be TRUE on macOS without XQuartz).
.hasWorkingCairo <- function() {
    if (!isTRUE(capabilities("cairo"))) {
        return(FALSE)
    }
    tmp <- tempfile(fileext = ".pdf")
    on.exit(unlink(tmp), add = TRUE)
    sp <- list(baseSize = 10, dpi = 72)
    prevDev <- grDevices::dev.cur()
    ok <- .tryOpenCairoVector(tmp, "pdf", 2, 2, sp)
    if (ok) {
        openedDev <- grDevices::dev.cur()
        if (!identical(openedDev, prevDev)) {
            .closeDeviceAndRestore(openedDev, prevDev)
        }
    }
    ok
}

## Vector PDF and EPS are written with the cairo devices, which embed the
## fonts in the file. Without working cairo the base devices are used; they
## reference the standard fonts without embedding them, which
## `.warnFontsNotEmbedded()` reports.
.openVectorDevice <- function(
    outAbs, fmt, wIn, hIn, sp, useCairo, displayPath = outAbs
) {
    ok <- isTRUE(useCairo) && .tryOpenCairoVector(outAbs, fmt, wIn, hIn, sp)
    if (ok) {
        return(invisible(TRUE))
    }
    if (identical(fmt, "svg")) {
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    "Could not open the SVG graphics device for \"%s\".",
                    basename(displayPath)
                )),
                "x" = paste(
                    "SVG export requires working cairo graphics (for example",
                    "XQuartz on macOS)."
                ),
                "i" = "Export as `.pdf` or `.png`, or install cairo/XQuartz."
            ),
            class = "mastro_error_backend"
        )
    }
    .warnFontsNotEmbedded(fmt, displayPath)
    if (identical(fmt, "pdf")) {
        grDevices::pdf(
            file = outAbs, width = wIn, height = hIn,
            pointsize = sp$baseSize, useDingbats = FALSE
        )
        return(invisible(FALSE))
    }
    grDevices::postscript(
        file = outAbs, width = wIn, height = hIn,
        pointsize = sp$baseSize, horizontal = FALSE,
        onefile = FALSE, paper = "special"
    )
    invisible(FALSE)
}

.warnFontsNotEmbedded <- function(
    fmt, outAbs, sysname = Sys.info()[["sysname"]]
) {
    bullets <- c(
        .cliLiteral(sprintf(
            "Fonts are not embedded in the %s file \"%s\".",
            toupper(fmt), basename(outAbs)
        )),
        "x" = paste(
            "Cairo graphics could not be opened in this R session, so",
            "the file only names the standard fonts; journals ask for",
            "embedded fonts."
        )
    )
    if (identical(sysname, "Darwin")) {
        bullets <- c(
            bullets,
            "i" = paste(
                "Cairo graphics on macOS need XQuartz",
                "(https://www.xquartz.org); install it and restart R."
            )
        )
    }
    bullets <- c(
        bullets,
        "i" = paste(
            "Embed them afterwards with",
            "`grDevices::embedFonts(file)` (needs Ghostscript) or use an",
            "R build with working cairo graphics."
        )
    )
    .mastroWarn(bullets, class = "mastro_warning_backend")
}

## The `type` argument for `png()` and `tiff()`: omitted (following
## `getOption("bitmapType")`), except on a unix-alike whose option is "Xlib"
## while cairo is available. There the X11 device would need a display (and
## stops on a build without X11, "X11 is not available"), so the cairo device
## is named, which needs none.
.bitmapTypeArgs <- function(
    bitmapType = getOption("bitmapType"), osType = .Platform$OS.type,
    hasCairo = isTRUE(capabilities("cairo"))
) {
    useCairo <- identical(bitmapType, "Xlib") &&
        identical(osType, "unix") && isTRUE(hasCairo)
    if (useCairo) list(type = "cairo") else list()
}

.openExportDevice <- function(
    outAbs, fmt, wIn, hIn, sp, useCairo = isTRUE(capabilities("cairo")),
    displayPath = outAbs
) {
    if (fmt %in% c("pdf", "svg", "eps")) {
        return(.openVectorDevice(
            outAbs, fmt, wIn, hIn, sp, useCairo, displayPath = displayPath
        ))
    }
    args <- list(
        filename = outAbs, width = wIn, height = hIn,
        units = "in", res = sp$dpi, pointsize = sp$baseSize
    )
    typeArgs <- .bitmapTypeArgs(hasCairo = useCairo)
    defaultCairo <- length(typeArgs) == 0L &&
        identical(getOption("bitmapType"), "cairo")
    cairoBmp <- isTRUE(useCairo) &&
        (identical(typeArgs$type, "cairo") || defaultCairo)
    extra <- c(typeArgs, if (cairoBmp) .cairoFamilyArg() else list())
    if (identical(fmt, "png")) {
        do.call(grDevices::png, c(args, extra))
        return(invisible(FALSE))
    }
    do.call(grDevices::tiff, c(args, list(compression = "lzw"), extra))
    invisible(FALSE)
}

## Size in points the spec gives to one theme text element. Facet strips use
## the axis text size for general plots and the base size for MastroLab
## plots, matching their style themes (`themeMastro()`).
.specTextSize <- function(nm, sp, stripAtBase = FALSE) {
    if (startsWith(nm, "plot.title") || identical(nm, "plot.tag")) {
        return(sp$titleSize)
    }
    if (startsWith(nm, "legend.")) {
        return(sp$legendSize)
    }
    isBase <- nm %in% c("text", "title") || startsWith(nm, "axis.title") ||
        (stripAtBase && startsWith(nm, "strip.text"))
    if (isBase) {
        return(sp$baseSize)
    }
    sp$axisSize
}

## A theme that changes only sizes: every text element the plot draws gets
## its size from the spec (so relative and hard-coded sizes cannot escape
## it), and lines and borders get the spec's stroke weight. It is added to
## the plot's own theme, so the plot's other settings (rotated labels,
## legend position, hidden elements) are kept; hidden elements stay hidden.
.specOverlayTheme <- function(plot, sp, stripAtBase = FALSE) {
    thm <- ggplot2::theme_get() + plot$theme
    ## The family mark has no size of its own: it follows its title.
    nms <- setdiff(
        union(names(ggplot2::theme_grey()), names(thm)), "mastro.title"
    )
    isText <- vapply(nms, function(nm) {
        el <- tryCatch(
            ggplot2::calc_element(nm, thm), error = function(e) NULL
        )
        inherits(el, "element_text") && !inherits(el, "element_blank")
    }, logical(1))
    args <- lapply(nms[isText], function(nm) {
        ggplot2::element_text(size = .specTextSize(nm, sp, stripAtBase))
    })
    names(args) <- nms[isText]
    lwMm <- sp$lineWidth / ggplot2::.pt
    args$line <- ggplot2::element_line(linewidth = lwMm)
    args$rect <- ggplot2::element_rect(linewidth = lwMm)
    do.call(ggplot2::theme, args)
}

## Text drawn by geoms: a text or label layer whose fixed size is unset or
## larger than the spec's base text size is redrawn at the spec's axis text
## size. Layers are copied before they are changed, so the caller's plot is
## left as it was. A size mapped to data is left alone.
.capTextGeoms <- function(plot, sp) {
    target <- sp$axisSize / ggplot2::.pt
    plot$layers <- lapply(plot$layers, function(lay) {
        isTextGeom <- any(grepl("Text|Label", class(lay$geom)))
        mapped <- "size" %in% c(names(lay$mapping), names(plot$mapping))
        if (!isTextGeom || mapped) {
            return(lay)
        }
        cur <- lay$aes_params$size
        if (!is.null(cur) && all(cur * ggplot2::.pt <= sp$baseSize)) {
            return(lay)
        }
        copy <- ggplot2::ggproto(NULL, lay)
        copy$aes_params$size <- target
        copy
    })
    plot
}

.applySpecToPanel <- function(plot, sp) {
    if (identical(.styleOf(sp)$theme, "prism")) {
        plot <- plot + themeMastro(sp)
    }
    plot <- plot + .specOverlayTheme(plot, sp)
    .capTextGeoms(plot, sp)
}

## The plot that `saveFigure()` draws for a plot not made by MastroLab: the
## spec applied to every panel. A patchwork is walked panel by panel (adding
## a theme with `+` would reach only its last panel), including nested
## patchworks.
.applySpecToPlot <- function(plot, sp) {
    if (inherits(plot, "patchwork") && !is.null(plot$patches)) {
        plot$patches$plots <- lapply(
            plot$patches$plots, .applySpecToPlot, sp = sp
        )
    }
    .applySpecToPanel(plot, sp)
}

## The sizes a MastroLab plot is saved with: the save spec's sizes, the
## plot's own style and palette, and its own `fontSize` when the plot call
## gave one.
.savedPlotSpec <- function(rec, sp) {
    eff <- sp
    eff$style <- rec$spec$style
    eff$palette <- rec$spec$palette
    if (!is.null(rec$options$fontSize)) {
        eff <- .specWithFontSize(eff, rec$options$fontSize)
    }
    eff
}

## Marks drawn at fixed sizes are scaled from the spec the plot was made
## with to the save spec: points (unless the plot call fixed `pointSize`)
## and text with the base text size, lines and point edges with the line
## weight. Layers are copied before they change; sizes mapped to data are
## left alone.
.scaleMarks <- function(p, ratios) {
    p$layers <- lapply(p$layers, function(lay) {
        ap <- lay$aes_params
        sizeRatio <- if (inherits(lay$geom, "GeomPoint")) {
            ratios$point
        } else {
            ratios$text
        }
        new <- ap
        scaleBy <- c(
            size = sizeRatio, linewidth = ratios$line, stroke = ratios$line
        )
        for (nm in intersect(names(scaleBy), names(ap))) {
            new[[nm]] <- ap[[nm]] * scaleBy[[nm]]
        }
        ## The value a rounded bar holds is text set by a parameter.
        label <- lay$geom_params$labelSize
        if (identical(new, ap) && is.null(label)) {
            return(lay)
        }
        copy <- ggplot2::ggproto(NULL, lay)
        copy$aes_params <- new
        if (!is.null(label)) {
            copy$geom_params$labelSize <- label * ratios$text
        }
        copy
    })
    p
}

## Untouched base-theme text margins scaled from `tFrom` to `tTo`: any text
## margin the user changed with `+ theme()` is left alone.
.respecTextMargins <- function(pn, tFrom, tTo) {
    nms <- c(
        "plot.title", "plot.subtitle", "plot.caption",
        "axis.title.x", "axis.title.x.top", "axis.title.y",
        "axis.title.y.right", "axis.text.x", "axis.text.x.top",
        "axis.text.y", "axis.text.y.right", "strip.text"
    )
    out <- list()
    for (nm in intersect(nms, names(tTo))) {
        cur <- pn$theme[[nm]]
        ref <- tFrom[[nm]]
        same <- inherits(cur, "element_text") &&
            inherits(ref, "element_text") && !is.null(cur$margin) &&
            !is.null(ref$margin) &&
            isTRUE(all.equal(as.numeric(cur$margin), as.numeric(ref$margin)))
        if (same) {
            out[[nm]] <- ggplot2::element_text(margin = tTo[[nm]]$margin)
        }
    }
    out
}

## Apply the save spec's spacing (legend keys, base-theme spacing, and
## untouched text margins) only where a panel still uses the original spec's
## defaults, preserving any margin or key size modified with `+ theme()`. Prism
## plots take their spacing from ggprism.
.respecSpacing <- function(pn, from, to) {
    if (identical(.styleOf(to)$theme, "prism")) {
        return(NULL)
    }
    tFrom <- themeMastro(from)
    tTo <- themeMastro(to)
    units <- intersect(c(
        names(.spacingElements(to)),
        "spacing", "margins", "strip.switch.pad.grid", "strip.switch.pad.wrap"
    ), names(tTo))
    kept <- vapply(units, function(nm) {
        isTRUE(all.equal(as.numeric(pn$theme[[nm]]), as.numeric(tFrom[[nm]])))
    }, logical(1))
    unitVals <- lapply(units[kept], function(nm) tTo[[nm]])
    names(unitVals) <- units[kept]
    out <- c(unitVals, .respecTextMargins(pn, tFrom, tTo))
    if (length(out) == 0L) NULL else do.call(ggplot2::theme, out)
}

## The family mark of a plot that still carries one, for the save spec
## (its small capitals respect that spec's smallest text size).
.respecFamilyMark <- function(plot, family, eff) {
    own <- if (inherits(plot, "patchwork")) {
        plot$patches$annotation$theme
    } else {
        plot$theme
    }
    if (is.null(family) || !inherits(own$mastro.title, "mastroTitleMark")) {
        return(plot)
    }
    .applyFamilyMark(plot, eff, family)
}

## Bold's tick length at the save spec (used by Bold and both house styles),
## for a panel that still has the one of the spec it was drawn with (`from`):
## a tick length the user set with `+ theme()` stays.
.respecTicks <- function(pn, from, to) {
    if (!identical(.styleOf(to)$theme, "bold")) {
        return(NULL)
    }
    drawn <- .themeBoldTicks(from)$axis.ticks.length
    now <- .unitPt(pn$theme$axis.ticks.length, NA)
    if (!isTRUE(all.equal(now, .unitPt(drawn)))) {
        return(NULL)
    }
    .themeBoldTicks(to)
}

## A MastroLab plot at the save spec's sizes. Only sizes change: text by
## role and line weights (an overlay on the plot's own theme, which keeps
## the style, legend, panel shape and the user's own theme changes), the
## legend keys and margins that follow the base text size, and the fixed
## sizes of marks; then text and legends are fitted to the size of the
## file. The style and palette are never re-applied.
.respecMastroPlot <- function(plot, rec, eff, measurePanels = TRUE) {
    ratios <- list(
        point = if (is.null(rec$options$pointSize)) {
            eff$baseSize / rec$spec$baseSize
        } else {
            1
        },
        text = eff$baseSize / rec$spec$baseSize,
        line = eff$lineWidth / rec$spec$lineWidth
    )
    ## Forms that need room give way to their narrow forms.
    narrowed <- .narrowFigure(plot, rec$spec, eff, rec$defaults$headroom)
    plot <- .forEachPanel(narrowed$plot, function(pn) {
        pn <- pn + .specOverlayTheme(pn, eff, stripAtBase = TRUE) +
            .respecTicks(pn, rec$spec, eff) + .respecSpacing(pn, rec$spec, eff)
        .scaleMarks(pn, ratios)
    })
    plot <- .addAnnotationTheme(plot, .themeTextSizes(eff))
    plot <- .respecFamilyMark(plot, rec$family, eff)
    ## Text and legends fitted again, to the size the file is saved at.
    .fitFigure(plot, eff, narrowed$headroom, measurePanels = measurePanels)
}

## The plot `saveFigure()` draws and the spec its sizes are checked with. A
## MastroLab plot (it carries the record `.finishFigure()` leaves) keeps its
## style, palette and options; any other plot receives the requested theme.
.saveReadyPlot <- function(plot, sp, applyTheme = TRUE, measurePanels = TRUE) {
    rec <- attr(plot, "mastroFigure")
    if (is.null(rec) && .isPatchworkContainer(plot)) {
        for (pn in .patchworkLeafPanels(plot)) {
            rec <- attr(pn, "mastroFigure")
            if (!is.null(rec)) break
        }
    }
    if (!isTRUE(applyTheme)) {
        return(list(plot = plot, spec = sp))
    }
    if (is.null(rec)) {
        return(list(plot = .applySpecToPlot(plot, sp), spec = sp))
    }
    eff <- .savedPlotSpec(rec, sp)
    list(
        plot = .respecMastroPlot(
            plot, rec, eff, measurePanels = measurePanels
        ),
        spec = eff
    )
}

.stageFigurePath <- function(fmt) {
    stage <- tempfile(pattern = "mastrofig_", fileext = paste0(".", fmt))
    if (grepl("%", stage, fixed = TRUE)) {
        .mastroAbort(
            paste(
                "Temporary directory path contains \"%\", which graphics",
                "devices interpret as a format pattern."
            ),
            class = "mastro_error_backend"
        )
    }
    stage
}

.abortFigureWriteError <- function(outAbs, detail = NULL) {
    dirPath <- dirname(outAbs)
    msg <- c(
        .cliLiteral(sprintf("Could not write figure to \"%s\".", outAbs)),
        "x" = if (is.null(detail)) {
            .cliLiteral(sprintf(
                paste(
                    "Directory \"%s\" or target file is not writable",
                    "(permission denied)."
                ),
                dirPath
            ))
        } else {
            .cliLiteral(detail)
        },
        "i" = "Check file and directory permissions and try again."
    )
    .mastroAbort(msg, class = "mastro_error_backend")
}

.isSymlinkPath <- function(path) {
    lnk <- tryCatch(Sys.readlink(path), error = function(e) NA_character_)
    is.character(lnk) && length(lnk) == 1L && !is.na(lnk) && nzchar(lnk)
}

## The copies and the renaming below report a failure by their value, which is
## checked: the error then names the figure, where R's warning would name a
## temporary file.
.installSymlinkFigure <- function(stageFile, outAbs) {
    copied <- suppressWarnings(
        file.copy(stageFile, outAbs, overwrite = TRUE, copy.mode = FALSE)
    )
    if (!isTRUE(copied)) {
        .abortFigureWriteError(
            outAbs, "Target of symlink is not writable (permission denied)."
        )
    }
    invisible(outAbs)
}

.installAtomicFigure <- function(stageFile, outAbs, existed, overwrite) {
    oldMode <- if (existed) file.info(outAbs)$mode else NULL
    localTmp <- tempfile(pattern = ".mastrofig_", tmpdir = dirname(outAbs))
    on.exit(if (file.exists(localTmp)) unlink(localTmp), add = TRUE)
    copied <- suppressWarnings(
        file.copy(stageFile, localTmp, overwrite = TRUE, copy.mode = FALSE)
    )
    if (!isTRUE(copied)) {
        direct <- existed && isTRUE(overwrite) && suppressWarnings(
            file.copy(stageFile, outAbs, overwrite = TRUE, copy.mode = FALSE)
        )
        if (isTRUE(direct)) {
            return(invisible(outAbs))
        }
        .abortFigureWriteError(outAbs)
    }
    if (!is.null(oldMode) && !is.na(oldMode)) {
        Sys.chmod(localTmp, mode = oldMode, use_umask = FALSE)
    }
    if (!isTRUE(suppressWarnings(file.rename(localTmp, outAbs)))) {
        direct <- suppressWarnings(file.copy(
            localTmp, outAbs, overwrite = isTRUE(overwrite), copy.mode = FALSE
        ))
        if (!isTRUE(direct)) {
            .abortFigureWriteError(outAbs)
        }
    }
    invisible(outAbs)
}

.installStagedFigure <- function(stageFile, outAbs, overwrite) {
    emptyOut <- !file.exists(stageFile) || is.na(file.info(stageFile)$size) ||
        file.info(stageFile)$size <= 0
    if (emptyOut) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Graphics device produced no output for \"%s\".", outAbs
            )),
            class = "mastro_error_backend"
        )
    }
    existed <- file.exists(outAbs)
    if (existed && !isTRUE(overwrite)) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "File \"%s\" already exists (`overwrite = FALSE`).", outAbs
            )),
            class = "mastro_error_input"
        )
    }
    if (.isSymlinkPath(outAbs)) {
        return(.installSymlinkFigure(stageFile, outAbs))
    }
    .installAtomicFigure(stageFile, outAbs, existed, overwrite)
}

## Expand saved figure height to the panel's natural height when the spec did
## not fix height or aspectRatio, then re-fit text and legends for that height.
.applyNaturalHeight <- function(plot, ready, sp, applyTheme) {
    hFit <- if (isTRUE(applyTheme)) {
        .naturalPanelHeight(ready$plot, ready$spec)
    }
    if (is.null(hFit) || !is.finite(hFit)) {
        return(list(ready = ready, spec = sp))
    }
    sp$height <- hFit
    ready$spec$height <- hFit
    attr(ready$spec, "heightExplicit") <- TRUE
    rec <- attr(plot, "mastroFigure")
    ready$plot <- .fitFigure(
        ready$plot, ready$spec, if (!is.null(rec)) rec$defaults$headroom
    )
    list(ready = ready, spec = sp)
}

.patchworkGridDims <- function(p) {
    if (!.isPatchworkContainer(p)) {
        return(list(n = 1L, nrow = 1L, ncol = 1L))
    }
    nKids <- length(p$patches$plots)
    hasTail <- !inherits(p, "plot_filler")
    nTop <- nKids + if (hasTail) 1L else 0L
    grid <- .patchworkGrid(nTop, p$patches$layout)
    rowH <- rep(1L, grid$nrow)
    colW <- rep(1L, grid$ncol)
    for (k in seq_len(nKids)) {
        child <- p$patches$plots[[k]]
        if (.isPatchworkContainer(child)) {
            cd <- .patchworkGridDims(child)
            pos <- .patchworkCellPos(k, grid)
            rowH[pos$t] <- max(rowH[pos$t], cd$nrow)
            colW[pos$l] <- max(colW[pos$l], cd$ncol)
        }
    }
    list(
        n = length(.patchworkLeafPanels(p)),
        nrow = as.integer(sum(rowH)),
        ncol = as.integer(sum(colW))
    )
}

.stripRepelForMeasure <- function(p) {
    stripOne <- function(pn) {
        keep <- !vapply(
            pn$layers, function(l) inherits(l$geom, "GeomTextRepel"), logical(1)
        )
        pn$layers <- pn$layers[keep]
        attr(pn, "mastroSkipBuildHook") <- TRUE
        pn
    }
    if (.isPatchworkContainer(p)) {
        p$patches$plots <- lapply(p$patches$plots, .stripRepelForMeasure)
    }
    stripOne(p)
}

.panelRectDimsMm <- function(pl, wMm, hMm) {
    xr <- range(pl$x) * 25.4
    yr <- range(pl$y) * 25.4
    wP <- if (length(pl$x) >= 3L) (pl$x[3L] - pl$x[1L]) * 25.4 else diff(xr)
    hP <- if (length(pl$y) >= 2L) (pl$y[2L] - pl$y[1L]) * 25.4 else diff(yr)
    bad <- any(c(
        xr[1L] < -1, xr[2L] > wMm + 1,
        yr[1L] < -1, yr[2L] > hMm + 1,
        wP <= 0, hP <= 0
    ))
    if (bad) c(0, 0) else c(wP, hP)
}

.prunePanelMarks <- function(g) {
    if (inherits(g, "gtable")) {
        g$grobs <- lapply(g$grobs, .prunePanelMarks)
        return(g)
    }
    if (inherits(g, "gTree") && length(g$children) > 0L) {
        if (grepl("^panel-", g$name %||% "")) {
            nms <- names(g$children)
            keep <- grepl("^grill\\.|^panel\\.background\\.\\.rect\\.", nms) |
                vapply(g$children, inherits, logical(1), "gtable")
            g$children <- g$children[keep]
            g$childrenOrder <- intersect(g$childrenOrder, names(g$children))
        }
        if (length(g$children) > 0L) {
            g$children <- do.call(
                grid::gList, lapply(g$children, .prunePanelMarks)
            )
        }
    }
    g
}

.patchworkLeafKey <- function(path) {
    noTree <- sub("/panel-[0-9][^/]*\\.gTree.*$", "", path)
    sub("/layout/panel-[0-9]+-[0-9]+.*$", "", noTree)
}

.patchworkPanelDimsPt <- function(pwPlot, wMm, hMm) {
    prevDev <- grDevices::dev.cur()
    grDevices::pdf(NULL, width = wMm / 25.4, height = hMm / 25.4)
    devId <- grDevices::dev.cur()
    on.exit(.closeDeviceAndRestore(devId, prevDev), add = TRUE)
    tryCatch({
        ## Built to be measured: the warnings come when the figure is drawn.
        g <- suppressWarnings(
            patchwork::patchworkGrob(.stripRepelForMeasure(pwPlot))
        )
        gc <- grid::grobCoords(.prunePanelMarks(g), closed = TRUE)
        nodes <- .probeCollectNodes(gc)
        bgs <- Filter(
            function(nd) grepl("/panel\\.background\\.\\.rect\\.", nd$path),
            nodes
        )
        if (length(bgs) == 0L) {
            return(NULL)
        }
        dims <- vapply(
            bgs, function(nd) .panelRectDimsMm(nd$coords[[1L]], wMm, hMm),
            numeric(2)
        )
        keys <- vapply(bgs, function(nd) .patchworkLeafKey(nd$path), "")
        pt <- 72.27 / 25.4
        leafPt <- lapply(unique(keys), function(k) {
            idx <- which(keys == k)
            c(w = min(dims[1L, idx]) * pt, h = min(dims[2L, idx]) * pt)
        })
        list(
            minMm = c(wMm = min(dims[1L, ]), hMm = min(dims[2L, ])),
            leafPt = leafPt
        )
    }, error = function(e) list(minMm = c(wMm = 0, hMm = 0), leafPt = list()))
}

.patchworkSizeBounds <- function(sp) {
    maxW <- max(183, sp$width)
    presetMaxH <- if (!is.null(sp$maxHeight) && is.finite(sp$maxHeight)) {
        sp$maxHeight
    } else {
        247
    }
    askedH <- if (isTRUE(attr(sp, "heightExplicit"))) sp$height else 0
    list(maxW = maxW, maxH = max(presetMaxH, askedH))
}

.patchworkSizeCandidates <- function(sp, dims, maxW, maxH) {
    widths <- unique(c(sp$width, 120, 150, 180, maxW))
    widths <- widths[widths >= sp$width - 1e-6 & widths <= maxW + 1e-6]
    heights <- unique(c(120, 140, 160, 170, 180, 200, 220, 240, maxH))
    heights <- sort(heights[heights <= maxH + 1e-6])
    grid <- expand.grid(h = heights, w = widths)
    bigger <- grid$w > sp$width + 1e-6 | grid$h > sp$height + 1e-6
    tallSkip <- dims$nrow > dims$ncol & grid$h < sp$height + 10 &
        grid$w <= sp$width + 1e-6
    grid <- grid[bigger & !tallSkip, , drop = FALSE]
    keep <- !duplicated(sprintf("%.2f:%.2f", grid$w, grid$h))
    grid <- grid[keep, , drop = FALSE]
    lapply(seq_len(nrow(grid)), function(i) c(grid$w[i], grid$h[i]))
}

.patchworkTicksTooTight <- function(pw) {
    any(vapply(.patchworkLeafPanels(pw), function(pn) {
        isTRUE(attr(pn, "mastroLabels")$tickTooTight)
    }, logical(1)))
}

.syncIfRoomOk <- function(pw, wMm, hMm, applyTheme, hasScatter, res) {
    pm <- if (is.null(res)) c(wMm = wMm, hMm = hMm) else res$minMm
    ok <- .patchworkRoomOk(pm, hasScatter) && isTRUE(applyTheme) &&
        !is.null(res) && length(res$leafPt) > 0L
    if (ok) {
        synced <- .syncPatchMeasured(pw, wMm, hMm, initial = res)
        pw <- synced$plot
        if (!is.null(synced$dims)) {
            pm <- synced$dims$minMm
        }
    }
    list(plot = pw, pm = pm)
}

## Whether a patchwork fits the size `cand`, tried only to suggest a size in
## the error: warnings about a size nobody asked for are not shown.
.patchworkCandFits <- function(plot, sp, applyTheme, cand, hasScatter) {
    spTry <- sp
    spTry$width <- cand[1L]
    spTry$height <- cand[2L]
    attr(spTry, "heightExplicit") <- TRUE
    readyTry <- tryCatch(
        suppressWarnings(.saveReadyPlot(
            plot, spTry, applyTheme, measurePanels = FALSE
        )),
        error = function(e) NULL
    )
    if (is.null(readyTry)) {
        return(FALSE)
    }
    res <- .patchworkPanelDimsPt(readyTry$plot, cand[1L], cand[2L])
    checked <- .syncIfRoomOk(
        readyTry$plot, cand[1L], cand[2L], applyTheme, hasScatter, res
    )
    .patchworkRoomOk(checked$pm, hasScatter) &&
        !.patchworkTicksTooTight(checked$plot)
}

.specFieldDiffers <- function(val, default) {
    !is.null(val) && !is.null(default) && !isTRUE(all.equal(val, default))
}

.formatFigureSpecHint <- function(sp, w, h) {
    preset <- sp$preset %||% "default"
    pRow <- .journalPresetTable()[[preset]]
    parts <- character()
    if (!identical(preset, "default")) {
        parts <- c(parts, sprintf('preset = "%s"', preset))
    }
    parts <- c(parts, sprintf("width = %g", w), sprintf("height = %g", h))
    if (.specFieldDiffers(sp$baseSize, pRow$baseSize)) {
        parts <- c(parts, sprintf("baseSize = %g", sp$baseSize))
    }
    if (.specFieldDiffers(sp$lineWidth, pRow$lineWidth)) {
        parts <- c(parts, sprintf("lineWidth = %g", sp$lineWidth))
    }
    if (.specFieldDiffers(sp$dpi, pRow$dpi)) {
        parts <- c(parts, sprintf("dpi = %g", sp$dpi))
    }
    needStyle <- !is.null(sp$style) && (
        !identical(sp$style, .defaultStyle) ||
            !identical(sp$style, .sessionLook()$style)
    )
    if (needStyle) {
        parts <- c(parts, sprintf('style = "%s"', sp$style))
    }
    sprintf("figureSpec(%s)", paste(parts, collapse = ", "))
}

.suggestPatchworkSize <- function(
    plot, sp, applyTheme, dims, hasScatter, bounds
) {
    cands <- .patchworkSizeCandidates(sp, dims, bounds$maxW, bounds$maxH)
    for (cand in cands) {
        if (.patchworkCandFits(plot, sp, applyTheme, cand, hasScatter)) {
            return(cand)
        }
    }
    NULL
}

.patchworkHasScatter <- function(pw) {
    panels <- .patchworkLeafPanels(pw)
    any(vapply(panels, function(pn) {
        isTRUE(attr(pn, "mastroScatterPlot")) || any(vapply(
            pn$layers,
            function(l) {
                !is.null(l$mastroScatterSpec) || !is.null(l$mastroRightCount)
            },
            logical(1)
        ))
    }, logical(1)))
}

.patchworkRoomOk <- function(pm, hasScatter) {
    minReq <- if (hasScatter) 30 else 8
    all(is.finite(pm)) && pm[["wMm"]] >= minReq && pm[["hMm"]] >= minReq
}

## The relative sizes of a patchwork layout that leave its panels no room: text
## that is not a number, an infinite value, or zeros only.
.unusableLayoutSizes <- function(plot) {
    lay <- plot$patches$layout
    Filter(function(nm) {
        rel <- lay[[nm]]
        if (is.null(rel) || grid::is.unit(rel)) {
            return(FALSE)
        }
        rel <- utils::type.convert(as.character(rel), as.is = TRUE)
        rel <- rel[!is.na(rel)]
        length(rel) > 0L &&
            (!is.numeric(rel) || any(is.infinite(rel)) || all(rel == 0))
    }, c("widths", "heights"))
}

.abortLayoutSizes <- function(plot, sizes) {
    given <- vapply(sizes, function(nm) {
        paste(nm, "=", deparse1(plot$patches$layout[[nm]]))
    }, character(1))
    .mastroAbort(
        c(
            "The relative sizes in the layout leave no room for the panels.",
            "x" = .cliLiteral(paste0("Given: `", given, "`.", collapse = " ")),
            "i" = paste(
                "Give {.arg {sizes}} of {.fn patchwork::plot_layout} as",
                "finite numbers above 0, for example {.code c(2, 1)}."
            )
        ),
        class = "mastro_error_input"
    )
}

.checkPatchworkRoom <- function(plot, ready, sp, applyTheme) {
    if (!.isPatchworkContainer(ready$plot)) {
        return(invisible(ready))
    }
    dims <- .patchworkGridDims(ready$plot)
    res <- .patchworkPanelDimsPt(ready$plot, sp$width, sp$height)
    hasScatter <- .patchworkHasScatter(ready$plot)
    checked <- .syncIfRoomOk(
        ready$plot, sp$width, sp$height, applyTheme, hasScatter, res
    )
    ready$plot <- checked$plot
    if (.patchworkRoomOk(checked$pm, hasScatter) &&
            !.patchworkTicksTooTight(ready$plot)) {
        return(invisible(ready))
    }
    sizes <- .unusableLayoutSizes(ready$plot)
    if (length(sizes) > 0L) {
        .abortLayoutSizes(ready$plot, sizes)
    }
    bounds <- .patchworkSizeBounds(sp)
    sug <- .suggestPatchworkSize(
        plot, sp, applyTheme, dims, hasScatter, bounds
    )
    hint <- if (!is.null(sug)) {
        .cliLiteral(sprintf(
            "Save with a larger size, for example `%s`.",
            .formatFigureSpecHint(sp, sug[1L], sug[2L])
        ))
    } else {
        sprintf(
            paste(
                "No size up to %g x %g mm leaves readable panels;",
                "save the panels separately."
            ),
            bounds$maxW, bounds$maxH
        )
    }
    .mastroAbort(
        c(
            sprintf(
                "Figure size (%.1f x %.1f mm) is too small for %d panels.",
                sp$width, sp$height, dims$n
            ),
            "x" = paste(
                "Titles, legends, and labels leave too little room for",
                "readable plotting panels."
            ),
            "i" = hint
        ),
        class = "mastro_error_input"
    )
}

## Warn when a preset restricts submission file formats (e.g., PLOS: TIFF/EPS).
.warnPresetFormat <- function(sp, fmt) {
    if (!is.null(sp$formats) && !fmt %in% sp$formats) {
        .mastroWarn(
            sprintf(
                paste(
                    "Format \"%s\" is not among the formats accepted by the",
                    "\"%s\" preset (%s)."
                ),
                fmt, sp$preset, paste(sp$formats, collapse = ", ")
            ),
            class = "mastro_warning_assumption"
        )
    }
}

## Normalize a raw PostScript / PDF font token (stripping any 6-letter subset
## prefix and weight/style suffix) into a readable family name.
.cleanEmbeddedFontName <- function(rawName, fallback = "") {
    nm <- sub("^[A-Z]{6}\\+", "", rawName)
    nm <- sub(
        paste0(
            "[-,](BoldItalic|BoldOblique|Regular|Bold|Italic|Oblique|",
            "Medium|Roman|Light|Book|Semibold|SemiBold)$"
        ),
        "", nm
    )
    if (nzchar(fallback) && identical(
        tolower(gsub("\\s+", "", fallback)),
        tolower(gsub("\\s+", "", nm))
    )) {
        return(fallback)
    }
    gsub("([a-z])([A-Z])", "\\1 \\2", nm)
}

.readAsciiText <- function(path) {
    sz <- file.info(path)$size
    if (is.na(sz) || sz <= 0 || sz > 50 * 1024 * 1024) {
        return(NULL)
    }
    rawBytes <- tryCatch(
        readBin(path, "raw", n = as.integer(sz)),
        error = function(e) raw()
    )
    if (length(rawBytes) == 0L) {
        return(NULL)
    }
    keep <- (rawBytes >= as.raw(32L) & rawBytes <= as.raw(126L)) |
        rawBytes == as.raw(10L)
    rawToChar(rawBytes[keep])
}

## Inspect the font family actually embedded/referenced in a written PDF or EPS
## file using base R byte scanning (no external binaries required).
.inspectEmbeddedFont <- function(path, fmt, fallback = "") {
    if (!file.exists(path) || !fmt %in% c("pdf", "eps")) {
        return(NULL)
    }
    txt <- .readAsciiText(path)
    if (is.null(txt)) {
        return(NULL)
    }
    pat <- if (identical(fmt, "pdf")) {
        "/BaseFont\\s*/([A-Za-z0-9+_.,-]+)"
    } else {
        "%%BeginResource:\\s*font\\s+([A-Za-z0-9+_.,-]+)"
    }
    m <- gregexpr(pat, txt, perl = TRUE)[[1L]]
    if (length(m) == 0L || m[1L] < 0L) {
        return(NULL)
    }
    st <- attr(m, "capture.start")[, 1L]
    ln <- attr(m, "capture.length")[, 1L]
    hits <- unique(substring(txt, st, st + ln - 1L))
    fams <- unique(vapply(
        hits, .cleanEmbeddedFontName, character(1), fallback = fallback,
        USE.NAMES = FALSE
    ))
    fams <- fams[nzchar(fams)]
    if (length(fams) == 0L) NULL else paste(fams, collapse = ", ")
}

## Format the verbose export summary naming dimensions, pixel size / dpi for
## raster files, and the resolved (and embedded) font family.
.saveFigureMessage <- function(fmt, sp, wIn, hIn, usedCairo, outAbs) {
    resolvedFont <- .resolveFigureFont()$resolved
    embeddedFont <- .inspectEmbeddedFont(outAbs, fmt, fallback = resolvedFont)
    fontName <- if (!is.null(embeddedFont)) embeddedFont else resolvedFont
    if (fmt %in% c("png", "tiff")) {
        ## The bitmap devices drop the fraction of a pixel.
        wPx <- as.integer(wIn * sp$dpi)
        hPx <- as.integer(hIn * sp$dpi)
        return(sprintf(
            paste(
                "Saved %s figure (%.1f x %.1f mm, %d x %d px at %d dpi,",
                "%.1f pt, font: %s) to \"%s\"."
            ),
            toupper(fmt), sp$width, sp$height, wPx, hPx, sp$dpi,
            sp$baseSize, fontName, outAbs
        ))
    }
    fontTag <- if (fmt %in% c("pdf", "eps") && isTRUE(usedCairo)) {
        sprintf("%s, embedded", fontName)
    } else {
        fontName
    }
    sprintf(
        "Saved %s figure (%.1f x %.1f mm, %.1f pt, font: %s) to \"%s\".",
        toupper(fmt), sp$width, sp$height, sp$baseSize, fontTag, outAbs
    )
}

#' Export a MastroLab figure to journal dimensions and resolution
#'
#' Writes a `ggplot2` or `patchwork` figure at the exact mm width, mm height,
#' pt typography, and dpi stored in a `mastroFigureSpec`. Supports vector
#' output (`"pdf"`, `"svg"`, `"eps"`). Also supports high-resolution raster
#' output (`"png"` and LZW-compressed `"tiff"`).
#'
#' @details
#' The spec gives the sizes; the plot keeps its look. The file takes its
#' width, height, text sizes, line weight and resolution from `spec`. With
#' `applyTheme = TRUE`:
#'
#' - A plot made by a MastroLab plot function keeps the style, palette, and
#'   options it was made with (the style and palette of `spec` are not used).
#'   Every panel gets the spec's text size for each role and its line weight
#'   (times the style's multiplier), and data points, text, and lines scale
#'   from the plot's original spec to `spec`. A `fontSize` or `pointSize`
#'   given in the plot call is kept as given. Legend keys and plot margins
#'   follow the spec's base text size, and text and legends are refitted to
#'   the file size from the generated text (titles wrapped, legend rows; see
#'   `?figureOptions`). Panels composed with `patchwork` are each fitted to
#'   their own part of the file. Combined figures show no feature labels; only
#'   single plots draw them. Nothing else changes: a legend set to
#'   `"none"`, the panel shape and whatever was added with `+` stay (a theme,
#'   a margin or key size, a label, a legend or axis guide, a y scale).
#' - Any other `ggplot2` plot is themed from `spec`: each theme text element
#'   takes the spec's role size, and lines and borders take its line weight.
#'   Geom text that is unset or larger than the base text size is redrawn at
#'   the axis text size; with `style = "prism"`, the `ggprism` theme is
#'   applied first and replaces the plot's theme.
#'
#' `applyTheme = FALSE` draws the plot exactly as it is.
#'
#' Minimum sizes and journal limits are checked on the sizes drawn before the
#' file is written (see `figureSpec()`): text is checked against the preset's
#' limits (a plot's own `fontSize` included), line weight against the preset's
#' minimum (0.5 pt for `"analchem"`, 0.3 pt for `"metabolomics"`, 0.25 pt
#' otherwise), height against the preset's maximum where defined (170 mm for
#' `"nature"`, 222.3 mm for `"plos"`, 232.8 mm for `"analchem"`), `width >= 30`
#' mm, for raster formats `dpi >= 300`, and allowed submission formats
#' (`"tiff"` or `"eps"` for `"plos"`); each violation raises a
#' `mastro_warning_assumption`. All figures are exported in RGB color mode
#' (no CMYK conversion). For pure monochrome line art without shading, ACS
#' (*Analytical Chemistry*) asks for 1200 dpi or vector output. With
#' `verbose = TRUE`, raster exports report pixel dimensions and dpi, and all
#' exports report the resolved font family.
#'
#' Fonts. PDF and EPS are written with the cairo devices
#' (`grDevices::cairo_pdf()`, `grDevices::cairo_ps()`), which embed the fonts.
#' Semi-transparent marks are rasterized by `cairo_ps()` at the spec's `dpi`,
#' because EPS has no transparency. When cairo is unavailable
#' (`capabilities("cairo")` is `FALSE`) or cannot be opened at runtime, PDF
#' and EPS fall back to the base devices with a `mastro_warning_backend`
#' stating that fonts are not embedded and how to embed them, and SVG export
#' stops with a `mastro_error_backend`. On macOS, SVG export and font
#' embedding in PDF and EPS figures require XQuartz
#' (<https://www.xquartz.org>; see <https://cran.r-project.org/bin/macosx/>);
#' without it, `saveFigure()` still writes PDF, EPS, PNG, and TIFF and warns
#' that fonts are not embedded.
#'
#' File writes are staged via a temporary file so a failed draw never leaves a
#' truncated output file or stray temporary artifact. Writing to an existing
#' file preserves its file mode; writing to a symbolic link updates its target
#' without replacing the link.
#'
#' @param plot A `ggplot2::ggplot` (or `patchwork`) object.
#' @param file Destination file path (extension determines format when
#'     `format = NULL`).
#' @param spec A `mastroFigureSpec` object, a journal preset string, or
#'     `NULL` (default) for the session default (`setFigureDefaults()`).
#' @param format Optional explicit format override. Vector formats are `"pdf"`,
#'     `"svg"`, and `"eps"`. Raster formats are `"png"` and `"tiff"`.
#' @param applyTheme Logical scalar (`TRUE` by default): give every panel
#'     the spec's sizes before rendering, keeping a MastroLab plot's style,
#'     palette and options (see Details). `FALSE` draws the plot as it is.
#' @param overwrite Logical scalar (`TRUE` by default): allow overwriting an
#'     existing file.
#' @inheritParams mastroParams
#'
#' @return Normalized output file path (invisibly).
#'
#' @section What it needs:
#' - A `ggplot2::ggplot` object and write access to `dirname(file)`. Uses base
#'   R `grDevices` graphics devices.
#'
#' @references
#' Rougier NP, Droettboom M, Bourne PE (2014) Ten simple rules for better
#' figures. *PLoS Comput Biol* 10(9):e1003833.
#' \doi{10.1371/journal.pcbi.1003833}
#'
#' @family figures
#' @seealso `figureSpec()`, `themeMastro()`, `plotFeature()`, and the website
#'     article `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' p <- plotRSD(ex)
#' out <- tempfile(fileext = ".pdf")
#' saveFigure(p, out, spec = "metabolomics", verbose = FALSE)
saveFigure <- function(
    plot, file, spec = NULL, format = NULL, applyTheme = TRUE,
    overwrite = TRUE, verbose = TRUE
) {
    if (!inherits(plot, "ggplot")) {
        .mastroAbort("`plot` must be a `ggplot2::ggplot` object.")
    }
    if (!.isSingleString(file)) {
        .mastroAbort("`file` must be a single non-empty file path.")
    }
    sp <- .coerceFigureSpec(spec)
    fmt <- .resolveExportFormat(file, format)
    if (file.exists(file) && !isTRUE(overwrite)) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "File \"%s\" already exists (`overwrite = FALSE`).", file
            )),
            class = "mastro_error_input"
        )
    }
    outDir <- dirname(file)
    if (!dir.exists(outDir)) {
        dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
    }
    outAbs <- file.path(
        normalizePath(outDir, mustWork = TRUE), basename(file)
    )
    warnState <- new.env(parent = emptyenv())
    warnState$list <- list()
    fitted <- withCallingHandlers(
        {
            ready <- .saveReadyPlot(plot, sp, applyTheme, measurePanels = FALSE)
            .applyNaturalHeight(plot, ready, sp, applyTheme)
        },
        warning = function(w) {
            warnState$list[[length(warnState$list) + 1L]] <- w
            invokeRestart("muffleWarning")
        }
    )
    ready <- fitted$ready
    sp <- fitted$spec
    ready <- .checkPatchworkRoom(plot, ready, sp, applyTheme)
    for (w in warnState$list) {
        warning(w)
    }
    .warnFigureLegibility(ready$spec, raster = fmt %in% c("png", "tiff"))
    .warnPresetFormat(ready$spec, fmt)
    wIn <- sp$width / 25.4
    hIn <- sp$height / 25.4
    stageFile <- .stageFigurePath(fmt)
    on.exit(if (file.exists(stageFile)) unlink(stageFile), add = TRUE)
    prevDev <- grDevices::dev.cur()
    usedCairo <- .openExportDevice(
        stageFile, fmt, wIn, hIn, ready$spec, displayPath = outAbs
    )
    openedDev <- grDevices::dev.cur()
    if (identical(openedDev, prevDev)) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Could not open the %s graphics device for \"%s\".",
                toupper(fmt), basename(outAbs)
            )),
            class = "mastro_error_backend"
        )
    }
    closed <- FALSE
    on.exit(
        if (!closed) .closeDeviceAndRestore(openedDev, prevDev),
        add = TRUE, after = FALSE
    )
    plot(ready$plot)
    .closeDeviceAndRestore(openedDev, prevDev)
    closed <- TRUE
    .installStagedFigure(stageFile, outAbs, overwrite = overwrite)
    .mastroInform(
        .cliLiteral(
            .saveFigureMessage(fmt, ready$spec, wIn, hIn, usedCairo, outAbs)
        ),
        verbose = verbose
    )
    invisible(normalizePath(outAbs, mustWork = TRUE))
}
