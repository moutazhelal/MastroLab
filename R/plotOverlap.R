#' @include figureHelpers.R
NULL

## Significant-feature overlap across >= 2 stored contrasts: pure-ggplot2
## circle Venn diagram for 2-3 sets, and pure-ggplot2 + patchwork UpSet layout
## for 4+ sets (no extra hard dependencies).

.isContrastTable <- function(mr, nm) {
    if (endsWith(nm, "_VIP")) {
        return(FALSE)
    }
    tbl <- mr[[nm]]
    if (!(is.data.frame(tbl) || methods::is(tbl, "DataFrame"))) {
        return(FALSE)
    }
    if (identical(S4Vectors::metadata(tbl)$verb, "testDetection")) {
        return(FALSE)
    }
    any(c("adjPValue", "pAdj") %in% colnames(tbl))
}

.overlapCheckPValueTables <- function(mr, names) {
    hasP <- vapply(names, function(nm) {
        tbl <- mr[[nm]]
        (is.data.frame(tbl) || methods::is(tbl, "DataFrame")) &&
            any(c("adjPValue", "pAdj") %in% colnames(tbl))
    }, logical(1))
    bad <- names[!hasP]
    if (length(bad) > 0L) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Stored result(s) lack adjusted p-values: %s.",
                .formatExamples(bad)
            )),
            class = "mastro_error_input"
        )
    }
}

.overlapDiscoverTables <- function(x, names) {
    rd <- SummarizedExperiment::rowData(x)
    mr <- if ("mastroResults" %in% colnames(rd)) rd$mastroResults else NULL
    avail <- if (!is.null(mr)) colnames(mr) else character()
    if (!is.null(names)) {
        ok <- is.character(names) && length(names) >= 2L &&
            !anyNA(names) && !anyDuplicated(names)
        if (!ok) {
            .mastroAbort(
                paste(
                    "`names` must name at least two distinct stored",
                    "contrast results."
                ),
                class = "mastro_error_input"
            )
        }
        missing <- setdiff(names, avail)
        if (length(missing) > 0L) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "Stored result(s) not found: %s.",
                    .formatExamples(missing)
                )),
                class = "mastro_error_input"
            )
        }
        .overlapCheckPValueTables(mr, names)
        return(names)
    }
    isStat <- vapply(avail, function(nm) .isContrastTable(mr, nm), logical(1))
    found <- avail[isStat]
    if (length(found) < 2L) {
        .mastroAbort(
            c(
                "plotOverlap() requires at least 2 stored contrast results.",
                "i" = "Run `testContrast()` or `testANOVA()` at least twice."
            ),
            class = "mastro_error_requirement"
        )
    }
    found
}

.overlapSignedEffectCol <- function(tbl, meta, nm) {
    isAnova <- is.list(meta) && identical(meta$verb, "testANOVA")
    cand <- c(
        if (is.list(meta)) meta$effectColumn else NULL,
        "log2FC", "logFC", "log10FC", "lnFC", "logDiff", "logRatioDiff",
        "glogDiff", "vsnDiff", "diffLinear", "diffTransformed",
        "hlShift", "delta", "hodgesLehmann", "estimate"
    )
    hit <- intersect(cand, colnames(tbl))
    if (isAnova || length(hit) == 0L) {
        reason <- if (isAnova) {
            sprintf(
                "Result \"%s\" is an unsigned omnibus `testANOVA()` table.",
                nm
            )
        } else {
            sprintf(
                paste(
                    "Result \"%s\" has no signed effect column for",
                    "`direction = \"same\"`."
                ),
                nm
            )
        }
        .mastroAbort(
            c(
                .cliLiteral(reason),
                "i" = paste(
                    "Use `direction = \"any\"`, or supply signed pairwise",
                    "`testContrast()` tables."
                )
            ),
            class = "mastro_error_input"
        )
    }
    hit[1L]
}

.overlapExtractSets <- function(x, names, alpha, direction) {
    mr <- SummarizedExperiment::rowData(x)$mastroResults
    ids <- rownames(x)
    sets <- list()
    rawHits <- character()
    usedAlphas <- numeric()
    for (nm in names) {
        tbl <- as.data.frame(mr[[nm]])
        meta <- S4Vectors::metadata(mr[[nm]])
        aVal <- if (!is.null(alpha)) {
            alpha
        } else if (!is.null(meta$alpha) && is.finite(meta$alpha)) {
            meta$alpha
        } else {
            0.05
        }
        usedAlphas <- c(usedAlphas, aVal)
        pCol <- if ("adjPValue" %in% colnames(tbl)) "adjPValue" else "pAdj"
        sig <- !is.na(tbl[[pCol]]) & tbl[[pCol]] < aVal
        fHit <- ids[sig]
        rawHits <- c(rawHits, fHit)
        if (identical(direction, "same")) {
            effName <- .overlapSignedEffectCol(tbl, meta, nm)
            if (length(fHit) > 0L) {
                vals <- as.numeric(tbl[[effName]][sig])
                sgn <- ifelse(
                    !is.finite(vals), sprintf("(NA:%s)", nm),
                    ifelse(vals > 0, "(+)", ifelse(vals < 0, "(-)", "(0)"))
                )
                fHit <- paste(fHit, sgn)
            }
        }
        sets[[nm]] <- unique(fHit)
    }
    list(
        sets = sets,
        alphas = unique(usedAlphas),
        uniqueFeatures = unique(rawHits)
    )
}

.overlapRegions <- function(sets) {
    nms <- names(sets)
    allItems <- unique(unlist(sets, use.names = FALSE))
    if (length(allItems) == 0L) {
        return(data.frame(
            region = character(), sets = character(), size = integer(),
            features = character(), mask = character(),
            stringsAsFactors = FALSE
        ))
    }
    mem <- vapply(
        nms, function(nm) allItems %in% sets[[nm]], logical(length(allItems))
    )
    if (is.null(dim(mem))) {
        mem <- matrix(mem, nrow = 1L, dimnames = list(allItems, nms))
    }
    keys <- apply(mem, 1L, function(r) paste(as.integer(r), collapse = ""))
    uKeys <- sort(unique(keys))
    rows <- lapply(uKeys, function(ky) {
        bits <- as.integer(strsplit(ky, "")[[1L]]) == 1L
        hit <- allItems[keys == ky]
        setTxt <- paste(nms[bits], collapse = " & ")
        data.frame(
            region = setTxt, sets = setTxt,
            size = length(hit),
            features = paste(hit, collapse = ", "),
            mask = ky,
            stringsAsFactors = FALSE
        )
    })
    df <- do.call(rbind, rows)
    df[order(-df$size, df$sets), , drop = FALSE]
}

.circlePolygon <- function(cx, cy, r, id, nPts = 120L) {
    ang <- seq(0, 2 * pi, length.out = nPts)
    data.frame(
        x = cx + r * cos(ang),
        y = cy + r * sin(ang),
        set = id,
        stringsAsFactors = FALSE
    )
}

.overlapOneLabel <- function(nm, meta, relabel) {
    if (!is.null(relabel) && nm %in% names(relabel)) {
        return(unname(relabel[[nm]]))
    }
    defNm <- if (!is.null(meta$numerator) && !is.null(meta$denominator)) {
        paste0(meta$numerator, "_vs_", meta$denominator)
    } else {
        ""
    }
    if (identical(nm, defNm) || grepl("_vs_", nm, fixed = TRUE)) {
        return(.formatContrastLabel(nm, meta, relabel))
    }
    .readerLabel(nm, relabel)
}

## Format contrast result names for reader-facing set titles (turning default
## internal names like "S_vs_C" into "S vs C" while preserving custom labels
## and disambiguating any duplicate formatted names with method names).
.overlapDisplayLabels <- function(x, names, relabel = NULL) {
    mr <- SummarizedExperiment::rowData(x)$mastroResults
    metas <- lapply(names, function(nm) S4Vectors::metadata(mr[[nm]]))
    labels <- vapply(
        seq_along(names),
        function(i) .overlapOneLabel(names[i], metas[[i]], relabel),
        character(1)
    )
    for (dup in unique(labels[duplicated(labels)])) {
        idx <- which(labels == dup)
        meths <- vapply(idx, function(i) {
            m <- metas[[i]]$method
            if (.isSingleString(m)) m else names[i]
        }, character(1))
        cand <- sprintf("%s (%s)", dup, meths)
        labels[idx] <- if (anyDuplicated(cand)) {
            sprintf("%s (%s)", dup, names[idx])
        } else {
            cand
        }
    }
    stats::setNames(labels, names)
}

.vennGeometry <- function(nms, setSizes, regDf, dispLabs) {
    k <- length(nms)
    disp <- unname(dispLabs[nms])
    dispN <- sprintf("%s\n(n = %d)", disp, setSizes)
    lookup <- function(maskStr) {
        idx <- match(maskStr, regDf$mask)
        if (is.na(idx)) 0L else regDf$size[idx]
    }
    if (k == 2L) {
        polys <- rbind(
            .circlePolygon(-0.72, 0, 1.25, nms[1L]),
            .circlePolygon(0.72, 0, 1.25, nms[2L])
        )
        counts <- data.frame(
            x = c(-1.24, 0, 1.24),
            y = c(0, 0, 0),
            label = as.character(c(lookup("10"), lookup("11"), lookup("01"))),
            stringsAsFactors = FALSE
        )
        titles <- data.frame(
            x = c(-1.05, 1.05), y = c(1.52, 1.52),
            label = dispN, set = nms, stringsAsFactors = FALSE
        )
        return(list(
            polys = polys, counts = counts, titles = titles,
            xlim = c(-2.35, 2.35), ylim = c(-1.55, 1.98)
        ))
    }
    polys <- rbind(
        .circlePolygon(-0.68, 0.42, 1.22, nms[1L]),
        .circlePolygon(0.68, 0.42, 1.22, nms[2L]),
        .circlePolygon(0, -0.76, 1.22, nms[3L])
    )
    counts <- data.frame(
        x = c(-1.18, 1.18, 0, 0, -0.58, 0.58, 0),
        y = c(0.66, 0.66, -1.26, 0.72, -0.28, -0.28, 0.08),
        label = as.character(c(
            lookup("100"), lookup("010"), lookup("001"),
            lookup("110"), lookup("101"), lookup("011"), lookup("111")
        )),
        stringsAsFactors = FALSE
    )
    titles <- data.frame(
        x = c(-1.35, 1.35, 0), y = c(1.88, 1.88, -2.26),
        label = dispN, set = nms, stringsAsFactors = FALSE
    )
    list(
        polys = polys, counts = counts, titles = titles,
        xlim = c(-2.35, 2.35), ylim = c(-2.58, 2.28)
    )
}

.overlapVennPlot <- function(regDf, sets, heads, fo, dispLabs) {
    nms <- names(sets)
    setSizes <- vapply(sets, length, integer(1))
    cols <- .groupColors(nms, fo$spec$palette, fo$opts$colors)
    geo <- .vennGeometry(nms, setSizes, regDf, dispLabs)
    geo$polys$set <- factor(geo$polys$set, levels = nms)
    useLty <- identical(fo$spec$style, "journal")
    polyAes <- if (useLty) {
        ggplot2::aes(
            x = .data$x, y = .data$y, group = .data$set,
            fill = .data$set, colour = .data$set, linetype = .data$set
        )
    } else {
        ggplot2::aes(
            x = .data$x, y = .data$y, group = .data$set,
            fill = .data$set, colour = .data$set
        )
    }
    lbls <- dispLabs[nms]
    p <- ggplot2::ggplot(regDf) +
        ggplot2::geom_polygon(
            data = geo$polys, polyAes,
            alpha = 0.22, linewidth = fo$sizes$line
        ) +
        ggplot2::geom_text(
            data = geo$counts,
            ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
            size = fo$sizes$text * 1.15, fontface = "bold",
            colour = .reservedColors[["ink"]], inherit.aes = FALSE
        ) +
        ggplot2::geom_text(
            data = geo$titles,
            ggplot2::aes(x = .data$x, y = .data$y, label = .data$label),
            size = fo$sizes$text, fontface = "bold", lineheight = 0.95,
            colour = .reservedColors[["ink"]], inherit.aes = FALSE
        ) +
        .scaleGroupColors(
            cols, aesthetics = c("fill", "colour"), name = "Contrast",
            labels = lbls
        ) +
        ggplot2::scale_x_continuous(breaks = NULL) +
        ggplot2::scale_y_continuous(breaks = NULL) +
        ggplot2::expand_limits(x = geo$xlim, y = geo$ylim) +
        ggplot2::labs(
            title = heads$title, subtitle = heads$subtitle,
            x = NULL, y = NULL
        ) +
        ggplot2::theme(
            axis.line = ggplot2::element_blank(),
            axis.ticks = ggplot2::element_blank(),
            axis.text = ggplot2::element_blank(),
            panel.grid = ggplot2::element_blank()
        )
    if (useLty) {
        ltys <- rep(c("solid", "dashed", "dotted"), length.out = length(nms))
        p <- p + ggplot2::scale_linetype_manual(
            values = stats::setNames(ltys, nms),
            name = "Contrast", labels = lbls
        )
    }
    p
}

.overlapUpsetPlot <- function(regDf, sets, heads, fo, dispLabs) {
    keepCols <- c("region", "sets", "size", "features")
    if (nrow(regDf) == 0L) {
        return(
            ggplot2::ggplot(regDf[, keepCols, drop = FALSE]) +
                ggplot2::annotate(
                    "text", x = 0.5, y = 0.5,
                    label = "No significant features at this threshold",
                    size = fo$sizes$text,
                    colour = .reservedColors[["inkLight"]]
                ) +
                ggplot2::scale_x_continuous(breaks = NULL, limits = c(0, 1)) +
                ggplot2::scale_y_continuous(
                    breaks = c(0, 1), limits = c(0, 1)
                ) +
                ggplot2::labs(
                    title = heads$title, subtitle = heads$subtitle,
                    x = NULL, y = "Shared features"
                )
        )
    }
    nms <- names(sets)
    setSizes <- vapply(sets, length, integer(1))
    cols <- .groupColors(nms, fo$spec$palette, fo$opts$colors)
    topMax <- if (fo$spec$width <= 115) 10L else 16L
    shown <- utils::head(regDf, topMax)
    shown$colIdx <- seq_len(nrow(shown))
    capTxt <- if (nrow(regDf) > nrow(shown)) {
        sprintf(
            "Showing top %d of %d non-empty intersections.",
            nrow(shown), nrow(regDf)
        )
    }
    hasPw <- .hasPatchwork()
    xSc <- if (hasPw) {
        ggplot2::scale_x_continuous(
            breaks = NULL, limits = c(0.4, nrow(shown) + 0.6)
        )
    } else {
        ggplot2::scale_x_continuous(
            breaks = shown$colIdx, labels = shown$region,
            limits = c(0.4, nrow(shown) + 0.6)
        )
    }
    barAes <- ggplot2::aes(x = .data$colIdx, y = .data$size)
    barP <- ggplot2::ggplot(shown[, keepCols, drop = FALSE]) +
        ggplot2::geom_col(
            data = shown, mapping = barAes,
            fill = cols[[1L]], width = 0.65, inherit.aes = FALSE
        ) +
        ggplot2::geom_text(
            data = shown,
            mapping = ggplot2::aes(
                x = .data$colIdx, y = .data$size, label = .data$size
            ),
            vjust = -0.35, size = fo$sizes$text,
            colour = .reservedColors[["ink"]], inherit.aes = FALSE
        ) +
        xSc +
        ggplot2::scale_y_continuous(
            expand = ggplot2::expansion(mult = c(0, 0.18))
        ) +
        ggplot2::labs(x = NULL, y = "Shared features")
    if (!hasPw) {
        return(barP + ggplot2::labs(
            title = heads$title, subtitle = heads$subtitle, caption = capTxt
        ))
    }
    dispY <- vapply(seq_along(nms), function(i) {
        sprintf("%s (%d)", dispLabs[[nms[i]]], setSizes[i])
    }, character(1))
    rowLvls <- rev(dispY)
    dotRows <- lapply(seq_len(nrow(shown)), function(j) {
        bits <- as.integer(strsplit(shown$mask[j], "")[[1L]]) == 1L
        data.frame(
            colIdx = j, setRow = factor(rowLvls, levels = rowLvls),
            active = rev(bits), stringsAsFactors = FALSE
        )
    })
    dots <- do.call(rbind, dotRows)
    segRows <- lapply(seq_len(nrow(shown)), function(j) {
        ys <- which(dots$active[dots$colIdx == j])
        if (length(ys) < 2L) return(NULL)
        data.frame(
            colIdx = j, ymin = rowLvls[min(ys)], ymax = rowLvls[max(ys)],
            stringsAsFactors = FALSE
        )
    })
    segs <- do.call(rbind, Filter(Negate(is.null), segRows))
    matP <- ggplot2::ggplot(
        dots, ggplot2::aes(x = .data$colIdx, y = .data$setRow)
    ) +
        ggplot2::geom_point(
            data = function(d) d[!d$active, , drop = FALSE],
            colour = .reservedColors[["notSignificant"]],
            size = fo$sizes$point * 0.9
        ) +
        if (!is.null(segs) && nrow(segs) > 0L) {
            ggplot2::geom_segment(
                data = segs,
                ggplot2::aes(
                    x = .data$colIdx, xend = .data$colIdx,
                    y = .data$ymin, yend = .data$ymax
                ),
                colour = cols[[1L]], linewidth = fo$sizes$line,
                inherit.aes = FALSE
            )
        }
    matP <- matP +
        ggplot2::geom_point(
            data = function(d) d[d$active, , drop = FALSE],
            colour = cols[[1L]], size = fo$sizes$point * 1.1
        ) +
        ggplot2::scale_x_continuous(
            breaks = NULL, limits = c(0.4, nrow(shown) + 0.6)
        ) +
        ggplot2::scale_y_discrete(drop = FALSE) +
        ggplot2::labs(x = "Intersection", y = NULL) +
        ggplot2::theme(
            axis.line.x = ggplot2::element_blank(),
            axis.ticks.x = ggplot2::element_blank()
        )
    patchwork::wrap_plots(barP, matP, ncol = 1L, heights = c(1.6, 1)) +
        patchwork::plot_annotation(
            title = heads$title, subtitle = heads$subtitle, caption = capTxt
        )
}

#' Overlap of significant features across two or more stored contrasts
#'
#' Visualizes how significant features are shared across two or more stored
#' contrast results in `rowData(x)$mastroResults`. Draws a pure-`ggplot2`
#' Venn diagram for 2 or 3 sets, and an UpSet intersection layout (bar chart
#' plus membership dot matrix) for 4 or more sets.
#'
#' @inheritParams figureOptions
#' @inheritParams mastroParams
#' @param names Optional character vector naming at least two stored contrast
#'     results in `rowData(x)$mastroResults` (`NULL` selects all stored
#'     contrast tables).
#' @param alpha Optional adjusted p-value cutoff (`NULL` uses each result's
#'     stored `alpha`, defaulting to `0.05`).
#' @param direction Character string choosing whether overlapping features may
#'     have any effect sign (`"any"`, default) or must agree in direction
#'     (`"same"`). `"same"` requires signed two-group contrasts (for example
#'     from `testContrast()`); unsigned omnibus `testANOVA()` results and
#'     tables without a signed effect column are rejected.
#'
#' @return A `ggplot2::ggplot` (or `patchwork` for 4+ sets when at least one
#'     feature is significant and `patchwork` is installed) object. For 2-3
#'     sets, empty 4+ sets, or when `patchwork` is unavailable, `plotData()`
#'     returns a data frame with one row per shown non-empty exclusive
#'     intersection and columns `region`, `sets`, `size`, and `features`. For
#'     non-empty 4+ set `patchwork` plots, `plotData()` returns a list with
#'     `panel1` holding those same columns for the top 10 (width <= 115 mm) or
#'     16 (wider) intersections and `panel2` holding the membership matrix.
#'
#' @section What it needs:
#' - A `MastroExperiment` with at least two stored contrast results from
#'   `testContrast()` or `testANOVA()`. Uses `ggplot2` (and `patchwork` in
#'   `Suggests` for 4+ set UpSet layouts).
#'
#' @family statistics
#' @seealso `testContrast()`, `plotVolcano()`, `plotPipelineOverlap()`,
#'     `figureOptions`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     method = "limma", covariates = "batch", name = "limma_res",
#'     verbose = FALSE
#' )
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     method = "welch", name = "welch_res", verbose = FALSE
#' )
#' plotOverlap(ex)
plotOverlap <- function(
    x, names = NULL, alpha = NULL, direction = c("any", "same"),
    title = NULL, subtitle = NULL, caption = NULL, xlab = NULL, ylab = NULL,
    colors = NULL, palette = NULL, style = NULL, legend = NULL,
    fontSize = NULL, pointSize = NULL, pointAlpha = NULL, pointEdge = NULL,
    aspect = NULL, xlim = NULL, ylim = NULL, relabel = NULL, tag = NULL,
    spec = NULL
) {
    fo <- .figureOptions(environment())
    .checkPlotAlpha(alpha)
    dirMode <- .matchFigureChoice(
        if (identical(direction, c("any", "same"))) "any" else direction,
        c("any", "same"), "direction"
    )
    x <- .asMastro(x, requireRecord = FALSE)
    tblNames <- .overlapDiscoverTables(x, names)
    ext <- .overlapExtractSets(x, tblNames, alpha, dirMode)
    regDf <- .overlapRegions(ext$sets)
    totUnion <- length(ext$uniqueFeatures)
    aTxt <- if (length(ext$alphas) == 1L) {
        sprintf("adjusted p < %s", format(ext$alphas))
    } else {
        "stored alpha per contrast"
    }
    dirTxt <- if (identical(dirMode, "same")) " | same direction" else ""
    heads <- list(
        title = sprintf(
            "Significant feature overlap (%d contrasts)", length(tblNames)
        ),
        subtitle = sprintf(
            "%d unique significant features (%s%s)", totUnion, aTxt, dirTxt
        )
    )
    dispLabs <- .overlapDisplayLabels(x, tblNames, fo$opts$relabel)
    isVenn <- length(tblNames) <= 3L
    p <- if (isVenn) {
        out <- .overlapVennPlot(regDf, ext$sets, heads, fo, dispLabs)
        keepCols <- c("region", "sets", "size", "features")
        out$data <- regDf[, keepCols, drop = FALSE]
        out
    } else {
        .overlapUpsetPlot(regDf, ext$sets, heads, fo, dispLabs)
    }
    vennAsp <- if (length(tblNames) == 2L) 0.75 else 1.03
    .finishFigure(p, fo, "contrast", defaults = list(
        aspect = if (isVenn) vennAsp else NULL,
        legend = "none"
    ))
}
