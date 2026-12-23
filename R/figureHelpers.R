#' @include figureOptions.R
NULL

## Helpers shared by the plot families: reference lines, feature and sample
## labels, the colors of a contrast's classes, sample roles and the user's
## colors for classes with colors of their own, the default legend of a
## single class, text on colored tiles and color bars. Every plot file
## includes this one, so it is collated before them.

## Reference lines drawn on the data (thresholds, zero lines, a median):
## dashed, in the light ink, at the spec's line weight, the same in every
## style. `read = TRUE` draws the one line a plot is read against (the
## uniform null of a p-value histogram, the margin of a selection rule) in
## the dark ink at the style's data-line weight.
.referenceLines <- function(
    fo, h = NULL, v = NULL, linetype = "dashed", read = FALSE
) {
    common <- list(
        linetype = linetype,
        colour = .reservedColors[[if (read) "ink" else "inkLight"]],
        linewidth = if (read) {
            fo$sizes$line
        } else {
            fo$spec$lineWidth / ggplot2::.pt
        }
    )
    list(
        if (!is.null(h)) {
            do.call(ggplot2::geom_hline, c(list(yintercept = h), common))
        },
        if (!is.null(v)) {
            do.call(ggplot2::geom_vline, c(list(xintercept = v), common))
        }
    )
}

## Where the names of a plot that is read from x = 0 outwards (a volcano)
## start, in the styles whose names keep clear of the points: 0.4 of the
## widest effect of the plot (`most`) toward the middle from their point
## (`x`), reading outwards from there. Where a name of one side would
## then reach across the middle (its width `wide`, in the units of x),
## the names of that side stand in a column against the middle instead,
## 3% of the widest effect from x = 0, so that the names of the two
## sides never run into each other. Returns the nudge of each name and
## the side it is aligned on.
.inwardStarts <- function(x, wide, most = max(abs(x), na.rm = TRUE)) {
    reach <- 0.4 * most
    crosses <- abs(x) - reach - wide < 0
    column <- (x < 0 & any(crosses[x < 0])) | (x > 0 & any(crosses[x > 0]))
    data.frame(
        nudge = ifelse(column, -x + sign(x) * 0.03 * most, -sign(x) * reach),
        hjust = ifelse(xor(column, x < 0), 0, 1)
    )
}

## Highest point inside the horizontal strip of one side's inward column,
## plus vertical clearance, or NA when that side's stacked labels will not
## fit between that floor and `yCeil`.
.sideColumnFloor <- function(ii, lx, wide, st, x, y, padX, padY, tall, yCeil) {
    if (length(ii) == 0L) {
        return(-Inf)
    }
    xAt <- lx[ii] + st$nudge[ii]
    x0 <- min(ifelse(st$hjust[ii] == 0, xAt, xAt - wide[ii]))
    x1 <- max(ifelse(st$hjust[ii] == 0, xAt + wide[ii], xAt))
    inStrip <- x >= x0 - padX & x <= x1 + padX
    fl <- if (any(inStrip)) max(y[inStrip], na.rm = TRUE) + padY else -Inf
    if (length(ii) * tall * 1.1 > yCeil - fl) NA_real_ else fl
}

## Inward volcano label placement for the house styles: checks whether each
## side's inward column fits without overlap above every point inside its
## horizontal strip. When it does, attaches `yLow` so ggrepel never pushes a
## column label down onto lower points; otherwise returns a V-split 2D
## fallback (high labels start inward, low labels start outward into the open
## corners).
.inwardPlacement <- function(fo, df, xy, ids, yTop, rise) {
    x <- df[[xy[1L]]]
    y <- df[[xy[2L]]]
    lx <- df[ids, xy[1L]]
    ly <- df[ids, xy[2L]]
    chrome <- (if (rise == 0) 4.5 else 3.0) * fo$spec$baseSize
    small <- min(fo$spec$width, fo$spec$height)
    panelPt <- max(small - chrome, 0.35 * small) * 72.27 / 25.4
    size <- fo$sizes$text * ggplot2::.pt
    bold <- identical(fo$sizes$face, "bold")
    rx <- .drawnAxisRange(x, fo$opts$xlim)
    ry <- .drawnAxisRange(y, fo$opts$ylim)
    xSpan <- diff(rx)
    ySpan <- diff(ry)
    wide <- .textWidthPt(ids, size, bold) / panelPt * xSpan
    tall <- 1.65 * size / panelPt * ySpan
    most <- max(abs(x), na.rm = TRUE)
    st <- .inwardStarts(lx, wide, most)
    yCeil <- if (is.null(yTop)) {
        ry[2L]
    } else {
        yTop + rise * diff(range(y[is.finite(y)]))
    }
    padX <- 0.03 * xSpan
    padY <- 0.035 * ySpan + 0.55 * tall
    flLeft <- .sideColumnFloor(
        which(lx < 0), lx, wide, st, x, y, padX, padY, tall, yCeil
    )
    flRight <- .sideColumnFloor(
        which(lx >= 0), lx, wide, st, x, y, padX, padY, tall, yCeil
    )
    if (!is.na(flLeft) && !is.na(flRight)) {
        yLow <- max(flLeft, flRight)
        if (is.finite(yLow)) {
            attr(st, "yLow") <- yLow
        }
        return(st)
    }
    topRef <- if (is.null(yTop)) max(y, na.rm = TRUE) else yTop
    isHigh <- ly > 0.5 * topRef
    out <- data.frame(
        nudge = ifelse(isHigh, -1, 1) * sign(lx) * 0.25 * most,
        nudgeY = ifelse(isHigh, 0, -0.05 * topRef)
    )
    attr(out, "free") <- TRUE
    out
}

## Scatter-plot feature labels (`plotVolcano`, `plotRobustnessVolcano`,
## `plotSPlot`, `plotLoadings`): names at the points when all requested names
## fit without overlap; otherwise bold numbers with a white halo placed by
## `ggrepel` (or plain-text numbers without `ggrepel`) and a matching
## numbered key below the panel.

.scatterLabelCap <- function(nReq, cellWmm, panelMinMm = Inf) {
    cap <- if (cellWmm < 52) {
        4L
    } else if (cellWmm < 65) {
        5L
    } else if (cellWmm < 80) {
        6L
    } else if (cellWmm < 120) {
        12L
    } else {
        20L
    }
    if (is.finite(panelMinMm)) {
        pCap <- if (panelMinMm < 24) {
            2L
        } else if (panelMinMm < 28) {
            3L
        } else if (panelMinMm < 36) {
            4L
        } else if (panelMinMm < 44) {
            5L
        } else {
            cap
        }
        cap <- min(cap, pCap)
    }
    min(as.integer(nReq), cap)
}

.scatterFiniteRange <- function(vals, lim = NULL, extra = NULL) {
    if (!is.null(lim) && length(lim) == 2L && all(is.finite(lim))) {
        return(range(lim))
    }
    fin <- c(vals, extra)
    fin <- fin[is.finite(fin)]
    if (length(fin) == 0L) {
        return(c(0, 1))
    }
    r <- range(fin)
    if (diff(r) <= 0) r + c(-0.5, 0.5) else r
}

.scatterIntersectRange <- function(dataR, lim) {
    if (is.null(lim) || length(lim) != 2L) {
        return(dataR)
    }
    lo <- if (is.na(lim[1L])) {
        dataR[1L]
    } else {
        max(dataR[1L], min(lim, na.rm = TRUE))
    }
    hi <- if (is.na(lim[2L])) {
        dataR[2L]
    } else {
        min(dataR[2L], max(lim, na.rm = TRUE))
    }
    if (!is.finite(lo) || !is.finite(hi) || lo > hi) {
        return(NULL)
    }
    c(lo, hi)
}

.scatterLineObs <- function(coords, checkLim, seqLim, spanMm, vertical = TRUE) {
    fin <- coords[is.finite(coords)]
    fin <- fin[fin >= checkLim[1L] & fin <= checkLim[2L]]
    if (length(fin) == 0L) {
        return(list())
    }
    nPts <- max(24L, min(180L, as.integer(round(max(spanMm, 15) / 0.6))))
    seqVals <- seq(seqLim[1L], seqLim[2L], length.out = nPts)
    lapply(fin, function(val) {
        data.frame(
            x = if (vertical) rep(val, nPts) else seqVals,
            y = if (vertical) seqVals else rep(val, nPts),
            feature = "", labelText = "", stringsAsFactors = FALSE
        )
    })
}

.scatterRefObstacles <- function(vLines, hLines, xr, yr, wMm, hMm) {
    if (is.null(xr) || is.null(yr)) {
        return(list())
    }
    c(
        .scatterLineObs(vLines, xr, yr, hMm, vertical = TRUE),
        .scatterLineObs(hLines, yr, xr, wMm, vertical = FALSE)
    )
}

.scatterUnlabeledObstacles <- function(df, xy, labIdx, xr, yr, wMm, hMm) {
    if (is.null(xr) || is.null(yr)) {
        return(NULL)
    }
    restIdx <- setdiff(seq_len(nrow(df)), labIdx)
    rx <- as.numeric(df[[xy[1L]]][restIdx])
    ry <- as.numeric(df[[xy[2L]]][restIdx])
    ok <- is.finite(rx) & is.finite(ry) &
        rx >= xr[1L] & rx <= xr[2L] & ry >= yr[1L] & ry <= yr[2L]
    if (!any(ok)) {
        return(NULL)
    }
    rx <- rx[ok]
    ry <- ry[ok]
    xSpan <- max(diff(xr), 1e-12)
    ySpan <- max(diff(yr), 1e-12)
    gx <- round((rx - xr[1L]) / xSpan * max(wMm, 15))
    gy <- round((ry - yr[1L]) / ySpan * max(hMm, 15))
    keep <- !duplicated(paste(gx, gy))
    data.frame(
        x = rx[keep], y = ry[keep], feature = "", labelText = "",
        stringsAsFactors = FALSE
    )
}

.scatterObstacles <- function(
    df, xy, keptIds, labelTexts, vLines, hLines, wMm, hMm,
    xlim = NULL, ylim = NULL, xExtra = NULL, includeUnlabeled = TRUE
) {
    xCol <- xy[1L]
    yCol <- xy[2L]
    dataXr <- .scatterFiniteRange(df[[xCol]], NULL, xExtra)
    dataYr <- .scatterFiniteRange(df[[yCol]], NULL)
    xr <- .scatterIntersectRange(dataXr, xlim)
    yr <- .scatterIntersectRange(dataYr, ylim)
    labIdx <- match(keptIds, rownames(df))
    labIdx <- labIdx[!is.na(labIdx)]
    labDf <- data.frame(
        x = as.numeric(df[[xCol]][labIdx]),
        y = as.numeric(df[[yCol]][labIdx]),
        feature = as.character(rownames(df)[labIdx]),
        labelText = as.character(labelTexts[seq_along(labIdx)]),
        stringsAsFactors = FALSE
    )
    labDf <- labDf[is.finite(labDf$x) & is.finite(labDf$y), , drop = FALSE]
    obsList <- list(labDf)
    if (isTRUE(includeUnlabeled)) {
        uObs <- .scatterUnlabeledObstacles(df, xy, labIdx, xr, yr, wMm, hMm)
        if (!is.null(uObs)) {
            obsList[[2L]] <- uObs
        }
    }
    refObs <- .scatterRefObstacles(vLines, hLines, xr, yr, wMm, hMm)
    obsList <- c(obsList, refObs)
    out <- do.call(rbind, obsList)
    names(out)[1L:2L] <- xy
    if ("log2FC" %in% names(df) && !"log2FC" %in% xy) {
        out$log2FC <- NA_real_
        hasLab <- nzchar(out$feature)
        out$log2FC[hasLab] <- as.numeric(
            df$log2FC[match(out$feature[hasLab], rownames(df))]
        )
    }
    rownames(out) <- NULL
    out
}

.scatterInwardSetup <- function(fo, df, xy, ids, nLab, nObs, yTop, rise) {
    top <- if (is.null(yTop)) NA_real_ else yTop
    st <- .inwardPlacement(fo, df, xy, ids, yTop, rise)
    if (isTRUE(attr(st, "free")) || !any(st$nudge != 0)) {
        return(list(aside = list(), yLow = NA_real_, top = top))
    }
    aside <- list(
        nudge_x = c(st$nudge[seq_len(nLab)], numeric(nObs)),
        hjust = c(st$hjust[seq_len(nLab)], rep(0.5, nObs)),
        direction = "y"
    )
    yFin <- df[[xy[2L]]]
    yFin <- yFin[is.finite(yFin)]
    if (!is.null(yTop) && length(yFin) > 0L) {
        top <- yTop + rise * diff(range(yFin))
    }
    yLow <- attr(st, "yLow") %||% NA_real_
    list(aside = aside, yLow = yLow, top = top)
}

.scatterNameLayer <- function(
    df, xy, ids, fo, vLines, hLines, yTop, wMm, hMm,
    inward = FALSE, rise = 0.16, xExtra = NULL, halo = FALSE,
    xlim = NULL, ylim = NULL
) {
    useV <- if (isTRUE(halo)) numeric() else vLines
    useH <- if (isTRUE(halo)) numeric() else hLines
    obs <- .scatterObstacles(
        df, xy, ids, ids, useV, useH, wMm, hMm,
        xlim = xlim %||% fo$opts$xlim, ylim = ylim %||% fo$opts$ylim,
        xExtra = xExtra
    )
    nLab <- sum(nzchar(obs$labelText))
    nObs <- nrow(obs) - nLab
    gs <- fo$sizes
    inw <- if (isTRUE(inward) && !isTRUE(halo) && .labelsKeepClear(fo)) {
        .scatterInwardSetup(fo, df, xy, ids, nLab, nObs, yTop, rise)
    } else {
        list(
            aside = list(), yLow = NA_real_,
            top = if (is.null(yTop)) NA_real_ else yTop
        )
    }
    inwCol <- length(inw$aside) > 0L
    bp <- if (inwCol && fo$spec$width >= 110) 0.18 else 0.25
    haloArgs <- if (isTRUE(halo)) {
        list(bg.color = "white", bg.r = 0.14)
    } else {
        list()
    }
    do.call(ggrepel::geom_text_repel, c(inw$aside, haloArgs, list(
        mapping = ggplot2::aes(
            x = .data[[xy[1L]]], y = .data[[xy[2L]]],
            label = .data$labelText
        ),
        data = obs, inherit.aes = FALSE, show.legend = FALSE,
        size = gs$text, fontface = gs$face,
        colour = .reservedColors[["ink"]],
        ylim = c(inw$yLow, inw$top),
        min.segment.length = 0,
        segment.colour = .reservedColors[["inkLight"]],
        segment.size = gs$line / 2,
        box.padding = bp,
        point.padding = 0.22,
        force = if (inwCol) 6 else 3,
        force_pull = 0.4,
        max.overlaps = Inf, max.time = 0.8, max.iter = 20000L, seed = 1L
    )))
}

.scatterNumberSize <- function(fo, cellWmm, wMm = cellWmm) {
    cap <- if (wMm < 55) {
        1.95
    } else if (cellWmm >= 120) {
        2.7
    } else {
        2.15
    }
    max(fo$spec$minSize / ggplot2::.pt, min(fo$sizes$text, cap))
}

.scatterEmptyLayer <- function(df, xy) {
    empty <- data.frame(
        x = numeric(), y = numeric(), feature = character(),
        labelText = character(), stringsAsFactors = FALSE
    )
    names(empty)[1L:2L] <- xy
    ggplot2::geom_text(
        mapping = ggplot2::aes(
            x = .data[[xy[1L]]], y = .data[[xy[2L]]],
            label = .data$labelText
        ),
        data = empty, inherit.aes = FALSE, show.legend = FALSE
    )
}

.scatterPlainCandidates <- function(xi, yi, wIn, hIn) {
    dx <- if (xi >= wIn / 2) c(1.35, -0.35) else c(-0.35, 1.35)
    dy <- if (yi >= hIn / 2) c(1.40, -0.40) else c(-0.40, 1.40)
    cbind(
        hj = c(dx[1L], 0.5, dx[1L], dx[2L], 0.5, dx[2L], dx[1L], dx[2L]),
        vj = c(0.5, dy[1L], dy[1L], 0.5, dy[2L], dy[1L], dy[2L], dy[2L])
    )
}

.scatterPlainInside <- function(bx, wIn, yCeilIn, pad) {
    bx[1L] >= pad && bx[2L] <= wIn - pad &&
        bx[3L] >= pad && bx[4L] <= yCeilIn - pad
}

.scatterPlainHitsPts <- function(bx, ptsX, ptsY, pRad = 0.025) {
    if (length(ptsX) == 0L) {
        return(FALSE)
    }
    any(
        ptsX >= bx[1L] - pRad & ptsX <= bx[2L] + pRad &
            ptsY >= bx[3L] - pRad & ptsY <= bx[4L] + pRad
    )
}

.scatterPlainBoxOk <- function(
    bx, placed, ptsX, ptsY, wIn, yCeilIn, pad
) {
    if (!.scatterPlainInside(bx, wIn, yCeilIn, pad)) {
        return(FALSE)
    }
    if (nrow(placed) > 0L) {
        hitBox <- placed[, 1L] < bx[2L] + pad & bx[1L] < placed[, 2L] + pad &
            placed[, 3L] < bx[4L] + pad & bx[3L] < placed[, 4L] + pad
        if (any(hitBox)) {
            return(FALSE)
        }
    }
    !.scatterPlainHitsPts(bx, ptsX, ptsY)
}

.scatterPlainRange <- function(vals, lim, expand, extra = NULL) {
    r <- .scatterFiniteRange(vals, lim, extra)
    if (!is.null(lim) && length(lim) == 2L && all(is.finite(lim))) {
        ex <- c(0.05, 0.05)
    } else {
        ex <- if (is.numeric(expand) && length(expand) == 2L) expand else
            c(0.05, 0.05)
    }
    sp <- max(diff(r), 1e-12)
    c(r[1L] - ex[1L] * sp, r[2L] + ex[2L] * sp)
}

.scatterPlainPickOne <- function(
    xi, yi, bw, bh, placed, ptsX, ptsY, wIn, yCeilIn, pad
) {
    cands <- .scatterPlainCandidates(xi, yi, wIn, yCeilIn)
    for (r in seq_len(nrow(cands))) {
        hj <- cands[r, 1L]
        vj <- cands[r, 2L]
        bx <- c(xi - hj * bw, xi + (1 - hj) * bw,
                yi - vj * bh, yi + (1 - vj) * bh)
        if (.scatterPlainBoxOk(bx, placed, ptsX, ptsY, wIn, yCeilIn, pad)) {
            return(c(bx, hj, vj))
        }
    }
    NULL
}

.scatterPlainGreedy <- function(xIn, yIn, fsPt, wIn, yCeilIn) {
    bh <- (fsPt * 1.25 + 1.5) / 72.27
    pad <- 0.020
    placed <- matrix(numeric(), nrow = 0L, ncol = 4L)
    accIdx <- integer()
    accHj <- numeric()
    accVj <- numeric()
    for (i in seq_along(xIn)) {
        if (nrow(placed) > 0L && any(
            xIn[i] >= placed[, 1L] - 0.025 & xIn[i] <= placed[, 2L] + 0.025 &
                yIn[i] >= placed[, 3L] - 0.025 & yIn[i] <= placed[, 4L] + 0.025
        )) {
            next
        }
        lbl <- as.character(length(accIdx) + 1L)
        bw <- (.textWidthPt(lbl, fsPt, bold = TRUE) + 2.5) / 72.27
        chosen <- .scatterPlainPickOne(
            xIn[i], yIn[i], bw, bh, placed,
            xIn[accIdx], yIn[accIdx], wIn, yCeilIn, pad
        )
        if (!is.null(chosen)) {
            placed <- rbind(placed, chosen[1L:4L])
            accIdx <- c(accIdx, i)
            accHj <- c(accHj, chosen[5L])
            accVj <- c(accVj, chosen[6L])
        }
    }
    list(idx = accIdx, hj = accHj, vj = accVj)
}

.scatterPlainNumberPlacement <- function(
    df, xy, keptIds, fo, numSize, wMm, hMm, yTop,
    xExpand, yExpand, xlim, ylim, xExtra
) {
    idx <- match(keptIds, rownames(df))
    idx <- idx[!is.na(idx)]
    px <- as.numeric(df[[xy[1L]]][idx])
    py <- as.numeric(df[[xy[2L]]][idx])
    fin <- is.finite(px) & is.finite(py)
    idx <- idx[fin]
    px <- px[fin]
    py <- py[fin]
    if (length(idx) == 0L) {
        return(list(layer = .scatterEmptyLayer(df, xy), keptIds = character()))
    }
    xr <- .scatterPlainRange(df[[xy[1L]]], xlim, xExpand, xExtra)
    yr <- .scatterPlainRange(df[[xy[2L]]], ylim, yExpand)
    wIn <- max(wMm / 25.4, 0.4)
    hIn <- max(hMm / 25.4, 0.4)
    xIn <- (px - xr[1L]) / max(diff(xr), 1e-12) * wIn
    yIn <- (py - yr[1L]) / max(diff(yr), 1e-12) * hIn
    yCeilIn <- if (is.null(yTop) || !is.finite(yTop)) {
        hIn
    } else {
        min(hIn, (yTop - yr[1L]) / max(diff(yr), 1e-12) * hIn)
    }
    res <- .scatterPlainGreedy(xIn, yIn, numSize * ggplot2::.pt, wIn, yCeilIn)
    if (length(res$idx) == 0L) {
        return(list(layer = .scatterEmptyLayer(df, xy), keptIds = character()))
    }
    outIds <- as.character(rownames(df)[idx[res$idx]])
    lblDf <- data.frame(
        x = px[res$idx], y = py[res$idx],
        feature = outIds, labelText = as.character(seq_along(outIds)),
        stringsAsFactors = FALSE
    )
    names(lblDf)[1L:2L] <- xy
    lay <- ggplot2::geom_text(
        mapping = ggplot2::aes(
            x = .data[[xy[1L]]], y = .data[[xy[2L]]],
            label = .data$labelText
        ),
        data = lblDf, inherit.aes = FALSE, show.legend = FALSE,
        size = numSize, fontface = "bold",
        colour = .reservedColors[["ink"]],
        hjust = res$hj, vjust = res$vj, check_overlap = FALSE
    )
    list(layer = lay, keptIds = outIds)
}

.scatterRefNudge <- function(obs, xy, df, vLines, hLines, xlim, ylim, xExtra) {
    n <- nrow(obs)
    nx <- numeric(n)
    ny <- numeric(n)
    lab <- which(nzchar(obs$labelText))
    if (length(lab) == 0L) {
        return(list(nx = nx, ny = ny))
    }
    xr <- .scatterFiniteRange(df[[xy[1L]]], xlim, xExtra)
    yr <- .scatterFiniteRange(df[[xy[2L]]], ylim)
    xSpan <- max(diff(xr), 1e-12)
    ySpan <- max(diff(yr), 1e-12)
    vFin <- vLines[is.finite(vLines)]
    hFin <- hLines[is.finite(hLines)]
    for (i in lab) {
        xi <- obs[[xy[1L]]][i]
        yi <- obs[[xy[2L]]][i]
        if (length(vFin) > 0L) {
            dv <- xi - vFin
            nearV <- which.min(abs(dv))
            if (abs(dv[nearV]) < 0.025 * xSpan) {
                dir <- if (dv[nearV] < 0) -1 else 1
                nx[i] <- dir * 0.055 * xSpan
            }
        }
        if (length(hFin) > 0L) {
            dh <- yi - hFin
            nearH <- which.min(abs(dh))
            if (abs(dh[nearH]) < 0.025 * ySpan) {
                dir <- if (dh[nearH] < 0) -1 else 1
                ny[i] <- dir * 0.055 * ySpan
            }
        }
    }
    list(nx = nx, ny = ny)
}

.scatterNumberLayer <- function(
    df, xy, keptIds, fo, vLines, hLines, yTop, wMm, hMm, cellWmm,
    xExtra = NULL, xExpand = c(0.05, 0.05), yExpand = c(0.05, 0.05),
    xlim = NULL, ylim = NULL
) {
    if (length(keptIds) == 0L) {
        return(list(layer = .scatterEmptyLayer(df, xy), keptIds = character()))
    }
    numSize <- .scatterNumberSize(fo, cellWmm, wMm)
    useXlim <- xlim %||% fo$opts$xlim
    useYlim <- ylim %||% fo$opts$ylim
    if (!.hasGgrepel()) {
        return(.scatterPlainNumberPlacement(
            df, xy, keptIds, fo, numSize, wMm, hMm, yTop,
            xExpand, yExpand, useXlim, useYlim, xExtra
        ))
    }
    nums <- as.character(seq_along(keptIds))
    tiny <- wMm < 42
    obs <- .scatterObstacles(
        df, xy, keptIds, nums, vLines, hLines, wMm, hMm,
        xlim = useXlim, ylim = useYlim, xExtra = xExtra,
        includeUnlabeled = !tiny
    )
    nd <- .scatterRefNudge(
        obs, xy, df, vLines, hLines, useXlim, useYlim, xExtra
    )
    nudgeArgs <- if (any(nd$nx != 0) || any(nd$ny != 0)) {
        list(nudge_x = nd$nx, nudge_y = nd$ny)
    } else {
        list()
    }
    top <- if (is.null(yTop)) NA_real_ else yTop
    bp <- if (tiny) 0.26 else 0.32
    lay <- do.call(ggrepel::geom_text_repel, c(nudgeArgs, list(
        mapping = ggplot2::aes(
            x = .data[[xy[1L]]], y = .data[[xy[2L]]],
            label = .data$labelText
        ),
        data = obs, inherit.aes = FALSE, show.legend = FALSE,
        size = numSize, fontface = "bold",
        colour = .reservedColors[["ink"]],
        bg.color = "white", bg.r = 0.18,
        ylim = c(NA_real_, top),
        min.segment.length = 0,
        segment.size = max(fo$sizes$line / 2, 0.25),
        segment.colour = .reservedColors[["inkLight"]],
        box.padding = bp,
        point.padding = if (tiny) 0.22 else 0.30,
        force = 5,
        force_pull = if (tiny) 0.02 else 0.25,
        max.overlaps = Inf, max.time = 1.5,
        max.iter = 40000L, seed = 1L
    )))
    list(layer = lay, keptIds = keptIds)
}

.probeClipAxis <- function(p, q, t0, t1) {
    if (abs(p) < 1e-12) {
        return(if (q < 0) NULL else c(t0, t1))
    }
    r <- q / p
    if (p < 0) {
        if (r > t1) NULL else c(max(t0, r), t1)
    } else {
        if (r < t0) NULL else c(t0, min(t1, r))
    }
}

.probeSegHitsBox <- function(ax, ay, bx, by, x0, x1, y0, y1) {
    if (!all(is.finite(c(ax, ay, bx, by, x0, x1, y0, y1))) ||
            x0 >= x1 || y0 >= y1) {
        return(FALSE)
    }
    dx <- bx - ax
    dy <- by - ay
    pv <- c(-dx, dx, -dy, dy)
    qv <- c(ax - x0, x1 - ax, ay - y0, y1 - ay)
    rng <- c(0, 1)
    for (k in seq_len(4L)) {
        rng <- .probeClipAxis(pv[k], qv[k], rng[1L], rng[2L])
        if (is.null(rng)) {
            return(FALSE)
        }
    }
    rng[1L] <= rng[2L]
}

.probeCollectNodes <- function(gc) {
    walk <- function(x, path = character()) {
        nm <- attr(x, "name")
        if (!is.null(nm)) path <- c(path, nm)
        if (inherits(x, "GridGrobCoords")) {
            return(list(list(path = paste(path, collapse = "/"), coords = x)))
        }
        unlist(lapply(x, walk, path = path), recursive = FALSE)
    }
    walk(gc)
}

.probeLabelsOverlap <- function(lblDf, tol) {
    nL <- nrow(lblDf)
    if (nL < 2L) {
        return(FALSE)
    }
    for (i in seq_len(nL - 1L)) {
        j <- seq.int(i + 1L, nL)
        hit <- lblDf$x0[i] < lblDf$x1[j] - tol &
            lblDf$x0[j] < lblDf$x1[i] - tol &
            lblDf$y0[i] < lblDf$y1[j] - tol &
            lblDf$y0[j] < lblDf$y1[i] - tol
        if (any(hit)) {
            return(TRUE)
        }
    }
    FALSE
}

.probeLabelsHitPoints <- function(lblDf, ptDf, tol) {
    if (is.null(ptDf) || nrow(ptDf) == 0L) {
        return(FALSE)
    }
    rx <- 0.30 * (ptDf$x1 - ptDf$x0)
    ry <- 0.30 * (ptDf$y1 - ptDf$y0)
    px0 <- ptDf$x0 + rx
    px1 <- ptDf$x1 - rx
    py0 <- ptDf$y0 + ry
    py1 <- ptDf$y1 - ry
    for (i in seq_len(nrow(lblDf))) {
        hit <- px0 < lblDf$x1[i] - tol & lblDf$x0[i] < px1 - tol &
            py0 < lblDf$y1[i] - tol & lblDf$y0[i] < py1 - tol
        if (any(hit)) {
            return(TRUE)
        }
    }
    FALSE
}

.probeLeadersCrossLabels <- function(lblDf, oNodes, tol) {
    segNodes <- Filter(
        function(n) grepl("/segmentrepelgrob[0-9]+/segment$", n$path), oNodes
    )
    for (sn in segNodes) {
        sIdx <- sub("^.*/segmentrepelgrob([0-9]+)/segment$", "\\1", sn$path)
        others <- lblDf[lblDf$idx != sIdx, , drop = FALSE]
        pl <- sn$coords[[1L]]
        nPts <- length(pl$x)
        if (nPts < 2L || nrow(others) == 0L) {
            next
        }
        for (j in seq_len(nrow(others))) {
            if (.probeSegHitsBox(
                pl$x[1L], pl$y[1L], pl$x[nPts], pl$y[nPts],
                others$x0[j] + tol, others$x1[j] - tol,
                others$y0[j] + tol, others$y1[j] - tol
            )) {
                return(TRUE)
            }
        }
    }
    FALSE
}

.probeOneRefHitsLabels <- function(coords, lblDf, tol) {
    for (pl in coords) {
        nPts <- length(pl$x)
        if (nPts < 2L) {
            next
        }
        for (j in seq_len(nrow(lblDf))) {
            if (.probeSegHitsBox(
                pl$x[1L], pl$y[1L], pl$x[nPts], pl$y[nPts],
                lblDf$x0[j] + tol, lblDf$x1[j] - tol,
                lblDf$y0[j] + tol, lblDf$y1[j] - tol
            )) {
                return(TRUE)
            }
        }
    }
    FALSE
}

.probeRefsCrossLabels <- function(lblDf, oNodes, tol) {
    rxRef <- paste0(
        "/panel-[0-9]+\\.gTree\\.[0-9]+/",
        "GRID\\.(segments|polyline)\\.[0-9]+$"
    )
    refNodes <- Filter(function(n) grepl(rxRef, n$path), oNodes)
    for (rn in refNodes) {
        if (length(rn$coords) <= 6L &&
                .probeOneRefHitsLabels(rn$coords, lblDf, tol)) {
            return(TRUE)
        }
    }
    FALSE
}

.probeLabelBoxes <- function(repNodes) {
    do.call(rbind, lapply(repNodes, function(n) {
        pl <- n$coords[[1L]]
        data.frame(
            idx = sub("^.*/textrepelgrob([0-9]+)$", "\\1", n$path),
            x0 = min(pl$x), x1 = max(pl$x),
            y0 = min(pl$y), y1 = max(pl$y), stringsAsFactors = FALSE
        )
    }))
}

.probePointBoxes <- function(cNodes) {
    ptNodes <- Filter(
        function(n) grepl("/geom_point\\.points\\.", n$path), cNodes
    )
    if (length(ptNodes) == 0L) {
        return(NULL)
    }
    do.call(rbind, lapply(ptNodes, function(n) {
        do.call(rbind, lapply(n$coords, function(pl) {
            data.frame(
                x0 = min(pl$x), x1 = max(pl$x),
                y0 = min(pl$y), y1 = max(pl$y)
            )
        }))
    }))
}

.probeClosedConflict <- function(lblDf, ptDf, wIn, hIn, tol = 0.005) {
    outOfPanel <- any(
        lblDf$x0 < -tol | lblDf$x1 > wIn + tol |
            lblDf$y0 < -tol | lblDf$y1 > hIn + tol
    )
    outOfPanel ||
        .probeLabelsOverlap(lblDf, tol) ||
        .probeLabelsHitPoints(lblDf, ptDf, tol)
}

## Closes a device and returns to the previous one. A device that could not
## write its file is found by the check of that file, which stops with the
## package's own error.
.closeDeviceAndRestore <- function(devId, prevDev) {
    if (devId %in% grDevices::dev.list()) {
        suppressWarnings(grDevices::dev.off(which = devId))
    }
    if (is.numeric(prevDev) && length(prevDev) == 1L &&
            prevDev > 1L && prevDev %in% grDevices::dev.list()) {
        grDevices::dev.set(prevDev)
    }
    invisible(NULL)
}

.probeOneCanvas <- function(p, ids, wIn, hIn, probeTol, skipRef = FALSE) {
    prevDev <- grDevices::dev.cur()
    grDevices::pdf(NULL, width = wIn, height = hIn)
    devId <- grDevices::dev.cur()
    on.exit(.closeDeviceAndRestore(devId, prevDev), add = TRUE)
    ok <- tryCatch({
        ## Built to be measured: the warnings come when the plot is drawn.
        g <- grid::forceGrob(suppressWarnings(ggplot2::ggplotGrob(p)))
        cNodes <- .probeCollectNodes(grid::grobCoords(g, closed = TRUE))
        repNodes <- Filter(
            function(n) grepl("/textrepelgrob[0-9]+$", n$path), cNodes
        )
        if (length(repNodes) != length(ids)) {
            return(FALSE)
        }
        lblDf <- .probeLabelBoxes(repNodes)
        ptDf <- .probePointBoxes(cNodes)
        if (.probeClosedConflict(lblDf, ptDf, wIn, hIn, tol = probeTol)) {
            return(FALSE)
        }
        oNodes <- .probeCollectNodes(grid::grobCoords(g, closed = FALSE))
        !.probeLeadersCrossLabels(lblDf, oNodes, probeTol) &&
            (isTRUE(skipRef) || !.probeRefsCrossLabels(lblDf, oNodes, probeTol))
    }, error = function(e) FALSE)
    isTRUE(ok)
}

.probeScatterNameLayer <- function(
    df, xy, ids, lay, fo, vLines, hLines, xExpand, yExpand, wPt, hPt,
    xLimits = NULL, yLimits = NULL, skipRef = FALSE,
    xlim = NULL, ylim = NULL, xExtra = NULL
) {
    xFin <- if (!is.null(xExtra)) xExtra[is.finite(xExtra)] else numeric()
    p <- ggplot2::ggplot(
        df, ggplot2::aes(x = .data[[xy[1L]]], y = .data[[xy[2L]]])
    ) +
        .referenceLines(fo, h = if (length(hLines) > 0L) hLines,
                        v = if (length(vLines) > 0L) vLines) +
        ggplot2::geom_point(size = fo$sizes$point, na.rm = TRUE) +
        (if (length(xFin) > 0L) ggplot2::expand_limits(x = xFin)) +
        lay +
        ggplot2::scale_x_continuous(
            limits = xLimits, expand = ggplot2::expansion(mult = xExpand)
        ) +
        ggplot2::scale_y_continuous(
            limits = yLimits, expand = ggplot2::expansion(mult = yExpand)
        ) +
        ggplot2::coord_cartesian(
            xlim = xlim %||% fo$opts$xlim, ylim = ylim %||% fo$opts$ylim
        ) +
        ggplot2::theme_void()
    probeTol <- if (fo$spec$width < 110) 0.001 else 0.006
    scales <- if (fo$spec$width < 110) c(1.0, 0.92) else 1.0
    for (sc in scales) {
        wIn <- max(sc * wPt / 72.27, 0.5)
        hIn <- max(sc * hPt / 72.27, 0.5)
        if (!.probeOneCanvas(p, ids, wIn, hIn, probeTol, skipRef = skipRef)) {
            return(FALSE)
        }
    }
    TRUE
}

.scatterNamesSizeOk <- function(ids, fo, wPt, hPt) {
    size <- fo$sizes$text * ggplot2::.pt
    bold <- identical(fo$sizes$face, "bold")
    widths <- .textWidthPt(ids, size, bold) + 4
    max(widths) <= 0.30 * wPt &&
        sum(widths * (1.35 * size + 3)) <= 0.28 * wPt * hPt
}

.scatterNamesPreScreen <- function(df, ids, fo, wPt, hPt, cellWmm) {
    skip <- c(
        !.hasGgrepel(), cellWmm < 80, length(ids) == 0L,
        length(ids) > 10L, cellWmm < 89 && length(ids) >= 8L,
        wPt < 95, hPt < 85
    )
    if (any(skip)) {
        return(FALSE)
    }
    maxCh <- max(nchar(ids))
    if (maxCh > 16L || (nrow(df) > 400L && maxCh > 8L)) {
        return(FALSE)
    }
    .scatterNamesSizeOk(ids, fo, wPt, hPt)
}

.scatterFewLongOk <- function(ids, fo, wPt, hPt, cellWmm) {
    skip <- c(
        !.hasGgrepel(), cellWmm < 110, length(ids) == 0L,
        length(ids) > 3L, wPt < 95, hPt < 85
    )
    if (any(skip)) {
        return(FALSE)
    }
    size <- fo$sizes$text * ggplot2::.pt
    bold <- identical(fo$sizes$face, "bold")
    widths <- .textWidthPt(ids, size, bold) + 4
    max(widths) <= 0.92 * wPt
}

.scatterNumericLim <- function(lim) {
    if (is.numeric(lim) && length(lim) == 2L && any(is.finite(lim))) {
        lim
    } else {
        NULL
    }
}

.scatterVisibleWindow <- function(pn, spec) {
    scX <- if (!is.null(pn)) pn$scales$get_scales("x")
    scY <- if (!is.null(pn)) pn$scales$get_scales("y")
    xlim <- .scatterNumericLim(if (!is.null(pn)) pn$coordinates$limits$x) %||%
        .scatterNumericLim(if (!is.null(scX)) scX$limits) %||%
        .scatterNumericLim(spec$xlim) %||%
        .scatterNumericLim(spec$fo$opts$xlim)
    ylim <- .scatterNumericLim(if (!is.null(pn)) pn$coordinates$limits$y) %||%
        .scatterNumericLim(if (!is.null(scY)) scY$limits) %||%
        .scatterNumericLim(spec$ylim) %||%
        .scatterNumericLim(spec$fo$opts$ylim)
    list(xlim = xlim, ylim = ylim)
}

.scatterInWindowIds <- function(df, xy, ids, xlim, ylim) {
    if (length(ids) == 0L) {
        return(character())
    }
    idx <- match(ids, rownames(df))
    x <- as.numeric(df[[xy[1L]]][idx])
    y <- as.numeric(df[[xy[2L]]][idx])
    ok <- !is.na(idx) & is.finite(x) & is.finite(y)
    if (!is.null(xlim)) {
        lo <- if (is.na(xlim[1L])) -Inf else min(xlim, na.rm = TRUE)
        hi <- if (is.na(xlim[2L])) Inf else max(xlim, na.rm = TRUE)
        ok <- ok & x >= lo & x <= hi
    }
    if (!is.null(ylim)) {
        lo <- if (is.na(ylim[1L])) -Inf else min(ylim, na.rm = TRUE)
        hi <- if (is.na(ylim[2L])) Inf else max(ylim, na.rm = TRUE)
        ok <- ok & y >= lo & y <= hi
    }
    ids[ok]
}

.wrapOneKeyEntry <- function(ent, roomPt, sizePt, bold) {
    if (1.12 * .textWidthPt(ent, sizePt, bold) <= roomPt) {
        return(ent)
    }
    parts <- strsplit(ent, "(?<=[_:/ -])", perl = TRUE)[[1L]]
    lines <- character()
    cur <- ""
    for (p in parts) {
        cand <- paste0(cur, p)
        if (!nzchar(cur) || 1.12 * .textWidthPt(cand, sizePt, bold) <= roomPt) {
            cur <- cand
        } else {
            lines <- c(lines, cur)
            cur <- p
        }
    }
    if (nzchar(cur)) {
        lines <- c(lines, cur)
    }
    lines
}

.wrapScatterKeyAppend <- function(lines, cur, ent, roomPt, sizePt, bold) {
    cand <- if (nzchar(cur)) paste0(cur, "; ", ent) else ent
    if (nzchar(cur) && 1.12 * .textWidthPt(cand, sizePt, bold) <= roomPt) {
        return(list(lines = lines, cur = cand))
    }
    if (nzchar(cur)) {
        lines <- c(lines, cur)
    }
    wrapped <- .wrapOneKeyEntry(ent, roomPt, sizePt, bold)
    if (length(wrapped) > 1L) {
        lines <- c(lines, wrapped[-length(wrapped)])
    }
    list(lines = lines, cur = wrapped[length(wrapped)])
}

.wrapScatterKey <- function(ids, nTotal, roomPt, sizePt, bold = FALSE) {
    if (length(ids) == 0L) {
        return(NULL)
    }
    prefix <- if (length(ids) < nTotal) {
        sprintf("Showing %d of %d labeled features:", length(ids), nTotal)
    } else {
        ""
    }
    entries <- sprintf("%d: %s", seq_along(ids), ids)
    if (!is.finite(roomPt) || roomPt <= 0) {
        body <- paste(entries, collapse = "; ")
        return(if (nzchar(prefix)) paste(prefix, body) else body)
    }
    state <- list(lines = character(), cur = "")
    if (nzchar(prefix)) {
        firstCand <- paste(prefix, entries[1L])
        if (1.12 * .textWidthPt(firstCand, sizePt, bold) <= roomPt) {
            state$cur <- firstCand
            entries <- entries[-1L]
        } else {
            state$lines <- .wrapOneKeyEntry(prefix, roomPt, sizePt, bold)
        }
    }
    for (ent in entries) {
        state <- .wrapScatterKeyAppend(
            state$lines, state$cur, ent, roomPt, sizePt, bold
        )
    }
    if (nzchar(state$cur)) {
        state$lines <- c(state$lines, state$cur)
    }
    paste(state$lines, collapse = "\n")
}

.scatterKeyHeightPt <- function(keyText, capSizePt, baseSizePt = 8) {
    if (is.null(keyText) || !nzchar(keyText)) {
        return(0)
    }
    .lineCount(keyText) * (capSizePt * 1.18) + max(0.45 * baseSizePt, 3)
}

.scatterTryDirectNames <- function(
    spec, visIds, foUse, wPt, hPt, wMm, hMm, cellWmm, win
) {
    if (.scatterNamesPreScreen(spec$df, visIds, foUse, wPt, hPt, cellWmm)) {
        tryInward <- isTRUE(spec$inward) && .labelsKeepClear(foUse)
        candModes <- if (tryInward) c(TRUE, FALSE) else FALSE
        for (inw in candModes) {
            lay <- .scatterNameLayer(
                spec$df, spec$xy, visIds, foUse, spec$vLines, spec$hLines,
                spec$yTop, wMm, hMm, inward = inw, rise = spec$rise,
                xExtra = spec$xExtra, xlim = win$xlim, ylim = win$ylim
            )
            if (.probeScatterNameLayer(
                spec$df, spec$xy, visIds, lay, foUse,
                spec$vLines, spec$hLines, spec$xExpand, spec$yExpand, wPt, hPt,
                xLimits = spec$xLimits, yLimits = spec$yLimits,
                xlim = win$xlim, ylim = win$ylim, xExtra = spec$xExtra
            )) {
                return(lay)
            }
        }
    }
    if (.scatterFewLongOk(visIds, foUse, wPt, hPt, cellWmm)) {
        lay <- .scatterNameLayer(
            spec$df, spec$xy, visIds, foUse, spec$vLines, spec$hLines,
            spec$yTop, wMm, hMm, inward = FALSE, rise = spec$rise,
            xExtra = spec$xExtra, halo = TRUE,
            xlim = win$xlim, ylim = win$ylim
        )
        if (.probeScatterNameLayer(
            spec$df, spec$xy, visIds, lay, foUse,
            spec$vLines, spec$hLines, spec$xExpand, spec$yExpand, wPt, hPt,
            xLimits = spec$xLimits, yLimits = spec$yLimits,
            skipRef = TRUE, xlim = win$xlim, ylim = win$ylim,
            xExtra = spec$xExtra
        )) {
            return(lay)
        }
    }
    NULL
}

.scatterFitKeyCount <- function(
    visIds, nTotal, k, wMm, hMm, cellWmm, roomPt, capSizePt, capBold,
    maxKeyHpt, baseSizePt, availHpt
) {
    pt <- 72.27 / 25.4
    while (k > 0L) {
        cand <- .wrapScatterKey(
            visIds[seq_len(k)], nTotal, roomPt = roomPt,
            sizePt = capSizePt, bold = capBold
        )
        kh <- .scatterKeyHeightPt(cand, capSizePt, baseSizePt)
        remHmm <- if (is.finite(availHpt)) {
            min(hMm, max((availHpt - kh) / pt, 10))
        } else {
            hMm
        }
        pCap <- .scatterLabelCap(
            length(visIds), cellWmm, panelMinMm = min(wMm, remHmm)
        )
        if ((!is.finite(maxKeyHpt) || kh <= maxKeyHpt) && k <= pCap) {
            return(list(k = k, keyText = cand, effHmm = remHmm))
        }
        k <- k - 1L
    }
    list(k = 0L, keyText = NULL, effHmm = hMm)
}

.scatterZeroNote <- function(
    nTotal, reason, roomPt, capSizePt, capBold, maxKeyHpt, baseSizePt
) {
    full <- sprintf("Showing 0 of %d labeled features: %s", nTotal, reason)
    fits <- function(txt) {
        !is.finite(maxKeyHpt) ||
            .scatterKeyHeightPt(txt, capSizePt, baseSizePt) <= maxKeyHpt
    }
    note <- .wrapText(full, roomPt, capSizePt, capBold)
    if (fits(note)) {
        return(note)
    }
    short <- .wrapText(
        sprintf("Showing 0 of %d labeled features.", nTotal),
        roomPt, capSizePt, capBold
    )
    if (fits(short)) {
        return(short)
    }
    .mastroWarn(
        c(
            full,
            "i" = paste(
                "Draw or save the figure larger to show feature labels",
                "and their key."
            )
        ),
        class = "mastro_warning_input"
    )
    NULL
}

.scatterTooSmallKey <- function(
    spec, nTotal, roomPt, capSizePt, capBold, maxKeyHpt, baseSizePt
) {
    noteWrapped <- .scatterZeroNote(
        nTotal, "panel height too small for key.",
        roomPt, capSizePt, capBold, maxKeyHpt, baseSizePt
    )
    list(
        layer = .scatterEmptyLayer(spec$df, spec$xy),
        keyText = noteWrapped, keptIds = character(), numbered = FALSE
    )
}

.scatterBudgetedNumbered <- function(
    spec, visIds, foUse, wMm, hMm, cellWmm, roomPt, capSizePt, capBold,
    maxKeyHpt, baseSizePt, win, availHpt = Inf
) {
    nTotal <- length(spec$ids)
    k <- .scatterLabelCap(length(visIds), cellWmm, panelMinMm = min(wMm, hMm))
    built <- NULL
    if (!.hasGgrepel() && k > 0L) {
        built <- .scatterNumberLayer(
            spec$df, spec$xy, visIds[seq_len(k)], foUse,
            spec$vLines, spec$hLines, spec$yTop, wMm, hMm, cellWmm,
            xExtra = spec$xExtra, xExpand = spec$xExpand,
            yExpand = spec$yExpand, xlim = win$xlim, ylim = win$ylim
        )
        visIds <- built$keptIds
        k <- length(visIds)
    }
    picked <- .scatterFitKeyCount(
        visIds, nTotal, k, wMm, hMm, cellWmm, roomPt, capSizePt, capBold,
        maxKeyHpt, baseSizePt, availHpt
    )
    if (picked$k == 0L) {
        return(.scatterTooSmallKey(
            spec, nTotal, roomPt, capSizePt, capBold, maxKeyHpt, baseSizePt
        ))
    }
    keptIds <- visIds[seq_len(picked$k)]
    keyText <- picked$keyText
    effWmm <- min(wMm, picked$effHmm)
    if (is.null(built) || length(built$keptIds) != picked$k) {
        built <- .scatterNumberLayer(
            spec$df, spec$xy, keptIds, foUse,
            spec$vLines, spec$hLines, spec$yTop, effWmm, picked$effHmm, cellWmm,
            xExtra = spec$xExtra, xExpand = spec$xExpand,
            yExpand = spec$yExpand, xlim = win$xlim, ylim = win$ylim
        )
        keptIds <- built$keptIds
        keyText <- .wrapScatterKey(
            keptIds, nTotal, roomPt = roomPt,
            sizePt = capSizePt, bold = capBold
        )
    }
    list(
        layer = built$layer, keyText = keyText, keptIds = keptIds,
        numbered = length(keptIds) > 0L
    )
}

.scatterPickLayerAndKey <- function(
    spec, wPt, hPt, cellWmm, capRoomPt = NULL, capSizePt = 8, capBold = FALSE,
    maxKeyHpt = Inf, baseSizePt = 8, window = NULL,
    cellWpt = NULL, cellHpt = NULL, availHpt = Inf
) {
    pt <- 72.27 / 25.4
    wMm <- max(wPt / pt, 20)
    hMm <- max(hPt / pt, 20)
    foUse <- spec$fo
    foUse$spec$width <- cellWmm
    win <- window %||% list(
        xlim = .scatterNumericLim(spec$xlim) %||%
            .scatterNumericLim(foUse$opts$xlim),
        ylim = .scatterNumericLim(spec$ylim) %||%
            .scatterNumericLim(foUse$opts$ylim)
    )
    roomPt <- capRoomPt %||% (0.90 * cellWmm * pt)
    visIds <- .scatterInWindowIds(
        spec$df, spec$xy, spec$ids, win$xlim, win$ylim
    )
    metaBase <- list(
        wPt = wPt, hPt = hPt, cellWmm = cellWmm,
        cellWpt = cellWpt %||% (cellWmm * pt),
        cellHpt = cellHpt %||% (foUse$spec$height * pt),
        capRoomPt = roomPt, capSizePt = capSizePt, capBold = capBold,
        baseSizePt = baseSizePt, window = win
    )
    if (length(visIds) == 0L) {
        lay <- .scatterEmptyLayer(spec$df, spec$xy)
        note <- .scatterZeroNote(
            length(spec$ids), "none in axis range.",
            roomPt, capSizePt, capBold, maxKeyHpt, baseSizePt
        )
        lay$mastroScatterSpec <- spec
        lay$mastroScatterFitted <- c(
            metaBase,
            list(numbered = FALSE, keptIds = character(), keyText = note)
        )
        return(list(layer = lay, keyText = note, numbered = FALSE))
    }
    directLay <- .scatterTryDirectNames(
        spec, visIds, foUse, wPt, hPt, wMm, hMm, cellWmm, win
    )
    if (!is.null(directLay)) {
        note <- if (length(visIds) < length(spec$ids)) {
            .wrapText(
                sprintf(
                    "Showing %d of %d labeled features in axis range.",
                    length(visIds), length(spec$ids)
                ),
                roomPt, capSizePt, capBold
            )
        } else {
            NULL
        }
        directLay$mastroScatterSpec <- spec
        directLay$mastroScatterFitted <- c(
            metaBase,
            list(numbered = FALSE, keptIds = visIds, keyText = note)
        )
        return(list(layer = directLay, keyText = note, numbered = FALSE))
    }
    numRes <- .scatterBudgetedNumbered(
        spec, visIds, foUse, wMm, hMm, cellWmm, roomPt, capSizePt, capBold,
        maxKeyHpt, baseSizePt, win, availHpt = availHpt
    )
    lay <- numRes$layer
    lay$mastroScatterSpec <- spec
    lay$mastroScatterFitted <- c(
        metaBase,
        list(
            numbered = numRes$numbered, keptIds = numRes$keptIds,
            keyText = numRes$keyText
        )
    )
    list(layer = lay, keyText = numRes$keyText, numbered = numRes$numbered)
}

.scatterCombineCaption <- function(baseCap, keyText) {
    hasBase <- !is.null(baseCap) && nzchar(baseCap)
    hasKey <- !is.null(keyText) && nzchar(keyText)
    if (hasBase && hasKey) {
        paste(baseCap, keyText, sep = "\n")
    } else if (hasKey) {
        keyText
    } else if (hasBase) {
        baseCap
    } else {
        NULL
    }
}

.syncAxisScaleSpec <- function(spec, sc, expKey, limKey) {
    if (is.null(sc)) {
        return(spec)
    }
    if (is.numeric(sc$expand) && length(sc$expand) == 4L) {
        spec[[expKey]] <- c(sc$expand[1L], sc$expand[3L])
    }
    if (!is.null(sc$limits)) {
        spec[[limKey]] <- sc$limits
    }
    spec
}

.syncScatterSpec <- function(spec, pn, thm, cellWmm, cellHmm) {
    spec$fo$spec$width <- cellWmm
    spec$fo$spec$height <- cellHmm
    elAx <- .textElement(thm, "axis.text")
    if (!is.null(elAx) && is.finite(elAx$size)) {
        spec$fo$sizes$text <- elAx$size / ggplot2::.pt
        spec$fo$spec$minSize <- min(spec$fo$spec$minSize, elAx$size)
    }
    spec <- .syncAxisScaleSpec(
        spec, pn$scales$get_scales("x"), "xExpand", "xLimits"
    )
    .syncAxisScaleSpec(spec, pn$scales$get_scales("y"), "yExpand", "yLimits")
}

.scatterResolveBaseCaption <- function(pn, curCap = pn$labels$caption) {
    keyCap <- attr(pn, "mastroScatterKeyCaption")
    if (!is.null(keyCap) && identical(curCap, keyCap)) {
        attr(pn, "mastroScatterBaseCaption")
    } else {
        curCap
    }
}

.scatterDimsUnchanged <- function(
    prev, pn, raw, wPt, hPt, cellWmm, cellHpt, capSize, capBold, baseSize, win
) {
    if (is.null(prev)) {
        return(FALSE)
    }
    checks <- c(
        abs(prev$wPt - wPt) <= 2,
        abs(prev$hPt - hPt) <= 2,
        abs(prev$cellWmm - cellWmm) <= 1,
        abs((prev$cellHpt %||% cellHpt) - cellHpt) <= 2,
        abs((prev$capSizePt %||% capSize) - capSize) <= 0.2,
        identical(isTRUE(prev$capBold), isTRUE(capBold)),
        abs((prev$baseSizePt %||% baseSize) - baseSize) <= 0.2,
        identical(prev$window, win),
        identical(raw$caption, attr(pn, "mastroScatterKeyCaption"))
    )
    all(checks)
}

.scatterMaxKeyHeightPt <- function(
    cellHpt, chromeNoCap, baseWrapped, capSize, baseSize
) {
    baseH <- if (!is.null(baseWrapped) && nzchar(baseWrapped)) {
        .lineCount(baseWrapped) * (capSize * 1.20) + 0.4 * baseSize
    } else {
        0
    }
    minPanelH <- if (cellHpt < 115) {
        max(0.25 * cellHpt, 22)
    } else {
        max(min(46, 0.26 * cellHpt), 32)
    }
    used <- chromeNoCap + baseH + 4
    max(cellHpt - used - minPanelH, 0)
}

.clearPatchScatterLabels <- function(
    pn, k, raw, fitted, thm, cell, wPt, hPt
) {
    pt <- 72.27 / 25.4
    spec <- pn$layers[[k]]$mastroScatterSpec
    elCap <- .textElement(thm, "plot.caption")
    capSize <- if (is.null(elCap)) 7 else elCap$size
    capBold <- isTRUE(elCap$bold)
    base <- .textElement(thm, "text")$size %||% 8
    baseCap <- .scatterResolveBaseCaption(pn, raw$caption)
    m <- .themeUnitPt(thm, "plot.margin", base / 2)
    capRoom <- max(cell$width - m[2L] - m[4L], 50)
    baseWrapped <- .scatterWrapBaseCaption(baseCap, capRoom, capSize, capBold)
    empty <- .scatterEmptyLayer(spec$df, spec$xy)
    empty$mastroScatterSpec <- spec
    empty$mastroScatterFitted <- list(
        wPt = wPt, hPt = hPt, cellWmm = cell$width / pt,
        cellWpt = cell$width, cellHpt = cell$height,
        capRoomPt = capRoom, capSizePt = capSize, capBold = capBold,
        baseSizePt = base, window = .scatterVisibleWindow(pn, spec),
        inPatchwork = TRUE, numbered = FALSE,
        keptIds = character(), keyText = NULL
    )
    pn$layers[[k]] <- empty
    attr(pn, "mastroScatterBaseCaption") <- baseCap
    attr(pn, "mastroScatterKeyCaption") <- baseWrapped
    pn$labels$caption <- baseWrapped
    raw["caption"] <- list(baseWrapped)
    fitted["caption"] <- list(baseWrapped)
    if (!is.null(baseWrapped) && nzchar(baseWrapped)) {
        pn <- pn + ggplot2::theme(
            plot.caption.position = "plot",
            plot.caption = ggplot2::element_text(hjust = 0)
        )
    }
    list(panel = .asMastroPlot(pn), raw = raw, fitted = fitted)
}

.scatterApplyCaption <- function(
    pn, res, raw, fitted, baseCap, baseWrapped
) {
    attr(pn, "mastroScatterBaseCaption") <- baseCap
    newCap <- .scatterCombineCaption(baseWrapped, res$keyText)
    attr(pn, "mastroScatterKeyCaption") <- newCap
    pn$labels$caption <- newCap
    raw["caption"] <- list(newCap)
    fitted["caption"] <- list(newCap)
    if (isTRUE(res$numbered) || (!is.null(newCap) && nzchar(newCap))) {
        pn <- pn + ggplot2::theme(
            plot.caption.position = "plot",
            plot.caption = ggplot2::element_text(hjust = 0)
        )
    }
    pn <- .asMastroPlot(pn)
    list(panel = pn, raw = raw, fitted = fitted)
}

.clampPanelAspect <- function(wPt, hPt, asp) {
    if (is.numeric(asp) && length(asp) == 1L && is.finite(asp) && asp > 0) {
        sideW <- min(wPt, hPt / asp)
        return(c(wPt = sideW, hPt = sideW * asp))
    }
    c(wPt = wPt, hPt = hPt)
}

.scatterAspInset <- function(asp, fullRoom, wPt, base) {
    hasAsp <- is.numeric(asp) && length(asp) == 1L && is.finite(asp) && asp > 0
    if (hasAsp) max((fullRoom - (wPt + 4 * base)) / 2, 0) else 0
}

.scatterWrapBaseCaption <- function(baseCap, capRoom, capSize, capBold) {
    if (!is.null(baseCap) && nzchar(baseCap)) {
        .wrapText(baseCap, capRoom, capSize, capBold)
    } else {
        NULL
    }
}

.scatterAvailPanelH <- function(
    cellH, chromeNoCap, baseWrapped, capSize, base
) {
    if (is.null(chromeNoCap) || !is.finite(chromeNoCap)) {
        return(Inf)
    }
    baseH <- if (!is.null(baseWrapped) && nzchar(baseWrapped)) {
        .lineCount(baseWrapped) * (capSize * 1.20) + 0.4 * base
    } else {
        0
    }
    max(cellH - chromeNoCap - baseH, base)
}

.scatterFitPanelDims <- function(
    wPt, hPt, cell, thm, chromeNoCap, base, enforceH
) {
    hasChrome <- !is.null(chromeNoCap) && is.finite(chromeNoCap)
    availH <- if (enforceH && hasChrome) {
        max(cell$height - chromeNoCap, base)
    } else if (!enforceH) {
        max(hPt, wPt)
    } else {
        hPt
    }
    hCand <- if (enforceH) max(hPt, min(availH, cell$height)) else availH
    .clampPanelAspect(wPt, hCand, thm$aspect.ratio)
}

.scatterFitKeyBudget <- function(
    pn, wPt, hPt, cell, thm, raw, chromeNoCap, capSize, capBold, base
) {
    m <- .themeUnitPt(thm, "plot.margin", base / 2)
    fullRoom <- cell$width - m[2L] - m[4L]
    hasChrome <- !is.null(chromeNoCap) && is.finite(chromeNoCap)
    enforceH <- isTRUE(cell$heightFixed)
    dims <- .scatterFitPanelDims(
        wPt, hPt, cell, thm, chromeNoCap, base, enforceH
    )
    if (!is.null(cell$rowPanelHeight) && is.finite(cell$rowPanelHeight)) {
        dims <- .clampPanelAspect(
            dims[["wPt"]], min(dims[["hPt"]], cell$rowPanelHeight),
            thm$aspect.ratio
        )
    }
    aspInset <- .scatterAspInset(
        thm$aspect.ratio, fullRoom, dims[["wPt"]], base
    )
    capRoom <- max(0.86 * (fullRoom - aspInset), 50)
    baseCap <- .scatterResolveBaseCaption(pn, raw$caption)
    baseWrapped <- .scatterWrapBaseCaption(baseCap, capRoom, capSize, capBold)
    availForPanel <- if (enforceH) {
        .scatterAvailPanelH(
            cell$height, chromeNoCap, baseWrapped, capSize, base
        )
    } else {
        Inf
    }
    maxKeyH <- if (!hasChrome || !enforceH) {
        Inf
    } else {
        .scatterMaxKeyHeightPt(
            cell$height, chromeNoCap, baseWrapped, capSize, base
        )
    }
    list(
        wPt = dims[["wPt"]], hPt = dims[["hPt"]], capRoom = capRoom,
        baseCap = baseCap, baseWrapped = baseWrapped,
        availForPanel = availForPanel, maxKeyH = maxKeyH
    )
}

.fitScatterLabels <- function(
    pn, wPt, hPt, cell, thm, raw, fitted, chromeNoCap = NULL,
    inPatchwork = FALSE
) {
    idx <- which(vapply(
        pn$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))
    if (length(idx) == 0L) {
        return(list(panel = pn, raw = raw, fitted = fitted))
    }
    k <- idx[1L]
    if (isTRUE(inPatchwork)) {
        return(.clearPatchScatterLabels(
            pn, k, raw, fitted, thm, cell, wPt, hPt
        ))
    }
    pt <- 72.27 / 25.4
    cellWmm <- cell$width / pt
    cellHmm <- cell$height / pt
    lay <- pn$layers[[k]]
    elCap <- .textElement(thm, "plot.caption")
    capSize <- if (is.null(elCap)) 7 else elCap$size
    capBold <- isTRUE(elCap$bold)
    base <- .textElement(thm, "text")$size %||% 8
    bud <- .scatterFitKeyBudget(
        pn, wPt, hPt, cell, thm, raw, chromeNoCap, capSize, capBold, base
    )
    spec <- .syncScatterSpec(lay$mastroScatterSpec, pn, thm, cellWmm, cellHmm)
    win <- .scatterVisibleWindow(pn, spec)
    prev <- lay$mastroScatterFitted
    roomSame <- !is.null(prev) &&
        abs((prev$capRoomPt %||% bud$capRoom) - bud$capRoom) <= 2
    if (roomSame && .scatterDimsUnchanged(
        prev, pn, raw, bud$wPt, bud$hPt, cellWmm, cell$height,
        capSize, capBold, base, win
    )) {
        raw["caption"] <- list(pn$labels$caption)
        fitted["caption"] <- list(pn$labels$caption)
        return(list(panel = .asMastroPlot(pn), raw = raw, fitted = fitted))
    }
    res <- .scatterPickLayerAndKey(
        spec, bud$wPt, bud$hPt, cellWmm,
        capRoomPt = bud$capRoom, capSizePt = capSize, capBold = capBold,
        maxKeyHpt = bud$maxKeyH, baseSizePt = base, window = win,
        cellWpt = cell$width, cellHpt = cell$height,
        availHpt = bud$availForPanel
    )
    pn$layers[[k]] <- res$layer
    .scatterApplyCaption(pn, res, raw, fitted, bud$baseCap, bud$baseWrapped)
}

.asMastroPlot <- function(p) {
    if (inherits(p, "ggplot") && !inherits(p, "mastroPlot")) {
        class(p) <- c("mastroPlot", class(p))
    }
    if (!is.null(attr(p, "mastroCoverOnly", exact = TRUE))) {
        attr(p, "mastroCoverOnly") <- NULL
    }
    p
}

.scatterBuildChromeNoCap <- function(plot, thm, cellWpt, cellHpt) {
    base <- .textElement(thm, "text")$size %||% 8
    half <- base / 2
    m <- .themeUnitPt(thm, "plot.margin", half)
    el <- function(nm) .textElement(thm, nm)
    top <- .blockHeight(el("plot.title"), .lineCount(plot$labels$title), half) +
        .blockHeight(
            el("plot.subtitle"), .lineCount(plot$labels$subtitle), half
        )
    xTitle <- .blockHeight(
        el("axis.title.x"), .lineCount(plot$labels$x), half / 2
    )
    elX <- el("axis.text.x")
    xAx <- if (is.null(elX)) 0 else elX$size * 1.6 + 4
    pos <- thm$legend.position
    hasLeg <- is.character(pos) && length(pos) == 1L &&
        pos %in% c("bottom", "top") &&
        any(vapply(plot$scales$scales, function(sc) {
            !.isPositionScale(sc) && !.guideIsNone(sc$guide)
        }, logical(1)))
    legH <- if (hasLeg) max(3.6 * base, 28) else 0
    m[1L] + m[3L] + top + xTitle + xAx + legH
}

.scatterNeedsBuildRefit <- function(
    prev, spec, capSize, capBold, baseSize, cellWpt, cellHpt, win
) {
    winChanged <- !identical(win, prev$window)
    fontChanged <- abs(capSize - (prev$capSizePt %||% capSize)) > 0.2 ||
        !identical(capBold, isTRUE(prev$capBold)) ||
        abs(baseSize - (prev$baseSizePt %||% baseSize)) > 0.2
    sizeShrunk <- cellWpt < (prev$cellWpt %||% cellWpt) - 6 ||
        cellHpt < (prev$cellHpt %||% cellHpt) - 6
    prevCap <- .scatterLabelCap(length(spec$ids), prev$cellWmm %||% 89)
    moreHeight <- length(prev$keptIds) < prevCap &&
        cellHpt > (prev$cellHpt %||% cellHpt) + 10
    winChanged || fontChanged || sizeShrunk || moreHeight
}

.scatterBuildCellPt <- function(prev, spec) {
    pt <- 72.27 / 25.4
    cellWpt <- prev$cellWpt %||% (spec$fo$spec$width * pt)
    cellHpt <- prev$cellHpt %||% (spec$fo$spec$height * pt)
    if (grDevices::dev.cur() > 1L) {
        ds <- grDevices::dev.size("in") * 72.27
        if (all(is.finite(ds)) && all(ds > 0)) {
            cellWpt <- min(cellWpt, ds[1L])
            cellHpt <- ds[2L]
        }
    }
    c(w = cellWpt, h = cellHpt)
}

.scatterSetBuildCaption <- function(
    plot, baseCap, baseWrapped, keyText, forceTheme = TRUE
) {
    newCap <- .scatterCombineCaption(baseWrapped, keyText)
    attr(plot, "mastroScatterBaseCaption") <- baseCap
    attr(plot, "mastroScatterKeyCaption") <- newCap
    plot$labels$caption <- newCap
    if (isTRUE(forceTheme) || (!is.null(newCap) && nzchar(newCap))) {
        plot <- plot + ggplot2::theme(
            plot.caption.position = "plot",
            plot.caption = ggplot2::element_text(hjust = 0)
        )
    }
    plot
}

.scatterRefitForBuild <- function(
    plot, k, spec, prev, thm, cell, win, dims, capRoom, capSize, capBold,
    maxKeyH, base, chromeNoCap, baseCap, baseWrapped
) {
    pt <- 72.27 / 25.4
    cellWmm <- cell[["w"]] / pt
    cellHmm <- cell[["h"]] / pt
    spec <- .syncScatterSpec(spec, plot, thm, cellWmm, cellHmm)
    res <- .scatterPickLayerAndKey(
        spec, dims[["wPt"]], dims[["hPt"]], cellWmm,
        capRoomPt = capRoom, capSizePt = capSize, capBold = capBold,
        maxKeyHpt = maxKeyH, baseSizePt = base, window = win,
        cellWpt = cell[["w"]], cellHpt = cell[["h"]],
        availHpt = max(cell[["h"]] - chromeNoCap, base)
    )
    plot$layers[[k]] <- res$layer
    .scatterSetBuildCaption(
        plot, baseCap, baseWrapped, res$keyText,
        forceTheme = isTRUE(res$numbered)
    )
}

.scatterBuildCaptionMetrics <- function(plot, thm, cell) {
    elCap <- .textElement(thm, "plot.caption")
    capSize <- if (is.null(elCap)) 7 else elCap$size
    capBold <- isTRUE(elCap$bold)
    base <- .textElement(thm, "text")$size %||% 8
    m <- .themeUnitPt(thm, "plot.margin", base / 2)
    fullRoom <- cell[["w"]] - m[2L] - m[4L]
    chromeNoCap <- .scatterBuildChromeNoCap(plot, thm, cell[["w"]], cell[["h"]])
    dims <- .clampPanelAspect(
        max(fullRoom - 4.5 * base, 40),
        max(cell[["h"]] - chromeNoCap, 40),
        thm$aspect.ratio
    )
    aspInset <- .scatterAspInset(
        thm$aspect.ratio, fullRoom, dims[["wPt"]], base
    )
    capRoom <- max(0.86 * (fullRoom - aspInset), 50)
    baseCap <- .scatterResolveBaseCaption(plot)
    baseWrapped <- .scatterWrapBaseCaption(baseCap, capRoom, capSize, capBold)
    maxKeyH <- .scatterMaxKeyHeightPt(
        cell[["h"]], chromeNoCap, baseWrapped, capSize, base
    )
    list(
        capSize = capSize, capBold = capBold, base = base,
        chromeNoCap = chromeNoCap, dims = dims, capRoom = capRoom,
        baseCap = baseCap, baseWrapped = baseWrapped, maxKeyH = maxKeyH
    )
}

.scatterFindLayerIdx <- function(plot) {
    idx <- which(vapply(
        plot$layers, function(l) !is.null(l$mastroScatterSpec), logical(1)
    ))
    if (length(idx) == 0L) NA_integer_ else idx[1L]
}

.scatterKeepOrReattach <- function(plot, prev, met) {
    if (!isTRUE(prev$numbered) && is.null(prev$keyText)) {
        return(plot)
    }
    .scatterSetBuildCaption(
        plot, met$baseCap, met$baseWrapped, prev$keyText, forceTheme = TRUE
    )
}

.scatterKeyFits <- function(prev, met) {
    is.null(prev$keyText) ||
        .scatterKeyHeightPt(prev$keyText, met$capSize, met$base) <= met$maxKeyH
}

.prepareScatterForBuild <- function(plot) {
    k <- .scatterFindLayerIdx(plot)
    if (is.na(k)) {
        return(plot)
    }
    lay <- plot$layers[[k]]
    prev <- lay$mastroScatterFitted
    spec <- lay$mastroScatterSpec
    if (is.null(prev) || isTRUE(prev$inPatchwork)) {
        return(plot)
    }
    thm <- .fitTheme(plot)
    cell <- .scatterBuildCellPt(prev, spec)
    win <- .scatterVisibleWindow(plot, spec)
    capChanged <- !identical(
        plot$labels$caption, attr(plot, "mastroScatterKeyCaption")
    )
    met <- .scatterBuildCaptionMetrics(plot, thm, cell)
    needRefit <- .scatterNeedsBuildRefit(
        prev, spec, met$capSize, met$capBold, met$base,
        cell[["w"]], cell[["h"]], win
    )
    hasDevice <- grDevices::dev.cur() > 1L
    keyFits <- !hasDevice || .scatterKeyFits(prev, met)
    if (!needRefit && keyFits) {
        if (!capChanged) {
            return(plot)
        }
        return(.scatterKeepOrReattach(plot, prev, met))
    }
    maxKeyH <- if (hasDevice) met$maxKeyH else Inf
    .scatterRefitForBuild(
        plot, k, spec, prev, thm, cell, win, met$dims, met$capRoom,
        met$capSize, met$capBold, maxKeyH, met$base, met$chromeNoCap,
        met$baseCap, met$baseWrapped
    )
}

.resetSideLegendIfNeeded <- function(plot) {
    record <- attr(plot, "mastroLabels")
    if (is.null(record) || length(record$guides) == 0L) {
        return(plot)
    }
    pos <- .fitTheme(plot)$legend.position
    if (is.character(pos) && length(pos) == 1L && pos %in% c("left", "right")) {
        return(.resetLegendGuides(plot, record)$panel)
    }
    plot
}

#' @exportS3Method ggplot2::ggplot_build
ggplot_build.mastroPlot <- function(plot, ...) {
    if (!isTRUE(attr(plot, "mastroSkipBuildHook")) &&
            !inherits(plot, "patchwork")) {
        if (!isTRUE(attr(plot, "mastroCoverOnly", exact = TRUE))) {
            plot <- tryCatch(
                .resetSideLegendIfNeeded(plot), error = function(e) plot
            )
            plot <- tryCatch(
                .prepareScatterForBuild(plot), error = function(e) plot
            )
        }
        plot <- tryCatch(
            .syncUserOverlapBreaks(plot), error = function(e) plot
        )
    }
    NextMethod("ggplot_build", plot)
}

.featureMarkLayers <- function(
    df, xy, ranked, fo, labels, highlight, underCounts = FALSE,
    inward = FALSE, rise = 0.16, scatterAvoid = NULL
) {
    df$feature <- rownames(df)
    y <- df[[xy[2L]]]
    yTop <- if (underCounts && any(is.finite(y))) max(y[is.finite(y)])
    ids <- .labeledFeatures(labels, ranked, df$feature)
    hl <- .checkHighlight(highlight, df$feature)
    at <- ggplot2::aes(x = .data[[xy[1L]]], y = .data[[xy[2L]]])
    layers <- list()
    if (length(hl) > 0L) {
        layers <- c(layers, list(.highlightLayer(df[hl, ], at, fo)))
    }
    if (length(ids) > 0L) {
        spec <- list(
            df = df, xy = xy, ids = ids, fo = fo, yTop = yTop,
            vLines = scatterAvoid$v %||% numeric(),
            hLines = scatterAvoid$h %||% numeric(),
            xExpand = scatterAvoid$xExpand %||% c(0.05, 0.05),
            yExpand = scatterAvoid$yExpand %||% c(0.05, 0.05),
            xExtra = scatterAvoid$xExtra,
            inward = inward, rise = rise
        )
        lay <- .scatterEmptyLayer(df, xy)
        lay$mastroScatterSpec <- spec
        layers <- c(layers, list(lay))
    }
    layers
}

## Add `.featureMarkLayers()` output to a ggplot and tag it as `mastroPlot`
## so build-time hooks refit scatter labels after `+ labs(...)` or theme edits.
## Base caption is recorded on the first fit (after `.finishFigure()` applies
## `caption = FALSE`), not here.
.addFeatureMarks <- function(p, marks) {
    out <- .asMastroPlot(p + marks)
    attr(out, "mastroScatterPlot") <- TRUE
    out
}

## Whether a figure has the room that some forms of the house styles need: it
## is at least 100 mm wide. Narrower figures (the single columns of the
## journal presets) draw those marks as Bold does: counts as plain text,
## groups in the legend, feature names placed freely, heatmap values on
## cards.
.hasRoom <- function(fo) {
    .specHasRoom(fo$spec)
}

.specHasRoom <- function(sp) {
    sp$width >= 100
}

## A layer drawn in a form that needs room carries what replaces it in a
## figure without room: `narrow`, a list of layers (empty: the layer is
## left out). A plot made at one size can then be saved at a smaller one
## (.narrowFigure(), called by saveFigure()).
.withNarrow <- function(layer, narrow) {
    layer$mastroNarrow <- narrow
    layer
}

## A panel with every layer and legend that needs room replaced by its
## narrow form: the layers by what they carry (.withNarrow()), and the
## scales whose legend was left out for names on the plot by a copy with
## the guide they carry (`mastroNarrowGuide`).
.narrowPanel <- function(pn) {
    layers <- list()
    for (k in seq_along(pn$layers)) {
        lay <- pn$layers[[k]]
        layers <- c(layers, if (is.null(lay$mastroNarrow)) {
            pn$layers[k]
        } else {
            lay$mastroNarrow
        })
    }
    names(layers) <- NULL
    pn$layers <- layers
    scales <- pn$scales$clone()
    for (sc in pn$scales$scales) {
        if (!is.null(sc$mastroNarrowGuide)) {
            copy <- sc$clone()
            copy$guide <- sc$mastroNarrowGuide
            copy$mastroNarrowGuide <- NULL
            .replaceScale(scales, copy)
        }
    }
    pn$scales <- scales
    pn
}

## A figure made with room (`from`, its spec) for a file without (`to`),
## and the room at the top of its panel that its narrow forms need
## (`headroom` is the plot's own; see .countHeadroom()).
.narrowFigure <- function(p, from, to, headroom = NULL) {
    if (!.specHasRoom(from) || .specHasRoom(to)) {
        return(list(plot = p, headroom = headroom))
    }
    narrow <- attr(headroom, "narrow")
    list(
        plot = .forEachPanel(p, .narrowPanel),
        headroom = if (is.null(narrow)) headroom else narrow
    )
}

## The rounding and padding of a pill (counts, names of groups), in lines
## of its text.
.pillShape <- list(
    r = grid::unit(0.55, "lines"), padding = grid::unit(0.32, "lines")
)

## Whether counts are drawn in pills: the style's form, where the figure
## has the room for two pills side by side.
.countsInPills <- function(fo) {
    identical(fo$sizes$counts, "pill") && .hasRoom(fo)
}

## Whether two top-corner count strings would touch horizontally at the
## current figure width.
.countsWouldTouchAt <- function(availPt, labels, sizePt, pill = FALSE) {
    w1 <- .widestLinePt(labels[[1L]], sizePt, bold = TRUE)
    w2 <- .widestLinePt(labels[[2L]], sizePt, bold = TRUE)
    pad <- if (isTRUE(pill)) 3.6 * sizePt else 2.2 * sizePt
    (1.1 * (w1 + w2) + pad) > availPt
}

.countsWouldTouch <- function(fo, labels) {
    size <- fo$sizes$text * ggplot2::.pt
    panelMm <- max(fo$spec$width - 24, 30) * 0.85
    .countsWouldTouchAt(panelMm * 72.27 / 25.4, labels, size)
}

.cornerCounts <- function(fo, labels, colors) {
    pill <- .countsInPills(fo)
    stack <- .countsWouldTouch(fo, labels)
    nLeft <- .lineCount(labels[[1L]])
    vLeft <- if (pill) 1.25 else 1.4
    vRightText <- if (stack) 1.4 + nLeft * 1.15 + 0.25 else 1.4
    vRightPill <- if (stack) vLeft + nLeft + 0.9 else vLeft
    metaRight <- list(labels = labels, nLeft = nLeft, size = fo$sizes$text)
    count <- function(x, hjust, vjustText, vjustPill, label, colour, isRight) {
        args <- list(
            x = x, y = Inf, hjust = hjust, vjust = vjustText, label = label,
            colour = colour, fontface = "bold", size = fo$sizes$text,
            lineheight = 0.95
        )
        text <- do.call(ggplot2::annotate, c(list("text"), args))
        if (isRight) {
            text$mastroRightCount <- c(metaRight, list(pill = FALSE))
        }
        if (!pill) {
            return(text)
        }
        args$colour <- .readableInk(colour)
        args$vjust <- vjustPill
        lbl <- do.call(ggplot2::annotate, c(list("label"), args, list(
            fill = colour, label.r = .pillShape$r,
            label.padding = .pillShape$padding, border.colour = NA
        )))
        if (isRight) {
            lbl$mastroRightCount <- c(metaRight, list(pill = TRUE))
        }
        .withNarrow(lbl, list(text))
    }
    list(
        count(-Inf, -0.05, 1.4, vLeft, labels[[1L]], colors[[1L]], FALSE),
        count(
            Inf, 1.05, vRightText, vRightPill,
            labels[[2L]], colors[[2L]], TRUE
        )
    )
}

## Index of the right-hand top-corner count layer on `pn`, or NA.
.rightCountLayerIdx <- function(pn) {
    idx <- which(vapply(
        pn$layers, function(l) !is.null(l$mastroRightCount), logical(1)
    ))
    if (length(idx) == 0L) NA_integer_ else idx[1L]
}

.rightCountVjust <- function(mc, touch) {
    if (isTRUE(mc$pill)) {
        if (touch) 1.25 + mc$nLeft + 0.9 else 1.25
    } else if (touch) {
        if (mc$nLeft > 1L) 2.45 else 2.8
    } else {
        1.4
    }
}

## Re-check whether left and right top-corner counts touch at the fitted panel
## width (e.g. when a default plot is saved at 60 mm), stacking the right count
## and adjusting top headroom when needed.
.fitCornerCounts <- function(pn, panelWPt, headroom, inPatchwork = FALSE) {
    k <- .rightCountLayerIdx(pn)
    if (is.na(k)) {
        return(list(panel = pn, headroom = headroom))
    }
    src <- pn$layers[[k]]
    mc <- src$mastroRightCount
    sz <- src$aes_params$size %||% mc$size
    touch <- .countsWouldTouchAt(
        panelWPt, mc$labels, sz * ggplot2::.pt,
        pill = isTRUE(inPatchwork) && isTRUE(mc$pill)
    )
    if (touch && isTRUE(mc$pill) && isTRUE(inPatchwork)) {
        pn <- .narrowPanel(pn)
        headroom <- attr(headroom, "narrow") %||% headroom
        return(.fitCornerCounts(pn, panelWPt, headroom, inPatchwork = FALSE))
    }
    ap <- src$aes_params
    ap$vjust <- .rightCountVjust(mc, touch)
    copy <- ggplot2::ggproto(NULL, src)
    copy$aes_params <- ap
    pn$layers[[k]] <- copy
    if (touch && !is.null(headroom)) {
        need <- mc$nLeft * 2 + 0.4 + if (isTRUE(mc$pill)) 0.9 else 0
        headroom <- max(as.numeric(headroom), need)
    }
    list(panel = pn, headroom = headroom)
}

## The lines of room at the top of a panel that counts of `lines` lines
## need: a pill is taller than its text by its padding, and stacked counts
## need double the vertical room.
.countHeadroom <- function(fo, lines = 1, stacked = FALSE) {
    effLines <- if (isTRUE(stacked)) lines * 2 + 0.4 else lines
    if (.countsInPills(fo)) {
        structure(effLines + 0.9, narrow = effLines)
    } else {
        effLines
    }
}

## The fill of a shaded band: a warm light gray that the light gray of
## de-emphasized points still shows on.
.bandFill <- "#f0efea"

## Highest finite y below the top-corner counts in the house styles (`Inf`
## when there are no counts or in the plain styles: bold, modern, journal,
## prism).
.countCeiling <- function(fo, y, counts) {
    fin <- y[is.finite(y)]
    if (!counts || !identical(fo$sizes$counts, "pill") || length(fin) == 0L) {
        return(Inf)
    }
    max(fin)
}

## Two cut-offs that bound a zone of no interest (`v`: two values on x), in
## the form of the style: dashed lines, or a shaded band between them. One
## reference line stays a line in every style. When `ymax` is finite, the
## band or dashed lines stop at `ymax` so they do not cross the counts
## printed in the headroom above the points.
.thresholdLayers <- function(fo, v, ymax = Inf) {
    if (identical(fo$sizes$threshold, "band") && length(v) == 2L) {
        return(list(ggplot2::annotate(
            "rect", xmin = min(v), xmax = max(v), ymin = -Inf, ymax = ymax,
            fill = .bandFill
        )))
    }
    if (is.finite(ymax)) {
        return(list(ggplot2::annotate(
            "segment", x = v, xend = v, y = -Inf, yend = ymax,
            linetype = "dashed", colour = .reservedColors[["inkLight"]],
            linewidth = fo$spec$lineWidth / ggplot2::.pt
        )))
    }
    .referenceLines(fo, v = v)
}

## Whether the groups of a plot are named on the plot: the style names them
## there, the call gave no `legend`, ggrepel is installed to place the names,
## there are at most six, and the figure is at least 100 mm wide. Otherwise
## the plot draws its legend. (.namedGroups() adds what depends on where the
## points are.)
.namesOnPlot <- function(fo, n) {
    all(
        identical(fo$sizes$groupNames, "plot"), is.null(fo$opts$legend),
        n >= 1L, n <= 6L, .hasRoom(fo), .hasGgrepel()
    )
}

## The points of a plot of samples (`x`, `y`, `class`) that are in view:
## all of them, or those inside the call's zoom (`xlim`, `ylim`, and the
## 5% of the range that a panel adds at each end). A group without a
## point in view has no name on the plot.
.pointsInView <- function(d, xlim, ylim) {
    inside <- function(v, lim) {
        if (is.null(lim)) {
            return(rep(TRUE, length(v)))
        }
        edge <- 0.05 * diff(range(lim))
        v >= min(lim) - edge & v <= max(lim) + edge
    }
    d[inside(d$x, xlim) & inside(d$y, ylim), , drop = FALSE]
}

## The points with their place in shares of the x and y ranges of all of
## them (`u`, `v`), and whether each is in the body of its group
## (`body`): the largest clump of the group's points, clumps being apart
## by more than `apart` of the plot's range (single linkage, so a clump
## may be long). A group of more than 400 points is judged on every k-th
## of them, which keeps the distances between its points few.
.groupBodies <- function(d, apart = 0.25) {
    share <- function(v) {
        span <- diff(range(v))
        (v - min(v)) / if (span == 0) 1 else span
    }
    d$u <- share(d$x)
    d$v <- share(d$y)
    attr(d, "share") <- list()
    d$body <- FALSE
    for (rows in split(seq_len(nrow(d)), d$class)) {
        some <- rows[unique(round(seq(1, length(rows), length.out = 400)))]
        clump <- if (length(some) < 2L) {
            1L
        } else {
            apartness <- stats::dist(cbind(d$u, d$v)[some, ])
            stats::cutree(stats::hclust(apartness, "single"), h = apart)
        }
        size <- tabulate(clump)
        d$body[some[clump == which.max(size)]] <- TRUE
        attr(d, "share")[[d$class[rows[1L]]]] <- max(size) / length(some)
    }
    d
}

## The points whose groups are named on the plot, with their bodies
## (.groupBodies()) and verified pill start positions (.fitGroupNameStarts()),
## or NULL when the plot draws its legend instead: the rule of .namesOnPlot()
## for the groups in view, every group in view must have a body that holds at
## least a third of its points, and every group must have a pill placement
## inside the drawn panel that clears every point and every other pill and
## stands nearer its own group's points than any other group's.
.namedGroups <- function(fo, d) {
    d <- .pointsInView(d, fo$opts$xlim, fo$opts$ylim)
    if (!.namesOnPlot(fo, length(unique(d$class)))) {
        return(NULL)
    }
    d <- .groupBodies(d)
    if (any(unlist(attr(d, "share")) < 1 / 3)) {
        return(NULL)
    }
    starts <- .fitGroupNameStarts(fo, d)
    if (is.null(starts)) {
        return(NULL)
    }
    attr(d, "starts") <- starts
    d
}

## Distance from a box (center `at`, half sizes `half`) to each point (`u`,
## `v`), 0 when a point lies inside or on the edge of the box.
.pillBoxDistance <- function(at, half, u, v) {
    du <- pmax(abs(u - at[1L]) - half[1L], 0)
    dv <- pmax(abs(v - at[2L]) - half[2L], 0)
    sqrt(du^2 + dv^2)
}

## How far a box (center `at`, half sizes `half`; shares of the plot's
## ranges) is from the nearest of the points (`u`, `v`) and of the boxes
## already placed (`placed`: rows of center and half sizes). 0 when it
## touches one.
.boxClearance <- function(at, half, u, v, placed) {
    toPoints <- .pillBoxDistance(at, half, u, v)
    toBoxes <- if (nrow(placed) > 0L) {
        du <- pmax(abs(placed[, 1L] - at[1L]) - half[1L] - placed[, 3L], 0)
        dv <- pmax(abs(placed[, 2L] - at[2L]) - half[2L] - placed[, 4L], 0)
        sqrt(du^2 + dv^2)
    } else {
        numeric()
    }
    min(toPoints, toBoxes, Inf)
}

## Drawn range of a continuous floating-axis panel (or zoomed `lim`), with
## ggplot2's 5% continuous expansion, matching .coverLimits() in figureFit.R.
.drawnAxisRange <- function(v, lim = NULL) {
    if (!is.null(lim)) {
        r <- range(lim)
    } else {
        r <- range(v, finite = TRUE)
        if (diff(r) == 0) {
            r <- r + c(-0.5, 0.5)
        }
        bf <- ggplot2::scale_x_continuous()$get_transformation()$breaks
        br <- .coveringBreaks(r, function(x, n = 5L) bf(x, n = n), 5L)
        r <- if (is.null(br)) r else range(c(br, r))
    }
    pad <- 0.05 * diff(r)
    c(r[1L] - pad, r[2L] + pad)
}

## Whether a pill box (center `au`, `av`, half sizes `half` in panel shares)
## lies wholly inside `[edge, 1 - edge]` of the drawn panel.
.inPanelBox <- function(au, av, half, edge = 0.01) {
    hw <- if (is.matrix(half)) half[, 1L] else half[1L]
    hh <- if (is.matrix(half)) half[, 2L] else half[2L]
    all(
        au - hw >= edge & au + hw <= 1 - edge &
            av - hh >= edge & av + hh <= 1 - edge
    )
}

## Check whether one pill candidate (`atData` in data units, half sizes `half`
## in panel shares) fits wholly inside the resulting drawn panel (without
## pushing any already-placed pill out of the panel), stays clear of every
## point and every already-placed pill, and stands nearer its own group's
## points than any other group's.
.pillFitsCandidate <- function(
    atData, half, d, cls, placedData, halfPlaced, xlim, ylim, minRoom = 0.02
) {
    rx <- .drawnAxisRange(c(d$x, placedData[, 1L], atData[1L]), xlim)
    ry <- .drawnAxisRange(c(d$y, placedData[, 2L], atData[2L]), ylim)
    au <- (atData[1L] - rx[1L]) / diff(rx)
    av <- (atData[2L] - ry[1L]) / diff(ry)
    pl <- if (nrow(placedData) > 0L) {
        cbind(
            (placedData[, 1L] - rx[1L]) / diff(rx),
            (placedData[, 2L] - ry[1L]) / diff(ry), halfPlaced
        )
    } else {
        matrix(numeric(), 0L, 4L)
    }
    allHalf <- rbind(half, halfPlaced)
    if (!.inPanelBox(c(au, pl[, 1L]), c(av, pl[, 2L]), allHalf)) {
        return(list(ok = FALSE, room = -1))
    }
    u <- (d$x - rx[1L]) / diff(rx)
    v <- (d$y - ry[1L]) / diff(ry)
    room <- .boxClearance(c(au, av), half, u, v, pl)
    if (room < minRoom) {
        return(list(ok = FALSE, room = room))
    }
    dd <- .pillBoxDistance(c(au, av), half, u, v)
    isOwn <- d$class == cls
    list(ok = min(dd[isOwn]) < min(dd[!isOwn], Inf), room = room)
}

## Candidate centers (unclipped and clamped inside the panel) along one
## direction from a group's body (`gu`, `gv`) in panel shares.
.pillDirCandidates <- function(gu, gv, mid, dir, half, rx, ry) {
    reach <- max((gu - mid[1L]) * dir[1L] + (gv - mid[2L]) * dir[2L])
    rawUv <- mid + dir * (reach + 0.05 + sum(abs(dir) * half))
    clampUv <- c(
        min(max(rawUv[1L], 0.015 + half[1L]), 0.985 - half[1L]),
        min(max(rawUv[2L], 0.015 + half[2L]), 0.985 - half[2L])
    )
    toData <- function(uv) {
        c(rx[1L] + uv[1L] * diff(rx), ry[1L] + uv[2L] * diff(ry))
    }
    list(toData(rawUv), toData(clampUv))
}

## Evaluate the unclipped and panel-clamped candidates along one direction
## and return whichever valid candidate improves on `best`.
.tryPillDirection <- function(
    best, gu, gv, mid, dir, half, d, cls, rx, ry,
    placedData, halfPlaced, xlim, ylim
) {
    cands <- .pillDirCandidates(gu, gv, mid, dir, half, rx, ry)
    for (atData in cands) {
        chk <- .pillFitsCandidate(
            atData, half, d, cls, placedData, halfPlaced, xlim, ylim
        )
        if (chk$ok && (is.null(best) || chk$room > best$room)) {
            best <- list(at = atData, room = chk$room)
        }
    }
    best
}

## Best valid start (in data coordinates) for one group's pill, trying 16
## directions around its body (both unclipped and clamped inside the panel)
## and returning NULL if none satisfies .pillFitsCandidate().
.placeOneGroupPill <- function(
    d, cls, half, pu, pv, center, rx, ry, placedData, halfPlaced, xlim, ylim
) {
    idx <- d$class == cls & d$body
    gu <- pu[idx]
    gv <- pv[idx]
    mid <- c(mean(gu), mean(gv))
    away <- mid - center
    turn <- if (sum(away^2) < 1e-12) pi / 2 else atan2(away[2L], away[1L])
    dirs <- c(0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7, 8)
    best <- NULL
    for (k in dirs) {
        dir <- c(cos(turn + k * pi / 8), sin(turn + k * pi / 8))
        best <- .tryPillDirection(
            best, gu, gv, mid, dir, half, d, cls, rx, ry,
            placedData, halfPlaced, xlim, ylim
        )
        if (!is.null(best) && best$room >= 0.03) {
            break
        }
    }
    if (is.null(best)) NULL else best$at
}

## Re-verify every placed pill together on the final drawn panel range (since
## later pills can widen covering breaks on unzoomed axes).
.verifyGroupPills <- function(placedData, half, d, classes, xlim, ylim) {
    rx <- .drawnAxisRange(c(d$x, placedData[, 1L]), xlim)
    ry <- .drawnAxisRange(c(d$y, placedData[, 2L]), ylim)
    u <- (d$x - rx[1L]) / diff(rx)
    v <- (d$y - ry[1L]) / diff(ry)
    pU <- (placedData[, 1L] - rx[1L]) / diff(rx)
    pV <- (placedData[, 2L] - ry[1L]) / diff(ry)
    for (i in seq_along(classes)) {
        h <- half[i, ]
        if (!.inPanelBox(pU[i], pV[i], h)) {
            return(FALSE)
        }
        others <- if (length(classes) > 1L) {
            cbind(pU[-i], pV[-i], half[-i, , drop = FALSE])
        } else {
            matrix(numeric(), 0L, 4L)
        }
        if (.boxClearance(c(pU[i], pV[i]), h, u, v, others) < 0.02) {
            return(FALSE)
        }
        dd <- .pillBoxDistance(c(pU[i], pV[i]), h, u, v)
        isOwn <- d$class == classes[i]
        if (min(dd[isOwn]) >= min(dd[!isOwn], Inf)) {
            return(FALSE)
        }
    }
    TRUE
}

## Verified pill starts for every group in `d`, sized in shares of the drawn
## panel range. Returns NULL when any group has no valid placement so the
## plot draws its legend instead.
.fitGroupNameStarts <- function(fo, d) {
    classes <- unique(d$class)
    half <- .pillHalfSizes(fo, classes)
    if (any(half[, 1L] >= 0.48) || any(half[, 2L] >= 0.48)) {
        return(NULL)
    }
    xlim <- fo$opts$xlim
    ylim <- fo$opts$ylim
    rx <- .drawnAxisRange(d$x, xlim)
    ry <- .drawnAxisRange(d$y, ylim)
    pu <- (d$x - rx[1L]) / diff(rx)
    pv <- (d$y - ry[1L]) / diff(ry)
    center <- c(mean(pu), mean(pv))
    placedData <- matrix(numeric(), 0L, 2L)
    halfPlaced <- matrix(numeric(), 0L, 2L)
    for (i in seq_along(classes)) {
        at <- .placeOneGroupPill(
            d, classes[i], half[i, ], pu, pv, center, rx, ry,
            placedData, halfPlaced, xlim, ylim
        )
        if (is.null(at)) {
            return(NULL)
        }
        placedData <- rbind(placedData, at)
        halfPlaced <- rbind(halfPlaced, half[i, ])
    }
    if (!.verifyGroupPills(placedData, half, d, classes, xlim, ylim)) {
        return(NULL)
    }
    data.frame(
        x = placedData[, 1L], y = placedData[, 2L], label = classes,
        stringsAsFactors = FALSE
    )
}

## Where the name of one group starts: beside the body of the group
## (`g`, its points in `u`, `v`), its edge 5% of the plot's range from
## the body's outermost point in that direction. Sixteen directions are
## tried, the one away from the center of all points (`center`) first and
## then those next to it, and the first in which the name is clear of
## every point and of the names already placed (by 3% of the range) is
## taken; without one, the direction with the most room. Straight up for
## a group at the center.
.groupNameStart <- function(g, center, half, u, v, placed) {
    mid <- c(mean(g$u), mean(g$v))
    away <- mid - center
    turn <- if (sum(away^2) < 1e-12) pi / 2 else atan2(away[2L], away[1L])
    best <- NULL
    for (k in c(0, 1, -1, 2, -2, 3, -3, 4, -4, 5, -5, 6, -6, 7, -7, 8)) {
        dir <- c(cos(turn + k * pi / 8), sin(turn + k * pi / 8))
        reach <- max((g$u - mid[1L]) * dir[1L] + (g$v - mid[2L]) * dir[2L])
        at <- mid + dir * (reach + 0.05 + sum(abs(dir) * half))
        room <- .boxClearance(at, half, u, v, placed)
        if (is.null(best) || room > best$room) {
            best <- list(at = at, room = room)
        }
        if (room >= 0.03) {
            break
        }
    }
    best$at
}

## Half the width and height of the pill of each name, in shares of the
## plot's ranges: the text at the size of the spec with the pill's
## padding, in a panel taken as 0.62 of the figure's smaller side (the
## panel of a scores plot at the default size).
.pillHalfSizes <- function(fo, labels) {
    size <- fo$sizes$text * ggplot2::.pt
    panel <- 0.62 * min(fo$spec$width, fo$spec$height) * 72.27 / 25.4
    wide <- .textWidthPt(labels, size, bold = TRUE) + 2 * 0.32 * 1.2 * size
    cbind(wide, rep(1.84 * size, length(labels))) / (2 * panel)
}

## Where the name of each group starts (.groupNameStart()), the groups
## taken in the order of their first point. `d` holds the points in view
## with their bodies (.namedGroups()); `half` the half sizes of the pills,
## one row per group in that order.
.groupNameStarts <- function(d, half) {
    span <- c(diff(range(d$x)), diff(range(d$y)))
    span[span == 0] <- 1
    low <- c(min(d$x), min(d$y))
    center <- c(mean(d$u), mean(d$v))
    classes <- unique(d$class)
    placed <- matrix(numeric(), 0L, 4L)
    for (i in seq_along(classes)) {
        g <- d[d$class == classes[i] & d$body, , drop = FALSE]
        at <- .groupNameStart(g, center, half[i, ], d$u, d$v, placed)
        placed <- rbind(placed, c(at, half[i, ]))
    }
    data.frame(
        x = low[1L] + placed[, 1L] * span[1L],
        y = low[2L] + placed[, 2L] * span[2L], label = classes,
        stringsAsFactors = FALSE
    )
}

## The names of the groups of a scatter plot, each in a pill of its
## group's color, placed by ggrepel from .groupNameStarts() so that they
## avoid the points. `d` holds the points in view with their bodies
## (.namedGroups()); `fills` the color of each group, by name. The layer
## has its own data, so plotData() is unchanged.
.groupNamePills <- function(fo, d, fills) {
    at <- attr(d, "starts")
    if (is.null(at)) {
        at <- .groupNameStarts(d, .pillHalfSizes(fo, unique(d$class)))
    }
    at$fill <- unname(fills[at$label])
    at$ink <- .readableInk(at$fill)
    at$label <- .readerLabel(at$label, fo$opts$relabel)
    at$ptSize <- NA_real_
    avoid <- data.frame(
        x = d$x, y = d$y, label = "", fill = NA, ink = NA,
        ptSize = fo$sizes$point, stringsAsFactors = FALSE
    )
    all <- rbind(at, avoid)
    .withNarrow(ggrepel::geom_label_repel(
        ggplot2::aes(
            x = .data$x, y = .data$y, label = .data$label,
            point.size = .data$ptSize
        ),
        data = all, fill = all$fill, colour = all$ink, fontface = "bold",
        size = fo$sizes$text, label.r = .pillShape$r,
        label.padding = .pillShape$padding, label.size = 0,
        segment.colour = NA, point.padding = 0.5, box.padding = 0.3,
        force = 2, max.overlaps = Inf, seed = 2L, inherit.aes = FALSE,
        show.legend = FALSE
    ), list())
}

## A scale whose legend the names on the plot replace (`named`): it draws
## no legend and keeps the legend's guide for a figure without room
## (.narrowPanel()). Otherwise the scale with `guide`.
.namedScale <- function(scale, named, guide = "legend") {
    scale$guide <- if (named) "none" else guide
    scale$mastroNarrowGuide <- if (named) guide
    scale
}

## What the summary of each form of a spread is called in a subtitle (the
## text follows the mark).
.spreadText <- c(
    box = "box = median & IQR",
    medianBar = "bar = median, line = IQR",
    rainCloud = "dot and line = median & IQR, shape = density of the points"
)

## What a caption says of the summary of a spread on a plot that names its
## marks nowhere else: `points` says what the points are. A box plot is
## read without a key (classic styles print none), so it has no caption; the
## forms of the house styles are named so text describes the marks drawn.
.spreadCaption <- function(form, points) {
    if (identical(form, "box")) {
        return(NULL)
    }
    sprintf("Points = %s; %s", points, .spreadText[[form]])
}

## The position of points that are spread sideways (`jitter`, a
## ggplot2::position_jitter()) and stand `nudge` beside the summary of
## their group (.spreadLayers()): the same spread, moved along x. Without
## a nudge it is `jitter` itself.
.jitterBeside <- function(jitter, nudge) {
    if (nudge == 0) {
        return(jitter)
    }
    ggplot2::ggproto(
        NULL, jitter,
        compute_panel = function(self, data, params, scales) {
            spread <- ggplot2::ggproto_parent(jitter, self)$compute_panel(
                data, params, scales
            )
            ggplot2::transform_position(spread, function(x) x + nudge)
        }
    )
}

## The form in which the values of one feature per group are summarized:
## the style's own form, except that a rain cloud needs at least 8 values in
## every drawn group (`counts`; points are drawn beside the density, so it
## hides nothing), and 10 mm of figure width for each group (`across` groups
## stand side by side over the width of the figure, of which about 0.8 is
## panel) for its points, summary and density to stand beside each other.
## Without either it is a median bar.
.spreadForm <- function(fo, counts, across) {
    form <- fo$sizes$spread
    fits <- min(counts) >= 8L && 0.8 * fo$spec$width / across >= 10
    if (identical(form, "rainCloud") && !fits) "medianBar" else form
}

## Quartiles as ggplot2's box plot computes them (stats::quantile(),
## type 7), so that every form shows the same median and IQR.
.quartile <- function(p) {
    function(v) unname(stats::quantile(v, p, names = FALSE))
}

## A summary statistic of each group as one layer, in the plot's ink.
.spreadSummary <- function(fo, geom, ..., nudge = 0, data = NULL) {
    ggplot2::stat_summary(
        geom = geom, data = data, colour = .reservedColors[["ink"]], ...,
        position = ggplot2::position_nudge(x = nudge), show.legend = FALSE
    )
}

## The summary of the values of one feature per group, in `form` (from
## .spreadForm()): `under` and `over` are the layers drawn before and
## after the points, `nudge` how far the points move along x to stand
## beside the summary. The layers inherit the plot's x (the group) and y;
## `mapping` gives the group's color and fill; optional `data` restricts
## the summary (for example to measured values only).
##   box        box plot of median and quartiles, tinted, under the points
##   medianBar  a line from the first to the third quartile under the
##              points, a bar at the median over them
##   rainCloud  points on the left; on the right the median (a dot), the
##              quartiles (a line) and half the density of the points
.spreadLayers <- function(fo, form, mapping, width = 0.42, data = NULL) {
    line <- fo$sizes$line
    iqr <- list(fun.min = .quartile(0.25), fun.max = .quartile(0.75))
    if (identical(form, "medianBar")) {
        mid <- list(
            fun = stats::median, fun.min = stats::median,
            fun.max = stats::median
        )
        return(list(
            under = do.call(.spreadSummary, c(
                list(fo, "linerange", linewidth = line, data = data), iqr
            )),
            over = do.call(.spreadSummary, c(
                list(
                    fo, "crossbar", linewidth = 1.2 * line, width = 0.6,
                    data = data
                ),
                mid
            )),
            nudge = 0
        ))
    }
    if (identical(form, "rainCloud")) {
        return(list(under = list(
            ggplot2::layer(
                geom = .halfDensityProto, stat = "ydensity", mapping = mapping,
                data = data, position = "identity", show.legend = FALSE,
                params = list(
                    trim = TRUE, scale = "width", alpha = 0.3, offset = 0.1,
                    span = 0.3
                )
            ),
            do.call(.spreadSummary, c(
                list(
                    fo, "linerange", linewidth = 2 * line,
                    lineend = "round", nudge = 0.1, data = data
                ), iqr
            )),
            .spreadSummary(
                fo, "point", fun = stats::median, shape = 21L,
                fill = "white", size = fo$sizes$point * 0.75,
                stroke = 1.5 * line, nudge = 0.1, data = data
            )
        ), over = NULL, nudge = -0.2))
    }
    list(under = ggplot2::geom_boxplot(
        mapping, data = data, width = width, outlier.shape = NA, alpha = 0.18,
        linewidth = line
    ), over = NULL, nudge = 0)
}

## The bars of one series in the form of the style: ggplot2's columns,
## lollipops (a stem from zero and a point at the value) or bars with a
## rounded end. Stacked bars and histograms are not drawn with it. `along` is
## the axis of the values ("y", or "x" for bars that run sideways without a
## flipped coordinate system); `...` holds fixed aesthetics such as `fill`.
## `label`, given as a mapping (`ggplot2::aes(label = )`), prints each value
## where the form holds it: inside the rounded end of a bar; other forms
## print no value here (see .seriesBarText()). A value of zero is not drawn
## in any form; the dot of a lollipop is drawn whole where its value is at
## the edge of the panel (.wholePointGeom()).
.seriesBars <- function(
    fo, mapping = NULL, ..., width = 0.6, along = "y", label = NULL,
    data = NULL
) {
    form <- fo$sizes$bars
    if (identical(form, "round")) {
        return(ggplot2::layer(
            geom = .roundColProto, stat = "identity", position = "stack",
            data = data,
            mapping = do.call(
                ggplot2::aes, as.list(c(unclass(mapping), unclass(label)))
            ),
            inherit.aes = TRUE,
            params = list(
                width = width, labelSize = fo$sizes$text,
                labelFace = fo$sizes$face, ...
            )
        ))
    }
    if (!identical(form, "lollipop")) {
        return(ggplot2::geom_col(mapping, data = data, width = width, ...))
    }
    stem <- if (identical(along, "x")) {
        ggplot2::aes(xmin = 0, xmax = ggplot2::after_stat(.data$x))
    } else {
        ggplot2::aes(ymin = 0, ymax = ggplot2::after_stat(.data$y))
    }
    dots <- .geomPoints(fo, mapping, data = data, sizeScale = .lollipopDot, ...)
    dots$geom <- .wholePointGeom(dots$geom, along)
    list(
        ggplot2::geom_linerange(
            stem, data = data, colour = .reservedColors[["ink"]],
            linewidth = fo$sizes$line,
            orientation = if (identical(along, "x")) "y" else "x"
        ),
        dots
    )
}

## The dot of a lollipop, times the size of the style's points.
.lollipopDot <- 1.8

## The values of the bars of one series as text beyond their ends, for
## bars that run sideways: `mapping` gives the label and `labels` the
## strings it draws, in the order of the plot's data. In the form of the
## style: beside the end of a plain bar; past the dot of a lollipop, the
## same distance from it whatever the length of the text (the text starts
## the dot's radius and a third of its own height from the value; widths
## are estimated, .textWidthPt()); none for a bar with a rounded end,
## which holds its value (`label` of .seriesBars()).
.seriesBarText <- function(fo, mapping, labels, data = NULL) {
    form <- fo$sizes$bars
    if (identical(form, "round")) {
        return(NULL)
    }
    hjust <- -0.15
    if (identical(form, "lollipop")) {
        size <- fo$sizes$text * ggplot2::.pt
        dot <- 0.375 * (
            fo$sizes$point * .lollipopDot * ggplot2::.pt +
                fo$sizes$stroke * ggplot2::.stroke / 2
        )
        wide <- .textWidthPt(labels, size, identical(fo$sizes$face, "bold"))
        hjust <- -(dot + 0.35 * size) / pmax(wide, 1)
    }
    ggplot2::geom_text(
        mapping, data = data, hjust = hjust, size = fo$sizes$text,
        fontface = fo$sizes$face, colour = .reservedColors[["ink"]]
    )
}

## The expansion of the value axis of bars that stand on the axis line: in
## the house styles the value axis starts at zero without a gap. ggplot2's
## own (a waiver) for styles whose bars keep its gap.
.barBaseExpand <- function(fo) {
    if (identical(fo$sizes$bars, "bar")) {
        return(ggplot2::waiver())
    }
    ggplot2::expansion(mult = c(0, 0.05))
}

## The value scale (y) of bars that stand on the axis line
## (.barBaseExpand()), for a plot without a y scale of its own. NULL for
## styles whose bars keep ggplot2's gap.
.barBaseScale <- function(fo) {
    if (identical(fo$sizes$bars, "bar")) {
        return(NULL)
    }
    ggplot2::scale_y_continuous(expand = .barBaseExpand(fo))
}

## The form of the cells of a heatmap: the style's, except that discs
## which hold text (`text`: the plot prints a value in each cell) need the
## room for it; without it the values stand on cards.
.cellForm <- function(fo, text) {
    form <- fo$sizes$cells
    if (identical(form, "disc") && text && !.hasRoom(fo)) "card" else form
}

## The cells of a heatmap in the form of the style, for a plot that maps x, y
## and fill: tiles that touch, separate cards (`gap` is the share of its cell
## a card fills, across and up), or discs whose size repeats the value on a
## light cell (`share`, an expression giving the disc's width as a share of
## its cell, 0 to 1). `text`: the plot prints text in every cell
## (.cellForm()). `unit`: the width and height of a cell in the units of the
## data; NULL (the default) leaves them to the spacing of the data, as every
## heatmap but plotDetection()'s draws them. With the heatmap's frame: no
## axis lines in any style.
.heatCells <- function(
    fo, share, gap = c(0.86, 0.86), text = FALSE, unit = NULL
) {
    form <- .cellForm(fo, text)
    size <- if (is.null(unit)) list() else list(width = unit, height = unit)
    card <- ggplot2::geom_tile(width = gap[1L], height = gap[2L])
    cells <- if (identical(form, "disc")) {
        ## Discs that hold text become cards in a figure without room.
        twin <- function(layer, narrow) {
            if (text) .withNarrow(layer, narrow) else layer
        }
        list(
            twin(do.call(ggplot2::geom_tile, c(list(
                fill = .signedScaleColors[["mid"]], colour = "white",
                linewidth = fo$sizes$line
            ), size)), list(card)),
            twin(ggplot2::layer(
                geom = .discProto, stat = "identity", position = "identity",
                mapping = ggplot2::aes(share = {{ share }}),
                show.legend = TRUE, params = c(list(gap = gap), size)
            ), list())
        )
    } else if (identical(form, "card")) {
        card
    } else {
        do.call(ggplot2::geom_tile, c(
            list(colour = "white", linewidth = fo$sizes$line), size
        ))
    }
    list(cells, .heatMapFrame())
}

## The levels of the grouping column of a contrast, as every plot colors
## them; both groups of the contrast are among them even when the column is
## no longer in the object.
.contrastGroupLevels <- function(x, meta) {
    cd <- SummarizedExperiment::colData(x)
    lv <- if (!is.null(meta$group) && meta$group %in% colnames(cd)) {
        .groupLevels(cd[[meta$group]])
    } else {
        character()
    }
    union(lv, sort(c(meta$numerator, meta$denominator)))
}

## Colors of the classes of a two-group contrast: "up" takes the numerator
## group's color, "down" the denominator group's, so a group has one color
## in every figure; "not significant" takes the reserved light gray.
.contrastColors <- function(x, meta, fo, order, upLab, dnLab) {
    gc <- .groupColors(
        .contrastGroupLevels(x, meta), fo$spec$palette, fo$opts$colors,
        order
    )
    stats::setNames(
        c(
            gc[[meta$numerator]], gc[[meta$denominator]],
            .reservedColors[["notSignificant"]]
        ),
        c(upLab, dnLab, "Not significant")
    )
}

## The names of a named `colors` must be classes of the plot.
.checkClassNames <- function(given, classes, what) {
    unknown <- setdiff(given, classes)
    if (length(unknown) == 0L) {
        return(invisible(given))
    }
    .mastroAbort(
        c(
            .cliLiteral(sprintf("The names of `colors` must be %s.", what)),
            "x" = .cliLiteral(sprintf(
                "Not one of them: %s.", .formatExamples(unknown)
            )),
            "i" = .cliLiteral(sprintf("They are %s.", .formatExamples(classes)))
        ),
        class = "mastro_error_input"
    )
}

## The colors of classes that have colors of their own (sample roles,
## readiness states): `defaults`, named by class, with the user's `colors`
## on top: named by class, or unnamed, given in legend order to the classes
## drawn (`drawn`); classes without a user color keep theirs. Classes that
## take palette colors (groups, states of a method) take them from
## .groupColors() instead.
.classColors <- function(defaults, colors, what, drawn = names(defaults)) {
    if (is.null(colors)) {
        return(defaults)
    }
    if (is.null(names(colors))) {
        n <- min(length(colors), length(drawn))
        colors <- stats::setNames(colors[seq_len(n)], drawn[seq_len(n)])
    }
    .checkClassNames(names(colors), names(defaults), what)
    defaults[names(colors)] <- unname(colors)
    defaults
}

## The fills of the sample roles (.roleAppearance()), with the user's
## `colors` on top (by role, or in legend order of the roles drawn).
.roleFills <- function(fo, drawn) {
    ra <- .roleAppearance(fo$spec$palette)
    .classColors(
        stats::setNames(ra$fill, ra$role), fo$opts$colors, "sample roles",
        .groupLevels(drawn)
    )
}

## Colors of lines drawn by role (bars, intervals): the role fills, except
## that a white fill (solvent blanks) takes the blanks' darker gray edge, so
## that the line stays visible.
.roleLineColors <- function(fo, drawn) {
    ra <- .roleAppearance(fo$spec$palette)
    lines <- .roleFills(fo, drawn)
    white <- ra$fill[ra$role == "solventBlank"]
    lines[lines == white] <- fo$sizes$quietEdge[["processBlank"]]
    lines
}

## Fill and shape scales of the sample roles, merged in one legend, and the
## color scale of lines drawn by role when `lines = TRUE`. `named`: the
## roles are named on the plot, so their legend is left out
## (.namedScale()).
.roleScales <- function(
    fo, drawn, lines = FALSE, name = "Sample role", named = FALSE
) {
    ra <- .roleAppearance(fo$spec$palette)
    lbl <- .labelFn(fo$opts$relabel)
    list(
        .namedScale(.scaleGroupColors(
            .roleFills(fo, drawn), aesthetics = "fill", name = name,
            labels = lbl
        ), named),
        if (lines) {
            .scaleGroupColors(
                .roleLineColors(fo, drawn), aesthetics = "colour",
                name = name, labels = lbl
            )
        },
        .namedScale(ggplot2::scale_shape_manual(
            values = stats::setNames(ra$shape, ra$role), name = name,
            labels = lbl
        ), named)
    )
}

## The rows of a plot's data whose sample type `samples` names (all when
## NULL), as a function for layer data, so plotData() keeps every sample.
## `samples` is checked at once, against the types of the plot.
.samplesKeep <- function(types, samples) {
    .samplesShown(types, samples)
    function(d) d[.samplesShown(d$sampleType, samples), , drop = FALSE]
}

## The points of samples drawn by role (`sampleType`): blanks first, with
## the gray edge one step darker than their fill, then the other roles on
## top. `keep` subsets the layers' data (the samples shown); `...` goes to
## both layers (such as `na.rm`).
.rolePointLayers <- function(fo, keep = identity, sizeScale = 1, ...) {
    ra <- .roleAppearance(fo$spec$palette)
    quiet <- ra$role[!is.na(ra$quiet)]
    byRole <- ggplot2::aes(fill = .data$sampleType, shape = .data$sampleType)
    pick <- function(isQuiet) {
        function(d) {
            d <- keep(d)
            d <- d[(d$sampleType %in% quiet) == isQuiet, , drop = FALSE]
            if (!isQuiet && nrow(d) > 1L) {
                d <- d[order(d$sampleType == "pooledQC"), , drop = FALSE]
            }
            d
        }
    }
    list(
        .geomPoints(
            fo, byRole, data = pick(TRUE), shape = NULL,
            sizeScale = sizeScale, quiet = "processBlank", ...
        ),
        .geomPoints(
            fo, byRole, data = pick(FALSE), shape = NULL,
            sizeScale = sizeScale, ...
        )
    )
}

## The default legend of a plot colored by classes: none when fewer than
## two classes are drawn (a legend with one entry names nothing), else the
## plot's or the style's.
.singleClassLegend <- function(values) {
    if (length(unique(values)) <= 1L) "none" else NULL
}

.hasPatchwork <- function() {
    requireNamespace("patchwork", quietly = TRUE)
}

## Text drawn on colored tiles: the ink or white, whichever has the higher
## contrast with the tile's fill (WCAG 2 contrast ratio from the relative
## luminance of sRGB colors), so that every number stays readable on any
## scale and palette.
.readableInk <- function(fills) {
    lum <- function(cols) {
        v <- grDevices::col2rgb(cols) / 255
        v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4)
        colSums(v * c(0.2126, 0.7152, 0.0722))
    }
    ink <- .reservedColors[["ink"]]
    fl <- lum(fills)
    onDark <- 1.05 / (fl + 0.05)
    onInk <- (fl + 0.05) / (lum(ink) + 0.05)
    ifelse(onInk >= onDark, ink, "white")
}

## The text colors for tiles whose fill maps `values` through `scale`: a
## copy of the scale is trained on the values, as the plot's own scale is.
.inkOnScale <- function(values, scale) {
    sc <- scale$clone()
    sc$train(values)
    .readableInk(sc$map(values))
}

## Text on the tiles (values, significance marks) and its colors: the
## label and color expressions are evaluated on the layer's data, at the
## spec's text size in the style's face.
.tileTextLayer <- function(fo, label, colour) {
    mapping <- ggplot2::aes(label = {{ label }}, colour = {{ colour }})
    ## Text in a disc is smaller than text on a tile, and never below the
    ## spec's smallest text size.
    text <- function(size) {
        ggplot2::geom_text(
            mapping, size = size, fontface = fo$sizes$face,
            show.legend = FALSE
        )
    }
    full <- text(fo$sizes$text)
    layer <- if (identical(.cellForm(fo, TRUE), "disc")) {
        small <- max(0.8 * fo$sizes$text, fo$spec$minSize / ggplot2::.pt)
        .withNarrow(text(small), list(full))
    } else {
        full
    }
    list(layer, ggplot2::scale_colour_identity())
}

## A heatmap has no axis lines or ticks in any style: its cells are the
## frame.
.heatMapFrame <- function() {
    ggplot2::theme(
        axis.line = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank()
    )
}

## The color bar of a continuous fill: compact at single-column widths so the
## legend never dominates the figure height, and vertical when drawn on the
## left or right side of the panel so tick labels never overprint.
.colorBar <- function(width = NULL, fo = NULL, order = 0L) {
    narrow <- !is.null(fo) && is.numeric(fo$spec$width) &&
        fo$spec$width <= 105
    w <- if (!is.null(width)) {
        if (narrow) min(width, max(20, 0.34 * fo$spec$width)) else width
    } else if (narrow) {
        min(28, max(20, 0.34 * fo$spec$width))
    } else {
        40
    }
    h <- if (narrow) 2.4 else 3.2
    legPos <- if (!is.null(fo)) fo$opts$legend %||% "bottom" else "bottom"
    if (legPos %in% c("left", "right")) {
        return(ggplot2::guide_colourbar(
            barwidth = grid::unit(h, "mm"), barheight = grid::unit(w, "mm"),
            order = order
        ))
    }
    ggplot2::guide_colourbar(
        barwidth = grid::unit(w, "mm"), barheight = grid::unit(h, "mm"),
        order = order
    )
}

.resolveNumericFeatures <- function(features, rNames) {
    nFeat <- length(rNames)
    inRange <- length(features) > 0L && all(is.finite(features)) &&
        all(features >= 1 & features <= nFeat) &&
        all(features == floor(features))
    if (!inRange) {
        .mastroAbort(
            sprintf("Feature indices must lie in 1..%d.", nFeat),
            class = "mastro_error_input"
        )
    }
    unique(rNames[as.integer(features)])
}

## Resolve feature IDs or positive integer row indices against rownames(x).
.resolveFeatureSelection <- function(x, features) {
    rNames <- rownames(x)
    if (is.numeric(features)) {
        return(.resolveNumericFeatures(features, rNames))
    }
    if (!is.character(features) || length(features) == 0L || anyNA(features)) {
        .mastroAbort(
            "`features` must be feature IDs or positive integer row indices.",
            class = "mastro_error_input"
        )
    }
    bad <- setdiff(features, rNames)
    if (length(bad) > 0L) {
        .mastroAbort(
            .cliLiteral(sprintf(
                "Feature(s) not found: %s.", .formatExamples(bad)
            )),
            class = "mastro_error_input"
        )
    }
    unique(features)
}
