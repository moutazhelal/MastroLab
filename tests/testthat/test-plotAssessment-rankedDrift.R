## Ranked assessment plots exercised on a ranked drift check (one batch of
## 8 pooled QCs, 6 held out) under strong drift, where "linear" is suggested,
## "loess" is in the top group and "none" is not.
rankedDriftFixture <- local({
    cache <- NULL
    function() {
        if (is.null(cache)) {
            x <- simulateMetabolomics(
                nFeatures = 80L, nSamplesPerGroup = 10L, nBatches = 1L,
                qcEvery = 3L, driftStrength = 0.6, nInternalStandards = 0L,
                includeBlanks = FALSE, includeDilutionSeries = FALSE,
                seed = 17L
            )
            cache <<- suppressWarnings(assessDrift(
                x, candidates = c("none", "linear", "loess"), nBoot = 10000L,
                seed = 3L, verbose = FALSE
            ))
        }
        cache
    }
})

## The state of each candidate, read from the stored table.
driftStates <- function(tbl, suggested) {
    isRef <- tbl$usesLabels | tbl$baselineOnly
    out <- ifelse(
        isRef, "Reference / labels",
        ifelse(tbl$inTopGroup, "Top group", "Other")
    )
    out[!is.na(suggested) & tbl$candidate %in% suggested] <- "Suggested"
    out
}

## The fill and shape of the points of each candidate state.
driftFills <- function(p) {
    built <- ggplot2::ggplot_build(p)
    hit <- vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), NA)
    do.call(rbind, lapply(which(hit), function(i) {
        d <- built$data[[i]]
        data.frame(group = d$group, fill = d$fill, shape = d$shape)
    }))
}

test_that("the fixture is ranked with three candidate states", {
    skipIfFastTests()
    res <- results(rankedDriftFixture(), "assessDrift")
    expect_true(res$ranked)
    expect_identical(res$suggested, "linear")
    expect_setequal(
        driftStates(res$table, res$suggested),
        c("Suggested", "Top group", "Other")
    )
})

test_that("plotAssessmentDifferences draws a ranked check unchanged", {
    skipIfFastTests()
    ex <- rankedDriftFixture()
    res <- results(ex, "assessDrift")
    tbl <- res$table
    p <- plotAssessmentDifferences(ex, "assessDrift")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ok <- tbl$status == "ok" & is.finite(tbl$diffFromBest) &
        is.finite(tbl$ciLower) & is.finite(tbl$ciUpper)
    expect_identical(d$candidate, tbl$candidate[ok])
    expect_equal(d$diffFromBest, tbl$diffFromBest[ok])
    expect_equal(d$ciLower, tbl$ciLower[ok])
    expect_equal(d$ciUpper, tbl$ciUpper[ok])
    expect_identical(d$role, driftStates(tbl[ok, ], res$suggested))
    shown <- sprintf("%s (T%d)", tbl$candidate[ok], tbl$complexity[ok])
    expect_identical(
        levels(d$displayLabel),
        shown[order(tbl$primaryScore[ok], decreasing = TRUE)]
    )
    expect_identical(
        p$labels$title,
        "Paired bootstrap differences from best (drift correction)"
    )
    expect_match(
        p$labels$subtitle,
        sprintf(
            "%d resamples; dashed line = %d%% margin", res$nResamples,
            round(100 * res$margin)
        ),
        fixed = TRUE
    )
    expect_identical(plotData(plotAssessmentDifferences(res)), d)
    ## Each interval in its state's color: suggested the first palette
    ## color, top group the second, other the reserved gray.
    pal <- mastroPalette()
    grey <- MastroLab:::.reservedColors[["notSignificant"]]
    want <- c(Suggested = pal[1], "Top group" = pal[2], Other = grey)
    built <- ggplot2::ggplot_build(p)
    bars <- built$data[[which(vapply(
        p$layers, function(l) inherits(l$geom, "GeomLinerange"), NA
    ))]]
    expect_identical(
        bars$colour[order(bars$y)],
        unname(want[as.character(d$role[order(as.integer(d$displayLabel))])])
    )
    pts <- layerOf(p, "GeomPoint")
    expect_length(pts, 2L)
    first <- built$data[[which(vapply(
        p$layers, function(l) identical(l, pts[[1L]]), NA
    ))]]
    expect_true(all(first$fill == grey))
    expect_identical(unique(first$colour), "#a3a29c")
    vl <- layerOf(p, "GeomVline")
    lty <- vapply(
        vl, function(l) l$aes_params$linetype, "", USE.NAMES = FALSE
    )
    expect_identical(sort(lty), c("dashed", "dotted"))
    expect_equal(vl[[which(lty == "dashed")]]$data$xintercept, res$marginAbs)
    expect_true(all(driftFills(p)$shape %in% MastroLab:::.fillableShapes))
    pCol <- plotAssessmentDifferences(
        ex, "assessDrift", colors = c(Suggested = "#000000")
    )
    expect_true("#000000" %in% driftFills(pCol)$fill)
    expect_error(
        plotAssessmentDifferences(
            ex, "assessDrift", colors = c(Best = "#000000")
        ),
        "Best", class = "mastro_error_input"
    )
    expect_identical(p$theme$legend.position, "bottom")
    ## One universal option of each kind changes the plot; a wrong value is
    ## a classed error.
    pOpt <- plotAssessmentDifferences(
        ex, "assessDrift", title = "My title", legend = "none",
        aspect = 0.5, xlim = c(0, 1)
    )
    expect_identical(pOpt$labels$title, "My title")
    expect_identical(pOpt$theme$legend.position, "none")
    expect_equal(pOpt$theme$aspect.ratio, 0.5)
    expect_equal(pOpt$coordinates$limits$x, c(0, 1))
    expect_null(p$theme$aspect.ratio)
    expect_error(
        plotAssessmentDifferences(ex, "assessDrift", legend = "middle"),
        class = "mastro_error_input"
    )
    ## At 84 mm the x title is wrapped, the words unchanged.
    pSmall <- plotAssessmentDifferences(
        ex, "assessDrift", spec = "metabolomics"
    )
    expect_gt(length(strsplit(pSmall$labels$x, "\n")[[1L]]), 1L)
    expect_identical(
        gsub("\\s+", " ", pSmall$labels$x),
        "Difference from best in held-out QC RSD (%) (95% CI)"
    )
})

test_that("plotAssessmentSummary draws a ranked check unchanged", {
    skipIfFastTests()
    ex <- rankedDriftFixture()
    res <- results(ex, "assessDrift")
    tbl <- res$table
    p <- plotAssessmentSummary(ex, "assessDrift")
    d <- plotData(p)
    ok <- tbl$status == "ok" & is.finite(tbl$primaryScore)
    expect_identical(d$candidate, tbl$candidate[ok])
    expect_equal(d$primaryScore, tbl$primaryScore[ok])
    expect_identical(d$role, driftStates(tbl[ok, ], res$suggested))
    shown <- sprintf("%s (T%d)", tbl$candidate[ok], tbl$complexity[ok])
    expect_identical(
        levels(d$displayLabel),
        shown[order(tbl$primaryScore[ok], decreasing = TRUE)]
    )
    expect_identical(
        p$labels$title, "Assessment summary: Drift correction"
    )
    expect_identical(oneLine(p$labels$subtitle), oneLine(res$summary))
    expect_identical(p$labels$x, "Held-out QC RSD (%)")
    pal <- mastroPalette()
    grey <- MastroLab:::.reservedColors[["notSignificant"]]
    built <- ggplot2::ggplot_build(p)
    pts <- which(vapply(
        p$layers, function(l) inherits(l$geom, "GeomPoint"), NA
    ))
    expect_true(all(built$data[[pts[1L]]]$fill == grey))
    expect_identical(unique(built$data[[pts[1L]]]$colour), "#a3a29c")
    expect_setequal(unique(built$data[[pts[2L]]]$fill), pal[1:2])
    expect_identical(p$theme$legend.position, "bottom")
})
