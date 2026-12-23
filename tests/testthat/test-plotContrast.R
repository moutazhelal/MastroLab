test_that("the contrast plots render volcano, interval and p-value plots", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)

    expect_error(plotVolcano(ex), class = "mastro_error_input")

    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"), verbose = FALSE
    )
    ex <- testANOVA(ex, group = "group", verbose = FALSE)

    pVol <- plotVolcano(ex)
    expect_s3_class(pVol, "ggplot")
    expect_equal(pVol$labels$x, "log2FC (treated - control)")
    expect_match(pVol$labels$title, "treated vs control")

    pCi <- plotEffects(ex, topN = 10L)
    expect_s3_class(pCi, "ggplot")
    expect_equal(pCi$labels$x, "log2FC (treated - control)")

    pHist <- plotPValues(ex, name = "anova")
    expect_s3_class(pHist, "ggplot")
    expect_error(
        plotVolcano(ex, name = "anova"),
        class = "mastro_error_input"
    )
    expect_error(
        plotEffects(ex, name = "anova"),
        class = "mastro_error_input"
    )
    expect_error(
        plotVolcano(ex, name = "missingName"),
        class = "mastro_error_input"
    )
    pCustom <- plotVolcano(ex, effectThreshold = 0.5, alpha = 0.10)
    expect_s3_class(pCustom, "ggplot")
})

test_that("the CI panel title states the stored confidence level", {
    skipIfFastTests()
    withr::local_seed(601)
    mk <- function(nPer, naAt = NULL) {
        mat <- matrix(
            rnorm(12 * 2 * nPer, 10, 0.5), nrow = 12,
            dimnames = list(
                paste0("F", seq_len(12)), paste0("S", seq_len(2 * nPer))
            )
        )
        if (!is.null(naAt)) {
            mat[1, naAt] <- NA_real_
        }
        cd <- data.frame(
            sampleType = "study", group = rep(c("A", "B"), each = nPer),
            row.names = colnames(mat)
        )
        x <- MastroExperiment(
            list(log2 = mat), colData = cd, scale = "log", verbose = FALSE
        )
        suppressWarnings(testContrast(
            x, contrast = c("B", "A"), method = "wilcoxon", verbose = FALSE
        ))
    }
    ## 4 v 4 exact Wilcoxon achieves 1 - 2/70 = 97.1%, not 95%.
    p4 <- plotEffects(mk(4L))
    expect_match(p4$labels$title, "97.1% CI", fixed = TRUE)
    expect_no_match(p4$labels$title, "95%", fixed = TRUE)
    ## 3 v 3: no finite interval exists, and the title does not claim one.
    p3 <- plotEffects(mk(3L))
    expect_no_match(p3$labels$title, "95%", fixed = TRUE)
    expect_match(p3$labels$title, "no confidence interval", fixed = TRUE)
    ## Mixed group sizes achieve different levels. 6 v 6: 19 of the 924
    ## arrangements have W <= 5, level 1 - 2 * 19/924 = 95.9%. 5 v 6 (one
    ## value missing): 7 of 462 have W <= 3, level 1 - 2 * 7/462 = 97.0%.
    xMix <- mk(6L, naAt = 1L)
    lv <- results(xMix, "B_vs_A")$ciLevel
    expect_equal(lv[1], 1 - 2 * 7 / 462)
    expect_equal(lv[2], 1 - 2 * 19 / 924)
    pMix <- plotEffects(xMix)
    expect_match(
        pMix$labels$title, "CI, achieved level 95.9%-97.0%", fixed = TRUE
    )
    ## limma: a plain 95% CI, read from the result.
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"), verbose = FALSE
    )
    expect_match(
        plotEffects(ex)$labels$title, "(95% CI)", fixed = TRUE
    )
})

test_that("the volcano subtitle reports the stored significant count", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"), verbose = FALSE
    )
    tbl <- results(ex, "treated_vs_control")
    meta <- S4Vectors::metadata(tbl)
    ok <- tbl$status == "ok"
    nBoth <- sum(tbl$adjPValue[ok] < 0.05 & abs(tbl$log2FC[ok]) >= 1)
    ## The fixture must separate the two counts, or the test proves nothing.
    expect_gt(meta$nSignificant, nBoth)

    sub <- oneLine(plotVolcano(ex)$labels$subtitle)
    expect_match(
        sub,
        sprintf("BH < 0.05: %d of %d tested", meta$nSignificant, sum(ok)),
        fixed = TRUE
    )
    expect_match(
        sub, sprintf("%d also with |log2FC| >= 1", nBoth), fixed = TRUE
    )
    ## A different threshold and alpha are named with their own counts.
    sub2 <- oneLine(plotVolcano(
        ex, effectThreshold = 0.5, alpha = 0.10
    )$labels$subtitle)
    n10 <- sum(tbl$adjPValue[ok] < 0.10)
    nBoth2 <- sum(tbl$adjPValue[ok] < 0.10 & abs(tbl$log2FC[ok]) >= 0.5)
    expect_match(sub2, sprintf("BH < 0.10: %d of", n10), fixed = TRUE)
    expect_match(
        sub2, sprintf("%d also with |log2FC| >= 0.5", nBoth2), fixed = TRUE
    )

    ## The default threshold of 1 applies to `log2FC` only: on a log
    ## layer of unrecorded base no effect threshold is applied or claimed.
    withr::local_seed(602)
    mat <- matrix(
        rnorm(40 * 12, 10, 0.5), nrow = 40,
        dimnames = list(paste0("F", seq_len(40)), paste0("S", seq_len(12)))
    )
    mat[1:6, 7:12] <- mat[1:6, 7:12] + 0.9
    cd <- data.frame(
        sampleType = "study", group = rep(c("A", "B"), each = 6),
        row.names = colnames(mat)
    )
    xDecl <- MastroExperiment(
        list(logged = mat), colData = cd, scale = "log", verbose = FALSE
    )
    xDecl <- testContrast(xDecl, contrast = c("B", "A"), verbose = FALSE)
    pDecl <- plotVolcano(xDecl)
    tDecl <- results(xDecl, "B_vs_A")
    nSigDecl <- S4Vectors::metadata(tDecl)$nSignificant
    expect_gt(nSigDecl, 0L)
    expect_equal(pDecl$labels$x, "logDiff (B - A)")
    expect_no_match(pDecl$labels$subtitle, "also with", fixed = TRUE)
    ## Every BH-significant feature is colored: none is dropped by a hidden
    ## |effect| >= 1 rule (the planted shift is 0.9 < 1).
    expect_equal(sum(pDecl$data$direction != "Not significant"), nSigDecl)
})

## The stored contrast most tests of this file draw, computed once per file
## (a test that changes `ex` changes its own copy).
sharedContrast <- new.env(parent = emptyenv())
contrastFixture <- function() {
    if (is.null(sharedContrast$ex)) {
        ex <- suppressWarnings(
            normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
        )
        ex <- transformValues(ex, method = "log", verbose = FALSE)
        sharedContrast$ex <- testContrast(
            ex, group = "group", contrast = c("treated", "control"),
            verbose = FALSE
        )
    }
    sharedContrast$ex
}

test_that("plotVolcano draws the stored contrast table unchanged", {
    skipIfFastTests()
    ex <- contrastFixture()
    tbl <- results(ex, "treated_vs_control")
    meta <- S4Vectors::metadata(tbl)
    p <- plotVolcano(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer from the stored table: every estimable feature, its
    ## effect, -log10 p, and its class (adjusted p < alpha and |log2FC| >= 1).
    ok <- tbl$status == "ok" & is.finite(tbl$pValue) & is.finite(tbl$log2FC)
    expect_identical(rownames(d), rownames(tbl)[ok])
    expect_equal(d$eff, tbl$log2FC[ok])
    expect_equal(d$negLog10P, -log10(tbl$pValue[ok]))
    up <- tbl$adjPValue[ok] < 0.05 & tbl$log2FC[ok] >= 1
    down <- tbl$adjPValue[ok] < 0.05 & tbl$log2FC[ok] <= -1
    expected <- ifelse(down, "Down in treated", "Not significant")
    expect_identical(d$direction, ifelse(up, "Up in treated", expected))
    ## Default generated titles name the contrast, method, and BH summary.
    expect_identical(p$labels$title, "treated vs control (limma)")
    expect_identical(p$labels$x, "log2FC (treated - control)")
    expect_match(
        p$labels$subtitle,
        sprintf("BH < 0.05: %d of %d tested", meta$nSignificant, sum(ok)),
        fixed = TRUE
    )
    ## `alpha` sets the significance cutoff.
    d10 <- plotData(plotVolcano(ex, alpha = 0.10, effectThreshold = 0.5))
    expect_equal(
        sum(d10$direction != "Not significant"),
        sum(tbl$adjPValue[ok] < 0.10 & abs(tbl$log2FC[ok]) >= 0.5)
    )
})

test_that("plotVolcano draws expected labels, counts, and class colors", {
    skipIfFastTests()
    ex <- contrastFixture()
    p <- plotVolcano(ex)
    d <- plotData(p)
    sig <- d[d$direction != "Not significant", ]
    strongest <- rownames(sig)[order(sig$pValue)]
    ## Labels: the 10 strongest colored features (fewer if fewer are
    ## colored), as their own layer.
    labLayer <- p$layers[[length(p$layers) - 2L]]
    expect_identical(labeled(labLayer), utils::head(strongest, 10L))
    expect_length(
        plotVolcano(ex, labels = 0, counts = FALSE)$layers, 3L
    )
    named <- plotVolcano(ex, labels = c("M0001", "M0002"), counts = FALSE)
    expect_identical(
        labeled(named$layers[[length(named$layers)]]), c("M0001", "M0002")
    )
    expect_error(
        plotVolcano(ex, labels = "M9999"), "M9999",
        class = "mastro_error_input"
    )
    ## Counts up and down, "up" in the numerator group's color and "down"
    ## in the denominator group's (groups by position: control, treated).
    ## Plain text in Bold; in a pill of that color, with text in the ink
    ## that reads on it, in the default style.
    pal <- mastroPalette()
    txt <- layerOf(plotVolcano(ex, style = "bold"), "GeomText")
    txt <- txt[vapply(txt, function(l) !is.null(l$aes_params$label), NA)]
    pills <- lapply(layerOf(p, "GeomLabel"), `[[`, "aes_params")
    expect_identical(
        vapply(pills, `[[`, "", "fill", USE.NAMES = FALSE), pal[1:2]
    )
    expect_identical(
        vapply(pills, `[[`, "", "colour", USE.NAMES = FALSE),
        unname(MastroLab:::.readableInk(pal[1:2]))
    )
    lbl <- vapply(txt, function(l) l$aes_params$label, "", USE.NAMES = FALSE)
    col <- vapply(txt, function(l) l$aes_params$colour, "", USE.NAMES = FALSE)
    nUp <- sum(d$direction == "Up in treated")
    nDown <- sum(d$direction == "Down in treated")
    expect_setequal(
        lbl,
        c(
            sprintf("%d higher in treated", nUp),
            sprintf("%d lower in treated", nDown)
        )
    )
    expect_identical(col[grepl("higher", lbl)], pal[2])
    expect_identical(col[grepl("lower", lbl)], pal[1])
    built <- ggplot2::ggplot_build(p)
    allFill <- unique(unlist(lapply(built$data[2:3], function(z) z$fill)))
    nsGray <- MastroLab:::.reservedColors[["notSignificant"]]
    expect_true(all(allFill %in% c(pal[1:2], nsGray)))
    ## `order` and `colors` move the group colors.
    pOrd <- plotVolcano(ex, order = c("treated", "control"))
    bOrd <- ggplot2::ggplot_build(pOrd)$data[[3L]]
    upFill <- unique(bOrd$fill[plotData(pOrd)$direction[
        plotData(pOrd)$direction != "Not significant"
    ] == "Up in treated"])
    expect_identical(upFill, pal[1])
    pCol <- plotVolcano(ex, colors = c(treated = "#000000"))
    bCol <- ggplot2::ggplot_build(pCol)$data[[3L]]
    expect_true("#000000" %in% bCol$fill)
    ## Defaults: square panel; no legend while the counts name the colors.
    expect_equal(p$theme$aspect.ratio, 1)
    expect_identical(p$theme$legend.position, "none")
    expect_identical(
        plotVolcano(ex, counts = FALSE)$theme$legend.position, "bottom"
    )
    expect_null(plotVolcano(ex, aspect = FALSE)$theme$aspect.ratio)
    expect_error(plotVolcano(ex, counts = NA), class = "mastro_error_input")
})

test_that("plotVolcano keeps feature names out of the room of the counts", {
    skipIfFastTests()
    skip_if_not_installed("ggrepel")
    ex <- contrastFixture()
    ## (One plot in the default style serves the three readings.)
    p <- plotVolcano(ex)
    y <- plotData(p)$negLog10P
    top <- max(y)
    ## With counts the names may not be placed above the highest point,
    ## where the counts are printed.
    lab <- layerOf(plotVolcano(ex, style = "bold"), "GeomTextRepel")[[1L]]
    expect_identical(lab$geom_params$ylim, c(NA, top))
    ## In the house styles the names start towards the middle of the
    ## plot, between the counts, and may rise 16% of the y range. On each
    ## side they start 0.4 of the widest effect from their points, or,
    ## where one of them would reach across the middle, all at the same
    ## place against it.
    own <- layerOf(p, "GeomTextRepel")[[1L]]
    expect_equal(own$geom_params$ylim[2L], top + 0.16 * diff(range(y)))
    expect_true(is.finite(own$geom_params$ylim[1L]))
    expect_identical(own$geom_params$direction, "y")
    named <- nzchar(own$data$feature)
    x <- own$data$log2FC[named]
    nudge <- own$position$x[named]
    reach <- 0.4 * max(abs(plotData(p)$log2FC))
    expect_true(all(sign(nudge) == -sign(x)))
    for (side in list(x < 0, x > 0)) {
        byReach <- isTRUE(all.equal(abs(nudge[side]), rep(reach, sum(side))))
        inColumn <- diff(range((x + nudge)[side])) < 1e-8
        expect_true(byReach || inColumn)
    }
    ## Without counts the names have no upper ceiling.
    free <- layerOf(plotVolcano(ex, counts = FALSE), "GeomTextRepel")[[1L]]
    expect_true(is.na(free$geom_params$ylim[2L]))
})

test_that("plotVolcano draws de-emphasized points under the others", {
    skipIfFastTests()
    ex <- contrastFixture()
    p <- plotVolcano(ex, labels = 0, counts = FALSE)
    built <- ggplot2::ggplot_build(p)
    ns <- MastroLab:::.reservedColors[["notSignificant"]]
    ## Layer 2: the not-significant points, with a gray edge; layer 3: the
    ## colored ones on top, with the Bold black edge.
    expect_true(all(built$data[[2L]]$fill == ns))
    expect_identical(unique(built$data[[2L]]$colour), "#a3a29c")
    expect_false(any(built$data[[3L]]$fill == ns))
    expect_identical(unique(built$data[[3L]]$colour), "#000000")
    expect_equal(
        nrow(built$data[[2L]]) + nrow(built$data[[3L]]), nrow(plotData(p))
    )
})

test_that("labels, highlight and counts leave plotData() unchanged", {
    skipIfFastTests()
    ex <- contrastFixture()
    bare <- plotData(plotVolcano(ex, labels = 0, counts = FALSE))
    full <- plotVolcano(
        ex, labels = 5, highlight = c("M0001", "M0003"), counts = TRUE
    )
    expect_identical(plotData(full), bare)
    ring <- layerOf(full, "GeomPoint")
    ring <- ring[[length(ring)]]
    expect_identical(ring$data$feature, c("M0001", "M0003"))
    expect_true(is.na(ring$aes_params$fill))
    expect_error(
        plotVolcano(ex, highlight = "nope"), "nope",
        class = "mastro_error_input"
    )
})

test_that("plotEffects draws the stored intervals of the top features", {
    ex <- contrastFixture()
    tbl <- results(ex, "treated_vs_control")
    p <- plotEffects(ex)
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## Known answer: the 15 estimable features with the smallest p-values,
    ## their stored effects and intervals, and BH significance.
    ok <- tbl$status == "ok" & is.finite(tbl$pValue) & is.finite(tbl$log2FC)
    okTbl <- tbl[ok, ]
    top <- rownames(okTbl)[order(okTbl$pValue)][1:15]
    expect_identical(rownames(d), top)
    expect_equal(d$eff, okTbl[top, "log2FC"])
    expect_equal(d$ciLow, okTbl[top, "ciLow"])
    expect_identical(
        d$sig, ifelse(okTbl[top, "adjPValue"] < 0.05, "BH < 0.05", "NS")
    )
    expect_identical(levels(d$feature), rev(top))
    expect_match(p$labels$title, "Top 15 features: treated vs control")
    expect_equal(nrow(plotData(plotEffects(ex, topN = 5L))), 5L)
    ## `alpha` is the cutoff.
    d2 <- plotData(plotEffects(ex, alpha = 0.01))
    expect_identical(
        d2$sig, ifelse(okTbl[top, "adjPValue"] < 0.01, "BH < 0.01", "NS")
    )
})

test_that("plotEffects colors direction by the groups' colors", {
    skipIfFastTests()
    ex <- contrastFixture()
    p <- plotEffects(ex)
    d <- plotData(p)
    built <- ggplot2::ggplot_build(p)
    pal <- mastroPalette()
    ns <- MastroLab:::.reservedColors[["notSignificant"]]
    ## The error bars (layer 2) are in data order.
    bars <- built$data[[2L]]
    want <- ifelse(d$sig == "NS", ns, ifelse(d$eff > 0, pal[2], pal[1]))
    expect_identical(bars$colour[order(bars$y)], want[order(as.integer(
        d$feature
    ))])
    ## Not-significant points come first, with the darker gray edge.
    if (any(d$sig == "NS")) {
        expect_identical(unique(built$data[[3L]]$colour), "#a3a29c")
    }
    expect_identical(unique(built$data[[4L]]$colour), "#000000")
    ## `order` swaps the colors; defaults: free shape, legend below.
    bOrd <- ggplot2::ggplot_build(plotEffects(ex, order = "treated"))
    up <- d$sig != "NS" & d$eff > 0
    expect_true(all(
        bOrd$data[[2L]]$colour[order(bOrd$data[[2L]]$y)][
            up[order(as.integer(d$feature))]
        ] == pal[1]
    ))
    expect_null(p$theme$aspect.ratio)
    expect_identical(p$theme$legend.position, "bottom")
    expect_error(
        plotEffects(ex, order = "nope"), "nope", class = "mastro_error_input"
    )
})

test_that("plotPValues draws every stored p-value against the uniform", {
    skipIfFastTests()
    ex <- contrastFixture()
    ex <- suppressWarnings(testANOVA(ex, group = "group", verbose = FALSE))
    tbl <- results(ex, "treated_vs_control")
    p <- plotPValues(ex)
    expect_s3_class(p, "ggplot")
    ok <- tbl$status == "ok" & is.finite(tbl$pValue)
    expect_identical(plotData(p), data.frame(pValue = tbl$pValue[ok]))
    expect_match(p$labels$subtitle, sprintf("%d estimable", sum(ok)))
    expect_s3_class(plotPValues(ex, name = "anova"), "ggplot")
    ## The bars take the first palette color, or the user's color.
    fillOf <- function(q) unique(ggplot2::ggplot_build(q)$data[[1L]]$fill)
    expect_identical(fillOf(p), mastroPalette()[1])
    expect_identical(fillOf(plotPValues(ex, colors = "#000000")), "#000000")
    expect_identical(
        fillOf(plotPValues(ex, palette = "okabeIto")), "#0072B2"
    )
    expect_null(p$theme$aspect.ratio)
})

test_that("plotPValues draws bins of 0.05 against their uniform null count", {
    ex <- suppressWarnings(normalizeSamples(
        filterFeatures(qcMetrics(exampleData(), verbose = FALSE),
                       verbose = FALSE),
        method = "pqn", verbose = FALSE
    ))
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    )
    tbl <- results(ex, "treated_vs_control")
    pv <- tbl$pValue[tbl$status == "ok" & is.finite(tbl$pValue)]
    n <- length(pv)
    ## These p-values do not span 0 to 1, so bins cut from their range
    ## would not be 0.05 wide.
    expect_lt(max(pv), 0.999)
    p <- plotPValues(ex)
    built <- ggplot2::ggplot_build(p)
    bars <- built$data[[1L]]
    ## Twenty fixed bins from 0 to 1, 0.05 wide, holding every p-value.
    expect_equal(bars$xmin, seq(0, 0.95, by = 0.05))
    expect_equal(bars$xmax - bars$xmin, rep(0.05, 20L))
    expect_equal(sum(bars$count), n)
    inBin <- cut(pv, seq(0, 1, by = 0.05), include.lowest = TRUE)
    expect_equal(bars$count, as.vector(table(inBin)))
    ## Under a uniform null each bin expects n times its width, n / 20: the
    ## dashed line, and the number the subtitle prints.
    isLine <- vapply(p$layers, function(l) {
        inherits(l$geom, "GeomHline")
    }, logical(1))
    expect_equal(built$data[[which(isLine)]]$yintercept, n * 0.05)
    expect_match(
        p$labels$subtitle, sprintf("uniform null %.1f/bin", n * 0.05),
        fixed = TRUE
    )
})

test_that("the contrast plots check their own arguments", {
    skipIfFastTests()
    ex <- contrastFixture()
    refuses <- function(expr, arg) {
        err <- expect_error(expr, class = "mastro_error_input")
        expect_match(conditionMessage(err), sprintf("`%s` must be", arg))
        expect_match(conditionMessage(err), "You gave", fixed = TRUE)
    }
    ## `alpha`: one number strictly between 0 and 1, as testContrast()
    ## takes it.
    for (a in list(2, 0, 1, -0.1, "a", NA_real_, c(0.01, 0.05), TRUE)) {
        refuses(plotVolcano(ex, alpha = a), "alpha")
        refuses(plotEffects(ex, alpha = a), "alpha")
    }
    ## `effectThreshold`: one number of at least 0, never made positive
    ## without a word.
    for (thr in list(-1, NA_real_, "a", c(0.5, 1), Inf)) {
        refuses(plotVolcano(ex, effectThreshold = thr), "effectThreshold")
    }
    expect_s3_class(plotVolcano(ex, effectThreshold = 0), "ggplot")
    ## `topN`: one whole number of at least 1.
    for (n in list(-1, 0, 1.5, "a", NA_integer_, c(5, 10))) {
        refuses(plotEffects(ex, topN = n), "topN")
    }
    expect_identical(nrow(plotData(plotEffects(ex, topN = 1))), 1L)
})
