## One function per plot. Shared assessments for this file: drift (ranked:
## suggested and top group), normalization (unranked: other, and a
## baseline-only reference), and transformation (unranked diagnostic).
assessFixture <- local({
    cache <- NULL
    function() {
        if (is.null(cache)) {
            ex <- assessDrift(
                exampleData(), candidates = c("none", "linear", "loess"),
                nBoot = 60L, seed = 7L, verbose = FALSE
            )
            ex <- assessNormalization(
                ex, candidates = c("none", "totalSum", "median", "pqn", "mdfc"),
                verbose = FALSE
            )
            cache <<- assessTransformation(
                ex, candidates = c("none", "log", "glog"), nBoot = 60L,
                seed = 8L, verbose = FALSE
            )
        }
        cache
    }
})

mappingLabel <- function(x) {
    s <- sub("^~", "", deparse1(x))
    s <- sub('^\\.data\\[\\["([^"]+)"\\]\\]$', "\\1", s)
    sub("^\\.data\\$", "", s)
}

test_that("the assessment plots draw purely from stored results", {
    skipIfFastTests()
    ex <- assessFixture()

    ## 1. Drift: summary, differences, rle, rsd
    pSum <- plotAssessmentSummary(ex, "assessDrift")
    ## exampleData() holds 5 QCs per batch, so drift is ranked and its
    ## difference intervals are drawn as stored.
    expect_true(results(ex, "assessDrift")$ranked)
    pDrift <- plotAssessmentDifferences(ex, "assessDrift")
    drTbl <- results(ex, "assessDrift")$table
    scoredDr <- drTbl[drTbl$status == "ok" & is.finite(drTbl$ciLower), ]
    drawnDr <- pDrift$data[match(scoredDr$candidate, pDrift$data$candidate), ]
    expect_equal(drawnDr$diffFromBest, scoredDr$diffFromBest)
    expect_equal(drawnDr$ciLower, scoredDr$ciLower)
    expect_equal(drawnDr$ciUpper, scoredDr$ciUpper)
    ## With 3 QCs per batch none can be held out: drift is unranked and has
    ## no difference intervals to draw.
    short <- assessDrift(
        threeQCExampleData(), candidates = c("none", "linear", "loess"),
        nBoot = 60L, seed = 7L, verbose = FALSE
    )
    expect_error(
        plotAssessmentDifferences(short, "assessDrift"),
        class = "mastro_error_requirement"
    )
    ## The transformation check reports diagnostic metrics only: it stores
    ## no difference intervals, so there is nothing to draw.
    expect_error(
        plotAssessmentDifferences(ex, "assessTransformation"),
        "requires a ranked assessment", class = "mastro_error_requirement"
    )
    pRle <- plotAssessmentRLE(ex, "assessDrift")
    expect_s3_class(pSum, "ggplot")
    expect_s3_class(pRle, "ggplot")
    expect_gt(nrow(pSum$data), 0L)

    ## What is drawn is the stored result; the transformation's table has no
    ## difference and no interval.
    trTbl <- results(ex, "assessTransformation")$table
    expect_false(any(is.finite(trTbl$diffFromBest)))
    expect_false(any(is.finite(trTbl$ciLower)))
    expect_false(any(is.finite(trTbl$ciUpper)))
    ## RLE: the stored per-sample summaries.
    rleStored <- results(ex, "assessDrift")$plotData$rleSummary
    expect_equal(pRle$data$rleMedian, rleStored$rleMedian)
    expect_equal(pRle$data$method, rleStored$method)

    ## 2. Normalization (unranked): summary, symmetry, disagreement, rle
    pNormSum <- plotAssessmentSummary(ex, "assessNormalization")
    pSym <- plotSymmetry(ex, "assessNormalization")
    pDis <- plotDisagreement(ex, "assessNormalization")
    pRsd <- plotAssessmentRSD(ex, "assessNormalization")
    expect_s3_class(pNormSum, "ggplot")
    expect_s3_class(pSym, "ggplot")
    expect_s3_class(pDis, "ggplot")
    expect_s3_class(pRsd, "ggplot")
    expect_error(
        plotAssessmentDifferences(ex, "assessNormalization"),
        class = "mastro_error_requirement"
    )
    nRes <- results(ex, "assessNormalization")
    expect_equal(
        pSym$data$symmetryFactor, nRes$plotData$symmetryData$symmetryFactor
    )
    disStored <- nRes$plotData$disagreementData
    expect_equal(pDis$data$disagreementPct, disStored$disagreementPct)
    curves <- nRes$plotData$rsdCurves
    expect_equal(
        pRsd$data$rsd, unlist(curves[unique(pRsd$data$candidate)],
                              use.names = FALSE)
    )

    ## 3. Transformation: meanSD decile profile (reuse ex assessed above)
    pMeanSd <- plotMeanSD(ex, "assessTransformation")
    expect_s3_class(pMeanSd, "ggplot")
    expect_true(all(c("decile", "medianQCSD") %in% colnames(pMeanSd$data)))
    expect_equal(
        pMeanSd$data$medianQCSD,
        results(ex, "assessTransformation")$plotData$decileProfiles$medianQCSD
    )

    ## 4. Scaling: unranked trade-off scatter
    exLog <- transformValues(ex, method = "log", verbose = FALSE)
    exLog <- assessScaling(
        exLog,
        candidates = c("none", "center", "pareto", "auto"),
        verbose = FALSE
    )
    pSc <- plotAssessmentSummary(exLog, "assessScaling")
    expect_s3_class(pSc, "ggplot")
    scTbl <- results(exLog, "assessScaling")$table
    expect_equal(
        pSc$data$pc12VarPct,
        scTbl$pc12VarPct[match(pSc$data$candidate, scTbl$candidate)]
    )
    expect_error(
        plotSymmetry(exLog, "assessScaling"),
        class = "mastro_error_requirement"
    )
})

test_that("an unranked step keeps the catalog's order", {
    skipIfFastTests()
    ## The candidates are given in an order that differs from the method
    ## catalog's; the unranked summary must neither follow the user's
    ## order by accident nor sort by an unvalidated criterion (study RLE
    ## offset is not used to rank normalizations).
    ex <- assessNormalization(
        exampleData(), candidates = c("pqn", "mdfc", "totalSum", "median"),
        verbose = FALSE
    )
    p <- plotAssessmentSummary(ex, "assessNormalization")
    catalog <- vapply(
        MastroLab:::.registryEntries("normalization"), `[[`, "", "id"
    )
    drawnOrder <- sub(" \\(T[0-9]\\)$", "", levels(p$data$displayLabel))
    ## Listed top to bottom in catalog order (ggplot draws the first level
    ## at the bottom, so the levels run in reverse).
    expect_equal(
        rev(drawnOrder), catalog[catalog %in% drawnOrder]
    )
    tbl <- results(ex, "assessNormalization")$table
    shown <- p$data[match(tbl$candidate, p$data$candidate), ]
    expect_equal(shown$metricValue, tbl[[p$data$metricColumn[1L]]])
    expect_match(oneLine(p$labels$x), "does not rank", fixed = TRUE)
})

test_that("the RLE panel is drawn along injection order", {
    skipIfFastTests()
    ex <- assessNormalization(
        exampleData(), candidates = c("none", "median"), verbose = FALSE
    )
    p <- plotAssessmentRLE(ex, "assessNormalization")
    inj <- SummarizedExperiment::colData(exampleData())$injectionOrder
    stored <- results(ex, "assessNormalization")$plotData$rleSummary
    expect_equal(stored$injectionOrder, rep(as.numeric(inj), 2L))
    expect_equal(mappingLabel(p$mapping$x), "injectionOrder")
    expect_equal(p$labels$x, "Injection order")
    ## Without an injection order, the column index, labeled as such.
    noInj <- exampleData()
    SummarizedExperiment::colData(noInj)$injectionOrder <- NULL
    noInj <- assessNormalization(
        noInj, candidates = c("none", "median"), verbose = FALSE
    )
    p2 <- plotAssessmentRLE(noInj, "assessNormalization")
    expect_equal(mappingLabel(p2$mapping$x), "sampleIndex")
    expect_match(p2$labels$x, "column index", fixed = TRUE)
})

test_that("an unranked imputation assessment draws its summary only", {
    skipIfFastTests()
    ## Fewer than 20 masking repeats give diagnostic scores without ranking.
    ## The summary panel draws the stored masked-value error of
    ## each candidate, in catalog order, as a diagnostic that does not
    ## rank, with the stored reason (the other plots refuse it: see "each
    ## plot but the summary refuses an unranked imputation").
    x <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, seed = 5L,
        nInternalStandards = 0L
    )
    ex <- assessImputation(
        x, candidates = c("mean", "min", "halfMin"), nRepeats = 5L,
        seed = 1L, verbose = FALSE
    )
    res <- results(ex, "assessImputation")
    expect_false(res$ranked)
    p <- plotAssessmentSummary(ex, "assessImputation")
    tbl <- res$table
    shown <- p$data[match(tbl$candidate, p$data$candidate), ]
    expect_equal(shown$metricValue, tbl$medianFeatureLog2RMSE)
    expect_equal(unique(p$data$metricColumn), "medianFeatureLog2RMSE")
    expect_match(
        oneLine(p$labels$x), "Masked-value error (median log2 RMSE)",
        fixed = TRUE
    )
    expect_match(oneLine(p$labels$x), "does not rank", fixed = TRUE)
    squash <- function(s) gsub("\\s+", " ", s)
    expect_equal(squash(p$labels$subtitle), squash(res$summary))
    catalog <- vapply(
        MastroLab:::.registryEntries("imputation"), `[[`, "", "id"
    )
    drawn <- rev(sub(" \\(T[0-9]\\)$", "", levels(p$data$displayLabel)))
    expect_equal(drawn, catalog[catalog %in% drawn])
})

## One function per plot. Shared helpers below reuse
## `assessFixture()` defined at the top of the file.

## The state of each candidate, read from the stored table: excluded from
## ranking (group labels or baseline only), the suggested method, the rest
## of the top group, the others.
storedStates <- function(tbl, suggested) {
    isRef <- tbl$usesLabels | tbl$baselineOnly
    out <- ifelse(
        isRef, "Reference / labels",
        ifelse(tbl$inTopGroup, "Top group", "Other")
    )
    out[!is.na(suggested) & tbl$candidate %in% suggested] <- "Suggested"
    out
}

## One universal option of each kind changes the plot (a text one, the
## legend, the panel shape, a limit); a wrong value is a classed error. The
## options themselves are tested in test-figureOptions.R. Every plot of this
## family has a free panel by default.
expectUniversalOptions <- function(fn, ...) {
    p <- fn(
        ..., title = "My title", legend = "none", aspect = 0.5,
        xlim = c(0, 1)
    )
    expect_identical(p$labels$title, "My title")
    expect_identical(p$theme$legend.position, "none")
    expect_equal(p$theme$aspect.ratio, 0.5)
    expect_equal(p$coordinates$limits$x, c(0, 1))
    expect_null(fn(...)$theme$aspect.ratio)
    expect_error(fn(..., legend = "middle"), class = "mastro_error_input")
}

## The fill of the points of each candidate state, from the built plot.
fillByState <- function(p) {
    built <- ggplot2::ggplot_build(p)
    hit <- vapply(p$layers, function(l) inherits(l$geom, "GeomPoint"), NA)
    rows <- do.call(rbind, lapply(which(hit), function(i) {
        d <- built$data[[i]]
        data.frame(group = d$group, fill = d$fill, shape = d$shape)
    }))
    rows
}

test_that("plotAssessmentDifferences draws the stored intervals unchanged", {
    skipIfFastTests()
    ex <- assessFixture()
    res <- results(ex, "assessTransformation")
    tbl <- res$table
    ## The transformation check reports diagnostic metrics only: it stores no
    ## difference and no interval, so its differences plot is
    ## refused with the stored reason, from `x` as from the object. The
    ## ranked plot is checked on a ranked drift check
    ## (test-plotAssessment-rankedDrift.R).
    err <- expect_error(
        plotAssessmentDifferences(ex, "assessTransformation"),
        class = "mastro_error_requirement"
    )
    expect_match(
        oneLine(conditionMessage(err)), "requires a ranked assessment",
        fixed = TRUE
    )
    expect_match(
        oneLine(conditionMessage(err)), "shows numbers only", fixed = TRUE
    )
    expect_false(res$ranked)
    expect_false(any(is.finite(tbl$diffFromBest)))
    expect_false(any(is.finite(tbl$ciLower) | is.finite(tbl$ciUpper)))
    expect_identical(res$nResamples, 0L)
    ## A mastroAssessment object is refused as it is.
    expect_error(
        plotAssessmentDifferences(res), class = "mastro_error_requirement"
    )
})

test_that("plotAssessmentDifferences colors candidates by their state", {
    skipIfFastTests()
    ex <- assessFixture()
    res <- results(ex, "assessTransformation")
    ## The transformation check ranks nothing: no candidate has a state to
    ## color, so the plot is refused whatever the colors asked for. The
    ## colors of a ranked plot are checked on a ranked drift check
    ## (test-plotAssessment-rankedDrift.R).
    expect_false(res$ranked)
    expect_identical(res$marginAbs, NA_real_)
    expect_error(
        plotAssessmentDifferences(
            ex, "assessTransformation", colors = c(Suggested = "#000000")
        ),
        "requires a ranked assessment", class = "mastro_error_requirement"
    )
    expect_error(
        plotAssessmentDifferences(
            ex, "assessTransformation", colors = c(Best = "#000000")
        ),
        "requires a ranked assessment", class = "mastro_error_requirement"
    )
    expect_error(
        plotAssessmentDifferences(ex, "assessTransformation", legend = "none"),
        "requires a ranked assessment", class = "mastro_error_requirement"
    )
})

test_that("plotAssessmentDifferences refuses what it cannot draw", {
    skipIfFastTests()
    ex <- assessFixture()
    expect_error(
        plotAssessmentDifferences(ex, "assessNormalization"),
        class = "mastro_error_requirement"
    )
    x <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, seed = 5L,
        nInternalStandards = 0L
    )
    imp <- assessImputation(
        x, candidates = c("mean", "min", "halfMin"), nRepeats = 5L,
        seed = 1L, verbose = FALSE
    )
    err <- expect_error(
        plotAssessmentDifferences(imp, "assessImputation"),
        class = "mastro_error_requirement"
    )
    expect_match(conditionMessage(err), "unranked")
    expect_match(
        conditionMessage(err), "plotAssessmentSummary()", fixed = TRUE
    )
})

test_that("plotAssessmentSummary draws a ranked assessment unchanged", {
    skipIfFastTests()
    ex <- assessFixture()
    res <- results(ex, "assessTransformation")
    tbl <- res$table
    p <- plotAssessmentSummary(ex, "assessTransformation")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## The transformation check reports diagnostic metrics only: its
    ## summary is drawn as a diagnostic that does not rank, the decile SD
    ## CV of every candidate, in the method catalog's order. The ranked
    ## summary is checked on a ranked drift check
    ## (test-plotAssessment-rankedDrift.R).
    ok <- tbl$status == "ok" & is.finite(tbl$decileSDCV)
    expect_setequal(d$candidate, tbl$candidate[ok])
    expect_identical(unique(d$metricColumn), "decileSDCV")
    expect_equal(
        d$metricValue, tbl$decileSDCV[match(d$candidate, tbl$candidate)]
    )
    expect_identical(
        d$role,
        storedStates(tbl[match(d$candidate, tbl$candidate), ], NA_character_)
    )
    catalog <- vapply(
        MastroLab:::.registryEntries("transformation"), `[[`, "", "id"
    )
    drawn <- rev(sub(" \\(T[0-9]\\)$", "", levels(d$displayLabel)))
    expect_equal(drawn, catalog[catalog %in% drawn])
    expect_identical(
        p$labels$title, "Diagnostic summary: Transformation (unranked)"
    )
    squash <- function(s) gsub("\\s+", " ", s)
    expect_identical(squash(p$labels$subtitle), squash(res$summary))
    expect_identical(
        oneLine(p$labels$x),
        paste(
            "Variance stability across intensity deciles (CV)",
            "(diagnostic only -- does not rank)"
        )
    )
    ## No state but "Other", in the reserved gray with its edge, and no
    ## legend for a single state.
    grey <- MastroLab:::.reservedColors[["notSignificant"]]
    built <- ggplot2::ggplot_build(p)
    pts <- which(vapply(
        p$layers, function(l) inherits(l$geom, "GeomPoint"), NA
    ))
    expect_true(all(built$data[[pts[1L]]]$fill == grey))
    expect_identical(unique(built$data[[pts[1L]]]$colour), "#a3a29c")
    expect_identical(nrow(built$data[[pts[2L]]]), 0L)
    expect_identical(p$theme$legend.position, "none")
    expectUniversalOptions(
        plotAssessmentSummary, x = ex, result = "assessTransformation"
    )
})

test_that("plotAssessmentSummary draws an unranked step as diagnostics", {
    skipIfFastTests()
    ex <- assessFixture()
    res <- results(ex, "assessNormalization")
    tbl <- res$table
    p <- plotAssessmentSummary(ex, "assessNormalization")
    d <- plotData(p)
    expect_identical(d$candidate, tbl$candidate)
    expect_equal(d$metricValue, tbl[[d$metricColumn[1L]]])
    expect_identical(d$role, storedStates(tbl, NA_character_))
    expect_match(oneLine(p$labels$x), "does not rank", fixed = TRUE)
    ## The baseline-only reference takes the palette's third color (the
    ## order is fixed: suggested, top group, reference), the others gray.
    pal <- mastroPalette()
    states <- fillByState(p)
    expect_setequal(
        unique(states$fill),
        c(pal[3], MastroLab:::.reservedColors[["notSignificant"]])
    )
    pCol <- plotAssessmentSummary(
        ex, "assessNormalization", colors = c(Other = "#000000")
    )
    expect_true("#000000" %in% fillByState(pCol)$fill)
    ## A single state names nothing: no legend by default.
    one <- assessNormalization(
        exampleData(), candidates = c("median", "pqn"), verbose = FALSE
    )
    pOne <- plotAssessmentSummary(one)
    expect_identical(unique(plotData(pOne)$role), "Other")
    expect_identical(pOne$theme$legend.position, "none")
    expect_identical(
        plotAssessmentSummary(one, legend = "right")$theme$legend.position,
        "right"
    )
})

test_that("plotAssessmentSummary draws the scaling trade-off", {
    skipIfFastTests()
    ex <- assessFixture()
    exLog <- transformValues(ex, method = "log", verbose = FALSE)
    exLog <- assessScaling(
        exLog, candidates = c("none", "center", "pareto", "auto"),
        verbose = FALSE
    )
    tbl <- results(exLog, "assessScaling")$table
    p <- plotAssessmentSummary(exLog, "assessScaling")
    d <- plotData(p)
    ok <- tbl$status == "ok" & is.finite(tbl$pc12VarPct) &
        is.finite(tbl$loadingGini)
    expect_identical(d, as.data.frame(tbl[ok, , drop = FALSE]))
    expect_match(p$labels$title, "Scaling trade-off", fixed = TRUE)
    ## Every candidate is named next to its point; one color, the
    ## palette's first or the user's.
    txt <- layerOf(p, "GeomText")
    if (length(txt) == 0L) {
        txt <- layerOf(p, "GeomTextRepel")
    }
    expect_identical(txt[[1L]]$data$candidate, d$candidate)
    expect_identical(unique(fillByState(p)$fill), mastroPalette()[1])
    expect_identical(
        unique(fillByState(plotAssessmentSummary(
            exLog, "assessScaling", colors = "#000000"
        ))$fill),
        "#000000"
    )
    expectUniversalOptions(
        plotAssessmentSummary, x = exLog, result = "assessScaling"
    )
})

test_that("assessment titles and subtitles fit the width of the figure", {
    skipIfFastTests()
    ## The drift summary's subtitle (207 characters) is wrapped by the
    ## figure core to the width of the figure (measured on the drawn
    ## figure; the rule itself is tested in test-figureFit.R).
    ex <- assessFixture()
    res <- results(ex, "assessDrift")
    p <- plotAssessmentSummary(ex, "assessDrift", spec = "metabolomics")
    sub <- strsplit(p$labels$subtitle, "\n", fixed = TRUE)[[1L]]
    expect_gt(length(sub), 1L)
    cutOff <- grep("^cut", figureMisfits(p, "metabolomics"), value = TRUE)
    expect_identical(cutOff, character())
    expect_identical(oneLine(p$labels$subtitle), oneLine(res$summary))
    ## The default figure (150 mm) uses its whole width: fewer, longer
    ## lines than at a narrow journal column width.
    pDef <- plotAssessmentSummary(ex, "assessDrift")
    lines <- strsplit(pDef$labels$subtitle, "\n", fixed = TRUE)[[1L]]
    expect_lt(length(lines), length(sub))
    expect_gt(max(nchar(lines)), 76)
    expect_identical(figureMisfits(pDef, figureSpec()), character())
    expect_identical(oneLine(pDef$labels$y), "Candidate (complexity tier)")
})

test_that("assessment axis titles fit the panel", {
    skipIfFastTests()
    ## The symmetry plot's y title (48 characters, 10 pt bold, about 235 pt
    ## long) would run into its subtitle at the default size, so it is wrapped
    ## to the height of the panel, the words unchanged.
    ex <- assessFixture()
    p <- plotSymmetry(ex, "assessNormalization")
    y <- strsplit(p$labels$y, "\n", fixed = TRUE)[[1L]]
    expect_length(y, 2L)
    expect_identical(
        paste(y, collapse = " "),
        "Symmetry factor (above / below modal log2 ratio)"
    )
    expect_identical(figureMisfits(p, figureSpec()), character())
    ## The transformation check ranks nothing, so it has no differences plot at
    ## any size; the wrapping of that plot's x title at 84 mm is checked on a
    ## ranked drift check (test-plotAssessment-rankedDrift.R).
    expect_error(
        plotAssessmentDifferences(
            ex, "assessTransformation", spec = "metabolomics"
        ),
        "requires a ranked assessment", class = "mastro_error_requirement"
    )
})

test_that("plotAssessmentRLE draws the stored RLE summaries unchanged", {
    skipIfFastTests()
    ex <- assessFixture()
    stored <- results(ex, "assessDrift")$plotData$rleSummary
    p <- plotAssessmentRLE(ex, "assessDrift")
    expect_s3_class(p, "ggplot")
    expect_identical(plotData(p), as.data.frame(stored))
    expect_identical(mappingLabel(p$mapping$x), "injectionOrder")
    expect_identical(
        p$labels$title, "Relative Log Expression across candidates (drift)"
    )
    expect_identical(p$labels$y, "Relative log2 expression")
})

test_that("plotAssessmentRLE colors sample roles and draws `samples`", {
    skipIfFastTests()
    ex <- assessFixture()
    p <- plotAssessmentRLE(ex, "assessDrift")
    d <- plotData(p)
    pal <- mastroPalette()
    rc <- MastroLab:::.reservedColors
    built <- ggplot2::ggplot_build(p)
    pts <- which(vapply(
        p$layers, function(l) inherits(l$geom, "GeomPoint"), NA
    ))
    ## Blanks first, in the reserved gray with the darker gray edge; the
    ## other roles on top: study samples in the first palette color,
    ## dilution QCs in the third, pooled QCs in the reserved near-black.
    blanks <- built$data[[pts[1L]]]
    expect_identical(nrow(blanks), sum(d$sampleType == "processBlank"))
    expect_true(all(blanks$fill == rc[["processBlank"]]))
    expect_identical(unique(blanks$colour), "#908f89")
    others <- built$data[[pts[2L]]]
    expect_setequal(
        unique(others$fill), c(pal[1], pal[3], rc[["pooledQC"]])
    )
    expect_true(all(
        c(blanks$shape, others$shape) %in% MastroLab:::.fillableShapes
    ))
    expect_identical(nrow(blanks) + nrow(others), nrow(d))
    ## `samples` draws the named sample types only; the data stay whole.
    pStudy <- plotAssessmentRLE(ex, "assessDrift", samples = "study")
    expect_identical(plotData(pStudy), d)
    bStudy <- ggplot2::ggplot_build(pStudy)
    expect_identical(nrow(bStudy$data[[pts[1L]]]), 0L)
    expect_identical(
        nrow(bStudy$data[[pts[2L]]]), sum(d$sampleType == "study")
    )
    expect_error(
        plotAssessmentRLE(ex, "assessDrift", samples = "nope"), "nope",
        class = "mastro_error_input"
    )
    ## `colors` names sample roles.
    pCol <- plotAssessmentRLE(ex, "assessDrift", colors = c(study = "#000000"))
    expect_true("#000000" %in% fillByState(pCol)$fill)
    expect_error(
        plotAssessmentRLE(ex, "assessDrift", colors = c(blank = "#000000")),
        "blank", class = "mastro_error_input"
    )
    expect_identical(p$theme$legend.position, "bottom")
    expectUniversalOptions(plotAssessmentRLE, x = ex, result = "assessDrift")
})

test_that("each plot but the summary refuses an unranked imputation", {
    skipIfFastTests()
    x <- simulateMetabolomics(
        nFeatures = 40L, nSamplesPerGroup = 6L, seed = 5L,
        nInternalStandards = 0L
    )
    imp <- assessImputation(
        x, candidates = c("mean", "min", "halfMin"), nRepeats = 5L,
        seed = 1L, verbose = FALSE
    )
    fns <- list(
        plotAssessmentDifferences = plotAssessmentDifferences,
        plotAssessmentRLE = plotAssessmentRLE,
        plotAssessmentRSD = plotAssessmentRSD,
        plotMeanSD = plotMeanSD,
        plotSymmetry = plotSymmetry,
        plotDisagreement = plotDisagreement
    )
    for (nm in names(fns)) {
        err <- expect_error(
            fns[[nm]](imp, "assessImputation"),
            class = "mastro_error_requirement"
        )
        expect_match(conditionMessage(err), "unranked", info = nm)
        expect_match(conditionMessage(err), nm, fixed = TRUE, info = nm)
        expect_match(
            conditionMessage(err), "plotAssessmentSummary()", fixed = TRUE,
            info = nm
        )
    }
    expect_s3_class(plotAssessmentSummary(imp, "assessImputation"), "ggplot")
})

test_that("plotAssessmentRSD draws the stored QC RSD curves unchanged", {
    skipIfFastTests()
    ex <- assessFixture()
    curves <- results(ex, "assessDrift")$plotData$rsdCurves
    p <- plotAssessmentRSD(ex, "assessDrift")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    ## One row per stored value, its cumulative share of the features.
    expect_identical(d$candidate, rep(names(curves), lengths(curves)))
    expect_equal(d$rsd, unlist(curves, use.names = FALSE))
    expect_equal(
        d$ecdfPct,
        unlist(lapply(curves, function(v) 100 * seq_along(v) / length(v)),
               use.names = FALSE)
    )
    expect_identical(
        oneLine(p$labels$title),
        "Cumulative within-batch QC RSD distribution (drift)"
    )
    expect_identical(oneLine(p$labels$x), "Within-batch QC RSD (%)")
    ## Candidates take palette colors by position in their sorted names;
    ## `colors` names candidates. Multi-batch drift stores within-batch RSD
    ## so the run-wide 30% mQACC dashed line is omitted (while run-wide checks
    ## such as assessNormalization keep it).
    pal <- mastroPalette()
    built <- ggplot2::ggplot_build(p)$data[[1L]]
    lv <- sort(names(curves))
    byCand <- unique(data.frame(
        candidate = lv[built$group], colour = built$colour
    ))
    expect_identical(byCand$colour[match(lv, byCand$candidate)], pal[1:3])
    expect_length(layerOf(p, "GeomVline"), 0L)
    pNorm <- plotAssessmentRSD(ex, "assessNormalization")
    ref <- layerOf(pNorm, "GeomVline")[[1L]]
    expect_equal(ref$data$xintercept, 30)
    expect_identical(ref$aes_params$linetype, "dashed")
    pCol <- plotAssessmentRSD(ex, "assessDrift", colors = c(loess = "#000000"))
    expect_true("#000000" %in% ggplot2::ggplot_build(pCol)$data[[1L]]$colour)
    expect_error(
        plotAssessmentRSD(ex, "assessDrift", colors = c(nope = "#000000")),
        "nope", class = "mastro_error_input"
    )
    ## Default x range spans 0 to the largest RSD (at least 35, at most
    ## 100) unless `xlim` is given.
    expect_equal(p$coordinates$limits$x, c(0, max(35, max(d$rsd))))
    expect_identical(p$theme$legend.position, "bottom")
    expectUniversalOptions(plotAssessmentRSD, x = ex, result = "assessDrift")
})

test_that("plotAssessmentRSD repeats colors beyond the palette and warns", {
    skipIfFastTests()
    ## More groups than palette colors repeat colors and warn. A default
    ## normalization assessment stores 14 curves; the MastroLab palette has
    ## 8 colors.
    ex <- suppressWarnings(assessNormalization(exampleData(), verbose = FALSE))
    n <- length(results(ex, "assessNormalization")$plotData$rsdCurves)
    expect_gt(n, 8L)
    expect_warning(
        plotAssessmentRSD(ex, "assessNormalization"),
        class = "mastro_warning_input"
    )
    expect_no_warning(plotAssessmentRSD(
        ex, "assessNormalization", palette = "viridis"
    ))
})

test_that("plotMeanSD draws the stored decile profiles unchanged", {
    skipIfFastTests()
    ex <- assessFixture()
    stored <- results(ex, "assessTransformation")$plotData$decileProfiles
    p <- plotMeanSD(ex, "assessTransformation")
    expect_s3_class(p, "ggplot")
    expect_identical(plotData(p), as.data.frame(stored))
    expect_identical(
        p$labels$title, "Cross-fitted QC SD across raw-abundance deciles"
    )
    ## One color for lines and points: the palette's first, or the user's.
    built <- ggplot2::ggplot_build(p)
    lineIdx <- which(geomsOf(p) == "GeomLine")[1L]
    expect_identical(unique(built$data[[lineIdx]]$colour), mastroPalette()[1])
    expect_identical(unique(fillByState(p)$fill), mastroPalette()[1])
    pCol <- plotMeanSD(ex, "assessTransformation", colors = "#000000")
    expect_identical(unique(fillByState(pCol)$fill), "#000000")
    ## Ten deciles in small panels: four ticks (first, last and two
    ## between), so that their numbers do not run into each other.
    xScale <- p$scales$get_scales("x")
    expect_identical(as.numeric(xScale$breaks), c(1, 4, 7, 10))
    ## Each candidate in its own facet: shared relative y-axis by default,
    ## independent raw y-axes when `scales = "free_y"`.
    expect_true(inherits(p$facet, "FacetWrap"))
    expect_false(isTRUE(p$facet$params$free$y))
    expect_true(
        plotMeanSD(ex, "assessTransformation", scales = "free_y")$facet$params$
            free$y
    )
    expect_error(
        plotMeanSD(ex, "assessDrift"), "plotMeanSD()", fixed = TRUE,
        class = "mastro_error_requirement"
    )
    expectUniversalOptions(plotMeanSD, x = ex, result = "assessTransformation")
})

test_that("plotSymmetry draws the stored symmetry factors unchanged", {
    skipIfFastTests()
    ex <- assessFixture()
    res <- results(ex, "assessNormalization")
    stored <- res$plotData$symmetryData
    p <- plotSymmetry(ex, "assessNormalization")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    expect_identical(d$sampleId, stored$sampleId)
    expect_equal(d$symmetryFactor, stored$symmetryFactor)
    expect_identical(d$sampleOrder, seq_len(nrow(stored)))
    ## Outside the per-sample expected band is flagged (Low et al. 2024).
    sf <- stored$symmetryFactor
    lo <- stored$expectedLower
    hi <- stored$expectedUpper
    out <- is.finite(sf) & is.finite(lo) & is.finite(hi) &
        (sf < lo | sf > hi)
    expect_identical(
        d$flagged, ifelse(out, "Outside expected band", "Balanced")
    )
    medLo <- stats::median(lo, na.rm = TRUE)
    medHi <- stats::median(hi, na.rm = TRUE)
    expect_identical(
        p$labels$subtitle,
        sprintf(
            paste(
                "%d of %d study sample(s) outside expected symmetric band",
                "(median band %.2f-%.2f)"
            ),
            res$diagnostics$symmetry$nOutside, nrow(stored), medLo, medHi
        )
    )
    ## The two states take the palette's first two colors, in fixed
    ## order (balanced, outside), with a circle and a triangle.
    pal <- mastroPalette()
    pts <- fillByState(p)
    shown <- d[!is.na(d$symmetryFactor), ]
    want <- ifelse(shown$flagged == "Outside expected band", pal[2], pal[1])
    expect_setequal(unique(pts$fill), unique(want))
    expect_true(all(pts$shape %in% c(21L, 24L)))
    ## The expected band is drawn as a ribbon, median bounds dashed, 1.0 dotted.
    rib <- layerOf(p, "GeomRibbon")
    expect_length(rib, 1L)
    hl <- layerOf(p, "GeomHline")
    lty <- vapply(
        hl, function(l) l$aes_params$linetype, "", USE.NAMES = FALSE
    )
    expect_identical(lty, c("dashed", "dotted"))
    expect_equal(hl[[1L]]$data$yintercept, c(medLo, medHi))
    expect_equal(hl[[2L]]$data$yintercept, 1)
    pCol <- plotSymmetry(
        ex, "assessNormalization",
        colors = c("Balanced" = "#000000")
    )
    expect_true("#000000" %in% fillByState(pCol)$fill)
    ## With every sample balanced the legend would name one state only.
    allIn <- res
    allIn$plotData$symmetryData$symmetryFactor <- 1
    allIn$plotData$symmetryData$outside <- FALSE
    expect_identical(plotSymmetry(allIn)$theme$legend.position, "none")
    expect_error(
        plotSymmetry(ex, "assessDrift"), "plotSymmetry()", fixed = TRUE,
        class = "mastro_error_requirement"
    )
    expectUniversalOptions(plotSymmetry, x = ex, result = "assessNormalization")
})

test_that("the symmetry band and RSD reference line follow public outputs", {
    skipIfFastTests()
    ex <- assessFixture()
    res <- results(ex, "assessNormalization")
    pSym <- plotSymmetry(ex, "assessNormalization")
    pd <- plotData(pSym)
    symDiag <- res$diagnostics$symmetry
    expect_identical(pd$outside, unname(symDiag$outside))
    expect_equal(pd$expectedLower, unname(symDiag$expectedLower))
    expect_equal(pd$expectedUpper, unname(symDiag$expectedUpper))
    expect_true(all(pd$expectedLower <= 0.80 + 1e-12, na.rm = TRUE))
    expect_true(all(pd$expectedUpper >= 1.25 - 1e-12, na.rm = TRUE))
    expect_identical(
        pd$sampleId[pd$flagged == "Outside expected band"],
        res$diagnostics$symmetry$flaggedSamples
    )
    ## The QC RSD line of the cumulative curves: one named constant, 30%.
    ## Run-wide curves (e.g. assessNormalization) draw the dashed line;
    ## multi-batch within-batch drift curves omit it while still referencing
    ## the constant in the subtitle.
    expect_identical(MastroLab:::.assessmentRSDLimit, 30)
    local_mocked_bindings(.assessmentRSDLimit = 20)
    pRsdNorm <- plotAssessmentRSD(ex, "assessNormalization")
    expect_equal(layerOf(pRsdNorm, "GeomVline")[[1L]]$data$xintercept, 20)
    expect_match(pRsdNorm$labels$subtitle, "20% mQACC", fixed = TRUE)
    pRsdDr <- plotAssessmentRSD(ex, "assessDrift")
    expect_length(layerOf(pRsdDr, "GeomVline"), 0L)
    expect_match(pRsdDr$labels$subtitle, "20% mQACC", fixed = TRUE)
})

test_that("plotDisagreement draws the stored disagreement unchanged", {
    ex <- assessFixture()
    res <- results(ex, "assessNormalization")
    stored <- res$plotData$disagreementData
    p <- plotDisagreement(ex, "assessNormalization")
    expect_s3_class(p, "ggplot")
    d <- plotData(p)
    expect_identical(d$sampleId, stored$sampleId)
    expect_equal(d$disagreementPct, stored$disagreementPct)
    expect_identical(d$sampleOrder, seq_len(nrow(stored)))
    medPct <- res$diagnostics$methodDisagreement$medianPct
    expect_identical(
        p$labels$subtitle, sprintf("Median disagreement = %.1f%%", medPct)
    )
    ## One color (the palette's first, or the user's); the stored median
    ## as a dashed reference line.
    expect_identical(unique(fillByState(p)$fill), mastroPalette()[1])
    pCol <- plotDisagreement(ex, "assessNormalization", colors = "#000000")
    expect_identical(unique(fillByState(pCol)$fill), "#000000")
    ref <- layerOf(p, "GeomHline")[[1L]]
    expect_equal(ref$data$yintercept, medPct)
    expect_identical(ref$aes_params$linetype, "dashed")
    expect_error(
        plotDisagreement(ex, "assessDrift"), "plotDisagreement()",
        fixed = TRUE, class = "mastro_error_requirement"
    )
    expectUniversalOptions(
        plotDisagreement, x = ex, result = "assessNormalization"
    )
})

test_that("a single class draws no legend in the RSD and RLE plots", {
    ex <- assessFixture()
    res <- results(ex, "assessDrift")
    one <- res
    one$plotData$rsdCurves <- res$plotData$rsdCurves[1L]
    expect_identical(plotAssessmentRSD(one)$theme$legend.position, "none")
    ## One sample role shown.
    expect_identical(
        plotAssessmentRLE(res, samples = "study")$theme$legend.position, "none"
    )
})

test_that("the gate of an unranked step takes the top group's color", {
    skipIfFastTests()
    ## "Passing" (the gate of an unranked step) is the unranked counterpart
    ## of "Top group": the palette's second color and a circle. No fixture
    ## stores a gate, so one is set on the stored table.
    ex <- assessFixture()
    res <- results(ex, "assessNormalization")
    res$table$passing <- res$table$candidate == "median"
    p <- plotAssessmentSummary(res)
    d <- plotData(p)
    expect_identical(d$role[d$candidate == "median"], "Passing")
    pts <- fillByState(p)
    expect_true(mastroPalette()[2] %in% pts$fill)
    built <- ggplot2::ggplot_build(p)
    shown <- built$data[[2L]]
    expect_identical(unique(shown$shape[shown$fill == mastroPalette()[2]]), 21L)
    pCol <- plotAssessmentSummary(res, colors = c(Passing = "#000000"))
    expect_true("#000000" %in% fillByState(pCol)$fill)
})

test_that("plotSymmetry names the assessment it needs", {
    x <- assessDrift(
        exampleData(), candidates = c("none", "linear"),
        nBoot = 200L, seed = 1L, verbose = FALSE
    )
    err <- expect_error(plotSymmetry(x), class = "mastro_error_requirement")
    expect_match(
        gsub("[[:space:]]+", " ", conditionMessage(err)),
        "Run `x <- assessNormalization(x)` first", fixed = TRUE
    )
})
