## Downstream readers handle a ranked check that names no single method.
## Using the drift fixture of test-plotAssessment-rankedDrift.R with 200
## resamples (seed 3), its halves name "none" and "linear".
noSingleFixture <- local({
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
                x, candidates = c("none", "linear", "loess"), nBoot = 200L,
                seed = 3L, verbose = FALSE
            ))
        }
        cache
    }
})

test_that("the fixture ranks and names no single method", {
    skipIfFastTests()
    ex <- noSingleFixture()
    res <- results(ex, "assessDrift")
    expect_true(res$ranked)
    expect_identical(suggested(ex, "assessDrift"), NA_character_)
    expect_identical(res$agreement$suggested, c("none", "linear"))
    expect_identical(res$topGroup, c("linear", "loess"))
})

test_that("a method of NA stops with what to do", {
    skipIfFastTests()
    ex <- noSingleFixture()
    sug <- suggested(ex, "assessDrift")
    expect_error(
        correctDrift(ex, method = sug, verbose = FALSE),
        "No drift method was given", class = "mastro_error_input"
    )
    expect_error(
        mastroPipeline(correctDrift = sug), "candidateSet",
        class = "mastro_error_input"
    )
    expect_error(
        mastroPipeline(normalizeSamples = NA_character_),
        "No normalization method was given", class = "mastro_error_input"
    )
    ## The joint check's NULL (no single pipeline) given to pretreat().
    expect_error(
        pretreat(ex, pipeline = NULL), "No pipeline was given",
        class = "mastro_error_input"
    )
    expect_error(pretreat(ex, pipeline = NULL), "candidateSet", fixed = TRUE)
    expect_error(
        pretreat(ex, pipeline = "none"), "must be a", fixed = TRUE
    )
})

test_that("the summary plot draws no suggested method and says why", {
    skipIfFastTests()
    ex <- noSingleFixture()
    p <- plotAssessmentSummary(ex, "assessDrift")
    d <- plotData(p)
    expect_false("Suggested" %in% d$role)
    expect_setequal(
        d$role[d$candidate %in% c("linear", "loess")], "Top group"
    )
    sub <- gsub("\\s+", " ", p$labels$subtitle)
    expect_match(sub, "No single suggestion", fixed = TRUE)
})

test_that("the differences plot says what the halves named", {
    skipIfFastTests()
    ex <- noSingleFixture()
    p <- plotAssessmentDifferences(ex, "assessDrift")
    expect_false("Suggested" %in% plotData(p)$role)
    sub <- gsub("\\s+", " ", p$labels$subtitle)
    expect_match(sub, "200 resamples; dashed line = 10% margin", fixed = TRUE)
    expect_match(
        sub, "no single method: the halves named \"none\" and \"linear\"",
        fixed = TRUE
    )
})

test_that("methodsText states the halves and never says suggested", {
    skipIfFastTests()
    ex <- noSingleFixture()
    txt <- gsub("\\s+", " ", paste(methodsText(ex), collapse = " "))
    expect_match(txt, "ranked using 200 resample(s)", fixed = TRUE)
    expect_match(
        txt,
        paste(
            "the two halves of the resamples (100 each) named \"none\" and",
            "\"linear\", so no single method was suggested"
        ),
        fixed = TRUE
    )
    expect_false(grepl("suggested: ", txt, fixed = TRUE))
})

test_that("the report says no single method for a ranked check", {
    skipIfFastTests()
    rep <- reportAssessment(noSingleFixture(), verbose = FALSE)
    a <- rep$assessments[["assessDrift"]]
    expect_true(a$ranked)
    expect_true(is.na(a$suggested))
    ## The template's own overview chunk, run on the report data.
    skel <- readLines(system.file(
        "rmarkdown", "templates", "assessment-report", "skeleton",
        "skeleton.Rmd", package = "MastroLab"
    ))
    start <- grep("^```\\{r overviewTable\\}", skel)
    end <- start + which(skel[(start + 1L):length(skel)] == "```")[1L]
    code <- skel[(start + 1L):(end - 1L)]
    env <- new.env()
    env$repData <- rep
    eval(parse(text = code[!grepl("knitr::kable", code)]), envir = env)
    expect_identical(env$ovDf$suggested, "(no single method)")
})
