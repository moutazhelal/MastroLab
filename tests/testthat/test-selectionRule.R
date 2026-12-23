test_that("selection rule reproduces paired-bootstrap margin and complexity", {
    ## Hand-constructed paired bootstrap scores:
    ## interpolate (tier 5) = 8.60, qcRSC (tier 4) = 8.76, linear (tier 3) =
    ## 9.40, batchCenter (tier 3) = 13.66, none (tier 0) = 17.30.
    scores <- c(
        none = 17.30, batchCenter = 13.66,
        linearDrift = 9.40, qcRSC = 8.76, interpolate = 8.60
    )
    comp <- c(
        none = 0L, batchCenter = 3L,
        linearDrift = 3L, qcRSC = 4L, interpolate = 5L
    )
    grades <- c(
        none = "A", batchCenter = "A",
        linearDrift = "A", qcRSC = "A", interpolate = "C"
    )
    elig <- c(
        none = TRUE, batchCenter = TRUE,
        linearDrift = TRUE, qcRSC = TRUE, interpolate = TRUE
    )
    nB <- 200L
    jitterVec <- seq(-0.40, 0.40, length.out = nB)
    bootMat <- rbind(
        none = 17.30 + jitterVec,
        batchCenter = 13.66 + jitterVec,
        linearDrift = 9.40 + 0.5 * jitterVec,
        qcRSC = 8.76 + 0.2 * jitterVec,
        interpolate = rep(8.60, nB)
    )

    rule10 <- MastroLab:::.applySelectionRule(
        scores = scores, bootScores = bootMat, complexity = comp,
        grades = grades, eligible = elig, baselineId = "none", margin = 0.10
    )
    expect_true(rule10$ranked)
    expect_equal(rule10$bestId, "interpolate")
    expect_equal(rule10$marginAbs, 0.10 * (17.30 - 8.60), tolerance = 1e-6)
    expect_equal(
        sort(rule10$topGroup),
        sort(c("linearDrift", "qcRSC", "interpolate"))
    )
    expect_equal(rule10$suggested, "linearDrift")

    ## When "none" stays inside the margin, "none" (tier 0) is suggested and
    ## summary says that the comparison does not show an improvement on it
    ## beyond the margin.
    flatScores <- c(none = 8.80, linearDrift = 8.70, qcRSC = 8.65)
    flatComp <- c(none = 0L, linearDrift = 3L, qcRSC = 4L)
    flatBoot <- rbind(
        none = 8.80 + 0.5 * jitterVec,
        linearDrift = 8.70 + 0.3 * jitterVec,
        qcRSC = rep(8.65, nB)
    )
    ruleNone <- MastroLab:::.applySelectionRule(
        scores = flatScores, bootScores = flatBoot, complexity = flatComp
    )
    expect_equal(ruleNone$suggested, "none")
    expect_match(
        ruleNone$summary,
        paste(
            "The comparison does not show that any candidate improves on",
            "\"none\" beyond the margin."
        ),
        fixed = TRUE
    )

    ## Simplicity tie-break: within a tier the better evidence
    ## grade comes first; the score is only the last tie-break. Hand
    ## calculation: margin = 0.10 * (15.0 - 8.0) = 0.70; mA is 0.10 worse than
    ## mC, well inside the margin, so both are in the top group. Same tier
    ## (3): grade A beats grade C although mC has the better score.
    tieScores <- c(none = 15.0, mC = 8.0, mA = 8.1)
    tieComp <- c(none = 0L, mC = 3L, mA = 3L)
    tieGrades <- c(none = "A", mC = "C", mA = "A")
    ruleTie <- MastroLab:::.applySelectionRule(
        scores = tieScores, bootScores = NULL, complexity = tieComp,
        grades = tieGrades, margin = 0.10
    )
    expect_equal(ruleTie$bestId, "mC")
    expect_equal(ruleTie$marginAbs, 0.70, tolerance = 1e-9)
    expect_equal(ruleTie$topGroup, c("mA", "mC"))
    expect_equal(ruleTie$suggested, "mA")
    ## The lower tier still wins over the better grade.
    ruleTier <- MastroLab:::.applySelectionRule(
        scores = c(none = 15.0, lowC = 8.1, highA = 8.0),
        complexity = c(none = 0L, lowC = 2L, highA = 3L),
        grades = c(none = "A", lowC = "C", highA = "A")
    )
    expect_equal(ruleTier$suggested, "lowC")
    ## With equal tier and grade, the better score comes first.
    ruleScore <- MastroLab:::.applySelectionRule(
        scores = c(none = 15.0, m1 = 8.1, m2 = 8.0),
        complexity = c(none = 0L, m1 = 3L, m2 = 3L),
        grades = c(none = "A", m1 = "B", m2 = "B")
    )
    expect_equal(ruleScore$suggested, "m2")

    ## Baseline-only and label-aware methods are never suggested, but they
    ## are not shown as worse than they are: `inTopGroup` follows the interval
    ## rule for every scored method, `eligible` says who may be suggested.
    ## Margin = 0.10 * (15 - 9) = 0.6; labelMeth is 3 better than the best
    ## eligible method, so it is inside the top group; farMeth is 3 worse.
    ineligScores <- c(none = 15.0, labelMeth = 6.0, cleanMeth = 9.0, far = 12)
    ineligComp <- c(none = 0L, labelMeth = 2L, cleanMeth = 3L, far = 2L)
    ineligMask <- c(
        none = TRUE, labelMeth = FALSE, cleanMeth = TRUE, far = FALSE
    )
    ruleElig <- MastroLab:::.applySelectionRule(
        scores = ineligScores, complexity = ineligComp, eligible = ineligMask
    )
    expect_equal(ruleElig$bestId, "cleanMeth")
    expect_equal(ruleElig$marginAbs, 0.6, tolerance = 1e-9)
    expect_true(ruleElig$inTopGroup[["labelMeth"]])
    expect_false(ruleElig$inTopGroup[["far"]])
    expect_false(ruleElig$eligible[["labelMeth"]])
    expect_true(ruleElig$eligible[["cleanMeth"]])
    expect_equal(ruleElig$topGroup, "cleanMeth")
    expect_equal(ruleElig$suggested, "cleanMeth")

    ## The margin is 10% of the best method's improvement over "none".
    ## Without a scored "none" there is no margin, and the worst candidate
    ## must not stand in for it: no ranking.
    ruleNoBase <- MastroLab:::.applySelectionRule(
        scores = c(m1 = 8.0, m2 = 9.0, m3 = 30.0),
        complexity = c(m1 = 3L, m2 = 2L, m3 = 2L)
    )
    expect_false(ruleNoBase$ranked)
    expect_true(is.na(ruleNoBase$suggested))
    expect_match(ruleNoBase$summary, "\"none\"")
    ruleFailedBase <- MastroLab:::.applySelectionRule(
        scores = c(none = NA_real_, m1 = 8.0, m2 = 9.0),
        complexity = c(none = 0L, m1 = 3L, m2 = 2L)
    )
    expect_false(ruleFailedBase$ranked)
    expect_match(ruleFailedBase$summary, "could not be scored")

    ## Empty eligible set returns unranked.
    ruleEmpty <- MastroLab:::.applySelectionRule(
        scores = c(a = NA_real_),
        complexity = c(a = 1L),
        eligible = c(a = FALSE)
    )
    expect_false(ruleEmpty$ranked)
    expect_true(is.na(ruleEmpty$suggested))
})

test_that("suggested() extracts from MastroExperiment or mastroAssessment", {
    skipIfFastTests()
    ex <- exampleData()
    expect_error(suggested(ex), "No stored method assessment")

    ex <- assessDrift(
        ex, candidates = c("none", "linear", "loess"),
        nBoot = 50L, seed = 11L, verbose = FALSE
    )
    expect_type(suggested(ex), "character")
    expect_equal(
        suggested(ex),
        suggested(results(ex, "assessDrift"))
    )
    expect_error(suggested(ex, result = 123), "single result name")

    exQc <- qcMetrics(ex, verbose = FALSE)
    expect_error(
        suggested(exQc, result = "qcMetrics"),
        "not a.*mastroAssessment"
    )
})

test_that("selection summary avoids zero absolute margin when none is best", {
    sZero <- MastroLab:::.formatSelectionSummary(
        "none", "none", c(none = 1L, linear = 3L),
        margin = 0.10, marginAbs = 0, unitLabel = "% RSD"
    )
    expect_match(sZero, "stays inside the top group", fixed = TRUE)
    expect_match(
        sZero, 'no eligible candidate scored better than "none"', fixed = TRUE
    )
    expect_no_match(sZero, "0 % RSD", fixed = TRUE)

    sExplicitZero <- MastroLab:::.formatSelectionSummary(
        "none", "none", c(none = 1L, linear = 3L),
        margin = 0, marginAbs = 0, unitLabel = "% RSD"
    )
    expect_match(sExplicitZero, "(margin = 0%)", fixed = TRUE)
    expect_no_match(sExplicitZero, "0 % RSD", fixed = TRUE)
})

test_that("an assessment that is run again is the newest one", {
    store <- function(x, name, id) {
        value <- structure(
            list(suggested = id, step = "x"), class = "mastroAssessment"
        )
        MastroLab:::.storeWholeResult(x, name, value, verb = name)
    }
    ex <- store(exampleData(), "assessDrift", "linear")
    ex <- store(ex, "assessNormalization", "none")
    expect_identical(suggested(ex), "none")
    ex <- store(ex, "assessDrift", "loess")
    expect_identical(suggested(ex), "loess")
    expect_identical(suggested(ex, "assessNormalization"), "none")
    ## A model that is fitted again keeps its place: plotROC() takes the first.
    fit <- function(x, name, value) {
        MastroLab:::.storeWholeResult(x, name, list(value = value), "fitPLSDA")
    }
    ex <- fit(fit(fit(exampleData(), "one", 1), "two", 2), "one", 3)
    expect_identical(results(ex)$name, c("one", "two"))
    expect_identical(results(ex, "one")$value, 3)
})
