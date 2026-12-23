## Tests for the comparison of symmetry factors between study groups
## (`.symmetryByGroup()`), its warning in `normalizeSamples()` and its stored
## diagnostic in `assessNormalization()`.

## The example data with a planted change: `share` of the features multiplied
## by `fold` in the samples of `groups`, all in one direction.
plantOneSided <- function(share = 0.35, fold = 2, groups = "treated") {
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    m <- as.matrix(SummarizedExperiment::assay(ex, "raw"))
    withr::with_seed(1L, up <- sample(nrow(m), round(share * nrow(m))))
    hit <- which(cd$group %in% groups)
    m[up, hit] <- m[up, hit] * fold
    MastroExperiment(m, colData = as.data.frame(cd), verbose = FALSE)
}

symmetryGroupWarnings <- function(expr) {
    msgs <- character()
    withCallingHandlers(
        expr,
        warning = function(w) {
            msgs <<- c(msgs, conditionMessage(w))
            invokeRestart("muffleWarning")
        }
    )
    msgs[grepl("differs between the groups", msgs, fixed = TRUE)]
}

test_that(".symmetryByGroup gives the Kruskal-Wallis known answer", {
    sf <- c(0.8, 0.85, 0.9, 0.95, 1.1, 1.2, 1.3, 1.4)
    g <- rep(c("a", "b"), each = 4L)
    res <- MastroLab:::.symmetryByGroup(sf, g)
    kw <- stats::kruskal.test(log(sf), factor(g))
    expect_true(res$computed)
    expect_true(res$usesLabels)
    expect_identical(res$nSamples, 8L)
    expect_equal(res$statistic, unname(kw$statistic))
    expect_equal(res$pValue, kw$p.value)
    ## Complete separation of 4 against 4: H = 5.333, eta2 = (H - 1) / 6.
    expect_equal(res$etaSquared, (16 / 3 - 1) / 6)
    expect_identical(res$groups$group, c("a", "b"))
    expect_identical(res$groups$n, c(4L, 4L))
    expect_equal(res$groups$medianSymmetryFactor, c(0.875, 1.25))
    ## p = 0.021 is above 0.01: a large effect on 8 samples is not "strong".
    expect_false(res$strong)
})

test_that(".symmetryByGroup says why it was not computed", {
    sf <- c(0.9, 1, 1.1, 1.2, 0.95, 1.05)
    expect_identical(
        MastroLab:::.symmetryByGroup(sf, NULL)$reason, "no group column"
    )
    one <- MastroLab:::.symmetryByGroup(sf, rep("a", 6L))
    expect_false(one$computed)
    expect_match(one$reason, "fewer than 2 groups", fixed = TRUE)
    ## A group of 2 is left out, which leaves one group.
    small <- MastroLab:::.symmetryByGroup(sf, c(rep("a", 4L), "b", "b"))
    expect_false(small$computed)
    same <- MastroLab:::.symmetryByGroup(rep(1, 6L), rep(c("a", "b"), 3L))
    expect_false(same$computed)
    expect_match(same$reason, "all equal", fixed = TRUE)
    ## Missing labels and non-finite factors are dropped, not guessed.
    part <- MastroLab:::.symmetryByGroup(
        c(sf, NA, 1.3), c("a", "a", "a", "b", "b", "b", "a", NA)
    )
    expect_true(part$computed)
    expect_identical(part$nSamples, 6L)
})

test_that(".symmetryByGroup has eta squared 0 at most under no difference", {
    ## Property: the estimate is never negative, and identical rank
    ## distributions in two groups give 0.
    res <- MastroLab:::.symmetryByGroup(
        c(0.8, 1, 1.25, 0.8, 1, 1.25), rep(c("a", "b"), each = 3L)
    )
    expect_identical(res$etaSquared, 0)
    expect_false(res$strong)
})

test_that("normalizeSamples warns on a planted one-sided group change", {
    exPlant <- plantOneSided()
    for (m in c("pqn", "median")) {
        msgs <- symmetryGroupWarnings(
            out <- normalizeSamples(exPlant, method = m, verbose = FALSE)
        )
        expect_length(msgs, 1L)
        expect_match(msgs, "groups of `group`", fixed = TRUE)
        expect_match(msgs, "rank eta squared", fixed = TRUE)
        expect_match(msgs, "measuredFactor", fixed = TRUE)
        ## A warning only: the layer is not marked as label-using.
        lay <- layers(out)
        expect_false(lay$usesLabels[lay$name == "normalized"])
    }
    cls <- list()
    withCallingHandlers(
        normalizeSamples(exPlant, method = "pqn", verbose = FALSE),
        warning = function(w) {
            if (grepl("differs between the groups", conditionMessage(w))) {
                cls[[length(cls) + 1L]] <<- class(w)
            }
            invokeRestart("muffleWarning")
        }
    )
    expect_length(cls, 1L)
    expect_true("mastro_warning_assumption" %in% cls[[1L]])
})

test_that("the warning reaches the user through pretreat()", {
    pipe <- mastroPipeline(normalizeSamples = "pqn", transformValues = "log")
    msgs <- symmetryGroupWarnings(
        pretreat(plantOneSided(), pipe, verbose = FALSE)
    )
    expect_length(msgs, 1L)
    expect_match(msgs, "groups of `group`", fixed = TRUE)
    expect_length(symmetryGroupWarnings(
        pretreat(exampleData(), pipe, verbose = FALSE)
    ), 0L)
})

test_that("normalizeSamples stays silent without a group difference", {
    ## The example data as shipped: balanced change.
    expect_length(symmetryGroupWarnings(
        normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ), 0L)
    ## The same planted change in every study sample is not group-linked.
    exAll <- plantOneSided(groups = c("treated", "control"))
    expect_length(symmetryGroupWarnings(
        normalizeSamples(exAll, method = "pqn", verbose = FALSE)
    ), 0L)
    ## No group column: nothing to compare, and no error.
    exNoGroup <- plantOneSided()
    SummarizedExperiment::colData(exNoGroup)$group <- NULL
    expect_length(symmetryGroupWarnings(
        normalizeSamples(exNoGroup, method = "pqn", verbose = FALSE)
    ), 0L)
    ## A method without symmetry factors has nothing to compare.
    expect_length(symmetryGroupWarnings(
        normalizeSamples(plantOneSided(), method = "none", verbose = FALSE)
    ), 0L)
})

test_that("a dilution difference between groups alone does not warn", {
    ## Every feature of the treated samples halved: dilution, not regulation.
    exDil <- plantOneSided(share = 1, fold = 0.5)
    expect_length(symmetryGroupWarnings(
        normalizeSamples(exDil, method = "pqn", verbose = FALSE)
    ), 0L)
})

test_that("random group labels rarely give the warning (null calibration)", {
    skipIfFastTests()
    ex <- exampleData()
    cd <- SummarizedExperiment::colData(ex)
    study <- which(cd$sampleType %in% "study")
    nFire <- 0L
    for (i in seq_len(40L)) {
        exI <- ex
        withr::with_seed(100L + i, lab <- sample(cd$group[study]))
        SummarizedExperiment::colData(exI)$group[study] <- lab
        nFire <- nFire + length(symmetryGroupWarnings(
            normalizeSamples(exI, method = "pqn", verbose = FALSE)
        ))
    }
    ## The rule asks for p < 0.01; 40 relabelings should give at most 2.
    expect_lte(nFire, 2L)
})

test_that("assessNormalization stores the comparison and never ranks on it", {
    cands <- c("none", "pqn", "median")
    plain <- suppressWarnings(assessNormalization(
        exampleData(), candidates = cands, nBoot = 50L, seed = 1L,
        verbose = FALSE
    ))
    resPlain <- results(plain, "assessNormalization")
    sbg <- resPlain$diagnostics$symmetryByGroup
    expect_true(sbg$computed)
    expect_true(sbg$usesLabels)
    expect_false(sbg$strong)
    expect_identical(sbg$groupColumn, "group")
    expect_no_match(resPlain$summary, "differs between the groups")

    planted <- suppressWarnings(assessNormalization(
        plantOneSided(), candidates = cands, nBoot = 50L, seed = 1L,
        verbose = FALSE
    ))
    resPl <- results(planted, "assessNormalization")
    expect_true(resPl$diagnostics$symmetryByGroup$strong)
    expect_gte(resPl$diagnostics$symmetryByGroup$etaSquared, 0.14)
    expect_match(resPl$summary, "differs between the groups", fixed = TRUE)
    expect_match(resPl$summary, "does not enter the ranking", fixed = TRUE)
    ## Without a measured factor the step stays unranked either way.
    expect_true(is.na(suggested(planted, "assessNormalization")))

    noGroup <- exampleData()
    SummarizedExperiment::colData(noGroup)$group <- NULL
    resNo <- results(suppressWarnings(assessNormalization(
        noGroup, candidates = cands, nBoot = 50L, seed = 1L, verbose = FALSE
    )), "assessNormalization")
    expect_false(resNo$diagnostics$symmetryByGroup$computed)
    expect_identical(
        resNo$diagnostics$symmetryByGroup$reason, "no group column"
    )
})

test_that("three groups: a one-sided change in one of them is found", {
    ex <- exampleData()
    cd <- as.data.frame(SummarizedExperiment::colData(ex))
    m <- as.matrix(SummarizedExperiment::assay(ex, "raw"))
    study <- which(cd$sampleType %in% "study")
    ## 16 study samples as 6, 5 and 5; the change is planted in group "c".
    cd$group[study] <- rep(c("a", "b", "c"), times = c(6L, 5L, 5L))
    withr::with_seed(2L, up <- sample(nrow(m), round(0.35 * nrow(m))))
    hit <- which(cd$group %in% "c")
    m[up, hit] <- m[up, hit] * 3
    ex3 <- MastroExperiment(m, colData = cd, verbose = FALSE)
    msgs <- symmetryGroupWarnings(
        normalizeSamples(ex3, method = "pqn", verbose = FALSE)
    )
    expect_length(msgs, 1L)
    expect_match(msgs, "a ", fixed = TRUE)
    expect_match(msgs, "c ", fixed = TRUE)
})
