test_that("embedTSNE adapts perplexity to small cohorts and preserves RNG", {
    skip_if_not_installed("Rtsne")
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- fitPCA(ex, nComp = 5L, verbose = FALSE)

    ## Small cohort n = 15 (clamps perplexity below (n - 1) / 3)
    smallX <- ex[, 1:15]
    withr::local_seed(888)
    rng0 <- .Random.seed
    smallX <- embedTSNE(smallX, perplexity = NULL, seed = 17L, verbose = FALSE)
    expect_identical(.Random.seed, rng0)

    tsMat <- results(smallX, "TSNE")
    expect_equal(nrow(tsMat), 15L)
    expect_lt(attr(tsMat, "perplexity"), (15 - 1) / 3)
    expect_equal(attr(tsMat, "seed"), 17L)

    ## Explicit perplexity >= (n - 1) / 3 fails with clear upper bound
    expect_error(
        embedTSNE(smallX, perplexity = 30, verbose = FALSE),
        class = "mastro_error_input"
    )
    expect_error(
        embedTSNE(ex[, 1:6], verbose = FALSE),
        class = "mastro_error_requirement"
    )
    expect_error(embedTSNE(smallX, perplexity = -2, verbose = FALSE))
    expect_error(embedTSNE(smallX, name = "", verbose = FALSE))
    expect_message(
        exTs <- embedTSNE(ex, perplexity = 5, seed = 9L, verbose = TRUE),
        "Computed t-SNE"
    )
    expect_equal(attr(results(exTs, "TSNE"), "perplexity"), 5)
})

test_that("the documented perplexity rule is the one the code applies", {
    ## Default: min(30, max(2, floor((n - 1) / 3 - 0.5))), for n >= 7.
    ## Hand values: n = 7 -> max(2, floor(1.5)) = 2; n = 15 -> floor(4.17) = 4;
    ## n of 92 gives floor(29.83) = 29; n of 93 gives floor(30.17) = 30.
    rule <- function(n) {
        suppressMessages(MastroLab:::.resolveTsnePerplexity(NULL, n))
    }
    expect_equal(rule(7L), 2)
    expect_equal(rule(15L), 4)
    expect_equal(rule(92L), 29)
    expect_equal(rule(93L), 30)
    expect_equal(rule(500L), 30)
    expect_error(rule(6L), class = "mastro_error_requirement")
    ## Lowering the usual 30 is announced; keeping it, or honoring an
    ## explicit request, is not.
    expect_message(
        MastroLab:::.resolveTsnePerplexity(NULL, 15L), "perplexity.*4.*30"
    )
    expect_no_message(MastroLab:::.resolveTsnePerplexity(NULL, 93L))
    expect_no_message(MastroLab:::.resolveTsnePerplexity(3, 15L))
    expect_no_message(
        MastroLab:::.resolveTsnePerplexity(NULL, 15L, verbose = FALSE)
    )
    ## An explicit perplexity that is too large is refused, never clamped.
    expect_error(
        MastroLab:::.resolveTsnePerplexity(5, 15L),
        class = "mastro_error_input"
    )
    ## The messages give the value as it was given, and a limit that is valid.
    expect_message(
        MastroLab:::.resolveTsnePerplexity(NULL, 21L), "allow at most 6\\.66\\."
    )
    expect_error(
        MastroLab:::.resolveTsnePerplexity(6.67, 21L),
        "perplexity = 6.67` is too large .*must be <= 6\\.66"
    )
    expect_identical(MastroLab:::.resolveTsnePerplexity(6.66, 21L), 6.66)
})

test_that("embedTSNE says when it lowers the perplexity", {
    skipIfFastTests()
    skip_if_not_installed("Rtsne")
    ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    ex <- fitPCA(ex, nComp = 5L, verbose = FALSE)
    msgs <- character()
    withCallingHandlers(
        embedTSNE(ex[, 1:15], seed = 1L, verbose = TRUE),
        message = function(m) {
            msgs <<- c(msgs, conditionMessage(m))
            invokeRestart("muffleMessage")
        }
    )
    expect_true(any(grepl("not the usual 30", msgs)))
})
