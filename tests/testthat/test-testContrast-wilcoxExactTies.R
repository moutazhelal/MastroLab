## Tests for exact conditional Wilcoxon rank-sum and signed-rank p-values in
## the presence of ties and paired zero differences for < 50 observations or
## pairs (R >= 4.6.0).

test_that("unpaired separated groups match exact 2 / choose(n1 + n0, n1)", {
    skipIfFastTests()
    cases <- list(
        c(3L, 3L), c(4L, 4L), c(5L, 5L), c(6L, 6L), c(10L, 2L), c(8L, 8L)
    )
    for (cs in cases) {
        n1 <- cs[1L]
        n0 <- cs[2L]
        floorP <- 2 / choose(n1 + n0, n1)
        variants <- list(
            noTies = list(10 + seq_len(n1) / 100, 2 + seq_len(n0) / 100),
            oneConst = list(rep(10, n1), 2 + seq_len(n0) / 100),
            bothConst = list(rep(10, n1), rep(2, n0))
        )
        for (nm in names(variants)) {
            x1 <- variants[[nm]][[1L]]
            x0 <- variants[[nm]][[2L]]
            v <- MastroLab:::.wilcoxOneFeature(x1, x0, paired = FALSE)
            tag <- sprintf("%dv%d %s", n1, n0, nm)
            expect_identical(v[8L], 0, info = tag)
            expect_identical(v[9L], 1, info = tag)
            expect_equal(v[5L], floorP, tolerance = 1e-12, info = tag)
            expect_gte(v[5L], floorP - 1e-12)
        }
    }

    ## Equal values across both groups return status zeroVariance.
    vEq <- MastroLab:::.wilcoxOneFeature(rep(5, 5L), rep(5, 5L), paired = FALSE)
    expect_identical(vEq[8L], 2)
    expect_true(is.na(vEq[5L]))
})

test_that("paired signed-rank separated differences match exact 2 / 2^n", {
    for (n in c(4L, 5L, 6L, 8L, 10L)) {
        floorP <- 2 / (2^n)
        variants <- list(
            distinct = seq_len(n) / 10 + 1,
            twoEqual = c(1.1, 1.1, seq_len(n - 2L) / 10 + 2),
            allEqual = rep(8, n)
        )
        for (nm in names(variants)) {
            d <- variants[[nm]]
            v <- MastroLab:::.wilcoxPairedFeature(10 + d, rep(10, n))
            tag <- sprintf("n=%d %s", n, nm)
            expect_identical(v[8L], 0, info = tag)
            expect_identical(v[9L], 1, info = tag)
            expect_equal(v[5L], floorP, tolerance = 1e-12, info = tag)
            expect_gte(v[5L], floorP - 1e-12)
        }
    }

    ## Paired zero differences use exact conditional inference (< 50 pairs)
    ## with antisymmetric centered statistic (Pratt null mean sum(r[d != 0])/2).
    vZPos <- MastroLab:::.wilcoxPairedFeature(
        c(10, 10, 12, 12, 12, 12), rep(10, 6L)
    )
    vZNeg <- MastroLab:::.wilcoxPairedFeature(
        rep(10, 6L), c(10, 10, 12, 12, 12, 12)
    )
    expect_identical(vZPos[8L], 0)
    expect_identical(vZPos[9L], 1)
    expect_equal(vZPos[5L], 2 / (2^4), tolerance = 1e-12)
    expect_equal(vZPos[5L], vZNeg[5L], tolerance = 1e-12)
    expect_equal(vZPos[4L], -vZNeg[4L], tolerance = 1e-12)

    ## All-zero paired differences return status zeroVariance.
    vZero <- MastroLab:::.wilcoxPairedFeature(rep(10, 5L), rep(10, 5L))
    expect_identical(vZero[8L], 2)
    expect_true(is.na(vZero[5L]))
})

test_that("tied non-separated unpaired matches brute-force combn p-value", {
    x1 <- c(1, 2, 2, 4, 5)
    x0 <- c(1, 1, 2, 3, 3)
    rAll <- rank(c(x1, x0))
    n1 <- length(x1)
    nTot <- length(rAll)
    obsW <- sum(rAll[seq_len(n1)])
    meanW <- n1 * (nTot + 1) / 2
    cmb <- utils::combn(nTot, n1)
    wDist <- apply(cmb, 2L, function(ix) sum(rAll[ix]))
    pBrute <- mean(abs(wDist - meanW) >= abs(obsW - meanW) - 1e-12)

    v <- MastroLab:::.wilcoxOneFeature(x1, x0, paired = FALSE)
    expect_identical(v[8L], 0)
    expect_identical(v[9L], 1)
    expect_equal(v[5L], pBrute, tolerance = 1e-12)

    ## Also verify paired tied non-separated against 2^n sign-flip enumeration.
    d <- c(-1, 1, 1, 2, 2, 3)
    rAbs <- rank(abs(d))
    obsV <- sum(rAbs[d > 0])
    meanV <- sum(rAbs) / 2
    sgns <- expand.grid(rep(list(c(0, 1)), length(d)))
    vDist <- as.numeric(as.matrix(sgns) %*% rAbs)
    pPairBrute <- mean(abs(vDist - meanV) >= abs(obsV - meanV) - 1e-12)
    vP <- MastroLab:::.wilcoxPairedFeature(10 + d, rep(10, length(d)))
    expect_identical(vP[8L], 0)
    expect_identical(vP[9L], 1)
    expect_equal(vP[5L], pPairBrute, tolerance = 1e-12)
})

test_that("testContrast() records pMode = exact with ties in methodsText", {
    mat <- rbind(
        F_constSep = c(rep(2, 5L), rep(10, 5L)),
        F_oneConst = c(2 + seq_len(5L) / 100, rep(10, 5L)),
        F_tiedMix = c(1, 1, 2, 3, 3, 1, 2, 2, 4, 5),
        F_allEqual = rep(5, 10L)
    )
    colnames(mat) <- sprintf("S%02d", seq_len(10L))
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("A", "B"), each = 5L),
        row.names = colnames(mat),
        stringsAsFactors = FALSE
    )
    x <- MastroExperiment(
        list(log2 = mat), colData = cd, scale = "log", logBase = 2,
        verbose = FALSE
    )
    resObj <- suppressWarnings(testContrast(
        x, group = "group", contrast = c("B", "A"), method = "wilcoxon",
        verbose = FALSE
    ))
    tbl <- results(resObj, "B_vs_A")
    meta <- S4Vectors::metadata(tbl)
    expect_identical(meta$pMode, "exact")
    expect_identical(tbl["F_constSep", "status"], "ok")
    expect_equal(tbl["F_constSep", "pValue"], 2 / choose(10L, 5L),
                 tolerance = 1e-12)
    expect_identical(tbl["F_oneConst", "status"], "ok")
    expect_equal(tbl["F_oneConst", "pValue"], 2 / choose(10L, 5L),
                 tolerance = 1e-12)
    expect_identical(tbl["F_allEqual", "status"], "zeroVariance")
    expect_true(is.na(tbl["F_allEqual", "pValue"]))

    mt <- methodsText(resObj, includeBibtex = FALSE)$text
    expect_match(mt, "exact conditional Wilcoxon", fixed = TRUE)
    expect_match(mt, "including ties", fixed = TRUE)
})

test_that("a large difference keeps its p-value in both directions", {
    withr::local_seed(1L)
    high <- stats::rnorm(100L, 2)
    low <- stats::rnorm(100L)
    up <- MastroLab:::.wilcoxOneFeature(high, low, FALSE)
    down <- MastroLab:::.wilcoxOneFeature(low, high, FALSE)
    expect_gt(up[[5L]], 0)
    expect_equal(up[[5L]] / down[[5L]], 1)
    expect_equal(up[[4L]], -down[[4L]])
    d <- stats::rnorm(120L, 3)
    up <- MastroLab:::.wilcoxOneFeature(d, 0 * d, TRUE)
    down <- MastroLab:::.wilcoxOneFeature(0 * d, d, TRUE)
    expect_gt(up[[5L]], 0)
    expect_equal(up[[5L]] / down[[5L]], 1)
    ## Other p-values are those of `stats::wilcox.test()`.
    mid <- stats::rnorm(60L, 0.5)
    expect_identical(
        MastroLab:::.wilcoxOneFeature(mid, low, FALSE)[[5L]],
        stats::wilcox.test(mid, low, exact = FALSE)$p.value
    )
})
