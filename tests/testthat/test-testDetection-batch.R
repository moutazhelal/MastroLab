## testDetection(batch = ): Fisher's test carried out within the batches.

contrast <- c("treated", "control")

## An invented study whose groups are uneven over the batches: `nTreated` and
## `nControl` samples of the two groups in every batch. `detected` is a logical
## matrix of features by samples in that order (batch by batch, treated first).
batchStudy <- function(nTreated, nControl, detected) {
    withr::local_seed(7L)
    k <- length(nTreated)
    group <- rep(rep(contrast, k), as.vector(rbind(nTreated, nControl)))
    batch <- rep(paste0("B", seq_len(k)), nTreated + nControl)
    ids <- sprintf("S%03d", seq_along(group))
    mat <- matrix(
        stats::rlnorm(length(detected), 10, 0.3), nrow(detected),
        dimnames = list(sprintf("F%03d", seq_len(nrow(detected))), ids)
    )
    mat[!detected] <- NA
    MastroExperiment(
        mat, colData = data.frame(
            sampleType = "study", group = group, batch = batch, row.names = ids
        ), verbose = FALSE
    )
}

detect <- function(x, ..., verbose = FALSE) {
    x <- testDetection(x, contrast = contrast, ..., verbose = verbose)
    results(x, "treated_vs_control_detection")
}

## The text of the messages of class "mastro_message_batch".
batchMessages <- function(expr) {
    out <- character()
    withCallingHandlers(expr, message = function(m) {
        if (inherits(m, "mastro_message_batch")) {
            out <<- c(out, gsub("\\s+", " ", conditionMessage(m)))
        }
        invokeRestart("muffleMessage")
    })
    out
}

randomDetections <- function(nFeatures, nSamples, seed) {
    withr::local_seed(seed)
    matrix(
        stats::runif(nFeatures * nSamples) < stats::runif(nFeatures),
        nFeatures
    )
}

test_that("the p-values are those of the exact Mantel-Haenszel test", {
    nT <- c(9L, 3L, 6L, 4L)
    nC <- c(3L, 8L, 6L, 0L)
    det <- randomDetections(40L, sum(nT, nC), 21L)
    x <- batchStudy(nT, nC, det)
    r <- detect(x, batch = "batch")
    cd <- SummarizedExperiment::colData(x)
    group <- factor(cd$group, contrast)
    ## A batch of one group is no stratum for the reference function.
    both <- cd$batch != "B4"
    ref <- apply(det[, both], 1L, function(d) {
        tab <- table(factor(d, c(TRUE, FALSE)), group[both], cd$batch[both])
        varied <- apply(tab, 3L, function(m) all(rowSums(m) > 0))
        if (sum(varied) < 2L) {
            return(NA_real_)
        }
        stats::mantelhaen.test(tab[, , varied], exact = TRUE)$p.value
    })
    checked <- !is.na(ref)
    expect_gt(sum(checked), 30L)
    expect_equal(r$pValue[checked], ref[checked], tolerance = 1e-12)
    expect_true(all(r$minPValue <= r$pValue + 1e-12))
    expect_identical(S4Vectors::metadata(r)$nBatches, 4L)
    expect_identical(S4Vectors::metadata(r)$nOneGroupBatchSamples, 4L)
})

test_that("one batch gives Fisher's test", {
    det <- randomDetections(30L, 16L, 22L)
    x <- batchStudy(8L, 8L, det)
    expect_identical(
        as.data.frame(detect(x, batch = "batch")), as.data.frame(detect(x))
    )
    ## The code for several batches gives the same numbers for one.
    inNum <- rep(c(TRUE, FALSE), each = 8L)
    one <- MastroLab:::.runFisherWithinBatches(det, inNum, factor(rep(1, 16L)))
    r <- detect(x)
    expect_equal(one$pValue, r$pValue, tolerance = 1e-12)
    expect_equal(one$minPValue, r$minPValue, tolerance = 1e-12)
    expect_equal(one$rateDiff, r$detectionRateDiff, tolerance = 1e-12)
    expect_equal(
        one$designMinP, S4Vectors::metadata(r)$minPValueDesign,
        tolerance = 1e-12
    )
})

test_that("the smallest p-values are the smallest over all labelings", {
    ## Two batches of 2 + 2 and 1 + 3 samples: every assignment of the labels
    ## within the batches is tried.
    nT <- c(2L, 1L)
    nC <- c(2L, 3L)
    inBatch <- list(1:4, 5:8)
    labelings <- unlist(lapply(
        utils::combn(4L, 2L, simplify = FALSE), function(a) {
            lapply(1:4, function(b) seq_len(8L) %in% c(a, 4L + b))
        }
    ), recursive = FALSE)
    batch <- factor(rep(1:2, each = 4L))
    det <- as.matrix(expand.grid(rep(list(c(TRUE, FALSE)), 8L)))
    fits <- lapply(labelings, function(inNum) {
        MastroLab:::.runFisherWithinBatches(det, inNum, batch)
    })
    p <- do.call(cbind, lapply(fits, `[[`, "pValue"))
    minP <- fits[[1L]]$minPValue
    expect_equal(apply(p, 1L, min), minP, tolerance = 1e-12)
    expect_equal(fits[[1L]]$designMinP, min(minP), tolerance = 1e-12)
    ## The exact test holds its level for every pattern of detection.
    for (level in c(0.05, 0.1, 0.3)) {
        expect_true(all(rowMeans(p <= level + 1e-9) <= level + 1e-9))
    }
})

test_that("a difference between batches is not a difference between groups", {
    ## Detected in every sample of the first batch and in no sample of the
    ## second; most treated samples are in the first batch.
    nT <- c(15L, 3L)
    nC <- c(3L, 15L)
    byBatch <- rep(c(TRUE, FALSE), each = 18L)
    treated <- rep(rep(c(TRUE, FALSE), 2L), c(15L, 3L, 3L, 15L))
    x <- batchStudy(nT, nC, rbind(byBatch, treated))
    pooled <- detect(x)
    within <- detect(x, batch = "batch")
    expect_identical(pooled$called, c(TRUE, TRUE))
    expect_identical(within$called, c(FALSE, TRUE))
    expect_identical(within$pValue[1L], 1)
    expect_equal(pooled$detectionRateDiff, c(2 / 3, 1), tolerance = 1e-12)
    expect_equal(within$detectionRateDiff, c(0, 1), tolerance = 1e-12)
    expect_identical(within$moreOftenIn, c(NA, "treated"))
    ## The counts of samples are those of the two groups in all.
    expect_identical(within$detectedNumerator, pooled$detectedNumerator)
    expect_identical(within$nDenominator, pooled$nDenominator)
})

test_that("the direction follows the detections beyond those expected", {
    nT <- c(8L, 2L, 5L)
    nC <- c(2L, 7L, 5L)
    det <- randomDetections(60L, sum(nT, nC), 23L)
    x <- batchStudy(nT, nC, det)
    r <- detect(x, batch = "batch")
    cd <- SummarizedExperiment::colData(x)
    beyond <- rowSums(vapply(unique(cd$batch), function(b) {
        j <- cd$batch == b
        num <- j & cd$group == "treated"
        rowSums(det[, num]) - rowSums(det[, j]) * sum(num) / sum(j)
    }, numeric(nrow(det))))
    expect_identical(
        sign(round(r$detectionRateDiff, 9L)), sign(round(beyond, 9L))
    )
})

test_that("false calls stay rare when groups and detection follow batch", {
    skipIfFastTests()
    nT <- c(14L, 4L, 14L, 4L)
    nC <- c(4L, 14L, 4L, 14L)
    batch <- rep(seq_along(nT), nT + nC)
    called <- vapply(1:40, function(i) {
        withr::local_seed(300L + i)
        rate <- matrix(stats::runif(150L * 4L), 150L)[, batch]
        det <- matrix(stats::runif(length(rate)) < rate, 150L)
        x <- batchStudy(nT, nC, det)
        c(sum(detect(x)$called), sum(detect(x, batch = "batch")$called))
    }, numeric(2L))
    ## No feature differs between the groups inside a batch.
    expect_gt(mean(called[1L, ] > 0), 0.7)
    expect_lt(mean(called[2L, ] > 0), 0.15)
})

test_that("the batches are checked before the test", {
    det <- randomDetections(10L, 16L, 24L)
    x <- batchStudy(c(4L, 4L), c(4L, 4L), det)
    for (bad in list("plate", "group", NA_character_, c("batch", "batch"), 1)) {
        expect_error(
            detect(x, batch = bad), "must name the column",
            class = "mastro_error_input"
        )
    }
    expect_error(
        detect(x, batch = "batch", method = "twoPart"),
        "is available for", class = "mastro_error_input"
    )
    expect_error(
        detect(x, batch = "batch", excludeMissing = TRUE),
        "is available for", class = "mastro_error_input"
    )
    apart <- batchStudy(c(8L, 0L), c(0L, 8L), det)
    expect_error(
        detect(apart, batch = "batch"), "samples of one group only",
        class = "mastro_error_requirement"
    )
    SummarizedExperiment::colData(x)$plate <- c(NA, rep(c("P1", "P2"), 8L))[
        seq_len(16L)
    ]
    expect_error(
        detect(x, batch = "plate"), "have no batch",
        class = "mastro_error_input"
    )
})

test_that("`batch` stands behind the arguments of 0.99.0", {
    expect_identical(names(formals(testDetection))[11L], "adjustMethod")
})

test_that("a test that leaves out several batches says so", {
    det <- randomDetections(10L, 16L, 25L)
    x <- batchStudy(c(6L, 2L), c(2L, 6L), det)
    msg <- batchMessages(detect(x, verbose = TRUE))
    expect_length(msg, 1L)
    expect_match(msg, "come from 2 batches", fixed = TRUE)
    expect_match(msg, "Set `batch = \"batch\"` to compare", fixed = TRUE)
    msg <- batchMessages(detect(x, method = "twoPart", verbose = TRUE))
    expect_match(
        msg, "Set `method = \"fisher\"` and `batch = \"batch\"`", fixed = TRUE
    )
    msg <- batchMessages(detect(x, excludeMissing = TRUE, verbose = TRUE))
    expect_match(
        msg, "Set `excludeMissing = FALSE` and `batch = \"batch\"` to compare",
        fixed = TRUE
    )
    apart <- batchStudy(c(8L, 0L), c(0L, 8L), det)
    msg <- batchMessages(detect(apart, verbose = TRUE))
    expect_match(msg, "cannot be separated", fixed = TRUE)
    expect_no_match(msg, "Set `batch", fixed = TRUE)
    ## Nothing is said when the batches are in the test, when there is one,
    ## or without messages.
    expect_length(
        batchMessages(detect(x, batch = "batch", verbose = TRUE)), 0L
    )
    one <- batchStudy(8L, 8L, det)
    expect_length(batchMessages(detect(one, verbose = TRUE)), 0L)
    expect_length(batchMessages(detect(x)), 0L)
})

test_that("the message, the record, the text and the figure name the batches", {
    nT <- c(8L, 6L, 3L)
    nC <- c(4L, 8L, 0L)
    det <- rbind(
        rep(rep(c(TRUE, FALSE), 3L), as.vector(rbind(nT, nC))),
        randomDetections(20L, sum(nT, nC), 26L)
    )
    x <- batchStudy(nT, nC, det)
    txt <- character()
    withCallingHandlers(
        x <- testDetection(x, contrast = contrast, batch = "batch"),
        message = function(m) {
            txt <<- c(txt, gsub("\\s+", " ", conditionMessage(m)))
            invokeRestart("muffleMessage")
        }
    )
    txt <- paste(txt, collapse = " ")
    expect_match(txt, "Fisher's exact test within 3 batches", fixed = TRUE)
    expect_match(txt, "3 compared sample(s) are in batches", fixed = TRUE)
    log <- provenance(x, asList = TRUE)
    entry <- log[[length(log)]]
    expect_identical(entry$parameters$batch, "batch")
    expect_identical(entry$diagnostics$nBatches, 3L)
    mt <- methodsText(x)
    expect_match(
        paste(mt$text, collapse = " "),
        "Fisher's exact test carried out within the 3 batches of `batch`",
        fixed = TRUE
    )
    expect_identical(mt$doiOnly, character())
    dois <- vapply(seq_along(mt$citations), function(i) {
        paste(mt$citations[i]$doi, collapse = "")
    }, "")
    expect_true("10.1111/j.2517-6161.1964.tb00564.x" %in% dois)
    title <- gsub("\\s+", " ", plotDetection(x)$labels$title)
    expect_match(title, "Fisher's exact test within 3 batches", fixed = TRUE)
})
