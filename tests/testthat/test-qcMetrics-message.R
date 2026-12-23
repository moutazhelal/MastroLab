## The message of qcMetrics() says which study-detection rule was used over
## all study samples together, or per group of a named column. When the
## record of what each value was holds a limit label, one more line says
## which labels counted as detected.

## The message of one qcMetrics() call, with white space collapsed (cli
## wraps long lines).
qcMessage <- function(...) {
    msgs <- testthat::capture_messages(
        out <- suppressWarnings(qcMetrics(...))
    )
    list(
        out = out, n = length(msgs),
        text = gsub("\\s+", " ", paste(msgs, collapse = " "))
    )
}

## Four study samples in groups a and b, three pooled QCs. F_lim has a gap
## recorded as "belowLOQ" in S2 and one as "belowLOD" in S4.
limitFixture <- function() {
    m <- rbind(
        F_ok = c(10, 11, 12, 13, 14, 15, 16),
        F_lim = c(20, 21, 22, 23, NA, 25, NA)
    )
    colnames(m) <- c("QC1", "QC2", "QC3", "S1", "S2", "S3", "S4")
    st <- matrix("measured", 2L, 7L, dimnames = dimnames(m))
    st["F_lim", c("S2", "S4")] <- c("belowLOQ", "belowLOD")
    cd <- data.frame(
        sampleType = c(rep("pooledQC", 3L), rep("study", 4L)),
        arm = c(NA, NA, NA, "a", "a", "b", "b"),
        row.names = colnames(m)
    )
    MastroLab:::.buildMastroExperiment(
        m, colData = cd, missingAs = "NA", verbose = FALSE, status = st
    )
}

test_that("without group, the message says detection was judged overall", {
    skipIfFastTests()
    msg <- qcMessage(exampleData())
    rd <- SummarizedExperiment::rowData(msg$out)
    nRule <- sum(rd$flagStudyDetection)
    ## All details are emitted in a single message.
    expect_identical(msg$n, 1L)
    ## Its first line gives the qcMetrics() flag summary.
    expect_match(
        msg$text, paste(
            "Computed QC metrics on layer \"raw\": 41/110 active feature(s)",
            "and 1/32 active sample(s) flagged."
        ), fixed = TRUE
    )
    expect_match(
        msg$text, paste0(
            "Study detection was judged over all study samples together: ",
            nRule, " feature(s) detected in less than 80% of them were ",
            "flagged by this rule."
        ), fixed = TRUE
    )
    ## The two ways to change it.
    expect_match(
        msg$text, paste(
            "To change the rule, give `group` to judge detection per group,",
            "or set `minStudyDetection`."
        ), fixed = TRUE
    )
    expect_no_match(msg$text, "per group of", fixed = TRUE)
    ## The share follows minStudyDetection; the count follows the flags.
    msg6 <- qcMessage(exampleData(), minStudyDetection = 0.6)
    n6 <- sum(SummarizedExperiment::rowData(msg6$out)$flagStudyDetection)
    expect_match(
        msg6$text, paste0(
            n6, " feature(s) detected in less than 60% of them were flagged"
        ), fixed = TRUE
    )
    ## Share is formatted with at most three significant digits.
    msg23 <- qcMessage(exampleData(), minStudyDetection = 2 / 3)
    expect_match(
        msg23$text, "detected in less than 66.7% of them", fixed = TRUE
    )
    ## No limit label in the example: no line about detectedStates.
    expect_no_match(msg$text, "detectedStates", fixed = TRUE)
    ## A record with limit labels names both labels counted as detected and
    ## those not counted. Here S2 is "belowLOQ" and S4 is "belowLOD", with
    ## no "aboveLOQ".
    lim <- qcMessage(limitFixture())
    expect_match(
        lim$text, paste(
            "Gaps labeled \"belowLOQ\" in the value-status record were",
            "counted as detected; gaps labeled \"belowLOD\" were not",
            "(`detectedStates`)."
        ), fixed = TRUE
    )
    expect_no_match(lim$text, "aboveLOQ", fixed = TRUE)
    expect_match(lim$text, "judged over all study samples", fixed = TRUE)
    ## Only the active cells count: with S4 excluded only "belowLOQ" is
    ## left, and with S2 and S4 excluded no limit label and no line.
    noS4 <- filterSamples(
        limitFixture(), useQCFlags = FALSE, exclude = "S4", verbose = FALSE
    )
    expect_match(
        qcMessage(noS4)$text, paste(
            "Gaps labeled \"belowLOQ\" in the value-status record were",
            "counted as detected (`detectedStates`)."
        ), fixed = TRUE
    )
    noBoth <- filterSamples(
        noS4, useQCFlags = FALSE, exclude = "S2", verbose = FALSE
    )
    expect_no_match(qcMessage(noBoth)$text, "detectedStates", fixed = TRUE)
    ## verbose = FALSE: no message at all.
    expect_no_message(qcMetrics(exampleData(), verbose = FALSE))
})

test_that("with group, the message says detection was judged per group", {
    skipIfFastTests()
    msg <- qcMessage(exampleData(), group = "group")
    expect_identical(msg$n, 1L)
    expect_match(
        msg$text, paste(
            "Study detection was judged per group of `colData(x)$group`: a",
            "feature passes when it is detected in at least 80% of the study",
            "samples of at least one group."
        ), fixed = TRUE
    )
    expect_no_match(msg$text, "all study samples together", fixed = TRUE)
    expect_no_match(msg$text, "detectedStates", fixed = TRUE)
    ## The column named is the one given; the share follows the threshold.
    lim <- qcMessage(
        limitFixture(), group = "arm", minStudyDetection = 0.5,
        detectedStates = "belowLOD"
    )
    expect_match(
        lim$text, paste(
            "judged per group of `colData(x)$arm`: a feature passes when it",
            "is detected in at least 50% of the study samples"
        ), fixed = TRUE
    )
    expect_match(
        lim$text, paste(
            "Gaps labeled \"belowLOD\" in the value-status record were",
            "counted as detected; gaps labeled \"belowLOQ\" were not",
            "(`detectedStates`)."
        ), fixed = TRUE
    )
    none <- qcMessage(
        limitFixture(), group = "arm", detectedStates = character()
    )
    expect_match(
        none$text, paste(
            "Gaps labeled \"belowLOD\" and \"belowLOQ\" in the value-status",
            "record were not counted as detected (`detectedStates`)."
        ), fixed = TRUE
    )
    ## At most three significant digits here too.
    expect_match(
        qcMessage(
            limitFixture(), group = "arm", minStudyDetection = 0.123456
        )$text,
        "detected in at least 12.3% of the study samples", fixed = TRUE
    )
    ## A group with a single study sample raises its warning.
    one <- limitFixture()
    SummarizedExperiment::colData(one)$arm <- c(NA, NA, NA, "a", "a", "a", "b")
    expect_warning(
        qcMetrics(one, group = "arm", verbose = FALSE),
        "single study sample", class = "mastro_warning_input"
    )
})

test_that("the message says when the rule was not applied, and why", {
    skipIfFastTests()
    ## No active study sample: the detection rule does not run.
    qcOnly <- limitFixture()
    SummarizedExperiment::colData(qcOnly)$sampleType <- "pooledQC"
    msg <- qcMessage(qcOnly)
    expect_match(
        msg$text, paste(
            "The study-detection rule (`minStudyDetection`) was not applied:",
            "no study sample is active."
        ), fixed = TRUE
    )
    expect_no_match(msg$text, "Study detection was judged", fixed = TRUE)
    expect_false(any(
        SummarizedExperiment::rowData(msg$out)$flagStudyDetection
    ))
    ## With group, when every group has a single study sample, no group can
    ## be used and the singleton-group warning is raised.
    solo <- limitFixture()
    SummarizedExperiment::colData(solo)$arm <- c(NA, NA, NA, "a", "b", "c", "d")
    msg <- qcMessage(solo, group = "arm")
    expect_match(
        msg$text, paste(
            "The study-detection rule (`minStudyDetection`) was not applied:",
            "no group of `colData(x)$arm` has two or more active study",
            "samples."
        ), fixed = TRUE
    )
    expect_no_match(msg$text, "judged per group", fixed = TRUE)
    expect_true(all(
        is.na(SummarizedExperiment::rowData(msg$out)$maxGroupDetectionRate)
    ))
    expect_warning(
        qcMetrics(solo, group = "arm", verbose = FALSE),
        "single study sample", class = "mastro_warning_input"
    )
})

test_that("the message changes nothing that is stored", {
    skipIfFastTests()
    ## verbose = TRUE and FALSE give the same object, apart from the time
    ## stamp of the provenance entry.
    same <- function(...) {
        a <- suppressMessages(qcMetrics(..., verbose = TRUE))
        b <- qcMetrics(..., verbose = FALSE)
        dropTime <- function(obj) {
            rec <- S4Vectors::metadata(obj)$mastroRecord
            rec$provenance <- lapply(rec$provenance, function(e) {
                e$timestamp <- NULL
                e
            })
            rec
        }
        expect_identical(
            SummarizedExperiment::rowData(a), SummarizedExperiment::rowData(b)
        )
        expect_identical(
            SummarizedExperiment::colData(a), SummarizedExperiment::colData(b)
        )
        expect_identical(dropTime(a), dropTime(b))
    }
    same(exampleData())
    same(exampleData(), group = "group")
    same(limitFixture(), group = "arm", detectedStates = "belowLOD")
})

## The message counts the flagged features by rule, and a step that stops
## for too few features names how many are excluded and where the reasons
## are recorded.

test_that("the message counts the flagged features by rule", {
    msg <- qcMessage(exampleData(), maxRSD = 1)
    rd <- SummarizedExperiment::rowData(msg$out)
    nRSD <- sum(rd$flagQCRSD)
    expect_gt(nRSD, 0L)
    expect_match(msg$text, "Flagged by rule", fixed = TRUE)
    expect_match(msg$text, sprintf("QC RSD %d", nRSD), fixed = TRUE)
})

test_that("no line by rule is printed when no feature is flagged", {
    features <- data.frame(flagQCRSD = c(FALSE, FALSE), flagDRatio = NA)
    expect_identical(MastroLab:::.qcRuleCountsNote(features), character())
})

test_that("a refusal for too few features names the excluded features", {
    x <- suppressWarnings(qcMetrics(exampleData(), verbose = FALSE))
    rsd <- sort(SummarizedExperiment::rowData(x)$qcRSD)
    x <- suppressWarnings(qcMetrics(x, maxRSD = rsd[10L], verbose = FALSE))
    x <- suppressWarnings(filterFeatures(x, verbose = FALSE))
    nExcluded <- sum(SummarizedExperiment::rowData(x)$excluded)
    expect_gt(nExcluded, 0L)
    expect_lt(nrow(x) - nExcluded, 20L)
    err <- tryCatch(
        normalizeSamples(x, method = "pqn", verbose = FALSE),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_requirement")
    text <- gsub("\\s+", " ", conditionMessage(err))
    expect_match(
        text, sprintf("%d of %d features are excluded", nExcluded, nrow(x)),
        fixed = TRUE
    )
    expect_match(text, "excludedReason", fixed = TRUE)
})

test_that("with no excluded feature the reason is unchanged", {
    expect_identical(MastroLab:::.excludedFeaturesNote(rep(TRUE, 5L)), "")
})
