## PLS-DA and OPLS-DA validation when `block` names the specimen and each
## specimen was injected several times: the specimen is the exchangeable unit.
## A design is nested when every block holds one class; its permutation then
## moves whole blocks. A paired or crossover design (the class varies inside
## blocks) uses the within-block shuffle.

## Repeated-injection paired data: 12 subjects measured under A and B,
## each sample injected `k` times; `specimen` names the injected sample.
s12Data <- function(k = 3L) {
    withr::with_seed(910, {
        subjects <- rep(seq_len(12L), each = 2L)
        group <- rep(c("A", "B"), 12L)
        y <- matrix(stats::rnorm(24L * 24L), 24L, 24L)
        y[1:6, group == "B"] <- y[1:6, group == "B"] + 1
    })
    ii <- rep(seq_along(group), each = k)
    mat <- y[, ii]
    rownames(mat) <- sprintf("f%03d", seq_len(nrow(mat)))
    colnames(mat) <- sprintf("s%03d", seq_len(ncol(mat)))
    cd <- data.frame(
        sampleType = "study", group = group[ii], subject = subjects[ii],
        specimen = sprintf("sp%02d", ii), row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

blockInfoOf <- function(x, block) {
    MastroLab:::.extractSupervisedInputs(
        x, "raw", "group", NULL, FALSE, block = block
    )
}

test_that("a nested design permutes whole specimens (block = specimen)", {
    skipIfFastTests()
    prep <- blockInfoOf(s12Data(), "specimen")
    info <- prep$blockInfo
    expect_identical(info$design, "betweenSubject")
    blkClass <- tapply(as.character(prep$yFac), info$ids, unique)
    withr::local_seed(191)
    for (b in seq_len(50L)) {
        perm <- MastroLab:::.permuteSupervisedLabels(prep$yFac, info)
        perBlock <- tapply(as.character(perm), info$ids, unique)
        ## One label per specimen, and the labels of the specimens are a
        ## permutation of their classes.
        expect_true(all(lengths(perBlock) == 1L), info = paste("draw", b))
        expect_identical(
            sort(unname(unlist(perBlock))), sort(unname(unlist(blkClass))),
            info = paste("draw", b)
        )
    }
})

## The within-block shuffle, written out: a paired design uses it.
withinBlockShuffle <- function(yFac, ids) {
    yOut <- yFac
    for (b in unique(ids)) {
        idx <- which(ids == b)
        yOut[idx] <- yFac[idx[sample.int(length(idx))]]
    }
    yOut
}

test_that("a paired design uses the within-block shuffle, draw for draw", {
    ## block = subject: each subject holds A and B, one row each.
    prep <- blockInfoOf(s12Data(1L), "subject")
    info <- prep$blockInfo
    expect_identical(info$design, "withinSubject")
    got <- withr::with_seed(7L, replicate(
        20L, as.character(MastroLab:::.permuteSupervisedLabels(prep$yFac, info))
    ))
    want <- withr::with_seed(7L, replicate(
        20L, as.character(withinBlockShuffle(prep$yFac, info$ids))
    ))
    expect_identical(got, want)
})

## Paired design with repeated injections: a specimen is one cell (block,
## class); whole cells are permuted within their block, every row of a cell
## keeping its cell's label.
test_that("a paired design with repeated injections permutes whole cells", {
    skipIfFastTests()
    ## Paired design: block = subject, 3 injections per sample.
    prep <- blockInfoOf(s12Data(), "subject")
    info <- prep$blockInfo
    expect_identical(info$design, "withinSubject")
    cell <- paste(info$ids, prep$yFac)
    withr::local_seed(191)
    for (b in seq_len(50L)) {
        perm <- as.character(
            MastroLab:::.permuteSupervisedLabels(prep$yFac, info)
        )
        perCell <- tapply(perm, cell, unique)
        expect_true(all(lengths(perCell) == 1L), info = paste("draw", b))
        ## Within each subject the cells' labels are a permutation of its
        ## classes.
        perBlock <- tapply(seq_along(perm), info$ids, function(i) {
            identical(sort(unique(perm[i])), sort(unique(
                as.character(prep$yFac[i])
            )))
        })
        expect_true(all(perBlock), info = paste("draw", b))
    }
})

## A paired design under a planted null: 12 subjects, each measured under A
## and B (two specimens), 3 injections per specimen; strong subject and
## specimen effects; which specimen of a subject is A is unrelated to the
## data.
pairedNull <- function(seed) {
    withr::with_seed(seed, {
        subj <- matrix(stats::rnorm(40L * 12L), 40L, 12L)
        spec <- subj[, rep(seq_len(12L), each = 2L)] +
            matrix(stats::rnorm(40L * 24L), 40L, 24L)
        inj <- spec[, rep(seq_len(24L), each = 3L)] +
            matrix(stats::rnorm(40L * 72L, sd = 0.2), 40L, 72L)
        cls <- as.vector(replicate(12L, sample(c("A", "B"))))
    })
    rownames(inj) <- sprintf("f%02d", seq_len(40L))
    colnames(inj) <- sprintf("i%02d", seq_len(72L))
    cd <- data.frame(
        sampleType = "study", group = rep(cls, each = 3L),
        subject = sprintf("su%02d", rep(seq_len(12L), each = 6L)),
        row.names = colnames(inj)
    )
    MastroExperiment(inj, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

test_that("paired planted null: the permutation p-value is not small", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Null check, as for the nested design: over seeds 1 to 20, at most 3
    ## p-values <= 0.05 and a median >= 0.25.
    pv <- vapply(seq_len(20L), function(s) {
        fit <- suppressWarnings(fitPLSDA(
            pairedNull(s), block = "subject", nComp = 1L, nFolds = 3L,
            nRepeats = 1L, nPerm = 99L, seed = s, verbose = FALSE
        ))
        results(fit, "PLSDA_validation")$summary$pAUROC
    }, numeric(1))
    expect_lte(sum(pv <= 0.05), 3L)
    expect_gte(stats::median(pv), 0.25)
})

test_that("a design neither nested nor paired is refused, with what to do", {
    x <- s12Data(1L)
    SummarizedExperiment::colData(x)$mixed <- c(
        "m1", "m1", "m2", "m3", sprintf("s%02d", rep(3:12, each = 2L))
    )
    err <- tryCatch(
        fitPLSDA(x, block = "mixed", nPerm = 19L, verbose = FALSE),
        error = function(e) e
    )
    expect_s3_class(err, "mastro_error_input")
    msg <- gsub("[[:space:]]+", " ", conditionMessage(err))
    expect_match(msg, "nested", fixed = TRUE)
    expect_match(msg, "paired", fixed = TRUE)
    expect_match(msg, "average the injections", fixed = TRUE)
    expect_match(msg, "\"m2\"", fixed = TRUE)
})

## A nested design under a planted null: 12 specimens (6 per class), 3
## injections each, a strong specimen effect and labels unrelated to the
## data.
nestedNull <- function(seed) {
    withr::with_seed(seed, {
        spec <- matrix(stats::rnorm(40L * 12L), 40L, 12L)
        inj <- spec[, rep(seq_len(12L), each = 3L)] +
            matrix(stats::rnorm(40L * 36L, sd = 0.2), 40L, 36L)
        cls <- sample(rep(c("A", "B"), each = 6L))
    })
    rownames(inj) <- sprintf("f%02d", seq_len(40L))
    colnames(inj) <- sprintf("i%02d", seq_len(36L))
    cd <- data.frame(
        sampleType = "study", group = rep(cls, each = 3L),
        specimen = sprintf("sp%02d", rep(seq_len(12L), each = 3L)),
        row.names = colnames(inj)
    )
    MastroExperiment(inj, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

test_that("nested planted null: the permutation p-value is not small", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## Null check: over seeds 1 to 20, at most 3 p-values <= 0.05 and a
    ## median p-value >= 0.25. For a valid test,
    ## P(4 or more of 20 <= 0.05) = 0.016 and P(median < 0.25) = 0.014.
    pv <- vapply(seq_len(20L), function(s) {
        fit <- suppressWarnings(fitPLSDA(
            nestedNull(s), block = "specimen", nComp = 1L, nFolds = 3L,
            nRepeats = 1L, nPerm = 99L, seed = s, verbose = FALSE
        ))
        results(fit, "PLSDA_validation")$summary$pAUROC
    }, numeric(1))
    expect_lte(sum(pv <= 0.05), 3L)
    expect_gte(stats::median(pv), 0.25)
})

## Printed output and messages with every run of white space made one
## space (lines are wrapped).
printed <- function(v) {
    gsub("[[:space:]]+", " ", paste(capture.output(print(v)), collapse = " "))
}

messagesOf <- function(expr) {
    got <- character()
    withCallingHandlers(expr, message = function(m) {
        got <<- c(got, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    gsub("[[:space:]]+", " ", paste(got, collapse = " "))
}

## Specimens of two classes (`nA` and `nB` of them), `perSpecimen`
## injections each; with 3 + 3 there are 20 distinct assignments of the
## classes to whole specimens.
fewSpecimens <- function(perSpecimen = 2L, nA = 3L, nB = 3L) {
    nSp <- nA + nB
    withr::with_seed(44, {
        mat <- matrix(stats::rnorm(30L * nSp * perSpecimen), 30L)
    })
    sp <- rep(sprintf("sp%d", seq_len(nSp)), each = perSpecimen)
    mat[1:5, seq_len(nA * perSpecimen)] <-
        mat[1:5, seq_len(nA * perSpecimen)] + 2
    rownames(mat) <- sprintf("f%02d", seq_len(30L))
    colnames(mat) <- sprintf("i%02d", seq_len(ncol(mat)))
    cd <- data.frame(
        sampleType = "study",
        group = rep(c("A", "B"), c(nA, nB) * perSpecimen),
        specimen = sp, row.names = colnames(mat)
    )
    MastroExperiment(mat, colData = cd, scale = "log", logBase = 2,
                     verbose = FALSE)
}

fitFew <- function(x, nPerm, seed = 1L, verbose = FALSE) {
    suppressWarnings(fitPLSDA(
        x, block = "specimen", nComp = 1L, nFolds = 3L, nRepeats = 1L,
        nPerm = nPerm, seed = seed, verbose = verbose
    ))
}

test_that("an assignment and its mirror image give the same statistics", {
    ## Two classes with equally many blocks: swapping the classes is one of
    ## the assignments, and with the same folds it gives the same Q2, DQ2,
    ## AUROC and BER. So the observed assignment is never alone.
    prep <- blockInfoOf(fewSpecimens(), "specimen")
    folds <- withr::with_seed(5L, replicate(2L, MastroLab:::.makeBlockFolds(
        prep$yFac, 3L, prep$blockInfo
    ), simplify = FALSE))
    mirror <- factor(
        ifelse(prep$yFac == "A", "B", "A"), levels = levels(prep$yFac)
    )
    cv <- function(y) {
        MastroLab:::.evalSupervisedCV(
            prep$mat, y, "B", 1L, 0L, "pareto", folds
        )$meanMetrics
    }
    expect_equal(cv(mirror), cv(prep$yFac), tolerance = 1e-12)
})

test_that("equivalent block assignments count all equal-size class renamings", {
    eq <- MastroLab:::.equivalentBlockAssignments
    expect_identical(eq(c(3L, 3L)), 2)
    expect_identical(eq(c(3L, 4L)), 1)
    ## Three equal-sized classes: all 3! = 6 class renamings tie under
    ## .permTieTol.
    expect_identical(eq(c(3L, 3L, 3L)), 6)
    expect_identical(
        MastroLab:::.distinctBlockAssignments(c(3L, 3L, 3L)), 1680
    )
})

test_that("few specimens: the smallest p-value of an exact test is reported", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    x <- fewSpecimens()
    val <- results(fitFew(x, 49L), "PLSDA_validation")
    lim <- val$permutationLimit
    expect_identical(lim$nDistinctPermutations, 20)
    expect_identical(lim$nEquivalent, 2)
    expect_equal(lim$minAttainableP, 2 / 20)
    expect_match(
        printed(val),
        "an exact permutation test cannot give a p-value below 0.1",
        fixed = TRUE
    )
    expect_match(
        messagesOf(fitFew(x, 49L, verbose = TRUE)),
        "an exact permutation test cannot give a p-value below 0.1",
        fixed = TRUE
    )
    ## The raw Monte Carlo p-value from random fold splits falls below the
    ## floor (0.035 < 0.1), so reported pQ2 is floored at minAttainableP.
    v199 <- results(fitFew(x, 199L, seed = 2L), "PLSDA_validation")
    expect_equal(v199$summary$pQ2, v199$permutationLimit$minAttainableP)
    expect_no_match(printed(v199), "below it", fixed = TRUE)
})

test_that("the floor is reported only where it is above 1 / (nPerm + 1)", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    ## 3 + 4 specimens: 35 assignments, no mirror image; 1 / 35 = 0.029.
    x <- fewSpecimens(nB = 4L)
    val49 <- results(fitFew(x, 49L), "PLSDA_validation")
    expect_identical(val49$permutationLimit$nDistinctPermutations, 35)
    expect_identical(val49$permutationLimit$nEquivalent, 1)
    expect_equal(val49$permutationLimit$minAttainableP, 1 / 35)
    val19 <- results(fitFew(x, 19L), "PLSDA_validation")
    expect_null(val19$permutationLimit)
    expect_no_match(printed(val19), "exact test", fixed = TRUE)
})

test_that("permutation limit clears for many specimens and holds at 1 row", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    big <- results(fitFew(s12Data(), 49L), "PLSDA_validation")
    expect_null(big$permutationLimit)
    one <- results(fitFew(fewSpecimens(1L), 49L), "PLSDA_validation")
    expect_identical(one$permutationLimit$nDistinctPermutations, 20)
    expect_identical(one$permutationLimit$nEquivalent, 2)
    expect_equal(one$permutationLimit$minAttainableP, 2 / 20)
})

## The analytic (CV-ANOVA) p-value is not reported for a nested design in
## which a block holds more than one row: the test counts rows as
## independent, and several injections of one specimen are not.
fitBoth <- function(x, block, nPerm = 19L) {
    lapply(c(PLSDA = "fitPLSDA", OPLSDA = "fitOPLSDA"), function(fn) {
        suppressWarnings(get(fn)(
            x, block = block, nFolds = 4L, nRepeats = 1L, nPerm = nPerm,
            seed = 1L, verbose = FALSE
        ))
    })
}

test_that("nested design with repeated rows: no CV-ANOVA p-value, and why", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    fits <- fitBoth(s12Data(), "specimen")
    for (nm in names(fits)) {
        x <- fits[[nm]]
        val <- results(x, paste0(nm, "_validation"))
        s <- val$summary
        expect_identical(s$pCVAnova, NA_real_, info = nm)
        expect_identical(s$cvAnovaF, NA_real_, info = nm)
        expect_identical(s$cvAnovaDf1, NA_integer_, info = nm)
        expect_identical(s$cvAnovaDf2, NA_integer_, info = nm)
        expect_identical(val$cvAnovaWithheld, "repeatedRowsInBlocks")
        expect_true(is.finite(s$pAUROC), info = nm)
        out <- printed(val)
        expect_match(out, "CV-ANOVA: not reported", fixed = TRUE)
        expect_match(out, "independent", fixed = TRUE)
        expect_match(out, "permutation p-values", fixed = TRUE)
        mt <- methodsText(x, includeBibtex = FALSE)$text
        expect_match(
            mt, sprintf("CV-ANOVA p-value of model \"%s\"", nm), fixed = TRUE
        )
        expect_match(mt, "permutation p-values", fixed = TRUE)
        rep <- reportResults(x, verbose = FALSE)
        note <- rep$notes$models[[paste0(nm, "_validation")]]$cvAnovaNote
        expect_match(note, "not reported", fixed = TRUE)
        expect_identical(
            rep$notes$models[[paste0(nm, "_validation")]]$summaryTable$pCVAnova,
            "NA"
        )
    }
})

test_that("CV-ANOVA is reported without block or one row per nested block", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    cases <- list(
        none = fitBoth(s12Data(1L), NULL),
        oneRow = fitBoth(s12Data(1L), "specimen")
    )
    for (cs in names(cases)) {
        for (nm in names(cases[[cs]])) {
            x <- cases[[cs]][[nm]]
            val <- results(x, paste0(nm, "_validation"))
            info <- paste(cs, nm)
            expect_true(is.finite(val$summary$pCVAnova), info = info)
            expect_null(val$cvAnovaWithheld)
            expect_no_match(printed(val), "not reported", fixed = TRUE)
            expect_no_match(
                methodsText(x, includeBibtex = FALSE)$text, "not reported",
                fixed = TRUE
            )
            notes <- reportResults(x, verbose = FALSE)$notes$models
            expect_null(notes[[paste0(nm, "_validation")]]$cvAnovaNote)
        }
    }
    pairedFits <- fitBoth(s12Data(1L), "subject")
    for (nm in names(pairedFits)) {
        x <- pairedFits[[nm]]
        val <- results(x, paste0(nm, "_validation"))
        expect_identical(val$summary$pCVAnova, NA_real_, info = nm)
        expect_identical(val$cvAnovaWithheld, "pairedBlocks", info = nm)
        expect_match(printed(val), "CV-ANOVA: not reported:", fixed = TRUE)
        expect_match(
            methodsText(x, includeBibtex = FALSE)$text,
            "paired `subject` block", fixed = TRUE
        )
        notes <- reportResults(x, verbose = FALSE)$notes$models
        expect_match(
            notes[[paste0(nm, "_validation")]]$cvAnovaNote,
            "paired `subject` block", fixed = TRUE
        )
    }
})

test_that("paired design with repeated injections: no CV-ANOVA p-value", {
    skip_if_not_installed("ropls")
    ## Paired design (block = subject, 3 injections per sample).
    fits <- fitBoth(s12Data(3L), "subject")
    for (nm in names(fits)) {
        x <- fits[[nm]]
        val <- results(x, paste0(nm, "_validation"))
        s <- val$summary
        expect_identical(s$blockDesign, "withinSubject")
        expect_identical(s$pCVAnova, NA_real_, info = nm)
        expect_identical(s$cvAnovaF, NA_real_, info = nm)
        expect_identical(s$cvAnovaDf1, NA_integer_, info = nm)
        expect_identical(s$cvAnovaDf2, NA_integer_, info = nm)
        expect_identical(val$cvAnovaWithheld, "repeatedRowsInBlocks")
        out <- printed(val)
        expect_match(out, "CV-ANOVA: not reported", fixed = TRUE)
        expect_match(out, "one class within one `subject` block", fixed = TRUE)
        mt <- methodsText(x, includeBibtex = FALSE)$text
        expect_match(
            mt, sprintf("CV-ANOVA p-value of model \"%s\"", nm), fixed = TRUE
        )
        expect_match(mt, "one class within one `subject` block", fixed = TRUE)
        note <- reportResults(x, verbose = FALSE)$notes$models[[
            paste0(nm, "_validation")
        ]]$cvAnovaNote
        expect_match(note, "not reported", fixed = TRUE)
    }
})

## When the exact permutation floor is above 0.05,
## the warning does not call the model overfitted; it says the test cannot
## reach 0.05 with this number of specimens, and what would.
test_that("a floor above 0.05 gives its own warning, not overfitting", {
    skipIfFastTests()
    skip_if_not_installed("ropls")
    warnsOf <- function(expr) {
        got <- character()
        withCallingHandlers(expr, warning = function(w) {
            if (inherits(w, "mastro_warning_assumption")) {
                got <<- c(got, conditionMessage(w))
            }
            invokeRestart("muffleWarning")
        })
        gsub("[[:space:]]+", " ", paste(got, collapse = " "))
    }
    ## 3 + 3 specimens: floor 0.1, CV Q2 0.70, permutation p 0.18.
    w <- warnsOf(fitPLSDA(
        fewSpecimens(), block = "specimen", nComp = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 49L, seed = 1L, verbose = FALSE
    ))
    expect_match(
        w, "cannot give a p-value at or below 0.05", fixed = TRUE
    )
    expect_match(w, "can neither support nor reject the model", fixed = TRUE)
    expect_match(w, "more specimens", fixed = TRUE)
    expect_no_match(w, "shows overfitting", fixed = TRUE)
    ## Below that floor the overfitting warning is given.
    v <- warnsOf(fitPLSDA(
        nestedNull(1L), block = "specimen", nComp = 1L, nFolds = 3L,
        nRepeats = 1L, nPerm = 19L, seed = 1L, verbose = FALSE
    ))
    expect_match(v, "shows overfitting", fixed = TRUE)
})
