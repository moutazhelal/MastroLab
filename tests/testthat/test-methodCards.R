test_that("every registered method has a complete, synchronized method card", {
    skipIfFastTests()
    requiredHeadings <- c(
        "## In one sentence",
        "## When to use it, and when not",
        "## How it works",
        "## Assumptions",
        "## What your data need",
        "## Where it goes in a pipeline",
        "## Internal standards",
        "## Evidence",
        "## Messages you may see",
        "## How to report it",
        "## References"
    )

    entries <- MastroLab:::.registryEntries()
    expect_gte(length(entries), 67L)

    for (entry in entries) {
        expect_false(is.null(entry$card))
        cardPath <- system.file("methods", entry$card, package = "MastroLab")
        expect_true(
            nzchar(cardPath) && file.exists(cardPath),
            label = paste("card exists for", entry$step, entry$id)
        )
        lines <- readLines(cardPath, warn = FALSE)
        expectedTitle <- sprintf(
            "# %s (\"%s\", %s)", entry$label, entry$id, entry$step
        )
        expect_identical(lines[1L], expectedTitle)

        for (h in requiredHeadings) {
            expect_true(
                h %in% lines,
                label = paste(entry$step, entry$id, "has", h)
            )
        }
        fullTxt <- paste(lines, collapse = "\n")
        expect_match(
            fullTxt,
            sprintf("Accepted input scale:\\*\\* `%s`", entry$scale)
        )
        expect_match(
            fullTxt,
            sprintf("Grade:\\*\\* `%s`", entry$evidence$grade)
        )
    }

    ## methodInfo() prints the Markdown card and disambiguates shared IDs.
    expect_message(info <- methodInfo("pqn"), "## How it works")
    expect_identical(info$id, "pqn")
    expect_error(methodInfo("none"), class = "mastro_error_input")
    expect_message(
        noneDrift <- methodInfo("none", step = "drift"),
        "No signal-drift correction"
    )
    expect_identical(noneDrift$step, "drift")
})

test_that("pretreatment cards say what the code does", {
    readCard <- function(path) {
        paste(
            readLines(
                system.file("methods", path, package = "MastroLab"),
                warn = FALSE
            ),
            collapse = "\n"
        )
    }
    ## atnv wraps Klein (2021)'s published mrbin::atnv() implementation.
    atnv <- readCard("transformation/atnv.md")
    expect_match(atnv, "mrbin::atnv()", fixed = TRUE)
    expect_match(atnv, "leaving all positive values unchanged", fixed = TRUE)
    ## glog is fitted on the study samples when there are fewer than 3 QCs.
    glog <- readCard("transformation/glog.md")
    expect_match(glog, "otherwise on the study samples", fixed = TRUE)
    ## Box-Cox replaces the log; the order rules refuse it after one.
    boxCox <- readCard("transformation/boxCox.md")
    expect_match(boxCox, "is refused", fixed = TRUE)
    expect_match(boxCox, "10.1111/j.2517-6161.1964.tb00553.x", fixed = TRUE)
    expect_match(
        readCard("transformation/yeoJohnson.md"), "10.1093/biomet/87.4.954",
        fixed = TRUE
    )
    ## Missing values: how total sum, median, and CLR handle missing entries.
    expect_match(
        readCard("normalization/totalSum.md"),
        "features observed in every active non-blank, non-dilution sample",
        fixed = TRUE
    )
    expect_match(
        readCard("normalization/median.md"),
        "of the active non-blank, non-dilution samples", fixed = TRUE
    )
    expect_match(
        readCard("transformation/clr.md"),
        "centered on its observed features only", fixed = TRUE
    )
    ## Quantile methods: the log route is not the linear route.
    expect_match(
        readCard("normalization/quantile.md"),
        "not the same as normalizing before the log", fixed = TRUE
    )
    expect_match(
        readCard("normalization/classQuantile.md"),
        "differs from the linear route", fixed = TRUE
    )
})

test_that("cards print the curated corrections and methodsText()'s phrase", {
    dcfPath <- system.file("scripts", "method-prose.dcf", package = "MastroLab")
    skip_if_not(nzchar(dcfPath), "method-prose.dcf not installed")
    prose <- as.data.frame(read.dcf(dcfPath), stringsAsFactors = FALSE)
    squash <- function(s) gsub("[[:space:]]+", " ", trimws(s))
    cardText <- function(key) {
        parts <- strsplit(key, ":", fixed = TRUE)[[1L]]
        path <- system.file(
            "methods", parts[1L], paste0(parts[2L], ".md"),
            package = "MastroLab"
        )
        squash(paste(readLines(path, warn = FALSE), collapse = " "))
    }
    ## Curated `missingValues` and `pipeline` fields override the stage
    ## default.
    for (fld in intersect(c("missingValues", "pipeline"), names(prose))) {
        has <- !is.na(prose[[fld]])
        for (i in which(has)) {
            txt <- cardText(prose$key[i])
            expect_match(
                txt, squash(prose[[fld]][i]), fixed = TRUE,
                info = paste(prose$key[i], fld)
            )
        }
    }
    ## "How to report it" holds the phrase methodsText() writes.
    for (entry in MastroLab:::.registryEntries()) {
        key <- paste(entry$step, entry$id, sep = ":")
        phrase <- MastroLab:::.methodReportPhrase(entry$step, entry$id)$phrase
        expect_match(cardText(key), phrase, fixed = TRUE, info = key)
    }
})

test_that("cards of QC-anchored methods state their pooled-QC minimum", {
    ## Each QC-anchored card states `minPooledQC` ("Pooled QCs checked before
    ## the run"): in every batch for `pooledQCPerBatch`, or across the whole
    ## run for `pooledQC`.
    for (entry in MastroLab:::.registryEntries()) {
        need <- intersect(c("pooledQCPerBatch", "pooledQC"), entry$requires)
        path <- system.file("methods", entry$card, package = "MastroLab")
        txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
        key <- paste(entry$step, entry$id, sep = ":")
        if (length(need) == 0L) {
            expect_no_match(txt, "Pooled QCs checked", info = key)
            next
        }
        where <- if (identical(need[1L], "pooledQCPerBatch")) {
            "in every batch"
        } else {
            "in the whole run"
        }
        expect_match(
            txt,
            sprintf(
                "Pooled QCs checked before the run:** at least `%d` %s",
                MastroLab:::.minPooledQC(entry), where
            ),
            fixed = TRUE, info = key
        )
    }
})
