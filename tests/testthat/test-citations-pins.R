## Cited method descriptions agree across method cards (`method-prose.dcf`),
## roxygen, help pages, and the glossary.

squish <- function(x) gsub("\\s+", " ", trimws(paste(x, collapse = " ")))

pinRoot <- function() {
    root <- normalizePath(testthat::test_path("..", ".."), mustWork = FALSE)
    if (dir.exists(file.path(root, "R"))) root else NULL
}

## Text of a file of the source tree (roxygen markers dropped), or NULL.
sourceText <- function(...) {
    root <- pinRoot()
    path <- if (is.null(root)) "" else file.path(root, ...)
    if (!file.exists(path)) {
        return(NULL)
    }
    squish(sub("^\\s*#' ?", "", readLines(path, warn = FALSE)))
}

## The evidence note of a method, as the shipped card and the shipped
## prose file give it.
evidenceTexts <- function(step, id) {
    card <- readLines(system.file("methods", step, paste0(id, ".md"),
                                  package = "MastroLab"), warn = FALSE)
    prose <- read.dcf(system.file("scripts", "method-prose.dcf",
                                  package = "MastroLab"))
    key <- paste(step, id, sep = ":")
    c(
        card = squish(card[startsWith(card, "- **Summary:**")]),
        dcf = squish(prose[trimws(prose[, "key"]) == key, "evidenceNote"])
    )
}

## The help of imputeMissing(), as roxygen source and as help page.
imputeHelpTexts <- function() {
    c(rox = sourceText("R", "imputeMissing.R"),
      rd = sourceText("man", "imputeMissing.Rd"))
}

test_that("knnSample documentation attributes Do et al. accurately", {
    for (s in evidenceTexts("imputation", "knnSample")) {
        expect_match(
            s, "Do et al. (2018) compared 31 imputation methods",
            fixed = TRUE
        )
        expect_match(
            s,
            paste(
                "outperformed plain sample-wise kNN without variable",
                "pre-selection (KNN-obs)"
            ),
            fixed = TRUE
        )
    }
    help <- imputeHelpTexts()
    skip_if(length(help) < 2L, "package source (R/, man/) not available")
    for (s in help) {
        ## Do et al. (2018) is cited accurately in ?imputeMissing.
        expect_match(s, "Do et al. (2018) compared 31 methods", fixed = TRUE)
        expect_match(
            s,
            "kNN over samples with pre-selection of variables (KNN-obs-sel)",
            fixed = TRUE
        )
    }
})

test_that("tiger evidence note lists only methods tested in its paper", {
    for (s in evidenceTexts("drift", "tiger")) {
        expect_match(
            s,
            paste(
                "Compared against four methods (NF, LOESS, SERRF and WaveICA)",
                "across three human cohorts in Han et al. (2022)"
            ),
            fixed = TRUE
        )
    }
})

test_that("measuredFactor note attributes urine studies accurately", {
    for (s in evidenceTexts("normalization", "measuredFactor")) {
        expect_match(
            s,
            paste(
                "In urine \\(Chetwynd et al\\. 2016\\), normali[sz]ing to",
                "osmolality, creatinine or total signal after the analysis"
            )
        )
        expect_match(
            s,
            paste(
                "Specific gravity or PQN were more reliable than creatinine",
                "(Rosen Vollmar et al. 2019)."
            ),
            fixed = TRUE
        )
    }
})

test_that("zero imputation evidence note cites Gromski accurately", {
    for (s in evidenceTexts("imputation", "zero")) {
        expect_match(
            s,
            paste(
                "In Gromski et al. (2014) zero replacement, like kNN and",
                "median, performed relatively well after random forest"
            ),
            fixed = TRUE
        )
    }
})

test_that("glossary blank threshold states it is MastroLab's default", {
    txt <- sourceText("vignettes", "articles", "glossary.Rmd")
    skip_if(is.null(txt), "glossary article not available")
    blank <- regmatches(txt, regexpr("### Blank .*?### ", txt, perl = TRUE))
    expect_length(blank, 1L)
    ## The threshold sits next to its reference; the entry says that the
    ## number is the package's own and what the reference reports.
    expect_match(blank, "above 0.20 of its median", fixed = TRUE)
    expect_match(blank, "The 0.20 is MastroLab's default", fixed = TRUE)
    expect_match(blank, "no criteria have been defined or agreed",
                 fixed = TRUE)
})

## Citation accuracy checks across method cards, help pages, and
## glossary entries.

test_that("qcRSC benchmark numbers are credited to Kirwan et al.", {
    for (s in evidenceTexts("drift", "qcRSC")) {
        expect_match(s, "(Kirwan et al. 2013, 2014)", fixed = TRUE)
        expect_match(
            s,
            "Kirwan et al. (2014) applied QC-RSC to the 8-batch MTBLS79",
            fixed = TRUE
        )
    }
})

test_that("qcRFSC summary describes pooled-QC random-forest rescaling", {
    for (s in evidenceTexts("drift", "qcRFSC")) {
        expect_match(
            s,
            "train a per-feature random forest on pooled-QC injection order",
            fixed = TRUE
        )
        expect_match(
            s,
            "rescale output back to each feature's pooled-QC median.",
            fixed = TRUE
        )
    }
})

test_that("halfMin evidence note describes its role accurately", {
    for (s in evidenceTexts("imputation", "halfMin")) {
        expect_match(
            s,
            paste(
                "Wei et al\\. \\(2018\\) favou?red QRILC and Kokla et al\\.",
                "\\(2019\\) favou?red minimum imputation"
            )
        )
    }
})

test_that("glossary log offset notes it is learned from the data", {
    txt <- sourceText("vignettes", "articles", "glossary.Rmd")
    skip_if(is.null(txt), "glossary article not available")
    logItem <- regmatches(
        txt, regexpr("- \\*\\*log\\*\\*: .*?- \\*\\*glog\\*\\*", txt,
                     perl = TRUE)
    )
    expect_length(logItem, 1L)
    expect_match(
        logItem,
        "offset 0 when every finite value on the fitting set is positive",
        fixed = TRUE
    )
    expect_match(logItem, "learned from the data.", fixed = TRUE)
})

test_that("measuredFactor card cites its method references accurately", {
    card <- squish(readLines(system.file(
        "methods", "normalization", "measuredFactor.md", package = "MastroLab"
    ), warn = FALSE))
    expect_match(card, "Chetwynd AJ et al. (2016)", fixed = TRUE)
    expect_match(card, "Mervant L et al. (2021)", fixed = TRUE)
    expect_match(card, "Rosen Vollmar AK et al. (2019)", fixed = TRUE)
})

test_that("?imputeMissing recommends rf alone for MAR and mixed gaps", {
    help <- imputeHelpTexts()
    skip_if(length(help) < 2L, "package source (R/, man/) not available")
    code <- function(id) sprintf("(`\"%s\"`|\\\\code\\{\"%s\"\\})", id, id)
    for (s in help) {
        expect_match(
            s, paste(code("rf"), "is preferred for MAR/mixed missingness")
        )
        ## knnSample is described with the card's sentence.
        expect_match(s, paste(
            "while kNN over samples without it \\(KNN-obs\\), which is what",
            code("knnSample"), "runs, consistently showed poor performance",
            "across all evaluation schemes."
        ))
    }
})

test_that("normalizeSamples documentation describes blank handling", {
    rox <- sourceText("R", "normalizeSamples.R")
    rd <- sourceText("man", "normalizeSamples.Rd")
    skip_if(is.null(rox) || is.null(rd), "package source not available")
    for (s in c(rox, rd)) {
        expect_match(
            s, "uses all active samples except blanks", fixed = TRUE
        )
        expect_match(
            s, "and dilution QCs, so that neither pulls the reference spectrum",
            fixed = TRUE
        )
        expect_match(s, "blanks are left out of the reference", fixed = TRUE)
    }
})

test_that("glossary symmetry entry describes blank handling accurately", {
    txt <- sourceText("vignettes", "articles", "glossary.Rmd")
    skip_if(is.null(txt), "glossary article not available")
    sym <- regmatches(
        txt, regexpr("### Symmetry factor .*?### ", txt, perl = TRUE)
    )
    expect_length(sym, 1L)
    expect_match(
        sym,
        "warns about non-blank samples outside the expected symmetric band",
        fixed = TRUE
    )
})

test_that("?diagnoseMissingness documents aboveLimit$trendMissingRate", {
    root <- pinRoot()
    skip_if(is.null(root), "package source not available")
    rPath <- file.path(root, "R", "diagnoseMissingness.R")
    skip_if(!file.exists(rPath), "R/diagnoseMissingness.R not available")
    rLines <- readLines(rPath, warn = FALSE)
    rox <- squish(sub("^\\s*#' ?", "", rLines[grepl("^\\s*#'", rLines)]))
    rd <- sourceText("man", "diagnoseMissingness.Rd")
    skip_if(is.null(rd), "man/diagnoseMissingness.Rd not available")
    for (s in c(rox, rd)) {
        expect_match(s, "trendMissingRate", fixed = TRUE)
    }
})
