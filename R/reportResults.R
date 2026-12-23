#' @include methodsText.R
NULL

## Parameterized HTML statistical, multivariate, and multiverse robustness
## report (`reportResults`).

.isPValueColumn <- function(nms) {
    grepl("(^p[A-Z])|[pP]Value$", nms)
}

## Table as printed in the report: p- and q-value columns in scientific
## notation with three significant digits, so that a small value is never
## shown as 0.0000; other numeric columns to four significant digits.
.formatReportTable <- function(tbl) {
    out <- as.data.frame(tbl, stringsAsFactors = FALSE)
    isP <- .isPValueColumn(colnames(out))
    for (j in seq_along(out)) {
        col <- out[[j]]
        if (!is.numeric(col) || is.integer(col)) {
            next
        }
        txt <- if (isP[j]) {
            formatC(col, format = "e", digits = 2L)
        } else {
            formatC(signif(col, 4L), format = "g", digits = 4L)
        }
        txt[is.na(col)] <- "NA"
        out[[j]] <- txt
    }
    out
}

## Plain sentence for a result computed on a layer whose lineage used group
## labels or was forced past an invalid step order (flagged in every
## downstream result and report), or "" when neither.
.resultFlagNote <- function(usesLabels, invalidOrder, what) {
    parts <- character()
    if (isTRUE(usesLabels)) {
        parts <- c(parts, paste(
            "the processing behind it used the biological group labels,",
            "so its p-values may be anti-conservative"
        ))
    }
    if (isTRUE(invalidOrder)) {
        parts <- c(parts, paste(
            "the processing behind it was forced past a step order that",
            "MastroLab classes as invalid (`allowInvalidOrder = TRUE`)"
        ))
    }
    if (length(parts) == 0L) {
        return("")
    }
    sprintf("**Flag for %s:** %s.", what, paste(parts, collapse = "; and "))
}

.layerFlags <- function(layerTbl, layerName, lock = NULL) {
    row <- layerTbl[match(layerName, layerTbl$name), , drop = FALSE]
    list(
        usesLabels = isTRUE(lock$usesLabels) || isTRUE(row$usesLabels),
        invalidOrder = isTRUE(lock$invalidOrder) || isTRUE(row$invalidOrder)
    )
}

.collectFeatureResultsSummary <- function(x) {
    rd <- SummarizedExperiment::rowData(x)
    hasMr <- "mastroResults" %in% colnames(rd) &&
        methods::is(rd$mastroResults, "DataFrame") &&
        ncol(rd$mastroResults) > 0L
    if (!hasMr) {
        return(list())
    }
    mr <- rd$mastroResults
    layerTbl <- layers(x)
    out <- lapply(colnames(mr), function(nm) {
        tbl <- as.data.frame(mr[[nm]])
        meta <- S4Vectors::metadata(mr[[nm]])
        fl <- .layerFlags(layerTbl, meta$layer, meta$lock)
        ord <- if ("pValue" %in% colnames(tbl)) {
            order(tbl$pValue, na.last = TRUE)
        } else {
            seq_len(nrow(tbl))
        }
        top <- utils::head(tbl[ord, , drop = FALSE], 15L)
        list(
            name = nm, table = tbl, metadata = meta,
            topTable = .formatReportTable(top),
            flagNote = .resultFlagNote(
                fl$usesLabels, fl$invalidOrder, sprintf("result \"%s\"", nm)
            )
        )
    })
    stats::setNames(out, colnames(mr))
}

.collectWholeResultsByClass <- function(x, clsName) {
    rec <- S4Vectors::metadata(x)$mastroRecord$results
    if (is.null(rec) || length(rec) == 0L) {
        return(list())
    }
    hits <- Filter(function(nm) {
        inherits(rec[[nm]]$value, clsName)
    }, names(rec))
    out <- lapply(hits, function(nm) rec[[nm]]$value)
    stats::setNames(out, hits)
}

## What the report prints for each stored result besides the result itself:
## the formatted tables and the flag sentences.
.buildReportNotes <- function(x, mVals, robs) {
    layerTbl <- layers(x)
    modelNotes <- lapply(names(mVals), function(nm) {
        v <- mVals[[nm]]
        fl <- .layerFlags(layerTbl, v$layer, v$lock)
        out <- list(
            summaryTable = .formatReportTable(v$summary),
            flagNote = .resultFlagNote(
                fl$usesLabels, fl$invalidOrder, sprintf("model \"%s\"", nm)
            )
        )
        ## Only for a model whose CV-ANOVA p-value was not reported.
        if (!is.null(v$cvAnovaWithheld)) {
            out$cvAnovaNote <- .cvAnovaWithheldText(
                v$block, TRUE, v$blockDesign, v$cvAnovaWithheld
            )
        }
        out
    })
    robNotes <- lapply(names(robs), function(nm) {
        r <- robs[[nm]]
        list(
            pipelineTable = .formatReportTable(r$pipelineTable),
            flagNote = .resultFlagNote(
                r$flags$usesLabels, r$flags$invalidOrder,
                sprintf("robustness result \"%s\"", nm)
            )
        )
    })
    list(
        models = stats::setNames(modelNotes, names(mVals)),
        robustness = stats::setNames(robNotes, names(robs))
    )
}

.buildResultsReportPayload <- function(x, title) {
    fRes <- .collectFeatureResultsSummary(x)
    mVals <- .collectWholeResultsByClass(x, "mastroModelValidation")
    robs <- .collectWholeResultsByClass(x, "mastroRobustness")
    embNms <- .reducedDimNamesFast(x)
    hasAny <- length(fRes) > 0L || length(mVals) > 0L ||
        length(robs) > 0L || length(embNms) > 0L
    if (!hasAny) {
        .mastroAbort(
            c(
                "No statistical, model, or robustness results found on `x`.",
                "i" = paste(
                    "Run `testContrast()`, `testANOVA()`, `fitPCA()`,",
                    "`fitPLSDA()`, or `assessRobustness()` before",
                    "`reportResults()`."
                )
            ),
            class = "mastro_error_requirement"
        )
    }
    mt <- methodsText(x, format = "text", includeBibtex = TRUE)
    structure(
        list(
            title = as.character(title),
            generatedAt = format(
                Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"
            ),
            mastroVersion = as.character(utils::packageVersion("MastroLab")),
            recordedVersions = .recordedVersions(
                provenance(x, asList = TRUE)
            ),
            nFeatures = nrow(x),
            nSamples = ncol(x),
            layers = layers(x),
            featureResults = fRes,
            modelValidations = mVals,
            robustness = robs,
            notes = .buildReportNotes(x, mVals, robs),
            embeddings = embNms,
            methods = mt,
            methodsMarkdown = .linkifyReportDois(mt$text)
        ),
        class = "mastroResultsReport"
    )
}

## Turns bare `doi:10.xxxx/...` tokens in report prose into standard HTTPS
## Markdown links so rendered standalone HTML reports never emit non-HTTP
## `doi:` hrefs. Already-linked `[doi:...]` tokens are left untouched.
.linkifyReportDois <- function(txt) {
    if (!is.character(txt) || length(txt) == 0L) {
        return(txt)
    }
    gsub(
        "(?<!\\[)doi:(10\\.[0-9]{4,9}/[^\\s<>\"'\\)\\]]*[^\\s<>\"'\\)\\].,;:])",
        "[doi:\\1](https://doi.org/\\1)",
        txt, perl = TRUE
    )
}

.requireReportPkgs <- function() {
    for (pkg in c("rmarkdown", "knitr")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            .mastroAbort(
                c(
                    .cliLiteral(sprintf(
                        "Rendering HTML report requires package \"%s\".", pkg
                    )),
                    "i" = .cliLiteral(sprintf(
                        "Install it with `BiocManager::install(\"%s\")`.", pkg
                    ))
                ),
                class = "mastro_error_backend"
            )
        }
    }
}

.renderResultsReportHTML <- function(x, payload, outputFile, title, quiet) {
    .requireReportPkgs()
    tplPath <- system.file(
        "rmarkdown", "templates", "results-report", "skeleton",
        "skeleton.Rmd", package = "MastroLab"
    )
    if (!nzchar(tplPath) || !file.exists(tplPath)) {
        .mastroAbort(
            "Results report R Markdown template not found in MastroLab."
        )
    }
    outDir <- dirname(outputFile)
    if (!dir.exists(outDir)) {
        dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
    }
    outAbs <- file.path(
        normalizePath(outDir, mustWork = TRUE), basename(outputFile)
    )
    workDir <- tempfile("mastro_resreport_")
    dir.create(workDir, recursive = TRUE)
    on.exit(unlink(workDir, recursive = TRUE), add = TRUE)
    localRmd <- file.path(workDir, "results-report.Rmd")
    file.copy(tplPath, localRmd, overwrite = TRUE)
    ## render() adds ".html" to a name without an extension.
    outPath <- rmarkdown::render(
        input = localRmd,
        output_file = basename(outAbs),
        output_dir = dirname(outAbs),
        params = list(
            mastroObject = x,
            reportData = payload,
            reportTitle = title
        ),
        envir = new.env(parent = globalenv()),
        quiet = isTRUE(quiet)
    )
    normalizePath(outPath, mustWork = TRUE)
}

#' Assemble or render a statistical, multivariate, and robustness report
#'
#' Collects stored analysis results into a structured `mastroResultsReport`
#' object and optionally renders a self-contained HTML report (`outputFile`).
#' Included outputs are univariate results (`testContrast()`, `testANOVA()`),
#' cross-pipeline multiverse robustness summaries (`assessRobustness()`),
#' provenance-backed `methodsText()` with BibTeX, and multivariate embeddings
#' and validations (`fitPCA()`, `fitPLSDA()`, `fitOPLSDA()`). `reportResults()`
#' is read-only and never modifies `x`.
#'
#' @details
#' Rendered reports apply four formatting and transparency rules.
#' - *p*- and *q*-values are printed in scientific notation (so a small value
#'   is never shown as `0.0000`).
#' - Any result whose processing used group labels or was forced past an
#'   invalid step order is flagged in a sentence above its section.
#' - Any plot that cannot be drawn is replaced by a sentence saying so and
#'   why.
#' - The overview names the MastroLab version(s) recorded in the provenance
#'   log separately from the version that generated the report.
#'
#' @inheritParams mastroParams
#' @param outputFile Optional character string giving the destination `.html`
#'     path. When `NULL` (default), returns the `mastroResultsReport` summary
#'     object invisibly without rendering HTML.
#' @param title Character string setting the HTML report title.
#' @param quiet Logical scalar (`TRUE` by default) passed to
#'     `rmarkdown::render()`.
#'
#' @return When `outputFile = NULL`, a `mastroResultsReport` list (invisibly).
#'     When `outputFile` is supplied, renders the HTML file and returns its
#'     normalized path.
#'
#' @section What it needs:
#' - A `MastroExperiment` containing at least one stored statistical table,
#'   embedding/model validation, or `mastroRobustness` result. Rendering HTML
#'   requires `rmarkdown`, `knitr`, and `pandoc`.
#'
#' @references
#' Kirwan JA et al. (2022) Quality assurance and quality control reporting in
#' untargeted metabolic phenotyping: mQACC recommendations for analytical
#' quality management. *Metabolomics* 18(9):70.
#' \doi{10.1007/s11306-022-01926-3}
#'
#' @family reporting
#' @seealso `methodsText()`, `reportQC()`, `reportAssessment()`, and the
#'     website article `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testContrast(
#'     ex, group = "group", contrast = c("treated", "control"),
#'     covariates = "batch", verbose = FALSE
#' )
#' repObj <- reportResults(ex, verbose = FALSE)
#' names(repObj$featureResults)
reportResults <- function(
    x, outputFile = NULL,
    title = "MastroLab Statistical & Robustness Report",
    quiet = TRUE, verbose = TRUE
) {
    if (!is.null(outputFile) && !.isSingleString(outputFile)) {
        .mastroAbort("`outputFile` must be a single file path or `NULL`.")
    }
    x <- .asMastro(x, requireRecord = TRUE)
    payload <- .buildResultsReportPayload(x, title)
    if (is.null(outputFile)) {
        .mastroInform(
            sprintf(
                paste(
                    "Assembled results report (%d feature table(s),",
                    "%d validation(s), %d robustness run(s))."
                ),
                length(payload$featureResults),
                length(payload$modelValidations),
                length(payload$robustness)
            ),
            verbose = verbose
        )
        return(invisible(payload))
    }
    outPath <- .renderResultsReportHTML(x, payload, outputFile, title, quiet)
    .mastroInform(
        .cliLiteral(sprintf(
            "Rendered HTML results report to \"%s\".", outPath
        )),
        verbose = verbose
    )
    outPath
}

#' @export
print.mastroResultsReport <- function(x, ...) {
    cat(sprintf(
        "mastroResultsReport: %s (%d features x %d samples)\n",
        x$title, x$nFeatures, x$nSamples
    ))
    cat(sprintf(
        "  Feature tables: %d | Model validations: %d | Robustness: %d\n",
        length(x$featureResults), length(x$modelValidations),
        length(x$robustness)
    ))
    invisible(x)
}
