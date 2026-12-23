#' @include plotAssessment.R
NULL

## Parameterized HTML assessment report (`reportAssessment`).

.collectAssessmentsForReport <- function(x, result = NULL) {
    if (inherits(x, "mastroAssessment")) {
        nm <- if (!is.null(x$name) && nzchar(x$name)) x$name else x$step
        return(stats::setNames(list(x), nm))
    }
    x <- .asMastro(x, requireRecord = TRUE)
    if (!is.null(result)) {
        badRes <- !is.character(result) || length(result) == 0L ||
            any(!nzchar(result))
        if (badRes) {
            .mastroAbort(
                "{.arg result} must be result name(s) or {.code NULL}."
            )
        }
        out <- lapply(result, function(nm) .extractAssessmentObject(x, nm))
        names(out) <- result
        return(out)
    }
    rec <- S4Vectors::metadata(x)$mastroRecord
    resList <- rec$results
    isAssess <- vapply(resList, function(item) {
        inherits(item$value, "mastroAssessment")
    }, logical(1))
    nms <- names(resList)[isAssess]
    if (length(nms) == 0L) {
        .mastroAbort(c(
            "No stored method assessments found on {.arg x}.",
            "i" = paste(
                "Run one or more {.fn assess*} functions (e.g.",
                "{.code x <- assessNormalization(x)}) before",
                "{.fn reportAssessment}."
            )
        ))
    }
    out <- lapply(nms, function(nm) results(x, nm))
    names(out) <- nms
    out
}

.renderAssessmentReportHTML <- function(payload, outputFile, title, quiet) {
    for (pkg in c("rmarkdown", "knitr")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            .mastroAbort(
                c(
                    paste(
                        "Rendering an HTML assessment report requires package",
                        "{.val {pkg}}."
                    ),
                    "i" = paste(
                        "Install it with",
                        "{.code BiocManager::install(\"{pkg}\")}."
                    )
                ),
                class = "mastro_error_backend"
            )
        }
    }
    tplPath <- system.file(
        "rmarkdown", "templates", "assessment-report", "skeleton",
        "skeleton.Rmd", package = "MastroLab"
    )
    if (!nzchar(tplPath) || !file.exists(tplPath)) {
        .mastroAbort(
            "Assessment report R Markdown template not found in MastroLab."
        )
    }
    outDir <- dirname(outputFile)
    if (!dir.exists(outDir)) {
        dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
    }
    outAbs <- file.path(
        normalizePath(outDir, mustWork = TRUE), basename(outputFile)
    )
    workDir <- tempfile("mastro_assessreport_")
    dir.create(workDir, recursive = TRUE)
    on.exit(unlink(workDir, recursive = TRUE), add = TRUE)
    localRmd <- file.path(workDir, "assessment-report.Rmd")
    file.copy(tplPath, localRmd, overwrite = TRUE)

    ## render() adds ".html" to a name without an extension.
    outPath <- rmarkdown::render(
        input = localRmd,
        output_file = basename(outAbs),
        output_dir = dirname(outAbs),
        params = list(reportData = payload, reportTitle = title),
        envir = new.env(parent = globalenv()),
        quiet = isTRUE(quiet)
    )
    normalizePath(outPath, mustWork = TRUE)
}

#' Assemble or render an HTML method-assessment report
#'
#' Collects one or all stored `mastroAssessment` results on `x` (including
#' candidate status rows, primary criteria, paired bootstrap 95% difference
#' intervals, complexity tiers, and assumption alarms) into a structured
#' `mastroAssessmentReport` object. When `outputFile` is supplied, also
#' renders a self-contained HTML report via MastroLab's parameterized R
#' Markdown template. `reportAssessment()` is read-only and never modifies
#' `x`.
#'
#' @param x A `MastroExperiment`, `SummarizedExperiment`, or `mastroAssessment`
#'     object.
#' @param result Optional character vector naming stored assessment result(s)
#'     on `x` to include. When `NULL` (default), includes every stored
#'     `mastroAssessment` on `x`.
#' @param outputFile Optional character string giving the destination `.html`
#'     path. When `NULL` (default), returns the `mastroAssessmentReport` summary
#'     object invisibly without rendering HTML.
#' @param title Character string setting the HTML report title.
#' @param quiet Logical scalar (`TRUE` by default) passed to
#'     `rmarkdown::render()`.
#' @inheritParams mastroParams
#'
#' @return When `outputFile = NULL`, a `mastroAssessmentReport` list
#'     (invisibly). When `outputFile` is supplied, renders the HTML report and
#'     returns its normalized file path.
#'
#' @section What it needs:
#' A `mastroAssessment` object or a `MastroExperiment` containing at least one
#' stored assessment. Supported assessments come from `assessDrift()`,
#' `assessBatch()`, `assessNormalization()`, `assessTransformation()`,
#' `assessImputation()`, `assessScaling()`, and `assessPipelines()`. Rendering
#' HTML requires `rmarkdown`, `knitr`, and
#' `pandoc`.
#'
#' @references
#' Wiesenfarth M et al. (2021) Methods and open-source toolkit for analyzing and
#' visualizing challenge results. *Sci Rep* 11(1):2369.
#' \doi{10.1038/s41598-021-82017-6}
#'
#' @family assessment
#' @seealso `assessStep()`, `assessPipelines()`, `suggested()`,
#'     `plotAssessmentSummary()`, `reportQC()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- assessNormalization(
#'     exampleData(),
#'     candidates = c("none", "pqn", "mdfc"),
#'     verbose = FALSE
#' )
#' repObj <- reportAssessment(ex, verbose = FALSE)
#' names(repObj$assessments)
reportAssessment <- function(
    x,
    result = NULL,
    outputFile = NULL,
    title = "MastroLab Method Assessment Report",
    quiet = TRUE,
    verbose = TRUE
) {
    if (!is.null(outputFile) && !.isSingleString(outputFile)) {
        .mastroAbort(
            "{.arg outputFile} must be a single file path or {.code NULL}."
        )
    }
    assessments <- .collectAssessmentsForReport(x, result = result)
    payload <- structure(
        list(
            title = as.character(title),
            generatedAt = format(
                Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"
            ),
            mastroVersion = as.character(utils::packageVersion("MastroLab")),
            assessments = assessments
        ),
        class = "mastroAssessmentReport"
    )
    if (is.null(outputFile)) {
        .mastroInform(
            .cliLiteral(sprintf(
                "Prepared assessment report summary (%d assessment(s): %s).",
                length(assessments), paste(names(assessments), collapse = ", ")
            )),
            verbose = verbose
        )
        return(invisible(payload))
    }
    outPath <- .renderAssessmentReportHTML(payload, outputFile, title, quiet)
    .mastroInform(
        "Rendered HTML assessment report to {.path {outPath}}.",
        verbose = verbose
    )
    outPath
}
