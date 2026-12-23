#' @include asMastro.R
NULL

## Unified storage and retrieval for analysis, assessment, and model results
## inside a MastroExperiment.

.storeWholeResult <- function(x, name, value, verb, layer = NA_character_) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    ## An assessment stored again moves to the end, where `suggested()` and the
    ## assessment figures look for the newest one. Other results keep their
    ## place: `plotROC()` takes the first model.
    if (inherits(value, "mastroAssessment")) {
        rec$results[[name]] <- NULL
    }
    rec$results[[name]] <- list(
        value = value,
        verb = as.character(verb),
        layer = as.character(layer),
        features = rownames(x),
        samples = colnames(x)
    )
    S4Vectors::metadata(x)$mastroRecord <- rec
    x
}

.summaryRow <- function(name, kind, where, sameSet = TRUE) {
    data.frame(
        name = name,
        kind = kind,
        where = where,
        sameSet = sameSet,
        stringsAsFactors = FALSE
    )
}

## The log record of the verb that stored result `name` (its `output`).
.resultRecord <- function(x, name) {
    entries <- S4Vectors::metadata(x)$mastroRecord$provenance
    for (entry in rev(entries)) {
        outs <- strsplit(as.character(entry$output), ",", fixed = TRUE)[[1L]]
        if (name %in% outs) {
            return(entry)
        }
    }
    NULL
}

## The samples a verb tested, chosen again on `x` as the verb chose them:
## the active samples of the `samples` selection (study samples unless the
## record says otherwise), restricted to the compared classes for the
## supervised models. NULL when the choice cannot be made again.
.testedSampleMask <- function(x, meta, params) {
    sel <- if (is.null(params$samples)) "study" else params$samples
    mask <- tryCatch(
        .selectSampleMask(x, samples = sel), error = function(e) NULL
    )
    byClass <- meta$verb %in% c("fitPLSDA", "fitOPLSDA") &&
        !is.null(meta$classes)
    if (is.null(mask) || !byClass) {
        return(mask)
    }
    cd <- SummarizedExperiment::colData(x)
    if (!isTRUE(meta$group %in% colnames(cd))) {
        return(NULL)
    }
    mask & as.character(cd[[meta$group]]) %in% meta$classes
}

## Whether per-feature result `name` was computed on the samples `x` holds
## now: the hash of the samples its verb tested (kept with its log record,
## or in the result's lock) against the hash of the same choice made on `x`.
## Features follow the rows, so only the samples are checked. TRUE when no
## hash was kept: there is nothing to compare.
.perFeatureSameSet <- function(x, name, tbl) {
    meta <- S4Vectors::metadata(tbl)
    entry <- .resultRecord(x, name)
    stored <- entry$diagnostics$sampleHash
    if (is.null(stored)) {
        stored <- meta$lock$sampleHash
    }
    if (is.null(stored)) {
        return(TRUE)
    }
    mask <- .testedSampleMask(x, meta, entry$parameters)
    !is.null(mask) &&
        identical(.hashIdentifierVector(colnames(x)[mask]), stored)
}

.collectFeatureAndSlotResults <- function(x) {
    rows <- list()
    rd <- SummarizedExperiment::rowData(x)
    hasFeatRes <- "mastroResults" %in% colnames(rd) &&
        methods::is(rd$mastroResults, "DataFrame")
    if (hasFeatRes) {
        for (nm in colnames(rd$mastroResults)) {
            rows[[length(rows) + 1L]] <- .summaryRow(
                nm, "perFeature", "rowData$mastroResults",
                .perFeatureSameSet(x, nm, rd$mastroResults[[nm]])
            )
        }
    }
    for (nm in .reducedDimNamesFast(x)) {
        rows[[length(rows) + 1L]] <- .summaryRow(nm, "embedding", "reducedDims")
    }
    for (nm in .rowPairNamesFast(x)) {
        rows[[length(rows) + 1L]] <- .summaryRow(nm, "featureGraph", "rowPairs")
    }
    for (nm in .colPairNamesFast(x)) {
        rows[[length(rows) + 1L]] <- .summaryRow(nm, "sampleGraph", "colPairs")
    }
    rows
}

.collectDatasetResults <- function(x) {
    rows <- list()
    rec <- S4Vectors::metadata(x)$mastroRecord
    if (is.null(rec) || length(rec$results) == 0L) {
        return(rows)
    }
    for (nm in names(rec$results)) {
        item <- rec$results[[nm]]
        same <- identical(item$features, rownames(x)) &&
            identical(item$samples, colnames(x))
        rows[[length(rows) + 1L]] <- .summaryRow(
            nm, "dataset", "metadata$mastroRecord$results", same
        )
    }
    rows
}

.collectResultsSummary <- function(x) {
    rows <- c(.collectFeatureAndSlotResults(x), .collectDatasetResults(x))
    if (length(rows) == 0L) {
        return(data.frame(
            name = character(),
            kind = character(),
            where = character(),
            sameSet = logical(),
            stringsAsFactors = FALSE
        ))
    }
    do.call(rbind, rows)
}

## One wording for every stored result that no longer matches `x`.
.warnStaleResult <- function(x, name, computedOn) {
    .mastroWarn(.cliLiteral(sprintf(
        paste(
            "Result \"%s\" was computed on %s, which differs from the current",
            "object (%d features, %d samples)."
        ),
        name, computedOn, nrow(x), ncol(x)
    )))
}

.extractStoredResult <- function(x, name, hit) {
    kind <- hit$kind
    if (identical(kind, "perFeature")) {
        if (!isTRUE(hit$sameSet)) {
            .warnStaleResult(x, name, "another set of samples")
        }
        return(SummarizedExperiment::rowData(x)$mastroResults[[name]])
    }
    if (identical(kind, "embedding")) {
        return(SingleCellExperiment::reducedDim(x, name))
    }
    if (identical(kind, "featureGraph")) {
        return(SingleCellExperiment::rowPair(x, name))
    }
    if (identical(kind, "sampleGraph")) {
        return(SingleCellExperiment::colPair(x, name))
    }
    item <- S4Vectors::metadata(x)$mastroRecord$results[[name]]
    if (!isTRUE(hit$sameSet)) {
        .warnStaleResult(x, name, sprintf(
            "%d features and %d samples",
            length(item$features), length(item$samples)
        ))
    }
    item$value
}

#' List or retrieve results stored inside a MastroExperiment
#'
#' Lists every statistical contrast, embedding, network graph, or dataset-level
#' assessment stored inside `x` when `name = NULL`, or extracts a single named
#' result. `sameSet` is `FALSE` when the features or samples of `x` changed
#' after a whole-dataset result, or when a per-feature result (contrast,
#' ANOVA, VIP, or robustness table) no longer matches the samples `x` would
#' use. Retrieving that result warns that it came from a different set.
#'
#' @inheritParams mastroParams
#' @param name Optional character string naming one stored result to retrieve,
#'     or `NULL` (default) to list all stored results.
#' @param verbose Logical scalar accepted for API consistency across accessor
#'     verbs; `results()` runs silently.
#'
#' @return When `name = NULL`, a summary `data.frame` of stored results. Its
#'     columns are `name`, `kind`, `where`, and `sameSet`. When `name` is
#'     supplied, returns the stored result object (`DataFrame`, embedding
#'     matrix, `SelfHits`, or report object).
#'
#' @section What it needs:
#' A `MastroExperiment` object.
#'
#' @family object
#' @seealso `layers()`, `provenance()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' results(ex)
results <- function(x, name = NULL, verbose = TRUE) {
    x <- .asMastro(x, requireRecord = FALSE)
    summaryTbl <- .collectResultsSummary(x)
    if (is.null(name)) {
        return(summaryTbl)
    }
    validName <- is.character(name) && length(name) == 1L &&
        name %in% summaryTbl$name
    if (!validName) {
        available <- if (nrow(summaryTbl) > 0L) {
            paste0('"', summaryTbl$name, '"', collapse = ", ")
        } else {
            "none stored yet"
        }
        .mastroAbort(c(
            "Result {.val {name}} was not found in {.arg x}.",
            "i" = .cliLiteral(sprintf("Stored results: %s.", available))
        ))
    }
    hit <- summaryTbl[summaryTbl$name == name, , drop = FALSE][1L, ]
    .extractStoredResult(x, name, hit)
}
