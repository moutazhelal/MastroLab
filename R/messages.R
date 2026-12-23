## Internal helpers for structured, actionable messages, warnings, and
## errors.

## The frame of the exported MastroLab function the user called, so an error
## is headed "Error in `normalizeSamples()`" and never names an internal
## helper. Looks at the call stack from the outside in; when no exported
## function is on it (a helper called directly, as in tests), `fallback` is
## used.
.userCallFrame <- function(fallback) {
    pkgNs <- topenv(environment(.mastroInform))
    if (!isNamespace(pkgNs)) {
        return(fallback)
    }
    exported <- getNamespaceExports(pkgNs)
    for (idx in seq_len(sys.nframe())) {
        head <- sys.call(idx)[[1L]]
        fnName <- if (is.symbol(head)) {
            as.character(head)
        } else if (is.call(head) && length(head) == 3L) {
            as.character(head[[3L]])
        } else {
            ""
        }
        isVerb <- length(fnName) == 1L && fnName %in% exported &&
            identical(environment(sys.function(idx)), pkgNs)
        if (isVerb) {
            return(sys.frame(idx))
        }
    }
    fallback
}

.mastroAbort <- function(
    message,
    class = "mastro_error_input",
    call = parent.frame(),
    parent = NULL
) {
    if (missing(call)) {
        call <- .userCallFrame(parent.frame())
    }
    cli::cli_abort(
        message = message,
        class = unique(c(class, "mastro_error")),
        call = call,
        parent = parent,
        .envir = parent.frame()
    )
}

## Warnings raised since the current verb started, as shown to the user.
## `.resolveLayer()` empties it when a processing verb starts and
## `.applyStep()` copies it into the step's log record, so warnings raised
## before the worker runs (the order override, pre-flight notes) are
## recorded too.
.warningLog <- new.env(parent = emptyenv())
.warningLog$messages <- character()

.resetWarningLog <- function() {
    .warningLog$messages <- character()
    invisible(NULL)
}

## Appends any warnings raised after `.applyStep()` returned to the most recent
## provenance record and clears `.warningLog` so nothing leaks to the next step.
.appendPostStepWarnings <- function(x) {
    msgs <- .warningLog$messages
    .resetWarningLog()
    if (length(msgs) == 0L) {
        return(x)
    }
    rec <- S4Vectors::metadata(x)$mastroRecord
    nProv <- length(rec$provenance)
    if (nProv < 1L) {
        return(x)
    }
    rec$provenance[[nProv]]$warnings <- unique(c(
        rec$provenance[[nProv]]$warnings, msgs
    ))
    S4Vectors::metadata(x)$mastroRecord <- rec
    x
}

.mastroWarn <- function(
    message,
    class = "mastro_warning_input"
) {
    envir <- parent.frame()
    withCallingHandlers(
        cli::cli_warn(
            message = message,
            class = unique(c(class, "mastro_warning")),
            .envir = envir
        ),
        warning = function(w) {
            .warningLog$messages <- c(
                .warningLog$messages, conditionMessage(w)
            )
        }
    )
}

## Evaluates `expr` without the warnings whose message contains `text`; every
## other warning is shown. For the one warning of a backend that MastroLab
## reports in its own words (the packages it is used for do not translate
## their messages). The texts are compared by bytes: the message can hold a
## feature name that is not valid text in the session's encoding.
.withoutWarning <- function(expr, text) {
    withCallingHandlers(expr, warning = function(w) {
        if (grepl(text, conditionMessage(w), fixed = TRUE, useBytes = TRUE)) {
            invokeRestart("muffleWarning")
        }
    })
}

.mastroInform <- function(message, verbose = TRUE, class = NULL) {
    if (isTRUE(verbose)) {
        cls <- if (is.null(class)) NULL else unique(c(class, "mastro_message"))
        cli::cli_inform(message = message, class = cls, .envir = parent.frame())
    }
    invisible(NULL)
}

## Formats a character vector with at most `maxItems` named examples followed
## by "and N more".
.formatExamples <- function(items, maxItems = 5L) {
    items <- as.character(items)
    nItems <- length(items)
    if (nItems == 0L) {
        return("none")
    }
    shown <- utils::head(items, maxItems)
    quoted <- paste0('"', shown, '"', collapse = ", ")
    if (nItems <= maxItems) {
        return(quoted)
    }
    sprintf("%s, and %d more", quoted, nItems - maxItems)
}

## Reads the package website base URL from DESCRIPTION's URL field so
## roxygen article links stay tied to one source.
.mastroWebsiteUrl <- function() {
    descPath <- system.file("DESCRIPTION", package = "MastroLab")
    urls <- read.dcf(descPath, fields = "URL")[1L]
    parts <- trimws(strsplit(urls, "[,[:space:]]+")[[1L]])
    parts <- parts[nzchar(parts)]
    site <- parts[!grepl("^https?://github\\.com/", parts)][1L]
    sub("/+$", "", site)
}

## Builds a Markdown link to a website article under /articles/<slug>.html.
.articleLink <- function(slug, label = NULL) {
    titles <- c(
        "drift-and-batch-correction" = "Drift and batch correction",
        "figures-and-reporting" = "Figures and reporting",
        "validated-multivariate-models" = "Validated multivariate models",
        "from-a-spreadsheet" = "From your spreadsheet to MastroLab"
    )
    txt <- if (!is.null(label)) {
        label
    } else if (slug %in% names(titles)) {
        unname(titles[[slug]])
    } else {
        slug
    }
    sprintf("[%s](%s/articles/%s.html)", txt, .mastroWebsiteUrl(), slug)
}
