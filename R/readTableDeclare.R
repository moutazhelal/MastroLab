#' @include readTableLocate.R
NULL

## What the user declares about the table (`readTable()`): the layout, the
## columns (by built name, by position, or both, with renaming), and the
## header rows that hold sample IDs and sample information. The reader
## detects and reports; it applies nothing that was not declared.

.tableLayouts <- c("columns", "rows", "long")

## The layouts each argument belongs to.
.tableLayoutArgs <- list(
    featureId = "columns", annotation = c("columns", "long"),
    sampleIdRow = "columns", sampleInfoRows = "columns",
    sampleId = "rows", sampleInfo = c("rows", "long"),
    values = c("columns", "rows"), long = "long"
)

## The arguments that declare columns, in the order they are resolved.
.tableColumnArgs <- c(
    "featureId", "sampleId", "long", "annotation", "sampleInfo", "values",
    "drop"
)

.abortNoLayout <- function() {
    .mastroAbort(c(
        "{.arg samplesIn} is required: it says how the table is laid out.",
        "i" = "{.code samplesIn = \"columns\"}: one row per metabolite, one
            column per sample.",
        "i" = "{.code samplesIn = \"rows\"}: one row per sample, one column
            per metabolite.",
        "i" = "{.code samplesIn = \"long\"}: one row per value (metabolite,
            sample, value)."
    ))
}

.abortNoSteps <- function() {
    .mastroAbort(c(
        "State whether the values are raw: {.code steps = character()} for
        raw values, or name the processing already applied.",
        "i" = "For example {.code steps = \"normalized\"} for values that were
            normalized before export. {.fn readTable} assumes nothing."
    ))
}

.isWholeNumber <- function(x, min = 1L) {
    is.numeric(x) && length(x) == 1L && !is.na(x) && x == round(x) &&
        x >= min
}

## The layout and the arguments that belong to it.
.checkTableLayout <- function(a) {
    known <- is.character(a$samplesIn) && length(a$samplesIn) == 1L &&
        a$samplesIn %in% .tableLayouts
    if (!known) {
        .abortNoLayout()
    }
    given <- names(.tableLayoutArgs)[!vapply(
        a[names(.tableLayoutArgs)], is.null, logical(1)
    )]
    wrong <- given[!vapply(
        .tableLayoutArgs[given], function(l) a$samplesIn %in% l, logical(1)
    )]
    if (length(wrong) > 0L) {
        .mastroAbort(c(
            "{.arg {wrong}} do{?es/} not belong to
            {.code samplesIn = \"{a$samplesIn}\"}.",
            "i" = "{.code \"columns\"}: {.arg featureId}, {.arg annotation},
                {.arg values}, {.arg drop}, {.arg sampleIdRow},
                {.arg sampleInfoRows}.",
            "i" = "{.code \"rows\"}: {.arg sampleId}, {.arg sampleInfo},
                {.arg values}, {.arg drop}.",
            "i" = "{.code \"long\"}: {.arg long}, {.arg annotation},
                {.arg sampleInfo}, {.arg drop}."
        ))
    }
}

.checkHeaderRows <- function(a) {
    if (!.isWholeNumber(a$headerRows)) {
        .mastroAbort(
            "{.arg headerRows} must be a whole number of at least 1."
        )
    }
    if (a$samplesIn != "columns" && a$headerRows != 1L) {
        .mastroAbort(c(
            "{.code samplesIn = \"{a$samplesIn}\"} takes exactly one header row;
            {.arg headerRows} is {a$headerRows}.",
            "i" = "Leave {.arg headerRows} out, and use {.arg range} to start
                the table at its one header row."
        ))
    }
}

## One column: a single name or position.
.isOneColumn <- function(el) {
    (is.character(el) || is.numeric(el)) && length(el) == 1L && !is.na(el)
}

## `long`: exactly the three names, each one column.
.isLongDeclaration <- function(long) {
    shaped <- (is.character(long) || is.list(long)) && length(long) == 3L
    shaped && setequal(names(long) %||% "", c("feature", "sample", "value")) &&
        all(vapply(long, .isOneColumn, logical(1)))
}

.checkLongArg <- function(a) {
    if (a$samplesIn == "long" && !.isLongDeclaration(a$long)) {
        .mastroAbort(c(
            "{.arg long} must name the three columns of a long table: the
            metabolite, the sample and the value.",
            .longSeveral(a$long),
            "i" = "For example {.code long = c(feature = \"Compound\", sample =
                \"Sample\", value = \"Area\")}; a column may also be given
                by its position, in a list."
        ))
    }
}

## The parts of `long` that name several columns: each of the three is
## one column.
.longSeveral <- function(long) {
    nm <- names(long) %||% rep("", length(long))
    if (!is.list(long) || !setequal(nm, c("feature", "sample", "value"))) {
        return(NULL)
    }
    several <- nm[lengths(long) > 1L]
    what <- c(feature = "metabolite", sample = "sample", value = "value")
    lines <- vapply(several, function(part) {
        sprintf(
            "`long[\"%s\"]` names %d columns: the %s must be one column%s.",
            part, length(long[[part]]), what[[part]],
            if (part == "feature") {
                paste(
                    "; several columns that together identify a metabolite",
                    "are not supported in a long table"
                )
            } else {
                ""
            }
        )
    }, character(1))
    stats::setNames(.cliEscape(lines), rep("x", length(lines)))
}

## `sampleInfoRows`: named header-row numbers, other than the ID row.
.isSampleInfoRows <- function(info, headerRows, idRow) {
    nm <- names(info) %||% ""
    named <- !anyNA(nm) && all(nzchar(nm)) && !anyDuplicated(nm)
    rowsOk <- is.numeric(info) && length(info) > 0L &&
        all(vapply(info, .isWholeNumber, logical(1)))
    named && rowsOk && all(info <= headerRows) && !any(info == idRow)
}

.checkHeaderRowArgs <- function(a) {
    if (a$samplesIn != "columns") {
        return(invisible(NULL))
    }
    idRow <- a$sampleIdRow %||% a$headerRows
    if (!.isWholeNumber(idRow) || idRow > a$headerRows) {
        .mastroAbort(
            "{.arg sampleIdRow} must be the number of a header row, from 1 to
            {a$headerRows}."
        )
    }
    info <- a$sampleInfoRows
    if (!is.null(info) && !.isSampleInfoRows(info, a$headerRows, idRow)) {
        .mastroAbort(c(
            "{.arg sampleInfoRows} must be a named vector of header-row
            numbers (from 1 to {a$headerRows}), other than the row of the
            sample IDs ({.arg sampleIdRow} = {idRow}).",
            "i" = "Names are the names of the sample information, e.g.
                {.code sampleInfoRows = c(group = 1)}; each name once."
        ))
    }
}

## The `steps` names readTable() accepts: processing states that the
## package records with a layer (`.validSetFlags`) and that some check
## reads. "normalized", "transformed", "imputed" and "scaled" are read by
## the order checks of the processing functions and of qcMetrics();
## "driftCorrected" and "batchCorrected" by combineIonModes() (raw layers
## must agree on their run columns). A state that is recorded but read by
## nothing is not accepted: declared, it would protect nothing.
.tableStepNames <- c(
    "driftCorrected", "batchCorrected", "normalized", "transformed",
    "imputed", "scaled"
)

## The functions whose methods record a processing state (from the
## registry and `.stepToVerbMap`).
.stepRecorders <- function(flag) {
    steps <- unique(unlist(lapply(.registryEntries(), function(e) {
        if (flag %in% e$sets) e$step
    })))
    verbs <- unname(.stepToVerbMap[steps])
    paste0(verbs[!is.na(verbs)], "()", collapse = ", ")
}

## Each accepted name with the functions that record it.
.stepVocabulary <- function() {
    vapply(.tableStepNames, function(flag) {
        sprintf("%s: recorded by %s", .showText(flag), .stepRecorders(flag))
    }, character(1), USE.NAMES = FALSE)
}

## `steps` of readTable(): `character()` (raw values) or accepted names. A
## name the package does not know would be recorded and never read, so a
## step could be applied again without a word; so would a state that the
## package records but reads nowhere.
.checkTableSteps <- function(steps) {
    if (!is.character(steps) || anyNA(steps)) {
        .mastroAbort(c(
            "{.arg steps} must be a character vector.",
            "i" = "{.code steps = character()} for raw values, or the names
                of the processing applied before export."
        ))
    }
    unknown <- unique(setdiff(steps, .tableStepNames))
    if (length(unknown) == 0L) {
        return(invisible(NULL))
    }
    lines <- .stepVocabulary()
    unread <- intersect(unknown, .validSetFlags)
    unread <- vapply(unread, function(flag) {
        sprintf(
            "%s is recorded by %s, but no check reads it, so it is not
            accepted.", .showText(flag), .stepRecorders(flag)
        )
    }, character(1), USE.NAMES = FALSE)
    .mastroAbort(c(
        "{.arg steps} name(s) {(.joinQuoted(unknown))} are not processing
        states that MastroLab reads.",
        "x" = "A name that no check reads would be recorded and never read:
            the step could be applied a second time without a word.",
        stats::setNames(.cliEscape(unread), rep("i", length(unread))),
        "i" = "The names MastroLab reads, with the functions that record
            them:",
        stats::setNames(.cliEscape(lines), rep(" ", length(lines))),
        "i" = "{.code steps = character()} declares raw values."
    ))
}

## Every check that needs no cell of the file: required arguments, the
## layout and its arguments, header rows, `long`, `steps`, the encoding,
## quoting and separator of a text file, and the declarations of the cell
## check (`tokens`, `decimal`).
.checkTableArgs <- function(a) {
    .checkTableLayout(a)
    .checkHeaderRows(a)
    .checkLongArg(a)
    .checkHeaderRowArgs(a)
    .checkTableSteps(a$steps)
    .checkEncodingArg(a$encoding)
    .checkQuoteArg(a$quote)
    .checkSepArg(a$sep, a$quote)
    .checkValueDeclarations(a$tokens, a$decimal)
}

## ---- Column declarations ---------------------------------------------------

.abortBadDeclaration <- function(argName) {
    .mastroAbort(c(
        "{.arg {argName}} must name columns: a character vector of column
        names, a numeric vector of positions, or a list mixing both.",
        "i" = "A named element renames its column, e.g. {.code annotation =
            list(pathway = \"SUPER_PATHWAY\", hmdb = 6)}."
    ))
}

.abortNamedSeveral <- function(argName, name, el) {
    example <- .namedSeveralExample(argName, name, el)
    .mastroAbort(c(
        "In {.arg {argName}}, the named element {(.showText(name))} holds
        {(length(el))} columns: a named element names one column (it gives
        that column its name).",
        "i" = if (is.null(example)) {
            "Put the other columns in an unnamed element."
        } else {
            "Put the other columns in an unnamed element, e.g.
            {.code {example}}."
        }
    ))
}

## The declaration of the stop above, split: all but the last column in an
## unnamed element, the last one under the name. NULL when the element is
## not the user's own columns (names, or whole positions): no example then.
.namedSeveralExample <- function(argName, name, el) {
    whole <- is.numeric(el) && !anyNA(el) && all(el == round(el))
    if (anyNA(el) || !(is.character(el) || whole)) {
        return(NULL)
    }
    rest <- el[-length(el)]
    one <- el[length(el)]
    if (!is.character(el)) {
        rest <- .formatPositions(as.integer(rest))
    } else if (length(rest) == 1L) {
        rest <- .showText(rest)
    } else {
        rest <- sprintf("c(%s)", paste(.showText(rest), collapse = ", "))
    }
    if (is.character(el)) {
        one <- .showText(one)
    }
    sprintf("%s = list(%s, %s = %s)", argName, rest, .showText(name), one)
}

## One element of a declaration: names or positions; a named element (a
## renaming) is one column.
.isDeclarationElement <- function(el, outerName, innerNames) {
    kindOk <- (is.character(el) || is.numeric(el)) && !anyNA(el)
    if (!kindOk || is.na(outerName)) {
        return(FALSE)
    }
    !nzchar(outerName) || (length(el) == 1L && !any(nzchar(innerNames)))
}

## The items of one declaration: each a column name or position, with the
## name it is stored under ("" keeps the built name).
.declarationItems <- function(decl, argName) {
    if (is.null(decl)) {
        return(list())
    }
    elems <- if (is.list(decl)) decl else as.list(decl)
    outer <- names(elems) %||% rep("", length(elems))
    items <- list()
    for (i in seq_along(elems)) {
        el <- elems[[i]]
        inner <- names(el) %||% rep("", length(el))
        if (!is.na(outer[i]) && nzchar(outer[i]) && length(el) > 1L) {
            .abortNamedSeveral(argName, outer[i], el)
        }
        if (!.isDeclarationElement(el, outer[i], inner)) {
            .abortBadDeclaration(argName)
        }
        rename <- if (nzchar(outer[i])) outer[i] else inner
        items <- c(items, lapply(seq_along(el), function(k) {
            list(value = el[[k]], name = rename[k])
        }))
    }
    items
}

## "position 5 (column E) "S1""
.columnLabel <- function(tab, pos) {
    sprintf(
        "position %d (column %s) %s", pos,
        .columnLetters(tab$columns[pos]), .showText(tab$names[pos])
    )
}

.columnListing <- function(tab, maxShown = 30L) {
    n <- length(tab$names)
    shown <- seq_len(min(n, maxShown))
    out <- paste(shown, .showText(tab$names[shown]), collapse = ", ")
    if (n > maxShown) {
        out <- sprintf("%s, and %d more", out, n - maxShown)
    }
    out
}

## Positions as R code: 7:15, or c(2, 5:9).
.formatPositions <- function(pos) {
    runs <- split(pos, cumsum(c(1L, diff(pos) != 1L)))
    parts <- vapply(runs, function(r) {
        if (length(r) == 1L) {
            as.character(r)
        } else {
            sprintf("%d:%d", min(r), max(r))
        }
    }, character(1), USE.NAMES = FALSE)
    if (length(parts) == 1L) {
        return(parts)
    }
    sprintf("c(%s)", paste(parts, collapse = ", "))
}

## The sample ID cell of every column (its cell in `sampleIdRow`): with
## "columns" a value column may also be named by it. NULL otherwise.
.valueIdCells <- function(tab, a) {
    if (a$samplesIn != "columns") {
        return(NULL)
    }
    idRow <- tab$headerRows[a$sampleIdRow %||% a$headerRows]
    as.vector(.cellTextMatrix(tab$grid, idRow, tab$columns))
}

## Whole-number position within `1..n`, or `"unknown"`.
.resolvePosition <- function(value, n) {
    ok <- value == round(value) && value >= 1 && value <= n
    list(
        pos = if (ok) as.integer(value) else NA_integer_,
        hits = integer(), problem = if (ok) "" else "unknown",
        byName = FALSE
    )
}

## One item to a position, or the reason it cannot be one. A text names
## the column with that built name, or (`ids`, value columns of "columns")
## the column with that sample ID; two different columns stop.
.resolveItem <- function(value, names, ids = NULL) {
    if (!is.character(value)) {
        return(.resolvePosition(value, length(names)))
    }
    byName <- which(names == value)
    byId <- which(ids %in% value)
    if (length(byName) == 1L && length(byId) == 1L && byName != byId) {
        return(list(
            pos = NA_integer_, hits = c(byName, byId), problem = "conflict",
            byName = TRUE
        ))
    }
    hit <- unique(c(byName, byId))
    list(
        pos = if (length(hit) == 1L) hit else NA_integer_, hits = hit,
        problem = c("unknown", "", "ambiguous")[min(length(hit), 2L) + 1L],
        byName = TRUE
    )
}

## Which rows were taken as the header (`samplesIn = "columns"`), for the
## stops that list the columns of the table, also when `range` was given;
## the other layouts keep the note on the rectangle.
.headerNote <- function(tab, a) {
    if (!identical(a$samplesIn, "columns")) {
        return(.rectangleNote(tab))
    }
    head <- tab$headerRows
    rows <- if (length(head) == 1L) {
        sprintf("row %d", head)
    } else {
        sprintf("rows %d to %d", min(head), max(head))
    }
    more <- "If the headings fill more rows, declare `headerRows`."
    text <- if (isTRUE(tab$declared)) {
        sprintf("The header was taken as %s (`headerRows = %d`). %s",
                rows, length(head), more)
    } else {
        sprintf(paste(
            "No `range` was given: the table was taken as cells %s with",
            "header %s (`headerRows = %d`). Declare `range` if the table",
            "starts elsewhere. %s"
        ), .a1Range(tab$rect), rows, length(head), more)
    }
    c("i" = .cliEscape(text))
}

## Where the table was taken from when no `range` was declared, for the
## stops about columns.
.rectangleNote <- function(tab) {
    if (isTRUE(tab$declared)) {
        return(NULL)
    }
    head <- tab$headerRows
    rows <- if (length(head) == 1L) {
        sprintf("row %d", head)
    } else {
        sprintf("rows %d to %d", min(head), max(head))
    }
    c("i" = .cliEscape(sprintf(
        paste(
            "No `range` was given: the table was taken as cells %s with",
            "header %s. Declare `range` if the table starts elsewhere."
        ),
        .a1Range(tab$rect), rows
    )))
}

.abortUnknownColumns <- function(tab, a, unknown) {
    .mastroAbort(c(
        "Declared column(s) not in the table: {unknown}.",
        "i" = "The columns of the table, by position and built name (the
            non-empty cells of the header rows, joined by a space):
            {(.columnListing(tab))}.",
        "i" = "Name a column by its built name or by its position, counted
            from the first column of the table.",
        .headerNote(tab, a)
    ))
}

.abortConflictingColumns <- function(tab, issue) {
    .mastroAbort(c(
        "{.arg values} names {(.showText(issue$value))}, and two readings
        of it point to different columns.",
        "x" = "It is the built name of {(.columnLabel(tab, issue$hits[1L]))}
            and the sample ID of {(.columnLabel(tab, issue$hits[2L]))}.",
        "i" = "Declare the column you mean by its position.",
        .rectangleNote(tab)
    ))
}

## Stops on declarations that name no column, several columns, or two
## different columns, in that order.
.stopOnDeclarationIssues <- function(tab, a, issues) {
    kinds <- vapply(issues, `[[`, character(1), "problem")
    unknown <- issues[kinds == "unknown"]
    if (length(unknown) > 0L) {
        .abortUnknownColumns(tab, a, paste(vapply(unknown, function(it) {
            shown <- if (is.character(it$value)) {
                .showText(it$value)
            } else {
                format(it$value)
            }
            sprintf("%s in `%s`", shown, it$arg)
        }, character(1)), collapse = ", "))
    }
    ambiguous <- issues[kinds == "ambiguous"]
    if (length(ambiguous) > 0L) {
        .abortAmbiguousColumns(tab, stats::setNames(
            lapply(ambiguous, `[[`, "hits"),
            vapply(ambiguous, `[[`, character(1), "value")
        ))
    }
    conflict <- issues[kinds == "conflict"]
    if (length(conflict) > 0L) {
        .abortConflictingColumns(tab, conflict[[1L]])
    }
}

.abortAmbiguousColumns <- function(tab, ambiguous) {
    shown <- vapply(names(ambiguous), function(nm) {
        hits <- ambiguous[[nm]]
        sprintf(
            "%s is the name of the columns at positions %s and %d",
            .showText(nm), paste(utils::head(hits, -1L), collapse = ", "),
            utils::tail(hits, 1L)
        )
    }, character(1))
    shown <- paste(shown, collapse = "; ")
    .mastroAbort(c(
        "Several columns have a declared name: {shown}.",
        "i" = "Declare such columns by position, and rename them if they are
            kept, e.g. {.code annotation = list(rtA = 2, rtB = 3)}.",
        .rectangleNote(tab)
    ))
}

## Every declaration resolved to positions: one row per declared column,
## with the argument, the position, the built name and the stored name.
.resolveDeclarations <- function(tab, a) {
    ids <- .valueIdCells(tab, a)
    rows <- list()
    issues <- list()
    for (arg in intersect(.tableColumnArgs, names(a))) {
        for (it in .declarationItems(a[[arg]], arg)) {
            r <- .resolveItem(it$value, tab$names, if (arg == "values") ids)
            if (nzchar(r$problem)) {
                issues[[length(issues) + 1L]] <- c(r, it, list(arg = arg))
            }
            isLong <- identical(arg, "long")
            rows[[length(rows) + 1L]] <- data.frame(
                arg = arg, pos = r$pos, builtName = NA_character_,
                name = if (isLong) "" else it$name,
                role = if (isLong) it$name else "", byName = r$byName,
                stringsAsFactors = FALSE
            )
        }
    }
    .stopOnDeclarationIssues(tab, a, issues)
    out <- do.call(rbind, c(list(data.frame(
        arg = character(), pos = integer(), builtName = character(),
        name = character(), role = character(), byName = logical(),
        stringsAsFactors = FALSE
    )), rows))
    out$builtName <- tab$names[out$pos]
    out$renamed <- nzchar(out$name)
    out$name[!out$renamed] <- out$builtName[!out$renamed]
    out
}

.abortDeclaredTwice <- function(tab, decl, twice) {
    shown <- vapply(twice, function(p) {
        args <- unique(decl$arg[decl$pos == p])
        sprintf(
            "%s in %s", .columnLabel(tab, p),
            paste0("`", args, "`", collapse = " and ")
        )
    }, character(1))
    shown <- paste(shown, collapse = "; ")
    .mastroAbort(c(
        "Column(s) declared more than once: {shown}.",
        "i" = "Declare every column in exactly one argument.",
        .rectangleNote(tab)
    ))
}

.layoutColumnArgs <- list(
    columns = "`featureId`, `annotation`, `values` or `drop`",
    rows = "`sampleId`, `sampleInfo`, `values` or `drop`",
    long = "`long`, `annotation`, `sampleInfo` or `drop`"
)

## Each column's first non-empty body cell and its row ("no non-empty cell"
## for a column without one).
.firstFilledCells <- function(tab, pos) {
    txt <- .cellTextMatrix(tab$grid, tab$bodyRows, tab$columns[pos])
    vapply(seq_along(pos), function(j) {
        k <- which(!is.na(txt[, j]))[1L]
        if (is.na(k)) {
            return("no non-empty cell")
        }
        sprintf("first non-empty cell %s (row %d)", .showText(txt[k, j]),
                tab$bodyRows[k])
    }, character(1))
}

.abortUndeclared <- function(tab, a, missingPos) {
    shownPos <- utils::head(missingPos, 20L)
    lines <- paste0(.columnLabel(tab, shownPos), ", ",
                    .firstFilledCells(tab, shownPos))
    .mastroAbort(c(
        "{length(missingPos)} column(s) of the table are not declared.",
        stats::setNames(.cliEscape(lines), rep("x", length(lines))),
        if (length(missingPos) > 20L) {
            c("x" = "... and {length(missingPos) - 20L} more: positions
                    {(paste(.rowRuns(missingPos[-(1:20)]),
                    collapse = \", \"))}.")
        },
        "i" = "Declare every column in exactly one of
            {(.layoutColumnArgs[[a$samplesIn]])}: nothing is taken as
            values without a declaration.",
        .valuesHint(a, missingPos),
        .headerNote(tab, a)
    ))
}

## A `values` line to copy, when no value column is declared: only when
## the identifier is declared (otherwise the identifier and annotation
## columns would be among them).
.valuesHint <- function(a, missingPos) {
    if (!is.null(a$values) || a$samplesIn == "long") {
        return(NULL)
    }
    idArg <- if (a$samplesIn == "columns") "featureId" else "sampleId"
    if (is.null(a[[idArg]])) {
        return(c("i" = "The value columns are among the columns listed."))
    }
    c("i" = sprintf(
        "If the columns not declared are the values: `values = %s`.",
        .formatPositions(missingPos)
    ))
}

## Every column declared exactly once; the required arguments given.
.checkDeclaredOnce <- function(tab, a, decl) {
    twice <- unique(decl$pos[duplicated(decl$pos)])
    if (length(twice) > 0L) {
        .abortDeclaredTwice(tab, decl, sort(twice))
    }
    missingPos <- setdiff(seq_along(tab$names), decl$pos)
    if (length(missingPos) > 0L) {
        .abortUndeclared(tab, a, missingPos)
    }
    required <- switch(a$samplesIn,
        columns = "featureId", rows = "sampleId", long = character()
    )
    for (arg in required) {
        if (!arg %in% decl$arg) {
            .mastroAbort(c(
                "{.arg {arg}} is required for
                {.code samplesIn = \"{a$samplesIn}\"}.",
                "i" = "Name the column(s) that identify each
                    {(if (arg == \"featureId\") \"metabolite\" else
                    \"sample\")}."
            ))
        }
    }
    if (a$samplesIn != "long" && !"values" %in% decl$arg) {
        .mastroAbort(c(
            "The table has no value column: {.arg values} declares none.",
            "i" = "Name the columns that hold the values in {.arg values}."
        ))
    }
    if (a$samplesIn == "rows" && sum(decl$arg == "sampleId") != 1L) {
        .mastroAbort("{.arg sampleId} must name exactly one column.")
    }
}

## The names columns are stored under (rowData or colData): not empty and
## unique.
.checkStoredNames <- function(tab, a, decl, args, where) {
    d <- decl[decl$arg %in% args, , drop = FALSE]
    bad <- !nzchar(d$name) | duplicated(d$name) |
        duplicated(d$name, fromLast = TRUE)
    if (!any(bad)) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "Column(s) kept in {where} need a name of their own:
        {(paste(.columnLabel(tab, d$pos[bad]), collapse = \"; \"))}.",
        "x" = "Their names are empty or occur more than once.",
        "i" = "Rename them with named elements, e.g. {.code annotation =
            list(rtFrom = 2, rtTo = 3)}.",
        if (identical(a$samplesIn, "columns")) .headerNote(tab, a)
    ))
}

## Text from a file shown in a message line that is built before the
## message: braces doubled, so that cli shows them as they are.
.cliEscape <- function(x) {
    gsub("([{}])", "\\1\\1", x)
}

.declaredPositions <- function(decl, arg) {
    decl$pos[decl$arg == arg]
}
