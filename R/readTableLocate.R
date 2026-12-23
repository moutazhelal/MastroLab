#' @include readTableGrid.R
NULL

## Where the table is in the grid (`readTable()`): its rectangle, its header
## rows and body rows, empty rows, the cells next to a declared range, and
## merged cells. Row and column numbers in every message are the file's or
## the sheet's own.

## The rectangle of the table without a declared range: the first to the
## last non-empty row and column.
.tableRectangle <- function(empty) {
    rowsUsed <- which(rowSums(!empty) > 0L)
    colsUsed <- which(colSums(!empty) > 0L)
    if (length(rowsUsed) == 0L) {
        .mastroAbort(c(
            "The file or sheet holds no cells.",
            "i" = "Check the file, or name another sheet with {.arg sheet}."
        ))
    }
    c(
        r1 = min(rowsUsed), r2 = max(rowsUsed),
        c1 = min(colsUsed), c2 = max(colsUsed)
    )
}

## A declared range is read exactly; a non-empty row directly below it, or
## a non-empty column directly to its right (within its rows and columns),
## may belong to the table, so the reader warns. Nothing is checked above
## or to the left (titles live there).
.warnRangeNeighbors <- function(empty, rect, range) {
    rows <- seq.int(rect[["r1"]], rect[["r2"]])
    cols <- seq.int(rect[["c1"]], rect[["c2"]])
    below <- rect[["r2"]] + 1L
    right <- rect[["c2"]] + 1L
    rowBelow <- any(!empty[below, cols])
    colRight <- any(!empty[rows, right])
    if (!rowBelow && !colRight) {
        return(invisible(NULL))
    }
    .mastroWarn(c(
        "Cells next to {.arg range} {.val {range}} are not empty.",
        if (rowBelow) {
            c("x" = "The row directly below the range, row {below}, holds
                    cells.")
        },
        if (colRight) {
            c("x" = "The column directly to the right of the range, column
                    {(.columnLetters(right))}, holds cells in the rows of the
                    range.")
        },
        "i" = "The range is read exactly as declared. If those cells belong
            to the table, widen {.arg range}."
    ), class = "mastro_warning_input")
}

## Runs of consecutive row numbers, written "5 to 15" (or "9" for one row).
.rowRuns <- function(rows) {
    grp <- cumsum(c(1L, diff(rows) != 1L))
    vapply(split(rows, grp), function(r) {
        if (length(r) == 1L) {
            as.character(r)
        } else {
            sprintf("%d to %d", min(r), max(r))
        }
    }, character(1), USE.NAMES = FALSE)
}

## Each run of rows that hold cells, with its rows, its columns, its number
## of cells, and whether its first row holds a single cell (perhaps a
## title).
.rowRunRectangles <- function(empty, filledRows, rect) {
    cols <- seq.int(rect[["c1"]], rect[["c2"]])
    runs <- split(filledRows, cumsum(c(1L, diff(filledRows) != 1L)))
    lapply(unname(runs), function(r) {
        used <- function(rows) {
            cols[colSums(!empty[rows, cols, drop = FALSE]) > 0L]
        }
        list(
            rows = r, cols = range(used(r)),
            cells = sum(!empty[r, cols, drop = FALSE]),
            single = length(r) > 1L && length(used(r[1L])) == 1L,
            rest = if (length(r) > 1L) range(used(r[-1L]))
        )
    })
}

.runText <- function(run) {
    rows <- run$rows
    rowText <- if (length(rows) == 1L) {
        sprintf("row %d", rows)
    } else {
        sprintf("rows %d to %d", min(rows), max(rows))
    }
    letters <- .columnLetters(run$cols)
    colText <- if (run$cols[1L] == run$cols[2L]) {
        sprintf("column %s", letters[1L])
    } else {
        sprintf("columns %s to %s", letters[1L], letters[2L])
    }
    title <- if (run$single) {
        sprintf(" (row %d holds one cell: perhaps a title)", rows[1L])
    } else {
        ""
    }
    paste0(rowText, ", ", colText, title)
}

## The example rectangle of the stop: the first run with more than one
## cell, without its first row when that row holds a single cell. When
## nothing remains below its header rows, it reaches to the end of the next
## run (the reader skips empty rows directly after the header rows). NULL
## when even then no filled row lies below the header rows.
.runExampleRect <- function(runs, headerRows) {
    k <- which(vapply(runs, function(r) r$cells > 1L, logical(1)))[1L]
    if (is.na(k)) {
        return(NULL)
    }
    run <- runs[[k]]
    rows <- if (run$single) run$rows[-1L] else run$rows
    cols <- if (run$single) run$rest else run$cols
    if (length(rows) <= headerRows && k < length(runs)) {
        rows <- c(rows, runs[[k + 1L]]$rows)
        cols <- range(cols, runs[[k + 1L]]$cols)
    }
    if (!any(rows >= min(rows) + headerRows)) {
        return(NULL)
    }
    list(
        rect = c(r1 = min(rows), r2 = max(rows), c1 = cols[1L], c2 = cols[2L]),
        title = if (run$single) run$rows[1L]
    )
}

.runExample <- function(runs, headerRows) {
    ex <- .runExampleRect(runs, headerRows)
    if (is.null(ex)) {
        return(sprintf(paste(
            "There is no example rectangle: no run of rows has a row with",
            "cells below its %d header row(s)."
        ), headerRows))
    }
    title <- ""
    if (!is.null(ex$title)) {
        title <- sprintf(", if row %d is a title", ex$title)
    }
    paste0(
        "An example for the first table", title, ": `range = \"",
        .a1Range(ex$rect), "\"`. Nothing of this is applied without your ",
        "declaration."
    )
}

.abortEmptyRowsBetween <- function(empty, filledRows, rect, headerRows) {
    .abortRowRuns(.rowRunRectangles(empty, filledRows, rect), headerRows)
}

.abortRowRuns <- function(runs, headerRows) {
    .mastroAbort(c(
        "The table has empty rows between its body rows.",
        "x" = "The runs of rows that hold cells:
            {(paste(vapply(runs, .runText, character(1)),
            collapse = \"; \"))}.",
        "i" = "A sheet with several tables needs {.arg range}: one table at
            a time. A table's rectangle starts at its first header row
            and ends at its last body row and its last column;
            {.arg headerRows} says how many header rows it has.",
        "i" = "{(.runExample(runs, headerRows))}",
        "!" = "A title above the header and a totals row below the last
            metabolite must stay outside {.arg range}."
    ))
}

.abortNoBodyRows <- function(rect, headerRows) {
    .mastroAbort(c(
        "The table {(.a1Range(rect))} has no rows with cells below its
        {headerRows} header row(s).",
        "i" = "Check {.arg headerRows} and {.arg range}: the header rows are
            the first rows of the table, every other row holds one
            metabolite, sample or value."
    ))
}

## The header rows and body rows of the table (sheet row numbers). Fully
## empty rows directly after the header rows and at the very end are
## skipped and counted; an empty row between body rows stops the import.
.tableBodyRows <- function(empty, rect, headerRows) {
    rows <- seq.int(rect[["r1"]], rect[["r2"]])
    cols <- seq.int(rect[["c1"]], rect[["c2"]])
    filled <- rowSums(!empty[rows, cols, drop = FALSE]) > 0L
    if (length(rows) <= headerRows) {
        .abortNoBodyRows(rect, headerRows)
    }
    head <- seq_len(headerRows)
    bodyFilled <- filled[-head]
    if (!any(bodyFilled)) {
        .abortNoBodyRows(rect, headerRows)
    }
    lead <- cumsum(bodyFilled) == 0L
    trail <- rev(cumsum(rev(bodyFilled)) == 0L)
    if (any(!bodyFilled & !lead & !trail)) {
        .abortEmptyRowsBetween(empty, rows[filled], rect, headerRows)
    }
    body <- rows[-head]
    list(
        header = rows[head], body = body[!lead & !trail],
        skippedHead = sum(lead), skippedEnd = sum(trail)
    )
}

## Merged cells (Excel): a merged rectangle that reaches into the body rows
## of the table stops the import; a merged heading fills the columns it
## spans in its own (top) header row only, never a lower header row.
.applyMerges <- function(grid, merges, rect, rows) {
    out <- list(grid = grid, filled = character())
    if (is.null(merges) || nrow(merges) == 0L) {
        return(out)
    }
    lastHead <- max(rows$header)
    hits <- merges$c2 >= rect[["c1"]] & merges$c1 <= rect[["c2"]] &
        merges$r2 >= rect[["r1"]] & merges$r1 <= rect[["r2"]]
    merges <- merges[hits, , drop = FALSE]
    inBody <- merges$r2 > lastHead
    if (any(inBody)) {
        .mastroAbort(c(
            "Merged cells reach into the body rows of the table:
            {(.joinQuoted(merges$ref[inBody]))}.",
            "i" = "Unmerge these cells or leave them out of {.arg range}.",
            "i" = "If the merged cells are header cells, check both:
                whether {.arg range} starts above the table's first header
                row, and whether the table has more header rows than
                {.arg headerRows} says ({length(rows$header)})."
        ))
    }
    for (k in which(merges$r1 %in% rows$header)) {
        m <- merges[k, ]
        val <- .tableCellText(grid, m$r1, m$c1)
        if (is.na(val)) {
            next
        }
        cols <- seq.int(max(m$c1, rect[["c1"]]), min(m$c2, rect[["c2"]]))
        out$grid$text[m$r1, cols] <- val
        out$grid$number[m$r1, cols] <- NA_real_
        ## the copies carry the mark of the cell they are copied from
        if (!is.null(grid$error)) {
            out$grid$error[m$r1, cols] <- grid$error[m$r1, m$c1]
        }
        out$filled <- c(out$filled, m$ref)
    }
    out
}

## The built name of every column: its non-empty cells in all header rows,
## top to bottom, joined by one space; inside a cell, runs of white space
## become one space.
.builtNames <- function(grid, headerRows, cols) {
    h <- .cellTextMatrix(grid, headerRows, cols)
    h[] <- gsub("[\\h\\v]+", " ", h, perl = TRUE)
    apply(h, 2L, function(v) paste(v[!is.na(v)], collapse = " "))
}

## The table in the grid: its rectangle, header and body rows, built
## column names, and the merged headings that were filled. Checks in the
## order of the reader: the rectangle, empty rows between body rows, the
## number of fields of each record (text files), merged cells in the body.
.locateTable <- function(src, range, headerRows) {
    grid <- src$grid
    if (!is.null(range)) {
        rect <- .parseRange(range)
        grid <- .padGrid(grid, rect[["r2"]] + 1L, rect[["c2"]] + 1L)
    }
    empty <- .emptyCells(grid)
    if (is.null(range)) {
        rect <- .tableRectangle(empty)
    } else {
        .warnRangeNeighbors(empty, rect, range)
    }
    rows <- .tableBodyRows(empty, rect, headerRows)
    .checkRecordFields(grid, empty, rows, src, .rectangleNote(
        list(declared = !is.null(range), headerRows = rows$header, rect = rect)
    ), rect)
    merged <- .applyMerges(grid, src$merges, rect, rows)
    cols <- seq.int(rect[["c1"]], rect[["c2"]])
    list(
        grid = merged$grid, rect = rect, declared = !is.null(range),
        headerRows = rows$header, bodyRows = rows$body, columns = cols,
        skippedHead = rows$skippedHead, skippedEnd = rows$skippedEnd,
        names = unname(.builtNames(merged$grid, rows$header, cols)),
        filled = merged$filled, mergeState = src$mergeState,
        formulas = src$formulas
    )
}
