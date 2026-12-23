#' @include readTableDeclare.R
NULL

## The three layouts of `readTable()`: identifiers, annotation and sample
## information, and the block of value cells (metabolites x samples) that
## goes, as it is, to the one check of value cells (`.decideValueCells()`).

## ---- Identifiers -----------------------------------------------------------

## Stops when identifiers are empty (NA) or occur more than once (unless
## `repeats` are allowed, as in a long table); `where` says where each one
## is (a row, or a column). `extra`: lines added after the advice.
.stopOnBadIds <- function(
    ids, where, title, advice, repeats = FALSE, extra = NULL
) {
    empty <- which(is.na(ids))
    dups <- unique(ids[!is.na(ids) & duplicated(ids) & !repeats])
    if (length(empty) == 0L && length(dups) == 0L) {
        return(invisible(NULL))
    }
    upTo <- function(x) {
        more <- length(x) - 5L
        paste0(
            paste(utils::head(x, 5L), collapse = "; "),
            if (more > 0L) sprintf("; and %d more", more) else ""
        )
    }
    dupShown <- vapply(utils::head(dups, 5L), function(d) {
        sprintf(
            "%s (%s)", .showText(d), paste(where[ids %in% d], collapse = ", ")
        )
    }, character(1))
    if (length(dups) > 5L) {
        dupShown <- c(dupShown, sprintf("and %d more", length(dups) - 5L))
    }
    lines <- c(
        if (length(empty) > 0L) {
            c("x" = sprintf(
                "%d without an identifier: %s.", length(empty),
                upTo(where[empty])
            ))
        },
        if (length(dups) > 0L) {
            c("x" = sprintf(
                "%d identifier(s) occur more than once: %s.",
                length(dups), paste(dupShown, collapse = "; ")
            ))
        }
    )
    .mastroAbort(c(
        "{title}",
        .cliEscape(lines),
        "i" = "Identifiers are never made unique by renaming. {advice}",
        if (length(empty) > 0L) extra
    ))
}

## "row 3", "rows 3 and 4", "rows 2, 3, 4, 5, 6 and 2 more".
.rowsShown <- function(rows) {
    if (length(rows) == 1L) {
        return(sprintf("row %d", rows))
    }
    if (length(rows) > 5L) {
        return(sprintf(
            "rows %s and %d more",
            paste(rows[seq_len(5L)], collapse = ", "), length(rows) - 5L
        ))
    }
    sprintf("rows %s and %d", paste(utils::head(rows, -1L), collapse = ", "),
            utils::tail(rows, 1L))
}

## The identifiers of the columns layout: the cells of the featureId
## columns joined by "|"; NA when all of them are empty.
.joinedIds <- function(grid, rows, cols) {
    parts <- .cellTextMatrix(grid, rows, cols)
    none <- rowSums(!is.na(parts)) == 0L
    parts[is.na(parts)] <- ""
    ids <- if (ncol(parts) == 1L) {
        parts[, 1L]
    } else {
        apply(parts, 1L, paste, collapse = "|")
    }
    ids[none] <- NA_character_
    unname(ids)
}

## ---- Annotation and sample information -------------------------------------

## Numeric when every non-empty cell is a number (the number rule of the
## cell check, with `decimal`; a number that arrived as a number stays as
## it is; a text with a leading zero before a digit, such as 007, is a
## code, not a number); text otherwise. Empty cells and the text NA are NA.
.infoValues <- function(txt, num, decimal) {
    gap <- is.na(txt) | txt == "NA"
    value <- num
    fromText <- is.na(num) & !gap
    parsed <- .parseNumberText(txt[fromText], decimal)
    parsed[grepl("^[+-]?0[0-9]", txt[fromText])] <- NA_real_
    value[fromText] <- parsed
    if (any(!gap) && !anyNA(value[!gap])) {
        value[gap] <- NA_real_
        return(value)
    }
    txt[gap] <- NA_character_
    txt
}

.numberCells <- function(grid, rows, cols) {
    if (is.null(grid$number)) {
        return(rep(NA_real_, length(rows) * length(cols)))
    }
    as.vector(grid$number[rows, cols])
}

.infoColumn <- function(grid, rows, col, decimal) {
    .infoValues(
        as.vector(.cellTextMatrix(grid, rows, col)),
        .numberCells(grid, rows, col), decimal
    )
}

## ---- Value cells -----------------------------------------------------------

## The value cells of `rows` x `cols`, handed to the cell check as they
## are: the text of a text file; for a sheet, the numbers alone (a numeric
## matrix) or the text alone (a character matrix) when the block holds only
## one kind, otherwise a list matrix of the cells (`.listBlock()`). No cell
## is converted here.
.valueBlock <- function(grid, rows, cols) {
    text <- grid$text[rows, cols, drop = FALSE]
    if (is.null(grid$number)) {
        return(text)
    }
    number <- grid$number[rows, cols, drop = FALSE]
    other <- grid$other[rows, cols, drop = FALSE]
    if (!any(other)) {
        if (all(is.na(text))) {
            return(number)
        }
        if (all(is.na(number))) {
            return(text)
        }
    }
    .listBlock(grid, rows, cols, text, number, other)
}

## A list matrix: each cell a number, a text, or the cell as readxl gave it
## (a date, a logical).
.listBlock <- function(grid, rows, cols, text, number, other) {
    out <- as.list(text)
    isNum <- !is.na(number)
    out[isNum] <- as.list(number[isNum])
    if (any(other)) {
        at <- which(other, arr.ind = TRUE)
        out[which(other)] <- lapply(seq_len(nrow(at)), function(k) {
            grid$raw[[cols[at[k, 2L]]]][[rows[at[k, 1L]]]]
        })
    }
    dim(out) <- dim(text)
    out
}

## ---- The layouts -----------------------------------------------------------

.featureIdAdvice <- paste(
    "Give in `featureId` the column(s) that together identify a metabolite",
    "(the cells of several columns are joined by \"|\")."
)

.sampleIdRowTitle <- paste(
    "Value columns without a sample ID of their own in header row %d",
    "(row %d of the sheet or file)."
)

.sampleIdRowAdvice <- paste(
    "Put such a column in `drop`, or choose with `sampleIdRow` a header row",
    "that has a label for every value column."
)

## The identifiers of the value columns: what the header gives, or the name
## of a named element of `values` (`values = list(8:17, Blank = 7)`).
.valueColumnIds <- function(decl, headerIds) {
    v <- .valueDeclarations(decl)
    headerIds[v$renamed] <- v$name[v$renamed]
    headerIds
}

## The declarations of the value columns in the order of the file: the
## columns of the object keep that order, whatever the order in `values`.
.valueDeclarations <- function(decl) {
    v <- decl[decl$arg == "values", , drop = FALSE]
    v[order(v$pos), , drop = FALSE]
}

## The value columns that need an identifier: an empty one, or a repeat. Of
## the columns that share an identifier, the first that the user named in
## `values` keeps it (otherwise the first in the file).
.idsToGive <- function(ids, userNamed) {
    isBad <- is.na(ids)
    for (d in unique(ids[!is.na(ids) & duplicated(ids)])) {
        same <- which(ids %in% d)
        keep <- same[userNamed[same]][1L]
        if (is.na(keep)) {
            keep <- same[1L]
        }
        isBad[setdiff(same, keep)] <- TRUE
    }
    isBad
}

## A `values` declaration to copy that gives each value column without an
## identifier of its own (empty, or a repeat) one: its built name when it
## has one, otherwise an example name (`what_<position>`); the names are the
## user's to choose. Every name the user gave in `values` is kept.
.namedValuesExample <- function(tab, decl, vPos, ids, what) {
    v <- .valueDeclarations(decl)
    isBad <- .idsToGive(ids, v$renamed)
    bad <- vPos[isBad]
    ## Generate distinct placeholder names unlike each other and every existing
    ## identifier: use the built name when free, else append its column
    ## position.
    taken <- unique(ids[!is.na(ids)])
    base <- tab$names[bad]
    clash <- !nzchar(base) | base %in% taken | duplicated(base)
    base[!nzchar(base)] <- what
    base[clash] <- sprintf("%s_%d", base[clash], bad[clash])
    names <- utils::tail(make.unique(c(taken, base), sep = "_"), length(bad))
    plain <- vPos[!isBad & !v$renamed]
    named <- !isBad & v$renamed
    parts <- c(
        if (length(plain) > 0L) .formatPositions(plain),
        sprintf("%s = %d", .showText(v$name[named]), vPos[named]),
        sprintf("%s = %d", .showText(names), bad)
    )
    sprintf("values = list(%s)", paste(parts, collapse = ", "))
}

## The stop for value columns without an identifier of their own. With at
## most five columns concerned (empty, or sharing an identifier), it gives
## a `values` line to copy; with more, so many columns under one name are
## a sign that the identifier lies elsewhere: the names are listed with
## their counts, and the syntax is shown once, for one column.
.stopOnBadValueIds <- function(tab, decl, vPos, ids, msg) {
    dups <- unique(ids[!is.na(ids) & duplicated(ids)])
    concerned <- is.na(ids) | ids %in% dups
    if (!any(concerned)) {
        return(invisible(NULL))
    }
    if (sum(concerned) <= 5L) {
        .stopOnBadIds(ids, .columnLabel(tab, vPos), msg$title, sprintf(
            paste(
                "%s Or give such a column its %s with a named element of",
                "`values` (the names are yours to choose), e.g. `%s`."
            ),
            msg$advice, msg$idName,
            .namedValuesExample(tab, decl, vPos, ids, msg$what)
        ))
    }
    .abortManyBadValueIds(tab, vPos, ids, dups, msg, vPos[concerned][1L])
}

.abortManyBadValueIds <- function(tab, vPos, ids, dups, msg, first) {
    empty <- which(is.na(ids))
    counts <- vapply(dups, function(d) sum(ids %in% d), integer(1))
    shown <- paste(
        sprintf(
            "%s x %d", .showText(utils::head(dups, 5L)),
            utils::head(counts, 5L)
        ),
        collapse = "; "
    )
    if (length(dups) > 5L) {
        shown <- sprintf("%s; and %d more", shown, length(dups) - 5L)
    }
    where <- .columnLabel(tab, vPos[utils::head(empty, 5L)])
    lines <- c(
        if (length(empty) > 0L) {
            c("x" = sprintf("%d without an identifier: %s%s.", length(empty),
                            paste(where, collapse = "; "),
                            if (length(empty) > 5L) {
                                sprintf("; and %d more", length(empty) - 5L)
                            } else {
                                ""
                            }))
        },
        if (length(dups) > 0L) {
            c("x" = sprintf(
                "%d identifier(s) occur more than once: %s.",
                length(dups), shown
            ), "i" = paste(
                "So many columns under one name usually mean that the real",
                "identifier stands in another header row (check",
                "`headerRows`), or that the file holds one group of columns",
                "per metabolite or sample, which this reader does not read",
                "as a whole."
            ))
        },
        "i" = paste("Identifiers are never made unique by renaming.",
                    msg$advice),
        "i" = sprintf(paste(
            "To give one column its %s yourself, name it in `values`:",
            "`values = list(<the others>, \"<your name>\" = %d)`."
        ), msg$idName, first)
    )
    .mastroAbort(c("{msg$title}", .cliEscape(lines)))
}

.columnsLayout <- function(tab, a, decl) {
    .checkStoredNames(tab, a, decl, c("featureId", "annotation"), "rowData")
    rows <- tab$bodyRows
    vPos <- .valueDeclarations(decl)$pos
    vCols <- tab$columns[vPos]
    fids <- .joinedIds(
        tab$grid, rows, tab$columns[.declaredPositions(decl, "featureId")]
    )
    .stopOnBadIds(
        fids, sprintf("row %d", rows),
        "The metabolite identifiers are empty or not unique.",
        .featureIdAdvice
    )
    idRow <- tab$headerRows[a$sampleIdRow %||% a$headerRows]
    sids <- .valueColumnIds(
        decl, as.vector(.cellTextMatrix(tab$grid, idRow, vCols))
    )
    .stopOnBadValueIds(tab, decl, vPos, sids, list(
        title = sprintf(.sampleIdRowTitle, match(idRow, tab$headerRows), idRow),
        advice = .sampleIdRowAdvice, idName = "sample ID", what = "sample"
    ))
    rd <- data.frame(row.names = fids)
    for (k in which(decl$arg %in% c("featureId", "annotation"))) {
        col <- tab$columns[decl$pos[k]]
        rd[[decl$name[k]]] <- if (decl$arg[k] == "featureId") {
            as.vector(.cellTextMatrix(tab$grid, rows, col))
        } else {
            .infoColumn(tab$grid, rows, col, a$decimal)
        }
    }
    cd <- data.frame(row.names = sids)
    for (nm in names(a$sampleInfoRows)) {
        r <- tab$headerRows[a$sampleInfoRows[[nm]]]
        cd[[nm]] <- .infoValues(
            as.vector(.cellTextMatrix(tab$grid, r, vCols)),
            .numberCells(tab$grid, r, vCols), a$decimal
        )
    }
    cells <- .valueBlock(tab$grid, rows, vCols)
    dimnames(cells) <- list(fids, sids)
    list(cells = cells, rowData = rd, colData = cd)
}

.rowsFeatureAdvice <- paste(
    "With `samplesIn = \"rows\"` the names of the value columns identify the",
    "metabolites: give each value column a name of its own, or put the column",
    "in `drop`."
)

## Rows without a sample ID may describe the metabolites (a class, a unit,
## a limit): a table with one row per sample cannot hold them.
.rowsWithoutSample <- function(rows) {
    if (length(rows) == 0L) {
        return(NULL)
    }
    c("i" = .cliEscape(sprintf(paste(
        "If %s describe the metabolites (a class, a unit, a limit) and are",
        "not samples, a table with one row per sample cannot hold them: leave",
        "them outside `range` when they lie above or below the samples,",
        "otherwise export the table without them."
    ), .rowsShown(rows))))
}

.rowsLayout <- function(tab, a, decl) {
    .checkStoredNames(tab, a, decl, "sampleInfo", "colData")
    rows <- tab$bodyRows
    vPos <- .valueDeclarations(decl)$pos
    fids <- tab$names[vPos]
    fids[!nzchar(fids)] <- NA_character_
    fids <- .valueColumnIds(decl, fids)
    .stopOnBadValueIds(tab, decl, vPos, fids, list(
        title = "The names of the value columns are empty or not unique.",
        advice = .rowsFeatureAdvice, idName = "identifier",
        what = "metabolite"
    ))
    sids <- as.vector(.cellTextMatrix(
        tab$grid, rows, tab$columns[.declaredPositions(decl, "sampleId")]
    ))
    .stopOnBadIds(
        sids, sprintf("row %d", rows),
        "The sample IDs are empty or not unique.",
        "Give every sample its own ID in the `sampleId` column.",
        extra = .rowsWithoutSample(rows[is.na(sids)])
    )
    cd <- data.frame(row.names = sids)
    for (k in which(decl$arg == "sampleInfo")) {
        cd[[decl$name[k]]] <- .infoColumn(
            tab$grid, rows, tab$columns[decl$pos[k]], a$decimal
        )
    }
    cells <- t(.valueBlock(tab$grid, rows, tab$columns[vPos]))
    dimnames(cells) <- list(fids, sids)
    list(cells = cells, rowData = NULL, colData = cd)
}

## In a long table a column in `annotation` must be constant within a
## metabolite, a column in `sampleInfo` within a sample.
.checkConstant <- function(tab, rows, decl, k, group, groupIds, what) {
    txt <- as.vector(.cellTextMatrix(
        tab$grid, rows, tab$columns[decl$pos[k]]
    ))
    key <- paste(group, ifelse(is.na(txt), "\001", txt), sep = "\r")
    firstOf <- !duplicated(key)
    varying <- group[firstOf][duplicated(group[firstOf])]
    if (length(varying) == 0L) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "The column {(.columnLabel(tab, decl$pos[k]))} in
        {.arg {decl$arg[k]}} is not constant within a {what}.",
        "x" = "The {what} {(.showText(groupIds[varying[1L]]))} has
            {(paste(.showText(unique(txt[group == varying[1L]])),
            collapse = \", \"))} in it.",
        "i" = "Columns in {.arg {decl$arg[k]}} describe the {what}: each
            needs one cell for all rows of a {what}. Put a column that
            varies in {.arg drop}."
    ))
}

## The rows of one pair: "6 and 7", "2 to 4 and 8" (a run of three rows or
## more as "from to").
.pairRows <- function(rows) {
    runs <- split(rows, cumsum(c(1L, diff(rows) != 1L)))
    parts <- unlist(lapply(runs, function(r) {
        if (length(r) > 2L) sprintf("%d to %d", min(r), max(r)) else r
    }), use.names = FALSE)
    if (length(parts) == 1L) {
        return(as.character(parts))
    }
    paste(
        paste(utils::head(parts, -1L), collapse = ", "), "and",
        utils::tail(parts, 1L)
    )
}

## Each pair that occurs more than once, counted once and listed once with
## all its rows.
.abortDuplicatedPairs <- function(fcell, scell, rows, key) {
    pairs <- unique(key[duplicated(key)])
    shown <- vapply(utils::head(pairs, 5L), function(p) {
        at <- which(key == p)
        sprintf("%s and %s (rows %s)", .showText(fcell[at[1L]]),
                .showText(scell[at[1L]]), .pairRows(rows[at]))
    }, character(1))
    shown <- paste(shown, collapse = "; ")
    if (length(pairs) > 5L) {
        shown <- sprintf("%s; and %d more", shown, length(pairs) - 5L)
    }
    .mastroAbort(c(
        "{length(pairs)} (metabolite, sample) pair(s) occur more than once in
        the long table: {shown}.",
        "i" = "A long table holds one value per metabolite and sample. Check
            the columns named in {.arg long}, or read one part of the
            table with {.arg range}."
    ))
}

## An empty block of `nr` x `nc` cells of the kind of `column`.
.emptyBlock <- function(column, nr, nc) {
    if (is.list(column)) {
        return(matrix(list(NULL), nr, nc))
    }
    out <- matrix(NA, nr, nc)
    storage.mode(out) <- storage.mode(column)
    out
}

.longLayout <- function(tab, a, decl) {
    .checkStoredNames(tab, a, decl, "annotation", "rowData")
    .checkStoredNames(tab, a, decl, "sampleInfo", "colData")
    rows <- tab$bodyRows
    colOf <- function(role) {
        tab$columns[decl$pos[decl$arg == "long" & decl$role == role]]
    }
    fcell <- as.vector(.cellTextMatrix(tab$grid, rows, colOf("feature")))
    scell <- as.vector(.cellTextMatrix(tab$grid, rows, colOf("sample")))
    .stopOnBadIds(
        fcell, sprintf("row %d", rows),
        "Rows of the long table without a metabolite.",
        "Every row needs the metabolite in the column `long[\"feature\"]`.",
        repeats = TRUE
    )
    .stopOnBadIds(
        scell, sprintf("row %d", rows),
        "Rows of the long table without a sample.",
        "Every row needs the sample in the column `long[\"sample\"]`.",
        repeats = TRUE
    )
    features <- unique(fcell)
    samples <- unique(scell)
    fi <- match(fcell, features)
    si <- match(scell, samples)
    key <- (si - 1L) * length(features) + fi
    if (anyDuplicated(key)) {
        .abortDuplicatedPairs(fcell, scell, rows, key)
    }
    for (k in which(decl$arg == "annotation")) {
        .checkConstant(tab, rows, decl, k, fi, features, "metabolite")
    }
    for (k in which(decl$arg == "sampleInfo")) {
        .checkConstant(tab, rows, decl, k, si, samples, "sample")
    }
    .longParts(tab, a, decl, list(
        rows = rows, features = features, samples = samples, fi = fi,
        si = si, key = key, valueCol = colOf("value")
    ))
}

## The parts of a long table once its pairs are known: annotation from the
## first row of each metabolite, sample information from the first row of
## each sample, and the value cells placed at their pairs; a pair that does
## not occur is an empty cell (label "missing").
.longParts <- function(tab, a, decl, p) {
    rd <- data.frame(row.names = p$features)
    firstF <- p$rows[match(seq_along(p$features), p$fi)]
    for (k in which(decl$arg == "annotation")) {
        rd[[decl$name[k]]] <- .infoColumn(
            tab$grid, firstF, tab$columns[decl$pos[k]], a$decimal
        )
    }
    cd <- data.frame(row.names = p$samples)
    firstS <- p$rows[match(seq_along(p$samples), p$si)]
    for (k in which(decl$arg == "sampleInfo")) {
        cd[[decl$name[k]]] <- .infoColumn(
            tab$grid, firstS, tab$columns[decl$pos[k]], a$decimal
        )
    }
    column <- .valueBlock(tab$grid, p$rows, p$valueCol)
    nF <- length(p$features)
    nS <- length(p$samples)
    cells <- .emptyBlock(column, nF, nS)
    cells[p$key] <- column[, 1L]
    dimnames(cells) <- list(p$features, p$samples)
    list(
        cells = cells, rowData = rd, colData = cd,
        notOccurring = nF * nS - length(p$key)
    )
}

## The cells of `rows` x `cols` that came from Excel error cells, each with
## its place, its code and where it is (for example: C1, the code #N/A, a
## header row).
.errorNameCells <- function(grid, rows, cols, where) {
    if (length(rows) == 0L || length(cols) == 0L) {
        return(character())
    }
    hit <- which(grid$error[rows, cols, drop = FALSE], arr.ind = TRUE)
    r <- rows[hit[, 1L]]
    k <- cols[hit[, 2L]]
    sprintf("%s%d %s (%s)", .columnLetters(k), r,
            .showText(grid$text[cbind(r, k)]), where(r))
}

## The identifier columns of a layout, each with how a message names it.
.idColumns <- function(a, decl) {
    if (identical(a$samplesIn, "long")) {
        roles <- c("feature", "sample")
        pos <- vapply(roles, function(r) {
            decl$pos[decl$arg == "long" & decl$role == r][1L]
        }, integer(1))
        return(stats::setNames(as.list(pos), sprintf("`long[\"%s\"]`", roles)))
    }
    arg <- if (a$samplesIn == "columns") "featureId" else "sampleId"
    stats::setNames(list(.declaredPositions(decl, arg)), sprintf("`%s`", arg))
}

## An Excel error value is not a name: in a header row of the table (in a
## column that is not dropped), in the `featureId` columns, in the
## `sampleId` column or in the metabolite and sample columns of a long
## table it stops. The text `#N/A` of a text file is a text.
.stopOnErrorNames <- function(tab, a, decl) {
    if (is.null(tab$grid$error)) {
        return(invisible(NULL))
    }
    kept <- setdiff(seq_along(tab$columns), .declaredPositions(decl, "drop"))
    ids <- .idColumns(a, decl)
    shown <- c(
        .errorNameCells(tab$grid, tab$headerRows, tab$columns[kept],
                        function(r) sprintf("header row %d", r)),
        unlist(lapply(names(ids), function(label) {
            .errorNameCells(
                tab$grid, tab$bodyRows, tab$columns[ids[[label]]],
                function(r) rep(label, length(r))
            )
        }))
    )
    if (length(shown) == 0L) {
        return(invisible(NULL))
    }
    n <- length(shown)
    shown <- paste(utils::head(shown, 5L), collapse = "; ")
    if (n > 5L) {
        shown <- sprintf("%s; and %d more", shown, n - 5L)
    }
    .mastroAbort(c(
        "{n} cell(s) where a name is expected hold an Excel error value:
        {shown}.",
        "x" = "An error value is not a name: it cannot name a column, a
            metabolite or a sample.",
        "i" = "Correct the cell in the workbook, or leave that row or column
            outside the table (with {.arg range}, or a column with
            {.arg drop})."
    ))
}

## Cells of the table (in a column that is not dropped) that hold a formula
## whose result the workbook does not store: readxl reads them as empty
## cells, and they stay empty. One warning names them.
.warnFormulaCells <- function(tab, decl) {
    f <- tab$formulas
    if (is.null(f) || nrow(f) == 0L) {
        return(invisible(NULL))
    }
    kept <- setdiff(seq_along(tab$columns), .declaredPositions(decl, "drop"))
    inTable <- f$row >= tab$rect[["r1"]] & f$row <= tab$rect[["r2"]] &
        f$col %in% tab$columns[kept]
    f <- f[inTable, , drop = FALSE]
    if (nrow(f) == 0L) {
        return(invisible(NULL))
    }
    f <- f[order(f$row, f$col), , drop = FALSE]
    refs <- paste0(.columnLetters(f$col), f$row)
    n <- length(refs)
    shown <- paste(utils::head(refs, 5L), collapse = ", ")
    if (n > 5L) {
        shown <- sprintf("%s, and %d more", shown, n - 5L)
    }
    .mastroWarn(c(
        "{n} cell(s) of the table hold a formula whose result the workbook
        does not store: {shown}.",
        "i" = "readxl reads such a cell as empty, and it stays empty (a
            missing value).",
        "i" = "Open the workbook in a spreadsheet program and save it again,
            so that the results are stored, and read that file."
    ), class = "mastro_warning_input")
}

## The declarations resolved and checked, then the parts of the layout.
.tableParts <- function(tab, a) {
    decl <- .resolveDeclarations(tab, a)
    .checkDeclaredOnce(tab, a, decl)
    .stopOnErrorNames(tab, a, decl)
    .warnFormulaCells(tab, decl)
    parts <- switch(a$samplesIn,
        columns = .columnsLayout(tab, a, decl),
        rows = .rowsLayout(tab, a, decl),
        long = .longLayout(tab, a, decl)
    )
    ren <- decl[decl$renamed, , drop = FALSE]
    parts$renamed <- data.frame(
        argument = ren$arg, position = ren$pos, builtName = ren$builtName,
        name = ren$name, stringsAsFactors = FALSE
    )
    parts
}
