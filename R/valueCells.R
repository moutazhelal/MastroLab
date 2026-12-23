#' @include valueStatus.R
NULL

## Central value-cell classifier. It is the only place that decides what a
## cell of a value table is: a number, or one of the labels of the
## value-status record (`valueStatus()`). It takes the cells and the user's
## declarations and reports and stops; it never guesses what a text means.
##
## A cell is decided in this order:
##   1. white space at both ends is trimmed (any horizontal or vertical white
##      space, the no-break space included: `.whiteSpace`);
##   2. a declared token (`tokens`) gets its label and a gap. A token may
##      look like a number (`-1`, `-999` used as codes); it then wins for a
##      text cell with exactly its text and for a cell that arrived as a
##      number equal to the token's number;
##   3. an empty cell or the text NA is "missing" (a numeric NA or NaN too);
##   4. a number: the whole text a plain decimal number (`.parseNumberText()`)
##      or a cell that arrived as a number (never through text). Zeros and
##      negative numbers then follow `missingAs` (`.encodeMissing()`,
##      `.deriveValueStatus()`), and stop when it is not declared
##      (`.resolveMissingAs()`, the readers' message);
##   5. anything else is undeclared text, and stops.
## Stops come in this order: bad declarations; undeclared text and decimal
## commas (one stop for both); zeros and negative numbers without
## `missingAs`.

## The five labels a token may carry ("measured" is what a number is).
.tokenLabels <- setdiff(.valueStatusLabels, "measured")

## White space trimmed from the ends of a cell: every horizontal and
## vertical white space character (PCRE `\h`, `\v`), so also the no-break
## space of spreadsheet exports.
.whiteSpace <- "[\\h\\v]"

## A PCRE match over cells. A cell whose bytes are not valid UTF-8 (and
## that is not marked latin1, which R converts) matches nothing: R would
## warn about each such cell, and the cell stays a text that the classed
## stop on texts lists.
.grepCells <- function(pattern, x) {
    if (!is.character(x)) {
        return(grepl(pattern, x, perl = TRUE))
    }
    ok <- validUTF8(x)
    if (all(ok)) {
        return(grepl(pattern, x, perl = TRUE))
    }
    ok[!ok] <- Encoding(x[!ok]) == "latin1"
    out <- logical(length(x))
    out[ok] <- grepl(pattern, x[ok], perl = TRUE)
    out
}

## Only the cells that start or end with white space are given to
## `trimws()`: every other cell is returned as it is, which is what
## `trimws()` returns for it, so the result is the same, without a
## substitution over every cell of a large table.
.trimCells <- function(x) {
    if (!is.character(x)) {
        return(trimws(x, whitespace = .whiteSpace))
    }
    edge <- .grepCells("^[\\h\\v]|[\\h\\v]$", x)
    if (any(edge)) {
        x[edge] <- trimws(x[edge], whitespace = .whiteSpace)
    }
    x
}

## A plain decimal number, optionally signed, optionally with an exponent
## (`12`, `-0.5`, `.5`, `5.`, `1e5`, `1.2E-03`), with "." or "," as the
## decimal mark. Nothing else is a number: not `Inf`, not hexadecimal, not
## `1,234.5`, not `12 mg`; with "," a text that contains a point is not one.
.numberPatterns <- c(
    "." = "^[+-]?([0-9]+[.]?[0-9]*|[.][0-9]+)([eE][+-]?[0-9]+)?$",
    "," = "^[+-]?([0-9]+,?[0-9]*|,[0-9]+)([eE][+-]?[0-9]+)?$"
)

## What looks like a number written with a decimal comma when the declared
## mark is the point: digits, one comma, digits, an optional exponent.
.decimalCommaPattern <- "^[+-]?[0-9]+,[0-9]+([eE][+-]?[0-9]+)?$"

## The number of each text, NA for a text that is not a number. Texts are
## recognized by the pattern and converted by `as.numeric()`. A text with the
## form of a number that gives no finite value (`1e400`) is not a number.
.parseNumberText <- function(text, decimal = ".") {
    out <- rep(NA_real_, length(text))
    ok <- !is.na(text) & .grepCells(.numberPatterns[[decimal]], text)
    num <- text[ok]
    if (identical(decimal, ",")) {
        num <- chartr(",", ".", num)
    }
    out[ok] <- as.numeric(num)
    out[!is.finite(out)] <- NA_real_
    out
}

## ---- Declarations ----------------------------------------------------------

## A text from a table or a declaration as a message shows it: the R string
## that gives the text back, so that it can be copied into `tokens`.
## `encodeString()` escapes quotes, backslashes, tabs and line breaks; each
## space of a run of spaces is written `\x20` and any other white space
## (a no-break space) as `\uXXXX`, because cli folds white space into one
## space. A shown text wider than `maxWidth` has every space written `\x20`:
## cli wraps a message at spaces, and a text without spaces is never broken
## over two lines. NA is shown as NA. The result is interpolated as a value
## (`{(.joinQuoted(x))}`), never pasted into a cli template, so braces in a
## cell are shown as they are.
.showText <- function(texts, maxWidth = Inf) {
    out <- encodeString(as.character(texts), quote = "\"")
    out <- gsub(" (?= )|(?<= ) ", "\\\\x20", out, perl = TRUE)
    hit <- gregexpr("(?! )[\\h\\v]", out, perl = TRUE)
    regmatches(out, hit) <- lapply(regmatches(out, hit), function(ch) {
        sprintf("\\u%04x", vapply(enc2utf8(ch), utf8ToInt, integer(1)))
    })
    long <- nchar(out, type = "width") > maxWidth
    out[long] <- gsub(" ", "\\\\x20", out[long], perl = TRUE)
    out[is.na(texts)] <- "NA"
    out
}

## The widest text shown with its spaces in a list of texts, one per line:
## at a console width of 40 its line (indented by two) still holds it whole,
## so the first line break falls after it.
.shownTextWidth <- 36L

.joinQuoted <- function(texts) {
    paste(.showText(texts), collapse = ", ")
}

.checkDecimalArg <- function(decimal) {
    ok <- is.character(decimal) && length(decimal) == 1L &&
        decimal %in% c(".", ",")
    if (!ok) {
        .mastroAbort(c(
            "{.arg decimal} must be {.val .} or {.val ,}.",
            "i" = "It is the decimal mark of the value cells: {.code decimal =
                \",\"} reads {.val 12,5} as 12.5."
        ))
    }
}

.checkTokenShape <- function(tokens) {
    ok <- is.character(tokens) && !is.null(names(tokens))
    if (!ok) {
        .mastroAbort(c(
            "{.arg tokens} must be a named character vector: names are cell
            texts, values are labels.",
            "i" = "Labels: {.val {(.tokenLabels)}}.",
            "i" = "For example {.code tokens = c(\"n.d.\" = \"notDetected\",
                \"<LOD\" = \"belowLOD\")}."
        ))
    }
}

.checkTokenLabels <- function(tokens) {
    bad <- unique(unname(tokens[is.na(match(tokens, .tokenLabels))]))
    if (length(bad) == 0L) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "{.arg tokens} value(s) {(.joinQuoted(bad))} are not labels.",
        "i" = "Each value must be one of {.val {(.tokenLabels)}}.",
        if ("measured" %in% bad) {
            c("x" = "A cell is {.val measured} when it holds a number; it
                    cannot be declared.")
        }
    ))
}

.checkTokenNames <- function(tokens, decimal) {
    ids <- names(tokens)
    if (anyNA(ids) || any(ids %in% c("", "NA"))) {
        .mastroAbort(c(
            "The empty cell and {.val NA} are always missing; they cannot be
            declared in {.arg tokens}.",
            "i" = "Remove them from {.arg tokens}: such cells are missing
                values without any declaration."
        ))
    }
    padded <- ids[.grepCells("^[\\h\\v]|[\\h\\v]$", ids)]
    if (length(padded) > 0L) {
        .mastroAbort(c(
            "{.arg tokens} name(s) {(.joinQuoted(padded))} have white space at
            an end: cells are trimmed before they are matched, so such a name
            never matches.",
            "i" = "Write each name without the white space at its ends."
        ))
    }
    dups <- unique(ids[duplicated(ids)])
    if (length(dups) > 0L) {
        .mastroAbort(c(
            "{.arg tokens} declares {(.joinQuoted(dups))} more than once.",
            "i" = "Give each text one label."
        ))
    }
    .checkTokenNumbers(tokens, decimal)
}

## Names that are numbers: no zero (zeros are declared with `missingAs`),
## and one label per number (a cell that arrives as the number -1 matches
## the tokens "-1" and "-1.0" alike).
.checkTokenNumbers <- function(tokens, decimal) {
    ids <- names(tokens)
    num <- .parseNumberText(ids, decimal)
    zeros <- ids[!is.na(num) & num == 0]
    if (length(zeros) > 0L) {
        .mastroAbort(c(
            "{.arg tokens} declares {(.joinQuoted(zeros))}, the number zero.",
            "i" = "Declare zeros with {.arg missingAs}: {.code missingAs =
                \"zero\"} makes them non-detects, {.code missingAs =
                \"NA\"} keeps them as measured values."
        ))
    }
    labels <- unname(tokens)
    clash <- vapply(seq_along(num), function(i) {
        !is.na(num[i]) && any(num %in% num[i] & labels != labels[i])
    }, logical(1))
    if (any(clash)) {
        .mastroAbort(c(
            "{.arg tokens} names {(.joinQuoted(ids[clash]))} are the same
            number with different labels.",
            "i" = "A cell that arrives as that number would get the label
                declared first; give the number one label."
        ))
    }
}

## Bad declarations stop before any cell is looked at.
.checkValueDeclarations <- function(tokens, decimal) {
    .checkDecimalArg(decimal)
    if (length(tokens) > 0L || !is.null(names(tokens))) {
        .checkTokenShape(tokens)
        .checkTokenLabels(tokens)
        .checkTokenNames(tokens, decimal)
    }
    invisible(NULL)
}

## ---- The grid --------------------------------------------------------------

## The text of cells that are neither text nor numbers (spreadsheet cells of
## another kind): a date as ISO YYYY-MM-DD; a date-time as YYYY-MM-DD
## HH:MM:SS, to the whole second (fractional seconds are dropped), and as
## the date alone when its time is exactly midnight; a logical as TRUE /
## FALSE; a factor as its level. NA stays NA (empty).
.cellsAsText <- function(v) {
    gap <- is.na(v)
    txt <- if (inherits(v, "POSIXt")) {
        v <- as.POSIXct(v)
        midnight <- format(v, "%H:%M:%S") == "00:00:00"
        ifelse(
            midnight, format(v, "%Y-%m-%d"), format(v, "%Y-%m-%d %H:%M:%S")
        )
    } else if (inherits(v, "Date")) {
        format(v, "%Y-%m-%d")
    } else if (is.logical(v)) {
        ifelse(v, "TRUE", "FALSE")
    } else {
        as.character(v)
    }
    txt[gap] <- NA_character_
    unname(as.character(txt))
}

## One cell of a list column (a spreadsheet read cell by cell): a number
## stays a number; anything else is text.
.listCell <- function(el) {
    if (length(el) == 0L) {
        return(list(text = NA_character_, number = NA_real_))
    }
    if (is.numeric(el) && length(el) == 1L) {
        return(list(text = NA_character_, number = as.double(el)))
    }
    txt <- .cellsAsText(el)
    txt <- if (all(is.na(txt))) NA_character_ else paste(txt, collapse = " ")
    list(text = txt, number = NA_real_)
}

## One column of a data frame as text cells and number cells.
.valueCellColumn <- function(v) {
    n <- length(v)
    if (is.list(v)) {
        cells <- lapply(v, .listCell)
        return(list(
            text = vapply(cells, `[[`, character(1), "text"),
            number = vapply(cells, `[[`, numeric(1), "number")
        ))
    }
    if (is.numeric(v)) {
        return(list(text = rep(NA_character_, n), number = as.double(v)))
    }
    list(text = .cellsAsText(v), number = rep(NA_real_, n))
}

## The cells as two matrices of one shape: `text` holds the cells that are
## text (NA elsewhere), `number` the cells that arrived as numbers (NA
## elsewhere; NaN is NA). Accepted: a character matrix (all text); a list
## matrix (what `t()` makes of a grid with list columns), decided cell by
## cell as a list column; a numeric, integer or logical matrix (all
## numbers, read as `MastroExperiment()` reads one); or a data frame
## whose columns are numbers, text, or other kinds (`.cellsAsText()`), or
## lists with one cell per element.
.valueCellGrid <- function(cells) {
    if (methods::is(cells, "DataFrame")) {
        cells <- as.data.frame(cells, optional = TRUE)
    }
    if (is.data.frame(cells)) {
        cols <- lapply(cells, .valueCellColumn)
        rn <- if (.row_names_info(cells) > 0L) rownames(cells) else NULL
        dn <- list(rn, names(cells))
        part <- function(name) {
            unlist(lapply(cols, `[[`, name), use.names = FALSE)
        }
        text <- as.character(part("text"))
        number <- as.double(part("number"))
    } else {
        m <- as.matrix(cells)
        dn <- dimnames(m)
        if (is.list(m)) {
            v <- m
            dim(v) <- NULL
            col <- .valueCellColumn(v)
            text <- col$text
            number <- col$number
        } else if (is.character(m)) {
            text <- as.vector(m)
            number <- rep(NA_real_, length(m))
        } else {
            text <- rep(NA_character_, length(m))
            number <- as.vector(m, mode = "double")
        }
        cells <- m
    }
    number[is.nan(number)] <- NA_real_
    shape <- function(v) {
        matrix(v, nrow = nrow(cells), ncol = ncol(cells), dimnames = dn)
    }
    list(text = shape(text), number = shape(number))
}

## TRUE when a table handed to `MastroExperiment()` holds text: a
## character matrix, a list matrix, or a data frame with a column that is
## not numbers or logicals. A table of numbers never goes through the text
## rules.
.holdsText <- function(x) {
    if (is.list(x) && is.matrix(x)) {
        return(TRUE)
    }
    if (methods::is(x, "DataFrame")) {
        x <- as.data.frame(x, optional = TRUE)
    }
    if (is.data.frame(x)) {
        return(!all(vapply(
            x, function(col) is.numeric(col) || is.logical(col), logical(1)
        )))
    }
    is.character(x)
}

## ---- Deciding the cells ----------------------------------------------------

## The kind of every cell: a token (with the index of its label), missing,
## a number (with its value), or undeclared text; and among the undeclared
## texts those that look like a decimal comma (only when the mark is ".").
## `missingTexts` are the texts that are missing without a declaration.
.classifyValueCells <- function(grid, tokens, decimal, missingTexts) {
    text <- .trimCells(grid$text)
    num <- grid$number
    isText <- !is.na(text)
    tokNames <- names(tokens)
    tokIdx <- rep(NA_integer_, length(text))
    tokIdx[isText] <- match(text[isText], tokNames)
    numCell <- !isText & !is.na(num)
    tokNum <- .parseNumberText(tokNames, decimal)
    tokIdx[numCell] <- match(num[numCell], tokNum, incomparables = NA)
    isToken <- !is.na(tokIdx)
    isMissing <- !isToken &
        ((!isText & is.na(num)) | (isText & text %in% missingTexts))
    open <- isText & !isToken & !isMissing
    candidates <- text
    candidates[!open] <- NA_character_
    parsed <- .parseNumberText(candidates, decimal)
    rm(candidates)
    number <- num
    number[isText] <- parsed[isText]
    number[isToken | isMissing] <- NA_real_
    undeclared <- open & is.na(parsed)
    ## the decimal-comma look is tested on the undeclared texts only
    comma <- undeclared
    comma[] <- FALSE
    if (identical(decimal, ".") && any(undeclared)) {
        at <- which(undeclared)
        comma[at] <- .grepCells(.decimalCommaPattern, text[at])
    }
    list(
        text = text, number = number, tokIdx = tokIdx,
        undeclared = undeclared, comma = comma
    )
}

## The distinct texts with their counts, most frequent first; ties in
## alphabetical order of the C locale, so the order never depends on the
## session.
.countTexts <- function(texts) {
    distinct <- unique(texts)
    counts <- tabulate(match(texts, distinct), nbins = length(distinct))
    ord <- order(-counts, distinct, method = "radix")
    list(text = distinct[ord], n = counts[ord])
}

## Where the cells in rows `r` and columns `k` are: "[<row>, <column>]" by
## the grid's row and column names `dn`, or by their numbers when it has
## none.
.cellPlaces <- function(r, k, dn) {
    r <- as.integer(r)
    k <- as.integer(k)
    rl <- if (is.null(dn[[1L]])) r else .showText(dn[[1L]][r])
    kl <- if (is.null(dn[[2L]])) k else .showText(dn[[2L]][k])
    paste0("[", rl, ", ", kl, "]")
}

## The undeclared texts of the cells `sel` (a logical grid), summarized for
## a message: how many cells, how many distinct texts, and the `maxShown`
## most frequent (ties in C-locale order) with their counts and the first
## cell where each occurs, reading the grid row by row. Places are looked
## up for the shown texts only (`.firstPlaces()`), so a large table with
## many such cells costs no more than counting them.
.summarizeTexts <- function(kinds, sel, maxShown = 20L) {
    texts <- kinds$text[sel]
    tc <- .countTexts(texts)
    top <- utils::head(tc$text, maxShown)
    list(
        cells = length(texts), distinct = length(tc$text), text = top,
        n = utils::head(tc$n, maxShown),
        place = .firstPlaces(top, kinds$text, sel)
    )
}

## The first cell, reading row by row, where each text of `top` occurs among
## the cells `sel` of the text grid `text` (named by its dimnames). The grid
## is read in blocks of rows, and the reading stops when every text has been
## found.
.firstPlaces <- function(top, text, sel) {
    if (length(top) == 0L) {
        return(character())
    }
    nr <- nrow(text)
    nc <- ncol(text)
    found <- rep(NA_real_, length(top))
    step <- max(1L, 100000L %/% nc)
    for (start in seq.int(1L, nr, by = step)) {
        rows <- seq.int(start, min(nr, start + step - 1L))
        hit <- which(t(sel[rows, , drop = FALSE]))
        group <- match(t(text[rows, , drop = FALSE])[hit], top)
        open <- which(is.na(found))
        at <- match(open, group)
        new <- !is.na(at)
        found[open[new]] <- (start - 1) * nc + hit[at[new]] - 1
        if (!anyNA(found)) {
            break
        }
    }
    .cellPlaces(found %/% nc + 1, found %% nc + 1, dimnames(text))
}

## The lines of the list of texts (`.summarizeTexts()`): one text per line,
## with its count and first cell, and the number of the others.
.textLines <- function(s) {
    lines <- paste0(
        .showText(s$text, .shownTextWidth), " (", s$n, ", first at ",
        s$place, ")"
    )
    more <- s$distinct - length(s$text)
    if (more > 0L) {
        lines <- c(lines, sprintf("and %d more", more))
    }
    lines
}

## The lines as cli bullets without a mark (indented), each its own line;
## the lines are interpolated as values from `lines` in the caller's frame.
.textBullets <- function(lines) {
    stats::setNames(
        sprintf("{lines[%d]}", seq_along(lines)), rep(" ", length(lines))
    )
}

## The most frequent text of `s` and its first cell.
.firstText <- function(s) {
    paste0(.showText(s$text[1L], .shownTextWidth), " at ", s$place[1L])
}

## A `tokens` declaration to copy, for the most frequent text (its spaces
## written `\x20`, so that the example never breaks inside the text).
.tokensExample <- function(s) {
    sprintf("tokens = c(%s = \"<label>\")", .showText(s$text[1L], 0L))
}

## The stop of a reader (and of `readTable()`): undeclared texts and
## decimal commas, both in one message (`texts`, `commas`: as
## `.summarizeTexts()` gives them). Every value in the messages is computed
## from the arguments inside the template, so no text of the file is ever
## part of a template; the listed texts come one per line.
.abortUndeclaredText <- function(texts, commas, file) {
    where <- if (is.null(file)) "" else " of {.path {file}}"
    hasComma <- commas$cells > 0L
    commaAdvice <- if (hasComma) {
        c("i" = "If the file uses decimal commas, set {.code decimal = \",\"};
                if the commas separate thousands (as in {.code 1,234}), remove
                them in the file.")
    }
    if (texts$cells == 0L) {
        .mastroAbort(c(
            paste0(
                "{commas$cells} value cell(s)", where, " look like numbers
                with a decimal comma, e.g. {(.firstText(commas))}."
            ),
            commaAdvice
        ))
    }
    lines <- .textLines(texts)
    .mastroAbort(c(
        paste0(
            "{texts$cells} value cell(s)", where, " hold text that is not a
            number and is not declared."
        ),
        "x" = "{texts$distinct} distinct text(s), most frequent first:",
        .textBullets(lines),
        if (hasComma) {
            c("x" = "{commas$cells} cell(s) look like numbers with a decimal
                    comma, e.g. {(.firstText(commas))}.")
        },
        "i" = "Declare what each text means with {.arg tokens}, e.g.
            {.code {(.tokensExample(texts))}}: names are the texts as
            written in the file, values are labels, one of
            {.val {(.tokenLabels)}}.",
        commaAdvice
    ))
}

## The stop of `MastroExperiment()`, which has no `tokens` and no
## `decimal`: every text is listed, decimal commas among them.
.abortConstructorText <- function(texts, commas) {
    lines <- .textLines(texts)
    .mastroAbort(c(
        "{texts$cells} cell(s) of the table hold text that is not a number.",
        "x" = "{texts$distinct} distinct text(s), most frequent first:",
        .textBullets(lines),
        "i" = "Convert these cells to numbers (or to {.code NA} where a value
            is missing) before building the object, or read the file with
            {.code readTable()} and declare what each text means with
            {.arg tokens}.",
        if (commas$cells > 0L) {
            c("i" = "{commas$cells} of them look like numbers with a decimal
                    comma, e.g. {(.firstText(commas))}: convert them, or read
                    the file with {.code readTable(decimal = \",\")}; if the
                    commas separate thousands (as in {.code 1,234}), remove
                    them.")
        }
    ))
}

.stopOnUndeclaredText <- function(kinds, file, constructor) {
    if (!any(kinds$undeclared)) {
        return(invisible(NULL))
    }
    commas <- .summarizeTexts(kinds, kinds$comma, maxShown = 1L)
    if (constructor) {
        .abortConstructorText(.summarizeTexts(kinds, kinds$undeclared), commas)
    }
    texts <- if (commas$cells > 0L) {
        kinds$undeclared & !kinds$comma
    } else {
        kinds$undeclared
    }
    .abortUndeclaredText(.summarizeTexts(kinds, texts), commas, file)
}

## The line a reader adds to its closing message when the record holds a
## label other than "measured" and "missing": the count per label present,
## in the order of `.valueStatusLabels`. `counts` as `.decideValueCells()`
## returns them.
.valueStatusCountLine <- function(counts) {
    other <- setdiff(names(counts), c("measured", "missing"))
    if (!any(counts[other] > 0L)) {
        return(NULL)
    }
    shown <- counts[counts > 0L]
    c("i" = sprintf(
        "Value status: %s.", paste(shown, names(shown), collapse = ", ")
    ))
}

## Classify every cell. `cells`: a value table (`.valueCellGrid()`); without
## dimnames the results have none, and the stop on text names cells by their
## row and column numbers. `tokens`, `missingAs` and `decimal`: the user's
## declarations. `readerName`: the exported function named in the message on
## zeros. `file`: named in the message on text. `constructor = TRUE` applies
## the rules of `MastroExperiment()`, which has neither `tokens` nor
## `decimal`: the text NaN is missing, every text is listed (decimal commas
## too), and the advice is to convert the cells or to read the file with
## `readTable()`.
## Returns the values after the missing-value encoding, the label of every
## cell (both with the dimnames of `cells`), the encoding used, and the
## count per label.
.decideValueCells <- function(
    cells, tokens = NULL, missingAs = NULL, decimal = ".",
    readerName = "readTable", file = NULL, constructor = FALSE
) {
    .checkValueDeclarations(tokens, decimal)
    grid <- .valueCellGrid(cells)
    missingTexts <- c("", "NA", if (constructor) "NaN")
    kinds <- .classifyValueCells(grid, tokens, decimal, missingTexts)
    grid$text <- NULL
    .stopOnUndeclaredText(kinds, file, constructor)
    numbers <- grid$number
    numbers[] <- kinds$number
    missingAs <- .resolveMissingAs(numbers, missingAs, readerName)
    values <- .encodeMissing(numbers, missingAs)
    status <- .deriveValueStatus(numbers, missingAs)
    isToken <- !is.na(kinds$tokIdx)
    status[isToken] <- unname(tokens)[kinds$tokIdx[isToken]]
    counts <- tabulate(
        match(status, .valueStatusLabels), nbins = length(.valueStatusLabels)
    )
    list(
        values = values, status = status, missingAs = missingAs,
        counts = stats::setNames(counts, .valueStatusLabels)
    )
}
