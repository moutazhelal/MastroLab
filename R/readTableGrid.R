#' @include readMetaboanalyst.R
NULL

## The grid of `readTable()`: the cells of a text file, or of the one sheet
## of a workbook the user named, with the file's or the sheet's own row and
## column numbers; the rectangle of the table; empty rows; merged cells; the
## built column names. Nothing here decides what a value cell is: that is
## `.decideValueCells()`.
##
## A grid is a list of matrices of one shape, covering the sheet from A1:
## `text` (the text of a text cell, or of a cell of another kind such as a
## date; NA elsewhere), `number` (a cell that arrived as a number; NA
## elsewhere; NULL for a text file), `other` (TRUE for a cell that is
## neither text nor a number; NULL for a text file), `raw` (the cells as
## readxl returned them, for cells of another kind; NULL for a text file)
## and `error` (TRUE for a cell whose text is the code of an Excel error
## cell; NULL when the sheet has none, and for a text file, whose text
## `#N/A` is text like any other).

.tableTextExtensions <- c(csv = ",", tsv = "\t", txt = "\t")
.tableExcelExtensions <- c("xlsx", "xlsm", "xls")

## readxl is optional (Suggests). These small wrappers are the only places
## that call it, so that tests can stand in for it.
.hasReadxl <- function() {
    requireNamespace("readxl", quietly = TRUE)
}

.excelSheetNames <- function(file) {
    readxl::excel_sheets(file)
}

## Every cell of one sheet from A1, each cell with its own type
## (`col_types = "list"`): leading empty rows and columns are kept, so row
## and column numbers are the sheet's own; text is kept as written.
.readExcelCells <- function(file, sheet) {
    readxl::read_excel(
        file, sheet = sheet, col_names = FALSE, col_types = "list",
        range = readxl::cell_limits(c(1L, 1L), c(NA, NA)), na = "",
        trim_ws = FALSE, .name_repair = "minimal"
    )
}

## ---- A1 notation -----------------------------------------------------------

.columnLetters <- function(k) {
    vapply(as.integer(k), function(n) {
        out <- character()
        while (n > 0L) {
            out <- c(LETTERS[(n - 1L) %% 26L + 1L], out)
            n <- (n - 1L) %/% 26L
        }
        paste(out, collapse = "")
    }, character(1))
}

.columnNumber <- function(letters) {
    vapply(strsplit(toupper(letters), ""), function(ch) {
        Reduce(function(a, b) a * 26L + b, match(ch, LETTERS), 0L)
    }, integer(1))
}

.a1Range <- function(rect) {
    sprintf(
        "%s%d:%s%d", .columnLetters(rect[["c1"]]), rect[["r1"]],
        .columnLetters(rect[["c2"]]), rect[["r2"]]
    )
}

## An A1 reference ("B6:K15", "$B$6:$K$15").
.a1Pattern <- paste0(
    "^\\$?([A-Za-z]{1,3})\\$?([0-9]{1,7}):",
    "\\$?([A-Za-z]{1,3})\\$?([0-9]{1,7})$"
)

## The rectangle of an A1 reference, or NULL when the text is not one.
.a1Rect <- function(ref) {
    isText <- is.character(ref) && length(ref) == 1L && !is.na(ref)
    if (!isText || !grepl(.a1Pattern, ref)) {
        return(NULL)
    }
    p <- regmatches(ref, regexec(.a1Pattern, ref))[[1L]]
    rect <- c(
        r1 = as.integer(p[3L]), r2 = as.integer(p[5L]),
        c1 = .columnNumber(p[2L]), c2 = .columnNumber(p[4L])
    )
    ok <- all(rect >= 1L) && rect[["r1"]] <= rect[["r2"]] &&
        rect[["c1"]] <= rect[["c2"]]
    if (ok) rect else NULL
}

.parseRange <- function(range) {
    rect <- .a1Rect(range)
    if (is.null(rect)) {
        .mastroAbort(c(
            "{.arg range} must be one rectangle in A1 notation, from its
            top-left to its bottom-right cell; got
            {.val {(paste(format(range), collapse = \" \"))}}.",
            "i" = "For example {.code range = \"B6:K15\"}. It applies to text
                files too, with rows and columns counted in the file."
        ))
    }
    rect
}

## ---- Reading the file ------------------------------------------------------

## The cells of a sheet as `text`, `number` and `other` matrices, column by
## column (each column is a list of cells, `.readExcelCells()`).
.excelGrid <- function(tbl) {
    nr <- nrow(tbl)
    nc <- ncol(tbl)
    text <- matrix(NA_character_, nr, nc)
    number <- matrix(NA_real_, nr, nc)
    other <- matrix(FALSE, nr, nc)
    for (j in seq_len(nc)) {
        col <- tbl[[j]]
        blank <- is.na(col) | lengths(col) == 0L
        isNum <- !blank & vapply(col, is.numeric, logical(1))
        isChr <- !blank & vapply(col, is.character, logical(1))
        isOther <- !blank & !isNum & !isChr
        number[isNum, j] <- as.double(unlist(col[isNum], use.names = FALSE))
        text[isChr, j] <- unlist(col[isChr], use.names = FALSE)
        text[isOther, j] <- vapply(
            col[isOther], function(el) .listCell(el)$text, character(1)
        )
        other[isOther, j] <- TRUE
    }
    list(text = text, number = number, other = other, raw = tbl)
}

.abortUnknownTableType <- function(file) {
    .mastroAbort(c(
        "{.fn readTable} cannot read {.path {basename(file)}}: the extension
        {.val {(tools::file_ext(file))}} is not one it knows.",
        "i" = "It reads .csv (comma-separated), .tsv and .txt (tab-separated),
            and .xlsx and .xlsm (Excel) files. Save the table in one of
            these formats."
    ))
}

.abortNoReadxl <- function(file) {
    .mastroAbort(c(
        "Reading the Excel file {.path {basename(file)}} needs the package
        readxl, which is not installed.",
        "i" = "Install it with {.code install.packages(\"readxl\")}, or open
            the file in Excel, save the sheet as a CSV file and read that
            file."
    ))
}

## The position of the sheet the user named (a name or a number), NA
## when the workbook has no such sheet.
.sheetIndex <- function(sheet, sheets) {
    if (is.character(sheet) && length(sheet) == 1L) {
        return(match(sheet, sheets))
    }
    if (.isWholeNumber(sheet) && sheet <= length(sheets)) {
        return(as.integer(sheet))
    }
    NA_integer_
}

## The sheet to read: the only one, or the one the user named. Only the
## workbook's list of sheets is read here, never a cell.
.pickSheet <- function(file, sheet) {
    sheets <- .withReadxl(.excelSheetNames(file), file)
    if (is.null(sheet) && length(sheets) == 1L) {
        return(list(name = sheets, index = 1L))
    }
    if (is.null(sheet)) {
        .mastroAbort(c(
            "The workbook {.path {basename(file)}} has {length(sheets)}
            sheets: {(.joinQuoted(sheets))}.",
            "i" = "Name the sheet to read with {.arg sheet}, by its name or
                its number: {.fn readTable} never picks one for you."
        ))
    }
    idx <- .sheetIndex(sheet, sheets)
    if (is.na(idx)) {
        .mastroAbort(c(
            "The workbook {.path {basename(file)}} has no sheet
            {.val {(paste(format(sheet), collapse = \" \"))}}.",
            "i" = "Its sheets are {(.joinQuoted(sheets))}; give one name, or
                a number from 1 to {length(sheets)}."
        ))
    }
    list(name = sheets[idx], index = idx)
}

## A text file: its cells, no sheets, no merged cells. The separator is
## the declared `sep`, or the one the extension stands for (checked).
.textSource <- function(file, sheet, ext, encoding, quote, sep) {
    if (!is.null(sheet)) {
        .mastroAbort(c(
            "{.arg sheet} was given, but {.path {basename(file)}} is a text
            file, which has no sheets.",
            "i" = "Leave {.arg sheet} out for a text file."
        ))
    }
    used <- sep %||% .tableTextExtensions[[ext]]
    rec <- .readTextRecords(file, used, encoding, quote,
                            fromExtension = is.null(sep))
    list(
        file = file, kind = "text", ext = ext, sheet = NULL, sep = used,
        grid = list(text = rec$cells, number = NULL, other = NULL, raw = NULL,
                    error = NULL, fields = rec$fields, lines = rec$lines),
        merges = NULL, mergeState = "text"
    )
}

## The cells of the file (or of the named sheet), with the merged
## rectangles and Excel error cells read from the sheet's own XML.
.readTableSource <- function(
    file, sheet, encoding = "UTF-8", quote = "\"", sep = NULL
) {
    exists <- is.character(file) && length(file) == 1L && !is.na(file) &&
        file.exists(file)
    if (!exists) {
        .mastroAbort("File {.path {file}} does not exist.")
    }
    ext <- tolower(tools::file_ext(file))
    if (ext %in% names(.tableTextExtensions)) {
        return(.textSource(file, sheet, ext, encoding, quote, sep))
    }
    if (!ext %in% .tableExcelExtensions) {
        .abortUnknownTableType(file)
    }
    if (identical(ext, "xls")) {
        .mastroAbort(c(
            "{.path {basename(file)}} is an .xls file, which {.fn readTable}
            does not read.",
            "x" = "Merged cells and Excel error cells cannot be read from an
                .xls file: an error cell would become a missing value
                without a declaration.",
            "i" = "Open the file in Excel and save the sheet as .xlsx, or as
                CSV, and read that file."
        ))
    }
    .excelSource(file, sheet, encoding, quote, sep)
}

## A stop of readxl itself, as the package's input error that quotes it
## (the file named by its base name, as in every message of the reader).
.withReadxl <- function(expr, file, sheet = NULL) {
    tryCatch(expr, error = function(e) {
        what <- if (is.null(sheet)) "" else " the sheet {.val {sheet}} of"
        said <- conditionMessage(e)
        paths <- unique(c(normalizePath(file, mustWork = FALSE), file))
        for (path in paths[order(-nchar(paths))]) {
            said <- gsub(path, basename(file), said, fixed = TRUE)
        }
        .mastroAbort(c(
            paste0(
                "readxl could not read", what, " {.path {basename(file)}}:
                {said}"
            ),
            "i" = "Open the workbook in a spreadsheet program and save it
                again, or save the sheet as CSV, and read that file."
        ))
    })
}

## An Excel file: the cells of the named sheet, with its merged rectangles
## and error cells. Markup that readxl may read wrongly (in the shared
## strings, then in the sheet's own XML) stops before a cell is used. The
## checks run after readxl has read the cells; running them first is slower on
## a large sheet.
.excelSource <- function(file, sheet, encoding, quote, sep = NULL) {
    textOnly <- !identical(encoding, "UTF-8") || !identical(quote, "\"") ||
        !is.null(sep)
    if (textOnly) {
        .mastroAbort(c(
            "{.arg encoding}, {.arg quote} and {.arg sep} apply to text
            files; {.path {basename(file)}} is an Excel file.",
            "i" = "Leave them out for an Excel file."
        ))
    }
    if (!.hasReadxl()) {
        .abortNoReadxl(file)
    }
    picked <- .pickSheet(file, sheet)
    grid <- .excelGrid(.withReadxl(
        .readExcelCells(file, picked$name), file, picked$name
    ))
    .checkSharedStrings(file)
    xmlParts <- .readSheetXml(file, picked$index, picked$name)
    if (is.null(xmlParts)) {
        .mastroAbort(c(
            "The structure of the sheet {.val {picked$name}} of
            {.path {basename(file)}} could not be read (its merged cells and
            error cells).",
            "x" = "Read without it, merged headings would name nothing and an
                error cell would become a missing value.",
            "i" = "Open the file in Excel and save the sheet as CSV (or the
                workbook again as .xlsx), and read that file."
        ))
    }
    .checkMergeForm(xmlParts, file, picked$name)
    errors <- .checkErrorCells(
        xmlParts$errors, grid, file, picked$name, xmlParts$form
    )
    list(
        file = file, kind = "excel", ext = "xlsx", sheet = picked$name,
        grid = .addErrorCells(grid, errors),
        merges = xmlParts$merges, mergeState = "read",
        formulas = xmlParts$formulas
    )
}

## ---- The sheet's own XML (merged cells, error cells) -----------------------

.readXmlFile <- function(path) {
    out <- readChar(path, file.size(path), useBytes = TRUE)
    Encoding(out) <- "UTF-8"
    out
}

.xmlUnescape <- function(x) {
    hex <- gregexpr("&#[xX]([0-9A-Fa-f]+);", x, perl = TRUE)
    regmatches(x, hex) <- lapply(regmatches(x, hex), function(m) {
        vapply(strtoi(substring(m, 4L, nchar(m) - 1L), 16L), intToUtf8, "")
    })
    dec <- gregexpr("&#([0-9]+);", x, perl = TRUE)
    regmatches(x, dec) <- lapply(regmatches(x, dec), function(m) {
        vapply(strtoi(substring(m, 3L, nchar(m) - 1L), 10L), intToUtf8, "")
    })
    x <- gsub("&lt;", "<", x, fixed = TRUE)
    x <- gsub("&gt;", ">", x, fixed = TRUE)
    x <- gsub("&quot;", "\"", x, fixed = TRUE)
    x <- gsub("&apos;", "'", x, fixed = TRUE)
    gsub("&amp;", "&", x, fixed = TRUE)
}

## The start tags `<tag ...>` of an XML text, and one attribute of a tag
## (double or single quotes, any attribute order; NA when absent).
.xmlTags <- function(xml, tag) {
    pat <- sprintf("<%s\\b[^>]*>", tag)
    regmatches(xml, gregexpr(pat, xml, perl = TRUE))[[1L]]
}

.xmlAttr <- function(tag, name) {
    pat <- sprintf("\\s%s\\s*=\\s*(?:\"([^\"]*)\"|'([^']*)')", name)
    m <- regmatches(tag, regexec(pat, tag, perl = TRUE))[[1L]]
    if (length(m) == 0L) {
        return(NA_character_)
    }
    .xmlUnescape(if (nzchar(m[2L])) m[2L] else m[3L])
}

## The path inside the zip file of a target named in xl/_rels: relative to
## xl/, or absolute from the root of the package.
.sheetPartPath <- function(target) {
    path <- if (startsWith(target, "/")) {
        substring(target, 2L)
    } else {
        paste0("xl/", target)
    }
    parts <- character()
    for (p in strsplit(path, "/", fixed = TRUE)[[1L]]) {
        if (identical(p, "..")) {
            parts <- utils::head(parts, -1L)
        } else if (nzchar(p) && !identical(p, ".")) {
            parts <- c(parts, p)
        }
    }
    paste(parts, collapse = "/")
}

## The merged rectangles of a sheet's XML.
.xmlMergeRects <- function(xml) {
    at <- regexpr("<mergeCells", xml, fixed = TRUE)
    refs <- if (at > 0L) {
        vapply(.xmlTags(substring(xml, at), "mergeCell"), .xmlAttr, "", "ref")
    } else {
        character()
    }
    single <- !grepl(":", refs, fixed = TRUE)
    refs[single] <- paste0(refs[single], ":", refs[single])
    rects <- lapply(refs, .a1Rect)
    if (any(vapply(rects, is.null, logical(1)))) {
        stop("a merged rectangle could not be read")
    }
    data.frame(
        ref = toupper(unname(refs)),
        r1 = vapply(rects, `[[`, integer(1), "r1"),
        r2 = vapply(rects, `[[`, integer(1), "r2"),
        c1 = vapply(rects, `[[`, integer(1), "c1"),
        c2 = vapply(rects, `[[`, integer(1), "c2"),
        stringsAsFactors = FALSE
    )
}

## ---- Excel error cells -----------------------------------------------------

## An Excel error cell (`t="e"`) in a sheet's XML: its start tag, then
## everything up to its `</c>` (or a start tag that closes itself).
.errorCellPattern <- paste0(
    "(?s)<c\\b[^>]*\\st\\s*=\\s*[\"']e[\"'][^>]*?(?:/>|>.*?</c>)"
)

## The Excel error cells of a sheet's XML. An error cell's place is its own
## reference `r`, nothing else; `issue` says why a cell cannot be placed
## that way (NA when it can): "noRef", "badRef", "otherRow" (its row is not
## the `r` of its row element) or "noCode". readxl returns an error cell as
## an empty cell; .addErrorCells() gives it its code. `own` is the sheet's
## own XML when `xml` is its ASCII copy (`.xmlAsciiCopy()`): a code is
## judged to be white space on its own bytes too (a no-break space written
## as such is "??" in the copy).
.xmlErrorCells <- function(xml, own = NULL) {
    none <- data.frame(
        row = integer(), col = integer(), code = character(),
        ref = character(), rowR = character(), rowIndex = integer(),
        issue = character(), stringsAsFactors = FALSE
    )
    if (!grepl("\\st\\s*=\\s*[\"']e[\"']", xml, perl = TRUE)) {
        return(none)
    }
    at <- gregexpr(.errorCellPattern, xml, perl = TRUE)[[1L]]
    if (at[1L] < 0L) {
        return(none)
    }
    cells <- regmatches(xml, list(at))[[1L]]
    tags <- regmatches(cells, regexpr("<c\\b[^>]*>", cells))
    refs <- vapply(tags, .xmlAttr, character(1), "r", USE.NAMES = FALSE)
    refs <- toupper(refs)
    place <- .cellRefPlaces(refs)
    rows <- .enclosingRows(xml, as.integer(at))
    codes <- .errorCodes(cells)
    if (!is.null(own)) {
        codes[.blankOwnCodes(own, at)] <- NA_character_
    }
    out <- data.frame(
        row = place$row, col = place$col, code = codes,
        ref = refs, rowR = rows$r, rowIndex = rows$index,
        issue = NA_character_, stringsAsFactors = FALSE
    )
    ## A row number that is not one, or is too large, counts as unknown.
    rowR <- suppressWarnings(as.integer(out$rowR))
    out$issue[is.na(out$code)] <- "noCode"
    out$issue[!is.na(rowR) & !is.na(out$row) & rowR != out$row] <- "otherRow"
    out$issue[is.na(out$row)] <- "badRef"
    out$issue[is.na(refs)] <- "noRef"
    out
}

## What the precise scans must account for, counted independently and
## loosely: `markers`, every attribute `t` with the value `e` (either quote,
## any white space around `=`) on any element, with or without a prefix,
## and every attribute `t` whose value holds `&` (`amp`: a character
## reference that the scan does not read); `hidden`, whether the XML holds a
## comment, a CDATA section or a processing instruction other than the XML
## declaration (an error cell written inside one is not a cell, or is
## missed; among the cells such markup stops the import, see
## `.markupFound()`); `merges`, every merged-cell element, with or without
## a prefix.
.xmlErrorForm <- function(xml) {
    at <- gregexpr(
        "\\st\\s*=\\s*[\"']e[\"']", xml, perl = TRUE, useBytes = TRUE
    )[[1L]]
    ## a cell type that holds `&` (a character reference such as `&#101;`)
    amp <- -1L
    if (grepl("&", xml, fixed = TRUE, useBytes = TRUE)) {
        amp <- gregexpr("\\st\\s*=\\s*(?:\"[^\"]*&[^\"]*\"|'[^']*&[^']*')",
                        xml, perl = TRUE, useBytes = TRUE)[[1L]]
    }
    ## merged cells, with or without a prefix
    merges <- -1L
    if (grepl("mergeCell", xml, fixed = TRUE, useBytes = TRUE)) {
        merges <- gregexpr(
            "<(?:[A-Za-z_][\\w.-]*:)?mergeCell\\b", xml,
            perl = TRUE, useBytes = TRUE
        )[[1L]]
    }
    hidden <- length(.xmlProcessingInstructions(xml)) > 0L ||
        grepl("<!--", xml, fixed = TRUE, useBytes = TRUE) ||
        grepl("<![CDATA[", xml, fixed = TRUE, useBytes = TRUE)
    list(
        markers = sum(at > 0L) + sum(amp > 0L), amp = sum(amp > 0L),
        hidden = hidden, merges = sum(merges > 0L)
    )
}

## The byte positions of the processing instructions (`<?`) of an XML
## text, without the XML declaration that opens it (after a byte-order
## mark, if any).
.xmlProcessingInstructions <- function(xml) {
    at <- gregexpr("<?", xml, fixed = TRUE, useBytes = TRUE)[[1L]]
    at <- as.integer(at[at > 0L])
    if (length(at) > 0L && grepl(
        "^[^<]{0,3}\\s*<\\?xml\\s", xml, perl = TRUE, useBytes = TRUE
    )) {
        at <- at[-1L]
    }
    at
}

## ---- Markup that readxl may read wrongly -----------------------------------

## XML markup tokens mapped to human-readable labels for refusal messages.
.markupKinds <- c(
    "<!--" = "a comment", "<![CDATA[" = "a CDATA section",
    "<?" = "a processing instruction"
)

## readxl, from which the reader takes the cell values, keeps only the
## first run of text of a value or text element: a comment or a processing
## instruction inside one cuts it short, a CDATA section is read as empty
## (the index of a shared text written as one as the first shared text),
## and an entity that a document type declaration defines is not replaced.
## So such markup stops the import, decided on the bytes: in the sheet's
## XML, a document type declaration anywhere, or a comment, a CDATA section
## or a processing instruction among the cells (`.sheetDataSpan()`;
## anywhere but the XML declaration where the cells cannot be found); in
## the shared strings (`cells = FALSE`), any of them. NULL when there is
## none; otherwise `doctype`, `kinds` (what was found, for the message) and
## `inCells` (FALSE when the cells could not be found).
.markupFound <- function(xml, cells = TRUE) {
    doctype <- grepl("<!DOCTYPE", xml, fixed = TRUE, useBytes = TRUE)
    at <- list(
        gregexpr("<!--", xml, fixed = TRUE, useBytes = TRUE)[[1L]],
        gregexpr("<![CDATA[", xml, fixed = TRUE, useBytes = TRUE)[[1L]],
        .xmlProcessingInstructions(xml)
    )
    at <- lapply(at, function(a) as.integer(a[a > 0L]))
    if (!doctype && sum(lengths(at)) == 0L) {
        return(NULL)
    }
    span <- NULL
    if (cells && sum(lengths(at)) > 0L) {
        span <- .sheetDataSpan(xml)
    }
    if (!is.null(span)) {
        at <- lapply(at, function(a) a[a > span[1L] & a < span[2L]])
    }
    kinds <- unname(.markupKinds[lengths(at) > 0L])
    if (!doctype && length(kinds) == 0L) {
        return(NULL)
    }
    list(doctype = doctype, kinds = kinds, inCells = !is.null(span))
}

## The byte positions of the first start of the sheet's cells (`<sheetData`)
## and of the last end (`</sheetData>`), each with or without a namespace
## prefix of any bytes, ASCII or not; NULL when they cannot be found. A
## decoy element (in a comment, or of another namespace) can only widen
## this span.
.sheetDataSpan <- function(xml) {
    p <- "(?:[^\\s<>/!?:=\"']+:)?sheetData"
    from <- regexpr(
        sprintf("<%s[\\s>/]", p), xml, perl = TRUE, useBytes = TRUE
    )
    to <- gregexpr(
        sprintf("</%s\\s*>", p), xml, perl = TRUE, useBytes = TRUE
    )[[1L]]
    to <- max(to)
    if (from < 0L || to < from) {
        return(NULL)
    }
    c(as.integer(from), as.integer(to))
}

## The stop on markup that readxl may read wrongly, in the sheet `sheet`
## or, when `sheet` is NULL, in the workbook's shared strings.
.abortMarkup <- function(file, sheet, found) {
    what <- found$kinds
    if (found$doctype) {
        what <- "a document type declaration (`<!DOCTYPE`)"
    } else if (length(what) > 1L) {
        what <- paste(
            paste(utils::head(what, -1L), collapse = ", "), "and",
            utils::tail(what, 1L)
        )
    }
    where <- if (!is.null(sheet) && !found$doctype) {
        if (found$inCells) " among its cells" else " in its XML"
    } else if (is.null(sheet)) {
        " in its shared strings (the texts its cells share)"
    } else {
        ""
    }
    head <- if (is.null(sheet)) {
        "The workbook {.path {basename(file)}} holds"
    } else {
        "The sheet {.val {sheet}} of {.path {basename(file)}} holds"
    }
    .mastroAbort(c(
        paste0(head, " ", what, where, ", which the reader cannot read
            safely."),
        "x" = if (found$doctype) .doctypeWhy else .markupWhy,
        "i" = .errorCellAdvice
    ))
}

.markupWhy <- paste(
    "The spreadsheet library readxl, from which the reader takes the cell",
    "values, may read a cell whose value or text holds such markup only in",
    "part, as an empty cell or as another text, and the reader cannot tell",
    "which cells are concerned."
)

.doctypeWhy <- paste(
    "The spreadsheet library readxl, from which the reader takes the cell",
    "values, does not replace the entities such a declaration defines: a",
    "cell whose value or text refers to one is read with the reference as",
    "written, or as 0 for a number, and the reader cannot tell which cells",
    "are concerned."
)

## Markup in a sheet's XML: the condition `mastroMarkup`, which carries what
## was found (`found`) through `.readSheetXml()`, which turns every other
## error into a failed reading; it then stops with `.abortMarkup()`.
.stopOnSheetMarkup <- function(xml) {
    found <- .markupFound(xml)
    if (!is.null(found)) {
        cond <- errorCondition(
            "markup among the cells", class = "mastroMarkup", found = found
        )
        stop(cond)
    }
    invisible(NULL)
}

## The shared strings of the workbook, found through its relationships
## (never by assuming their name): every part they name stops on markup;
## nothing to check when the workbook names none, or names one the file
## does not hold (openxlsx names one for a workbook without texts; readxl
## then has no shared texts to read). A part that cannot be read (the
## relationships, or a part they name that is not text) stops: the check
## is never skipped. A file that cannot be opened as a zip file holds no
## part to check: the reading of the sheet's XML stops on it.
.checkSharedStrings <- function(file) {
    listed <- tryCatch(
        utils::unzip(file, list = TRUE),
        error = function(e) NULL, warning = function(w) NULL
    )
    if (is.null(listed)) {
        return(invisible(NULL))
    }
    texts <- tryCatch(
        .sharedStringsTexts(file, listed),
        error = function(e) NULL, warning = function(w) NULL
    )
    if (is.null(texts)) {
        .mastroAbort(c(
            "The shared strings of the workbook {.path {basename(file)}} (the
            texts its cells share) could not be read.",
            "x" = "The reader checks them for markup that readxl may read
                wrongly, and does not read the workbook without that
                check.",
            "i" = .errorCellAdvice
        ))
    }
    for (xml in texts) {
        found <- .markupFound(xml, cells = FALSE)
        if (!is.null(found)) {
            .abortMarkup(file, NULL, found)
        }
    }
    invisible(NULL)
}

## The texts of the shared-strings parts that the workbook's relationships
## name and the file holds, in their order (a list, empty when there is
## none), with the listing of the zip file's parts
## (`utils::unzip(list = TRUE)`).
.sharedStringsTexts <- function(file,
                                listed = utils::unzip(file, list = TRUE)) {
    rels <- "xl/_rels/workbook.xml.rels"
    if (!rels %in% listed$Name) {
        return(list())
    }
    paths <- .sharedStringsParts(.readZipText(file, rels, listed))
    lapply(
        intersect(paths, listed$Name), .readZipText, file = file,
        listed = listed
    )
}

## The paths of the parts that the workbook's relationships name as shared
## strings (an element `Relationship`, with or without a prefix, whose
## `Type` ends in `/sharedStrings`; a raw `>` may stand in an attribute).
## Only the elements that hold the text "sharedStrings", or a character
## reference (`&`), are read further.
.sharedStringsParts <- function(rels) {
    pat <- paste0(
        "<(?:[A-Za-z_][\\w.-]*:)?Relationship\\b",
        "(?:[^>\"']|\"[^\"]*\"|'[^']*')*>"
    )
    tags <- regmatches(
        rels, gregexpr(pat, rels, perl = TRUE, useBytes = TRUE)
    )[[1L]]
    tags <- tags[
        grepl("sharedStrings", tags, fixed = TRUE) |
            grepl("&", tags, fixed = TRUE)
    ]
    types <- vapply(tags, .xmlAttr, character(1), "Type", USE.NAMES = FALSE)
    targets <- vapply(
        tags, .xmlAttr, character(1), "Target", USE.NAMES = FALSE
    )
    keep <- grepl("/sharedStrings$", types) & !is.na(targets)
    unique(vapply(
        targets[keep], .sheetPartPath, character(1), USE.NAMES = FALSE
    ))
}

## One part of a zip file as text, with the listing of the zip file's parts
## (`utils::unzip(list = TRUE)`); an error when the file does not hold it
## or it is not text.
.readZipText <- function(file, path, listed) {
    size <- listed$Length[match(path, listed$Name)]
    if (is.na(size)) {
        stop("the part is not in the file")
    }
    if (size == 0) {
        return("")
    }
    con <- unz(file, path, open = "rb")
    on.exit(close(con), add = TRUE)
    .partText(readBin(con, "raw", size))
}

## The bytes of a part as text (marked UTF-8); an error for bytes that are
## not text (a NUL byte).
.partText <- function(bytes) {
    if (length(grepRaw(as.raw(0L), bytes, fixed = TRUE)) > 0L) {
        stop("the part cannot be read as text")
    }
    out <- rawToChar(bytes)
    Encoding(out) <- "UTF-8"
    out
}

## The code of each error cell (`#N/A`, `#DIV/0!`); NA when it has none:
## no value element, or one that is empty or holds only white space once
## its character references are decoded (`&#32;`, `&#xA0;`).
.errorCodes <- function(cells) {
    vapply(cells, function(cell) {
        v <- regmatches(cell, regexec("<v\\b[^>]*>([^<]*)</v>", cell))[[1L]]
        code <- if (length(v) == 0L) NA_character_ else .xmlUnescape(v[2L])
        if (.isWhiteSpace(code)) NA_character_ else code
    }, character(1), USE.NAMES = FALSE)
}

## The code points of white space (the Unicode property White_Space): tab
## to carriage return, the space, the next line, the no-break space and the
## other spaces.
.whiteSpaceCodePoints <- c(
    9:13, 32L, 133L, 160L, 5760L, 8192:8202, 8232L, 8233L, 8239L, 8287L,
    12288L
)

## TRUE for NA and for a text of white space only (also the empty text).
.isWhiteSpace <- function(x) {
    is.na(x) || all(utf8ToInt(x) %in% .whiteSpaceCodePoints)
}

## For the error cells found at the byte positions `at` (with their match
## lengths) in the ASCII copy of a sheet's XML: whether each has no code
## on the sheet's own bytes `own` (text that is not valid UTF-8 has one).
.blankOwnCodes <- function(own, at) {
    Encoding(own) <- "bytes"
    cells <- substring(own, at, at + attr(at, "match.length") - 1L)
    Encoding(cells) <- "UTF-8"
    valid <- validUTF8(cells)
    out <- rep(FALSE, length(cells))
    out[valid] <- is.na(.errorCodes(cells[valid]))
    out
}

## Row and column of cell references (`C6`); NA for one that is missing or
## names no cell of a sheet.
.cellRefPlaces <- function(refs) {
    pos <- regmatches(refs, regexec("^([A-Z]{1,3})([0-9]{1,7})$", refs))
    good <- lengths(pos) == 3L
    row <- col <- rep(NA_integer_, length(refs))
    row[good] <- as.integer(vapply(pos[good], `[`, "", 3L))
    col[good] <- .columnNumber(vapply(pos[good], `[`, "", 2L))
    row[!is.na(row) & row < 1L] <- NA_integer_
    col[is.na(row)] <- NA_integer_
    list(row = row, col = col)
}

## For each position `at` in a sheet's XML: the row element it sits in
## (its number among the row elements; 0 outside any) and that element's
## `r` (NA when it has none).
.enclosingRows <- function(xml, at) {
    n <- length(at)
    out <- list(index = integer(n), r = rep(NA_character_, n))
    starts <- gregexpr("<row\\b[^>]*>", xml, perl = TRUE)[[1L]]
    if (starts[1L] < 0L) {
        return(out)
    }
    tags <- regmatches(xml, list(starts))[[1L]]
    open <- !endsWith(tags, "/>")
    ends <- gregexpr("</row>", xml, fixed = TRUE)[[1L]]
    closed <- integer(n)
    if (ends[1L] > 0L) {
        closed <- findInterval(at, as.integer(ends))
    }
    idx <- findInterval(at, as.integer(starts))
    inside <- idx > 0L & c(0L, cumsum(open))[idx + 1L] - closed == 1L
    inside[inside] <- open[idx[inside]]
    out$index[inside] <- idx[inside]
    rowTags <- tags[idx[inside]]
    out$r[inside] <- vapply(rowTags, .xmlAttr, character(1), "r",
                            USE.NAMES = FALSE)
    out
}

## Unzips only xl/workbook.xml, xl/_rels/workbook.xml.rels and the XML of
## the named sheet, found through the workbook's relationships (never by
## assuming that sheet1.xml is the first sheet).
.sheetXmlParts <- function(file, index, name) {
    dir <- tempfile("mastroSheet")
    dir.create(dir)
    on.exit(unlink(dir, recursive = TRUE), add = TRUE)
    wbFiles <- c("xl/workbook.xml", "xl/_rels/workbook.xml.rels")
    utils::unzip(file, files = wbFiles, exdir = dir)
    sheets <- .xmlTags(.readXmlFile(file.path(dir, wbFiles[1L])), "sheet")
    found <- length(sheets) >= index &&
        identical(.xmlAttr(sheets[index], "name"), enc2utf8(name))
    if (!found) {
        stop("the sheet was not found in xl/workbook.xml")
    }
    rid <- .xmlAttr(sheets[index], "[A-Za-z0-9_]+:id")
    rels <- .xmlTags(.readXmlFile(file.path(dir, wbFiles[2L])), "Relationship")
    ids <- vapply(rels, .xmlAttr, character(1), "Id")
    target <- .xmlAttr(rels[match(rid, ids)], "Target")
    path <- .sheetPartPath(target)
    utils::unzip(file, files = path, exdir = dir)
    own <- .readXmlFile(file.path(dir, path))
    .stopOnSheetMarkup(own)
    xml <- .xmlAsciiCopy(own)
    list(
        merges = .xmlMergeRects(xml),
        errors = .xmlErrorCells(xml, if (!identical(xml, own)) own),
        form = .xmlErrorForm(xml), formulas = .xmlFormulaCells(xml)
    )
}

## The cells (by their own reference) that hold a formula and no stored
## result: readxl reads them as empty cells. Looked for only when the XML
## holds a formula element: a formula element that no value element
## follows, or an empty one (`<v/>`, `<v></v>`, white space only; openpyxl
## writes a formula without its result so), in the cell that opens last
## before it. An empty value element of a cell of type `str` is a stored
## result, the empty text (LibreOffice writes such a formula so). A cell
## without its own reference, or whose start tag is longer than 300 bytes,
## is left out. The text is ASCII (`.xmlAsciiCopy()`).
.xmlFormulaCells <- function(xml) {
    none <- data.frame(row = integer(), col = integer())
    hasF <- grepl("<f", xml, fixed = TRUE, useBytes = TRUE) ||
        grepl(":f", xml, fixed = TRUE, useBytes = TRUE)
    if (!hasF) {
        return(none)
    }
    p <- "(?:[A-Za-z_][\\w.-]*:)?"
    ## a formula element that no value element with a text follows; the
    ## group holds an empty value element that follows it
    noStored <- sprintf(paste0(
        "<%1$sf\\b[^>]*(?:/>|>[^<]*</%1$sf>)",
        "(?!\\s*<%1$sv\\b[^>]*(?<!/)>\\s*[^\\s<])(\\s*<%1$sv\\b)?"
    ), p)
    fs <- gregexpr(noStored, xml, perl = TRUE, useBytes = TRUE)[[1L]]
    if (fs[1L] < 0L) {
        return(none)
    }
    cs <- gregexpr(
        sprintf("<%sc\\b", p), xml, perl = TRUE, useBytes = TRUE
    )[[1L]]
    k <- findInterval(as.integer(fs), as.integer(cs))
    emptyValue <- (attr(fs, "capture.start")[, 1L] > 0L)[k > 0L]
    start <- as.integer(cs)[k[k > 0L]]
    tags <- substring(xml, start, start + 300L)
    whole <- grepl("^<[^>]*>", tags)
    tags <- sub("(?s)^(<[^>]*>).*$", "\\1", tags, perl = TRUE)
    isText <- vapply(
        tags, .xmlAttr, character(1), "t", USE.NAMES = FALSE
    ) %in% "str"
    keep <- whole & !(emptyValue & isText) & !duplicated(start)
    tags <- tags[keep]
    if (length(tags) == 0L) {
        return(none)
    }
    ref <- regmatches(tags, regexec(
        "\\sr\\s*=\\s*[\"']([^\"']*)[\"']", tags, perl = TRUE
    ))
    ref <- vapply(ref, function(m) {
        if (length(m) == 2L) m[2L] else NA_character_
    }, character(1))
    place <- .cellRefPlaces(toupper(ref))
    keep <- !is.na(place$row)
    data.frame(row = place$row[keep], col = place$col[keep])
}

## The merged cells of a sheet are read only as `<mergeCell ref=...>`
## without a prefix: a sheet that holds merged-cell elements the scan did
## not read stops (the scan cannot tell which cells they join), and so does
## a sheet whose merged cells stand beside a comment, a CDATA section or a
## processing instruction (one written inside would be read as a merge).
.checkMergeForm <- function(xmlParts, file, sheet) {
    marked <- xmlParts$form$merges
    if (is.null(marked)) {
        return(invisible(NULL))
    }
    unread <- marked != NROW(xmlParts$merges)
    if (!unread && !(marked > 0L && isTRUE(xmlParts$form$hidden))) {
        return(invisible(NULL))
    }
    why <- if (unread) {
        "It holds {marked} merged-cell element{?s}, but the reader reads
        {(NROW(xmlParts$merges))} merged rectangle{?s} (for example,
        elements written with a namespace prefix are not read):
        merged headings would name nothing, and a merged cell in the
        body would not stop the import."
    } else {
        "Its XML holds a comment, a CDATA section or a processing
        instruction as well as merged cells: a merged cell written inside
        one is not a merged cell, and the reader cannot tell such text from
        a merged cell."
    }
    .mastroAbort(c(
        "The sheet {.val {sheet}} of {.path {basename(file)}} stores merged
        cells in a form the reader cannot read safely.",
        "x" = why,
        "i" = .errorCellAdvice
    ))
}

## The sheet's XML with every byte outside ASCII written "?" (byte by
## byte): the markup, the cell references and the error codes are ASCII,
## and every offset stays the same in bytes and in characters. A regular
## expression over a long text with one character outside ASCII would
## otherwise cost time for every match (R counts the characters up to each
## one).
.xmlAsciiCopy <- function(xml) {
    if (!grepl("[\\x80-\\xff]", xml, perl = TRUE, useBytes = TRUE)) {
        return(xml)
    }
    gsub("[\\x80-\\xff]", "?", xml, perl = TRUE, useBytes = TRUE)
}

## NULL when the merge and error information cannot be read; the reader
## then stops. Markup that readxl may read wrongly stops here.
.readSheetXml <- function(file, index, name) {
    out <- tryCatch(
        .sheetXmlParts(file, index, name),
        mastroMarkup = function(e) e,
        error = function(e) NULL, warning = function(w) NULL
    )
    if (inherits(out, "mastroMarkup")) {
        .abortMarkup(file, name, out$found)
    }
    out
}

## Cross-check of the error cells against readxl: readxl returns an error
## cell as an empty cell, so a value at the place its reference names means
## that the two readings of the sheet disagree. Every check covers the whole
## sheet, because an error cell that cannot be placed might belong inside the
## table. First, every error marker of the sheet (`form`, `.xmlErrorForm()`)
## must be one of the error cells found, in XML that hides nothing.
.checkErrorCells <- function(errors, grid, file, sheet, form = NULL) {
    found <- if (is.null(errors)) 0L else nrow(errors)
    unsafe <- !is.null(form) && form$markers > 0L &&
        (form$markers != found || isTRUE(form$hidden))
    if (unsafe) {
        .abortErrorForm(file, sheet, form, found)
    }
    if (found == 0L) {
        return(errors)
    }
    errors$value <- NA_character_
    inGrid <- is.na(errors$issue) & errors$row <= nrow(grid$text) &
        errors$col <= ncol(grid$text)
    at <- cbind(errors$row[inGrid], errors$col[inGrid])
    value <- sprintf("\"%s\"", grid$text[at])
    isNum <- !is.na(grid$number[at])
    value[isNum] <- .numberAsText(grid$number[at][isNum])
    shown <- !is.na(grid$text[at]) | !is.na(grid$number[at]) | grid$other[at]
    errors$value[inGrid] <- ifelse(shown, value, NA_character_)
    errors$issue[!is.na(errors$value)] <- "value"
    bad <- !is.na(errors$issue) & errors$issue != "noCode"
    if (any(bad)) {
        .abortUnplacedErrorCells(file, sheet, errors[bad, , drop = FALSE])
    }
    noCode <- errors$ref[errors$issue %in% "noCode"]
    if (length(noCode) > 0L) {
        .mastroAbort(c(
            "The sheet {.val {sheet}} of {.path {basename(file)}} stores an
            Excel error cell without its error code, at
            {(.joinQuoted(noCode))}: the reader cannot tell what it holds.",
            "i" = .cliEscape(.wholeSheetChecked),
            "i" = "Open the workbook in a spreadsheet program and save it
                again, or save the sheet as CSV, and read that file."
        ))
    }
    errors
}

## What is known about an error cell that cannot be placed.
.errorCellText <- function(e) {
    code <- if (is.na(e$code)) "An error cell (no code)" else e$code
    at <- if (is.na(e$row)) "" else paste0(" at ", e$ref)
    where <- if (e$rowIndex == 0L) {
        "outside any row element"
    } else if (!is.na(e$rowR)) {
        paste("in the row element of row", e$rowR)
    } else {
        sprintf(
            "in row element %d of the sheet, which has no row number",
            e$rowIndex
        )
    }
    badRef <- sprintf(
        "%s with the reference \"%s\", which names no cell, %s",
        code, e$ref, where
    )
    switch(e$issue,
        noRef = paste0(code, " without a cell reference, ", where),
        badRef = badRef,
        otherRow = paste0(code, at, ", but ", where),
        value = paste0(code, at, ", where readxl reads ", e$value)
    )
}

## Said by every stop on error cells that cannot be placed.
.wholeSheetChecked <- paste(
    "The whole sheet is checked, because the reader cannot tell whether such",
    "a cell lies inside `range`."
)

.errorCellAdvice <- paste(
    "Open the workbook in a spreadsheet program and save it again, or save",
    "the sheet as CSV, and read that file."
)

## The sheet marks more (or fewer) cells as error values than the reader
## finds, or hides markup where an error cell could be written.
.abortErrorForm <- function(file, sheet, form, found) {
    why <- if (isTRUE(form$amp > 0L)) {
        sprintf(paste(
            "It writes the type of %d cell(s) with a character reference",
            "(`&...;`, for example `t=\"&#101;\"`), which the reader does not",
            "read: such a cell may be an error value."
        ), form$amp)
    } else if (form$markers != found) {
        sprintf(paste(
            "It marks %d cell(s) as error values (`t=\"e\"`; a cell text that",
            "holds these characters counts too), but the reader finds %d",
            "error cell(s) it can place by their own references."
        ), form$markers, found)
    } else {
        paste(
            "Its XML holds a comment, a CDATA section or a processing",
            "instruction as well as error values: an error cell written",
            "inside one is not a cell, and the reader cannot tell such text",
            "from a cell."
        )
    }
    .mastroAbort(c(
        "The sheet {.val {sheet}} of {.path {basename(file)}} stores Excel
        error values in a form the reader cannot place safely.",
        "x" = .cliEscape(why),
        "i" = .cliEscape(.wholeSheetChecked),
        "i" = .errorCellAdvice
    ))
}

.abortUnplacedErrorCells <- function(file, sheet, bad) {
    n <- nrow(bad)
    shown <- vapply(seq_len(min(n, 5L)), function(i) {
        .cliEscape(.errorCellText(bad[i, ]))
    }, character(1))
    if (n > 5L) {
        shown <- c(shown, sprintf("and %d more", n - 5L))
    }
    .mastroAbort(c(
        "The sheet {.val {sheet}} of {.path {basename(file)}} stores {n}
        Excel error value{?s} without a usable position, or with positions
        that contradict each other, so the reader cannot tell where
        {?it is/they are}.",
        "x" = "An error cell is placed by its own cell reference, nothing
            else:",
        stats::setNames(shown, rep("*", length(shown))),
        "i" = .cliEscape(.wholeSheetChecked),
        "i" = .errorCellAdvice
    ))
}

## An Excel error cell is text with its error code (`#N/A`, `#DIV/0!`),
## at the place its own reference names.
.addErrorCells <- function(grid, errors) {
    if (is.null(errors) || nrow(errors) == 0L) {
        return(grid)
    }
    grid <- .padGrid(grid, max(errors$row), max(errors$col))
    at <- cbind(errors$row, errors$col)
    grid$text[at] <- errors$code
    grid$error <- matrix(FALSE, nrow(grid$text), ncol(grid$text))
    grid$error[at] <- TRUE
    grid
}

## ---- Cells as text ---------------------------------------------------------

## A number as text for a name, an identifier or an annotation: a whole
## number below 1e15 without an exponent (`100000`, not `1e+05`), any other
## number as `as.character()` writes it (15 significant digits).
.numberAsText <- function(x) {
    out <- as.character(x)
    whole <- !is.na(x) & is.finite(x) & x == round(x) & abs(x) < 1e15
    out[whole] <- sprintf("%.0f", x[whole] + 0)
    out
}

## The cells of `rows` x `cols` as text, trimmed of white space at both
## ends; NA for an empty cell.
.cellTextMatrix <- function(grid, rows, cols) {
    txt <- grid$text[rows, cols, drop = FALSE]
    if (!is.null(grid$number)) {
        num <- grid$number[rows, cols, drop = FALSE]
        isNum <- !is.na(num)
        txt[isNum] <- .numberAsText(num[isNum])
    }
    txt[] <- .trimCells(txt)
    txt[!is.na(txt) & !nzchar(txt)] <- NA_character_
    txt
}

.tableCellText <- function(grid, rows, cols) {
    drop(.cellTextMatrix(grid, rows, cols))
}

## TRUE for every empty cell: nothing in it, or only white space.
.emptyCells <- function(grid) {
    out <- is.na(grid$text) |
        grepl("^[\\h\\v]*$", grid$text, perl = TRUE)
    dim(out) <- dim(grid$text)
    if (!is.null(grid$number)) {
        out <- out & is.na(grid$number)
    }
    out
}

## The grid with empty rows and columns added up to `nr` x `nc`, so that a
## declared range may reach past the last used cell.
.padGrid <- function(grid, nr, nc) {
    pad <- function(m, fill) {
        if (is.null(m) || (nrow(m) >= nr && ncol(m) >= nc)) {
            return(m)
        }
        out <- matrix(fill, max(nr, nrow(m)), max(nc, ncol(m)))
        out[seq_len(nrow(m)), seq_len(ncol(m))] <- m
        out
    }
    grid$text <- pad(grid$text, if (is.null(grid$number)) "" else NA)
    grid$number <- pad(grid$number, NA_real_)
    grid$other <- pad(grid$other, FALSE)
    grid$error <- pad(grid$error, FALSE)
    grid
}
