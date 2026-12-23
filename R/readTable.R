#' @include readTableLayouts.R
NULL

## The general reader for ready tables.
## Rule: declare, do not guess. The reader detects and reports; the user
## declares; nothing detected is applied without a declaration.

## ---- Sample roles and the separate sample table ----------------------------

## Labels of a `sampleType` column: each must be declared in `roleLabels` /
## `qcLabel` or already be a sample type of the package.
.mapSampleTypes <- function(cd, qcLabel, roleLabels, declared, fromData) {
    labels <- as.character(cd$sampleType)
    empty <- is.na(labels) | !nzchar(trimws(labels))
    if (any(empty)) {
        .abortEmptySampleTypes(rownames(cd)[empty], fromData)
    }
    roleMap <- if (declared) {
        .metaboRoleMap(qcLabel, roleLabels, labels)
    }
    hit <- labels %in% names(roleMap)
    mapped <- labels
    mapped[hit] <- unname(roleMap[labels[hit]])
    bad <- unique(labels[!hit & !labels %in% .validSampleTypes])
    if (length(bad) > 0L) {
        .abortUndeclaredTypes(bad)
    }
    cd$sampleType <- mapped
    cd
}

## An empty cell in a `sampleType` column cannot be declared: the samples
## need their types where the column comes from (the file, or `sampleData`).
.abortEmptySampleTypes <- function(ids, fromData) {
    advice <- if (fromData) {
        "Fill these cells of the column {.val sampleType} in
        {.arg sampleData}."
    } else {
        "Fill these cells in the file, or leave the column out of the sample
        information and give the sample type of every sample in a column
        {.val sampleType} of {.arg sampleData}."
    }
    .mastroAbort(c(
        "{length(ids)} sample(s) have no sample type:
        {(.formatExamples(ids))}.",
        "x" = "An empty cell in the column {.val sampleType} cannot be
            declared in {.arg roleLabels}.",
        "i" = advice
    ))
}

## A `roleLabels` declaration to copy, with a placeholder for each type:
## the type of a label is never guessed.
.roleLabelsExample <- function(labels) {
    sprintf(
        "roleLabels = c(%s)",
        paste(
            .showText(labels[!is.na(labels)]), "= \"<sample type>\"",
            collapse = ", "
        )
    )
}

.abortUndeclaredTypes <- function(bad) {
    .mastroAbort(c(
        "The sample-type label(s) {(.joinQuoted(bad))} are neither declared
        nor sample types of MastroLab.",
        "i" = "Declare what each label is with {.arg roleLabels}, e.g.
            {.code {(.roleLabelsExample(bad))}}; nothing is guessed from a
            label.",
        "i" = "Sample types: {.val {(.validSampleTypes)}}."
    ))
}

## `qcLabel` and `roleLabels` (names are labels in the file, values are
## sample types) are looked up in the sample information named `sampleType`
## when there is one, otherwise in `group`, as `readMetaboanalyst()` does.
## Without them and without a `sampleType` column every sample is a study
## sample.
.tableRoles <- function(cd, qcLabel, roleLabels, verbose, fromData) {
    declared <- !is.null(qcLabel) || !is.null(roleLabels)
    if ("sampleType" %in% colnames(cd)) {
        return(.mapSampleTypes(cd, qcLabel, roleLabels, declared, fromData))
    }
    if (!declared) {
        return(cd)
    }
    if (!"group" %in% colnames(cd)) {
        .mastroAbort(c(
            "{.arg qcLabel} or {.arg roleLabels} was given, but the samples
            have no sample information named {.val sampleType} or
            {.val group} to look the labels up in.",
            "i" = "Name the sample information that holds the labels
                {.val sampleType} or {.val group} (in {.arg sampleInfo},
                {.arg sampleInfoRows} or {.arg sampleData})."
        ))
    }
    parsed <- list(groups = as.character(cd$group), sampleIds = rownames(cd))
    roles <- .metaboSampleData(
        parsed, .metaboRoleMap(qcLabel, roleLabels, parsed$groups), verbose
    )
    cd$group <- roles$group
    cd$sampleType <- roles$sampleType
    cd
}

## The sample information of the file, joined with `sampleData` (keyed by
## sample ID, as in `readMzmine()`), then the roles.
.tableSampleData <- function(cd, sampleData, qcLabel, roleLabels, verbose) {
    if (!is.null(sampleData)) {
        extra <- .alignSampleData(rownames(cd), sampleData)
        clash <- intersect(colnames(extra), colnames(cd))
        if (length(clash) > 0L) {
            .mastroAbort(c(
                "Column(s) {(.joinQuoted(clash))} of {.arg sampleData} also
                come from the file.",
                "i" = "Rename them in {.arg sampleData}, or leave them out of
                    the sample information declared for the file."
            ))
        }
        for (nm in colnames(extra)) {
            cd[[nm]] <- extra[[nm]]
        }
    }
    fromData <- !is.null(sampleData) && "sampleType" %in% colnames(extra)
    .tableRoles(cd, qcLabel, roleLabels, verbose, fromData)
}

## The constructor turns the column names of rowData and colData into
## syntactic names (`DataFrame()`); the reader keeps the names as built,
## renamed or given (`"Mass [Da]"`), in the same order.
.keepColumnNames <- function(obj, rowData, colData) {
    if (!is.null(rowData) && ncol(rowData) > 0L) {
        rd <- SummarizedExperiment::rowData(obj)
        colnames(rd)[seq_len(ncol(rowData))] <- colnames(rowData)
        SummarizedExperiment::rowData(obj) <- rd
    }
    if (ncol(colData) > 0L) {
        cd <- SummarizedExperiment::colData(obj)
        colnames(cd)[seq_len(ncol(colData))] <- colnames(colData)
        SummarizedExperiment::colData(obj) <- cd
    }
    obj
}

## ---- Provenance and the closing message ------------------------------------

## The import record names the reader and what was declared.
.recordTableSource <- function(obj, src, tab, a, renamed) {
    rec <- S4Vectors::metadata(obj)$mastroRecord
    entry <- rec$provenance[[1L]]
    entry$verb <- "readTable"
    entry$parameters <- c(entry$parameters, list(
        file = basename(src$file), sheet = src$sheet, range = a$range,
        encoding = if (src$kind == "text") a$encoding,
        quote = if (src$kind == "text") a$quote,
        sep = if (src$kind == "text") src$sep,
        cells = .a1Range(tab$rect), samplesIn = a$samplesIn,
        headerRows = a$headerRows, tokens = a$tokens, decimal = a$decimal,
        renamed = renamed
    ))
    rec$provenance[[1L]] <- entry
    S4Vectors::metadata(obj)$mastroRecord <- rec
    obj
}

.mergeNote <- function(tab) {
    if (!identical(tab$mergeState, "read")) {
        return(NULL)
    }
    if (length(tab$filled) == 0L) {
        return("No merged heading was filled.")
    }
    sprintf(
        "Merged headings filled across their columns: %s.",
        paste(tab$filled, collapse = ", ")
    )
}

## The assumptions the object is built on when nothing declares them (the
## constructor's notes, silenced, say the same), in one line, each with how
## it is declared in the call; only those not declared.
.assumptionsNote <- function(obj) {
    cd <- colnames(SummarizedExperiment::colData(obj))
    rd <- colnames(SummarizedExperiment::rowData(obj))
    where <- "`sampleInfoRows`, `sampleInfo` or `sampleData`"
    parts <- c(
        if (!"sampleType" %in% cd) {
            paste0(
                "every sample is a study sample (roles: `roleLabels` or ",
                "`qcLabel`, on a `sampleType` or `group` column from ", where,
                ")"
            )
        },
        if (!"batch" %in% cd) {
            paste0("one batch (a `batch` column from ", where, ")")
        },
        if (!"injectionOrder" %in% cd) {
            paste0(
                "no injection order (an `injectionOrder` column from ", where,
                ")"
            )
        },
        if (!"ionMode" %in% rd) {
            "one ion mode (`ionMode = \"positive\"` or `\"negative\"`)"
        }
    )
    if (length(parts) == 0L) {
        return(NULL)
    }
    paste0(
        "Assumed, as nothing declares it: ", paste(parts, collapse = "; "),
        "."
    )
}

## The sample IDs as the closing message shows them: all of them up to six,
## otherwise the first three and the last one.
.shownSampleIds <- function(ids) {
    shown <- .showText(ids)
    if (length(ids) > 6L) {
        shown <- c(shown[seq_len(3L)], "...", shown[length(ids)])
    }
    paste(shown, collapse = ", ")
}

## What the closing message says, as text.
.tableReadFacts <- function(obj, src, tab, parts, counts, a) {
    where <- if (is.null(src$sheet)) {
        sprintf("'%s'", basename(src$file))
    } else {
        sprintf("sheet %s of '%s'", .showText(src$sheet), basename(src$file))
    }
    head <- tab$headerRows
    headText <- if (length(head) == 1L) {
        sprintf("row %d", head)
    } else {
        sprintf("rows %d to %d", min(head), max(head))
    }
    other <- counts[names(counts) != "measured"]
    shown <- counts[counts > 0L]
    labelLine <- paste(shown, names(shown), collapse = ", ")
    skipped <- c(
        if (tab$skippedHead > 0L) {
            sprintf(
                "%d empty row(s) directly after the header rows",
                tab$skippedHead
            )
        },
        if (tab$skippedEnd > 0L) {
            sprintf("%d empty row(s) at the end", tab$skippedEnd)
        }
    )
    list(
        where = where, cells = .a1Range(tab$rect), headText = headText,
        dims = sprintf("%d features x %d samples", nrow(obj), ncol(obj)),
        ids = .shownSampleIds(colnames(obj)),
        features = if (identical(a$samplesIn, "rows")) {
            .shownSampleIds(rownames(obj))
        },
        labels = if (any(other > 0L)) labelLine,
        skipped = if (length(skipped) > 0L) {
            paste(skipped, collapse = " and ")
        },
        pairs = if (isTRUE(parts$notOccurring > 0L)) parts$notOccurring,
        merge = .mergeNote(tab), roles = .assumptionsNote(obj)
    )
}

## One closing message: what was read, the samples (and, with samples in
## rows, the metabolites), the labels, the skipped rows, the pairs of a long
## table that do not occur, and whether merged headings were filled.
.informTableRead <- function(obj, src, tab, parts, counts, a) {
    if (!isTRUE(a$verbose)) {
        return(invisible(NULL))
    }
    .informTableFacts(.tableReadFacts(obj, src, tab, parts, counts, a))
}

.informTableFacts <- function(f) {
    .mastroInform(c(
        "Read {f$where}, cells {f$cells} (header {f$headText}): {f$dims}.",
        "i" = "Samples: {f$ids}.",
        if (!is.null(f$features)) c("i" = "Metabolites: {f$features}."),
        if (!is.null(f$labels)) c("i" = "Value status: {f$labels}."),
        if (!is.null(f$skipped)) c("i" = "Skipped {f$skipped}."),
        if (!is.null(f$pairs)) {
            c("i" = "{f$pairs} (metabolite, sample) pair(s) do not occur in
                    the file; their cells are {.val missing}.")
        },
        if (!is.null(f$merge)) c("i" = "{f$merge}"),
        if (!is.null(f$roles)) c("i" = "{f$roles}")
    ))
}

## ---- Value cells: a header row taken for a body row ------------------------

## With samples in columns: when every non-empty value cell of the row
## directly below the header rows is a text that is not declared, that row
## may be part of the header. The note for the stop on undeclared texts;
## NULL otherwise. Advice only: nothing is applied.
.headerRowNote <- function(cells, tab, a) {
    below <- max(tab$headerRows) + 1L
    useful <- identical(a$samplesIn, "columns") && nrow(cells) > 0L &&
        identical(tab$bodyRows[1L], below)
    if (!useful) {
        return(NULL)
    }
    kinds <- .classifyValueCells(
        .valueCellGrid(cells[1L, , drop = FALSE]), a$tokens, a$decimal,
        c("", "NA")
    )
    filled <- (!is.na(kinds$text) & nzchar(kinds$text)) |
        (is.na(kinds$text) & !is.na(kinds$number))
    texts <- kinds$undeclared & !kinds$comma
    if (!any(filled) || !all(texts[filled])) {
        return(NULL)
    }
    list(row = below, headerRows = a$headerRows + 1L)
}

## The one check of value cells; its stop on undeclared texts says first
## when the row below the header holds nothing but such texts.
.decideTableCells <- function(cells, tab, a) {
    note <- .headerRowNote(cells, tab, a)
    decide <- function() {
        .decideValueCells(
            cells, tokens = a$tokens, missingAs = a$missingAs,
            decimal = a$decimal, readerName = "readTable",
            file = basename(a$file)
        )
    }
    if (is.null(note)) {
        return(decide())
    }
    tryCatch(decide(), mastro_error_input = function(e) {
        .mastroAbort(c(
            "Every non-empty value cell of row {note$row}, the first row below
            the header, holds text that is not declared.",
            "i" = "If that row is part of the header, declare
                {.code headerRows = {note$headerRows}}.",
            "x" = .cliEscape(unname(e$message)),
            .cliEscape(e$body)
        ))
    })
}

## ---- The reader ------------------------------------------------------------

#' Read a ready table of results (CSV, TSV or Excel)
#'
#' Reads a table of results as a service laboratory or an instrument's
#' software delivers it, as a CSV, TSV or Excel file, in one of three
#' layouts, and returns a `MastroExperiment`. You describe the layout. The
#' reader detects and reports issues, and applies only what you declare:
#' orientation, header rows, column roles, sheet, and value-cell texts are
#' not guessed.
#'
#' @details
#' The grid. A `.csv` file is read with commas and a `.tsv` or `.txt` file
#' with tabs, unless `sep` declares another separator. Without `sep`, a file
#' whose lines fit another separator, and not its extension's, stops and names
#' it. Every cell is
#' read as text in the declared `encoding` (UTF-8 by default, with or without
#' a byte-order mark). A line with bytes invalid in that encoding stops the
#' import so no row is lost. With `quote = "\""`, a double quote encloses a
#' whole field, and a double quote anywhere else stops the import. Inside a
#' quoted field, `""` stands for one quote and a line break continues the
#' record (rows are then counted as records, as in a spreadsheet program).
#' Every body record must hold the same number of fields across the whole
#' record, including trailing empty fields and columns outside `range`. The
#' header may differ only by trailing empty fields, and no record may hold a
#' value beyond the header's last field. A record with another number of
#' fields stops the import and is named; when no number is held by more than
#' half of the records, each group is named. The count sees only records
#' whose number of fields differs. A record whose mistakes leave its field
#' count unchanged is read as it stands, such as a lost field with an
#' unquoted thousands comma or a lost field with an added empty one. Header
#' rows may be shorter than the records below them, so a sample-information
#' header row that lost a field is also read as it stands. Its entries then
#' shift to other samples, so look at the sample information the reader
#' returns. Without `range`, when every record below the header rows holds a
#' value beyond the header's last field, the import stops and names the
#' possible causes. These are a title or note above the table, a header
#' lacking headings (a table written by [utils::write.table()] with row names
#' has none over them), or an unquoted separator inside fields. For the
#' first, when the records below share one number of fields and a body row
#' remains, it gives an example `range` and shows the first cells of each
#' line that would then be a header row. An Excel file (`.xlsx` or `.xlsm`)
#' is read with the optional package readxl, keeping each cell's type.
#' Numbers stay as Excel stored them, text stays text, dates become
#' `YYYY-MM-DD` text, and logicals become `TRUE` / `FALSE`. An Excel error
#' cell (`#N/A`, `#DIV/0!`) is the text of its code, read from the sheet
#' itself; an error cell that cannot be placed safely, one without its code
#' (its value element empty or white space), or one where a name is expected
#' (a header row, an identifier), stops, and so does a workbook whose sheet
#' structure cannot be read. A comment, a CDATA section or a processing
#' instruction among the cells of the sheet, a document type declaration
#' anywhere in the sheet, and any of these in the workbook's shared strings
#' stop: readxl, which gives the cell values, may read a cell that holds such
#' markup only in part, as an empty cell or as another text.
#' Merged cells beside such markup stop too. These checks are made for
#' workbooks as spreadsheet programs and common libraries write them; XML
#' edited by hand can hold forms that readxl reads otherwise than a spreadsheet
#' program shows and that the reader does not notice. An `.xls` file is not
#' read (its merged cells and error cells cannot be read): save the sheet as
#' `.xlsx` or CSV.
#' A formula cell is read as the value stored in the workbook. A formula cell
#' of the table without a stored value (no value element, or an empty one in
#' a non-text cell, as from software that does not compute formulas) becomes
#' an empty cell with a warning naming such cells.
#' Row and column numbers in messages are those of the sheet or file.
#'
#' The table. Without `range`, the table runs from the first to the
#' last row and column that hold cells. Empty rows immediately after the
#' header rows and at the end are skipped (the closing message says how
#' many); an empty row between body rows stops the import, because a sheet
#' with several tables needs `range`. With `range`, exactly that rectangle
#' is read, and a warning says when the row below it or the column to its
#' right holds cells. In an `.xlsx` file a merged heading in a header row
#' names every column it spans (in its own row only); a merged cell in the
#' body rows stops the import.
#'
#' Columns. The name of a column is built from its non-empty cells in
#' all header rows, top to bottom, joined by one space. Every column of the
#' table must be declared in exactly one layout argument (such as
#' `featureId`, `annotation`, `values`, or `drop`). Specify columns by built
#' name, by position counted from the first column of the table, or as a list
#' mixing both; a named element renames its column
#' (`annotation = list(pathway = "SUPER_PATHWAY", hmdb = 6)`). A column of
#' `annotation` or `sampleInfo` whose every non-empty cell is a number is
#' stored as numbers, except codes with a leading zero (`007`). Identifiers
#' are never renamed: empty or repeated ones stop the import.
#'
#' Value cells go through the same check as in the other readers. Empty cells
#' and the text `NA` are missing values, while any other text stops the
#' import with a list of each text and its count until `tokens` declares what
#' it means. Zeros and negative numbers need `missingAs`, and a decimal comma
#' needs `decimal = ","`. What each value was is kept in `valueStatus(x)`.
#'
#' @param file Path to a delimited text file (`.csv`, `.tsv`, or `.txt`) or
#'     an Excel workbook. Supported Excel extensions are `.xlsx` and `.xlsm`.
#' @param samplesIn Character string, required:
#' - `"columns"`: one row per metabolite, one column per sample.
#' - `"rows"`: one row per sample, one column per metabolite.
#' - `"long"`: one row per value.
#' @param steps Character vector, required: `character()` when the values
#'     are raw, otherwise the processing already applied before export. Use
#'     the names MastroLab records for its own steps (any other name stops
#'     and lists them):
#' - `"driftCorrected"`, `"batchCorrected"`, or `"normalized"`.
#' - `"transformed"`, `"imputed"`, or `"scaled"`.
#'
#' They are recorded with the layer, and the functions that depend on them
#' then refuse, warn or adapt as their own help pages say. For example,
#' after `"transformed"`, a log transformation by [transformValues()] stops
#' unless `allowInvalidOrder = TRUE`. After `"normalized"`,
#' [normalizeSamples()] warns that the layer is already normalized and
#' runs. After `"driftCorrected"`, [combineIonModes()] keeps run columns
#' that differ between the ion modes (one per mode), whereas for raw values
#' it stops.
#' @param sheet The sheet of an Excel file, by name or number. Required when
#'     the workbook has more than one sheet; no cell of any other sheet is
#'     read.
#' @param range Optional rectangle in A1 notation (`"B6:K15"`), for Excel
#'     and text files alike: the table is exactly that rectangle, from its
#'     first header row (a title above stays outside) to its last body row
#'     and last column. A merged heading whose first cell lies left of the
#'     range still names the columns of the range that it spans. An Excel
#'     error cell that cannot be placed stops the import also outside
#'     `range`: the whole sheet is checked, because the reader cannot tell
#'     whether such a cell lies inside it.
#' @param headerRows Number of header rows at the top of the table (`1` by
#'     default; exactly one for `"rows"` and `"long"`).
#' @param sep Optional character string: the one character that separates
#'     the fields of a text file, e.g. `";"`, `","`, `"\t"` or `"|"`.
#'     Without it, a `.csv` file is read with commas and a `.tsv` or `.txt`
#'     file with tabs. A file that a spreadsheet program on a system with
#'     decimal commas saves as "CSV" has semicolons between its fields:
#'     read it with `sep = ";"` and `decimal = ","`, and often
#'     `encoding = "windows-1252"`. For text files only.
#' @param encoding Character string: the encoding of a text file, `"UTF-8"`
#'     by default (a byte-order mark is accepted). Never guessed: a file
#'     saved by Excel on Windows as "CSV" is usually `"windows-1252"`; other
#'     examples are `"latin1"` and `"UTF-16LE"` (`iconvlist()` lists them).
#'     For text files only.
#' @param quote Character string: `"\""` (default), a field may be enclosed
#'     in double quotes; or `""`, the file uses no quoting and a double quote
#'     is an ordinary character. For text files only.
#' @param featureId (`"columns"`) The column(s) that identify a metabolite;
#'     the cells of several columns are joined by `"|"`. Kept in `rowData`.
#' @param annotation (`"columns"`, `"long"`) Columns that describe the
#'     metabolites, kept in `rowData`. In a long table each must be constant
#'     within a metabolite.
#' @param sampleIdRow (`"columns"`) The header row that holds the sample
#'     IDs over the value columns; the last header row by default.
#' @param sampleInfoRows (`"columns"`) Named vector of header-row numbers:
#'     the cells of these rows over the value columns become columns of
#'     `colData` under the names given, e.g. `c(group = 2)`.
#' @param sampleId (`"rows"`) The column that holds the sample IDs.
#' @param sampleInfo (`"rows"`, `"long"`) Columns that describe the samples,
#'     kept in `colData`. In a long table each must be constant within a
#'     sample.
#' @param values (`"columns"`, `"rows"`) The value columns. Their
#'     identifiers are the sample IDs (`"columns"`, from `sampleIdRow`) or
#'     their built names (`"rows"`: the metabolites). A named element names
#'     one column and gives it that identifier instead
#'     (`values = list(8:17, Blank = 7)`). In `"columns"` layout, a text
#'     element may also be a column's sample ID. The columns of the object
#'     keep the order of the file, whatever the order in `values`.
#' @param drop Columns to leave out.
#' @param long (`"long"`) The three columns of a long table:
#'     `c(feature = <column>, sample = <column>, value = <column>)`. A pair
#'     of metabolite and sample may occur once; a pair that does not occur
#'     is a missing value. Metabolites and samples keep the order in which
#'     they first appear.
#' @param sampleData Optional `data.frame` of further sample information, one
#'     row per sample, whose columns are added to `colData`. Follows the same
#'     accepted table types, `sampleId` key-matching, and row-name rules as
#'     `readMzmine()` (see `sampleData` in `?readMzmine`).
#' @param qcLabel,roleLabels Optional declarations of sample roles, as in
#'     `readMetaboanalyst()`: `roleLabels` names labels of the file and gives
#'     their sample types (`qcLabel = "QC"` is short for
#'     `roleLabels = c(QC = "pooledQC")`). They are looked up in the sample
#'     information named `sampleType`, or else in the one named `group`. A
#'     `sampleType` column must hold declared labels or MastroLab's own
#'     sample types.
#' @param decimal Character string: the decimal mark, `"."` (default) or
#'     `","`, of the value cells and of numeric annotation and sample
#'     information.
#' @param scale Character string declaring the value scale: `"linear"`
#'     (assumed, with a message, when not given), `"log"` or `"logRatio"`.
#' @param platform Optional character string (`"LC-MS"`, `"GC-MS"`,
#'     `"NMR"`).
#' @inheritParams readMetaboanalyst
#' @inheritParams mastroParams
#'
#' @return A validated `MastroExperiment` with values in `"raw"`, cell
#'     statuses in `valueStatus(x)`, and annotations in `rowData(x)`. Sample
#'     metadata are stored in `colData(x)`, and the file, sheet, range,
#'     layout, and declarations in `provenance()`.
#'
#' @section What it needs:
#' A table with one header row or more (`"columns"`) or exactly one
#' (`"rows"`, `"long"`), unique identifiers, and a declaration of every
#' column. Excel files need the package readxl (or save the sheet as CSV).
#'
#' @family import
#' @seealso `readMetaboanalyst()`, `readMzmine()`, `readMsdial()`,
#'     `valueStatus()`, and `vignette("import-and-qc", package =
#'     "MastroLab")`.
#' @export
#' @examples
#' ## An invented table with one row per metabolite, two header rows (sample
#' ## IDs, group labels) and texts for values that were not measured.
#' tokFile <- system.file("extdata", "T1_nondetect_tokens.csv",
#'     package = "MastroLab")
#' x <- readTable(
#'     tokFile, samplesIn = "columns", steps = character(),
#'     headerRows = 2, sampleIdRow = 1, sampleInfoRows = c(group = 2),
#'     featureId = 1, values = 2:9, qcLabel = "QC",
#'     tokens = c(
#'         "N/A" = "missing", "---" = "missing", "TAG" = "missing",
#'         "-1" = "missing", "#N/A" = "notDetected", "ND" = "notDetected",
#'         "n.d." = "notDetected", "No Peak" = "notDetected",
#'         "N/F" = "notDetected", "<LOD" = "belowLOD", "< LOD" = "belowLOD",
#'         "<LLOQ" = "belowLOQ", "BLQ" = "belowLOQ", ">ULOQ" = "aboveLOQ"
#'     ),
#'     missingAs = "zero", decimal = ","
#' )
#' table(valueStatus(x))
#'
#' ## An invented workbook: the first of several tables on the sheet "Data".
#' if (requireNamespace("readxl", quietly = TRUE)) {
#'     xlFile <- system.file("extdata", "L8_facility_like.xlsx",
#'         package = "MastroLab")
#'     y <- readTable(
#'         xlFile, samplesIn = "columns", steps = character(),
#'         sheet = "Data", range = "B6:K15", headerRows = 2,
#'         sampleIdRow = 2, sampleInfoRows = c(name = 1),
#'         featureId = "Compound",
#'         annotation = c("RT from", "RT to", "RT", "Mass [Da]"),
#'         values = 6:10, missingAs = "zero"
#'     )
#'     y$name
#' }
readTable <- function(
    file, samplesIn, steps,
    sheet = NULL, range = NULL, headerRows = 1L, sep = NULL,
    encoding = "UTF-8", quote = "\"",
    featureId = NULL, annotation = NULL, sampleIdRow = NULL,
    sampleInfoRows = NULL, sampleId = NULL, sampleInfo = NULL,
    values = NULL, drop = NULL, long = NULL,
    sampleData = NULL, qcLabel = NULL, roleLabels = NULL,
    tokens = NULL, missingAs = NULL, decimal = ".",
    scale = "linear", logBase = NULL, ionMode = NULL, platform = NULL,
    verbose = TRUE
) {
    if (missing(file)) {
        .mastroAbort(c(
            "{.arg file} is required: the path to the table.",
            "i" = "A .csv, .tsv or .txt file, or an .xlsx or .xlsm workbook."
        ))
    }
    if (missing(samplesIn)) {
        .abortNoLayout()
    }
    if (missing(steps)) {
        .abortNoSteps()
    }
    scaleGiven <- !missing(scale)
    a <- as.list(environment())
    .checkTableArgs(a)
    src <- .readTableSource(file, sheet, encoding, quote, sep)
    tab <- .locateTable(src, range, headerRows)
    parts <- .tableParts(tab, a)
    colData <- .tableSampleData(
        parts$colData, sampleData, qcLabel, roleLabels, verbose
    )
    decided <- .decideTableCells(parts$cells, tab, a)
    .informAssumedState(scaleGiven, TRUE, "readTable", verbose)
    obj <- .buildMastroExperiment(
        assays = list(raw = decided$values), rowData = parts$rowData,
        colData = colData, scale = scale, logBase = logBase, steps = steps,
        missingAs = decided$missingAs, platform = platform,
        ionMode = ionMode, verbose = FALSE, status = decided$status
    )
    .announceUnknownLogBase(scale, logBase, "raw", verbose)
    obj <- .keepColumnNames(obj, parts$rowData, colData)
    obj <- .recordTableSource(obj, src, tab, a, parts$renamed)
    .informTableRead(obj, src, tab, parts, decided$counts, a)
    obj
}
