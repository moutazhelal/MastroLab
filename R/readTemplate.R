#' @include readTable.R
NULL

## The one-call reader of the template workbook
## (inst/extdata/template_two_sheets.xlsx). The template's own sheet and
## column names say what each part is, so `readTemplate()` declares the
## layout from them and makes one call to `readTable()`; every check of cells
## is the reader's. A workbook that deviates from the template stops: nothing
## is guessed.

.templateCall <- paste0(
    "system.file(\"extdata\", \"template_two_sheets.xlsx\", ",
    "package = \"MastroLab\")"
)

## The line under every stop of `readTemplate()`.
.templateNamed <- function() {
    c("i" = "The template: {.code {(.templateCall)}}. Its rules: the article
            \"Which shape is my table?\".")
}

## Texts as a message shows them (`.showText()`), at most `most` of them.
.templateList <- function(shown, most = 10L) {
    out <- paste(utils::head(shown, most), collapse = ", ")
    if (length(shown) > most) {
        out <- sprintf("%s and %d more", out, length(shown) - most)
    }
    out
}

## The lines under a stop of the general reader: on text in value cells,
## where such texts are declared; on any other stop, one neutral line.
.templateReaderLines <- function(e) {
    said <- gsub("\\s+", " ", conditionMessage(e))
    if (grepl(
        "hold text that is not a number and is not declared", said,
        fixed = TRUE
    )) {
        return(c(
            "i" = "{.fn readTemplate} declares nothing beyond the template.
                If this workbook differs from it, for example with texts
                in its value cells, it is read with {.fn readTable}, which
                declares such texts with {.arg tokens}.",
            .templateNamed()
        ))
    }
    c("i" = "This workbook does not follow the template
            ({.code {(.templateCall)}}); the article \"Which shape is my
            table?\" shows the template and how {.fn readTable} reads other
            tables.")
}

## A stop of the general reader under `readTemplate()`: its message as it
## is, then the lines of `.templateReaderLines()`.
.withTemplateReader <- function(expr) {
    tryCatch(expr, mastro_error_input = function(e) {
        .mastroAbort(c(
            .cliEscape(unname(e$message)),
            .cliEscape(e$body),
            .templateReaderLines(e)
        ))
    })
}

## `readTemplate()` has no `scale`: values declared transformed (the one
## state of `readTable()`'s `steps` that the package's methods record with a
## non-linear scale: log, power, normal scores) would be recorded as
## linear.
.checkTemplateSteps <- function(steps) {
    if (!is.character(steps) || !"transformed" %in% steps) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "{.fn readTemplate} has no {.arg scale}, and {.arg steps} declares
        transformed values ({.val transformed}).",
        "x" = "Read here, they would be recorded on the linear scale.",
        "i" = "A table of transformed values is read with {.fn readTable},
            where its scale is declared, e.g. {.code scale = \"log\"}.",
        .templateNamed()
    ))
}

## An existing `.xlsx` file, and readxl to read it.
.checkTemplateFile <- function(file) {
    exists <- is.character(file) && length(file) == 1L && !is.na(file) &&
        file.exists(file)
    if (!exists) {
        .mastroAbort("File {.path {file}} does not exist.")
    }
    if (!identical(tolower(tools::file_ext(file)), "xlsx")) {
        .mastroAbort(c(
            "{.path {basename(file)}} is not an .xlsx workbook.",
            "x" = "The template is one .xlsx workbook with two sheets,
                {.val values} and {.val samples}.",
            "i" = "Save the workbook as .xlsx in your spreadsheet program. A
                table in another file is read with {.fn readTable}.",
            .templateNamed()
        ))
    }
    if (!.hasReadxl()) {
        .abortNoReadxl(file)
    }
}

.checkTemplateSheets <- function(file) {
    sheets <- .withReadxl(.excelSheetNames(file), file)
    lacking <- setdiff(c("values", "samples"), sheets)
    if (length(lacking) > 0L) {
        .mastroAbort(c(
            "The workbook {.path {basename(file)}} has no sheet
            {(.joinQuoted(lacking))}; its sheets are
            {(.joinQuoted(sheets))}.",
            "x" = "The template has two sheets: {.val values}, one row per
                metabolite and one column per sample, and {.val samples},
                one row per sample.",
            "i" = "Name the sheets as in the template. A workbook of another
                shape is read with {.fn readTable}.",
            .templateNamed()
        ))
    }
}

## The header line of the stops on a missing column.
.templateHeaderLine <- function() {
    c("i" = "The header is the first row of the sheet, with nothing above it:
            no title, no note.")
}

## Excel error cells in `grid`, ordered by row then column, each with its A1
## reference and error code.
.templateSampleErrorList <- function(grid) {
    hit <- which(grid$error, arr.ind = TRUE)
    hit <- hit[order(hit[, 1L], hit[, 2L]), , drop = FALSE]
    refs <- paste0(.columnLetters(hit[, 2L]), hit[, 1L])
    .templateList(sprintf("%s (%s)", refs, .showText(grid$text[hit])))
}

## Any Excel error value (`t="e"`, such as `#N/A` or `#DIV/0!`) in the sheet
## "samples" stops here (the template rules; readTable() keeps an
## error cell in a sample or annotation column as text). Checked before any
## column-specific check, so an error cell in `sampleId`, `sampleType`,
## `batch` or `injectionOrder` is never reported as an empty cell.
.checkTemplateSampleErrors <- function(grid) {
    if (is.null(grid$error) || !any(grid$error)) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "{(sum(grid$error))} cell(s) of the sheet {.val samples} hold an Excel
        error value: {(.templateSampleErrorList(grid))}.",
        "x" = "In the template, no cell of the sheet {.val samples} may hold
            an Excel error value (such as {.val #N/A} or {.val #DIV/0!}).",
        "i" = "Correct or clear these cells in the sheet {.val samples}. A
            table that keeps an Excel error code as text in a sample
            column is read with {.fn readTable}.",
        .templateNamed()
    ))
}

## Any merged cells in the sheet "samples" stop: Excel keeps a merged range's
## value only in its top-left cell, so the other cells would be read as empty.
.checkTemplateSampleMerges <- function(merges) {
    if (is.null(merges) || nrow(merges) == 0L) {
        return(invisible(NULL))
    }
    merges <- merges[
        order(merges$r1, merges$c1, merges$r2, merges$c2), , drop = FALSE
    ]
    .mastroAbort(c(
        "The sheet {.val samples} has merged cells:
        {(.templateList(.showText(merges$ref)))}.",
        "x" = "In the template, no cells of the sheet {.val samples} are
            merged: only the top-left cell of a merged range holds a
            value, so the other cells would be read as missing.",
        "i" = "Unmerge these cells in the sheet {.val samples} and write the
            value in each row.",
        .templateNamed()
    ))
}

## Sheet column numbers for the columns read by readxl (NULL when the
## non-empty column span of the grid does not match `nCols`).
.templateSampleCols <- function(grid, nCols) {
    used <- which(colSums(!.emptyCells(grid)) > 0L)
    if (length(used) == 0L) {
        return(NULL)
    }
    cols <- seq.int(min(used), max(used))
    if (length(cols) == nCols) cols else NULL
}

.templateSampleDupList <- function(heads, dups, sheetCols) {
    shown <- vapply(dups, function(h) {
        pos <- which(heads == h)
        places <- if (is.null(sheetCols)) {
            paste("positions", paste(pos, collapse = ", "))
        } else {
            paste("columns", paste(
                .columnLetters(sheetCols[pos]), collapse = ", "
            ))
        }
        sprintf("%s (%s)", .showText(h), places)
    }, character(1), USE.NAMES = FALSE)
    .templateOrderList(shown)
}

## Repeated non-empty headings in the sheet "samples" stop and name each
## repeated heading with its columns. Empty headings are checked afterwards,
## after missing required columns (a title row above the header leaves empty
## headings beside the title).
.checkTemplateSampleDupHeads <- function(heads, sheetCols) {
    nonEmpty <- heads[nzchar(heads)]
    dups <- unique(nonEmpty[duplicated(nonEmpty)])
    if (length(dups) == 0L) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "The sheet {.val samples} has repeated column heading(s):
        {(.templateSampleDupList(heads, dups, sheetCols))}.",
        "x" = "In the template, every column of the sheet {.val samples} has
            a heading of its own; headings are never renamed to make them
            unique.",
        "i" = "Give each column of the sheet {.val samples} its own heading,
            or remove the duplicate column.",
        .templateNamed()
    ))
}

.templateSampleEmptyPlaces <- function(k, sheetCols) {
    places <- if (is.null(sheetCols)) {
        sprintf("position %d", k)
    } else {
        sprintf("position %d (column %s)", k, .columnLetters(sheetCols[k]))
    }
    .templateList(places)
}

## A column of "samples" without a heading stops instead of being renamed by
## readxl (checked after missing `sampleId`/`sampleType`, so a title row above
## the header still points to row 1).
.checkTemplateSampleEmptyHeads <- function(heads, sheetCols) {
    k <- which(!nzchar(heads))
    if (length(k) == 0L) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "{length(k)} column(s) of the sheet {.val samples} have no heading:
        {(.templateSampleEmptyPlaces(k, sheetCols))}.",
        "x" = "In the template, every column of the sheet {.val samples} has
            a heading of its own.",
        "i" = "Write a heading over each such column, or delete the column if
            it holds nothing you need.",
        .templateNamed()
    ))
}

## The sheet "samples" as the article "Which shape is my table?" reads it,
## after checking its XML structure for Excel error cells (`t="e"`) and merged
## cells, and without silently renaming repeated or empty column headings
## (`.name_repair = "minimal"`).
.readTemplateSamples <- function(file) {
    src <- .withTemplateReader(.readTableSource(file, "samples"))
    .checkTemplateSampleErrors(src$grid)
    .checkTemplateSampleMerges(src$merges)
    samples <- .withReadxl(
        readxl::read_excel(file, sheet = "samples", .name_repair = "minimal"),
        file, "samples"
    )
    sheetCols <- .templateSampleCols(src$grid, ncol(samples))
    .checkTemplateSampleDupHeads(names(samples), sheetCols)
    lacking <- setdiff(c("sampleId", "sampleType"), colnames(samples))
    if (length(lacking) > 0L) {
        .mastroAbort(c(
            "The sheet {.val samples} has no column {(.joinQuoted(lacking))};
            its headings are {(.templateList(.showText(names(samples))))}.",
            "x" = "In the template, the sheet {.val samples} has the columns
                {.val sampleId} (the sample IDs, as they head the value
                columns) and {.val sampleType} (the role of each sample).",
            "i" = "Keep the headings of the sheet {.val samples} as they are in
                the template.",
            .templateHeaderLine(),
            .templateNamed()
        ))
    }
    .checkTemplateSampleEmptyHeads(names(samples), sheetCols)
    .checkTemplateIds(.keyText(samples$sampleId))
    .checkTemplateTypes(samples)
    .checkTemplateOrder(file, samples)
    samples
}

## What is wrong with one cell of `injectionOrder`, read with its own type
## in the workbook (readxl's `col_types = "list"`); NA when it holds a
## positive whole number. A number typed as text is a text.
.orderCellFault <- function(el) {
    if (is.null(el) || (length(el) == 1L && is.na(el))) {
        return("an empty cell")
    }
    if (is.character(el)) {
        return(paste("the text", .showText(el)))
    }
    if (!is.numeric(el)) {
        return(paste(format(el), "(not a number)"))
    }
    if (el <= 0) {
        return(paste0(.numberAsText(el), ", zero or negative"))
    }
    if (el != round(el)) {
        return(paste0(.numberAsText(el), ", a decimal"))
    }
    NA_character_
}

## The cells of `injectionOrder` that do not hold a positive whole number,
## each with its row, its sample and what is wrong with it.
.templateOrderCells <- function(cells, ids) {
    fault <- vapply(cells, .orderCellFault, character(1))
    k <- which(!is.na(fault))
    sprintf("row %d (sample %s): %s", k + 1L, .showText(ids[k]), fault[k])
}

## At most ten of them, joined by semicolons.
.templateOrderList <- function(found) {
    out <- paste(utils::head(found, 10L), collapse = "; ")
    if (length(found) > 10L) {
        out <- sprintf("%s; and %d more", out, length(found) - 10L)
    }
    out
}

## When the column `injectionOrder` is there, every sample's cell holds a
## positive whole number, typed as a number; anything else stops here,
## before any object is built. The cells are read with their own types:
## readxl reads a whole column as text when one cell is text. They are
## taken from the place of the column read as `injectionOrder`: this read
## trims neither the cells nor the headings ("injectionOrder ").
.checkTemplateOrder <- function(file, samples) {
    k <- match("injectionOrder", names(samples))
    if (is.na(k)) {
        return(invisible(NULL))
    }
    cells <- .withReadxl(readxl::read_excel(
        file, sheet = "samples", col_types = "list", trim_ws = FALSE,
        .name_repair = "minimal"
    ), file, "samples")[[k]]
    found <- .templateOrderCells(cells, .keyText(samples$sampleId))
    if (length(found) == 0L) {
        return(invisible(NULL))
    }
    texts <- any(vapply(cells, is.character, logical(1)))
    .mastroAbort(c(
        "{length(found)} cell(s) of the column {.val injectionOrder} of the
        sheet {.val samples} do not hold a positive whole number:
        {(.templateOrderList(found))}.",
        "x" = "The injection order is the place of each sample in its run: a
            positive whole number, typed as a number, for every sample.",
        if (texts) {
            c("i" = "A number typed as text (after an apostrophe, or in a cell
                    formatted as text) is a text here: convert the column to
                    numbers in your spreadsheet program.")
        },
        "i" = "Write a positive whole number in each of these cells, or leave
            the column out of the sheet if the injection order is not
            known.",
        .templateNamed()
    ))
}

## The arguments, checked before the workbook is opened, with the checks of
## `readTable()` where they can be called, so that a stop on an argument
## never gets the line about the workbook.
.checkTemplateArgs <- function(steps, ionMode, platform) {
    .checkTableSteps(steps)
    .checkTemplateSteps(steps)
    oneMode <- is.character(ionMode) && length(ionMode) == 1L
    if (!is.null(ionMode) && !(oneMode && ionMode %in% .validIonModes)) {
        .mastroAbort(
            "{.arg ionMode} must be {.val positive} or {.val negative}, or
            NULL."
        )
    }
    .checkConstructorArgs("linear", platform)
}

## Every row of "samples" has a sample ID of its own.
.checkTemplateIds <- function(ids) {
    empty <- is.na(ids) | !nzchar(trimws(ids))
    if (any(empty)) {
        .mastroAbort(c(
            "{sum(empty)} row(s) of the sheet {.val samples} have no sample
            ID: an empty cell in the column {.val sampleId}, in row(s)
            {(paste(which(empty) + 1L, collapse = \", \"))} of the table (its
            header row is row 1).",
            "x" = "Each row of the sheet {.val samples} describes one sample,
                named by its sample ID.",
            "i" = "Write the sample ID in each of these rows, or delete the
                rows that describe no sample.",
            .templateNamed()
        ))
    }
    dups <- unique(ids[duplicated(ids)])
    if (length(dups) > 0L) {
        .mastroAbort(c(
            "Sample ID(s) occur more than once in the column {.val sampleId}
            of the sheet {.val samples}: {(.templateList(.showText(dups)))}.",
            "x" = "Each sample has one row in {.val samples}, and its sample
                ID heads one column of {.val values}.",
            "i" = "Give each sample one row, with a sample ID of its own.",
            .templateNamed()
        ))
    }
}

## The entries `bad` of `sampleType` as a message shows them, each with the
## ID of its sample: `"QC" ("QC01")`, `an empty cell ("S02")`.
.templateTypesFound <- function(samples, bad) {
    types <- as.character(samples$sampleType)[bad]
    entry <- ifelse(is.na(types), "an empty cell", .showText(types))
    sprintf("%s (%s)", entry, .showText(.keyText(samples$sampleId[bad])))
}

## Every entry of `sampleType` is a sample type of the package; the empty
## cells are listed with the others.
.checkTemplateTypes <- function(samples) {
    types <- as.character(samples$sampleType)
    bad <- is.na(types) | !types %in% .validSampleTypes
    if (!any(bad)) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "Entries of the column {.val sampleType} of the sheet {.val samples}
        are not sample types of MastroLab (sample IDs in brackets):
        {(.templateList(.templateTypesFound(samples, bad)))}.",
        "x" = "The template takes the sample types of MastroLab:
            {.val {(.validSampleTypes)}}.",
        "i" = "Write one of them for each sample. A table that names the roles
            otherwise (for example {.val QC}) is read with {.fn readTable},
            which declares such labels with {.arg roleLabels}.",
        .templateNamed()
    ))
}

## A column without a heading (a stray cell beside the table makes one) is
## named by its position in the table and its column in the sheet.
.unheadedPlaces <- function(tab) {
    k <- which(!nzchar(tab$names))
    paste(sprintf(
        "position %d (column %s)", k, .columnLetters(tab$columns[k])
    ), collapse = ", ")
}

.abortTemplateNoHeading <- function(tab) {
    .mastroAbort(c(
        "{sum(!nzchar(tab$names))} column(s) of the sheet {.val values} have
        no heading: {(.unheadedPlaces(tab))}.",
        "x" = "In the template every column of {.val values} is headed: by
            {.val metabolite}, by a sample ID, or by the name of what the
            column says about the metabolites.",
        "i" = "Write a heading over each such column, or delete the column if
            it holds nothing you need.",
        .templateNamed()
    ))
}

.abortTemplateNoMetabolite <- function(heads) {
    .mastroAbort(c(
        "The sheet {.val values} has no column {.val metabolite}; its
        headings are {(.templateList(.showText(heads)))}.",
        "x" = "In the template, the column headed {.val metabolite} names the
            metabolites, one per row.",
        "i" = "Head the column of metabolite names {.val metabolite}.",
        .templateHeaderLine(),
        .templateNamed()
    ))
}

.abortTemplateNoSample <- function(heads, ids) {
    .mastroAbort(c(
        "No column of the sheet {.val values} is headed by a sample ID of the
        sheet {.val samples}.",
        "x" = "Headings of {.val values}: {(.templateList(.showText(heads)))}.
            Sample IDs of {.val samples}:
            {(.templateList(.showText(ids)))}.",
        "i" = "Head the column of each sample with its sample ID, written
            exactly as in the column {.val sampleId}.",
        .templateNamed()
    ))
}

## The two sheets must agree: a sample of "samples" without a column of
## values stops (with `values` given by hand, `readTable()` would name the
## argument instead).
.abortTemplateUnmatched <- function(ids) {
    .mastroAbort(c(
        "{length(ids)} sample ID(s) of the sheet {.val samples} head no
        column of the sheet {.val values}:
        {(.templateList(.showText(ids)))}.",
        "x" = "In the template the two sheets agree: each sample of
            {.val samples} has its column in {.val values}, headed by its
            sample ID.",
        "i" = "Add the column of each of these samples to {.val values}, or
            delete its row from {.val samples}.",
        .templateNamed()
    ))
}

## TRUE when a filled cell of the column `k` of the table is a number, by
## the reader's rule for annotation (`.infoValues()`): a cell that holds a
## number, or a text that is a plain number and no code with a leading zero
## (007).
.templateHasNumber <- function(tab, k) {
    num <- .numberCells(tab$grid, tab$bodyRows, tab$columns[k])
    txt <- as.vector(.cellTextMatrix(tab$grid, tab$bodyRows, tab$columns[k]))
    fromText <- is.na(num) & !is.na(txt) & txt != "NA"
    parsed <- .parseNumberText(txt[fromText])
    parsed[grepl("^[+-]?0[0-9]", txt[fromText])] <- NA_real_
    any(!is.na(num)) || any(!is.na(parsed))
}

## A column with numbers that no sample ID heads is a sample left out of
## "samples" or a numeric annotation (a mass): not guessed. In the template
## a column that describes the metabolites holds text.
.abortTemplateNumeric <- function(cols) {
    .mastroAbort(c(
        "{length(cols)} column(s) of the sheet {.val values} hold numbers and
        are not headed by a sample ID of the sheet {.val samples}:
        {(.templateList(.showText(cols)))}.",
        "x" = "Such a column is either a sample without its row in
            {.val samples}, or a column that describes the metabolites with
            numbers, such as a mass. {.fn readTemplate} does not guess
            which.",
        "i" = "If it is a sample, add its row to the sheet {.val samples}.",
        "i" = "In the template a column that describes the metabolites holds
            text. A table that describes them with numbers is read with
            {.fn readTable}, which declares such columns in
            {.arg annotation}.",
        .templateNamed()
    ))
}

## The headings of the sheet "values" as the reader builds them, checked
## against the sample IDs; returns the annotation: every column that is
## neither `metabolite` nor a sample ID. The column `metabolite` is looked
## for first (a title above the header makes the title the header). The
## sheet is read here by the reader's own functions, and again by the one
## call of `readTable()`.
.templateAnnotation <- function(file, ids) {
    tab <- .withTemplateReader(
        .locateTable(.readTableSource(file, "values"), NULL, 1L)
    )
    heads <- tab$names
    if (!"metabolite" %in% heads) {
        .abortTemplateNoMetabolite(heads)
    }
    if (!all(nzchar(heads))) {
        .abortTemplateNoHeading(tab)
    }
    isSample <- heads %in% ids
    if (!any(isSample)) {
        .abortTemplateNoSample(heads, ids)
    }
    lacking <- setdiff(ids, heads)
    if (length(lacking) > 0L) {
        .abortTemplateUnmatched(lacking)
    }
    other <- which(!isSample & heads != "metabolite")
    numeric <- vapply(other, .templateHasNumber, logical(1), tab = tab)
    if (any(numeric)) {
        .abortTemplateNumeric(heads[other[numeric]])
    }
    heads[other]
}

#' Read the template workbook in one call
#'
#' Reads a workbook in the shape of the template that comes with MastroLab
#' (`system.file("extdata", "template_two_sheets.xlsx", package =
#' "MastroLab")`) and returns a `MastroExperiment`. The template's own sheet
#' and column names say what each part is, so the file and `steps` are all
#' it needs. A workbook that deviates from the template stops, with a
#' message that says what was found, what the template asks for and what to
#' do: nothing is guessed.
#'
#' @details
#' The template is one `.xlsx` workbook with two sheets.
#' - `values`: one header row, the first row of the sheet, and one row per
#'   metabolite. The column `metabolite` names the metabolite. Each sample
#'   has one column, headed by its sample ID. Every other column describes
#'   the metabolites in text and is kept in `rowData()`, whatever its name.
#'   A value cell holds a number above zero or is empty; an empty cell is a
#'   missing value.
#' - `samples`: one header row and one row per sample. The column
#'   `sampleId` holds exactly the headings of the value columns; the column
#'   `sampleType` gives each sample one of MastroLab's sample types:
#'   `"study"`, `"pooledQC"`, `"processBlank"`, `"solventBlank"`,
#'   `"dilutionQC"` or `"reference"`. The columns
#'   `group`, `batch`, and `injectionOrder` (when present) and any further
#'   columns are kept in `colData()`. When present, `injectionOrder` holds a
#'   positive whole number for every sample.
#'
#' What it does: it reads the sheet `samples` with readxl, checks the
#' template, and makes one call of [readTable()]. That call is
#' `readTable(file, sheet = "values", samplesIn = "columns", featureId =
#' "metabolite", annotation = <every other column>, values = <the sample IDs>,
#' sampleData = <the sheet samples>, steps = steps, ionMode = ionMode,
#' platform = platform, verbose = verbose)`.
#' The checks of the cells, the notes and the import record are
#' `readTable()`'s: the returned object is identical to that `readTable()`
#' call.
#' The sheet `values` is read twice, once to learn its headings and once by
#' `readTable()`. The rows of the sheet `samples` are matched to the value
#' columns by `sampleId`, never by their position. A number in `sampleId`
#' is written as a person writes it (100000, 12, and as R writes it from
#' 10^15 on). The column `sampleId` is not kept in `colData()`: the sample
#' IDs are the names of the samples (`colnames(x)`).
#'
#' What stops.
#' - Before opening the workbook: missing `steps`, a name `readTable()` does
#'   not accept, values declared `"transformed"` (because `readTemplate()` has
#'   no `scale`), or an unknown `ionMode` or `platform`.
#' - File and sheets: a file that is not an `.xlsx` workbook, or a workbook
#'   missing the `values` or `samples` sheet.
#' - Error cells in `samples`: any Excel error value (such as `#N/A` or
#'   `#DIV/0!`) in `samples`. Under the template rules, `readTemplate()` stops
#'   on error cells in `samples`, whereas [readTable()] keeps them in sample or
#'   annotation columns as code text.
#' - Structure of `samples`: merged cells anywhere in `samples`, repeated or
#'   empty column headings, or XML markup or an unreadable sheet structure
#'   as in [readTable()].
#' - Required columns and keys: no `metabolite`, `sampleId`, or `sampleType`
#'   column (including when a title stands above the header), empty or
#'   repeated sample IDs, or an invalid `sampleType` entry.
#' - Invalid `injectionOrder`: any cell that is not a positive whole number
#'   (empty, text, zero, negative, decimal, date, or logical such as `TRUE`,
#'   which the stop shows with "(not a number)").
#' - Structure of `values`: a column without a heading, no value column
#'   headed by a sample ID, or a sample in `samples` missing its column in
#'   `values` (the two sheets must agree).
#' - Numeric extra columns in `values`: a column not headed by a sample ID
#'   that holds a number in any cell (a sample missing from `samples`, or
#'   numeric metabolite metadata such as a mass; neither is guessed).
#'
#' A text in a value cell, a zero or
#' a negative value stops by the rules of `readTable()`, and so does
#' anything else that `readTable()` stops on. Read such tables with
#' [readTable()], which declares what the template leaves out. Use `scale`
#' for transformed values, `annotation` for numeric annotation, `tokens` for
#' texts in value cells, and `missingAs` for zeros. Use `roleLabels` for
#' other labels of the sample types. The website article
#' `r .articleLink("which-table-shape", "Which shape is my table?")` shows the
#' template and the rules for filling it.
#'
#' @param file Path to the `.xlsx` workbook.
#' @param steps Character vector, required: `character()` when the values
#'     are raw, otherwise the processing already applied before export, by the
#'     names `readTable()` accepts: `"driftCorrected"`, `"batchCorrected"`,
#'     `"normalized"`, `"imputed"`, `"scaled"`. Values
#'     declared `"transformed"` stop: `readTemplate()` has no `scale`, and
#'     such a table is read with [readTable()], where the scale is declared.
#' @inheritParams readTable
#'
#' @return A validated `MastroExperiment`, as [readTable()] returns it. It
#'     holds the values in `"raw"`, cell statuses in `valueStatus(x)`, and
#'     metabolite descriptions in `rowData(x)`. The `samples` sheet goes to
#'     `colData(x)`, and the `readTable()` import record to `provenance()`.
#'
#' @section What it needs:
#' An `.xlsx` workbook in the shape of the template, and the package readxl
#' (`install.packages("readxl")`).
#'
#' @family import
#' @seealso [readTable()] for tables in any other shape.
#' @export
#' @examples
#' if (requireNamespace("readxl", quietly = TRUE)) {
#'     template <- system.file("extdata", "template_two_sheets.xlsx",
#'         package = "MastroLab")
#'     x <- readTemplate(template, steps = character())
#'     table(x$sampleType)
#' }
readTemplate <- function(
    file, steps, ionMode = NULL, platform = NULL, verbose = TRUE
) {
    if (missing(steps)) {
        .abortNoSteps()
    }
    .checkTemplateArgs(steps, ionMode, platform)
    .checkTemplateFile(file)
    .checkTemplateSheets(file)
    samples <- .readTemplateSamples(file)
    ids <- .keyText(samples$sampleId)
    annotation <- .templateAnnotation(file, ids)
    .withTemplateReader(readTable(
        file, sheet = "values", samplesIn = "columns",
        featureId = "metabolite",
        annotation = if (length(annotation) > 0L) annotation,
        values = ids, sampleData = samples, steps = steps,
        ionMode = ionMode, platform = platform, verbose = verbose
    ))
}
