#' @include readMzmine.R
NULL

## Reader for MS-DIAL alignment result exports (tab- or comma-delimited),
## recording any upstream normalization or drift correction declared by the
## user so steps are never applied twice.
##
## Supported layout (MS-DIAL 5 "alignment result" export, e.g. Height / Area /
## Normalized matrices; Tsugawa et al. 2020, doi:10.1038/s41587-020-0531-2):
##   - sample-information rows first (Class, File type, Injection order,
##     Batch ID). Each has its label in the column of the last
##     feature-information field and one value per column to its right. One of
##     them carries "Average" / "Stdev" above the per-class summary columns;
##   - then the column-name row (first row with a non-empty first cell);
##   - then one row per aligned feature.
## The sample block is located from those rows alone: the columns right of the
## label cell that are not marked Average / Stdev. Nothing is decided from a
## list of known feature-information column names, so extra feature columns
## in other MS-DIAL exports cannot be mistaken for samples.

.msdialSummaryMarks <- c("Average", "Stdev")

.readMsdialCells <- function(file, sep) {
    quoteChar <- if (identical(sep, ",")) "\"" else ""
    nFields <- utils::count.fields(
        file, sep = sep, quote = quoteChar, comment.char = "",
        blank.lines.skip = FALSE
    )
    raw <- utils::read.table(
        file, header = FALSE, sep = sep, quote = quoteChar,
        comment.char = "", colClasses = "character",
        na.strings = character(), fill = TRUE, blank.lines.skip = FALSE,
        col.names = paste0("V", seq_len(max(nFields, na.rm = TRUE))),
        check.names = FALSE, stringsAsFactors = FALSE
    )
    cells <- trimws(as.matrix(raw))
    cells[is.na(cells)] <- ""
    unname(cells)
}

.stopMsdialLayout <- function(file, problem) {
    .mastroAbort(c(
        "Can't locate the sample columns of {.path {file}}: {problem}",
        "i" = "Expected an MS-DIAL alignment result export: sample-information
            rows (Class, File type, Injection order, Batch ID) above the
            column names, with {.val Average} / {.val Stdev} marking the
            summary columns.",
        "x" = "MastroLab never guesses which columns are samples from their
            names or positions.",
        "i" = "Export the alignment result from MS-DIAL without editing its
            header rows, or build the object with
            {.code MastroExperiment(matrix, colData = ...)}."
    ))
}

## Finds the column-name row, the label column and the sample-information
## rows of an MS-DIAL export (see the layout at the top of this file).
.locateMsdialLayout <- function(cells, file) {
    nameRow <- which(nzchar(cells[, 1L]))[1L]
    if (is.na(nameRow) || nameRow == nrow(cells)) {
        .stopMsdialLayout(file, "no column-name row followed by feature rows.")
    }
    if (nameRow == 1L) {
        .stopMsdialLayout(
            file, "there are no sample-information rows above the column names."
        )
    }
    infoRows <- seq_len(nameRow - 1L)
    labelCols <- vapply(infoRows, function(i) {
        hit <- which(nzchar(cells[i, ]))
        if (length(hit) == 0L) NA_integer_ else hit[1L]
    }, integer(1))
    infoRows <- infoRows[!is.na(labelCols)]
    labelCol <- unique(labelCols[!is.na(labelCols)])
    if (length(labelCol) != 1L || labelCol >= ncol(cells)) {
        .stopMsdialLayout(
            file,
            "the sample-information rows do not start in one common column."
        )
    }
    list(nameRow = nameRow, infoRows = infoRows, labelCol = labelCol)
}

## Classifies every column right of the label cell as a sample or a summary
## column from the sample-information rows; stops when a column is neither.
.classifyMsdialColumns <- function(cells, layout, file) {
    cand <- seq.int(layout$labelCol + 1L, ncol(cells))
    cand <- cand[nzchar(cells[layout$nameRow, cand])]
    info <- cells[layout$infoRows, cand, drop = FALSE]
    isSummary <- MatrixGenerics::colAnys(
        matrix(info %in% .msdialSummaryMarks, nrow = nrow(info))
    )
    hasInfo <- MatrixGenerics::colAnys(
        matrix(nzchar(info) & info != "NA", nrow = nrow(info))
    )
    unknown <- cand[!isSummary & !hasInfo]
    if (length(unknown) > 0L) {
        shown <- .formatExamples(cells[layout$nameRow, unknown])
        .stopMsdialLayout(file, paste0(
            "column(s) ", shown, " have no sample information and no ",
            "Average / Stdev mark."
        ))
    }
    sampleCols <- cand[!isSummary]
    if (length(sampleCols) == 0L) {
        .stopMsdialLayout(file, "no sample columns right of the label cell.")
    }
    list(sampleCols = sampleCols, summaryCols = cand[isSummary])
}

## The file's own sample information, one column per sample-information row,
## under non-canonical names ("Injection order" -> msdialInjectionOrder). It
## is never mapped to sampleType / batch / injectionOrder: the user does that.
.extractMsdialSampleInfo <- function(cells, layout, sampleCols) {
    labels <- cells[layout$infoRows, layout$labelCol]
    words <- strsplit(labels, "[^[:alnum:]]+")
    colNames <- vapply(words, function(w) {
        w <- w[nzchar(w)]
        paste0(
            "msdial",
            paste0(
                toupper(substring(w, 1L, 1L)), substring(w, 2L), collapse = ""
            )
        )
    }, character(1))
    info <- as.data.frame(
        t(cells[layout$infoRows, sampleCols, drop = FALSE]),
        stringsAsFactors = FALSE
    )
    colnames(info) <- make.unique(colNames)
    for (j in seq_len(ncol(info))) {
        v <- as.character(info[[j]])
        v[v %in% c("NA", "")] <- NA_character_
        info[[j]] <- v
    }
    rownames(info) <- cells[layout$nameRow, sampleCols]
    info
}

.appendMsdialExtraCols <- function(
    rd, body, cNames, usedCols, ionMode, file, decimal = "."
) {
    extraIdx <- which(
        !cNames %in% usedCols & !is.na(cNames) & nzchar(trimws(cNames))
    )
    if (length(extraIdx) == 0L) {
        return(rd)
    }
    rawNames <- cNames[extraIdx]
    extraRaw <- as.data.frame(
        body[, extraIdx, drop = FALSE], stringsAsFactors = FALSE
    )
    colnames(extraRaw) <- paste0("V", seq_along(extraIdx))
    extraDf <- utils::type.convert(
        extraRaw, as.is = TRUE, na.strings = c("NA", ""), dec = decimal
    )
    keepPos <- which(vapply(
        seq_along(extraIdx),
        function(j) !all(is.na(extraDf[[j]])),
        logical(1)
    ))
    if (length(keepPos) == 0L) {
        return(rd)
    }
    nonEmpty <- rawNames[keepPos]
    baseNames <- unique(c(
        colnames(rd),
        if (!is.null(ionMode)) "ionMode",
        "excluded"
    ))
    sanitized <- make.names(nonEmpty)
    allocated <- make.unique(c(baseNames, sanitized), sep = "_")
    assigned <- allocated[seq.int(
        length(baseNames) + 1L, length(allocated)
    )]
    renamed <- assigned != sanitized
    if (any(renamed)) {
        pairs <- sprintf(
            "\"%s\" -> \"%s\"", nonEmpty[renamed], assigned[renamed]
        )
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "MS-DIAL annotation header(s) in \"%s\" collided",
                        "after name sanitization and were disambiguated: %s."
                    ),
                    basename(file), .formatExamples(pairs)
                )),
                "i" = paste(
                    "All distinct annotation columns were preserved without",
                    "overwriting."
                )
            ),
            class = "mastro_warning_input"
        )
    }
    for (i in seq_along(keepPos)) {
        rd[[assigned[i]]] <- extraDf[[keepPos[i]]]
    }
    rd
}

## The feature information. The m/z and retention-time columns are converted
## by `.textToNumericMatrix()`, using `"."` as the decimal mark by default or
## `","` when `decimal = ","` is declared. Remaining non-empty annotation
## columns are preserved in `rowData(x)` with disambiguated syntactic names.
.extractMsdialRowData <- function(
    body, cNames, ionMode, file, decimal = "."
) {
    .checkDecimalArg(decimal)
    pick <- function(name) body[, match(name, cNames)]
    fIds <- if ("Alignment ID" %in% cNames) {
        paste0("MSD_", pick("Alignment ID"))
    } else {
        sprintf("MSD_%04d", seq_len(nrow(body)))
    }
    .stopOnDuplicateIds(fIds, "feature", file)
    rd <- data.frame(row.names = fIds, stringsAsFactors = FALSE)
    bad <- character()
    numCols <- c(mz = "Average Mz", rt = "Average Rt(min)")
    for (key in names(numCols)) {
        if (numCols[[key]] %in% cNames) {
            parsed <- .textToNumericMatrix(
                data.frame(pick(numCols[[key]]), stringsAsFactors = FALSE),
                decimal
            )
            bad <- c(bad, parsed$bad)
            rd[[key]] <- parsed$matrix[, 1L]
        }
    }
    .warnNonNumericCells(bad, file, what = "m/z and retention-time columns")
    if ("Metabolite name" %in% cNames) {
        rd$metaboliteName <- pick("Metabolite name")
    }
    if ("Ion mode" %in% cNames && is.null(ionMode)) {
        rawMode <- tolower(pick("Ion mode"))
        if (all(rawMode %in% c("positive", "negative"))) {
            rd$ionMode <- rawMode
        }
    }
    usedCols <- c(
        "Alignment ID", "Average Mz", "Average Rt(min)",
        "Metabolite name", "Ion mode"
    )
    .appendMsdialExtraCols(
        rd, body, cNames, usedCols, ionMode, file, decimal = decimal
    )
}

.msdialSampleData <- function(sampleIds, sampleData, fileInfo) {
    cd <- .alignSampleData(sampleIds, sampleData)
    clash <- intersect(colnames(cd), colnames(fileInfo))
    if (length(clash) > 0L) {
        .mastroAbort(c(
            "{.arg sampleData} column(s) {.val {clash}} clash with the sample
            information read from the file.",
            "i" = "Rename these columns in {.arg sampleData}."
        ))
    }
    cbind(cd, fileInfo[sampleIds, , drop = FALSE])
}

.informMsdialSampleInfo <- function(infoNames, verbose) {
    .mastroInform(
        c(
            "Kept the file's own sample information in {.code colData}
            column(s) {.val {infoNames}}.",
            "x" = "It is not mapped to {.code sampleType}, {.code batch} or
                {.code injectionOrder}: MS-DIAL's labels are yours to
                interpret.",
            "i" = "Map it explicitly, for example:
                {.code x$injectionOrder <- x$msdialInjectionOrder};
                {.code x$batch <- as.character(x$msdialBatchID)};
                {.code x$sampleType <- c(Sample = \"study\", QC =
                \"pooledQC\", Blank = \"processBlank\")[x$msdialFileType]}."
        ),
        verbose = verbose
    )
}

#' Read an MS-DIAL alignment result table
#'
#' Imports an alignment result exported by MS-DIAL (tab-separated `.txt`, or
#' `.csv`) into a `MastroExperiment`, recording any upstream normalization or
#' drift correction via `steps` so it is not applied twice.
#'
#' @details
#' The reader parses MS-DIAL 5 alignment result exports. The
#' sample-information rows (`Class`, `File type`, `Injection order`,
#' `Batch ID`) come first, each with its label above the last
#' feature-information column and one value per column to its right. One of
#' these rows carries `Average` / `Stdev` above the per-class summary
#' columns; the column-name row and the feature rows follow.
#'
#' How the sample columns are found: only from those sample-information
#' rows. The samples are the columns to the right of the label cell that are
#' not marked `Average` / `Stdev`. Nothing is decided from a list of known
#' column names, so feature-information columns added by newer MS-DIAL
#' versions are never read as samples; non-empty annotation columns (such as
#' `Adduct type`, `Formula`, `Ontology`, `INCHIKEY`, `SMILES`, and scoring
#' columns) are preserved in `rowData(x)` with disambiguated syntactic names.
#' A file without these rows, or with a column that is neither a sample nor a
#' marked summary, stops the import.
#'
#' The file's four sample-information rows are stored in `colData(x)` for you
#' to map explicitly:
#' - Row `Class` is stored in `msdialClass`.
#' - Row `File type` is stored in `msdialFileType`.
#' - Row `Injection order` is stored in `msdialInjectionOrder`.
#' - Row `Batch ID` is stored in `msdialBatchID`.
#'
#' They are never mapped to `sampleType`, `batch`, or `injectionOrder`
#' automatically; a message shows how to map them.
#'
#' Identifiers are never renamed (duplicated feature IDs or sample names stop
#' the import). In the sample columns, empty cells and the text `NA` are
#' missing values. Any other non-numeric cell stops the import, with a
#' message listing each text and its count, until `tokens` declares what it
#' means. Cells that look like numbers with a decimal comma stop the import
#' until `decimal = ","` is given. In the m/z and
#' retention-time columns, cells that are not numbers become missing with a
#' warning that counts them; they are read with the decimal comma when
#' `decimal = ","` is given.
#'
#' @param file Path to an MS-DIAL alignment result export (`.txt`, `.tsv`, or
#'     `.csv`).
#' @inheritParams readMzmine
#' @param sep Optional field separator (`"\t"` or `","`). When `NULL` (default),
#'     inferred from the file extension (`.csv` uses `","`, otherwise `"\t"`).
#' @param scale Character string declaring the value scale: `"linear"`
#'     (assumed, with a message, when not given), `"log"`, or `"logRatio"`.
#' @param logBase Optional number giving the logarithm base when `scale` is
#'     `"log"` or `"logRatio"`, such as 2, 10, or `exp(1)`. Passed to
#'     `MastroExperiment()`, which checks it and records it in
#'     `layers(x)$logBase`. `NULL` (default) leaves it unrecorded.
#' @param steps Character vector naming any upstream steps already performed
#'     inside MS-DIAL (for example `"normalized"` if exported from MS-DIAL's
#'     LOWESS/SPLINE or internal-standard normalized tab); none are assumed,
#'     with a message, when not given. Any name is stored as given: only
#'     `readTable()` and `readTemplate()` validate step names (see `steps` in
#'     `?readTable`).
#' @param missingAs Character string declaring the missing-value encoding:
#' - `"NA"`: zeros and negative values are measured values.
#' - `"zero"`: zeros are missing.
#' - `"nonPositive"`: zeros and negative values are missing.
#'
#' When `NULL` (default) and the table holds zeros or negative values, the
#' import stops and asks you to choose; otherwise only empty and `NA` cells
#' are missing.
#' @param decimal Character string: the decimal mark, `"."` (default) or
#'     `","`. With `","`, a value cell that contains a point is not a number;
#'     the m/z and retention-time columns use the same mark when `","` is
#'     given and `"."` otherwise.
#' @param ionMode Optional character string (`"positive"` or `"negative"`).
#' @param platform Character string (`"LC-MS"` by default).
#' @inheritParams readMetaboanalyst
#' @inheritParams mastroParams
#'
#' @return A validated `MastroExperiment` object whose `colData` holds the
#'     file's sample information in `msdial*` columns.
#'
#' @section What it needs:
#' An MS-DIAL alignment result export with its sample-information rows intact
#' and unique sample names. Pass `steps` when reading an already normalized
#' MS-DIAL export, and `missingAs` when the table holds zeros.
#'
#' @family import
#' @seealso `readMzmine()`, `readMetaboanalyst()`, `MastroExperiment()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' tmp <- tempfile(fileext = ".txt")
#' writeLines(c(
#'     "\t\t\tClass\tcontrol\ttreated\tNA\tNA",
#'     "\t\t\tFile type\tSample\tSample\tNA\tNA",
#'     "\t\t\tInjection order\t1\t2\tNA\tNA",
#'     "\t\t\tBatch ID\t1\t1\tAverage\tStdev",
#'     paste(
#'         "Alignment ID", "Average Rt(min)", "Average Mz",
#'         "Metabolite name", "S1", "S2", "control", "control",
#'         sep = "\t"
#'     ),
#'     "1\t2.10\t148.0604\tL-Glutamic acid\t25000\t27400\t25000\t0",
#'     "2\t5.45\t312.2105\tUnknown\t81000\t79000\t81000\t0"
#' ), tmp)
#' x <- readMsdial(tmp, ionMode = "positive", verbose = FALSE)
#' x
#' SummarizedExperiment::colData(x)
readMsdial <- function(
    file, sampleData = NULL, sep = NULL, scale = "linear", logBase = NULL,
    steps = character(), missingAs = NULL, tokens = NULL, decimal = ".",
    ionMode = NULL, platform = "LC-MS", verbose = TRUE
) {
    if (!is.character(file) || length(file) != 1L || !file.exists(file)) {
        .mastroAbort("File {.path {file}} does not exist.")
    }
    if (is.null(sep)) {
        sep <- if (grepl("\\.csv$", file, ignore.case = TRUE)) "," else "\t"
    }
    cells <- .readMsdialCells(file, sep)
    layout <- .locateMsdialLayout(cells, file)
    cols <- .classifyMsdialColumns(cells, layout, file)
    cNames <- cells[layout$nameRow, ]
    sampleIds <- cNames[cols$sampleCols]
    .stopOnDuplicateIds(sampleIds, "sample", file)
    body <- cells[-seq_len(layout$nameRow), , drop = FALSE]
    rd <- .extractMsdialRowData(
        body, cNames[seq_len(layout$labelCol)], ionMode, file, decimal
    )
    values <- body[, cols$sampleCols, drop = FALSE]
    dimnames(values) <- list(rownames(rd), sampleIds)
    decided <- .decideValueCells(
        values, tokens = tokens, missingAs = missingAs, decimal = decimal,
        readerName = "readMsdial", file = file
    )
    fileInfo <- .extractMsdialSampleInfo(cells, layout, cols$sampleCols)
    .informAssumedState(
        !missing(scale), !missing(steps), "readMsdial", verbose
    )
    obj <- .buildMastroExperiment(
        assays = list(raw = decided$values), rowData = rd,
        colData = .msdialSampleData(sampleIds, sampleData, fileInfo),
        scale = scale, logBase = logBase, steps = steps,
        missingAs = decided$missingAs, platform = platform,
        ionMode = ionMode, verbose = verbose, status = decided$status
    )
    .informMsdialSampleInfo(colnames(fileInfo), verbose)
    .informImported("MS-DIAL table", obj, scale, decided$counts, verbose)
    obj
}
