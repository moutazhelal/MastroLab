#' @include exampleData.R
NULL

## Importer for MetaboAnalyst one-factor CSV tables (samples in columns or
## samples in rows).

## ---- The sample table (`sampleData`) and its key ---------------------------

## The key of a sample table: a column `sampleId` whenever it is present;
## otherwise row names when none of them could be a row number; otherwise no
## key. Row names that could be R's row numbers are never taken for sample
## IDs.

## A row name could be a row number when it is a whole number written as R
## writes one: digits only, no leading zero ("7", "21"; not "0", "01",
## "1.0", "-1", " 1", "S1"). R writes row numbers so, however it stores them
## (automatic, integer, double or text), when a table is read from a file,
## subset, filtered, bound with rbind() or made from a matrix; one other row
## name among them ("NA", "note") does not make them sample IDs. Row names
## are used as written: never trimmed.
.couldBeRowNumber <- function(rows) {
    grepl("^[1-9][0-9]*$", rows)
}

## A key as text. A plain integer or double column: a number as a person
## writes it, and as the reader writes a number that heads a column
## (`.numberAsText()`: 100000, not 1e+05; 12, not 12.0; from 1e15 on, as
## R writes it). Text stays text (0012); a column of any other class
## (factor, integer64, a date) is written by its own `as.character()`.
.keyText <- function(x) {
    plain <- is.numeric(x) && is.null(oldClass(x))
    if (plain) .numberAsText(x) else as.character(x)
}

## `rows`: the row names; `automatic`: TRUE when they are R's automatic
## ones (the table has none of its own).
.abortSampleDataNoKey <- function(rows, automatic) {
    found <- if (automatic) {
        "it has no column {.val sampleId} and no row names."
    } else {
        "it has no column {.val sampleId}, and
        {sum(.couldBeRowNumber(rows))} of its row names could be row numbers
        ({(.formatExamples(rows[.couldBeRowNumber(rows)]))})."
    }
    .mastroAbort(c(
        paste("{.arg sampleData} has no key:", found),
        "x" = "Row names that could be row numbers are never taken for sample
            IDs.",
        "i" = "Add a column {.val sampleId} that holds the sample ID of each
            row as you know it. Copying the row names into that column
            (for example with {.code tibble::rownames_to_column()})
            writes the row numbers, not the sample IDs, if the row names
            are row numbers; so does copying the row numbers."
    ))
}

## The samples (at most five) that the row names and the column `sampleId`
## place in different rows, as a message shows them.
.conflictText <- function(rows, key, ids) {
    ids <- utils::head(ids, 5L)
    byKey <- match(ids, key)
    where <- ifelse(is.na(byKey), "no row", paste("row", byKey))
    paste(sprintf(
        "%s: row %d by the row names, %s by the column sampleId",
        .showText(ids), match(ids, rows), where
    ), collapse = "; ")
}

## Beside a column `sampleId`, row names count only when they are a key of
## their own (none could be a row number) and hold every sample ID; then
## they must place every sample in the row the column does.
.checkKeyConflict <- function(rows, key, sampleIds) {
    if (any(.couldBeRowNumber(rows)) || !all(sampleIds %in% rows)) {
        return(invisible(NULL))
    }
    byKey <- match(sampleIds, key)
    differ <- sampleIds[is.na(byKey) | match(sampleIds, rows) != byKey]
    if (length(differ) > 0L) {
        .mastroAbort(c(
            "{.arg sampleData} has a column {.val sampleId} and row names
            that place samples in different rows:
            {(.conflictText(rows, key, differ))}.",
            "x" = "Either could be the key of the table; MastroLab does not
                choose between them.",
            "i" = "Remove one of them, e.g. {.code rownames(sampleData) <-
                NULL}, or make them agree."
        ))
    }
}

## The key of `df`; `rows`: its row names; `automatic`: whether they are
## R's automatic ones.
.sampleDataKey <- function(df, rows, automatic, sampleIds) {
    if ("sampleId" %in% colnames(df)) {
        key <- .keyText(df$sampleId)
        .checkKeyConflict(rows, key, sampleIds)
        return(key)
    }
    if (automatic || any(.couldBeRowNumber(rows))) {
        .abortSampleDataNoKey(rows, automatic)
    }
    rows
}

## No sample is named twice among the rows that are used. Rows whose key is
## empty, or names no sample of the file, are left out.
.checkSampleDataKey <- function(key, sampleIds) {
    used <- key[key %in% sampleIds]
    dups <- unique(used[duplicated(used)])
    if (length(dups) > 0L) {
        .mastroAbort(c(
            "Sample ID(s) occur more than once in the key of
            {.arg sampleData}: {(.formatExamples(dups))}.",
            "x" = "A sample has one row of sample information.",
            "i" = "Keep one row per sample."
        ))
    }
}

## `sampleData` is read only when it is a table: a data frame (a tibble and a
## data.table are data frames), a DataFrame or a plain matrix, one without a
## class of its own. Anything else stops before it is made a data frame: R
## makes a list a data frame by the position of its entries, not by their
## names (the names of the first vector name every row), and a matrix with a
## class (a table of counts, noquote(), I(), a time series) by the method of
## its class, which for a table gives one row per cell.
.checkSampleDataTable <- function(sampleData) {
    table <- is.data.frame(sampleData) ||
        (is.matrix(sampleData) && !is.object(sampleData)) ||
        methods::is(sampleData, "DataFrame")
    if (table) {
        return(invisible(NULL))
    }
    ## Give the reason about lists only when `sampleData` is a list.
    isList <- is.list(sampleData) && !is.object(sampleData)
    .mastroAbort(c(
        "{.arg sampleData} is an object of class {.cls {class(sampleData)}},
        which is not read as a sample table.",
        "x" = "A sample table is read from a data frame (a tibble or a
            data.table too), a {.cls DataFrame} or a plain matrix. A table
            of counts from {.fn table} or {.fn xtabs}, a matrix of the
            Matrix package and a matrix made into another kind of object
            (for example by {.fn noquote}, {.fn I} or {.fn ts}) are not
            read.",
        if (isList) {
            c("x" = "R matches the entries of a list by their position, not
                    by their names, so a sample could get the information of
                    another sample without a message.")
        },
        "i" = "Pass a data frame with a column {.val sampleId} that holds the
            sample ID of each row."
    ))
}

## Checks the rows returned by `as.data.frame()`: `df` must have the same
## number of rows as `sampleData`, and when `df` has row names of its own
## (not R's automatic ones) and `sampleData` has row names, every row whose
## row name in `sampleData` is not missing and occurs once must keep that row
## name in `df`. A repeated row name renamed by R ("S1", "S1.1") and a
## missing row name given a name are skipped; a data frame with automatic row
## names (for example from a tibble, or a plain matrix with missing or
## repeated row names under `make.names = NA`) is not compared by row names.
## Not guaranteed: a class whose own `as.data.frame()` reorders rows and
## returns automatic row names, or keeps row names in place while moving
## values beneath them.
.checkSampleDataRows <- function(sampleData, df) {
    if (nrow(df) != nrow(sampleData)) {
        .mastroAbort(c(
            "{.arg sampleData}, an object of class {.cls {class(sampleData)}},
            cannot be read as a table with one row per sample row.",
            "x" = "Made a data frame, it has {nrow(df)} row(s) instead of its
                {nrow(sampleData)}.",
            "i" = "Pass a data frame with a column {.val sampleId} that holds
                the sample ID of each row."
        ))
    }
    if (.row_names_info(df) <= 0L) {
        return(invisible(NULL))
    }
    srcRows <- rownames(sampleData)
    if (is.null(srcRows)) {
        return(invisible(NULL))
    }
    srcRows <- as.character(srcRows)
    dfRows <- as.character(rownames(df))
    once <- !is.na(srcRows) &
        !duplicated(srcRows) & !duplicated(srcRows, fromLast = TRUE)
    differ <- which(once & (is.na(dfRows) | dfRows != srcRows))
    if (length(differ) > 0L) {
        .mastroAbort(c(
            "{.arg sampleData}, an object of class {.cls {class(sampleData)}},
            cannot be read: making it a data frame returned its rows in
            another order or under other row names.",
            "x" = "Row {differ[1L]} came back with row name
                {(.showText(dfRows[differ[1L]]))} instead of
                {(.showText(srcRows[differ[1L]]))}.",
            "i" = "Build a plain {.cls data.frame} from its columns with a
                column {.val sampleId} holding each row's sample ID:
                {.code data.frame(sampleId = sampleData$sampleId, ...)} if
                it has that column, or
                {.code data.frame(sampleId = rownames(sampleData), ...)} if
                it is keyed by its row names."
        ))
    }
    invisible(NULL)
}

## The sample table in the order of `sampleIds`, matched by its key (row
## names that could be row numbers are never taken for sample IDs), without
## the column `sampleId`. Rows of no sample are left out.
.alignSampleData <- function(sampleIds, sampleData) {
    if (is.null(sampleData)) {
        return(data.frame(row.names = sampleIds))
    }
    .checkSampleDataTable(sampleData)
    ## For a plain matrix (`!is.object()` above), `make.names = NA` keeps
    ## exact row names when all are valid and uses automatic row names when
    ## any row name is missing or repeated, instead of `.rowNamesDF<-`
    ## running `make.names()` over every non-syntactic unique row name
    ## automatically. For a 0-column matrix with repeated row names, base R's
    ## `.rowNamesDF<-` under `make.names = NA` returns 0 rows, so `unname()`
    ## preserves the row count with automatic row names.
    df <- if (is.matrix(sampleData)) {
        zeroDup <- ncol(sampleData) == 0L &&
            anyDuplicated(rownames(sampleData)) > 0L
        if (zeroDup) {
            as.data.frame(unname(sampleData), stringsAsFactors = FALSE)
        } else {
            as.data.frame(
                sampleData, make.names = NA, stringsAsFactors = FALSE
            )
        }
    } else {
        as.data.frame(sampleData, stringsAsFactors = FALSE)
    }
    .checkSampleDataRows(sampleData, df)
    ## Read the row names and check whether they are R's automatic row numbers
    ## before coercion: as.data.frame() renames repeated row names of a
    ## DataFrame ("S1" twice becomes "S1", "S1.1") and drops the row names of a
    ## tibble (or of a plain matrix with missing or repeated row names under
    ## make.names = NA).
    rows <- rownames(sampleData) %||% rownames(df)
    automatic <- if (is.data.frame(sampleData)) {
        .row_names_info(sampleData) < 0L
    } else {
        is.null(rownames(sampleData))
    }
    key <- .sampleDataKey(df, as.character(rows), automatic, sampleIds)
    .checkSampleDataKey(key, sampleIds)
    missingIds <- setdiff(sampleIds, key)
    if (length(missingIds) > 0L) {
        shownIds <- .formatExamples(missingIds)
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Sample ID(s) missing from `sampleData`: %s.", shownIds
            )),
            "i" = paste(
                "Set {.code rownames(sampleData)} (or column",
                "{.code sampleId}) to match sample column names."
            )
        ))
    }
    df$sampleId <- NULL
    out <- df[match(sampleIds, key), , drop = FALSE]
    rownames(out) <- sampleIds
    out
}

## Shared reader checks: identifiers are never renamed, cells that are not
## numbers are never silently dropped, and the missing-value encoding and the
## state of the data are declared, not assumed.

## Stops when feature or sample identifiers repeat (they are never made
## unique by renaming: two rows with one name are two different things or a
## broken export, and only the user knows which).
.stopOnDuplicateIds <- function(ids, what, file) {
    dups <- unique(ids[duplicated(ids)])
    if (length(dups) == 0L) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "{length(dups)} {what} name(s) occur more than once in
        {.path {file}}: {(.formatExamples(dups))}.",
        "x" = "MastroLab never renames duplicates: they would become two
            separate, wrongly labeled entries.",
        "i" = "Make the {what} names unique in the file and read it again."
    ))
}

## Converts a data.frame of text cells to a numeric matrix. Empty cells and
## the text NA / NaN are missing values; every other cell that is not a
## number is collected in `bad`. Used for the m/z and retention-time columns
## of `readMzmine()` and `readMsdial()` only, with `.warnNonNumericCells()`:
## value cells go through `.decideValueCells()`, which stops on text. With
## `decimal = ","` declared, a cell is trimmed and is a number by the rules of
## the value cells with that mark (`.trimCells()`, `.parseNumberText()`);
## with ".", standard `trimws()` and `as.numeric()` parsing applies.
.textToNumericMatrix <- function(textDf, decimal = ".") {
    txt <- as.matrix(textDf)
    txt <- if (identical(decimal, ",")) .trimCells(txt) else trimws(txt)
    isMissing <- is.na(txt) | txt %in% c("", "NA", "NaN")
    num <- if (identical(decimal, ",")) {
        .parseNumberText(txt, ",")
    } else {
        ## A cell that is not a number becomes NA and is collected in `bad`.
        suppressWarnings(as.numeric(txt))
    }
    isBad <- !isMissing & is.na(num)
    mat <- matrix(num, nrow = nrow(txt), ncol = ncol(txt))
    list(matrix = mat, bad = txt[isBad])
}

.warnNonNumericCells <- function(bad, file, what = "intensity table") {
    if (length(bad) == 0L) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            "{length(bad)} cell(s) of the {what} in {.path {file}} are not
            numbers and became missing values:
            {(.formatExamples(unique(bad)))}.",
            "i" = "Correct them in the file if they were meant to be values."
        ),
        class = "mastro_warning_input"
    )
}

## Resolves the missing-value encoding (one encoding, declared at import).
## When the user did not declare it and the table holds zeros or negative
## values, the reader stops: whether a 0 is a non-detect or a measured value
## changes detection rates, the D-ratio and every filter.
.resolveMissingAs <- function(mat, missingAs, readerName) {
    if (!is.null(missingAs)) {
        return(missingAs)
    }
    nZero <- sum(!is.na(mat) & mat == 0)
    nNeg <- sum(!is.na(mat) & mat < 0)
    if (nZero + nNeg == 0L) {
        return("NA")
    }
    .mastroAbort(c(
        "The table holds {nZero} zero and {nNeg} negative value(s), and
        {.arg missingAs} was not given.",
        "x" = "A 0 can be a non-detect or a measured value; the choice changes
            detection rates, the D-ratio and every filter.",
        "i" = "Zeros are non-detects:
            {.code {readerName}(file, missingAs = \"zero\")}.",
        "i" = "Zeros and negatives are measured values:
            {.code {readerName}(file, missingAs = \"NA\")}.",
        "i" = "Use {.code missingAs = \"nonPositive\"} to turn zeros and
            negative values into missing values."
    ))
}

## The closing message of a reader ("Imported <what> (...)"), with one more
## line counting the labels when the record holds a label other than
## "measured" and "missing" (`.valueStatusCountLine()`).
.informImported <- function(what, obj, scale, counts, verbose) {
    msg <- sprintf(
        "Imported %s (%d features x %d samples; scale: \"%s\").",
        what, nrow(obj), ncol(obj), scale
    )
    .mastroInform(c(msg, .valueStatusCountLine(counts)), verbose = verbose)
}

## Says once what state of the data the reader assumed when the user did not
## declare it, naming only the parts that were assumed.
.informAssumedState <- function(scaleGiven, stepsGiven, readerName, verbose) {
    assumed <- c(
        if (!scaleGiven) {
            "the values are on the linear scale ({.code scale = \"linear\"})"
        },
        if (!stepsGiven) {
            "no step was applied before export ({.code steps = character()})"
        }
    )
    if (length(assumed) == 0L) {
        return(invisible(NULL))
    }
    .mastroInform(
        c(
            paste0("Assumed that ", paste(assumed, collapse = " and "), "."),
            "i" = "If the file was processed before export, declare it, e.g.
                {.code {readerName}(file, scale = \"log\",
                steps = c(\"normalized\", \"transformed\"))}."
        ),
        verbose = verbose
    )
}

.isNumericCellText <- function(x, decimal = ".", tokenKeys = character()) {
    s <- if (identical(decimal, ",")) .trimCells(x) else trimws(x)
    isMiss <- is.na(s) | s %in% c("", "NA", tokenKeys)
    num <- if (identical(decimal, ",")) {
        .parseNumberText(s, ",")
    } else {
        ## NA marks a text that is not a number.
        suppressWarnings(as.numeric(s))
    }
    out <- is.finite(num)
    out[isMiss] <- NA
    out
}

.looksLikeReplicateGroups <- function(vals) {
    vals <- vals[!is.na(vals) & nzchar(vals)]
    if (length(vals) < 4L) {
        return(FALSE)
    }
    tab <- table(vals)
    length(tab) >= 2L &&
        length(tab) <= 0.5 * length(vals) &&
        mean(tab >= 2L) >= 0.8
}

.abortMetaboOrientation <- function(samplesIn, reason, file) {
    other <- if (identical(samplesIn, "columns")) "rows" else "columns"
    .mastroAbort(c(
        .cliLiteral(sprintf(
            "The table in '%s' does not match `samplesIn = \"%s\"`: %s",
            file, samplesIn, reason
        )),
        "x" = "Reading it with the wrong orientation swaps samples and
            features or puts group labels inside value cells.",
        "i" = .cliLiteral(sprintf(
            "Try `readMetaboanalyst(file, samplesIn = \"%s\")`.", other
        ))
    ))
}

.metaboOrientationSides <- function(rawTbl, samplesIn) {
    rowGroups <- trimws(as.character(unlist(rawTbl[2L, -1L])))
    colGroups <- trimws(as.character(unlist(rawTbl[-1L, 2L])))
    rowRest <- trimws(as.character(unlist(rawTbl[2L, -c(1L, 2L)])))
    colRest <- trimws(as.character(unlist(rawTbl[-c(1L, 2L), 2L])))
    if (identical(samplesIn, "columns")) {
        list(
            chosen = rowGroups, other = colGroups,
            chosenRest = rowRest, otherRest = colRest,
            textMsg = paste(
                "column 2 holds repeated text labels while row 2 holds numbers."
            ),
            numMsg = paste(
                "row 2 holds mostly unique values while column 2 holds",
                "repeated group labels."
            )
        )
    } else {
        list(
            chosen = colGroups, other = rowGroups,
            chosenRest = colRest, otherRest = rowRest,
            textMsg = paste(
                "row 2 holds repeated text labels while column 2 holds numbers."
            ),
            numMsg = paste(
                "column 2 holds mostly unique values while row 2 holds",
                "repeated group labels."
            )
        )
    }
}

.hasNonNumericGroupSwap <- function(
    sides, decimal, tabOther, tokenKeys = character()
) {
    oNum <- .isNumericCellText(sides$otherRest, decimal, tokenKeys)
    cNum <- .isNumericCellText(sides$chosenRest, decimal, tokenKeys)
    oObs <- !is.na(oNum)
    cObs <- !is.na(cNum)
    any(oObs) && mean(!oNum[oObs]) >= 0.5 &&
        any(cObs) && mean(cNum[cObs]) >= 0.8 &&
        length(tabOther) < length(sides$other)
}

.hasNumericGroupSwap <- function(sides, tabChosen, tabOther) {
    length(tabChosen) > 0L &&
        mean(tabChosen == 1L) >= 0.5 &&
        length(tabChosen) > length(tabOther) &&
        .looksLikeReplicateGroups(sides$other)
}

## Detects obvious orientation mismatches before `.decideValueCells()` so a
## samples-in-rows table is never rejected with a misleading "text cells /
## tokens" error or silently transposed when groups are numeric.
.checkMetaboOrientation <- function(
    rawTbl, samplesIn, decimal, file, tokens = NULL
) {
    if (nrow(rawTbl) < 3L || ncol(rawTbl) < 3L) {
        return(invisible(NULL))
    }
    tokenKeys <- if (is.character(tokens) && !is.null(names(tokens))) {
        trimws(names(tokens))
    } else {
        character()
    }
    body <- as.matrix(rawTbl[-c(1L, 2L), -c(1L, 2L), drop = FALSE])
    bodyNum <- .isNumericCellText(body, decimal, tokenKeys)
    if (!any(!is.na(bodyNum)) || mean(bodyNum, na.rm = TRUE) < 0.8) {
        return(invisible(NULL))
    }
    sides <- .metaboOrientationSides(rawTbl, samplesIn)
    tabChosen <- table(sides$chosen[nzchar(sides$chosen)])
    tabOther <- table(sides$other[nzchar(sides$other)])
    if (.hasNonNumericGroupSwap(sides, decimal, tabOther, tokenKeys)) {
        .abortMetaboOrientation(samplesIn, sides$textMsg, file)
    }
    if (.hasNumericGroupSwap(sides, tabChosen, tabOther)) {
        .abortMetaboOrientation(samplesIn, sides$numMsg, file)
    }
    invisible(NULL)
}

.looksLikePairedSignedLabels <- function(labels) {
    if (!all(grepl("^[+-]?[1-9][0-9]*$", labels))) {
        return(FALSE)
    }
    vals <- as.numeric(labels)
    if (any(abs(vals) > .Machine$integer.max)) {
        return(FALSE)
    }
    neg <- vals[vals < 0L]
    pos <- vals[vals > 0L]
    if (length(neg) == 0L || length(pos) == 0L) {
        return(FALSE)
    }
    nMatched <- length(intersect(abs(neg), pos))
    nMatched >= 2L || (length(vals) == 2L && nMatched == 1L)
}

.warnPartialSingletonGroups <- function(singletons, file) {
    headMsg <- sprintf(
        paste(
            "%d study group(s) in '%s' have only 1 sample (%s)."
        ),
        length(singletons), file, .formatExamples(singletons)
    )
    .mastroWarn(
        c(
            .cliLiteral(headMsg),
            "!" = paste(
                "Group comparisons and within-group variance estimates require",
                "at least 2 samples per group."
            ),
            "i" = paste(
                "Verify group labels and table orientation (`samplesIn`), or",
                "exclude singleton groups before statistical testing."
            )
        ),
        class = "mastro_warning_input"
    )
}

.checkMetaboStudyGroups <- function(cd, samplesIn, file) {
    isStudy <- if ("sampleType" %in% colnames(cd)) {
        cd$sampleType == "study"
    } else {
        rep(TRUE, nrow(cd))
    }
    stGroups <- as.character(cd$group[isStudy])
    if (length(stGroups) < 2L) {
        return(invisible(NULL))
    }
    grpCounts <- table(stGroups)
    if (!all(grpCounts == 1L)) {
        if (any(grpCounts == 1L)) {
            .warnPartialSingletonGroups(names(grpCounts)[grpCounts == 1L], file)
        }
        return(invisible(NULL))
    }
    other <- if (identical(samplesIn, "columns")) "rows" else "columns"
    headMsg <- sprintf(
        paste(
            "Every study group in '%s' has only 1 sample",
            "(%d singleton labels: %s)."
        ),
        file, length(stGroups), .formatExamples(stGroups)
    )
    if (.looksLikePairedSignedLabels(stGroups)) {
        .mastroAbort(c(
            .cliLiteral(headMsg),
            "x" = "Signed integer labels (-k / +k) look like MetaboAnalyst
                paired-comparison coding, which `readMetaboanalyst()` does
                not split into condition and pair columns.",
            "i" = "Split the labels into separate `group` and subject/pair
                (`block`) columns and import with `readTable()` or
                `MastroExperiment()`."
        ))
    }
    .mastroAbort(c(
        .cliLiteral(headMsg),
        "x" = "A one-factor MetaboAnalyst table expects replicate samples per
            group, not one sample per label.",
        "i" = .cliLiteral(sprintf(
            paste(
                "Check whether the file uses `samplesIn = \"%s\"`, whether",
                "the label row/column holds sample IDs or intensities, or",
                "import with `readTable()` or `MastroExperiment()`."
            ),
            other
        ))
    ))
}

.parseMetaboColumnsFormat <- function(rawTbl, file) {
    if (nrow(rawTbl) < 3L || ncol(rawTbl) < 3L) {
        .mastroAbort(paste(
            "MetaboAnalyst table must have sample header, group row,",
            "and >= 1 feature row."
        ))
    }
    sampleIds <- as.character(unlist(rawTbl[1L, -1L]))
    groups <- as.character(unlist(rawTbl[2L, -1L]))
    featureIds <- as.character(rawTbl[-c(1L, 2L), 1L])
    .stopOnDuplicateIds(featureIds, "feature", file)
    .stopOnDuplicateIds(sampleIds, "sample", file)
    cells <- as.matrix(rawTbl[-c(1L, 2L), -1L, drop = FALSE])
    dimnames(cells) <- list(featureIds, sampleIds)
    list(cells = cells, sampleIds = sampleIds, groups = groups)
}

.parseMetaboRowsFormat <- function(rawTbl, file) {
    if (nrow(rawTbl) < 3L || ncol(rawTbl) < 3L) {
        .mastroAbort(paste(
            "MetaboAnalyst samples-in-rows table must have header and",
            ">= 2 sample rows."
        ))
    }
    featureIds <- as.character(unlist(rawTbl[1L, -c(1L, 2L)]))
    sampleIds <- as.character(rawTbl[-1L, 1L])
    groups <- as.character(rawTbl[-1L, 2L])
    .stopOnDuplicateIds(featureIds, "feature", file)
    .stopOnDuplicateIds(sampleIds, "sample", file)
    cells <- t(as.matrix(rawTbl[-1L, -c(1L, 2L), drop = FALSE]))
    dimnames(cells) <- list(featureIds, sampleIds)
    list(cells = cells, sampleIds = sampleIds, groups = groups)
}

## Sample roles for a MetaboAnalyst label row. Only labels the user declares
## set a role (nothing is guessed from labels); every other sample is a study
## sample that keeps its group label.
.metaboRoleMap <- function(qcLabel, roleLabels, groups) {
    roleMap <- c(
        if (!is.null(qcLabel)) stats::setNames("pooledQC", qcLabel),
        roleLabels
    )
    if (is.null(roleMap)) {
        return(NULL)
    }
    named <- is.character(roleMap) && !is.null(names(roleMap)) &&
        all(nzchar(names(roleMap))) && !anyDuplicated(names(roleMap))
    if (!named || !all(roleMap %in% .validSampleTypes)) {
        .mastroAbort(c(
            "{.arg roleLabels} must be a named character vector: names are
            labels in the file, values are sample types.",
            "i" = "Sample types: {.val {(.validSampleTypes)}}.",
            "i" = "Example: {.code roleLabels = c(QC = \"pooledQC\",
                Blank = \"processBlank\")}."
        ))
    }
    absent <- setdiff(names(roleMap), groups)
    if (length(absent) > 0L) {
        .mastroAbort(c(
            "Declared label(s) {.val {absent}} do not occur in the file.",
            "i" = "Labels found: {.val {unique(groups)}}."
        ))
    }
    roleMap
}

.metaboSampleData <- function(parsed, roleMap, verbose) {
    cd <- data.frame(
        group = parsed$groups,
        row.names = parsed$sampleIds,
        stringsAsFactors = FALSE
    )
    hasRole <- parsed$groups %in% names(roleMap)
    if (!is.null(roleMap)) {
        cd$sampleType <- "study"
        cd$sampleType[hasRole] <- unname(roleMap[parsed$groups[hasRole]])
        cd$group[hasRole & cd$sampleType != "study"] <- NA_character_
    }
    undeclared <- intersect(
        setdiff(.validSampleTypes, "study"), parsed$groups[!hasRole]
    )
    if (length(undeclared) > 0L) {
        .mastroInform(
            c(
                "Label(s) {.val {undeclared}} were read as study groups:
                roles are set only from labels you declare.",
                "i" = "To declare one as a role, pass e.g. {.code roleLabels =
                    c({undeclared[1L]} = \"{undeclared[1L]}\")}."
            ),
            verbose = verbose
        )
    }
    cd
}

#' Read a MetaboAnalyst CSV feature table
#'
#' Imports a one-factor MetaboAnalyst CSV file (with samples either in columns
#' or in rows, and biological group labels in the second row or second column)
#' into a `MastroExperiment`. Nothing is guessed from sample names or group
#' labels. A sample gets a role other than `"study"` only when you declare its
#' label in `qcLabel` or `roleLabels`. Upstream processing state is recorded
#' via `scale` and `steps`.
#'
#' @details
#' Identifiers are never renamed: duplicated feature or sample names stop the
#' import. Orientation mismatches (for example a samples-in-rows file read with
#' the default `samplesIn = "columns"`) are caught before value parsing and
#' advise the opposite `samplesIn` value rather than reporting group labels as
#' undeclared text cells or silently transposing numeric labels. Tables whose
#' study groups all have size 1 (including MetaboAnalyst paired `-k` / `+k`
#' coding) are refused with instructions to check `samplesIn` or import separate
#' group and pair columns via `readTable()` / `MastroExperiment()`. Empty cells
#' and the text `NA` are missing values. Any other non-numeric cell stops the
#' import, with a message listing each text and its count, until `tokens`
#' declares what it means (for example
#' `tokens = c("n.d." = "notDetected", "<LOD" = "belowLOD")`). A declared cell
#' becomes a missing value whose label is kept in `valueStatus(x)`. Cells that
#' look like numbers with a decimal comma (`12,5`) stop it too, until
#' `decimal = ","` is given.
#'
#' @param file Path to a MetaboAnalyst CSV file.
#' @param samplesIn Character string: `"columns"` (default) when row 1 holds
#'     sample IDs and row 2 holds group labels, or `"rows"` when column 1 holds
#'     sample IDs and column 2 holds group labels.
#' @param qcLabel Optional character string naming the label in the group row
#'     that identifies pooled QC injections (for example `"QC"`); shorthand
#'     for `roleLabels = c(QC = "pooledQC")`. When neither `qcLabel` nor
#'     `roleLabels` is given, all samples are `"study"` samples.
#' @param roleLabels Optional named character vector declaring which labels
#'     are sample roles. Names are labels in the file, and values are
#'     sample types:
#' - QC and reference roles: `"pooledQC"`, `"dilutionQC"`, or `"reference"`.
#' - Blank roles: `"processBlank"` or `"solventBlank"`.
#'
#' Labels not named here are study groups, whatever they are called. A file
#' written by `exportMetaboanalyst(samples = "all")` can be read back by
#' naming only the non-study roles present in the exported file (for example
#' `roleLabels = c(QC = "pooledQC", processBlank = "processBlank",
#' dilutionQC = "dilutionQC")` when all three roles are present); declaring a
#' label that does not occur in the file stops the import.
#' @param scale Character string declaring the value scale of `file`:
#'     `"linear"` (assumed, with a message, when not given), `"log"`, or
#'     `"logRatio"`.
#' @param logBase Optional number giving the logarithm base when `scale` is
#'     `"log"` or `"logRatio"`, such as 2, 10, or `exp(1)`. Passed to
#'     `MastroExperiment()`, which checks it and records it in
#'     `layers(x)$logBase`. `NULL` (default) leaves it unrecorded.
#' @param steps Character vector naming any upstream processing steps already
#'     applied before export (for example `"normalized"`); none are assumed,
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
#' @param tokens Optional named character vector declaring what texts in the
#'     value cells mean. Names are the texts as written in the file, without
#'     white space at either end; a name with white space at an end stops the
#'     import. Each cell is trimmed of white space at both ends (including the
#'     no-break space) and matched whole and case-sensitive. Values are status
#'     labels:
#' - Missing or below-limit labels: `"missing"`, `"notDetected"`,
#'   `"belowLOD"`, or `"belowLOQ"`.
#' - Above-limit label: `"aboveLOQ"`.
#'
#' Such a cell becomes a missing value and its label is kept in
#' `valueStatus(x)`. A token may look like a number (for example `"-1"`
#' used as a code); it then wins over the number, and two names that are
#' the same number (`"-1"`, `"-1.0"`) need the same label. Zeros are
#' declared with `missingAs`, never as tokens; empty cells and `NA` are
#' always missing. The text `NaN` is not: it is declared like any other
#' text (`tokens = c("NaN" = "missing")`). `NULL` (default) declares none.
#' @param decimal Character string: the decimal mark, `"."` (default) or
#'     `","`. With `","`, a value cell that contains a point is not a number.
#' @param ionMode Optional character string (`"positive"` or `"negative"`).
#' @param platform Character string (`"LC-MS"` by default; `"LC-MS"`,
#'     `"GC-MS"`, or `"NMR"`).
#' @inheritParams mastroParams
#'
#' @return A validated `MastroExperiment` object with `colData(x)$group`
#'     populated. When `qcLabel` or `roleLabels` is supplied,
#'     `colData(x)$sampleType` is also populated.
#'
#' @section What it needs:
#' A readable MetaboAnalyst one-factor CSV file with unique sample and feature
#' identifiers and numeric feature intensities.
#'
#' @family import
#' @seealso `exportMetaboanalyst()`, `readMzmine()`, `readMsdial()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' tmp <- tempfile(fileext = ".csv")
#' exportMetaboanalyst(ex, tmp, verbose = FALSE)
#' imported <- readMetaboanalyst(tmp, verbose = FALSE)
#' imported
#'
#' ## Texts in value cells are declared with `tokens`.
#' tokFile <- tempfile(fileext = ".csv")
#' writeLines(c(
#'     "Sample,S1,S2,S3,S4", "Label,control,control,treated,treated",
#'     "M1,1520,n.d.,1710,1890", "M2,<LOD,2210,2390,2450"
#' ), tokFile)
#' x <- readMetaboanalyst(
#'     tokFile, tokens = c("n.d." = "notDetected", "<LOD" = "belowLOD"),
#'     verbose = FALSE
#' )
#' valueStatus(x)
readMetaboanalyst <- function(
    file,
    samplesIn = c("columns", "rows"),
    qcLabel = NULL,
    roleLabels = NULL,
    scale = "linear",
    logBase = NULL,
    steps = character(),
    missingAs = NULL,
    tokens = NULL,
    decimal = ".",
    ionMode = NULL,
    platform = "LC-MS",
    verbose = TRUE
) {
    if (!is.character(file) || length(file) != 1L || !file.exists(file)) {
        .mastroAbort("File {.path {file}} does not exist.")
    }
    samplesIn <- match.arg(samplesIn)
    rawTbl <- utils::read.csv(
        file, header = FALSE, stringsAsFactors = FALSE, check.names = FALSE,
        colClasses = "character", na.strings = character()
    )
    parsed <- if (identical(samplesIn, "columns")) {
        .parseMetaboColumnsFormat(rawTbl, file)
    } else {
        .parseMetaboRowsFormat(rawTbl, file)
    }
    .checkMetaboOrientation(rawTbl, samplesIn, decimal, file, tokens = tokens)
    roleMap <- .metaboRoleMap(qcLabel, roleLabels, parsed$groups)
    cd <- .metaboSampleData(parsed, roleMap, verbose)
    .checkMetaboStudyGroups(cd, samplesIn, file)
    decided <- .decideValueCells(
        parsed$cells, tokens = tokens, missingAs = missingAs,
        decimal = decimal, readerName = "readMetaboanalyst", file = file
    )
    .informAssumedState(
        !missing(scale), !missing(steps), "readMetaboanalyst", verbose
    )
    obj <- .buildMastroExperiment(
        assays = list(raw = decided$values),
        colData = cd,
        scale = scale, logBase = logBase, steps = steps,
        missingAs = decided$missingAs, platform = platform,
        ionMode = ionMode, verbose = verbose, status = decided$status
    )
    .informImported("MetaboAnalyst", obj, scale, decided$counts, verbose)
    obj
}
