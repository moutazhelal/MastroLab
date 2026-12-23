#' @include messages.R
NULL

## MastroExperiment S4 class, validation, constructor, display, subsetting,
## and record format.

## Object record format (layers record `logBase`; `droppedLayers` records
## dropped-layer lineage; `dimnames` lets verbs detect a manual subset).
.currentFormatVersion <- 2L

.validSampleTypes <- c(
    "study", "pooledQC", "processBlank",
    "solventBlank", "dilutionQC", "reference"
)
.validIonModes <- c("positive", "negative")
.validPlatforms <- c("LC-MS", "GC-MS", "NMR")
.validDataScales <- c("linear", "log", "logRatio")
.logLikeScales <- c("log", "logRatio")

#' @rdname MastroExperiment
#' @importClassesFrom SingleCellExperiment SingleCellExperiment
#' @exportClass MastroExperiment
methods::setClass(
    Class = "MastroExperiment",
    contains = "SingleCellExperiment"
)

.isValidIdVector <- function(ids, nExpected) {
    if (nExpected == 0L) {
        return(TRUE)
    }
    !is.null(ids) && !anyNA(ids) && all(nzchar(ids)) && !anyDuplicated(ids)
}

.validateDimnamesFromMeta <- function(rd, cd) {
    problems <- character()
    if (!.isValidIdVector(rownames(rd), nrow(rd))) {
        problems <- c(
            problems,
            "Every feature row must have a unique, non-empty row name."
        )
    }
    if (!.isValidIdVector(rownames(cd), nrow(cd))) {
        problems <- c(
            problems,
            "Every sample column must have a unique, non-empty column name."
        )
    }
    problems
}

.checkLogicalColumn <- function(df, col, label) {
    if (!col %in% colnames(df)) {
        return(character())
    }
    vals <- df[[col]]
    if (!is.logical(vals) || anyNA(vals)) {
        return(sprintf(
            "%s$%s must be logical TRUE/FALSE with no NAs.", label, col
        ))
    }
    character()
}

.validateSampleTypeCol <- function(cd) {
    if (!"sampleType" %in% colnames(cd)) {
        return(character())
    }
    st <- as.character(cd$sampleType)
    if (anyNA(st) || !all(st %in% .validSampleTypes)) {
        return(paste0(
            "colData$sampleType must contain only valid roles (",
            paste(.validSampleTypes, collapse = ", "),
            ") with no missing values."
        ))
    }
    character()
}

.validateInjectionAndBatchCols <- function(cd) {
    problems <- character()
    if ("injectionOrder" %in% colnames(cd)) {
        io <- cd$injectionOrder
        if (!is.numeric(io) || any(!is.finite(io)) || any(io <= 0)) {
            problems <- c(problems, paste(
                "colData$injectionOrder must contain finite positive",
                "numbers with no missing values."
            ))
        }
    }
    if ("batch" %in% colnames(cd)) {
        bt <- as.character(cd$batch)
        if (anyNA(bt) || any(!nzchar(bt))) {
            problems <- c(
                problems,
                "colData$batch cannot contain NA or empty strings."
            )
        }
    }
    problems
}

.validateSampleMetadata <- function(cd) {
    c(
        .validateSampleTypeCol(cd),
        .validateInjectionAndBatchCols(cd),
        .checkLogicalColumn(cd, "excluded", "colData")
    )
}

.validateFeatureMetadata <- function(rd, label = "rowData") {
    problems <- character()
    if ("ionMode" %in% colnames(rd)) {
        im <- as.character(rd$ionMode)
        if (anyNA(im) || !all(im %in% .validIonModes)) {
            problems <- c(problems, sprintf(
                "%s$ionMode must be 'positive' or 'negative' with no NAs.",
                label
            ))
        }
    }
    c(problems, .checkLogicalColumn(rd, "excluded", label))
}

## SingleCellExperiment's `altExp()` calls `updateObject()`, whose generic
## validates its result, which would run this validity check again without
## end. While the standards are being read, the flag makes that inner
## validation return at once: the outer call is the one checking the object.
.validityState <- new.env(parent = emptyenv())
.validityState$readingStandards <- FALSE

## Fast internal name lookups reading int_colData / int_elementMetadata tables.
.altExpNamesFast <- function(x) {
    altTbl <- SingleCellExperiment::int_colData(x)$altExps
    if (is.null(altTbl)) character() else colnames(altTbl)
}

.reducedDimNamesFast <- function(x) {
    rdTbl <- SingleCellExperiment::int_colData(x)$reducedDims
    if (is.null(rdTbl)) character() else colnames(rdTbl)
}

.rowPairNamesFast <- function(x) {
    rpTbl <- SingleCellExperiment::int_elementMetadata(x)$rowPairs
    if (is.null(rpTbl)) character() else colnames(rpTbl)
}

.colPairNamesFast <- function(x) {
    cpTbl <- SingleCellExperiment::int_colData(x)$colPairs
    if (is.null(cpTbl)) character() else colnames(cpTbl)
}

## Reads the standards through SingleCellExperiment's exported accessors,
## never its slots. `withDimnames = FALSE` returns them as stored, so a
## mismatch with the main experiment's sample names is still seen.
.storedInternalStandards <- function(x) {
    if (!"internal_standards" %in% .altExpNamesFast(x)) {
        return(NULL)
    }
    .readStandardsUnchecked(x, withDimnames = FALSE)
}

## `altExp(x, "internal_standards")` with the flag above set for the read:
## SingleCellExperiment's own checks run, MastroLab's validity method does
## not. For the validity method itself, and for code whose `x` a verb has
## validated on entry (`.asMastro()`) in the same call.
.readStandardsUnchecked <- function(x, withDimnames = TRUE) {
    old <- .validityState$readingStandards
    .validityState$readingStandards <- TRUE
    on.exit(.validityState$readingStandards <- old, add = TRUE)
    SingleCellExperiment::altExp(
        x, "internal_standards", withDimnames = withDimnames
    )
}

.validateInternalStandards <- function(x, sampleNames) {
    isExp <- .storedInternalStandards(x)
    if (is.null(isExp)) {
        return(character())
    }
    isRd <- SummarizedExperiment::rowData(isExp)
    isCd <- SummarizedExperiment::colData(isExp)
    problems <- character()
    if (!identical(rownames(isCd), sampleNames)) {
        problems <- c(problems, paste(
            "altExp(x, 'internal_standards') must have identical sample",
            "names and order to the main experiment."
        ))
    }
    c(
        problems,
        .validateDimnamesFromMeta(isRd, isCd),
        .validateFeatureMetadata(isRd, "internal_standards rowData")
    )
}

.isNumericAssay <- function(mat) {
    if (is.matrix(mat)) {
        return(is.numeric(mat))
    }
    rIdx <- seq_len(min(1L, nrow(mat)))
    cIdx <- seq_len(min(1L, ncol(mat)))
    is.numeric(as.matrix(mat[rIdx, cIdx, drop = FALSE]))
}

## Every assay holds numbers, with one named exception: the value-status
## record ("valueStatus"), checked by `.valueStatusProblems()`.
.validateAssayTypes <- function(aList) {
    if (length(aList) == 0L) {
        return("At least one numeric assay layer is required.")
    }
    anames <- names(aList)
    if (is.null(anames) || any(!nzchar(anames)) || anyDuplicated(anames)) {
        return("Every assay layer must have a unique, non-empty name.")
    }
    isRecord <- anames %in% .valueStatusName
    ok <- vapply(aList[!isRecord], .isNumericAssay, logical(1))
    if (!all(ok)) {
        return(paste(
            "All assay layers must hold numeric values; non-numeric:",
            paste(anames[!isRecord][!ok], collapse = ", ")
        ))
    }
    c(
        if (all(isRecord)) "At least one numeric assay layer is required.",
        .valueStatusProblems(aList)
    )
}

## `anames` are the names of the value layers (the record is not one).
.validateRecordConsistency <- function(object, anames) {
    rec <- S4Vectors::metadata(object)$mastroRecord
    if (is.null(rec) || !is.list(rec) || is.null(rec$layers)) {
        return(character())
    }
    orphans <- setdiff(rec$layers$name, anames)
    if (length(orphans) > 0L) {
        return(sprintf(
            "Layer record lists missing assay(s): %s.",
            paste(orphans, collapse = ", ")
        ))
    }
    character()
}

.collectValidityProblems <- function(object) {
    aList <- as.list(SummarizedExperiment::assays(object, withDimnames = FALSE))
    cd <- SummarizedExperiment::colData(object)
    rd <- SummarizedExperiment::rowData(object)
    c(
        .validateAssayTypes(aList),
        .validateDimnamesFromMeta(rd, cd),
        .validateSampleMetadata(cd),
        .validateFeatureMetadata(rd),
        .validateInternalStandards(object, rownames(cd)),
        .validateRecordConsistency(
            object, setdiff(names(aList), .valueStatusName)
        )
    )
}

S4Vectors::setValidity2("MastroExperiment", function(object) {
    if (isTRUE(.validityState$readingStandards)) {
        return(TRUE)
    }
    problems <- .collectValidityProblems(object)
    if (length(problems) == 0L) TRUE else problems
})

.validateMastro <- function(x) {
    problems <- .collectValidityProblems(x)
    if (length(problems) > 0L) {
        bullets <- stats::setNames(
            .cliLiteral(problems), rep("x", length(problems))
        )
        .mastroAbort(c("Invalid {.cls MastroExperiment} object.", bullets))
    }
    x
}

## The assays, encoded, and the first assay's cells as supplied (as numbers,
## before the missing-value encoding), from which its record is derived.
## The encoding runs assay by assay in the order given.
.prepareAssayList <- function(assays, missingAs) {
    assays <- .namedAssayInput(assays)
    firstValues <- .asDoubleMatrix(assays[[1L]])
    first <- .encodeMissing(firstValues, missingAs)
    rest <- lapply(assays[-1L], .applyMissingEncoding, missingAs = missingAs)
    list(
        assays = stats::setNames(c(list(first), rest), names(assays)),
        firstValues = firstValues
    )
}

.namedAssayInput <- function(assays) {
    if (is.matrix(assays) || methods::is(assays, "Matrix")) {
        assays <- list(raw = as.matrix(assays))
    }
    if (!is.list(assays) && !methods::is(assays, "SimpleList")) {
        .mastroAbort(c(
            "{.arg assays} must be a numeric matrix or named list of matrices.",
            "i" = "Pass e.g. {.code MastroExperiment(list(raw = mat))}."
        ))
    }
    assays <- as.list(assays)
    if (length(assays) == 0L) {
        .mastroAbort("{.arg assays} must contain at least one matrix.")
    }
    if (is.null(names(assays))) {
        if (length(assays) == 1L) {
            names(assays) <- "raw"
        } else {
            .mastroAbort("Multiple {.arg assays} must all be named.")
        }
    }
    if (.valueStatusName %in% names(assays)) {
        .abortReservedName()
    }
    assays
}

.applyMissingEncoding <- function(mat, missingAs) {
    .encodeMissing(.asDoubleMatrix(mat), missingAs)
}

## A table that holds text (a character matrix, or a data frame with text
## columns) goes through the one check of value cells with the rules of
## `MastroExperiment()`: empty, NA and NaN are missing, number-like text is
## the number, any other text stops. A table of numbers is read as it stands.
.asDoubleMatrix <- function(mat) {
    if (inherits(mat, "AsIs")) {
        mat <- unclass(mat)
    }
    if (.holdsText(mat)) {
        cells <- .decideValueCells(mat, missingAs = "NA", constructor = TRUE)
        return(cells$values)
    }
    mat <- as.matrix(mat)
    storage.mode(mat) <- "double"
    mat[is.nan(mat)] <- NA_real_
    mat
}

.encodeMissing <- function(mat, missingAs) {
    if (identical(missingAs, "zero")) {
        mat[!is.na(mat) & mat == 0] <- NA_real_
    } else if (identical(missingAs, "nonPositive")) {
        mat[!is.na(mat) & mat <= 0] <- NA_real_
    } else if (!identical(missingAs, "NA")) {
        .mastroAbort(c(
            "Unknown {.arg missingAs} encoding {.val {missingAs}}.",
            "i" = "Choose {.val NA}, {.val zero}, or {.val nonPositive}."
        ))
    }
    mat
}

## A SummarizedExperiment of standards must have one assay per layer of the
## analytes, under the same names. One assay for one layer is renamed, with
## a message; anything else stops here instead of failing in a later verb.
.matchISAssayNames <- function(isExp, layerNames, verbose = TRUE) {
    isNames <- SummarizedExperiment::assayNames(isExp)
    nIS <- length(SummarizedExperiment::assays(isExp))
    if (!is.null(isNames) && setequal(isNames, layerNames)) {
        return(isExp)
    }
    if (nIS == 1L && length(layerNames) == 1L) {
        shown <- if (is.null(isNames) || !nzchar(isNames)) "" else isNames
        SummarizedExperiment::assayNames(isExp) <- layerNames
        .mastroInform(
            c("i" = .cliLiteral(sprintf(
                paste(
                    "The assay of `internalStandards` (\"%s\") was named",
                    "\"%s\", as the analyte layer."
                ),
                shown, layerNames
            ))),
            verbose = verbose
        )
        return(isExp)
    }
    .mastroAbort(c(
        "The assays of {.arg internalStandards} do not match the layers.",
        "x" = .cliLiteral(sprintf(
            "Layers: %s. Assays of the standards: %s.",
            .formatExamples(layerNames), .formatExamples(isNames)
        )),
        "i" = paste(
            "Give the standards one assay per layer, under the same names",
            "(set them with {.fn assayNames})."
        )
    ))
}

.prepareInternalStandards <- function(
    isInput, sampleNames, layerNames, missingAs, verbose = TRUE
) {
    if (is.null(isInput)) {
        return(NULL)
    }
    if (methods::is(isInput, "SummarizedExperiment")) {
        if (!identical(colnames(isInput), sampleNames)) {
            .mastroAbort(c(
                "Sample IDs in {.arg internalStandards} do not match assays.",
                "i" = "Align columns so both tables share identical IDs."
            ))
        }
        return(.matchISAssayNames(
            methods::as(isInput, "SummarizedExperiment"), layerNames, verbose
        ))
    }
    if (is.matrix(isInput)) {
        mat <- .applyMissingEncoding(isInput, missingAs)
        if (!identical(colnames(mat), sampleNames)) {
            shownNames <- .formatExamples(sampleNames)
            .mastroAbort(c(
                "Columns of {.arg internalStandards} must match sample IDs.",
                "i" = .cliLiteral(sprintf("Expected IDs: %s.", shownNames))
            ))
        }
        isAssays <- stats::setNames(
            replicate(length(layerNames), mat, simplify = FALSE),
            layerNames
        )
        return(SummarizedExperiment::SummarizedExperiment(assays = isAssays))
    }
    .mastroAbort(
        "{.arg internalStandards} must be a matrix or SummarizedExperiment."
    )
}

.announceOptionalMetadata <- function(x, verbose) {
    if (!isTRUE(verbose)) {
        return(invisible(NULL))
    }
    cd <- SummarizedExperiment::colData(x)
    rd <- SummarizedExperiment::rowData(x)
    notes <- character()
    if (!"sampleType" %in% colnames(cd)) {
        notes <- c(notes, paste(
            "No `sampleType` column supplied: treating all", ncol(x),
            "samples as 'study' samples (set colData(x)$sampleType to",
            "declare pooled QCs or blanks)."
        ))
    }
    if (!"batch" %in% colnames(cd)) {
        notes <- c(
            notes,
            "No `batch` column supplied: treating the run as a single batch."
        )
    }
    if (!"ionMode" %in% colnames(rd)) {
        notes <- c(notes, paste(
            "No `ionMode` column supplied: treating all features as one",
            "ion mode (set rowData(x)$ionMode to 'positive' or 'negative')."
        ))
    }
    if (length(notes) > 0L) {
        .mastroInform(stats::setNames(notes, rep("i", length(notes))), verbose)
    }
}

## Says, once, that a log scale was declared without its base, and how to
## record it (methods whose log-scale form needs the base will ask for it).
.announceUnknownLogBase <- function(scale, logBase, layerName, verbose) {
    if (!scale %in% .logLikeScales || !is.null(logBase)) {
        return(invisible(NULL))
    }
    .mastroInform(
        c("i" = paste(
            "The values are declared as {scale}, but the base of the",
            "logarithm is not recorded. Pass {.code logBase = 2} (or 10,",
            "or {.code exp(1)}), or set it later with {.code declareLayer(x,",
            "\"{layerName}\", scale = \"{scale}\", logBase = 2)}."
        )),
        verbose = verbose
    )
}

.checkConstructorArgs <- function(scale, platform, logBase = NULL) {
    validScale <- is.character(scale) && length(scale) == 1L &&
        scale %in% .validDataScales
    if (!validScale) {
        .mastroAbort(
            "{.arg scale} must be one of {.val {(.validDataScales)}}."
        )
    }
    .checkLogBaseArg(scale, logBase)
    if (!is.null(platform)) {
        validPlat <- is.character(platform) && length(platform) == 1L &&
            platform %in% .validPlatforms
        if (!validPlat) {
            .mastroAbort(
                "{.arg platform} must be {.val {(.validPlatforms)}} or NULL."
            )
        }
    }
}

.attachISExperiment <- function(sce, isExp, ionMode) {
    if (is.null(isExp)) {
        return(sce)
    }
    isRd <- SummarizedExperiment::rowData(isExp)
    if (!is.null(ionMode) && !"ionMode" %in% colnames(isRd)) {
        SummarizedExperiment::rowData(isExp)$ionMode <- rep(
            as.character(ionMode), nrow(isExp)
        )
    }
    SingleCellExperiment::altExp(sce, "internal_standards") <- isExp
    sce
}

## The words for the two kinds of metadata: the argument, one of its rows,
## and the dimension of the values its rows describe.
.metadataKinds <- list(
    features = list(arg = "rowData", unit = "feature", side = "rows"),
    samples = list(arg = "colData", unit = "sample", side = "columns")
)

## Metadata whose row names name the features (rows of the values) or the
## samples (columns) in another order are put in the order of the values,
## with a message; row names that are not the names of the values stop.
## Metadata without row names, values without names, and duplicated names
## are left to the object validator. `what`: "features" or "samples".
.alignMetadataRows <- function(meta, ids, what, verbose) {
    metaIds <- rownames(meta)
    if (is.null(metaIds) || is.null(ids) || identical(metaIds, ids)) {
        return(meta)
    }
    kind <- .metadataKinds[[what]]
    onlyMeta <- setdiff(metaIds, ids)
    onlyValues <- setdiff(ids, metaIds)
    if (length(onlyMeta) > 0L || length(onlyValues) > 0L) {
        .abortMetadataIds(kind, what, onlyMeta, onlyValues)
    }
    if (anyDuplicated(metaIds) || length(metaIds) != length(ids)) {
        return(meta)
    }
    .mastroInform(
        c("i" = .cliLiteral(sprintf(
            "The rows of `%s` were put in the order of the %s of `assays`,%s",
            kind$arg, kind$side, sprintf(" matched by %s name.", kind$unit)
        ))),
        verbose = verbose
    )
    meta[match(ids, metaIds), , drop = FALSE]
}

.abortMetadataIds <- function(kind, what, onlyMeta, onlyValues) {
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "The row names of `%s` do not name the %s of `assays`.",
                kind$arg, what
            )),
            "x" = if (length(onlyMeta) > 0L) {
                .cliLiteral(sprintf(
                    "Only in `%s` (%d): %s.", kind$arg, length(onlyMeta),
                    .formatExamples(onlyMeta)
                ))
            },
            "x" = if (length(onlyValues) > 0L) {
                .cliLiteral(sprintf(
                    "Only in the %s of `assays` (%d): %s.", kind$side,
                    length(onlyValues), .formatExamples(onlyValues)
                ))
            },
            "i" = .cliLiteral(sprintf(
                "Give `%s` one row per %s, named as the %s of `assays`.",
                kind$arg, kind$unit, kind$side
            ))
        ),
        class = "mastro_error_input"
    )
}

.constructorMetadata <- function(
    firstMat, rowData, colData, ionMode, verbose = TRUE
) {
    rd <- if (is.null(rowData)) {
        S4Vectors::DataFrame(row.names = rownames(firstMat))
    } else {
        .alignMetadataRows(
            S4Vectors::DataFrame(rowData), rownames(firstMat), "features",
            verbose
        )
    }
    cd <- if (is.null(colData)) {
        S4Vectors::DataFrame(row.names = colnames(firstMat))
    } else {
        .alignMetadataRows(
            S4Vectors::DataFrame(colData), colnames(firstMat), "samples",
            verbose
        )
    }
    if (!is.null(ionMode)) {
        rd$ionMode <- rep(as.character(ionMode), nrow(firstMat))
    }
    list(rowData = rd, colData = cd)
}

## The one constructor path. `MastroExperiment()` calls it with `status =
## "derive"`: the value-status record is derived from the first assay as
## supplied and `missingAs` (`.deriveValueStatus()`). A reader that knows
## what each cell was passes `status`, a character matrix of labels with the
## dimensions and the row and column names of the first assay, "measured"
## exactly where the encoded values hold a number (`.readyValueStatus()`
## checks it). The record is stored after the value layers; the internal
## standards get none.
.buildMastroExperiment <- function(
    assays, rowData = NULL, colData = NULL, internalStandards = NULL,
    scale = "linear", steps = character(), missingAs = "NA",
    platform = NULL, ionMode = NULL, logBase = NULL, verbose = TRUE,
    status = "derive"
) {
    .checkConstructorArgs(scale, platform, logBase)
    prepared <- .prepareAssayList(assays, missingAs)
    assayList <- prepared$assays
    firstMat <- assayList[[1L]]
    record <- if (identical(status, "derive")) {
        .deriveValueStatus(prepared$firstValues, missingAs)
    } else {
        .readyValueStatus(status, firstMat)
    }
    meta <- .constructorMetadata(
        firstMat, rowData, colData, ionMode, verbose = verbose
    )
    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = c(assayList, stats::setNames(list(record), .valueStatusName)),
        rowData = meta$rowData,
        colData = meta$colData
    )
    isExp <- .prepareInternalStandards(
        internalStandards, colnames(sce), names(assayList), missingAs, verbose
    )
    sce <- .attachISExperiment(sce, isExp, ionMode)
    .validateMastro(sce)
    obj <- methods::new("MastroExperiment", sce)
    obj <- .initializeMastroRecord(
        obj,
        layerNames = names(assayList),
        scale = scale,
        steps = steps,
        missingAs = missingAs,
        platform = platform,
        logBase = logBase
    )
    .announceOptionalMetadata(obj, verbose)
    .announceUnknownLogBase(scale, logBase, names(assayList)[1L], verbose)
    obj
}

## One classed warning when the first assay of linear values holds zeros
## that were kept as measured values because nothing declared what they
## mean. `MastroExperiment()` calls it when `missingAs` was not given and
## `asMastro()` when it derives the value-status record of an external
## object (`fromSE = TRUE`, worded for a function without `missingAs`).
## The readers never call it: they stop on undeclared zeros.
.warnZerosKeptMeasured <- function(x, fromSE = FALSE) {
    first <- as.matrix(SummarizedExperiment::assay(
        x, 1L, withDimnames = FALSE
    ))
    isZero <- !is.na(first) & first == 0
    nZero <- sum(isZero)
    if (nZero == 0L) {
        return(invisible(NULL))
    }
    nFeature <- sum(MatrixGenerics::rowAnys(isZero)) # nolint
    advice <- if (fromSE) {
        paste(
            "If the zeros mark compounds that were not detected, build the",
            "object with {.fn MastroExperiment} and",
            "{.code missingAs = \"zero\"} instead; if they are real",
            "measurements, no change is needed."
        )
    } else {
        paste(
            "Declare what the zeros mean: {.code missingAs = \"zero\"} if",
            "they mark compounds that were not detected, or",
            "{.code missingAs = \"NA\"} if they are real measurements."
        )
    }
    .mastroWarn(
        c(
            paste(
                "{nZero} cell{?s} in {nFeature} feature{?s} of the first",
                "assay {cli::qty(nZero)}hold{?s/} zero; {?it was/they were}",
                "kept as {?a /}measured value{?s}."
            ),
            "i" = paste(
                "A zero kept as a measured value still counts as not",
                "detected in detection rates, and a log transformation of",
                "these values needs an offset."
            ),
            "i" = advice
        ),
        class = "mastro_warning_assumption"
    )
}

#' Create a MastroExperiment object
#'
#' Constructs a `MastroExperiment` container (extending `SingleCellExperiment`)
#' from one or more feature-by-sample intensity matrices, optional feature and
#' sample metadata, and optional internal standards. Only the feature matrix is
#' required; optional metadata columns (`sampleType`, `injectionOrder`,
#' `batch`, `ionMode`) are validated when present and enable methods that
#' depend on them.
#'
#' @param assays A numeric matrix (features in rows, samples in columns, with
#'     unique row and column names) or a named list of such matrices. A single
#'     unnamed matrix is stored under layer `"raw"`. The name `"valueStatus"`
#'     is reserved for the record of what each value was (`valueStatus()`).
#'     A table that holds text (a character matrix, or a data frame inside
#'     `assays = list(...)`) is read cell by cell: empty cells, `NA`, and
#'     `NaN` are missing values, and plain decimal numbers are read as
#'     numbers. `Inf`, hexadecimal text such as `0x1A`, and any other text
#'     stop with a list of those texts and how often each occurs. The numbers
#'     of a data frame's numeric columns are kept as they are. In such a
#'     message a date is shown as `YYYY-MM-DD`, a date-time as
#'     `YYYY-MM-DD HH:MM:SS` (whole seconds; the date alone at midnight) and
#'     a logical as `TRUE` / `FALSE`.
#' @param rowData Optional `data.frame` or `DataFrame` of per-feature metadata
#'     aligned to the rows of `assays`. Rows with row names are matched to
#'     the features by name, as `colData` to the samples; rows without row
#'     names are taken in order.
#' @param colData Optional `data.frame` or `DataFrame` of per-sample metadata
#'     aligned to the columns of `assays`. Rows with row names are matched to
#'     the samples by name (a sample sheet in another order is put in the
#'     order of the columns, with a message); rows without row names are
#'     taken in order. Row names that are not the sample names stop with
#'     an error that lists the names found on one side only.
#' @param internalStandards Optional numeric matrix or `SummarizedExperiment`
#'     holding internal-standard measurements across the exact same samples,
#'     stored in `altExp(x, "internal_standards")`. A matrix that holds text
#'     is checked like the values in `assays`. A `SummarizedExperiment`
#'     needs one assay per layer in `assays`, under the same names; a single
#'     assay given for a single layer is renamed to match, with a message.
#' @param scale Character string declaring the value scale of the initial
#'     layer(s): `"linear"` (default), `"log"`, or `"logRatio"`.
#' @param steps Character vector naming any upstream processing steps already
#'     applied before import (e.g. `"normalized"`, `"driftCorrected"`). They
#'     are recorded with the layer. The functions that read a recorded step
#'     then refuse, warn or adapt as their own help pages say: for example,
#'     a log transformation of a layer declared `"transformed"` stops unless
#'     `allowInvalidOrder = TRUE`. Not every function checks its own step: a
#'     second `correctDrift()` on a layer declared `"driftCorrected"` runs.
#'     Any name is stored as given: only `readTable()` and `readTemplate()`
#'     validate step names against the ones MastroLab reads (see `steps` in
#'     `?readTable`).
#' @param missingAs Character string declaring how missing values are encoded
#'     in `assays`: `"NA"` (default), `"zero"`, or `"nonPositive"`. `"zero"`
#'     converts 0 to `NA`, and `"nonPositive"` converts <= 0 to `NA`. The
#'     converted cells of the first assay are recorded as `"notDetected"` in
#'     `valueStatus(x)`, its gaps as `"missing"`. When `missingAs` is not
#'     given and the first assay holds zeros on the linear scale, the zeros
#'     are kept as measured values and a warning gives their number. A zero
#'     stored as a measured value still counts as not detected in the
#'     detection rates of `qcMetrics()`.
#' @param platform Optional character string naming the analytical platform:
#'     `"LC-MS"`, `"GC-MS"`, or `"NMR"`.
#' @param ionMode Optional character string (`"positive"` or `"negative"`)
#'     applied to `rowData$ionMode` when every feature comes from one mode.
#' @param logBase Optional number: the base of the logarithm when `scale` is
#'     `"log"` or `"logRatio"` (for example 2, 10, or `exp(1)`). It is
#'     recorded with the layer (`layers(x)$logBase`) for methods whose
#'     log-scale form depends on it; `NULL` (default) leaves it unrecorded.
#' @inheritParams mastroParams
#' @param verbose Logical scalar (`TRUE` by default for `MastroExperiment()`;
#'     `FALSE` by default for `updateObject()`); when `FALSE`, progress and
#'     summary messages are suppressed while warnings remain visible.
#'
#' @return A validated `MastroExperiment` object with its initial layer state
#'     and construction provenance recorded in `metadata(x)$mastroRecord`,
#'     and the record of what each value of the first assay was
#'     (`valueStatus()`).
#'
#' @section What it needs:
#' - Required: `assays`, a numeric matrix (features x samples) with unique,
#'   non-empty row names and column names.
#' - Optional: `colData` (`sampleType`, `injectionOrder`, `batch`, and
#'   measured sample factors), `rowData` (`ionMode`, `lipidClass`), and
#'   `internalStandards`. When omitted, every sample is
#'   treated as a `"study"` sample in one batch and one ion mode, and QC- or
#'   IS-requiring methods explain what to add.
#'
#' @family object
#' @seealso `asMastro()`, `layers()`, `provenance()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' mat <- matrix(
#'     c(100, 120, 95, 210, 190, 205),
#'     nrow = 2,
#'     dimnames = list(c("M1", "M2"), c("S1", "S2", "QC1"))
#' )
#' sMeta <- data.frame(
#'     sampleType = c("study", "study", "pooledQC"),
#'     row.names = c("S1", "S2", "QC1")
#' )
#' x <- MastroExperiment(mat, colData = sMeta)
#' x
MastroExperiment <- function(
    assays,
    rowData = NULL,
    colData = NULL,
    internalStandards = NULL,
    scale = "linear",
    steps = character(),
    missingAs = "NA",
    platform = NULL,
    ionMode = NULL,
    logBase = NULL,
    verbose = TRUE
) {
    obj <- .buildMastroExperiment(
        assays, rowData = rowData, colData = colData,
        internalStandards = internalStandards, scale = scale, steps = steps,
        missingAs = missingAs, platform = platform, ionMode = ionMode,
        logBase = logBase, verbose = verbose, status = "derive"
    )
    if (missing(missingAs) && identical(scale, "linear")) {
        .warnZerosKeptMeasured(obj)
    }
    obj
}

## One line counting the labels of the value-status record, in the order of
## `.valueStatusLabels`; none when every cell was measured.
.formatValueStatusLine <- function(object) {
    vs <- .valueStatusOf(object)
    counts <- tabulate(
        match(vs, .valueStatusLabels), nbins = length(.valueStatusLabels)
    )
    shown <- counts > 0L
    if (!any(shown[-1L])) {
        return(character())
    }
    sprintf(
        "value status: %s",
        paste(counts[shown], .valueStatusLabels[shown], collapse = ", ")
    )
}

#' @rdname MastroExperiment
#' @importFrom methods show
#' @export
methods::setMethod("show", "MastroExperiment", function(object) {
    rd <- SummarizedExperiment::rowData(object)
    cd <- SummarizedExperiment::colData(object)
    nExFeat <- if ("excluded" %in% colnames(rd)) sum(rd$excluded) else 0L
    nExSamp <- if ("excluded" %in% colnames(cd)) sum(cd$excluded) else 0L
    hasIS <- "internal_standards" %in% .altExpNamesFast(object)
    nIS <- if (hasIS) {
        nrow(.readStandardsUnchecked(object, withDimnames = FALSE))
    } else {
        0L
    }
    anames <- .dataAssayNames(object)
    cat("class: MastroExperiment\n")
    cat(sprintf(
        "features: %d (%d active, %d excluded) | internal standards: %d\n",
        nrow(object), nrow(object) - nExFeat, nExFeat, nIS
    ))
    cat(sprintf(
        "samples: %d (%d active, %d excluded)\n",
        ncol(object), ncol(object) - nExSamp, nExSamp
    ))
    if ("sampleType" %in% colnames(cd)) {
        counts <- table(cd$sampleType)
        rolesText <- paste(
            names(counts), as.integer(counts),
            sep = ": ", collapse = ", "
        )
        cat("sample roles:", rolesText, "\n")
    }
    cat(sprintf(
        "layers (%d): %s\n",
        length(anames), paste(anames, collapse = ", ")
    ))
    vsLine <- .formatValueStatusLine(object)
    if (length(vsLine) > 0L) {
        cat(vsLine, "\n", sep = "")
    }
    rNames <- .reducedDimNamesFast(object)
    if (length(rNames) > 0L) {
        cat("embeddings:", paste(rNames, collapse = ", "), "\n")
    }
})

.trimEmbeddingsAndGraphs <- function(out, rowsChanged, colsChanged) {
    if (rowsChanged) {
        keepRows <- rownames(out)
        for (nm in .reducedDimNamesFast(out)) {
            emb <- SingleCellExperiment::reducedDim(out, nm)
            if (methods::is(emb, "LinearEmbeddingMatrix")) {
                fl <- SingleCellExperiment::featureLoadings(emb)
                if (!is.null(rownames(fl)) && all(keepRows %in% rownames(fl))) {
                    SingleCellExperiment::featureLoadings(emb) <-
                        fl[keepRows, , drop = FALSE]
                    SingleCellExperiment::reducedDim(out, nm) <- emb
                }
            }
        }
    }
    if (colsChanged && length(.colPairNamesFast(out)) > 0L) {
        SingleCellExperiment::colPairs(out) <- S4Vectors::SimpleList()
    }
    out
}

#' @rdname MastroExperiment
#' @param i,j Row (feature) and column (sample) subset indices.
#' @param ... For `[`, additional subset arguments passed to
#'     `SingleCellExperiment`; for `cbind()` and `rbind()`, the objects to
#'     bind.
#' @param drop Logical scalar passed to `SingleCellExperiment` (`FALSE`).
#' @export
methods::setMethod(
    "[",
    c("MastroExperiment", "ANY", "ANY"),
    function(x, i, j, ..., drop = FALSE) {
        oldRows <- rownames(x)
        oldCols <- colnames(x)
        out <- methods::callNextMethod()
        rowsChanged <- !identical(rownames(out), oldRows)
        colsChanged <- !identical(colnames(out), oldCols)
        if (!rowsChanged && !colsChanged) {
            return(out)
        }
        out <- .trimEmbeddingsAndGraphs(out, rowsChanged, colsChanged)
        rec <- S4Vectors::metadata(out)$mastroRecord
        if (!is.null(rec) && !is.null(rec$processedSets)) {
            for (ln in names(rec$processedSets)) {
                rec$processedSets[[ln]]$features <- intersect(
                    rec$processedSets[[ln]]$features, rownames(out)
                )
                rec$processedSets[[ln]]$samples <- intersect(
                    rec$processedSets[[ln]]$samples, colnames(out)
                )
            }
            S4Vectors::metadata(out)$mastroRecord <- rec
        }
        out
    }
)

.abortUnsupportedRename <- function() {
    .mastroAbort(
        c(
            paste(
                "Renaming features or samples directly on a",
                "{.cls MastroExperiment} is not supported."
            ),
            "x" = paste(
                "Direct `rownames<-`, `colnames<-`, or `dimnames<-` edits",
                "invalidate recorded provenance, `processedSets`, internal",
                "standards, and cached model fits."
            ),
            "i" = paste(
                "Rename rows/columns on the input matrix or",
                "{.cls SummarizedExperiment} before calling",
                "{.fn MastroExperiment} or {.fn asMastro}."
            )
        ),
        class = "mastro_error_input"
    )
}

#' @rdname MastroExperiment
#' @param value Replacement dimnames (direct renaming is refused on recorded
#'     `MastroExperiment` objects to protect provenance and cached fits).
#' @export
methods::setReplaceMethod(
    "dimnames",
    c("MastroExperiment", "list"),
    function(x, value) {
        hasRec <- !is.null(S4Vectors::metadata(x)$mastroRecord)
        changed <- !identical(value[[1L]], rownames(x)) ||
            !identical(value[[2L]], colnames(x))
        if (hasRec && changed) {
            .abortUnsupportedRename()
        }
        methods::callNextMethod()
    }
)

#' @rdname MastroExperiment
#' @export
methods::setReplaceMethod(
    "dimnames",
    c("MastroExperiment", "NULL"),
    function(x, value) {
        .abortUnsupportedRename()
    }
)

## `cbind()` and `rbind()` of MastroExperiment objects stop: each object keeps
## its processing record in `metadata()`, and the methods inherited from
## SummarizedExperiment would join the values without joining the records.
.abortBindRefused <- function(fn) {
    .mastroAbort(
        c(
            sprintf(
                "{.fn %s} cannot join {.cls MastroExperiment} objects.", fn
            ),
            "x" = paste(
                "Binding would lose the processing record of the objects",
                "(their layers, steps, exclusions and provenance), which",
                "every function of MastroLab reads."
            ),
            "i" = paste(
                "To join the positive and negative ion-mode tables of one",
                "study, use {.fn combineIonModes}."
            ),
            "i" = paste(
                "To join other tables, join the values and the sample and",
                "feature tables first, then import the joined table again,",
                "for example with {.fn readTable} or {.fn MastroExperiment}."
            )
        ),
        class = "mastro_error_input"
    )
}

#' @rdname MastroExperiment
#' @param deparse.level Not used: `cbind()` and `rbind()` of
#'     `MastroExperiment` objects stop.
#' @section Joining objects:
#' `cbind()` and `rbind()` of `MastroExperiment` objects stop with an
#' error, because the joined object would carry processing records that do
#' not describe it. Positive and negative ion-mode tables of one study are
#' joined with `combineIonModes()`; other tables are joined before import
#' and the joined table is imported again. Subsetting with `[` keeps the
#' record. The refusal is certain only when every object given is a
#' `MastroExperiment`. When an object of another class comes first, for
#' example a `SingleCellExperiment`, the method of that class runs and
#' returns an object of that class, with a warning about multiple matching
#' methods. `combineCols()` and `combineRows()` are not refused either; they
#' return a `SingleCellExperiment` or a `RangedSummarizedExperiment` without
#' the processing record, not a `MastroExperiment`.
#' @importFrom BiocGenerics cbind rbind
#' @export
methods::setMethod(
    "cbind",
    "MastroExperiment",
    function(..., deparse.level = 1) { # nolint: object_name_linter.
        .abortBindRefused("cbind")
    }
)

#' @rdname MastroExperiment
#' @export
methods::setMethod(
    "rbind",
    "MastroExperiment",
    function(..., deparse.level = 1) { # nolint: object_name_linter.
        .abortBindRefused("rbind")
    }
)

#' @rdname MastroExperiment
#' @param object A `MastroExperiment` object.
#' @importFrom BiocGenerics updateObject
#' @export
methods::setMethod(
    "updateObject",
    "MastroExperiment",
    function(object, ..., verbose = FALSE) {
        ## The parent classes first. SingleCellExperiment's method returns
        ## at once when its own representation is current. It is called
        ## directly: `callNextMethod()` rebuilds its method table entry at
        ## every call (milliseconds), and SingleCellExperiment's accessors
        ## call `updateObject()` at every access.
        parentUpdate <- methods::selectMethod(
            "updateObject", "SingleCellExperiment"
        )
        object <- parentUpdate(object, ..., verbose = verbose)
        rec <- S4Vectors::metadata(object)$mastroRecord
        isCurrent <- is.null(rec) ||
            identical(rec$formatVersion, .currentFormatVersion)
        if (isCurrent) {
            return(object)
        }
        .upgradeMastroRecord(object, verbose = verbose)
    }
)
