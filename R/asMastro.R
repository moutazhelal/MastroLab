#' @include convert.R
NULL

## Entry validation and conversion from SummarizedExperiment back to
## MastroExperiment.

.subsetExportedAltExp <- function(ae, sampleIds, exportSampleNames) {
    if (!is.null(colnames(ae)) && all(sampleIds %in% colnames(ae))) {
        return(ae[, sampleIds])
    }
    canMatchPos <- !is.null(exportSampleNames) &&
        length(exportSampleNames) == ncol(ae) &&
        all(sampleIds %in% exportSampleNames)
    if (canMatchPos) {
        idx <- match(sampleIds, exportSampleNames)
        return(ae[, idx])
    }
    .mastroAbort(
        "Cannot align exported alternate experiment columns to sample IDs.",
        class = "mastro_error_input"
    )
}

.resolvePackedEmbCols <- function(exportInfo) {
    hasEmb <- length(exportInfo$embeddings) > 0L
    packedCols <- exportInfo$packedCols
    if (!is.null(packedCols)) {
        return(list(scores = packedCols$scores, loadings = packedCols$loadings))
    }
    if (hasEmb) {
        return(list(scores = "reducedDims", loadings = "loadings"))
    }
    list(scores = NULL, loadings = NULL)
}

.restoreExportedEmbeddings <- function(obj, exportInfo, scores, loadings) {
    for (nm in names(exportInfo$embeddings)) {
        info <- exportInfo$embeddings[[nm]]
        if (identical(info$type, "linear")) {
            SingleCellExperiment::reducedDim(obj, nm) <-
                SingleCellExperiment::LinearEmbeddingMatrix(
                    sampleFactors = scores[[nm]],
                    featureLoadings = loadings[[nm]],
                    factorData = info$perComponent
                )
        } else {
            SingleCellExperiment::reducedDim(obj, nm) <- do.call(
                SingleCellExperiment::reduced.dim.matrix,
                c(list(scores[[nm]]), info$settings)
            )
        }
    }
    obj
}

.restoreExportedAltExps <- function(obj, exportInfo) {
    if (!is.null(exportInfo$internalStandards)) {
        isSub <- .subsetExportedAltExp(
            exportInfo$internalStandards, colnames(obj), exportInfo$sampleNames
        )
        SingleCellExperiment::altExp(obj, "internal_standards") <- isSub
    }
    for (nm in names(exportInfo$extraAltExps)) {
        aeSub <- .subsetExportedAltExp(
            exportInfo$extraAltExps[[nm]],
            colnames(obj),
            exportInfo$sampleNames
        )
        SingleCellExperiment::altExp(obj, nm) <- aeSub
    }
    obj
}

.trimExportedProcessedSets <- function(obj) {
    rec <- S4Vectors::metadata(obj)$mastroRecord
    if (is.null(rec) || is.null(rec$processedSets)) {
        return(obj)
    }
    for (ln in names(rec$processedSets)) {
        rec$processedSets[[ln]]$features <- intersect(
            rec$processedSets[[ln]]$features, rownames(obj)
        )
        rec$processedSets[[ln]]$samples <- intersect(
            rec$processedSets[[ln]]$samples, colnames(obj)
        )
    }
    S4Vectors::metadata(obj)$mastroRecord <- rec
    obj
}

.unpackExportedSE <- function(se) {
    meta <- S4Vectors::metadata(se)
    exportInfo <- meta$mastroExport
    meta$mastroExport <- NULL
    samples <- SummarizedExperiment::colData(se)
    features <- SummarizedExperiment::rowData(se)
    cols <- .resolvePackedEmbCols(exportInfo)
    scores <- if (!is.null(cols$scores)) samples[[cols$scores]] else NULL
    loadings <- if (!is.null(cols$loadings)) features[[cols$loadings]] else NULL
    if (!is.null(cols$scores) && cols$scores %in% colnames(samples)) {
        samples[[cols$scores]] <- NULL
    }
    if (!is.null(cols$loadings) && cols$loadings %in% colnames(features)) {
        features[[cols$loadings]] <- NULL
    }

    sce <- SingleCellExperiment::SingleCellExperiment(
        assays = SummarizedExperiment::assays(se),
        rowData = features,
        colData = samples,
        metadata = meta
    )
    .checkIncomingValueStatus(sce)
    obj <- methods::new("MastroExperiment", sce)
    obj <- .restoreExportedEmbeddings(obj, exportInfo, scores, loadings)
    obj <- .restoreExportedAltExps(obj, exportInfo)
    obj <- .trimExportedProcessedSets(obj)
    .ensureValueStatus(obj)
}

.ensureDefaultAssayNames <- function(se) {
    anames <- SummarizedExperiment::assayNames(se)
    nAssays <- length(SummarizedExperiment::assays(se))
    if (nAssays == 0L) {
        .mastroAbort(c(
            "Input {.cls SummarizedExperiment} has no assays.",
            "i" = "Add at least one numeric feature-by-sample matrix first."
        ))
    }
    if (is.null(anames) || any(!nzchar(anames))) {
        if (nAssays == 1L) {
            SummarizedExperiment::assayNames(se) <- "raw"
        } else {
            .mastroAbort(c(
                "All assays in {.arg x} must be named.",
                "i" = "Set {.code assayNames(x)} before calling asMastro()."
            ))
        }
    }
    se
}

.checkRecordIntegrity <- function(x) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    missingLayers <- is.null(rec) || !is.list(rec) || is.null(rec$layers) ||
        nrow(rec$layers) == 0L
    if (missingLayers) {
        .mastroAbort(c(
            "{.arg x} has no MastroLab layer record in {.code metadata(x)}.",
            "i" = paste(
                "Declare the scale first: {.code x <- asMastro(x, scale =",
                "\"linear\")} for raw intensities, or {.code x <- asMastro(x,",
                "scale = \"log\", logBase = 2)} for log2 values (add",
                "{.code steps = \"normalized\"} if already normalized)."
            )
        ))
    }
    anames <- .dataAssayNames(x)
    orphanRows <- setdiff(rec$layers$name, anames)
    if (length(orphanRows) > 0L) {
        .mastroAbort(c(
            "Layer record lists missing assay(s): {.val {orphanRows}}.",
            "i" = "Use {.fn dropLayers} rather than deleting assays directly."
        ))
    }
    ## Every parent exists and no layer is its own ancestor;
    ## `.lineageNames()` stops with the reason otherwise.
    full <- .fullLayerTable(x)
    for (nm in full$name[!is.na(full$parent)]) {
        .lineageNames(full, nm)
    }
    x
}

.asMastro <- function(x, requireRecord = TRUE) {
    if (methods::is(x, "MastroExperiment")) {
        ## Refreshes parent S4 slots and rejects unsupported record formats.
        x <- BiocGenerics::updateObject(x, verbose = FALSE, check = FALSE)
        .validateMastro(x)
        if (isTRUE(requireRecord)) {
            .checkRecordIntegrity(x)
        }
        return(.logManualSubset(x))
    }
    if (methods::is(x, "SummarizedExperiment")) {
        x <- .convertToMastro(x, verbose = FALSE, warnZeros = FALSE)
        if (isTRUE(requireRecord)) {
            .checkRecordIntegrity(x)
        }
        return(.logManualSubset(x))
    }
    .mastroAbort(paste(
        "{.arg x} must be a {.cls MastroExperiment} or",
        "{.cls SummarizedExperiment}, not {.cls {class(x)}}."
    ))
}

.upgradeExistingMastro <- function(x, scale, steps, verbose, logBase = NULL) {
    x <- BiocGenerics::updateObject(x, verbose = FALSE)
    .validateMastro(x)
    x <- .ensureValueStatus(x)
    if (!is.null(scale)) {
        known <- S4Vectors::metadata(x)$mastroRecord$layers$name
        for (nm in setdiff(.dataAssayNames(x), known)) {
            x <- declareLayer(
                x, nm, scale = scale, steps = steps, logBase = logBase,
                verbose = verbose
            )
        }
    }
    x
}

## An external object that already carries internal standards must have
## them for every layer being declared (as `declareLayer()` requires).
.checkExternalISLayers <- function(obj) {
    if (!"internal_standards" %in% .altExpNamesFast(obj)) {
        return(invisible(NULL))
    }
    isNames <- SummarizedExperiment::assayNames(
        .readStandardsUnchecked(obj, withDimnames = FALSE)
    )
    lacking <- setdiff(.dataAssayNames(obj), isNames)
    if (length(lacking) > 0L) {
        .abortMissingISValues(lacking[1L])
    }
    invisible(NULL)
}

.initExternalMastroRecord <- function(
    obj, scale, steps, platform, verbose, logBase = NULL
) {
    if (!is.null(S4Vectors::metadata(obj)$mastroRecord)) {
        return(obj)
    }
    if (!is.null(scale)) {
        .checkConstructorArgs(scale, platform, logBase)
        .checkExternalISLayers(obj)
        obj <- .initializeMastroRecord(
            obj,
            layerNames = .dataAssayNames(obj),
            scale = scale,
            steps = steps,
            platform = platform,
            verb = "asMastro",
            logBase = logBase
        )
        .announceOptionalMetadata(obj, verbose)
        .announceUnknownLogBase(
            scale, logBase, .dataAssayNames(obj)[1L], verbose
        )
        return(obj)
    }
    S4Vectors::metadata(obj)$mastroRecord <- list(
        formatVersion = .currentFormatVersion,
        platform = platform,
        missingEncoding = "NA",
        layers = .emptyLayersTable(),
        droppedLayers = .emptyLayersTable(),
        processedSets = list(),
        dimnames = list(features = rownames(obj), samples = colnames(obj)),
        provenance = list(),
        results = list()
    )
    obj
}

#' Convert a SummarizedExperiment to a MastroExperiment
#'
#' Validates an existing `MastroExperiment` or restores one exported by
#' `asSummarizedExperiment()`. Also converts any external `SummarizedExperiment`
#' (for example output from `xcms::quantify()`) into a `MastroExperiment`. When
#' converting an external object, supply `scale` and any already-applied `steps`
#' so MastroLab records the layer's state before processing.
#'
#' The record of what each value was (`valueStatus()`) comes along. An
#' object carrying a valid character assay `"valueStatus"` (for example one
#' exported by `asSummarizedExperiment()`) keeps it, while an invalid one
#' stops with an error. An object without one gets a record derived from its
#' first assay (a number is `"measured"`, a gap `"missing"`). It is never
#' declared a layer. A record that comes with the object is checked for its
#' shape and its labels only; it is not compared with the values. When a
#' derived record keeps zeros of linear (or not yet declared) values as
#' measured values, a warning gives their number. For zeros that mark
#' compounds that were not detected, build the object with
#' `MastroExperiment(missingAs = "zero")` instead, which records them as not
#' detected; an `NA` in the assay would be recorded as missing.
#'
#' @inheritParams mastroParams
#' @param scale Optional character string (`"linear"`, `"log"`, or
#'     `"logRatio"`) declaring the scale of external `SummarizedExperiment`
#'     assays. When `NULL` on an external object, the assays remain undeclared
#'     until `declareLayer()` or `asMastro(x, scale = ...)` is called.
#' @param steps Character vector naming upstream steps already applied to
#'     external assays (e.g. `"normalized"`). Any name is stored as given:
#'     only `readTable()` and `readTemplate()` validate step names (see
#'     `?readTable`).
#' @param platform Optional character string (`"LC-MS"`, `"GC-MS"`, `"NMR"`).
#' @param ionMode Optional character string (`"positive"` or `"negative"`)
#'     setting `rowData(x)$ionMode` when absent.
#' @param logBase Optional number: the base of the logarithm when `scale` is
#'     `"log"` or `"logRatio"` (see `MastroExperiment()`).
#'
#' @return A validated `MastroExperiment` object.
#'
#' @section What it needs:
#' A `MastroExperiment` or `SummarizedExperiment` with unique feature row names,
#' unique sample column names, and numeric assay matrices.
#'
#' @family object
#' @seealso `MastroExperiment()`, `asSummarizedExperiment()`, `declareLayer()`,
#'     and `vignette("getting-started", package = "MastroLab")`.
#' @export
#' @examples
#' se <- SummarizedExperiment::SummarizedExperiment(
#'     assays = list(raw = matrix(
#'         c(10, 20, 30, 40), 2,
#'         dimnames = list(c("F1", "F2"), c("S1", "S2"))
#'     ))
#' )
#' x <- asMastro(se, scale = "linear")
#' layers(x)
asMastro <- function(
    x,
    scale = NULL,
    steps = character(),
    platform = NULL,
    ionMode = NULL,
    logBase = NULL,
    verbose = TRUE
) {
    .convertToMastro(
        x, scale = scale, steps = steps, platform = platform,
        ionMode = ionMode, logBase = logBase, verbose = verbose,
        warnZeros = TRUE
    )
}

## Actionable error before S4 validity when an external SummarizedExperiment
## lacks unique, non-empty feature row names (for example after coercing with
## `as(x, "SummarizedExperiment")`).
.checkExternalRownames <- function(sce) {
    if (.isValidIdVector(rownames(sce), nrow(sce))) {
        return(invisible(NULL))
    }
    .mastroAbort(c(
        "Every feature row in {.arg x} must have a unique, non-empty row name.",
        "i" = paste(
            "Set unique feature IDs with {.code rownames(x) <- ...} before",
            "calling {.fn asMastro}."
        ),
        "i" = paste(
            "To convert a {.cls MastroExperiment} to",
            "{.cls SummarizedExperiment} without dropping row names or",
            "provenance, use {.fn asSummarizedExperiment} rather than",
            "{.code as(x, \"SummarizedExperiment\")}."
        )
    ))
}

## Converts an external SummarizedExperiment into a MastroExperiment,
## deriving `valueStatus` from the first assay unless `x` already carries
## one. `warnZeros`: warn when that derived status record treats zeros of
## linear (or undeclared) values as measured values.
.convertExternalSE <- function(
    x, scale, steps, platform, ionMode, logBase, verbose, warnZeros
) {
    se <- .ensureDefaultAssayNames(x)
    sce <- if (methods::is(se, "SingleCellExperiment")) {
        se
    } else {
        SingleCellExperiment::SingleCellExperiment(
            assays = SummarizedExperiment::assays(se),
            rowData = SummarizedExperiment::rowData(se),
            colData = SummarizedExperiment::colData(se),
            metadata = S4Vectors::metadata(se)
        )
    }
    needsMode <- !is.null(ionMode) &&
        !"ionMode" %in% colnames(SummarizedExperiment::rowData(sce))
    if (needsMode) {
        SummarizedExperiment::rowData(sce)$ionMode <- rep(
            as.character(ionMode), nrow(sce)
        )
    }
    .checkIncomingValueStatus(sce)
    .checkExternalRownames(sce)
    derived <- !.valueStatusName %in% SummarizedExperiment::assayNames(sce)
    obj <- methods::new("MastroExperiment", sce)
    .validateMastro(obj)
    obj <- .ensureValueStatus(obj)
    obj <- .initExternalMastroRecord(
        obj, scale, steps, platform, verbose, logBase
    )
    linearOrUndeclared <- is.null(scale) || identical(scale, "linear")
    if (warnZeros && derived && linearOrUndeclared) {
        .warnZerosKeptMeasured(obj, fromSE = TRUE)
    }
    obj
}

## The conversion behind `asMastro()`. The package's own conversion of an
## object given to one of its functions (`.asMastro()`, `listMethods()`)
## passes `warnZeros = FALSE`: only a conversion the user asked for warns
## about zeros.
.convertToMastro <- function(
    x, scale = NULL, steps = character(), platform = NULL, ionMode = NULL,
    logBase = NULL, verbose = TRUE, warnZeros = TRUE
) {
    if (methods::is(x, "MastroExperiment")) {
        return(.upgradeExistingMastro(x, scale, steps, verbose, logBase))
    }
    if (!methods::is(x, "SummarizedExperiment")) {
        .mastroAbort(paste(
            "{.arg x} must be a {.cls MastroExperiment} or",
            "{.cls SummarizedExperiment}."
        ))
    }
    if (!is.null(S4Vectors::metadata(x)$mastroExport)) {
        obj <- .unpackExportedSE(x)
        obj <- BiocGenerics::updateObject(obj, verbose = FALSE)
        return(.validateMastro(obj))
    }
    .convertExternalSE(
        x, scale, steps, platform, ionMode, logBase, verbose, warnZeros
    )
}
