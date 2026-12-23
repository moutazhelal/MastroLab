#' @include messages.R
NULL

## Internal method registry populated at package installation time.

.registry <- new.env(parent = emptyenv())

.validSteps <- c(
    "drift", "batch", "normalization", "transformation",
    "imputation", "scaling"
)
.validScales <- c("linear", "log", "either", "any")
.validIsModes <- c("sameFactors", "apply", "source", "skip", "none")
.validFitOn <- c("all", "pooledQC", "study")
.validGrades <- c("A", "B", "C", "D", "none")
.validNeeds <- c(
    "pooledQC", "pooledQCPerBatch", "dilutionSeries", "blanks",
    "injectionOrder", "batch", "internalStandards", "lipidClass",
    "measuredFactor", "groupLabels", "positiveValues", "platformNMR"
)
## What a step records in a layer's `steps`, and the scales a layer can be on
## (the declarable ones plus those only a transformation produces).
.validSetFlags <- c(
    "driftCorrected", "batchCorrected", "normalized", "transformed",
    "imputed", "scaled", "atnv"
)
.validLayerScales <- c("linear", "log", "logRatio", "power", "normalScore")
## Whether the values of a method's log-scale form depend on the base of the
## logarithm (field `logFormBase`): "depends" (the default, so a new method
## is never run on a layer of unknown base without a declaration) or "free"
## (the same values in every base; the base may feed a diagnostic only). It
## is read only when the log-scale worker has a `logBase` formal: a worker
## without one is never given the base.
.validLogFormBase <- c("depends", "free")
## Fields every entry must state: a default would decide, without anyone
## choosing, how a method treats the scale, the internal standards, the
## layer state and its evidence.
.requiredRegistryFields <- c("scale", "isMode", "sets", "citation", "evidence")

.checkRegistryField <- function(condition, problem) {
    if (!isTRUE(condition)) {
        stop("Invalid .registerMethod() entry: ", problem, call. = FALSE)
    }
}

.isSingleString <- function(val) {
    is.character(val) && length(val) == 1L && nzchar(val)
}

.validateRegistryCitation <- function(citation) {
    isBib <- inherits(citation, "bibentry")
    .checkRegistryField(
        isBib || .isSingleString(citation),
        "`citation` must be a bibentry() or a non-empty character string."
    )
}

.validateRegistryEvidence <- function(evidence) {
    ok <- is.list(evidence) &&
        .isSingleString(evidence$grade) &&
        evidence$grade %in% .validGrades &&
        .isSingleString(evidence$reviewed)
    .checkRegistryField(
        ok,
        "`evidence` must be list(grade = 'A'..'D'|'none', reviewed = 'date')."
    )
}

.isOneOf <- function(val, vocabulary) {
    .isSingleString(val) && val %in% vocabulary
}

## NULL counts as valid: an entry without `minPooledQC` keeps the default
## minimum (see `.minPooledQC()`). Not `.isWholeNumberAtLeast()` (fitPLSDA.R),
## which refuses NULL: one name, two meanings, would leave only the
## definition collated last.
.isNullOrWholeAtLeast <- function(val, lowest) {
    if (is.null(val)) {
        return(TRUE)
    }
    is.numeric(val) && length(val) == 1L && is.finite(val) &&
        val == round(val) && val >= lowest
}

.hasFitOnFormal <- function(fn) {
    is.function(fn) && "fitOn" %in% names(formals(fn))
}

## Workers and log-scale forms take `fitOn`: without it the verb could not
## say which samples a method learns from.
.validateRegistryFunctions <- function(entry) {
    .checkRegistryField(
        .hasFitOnFormal(entry$worker),
        "`worker` must be a function with a `fitOn` formal."
    )
    logOk <- is.null(entry$logForm) || .hasFitOnFormal(entry$logForm)
    .checkRegistryField(
        logOk, "`logForm` must be NULL or a function with a `fitOn` formal."
    )
}

.validateRegistryVocabulary <- function(entry) {
    .checkRegistryField(
        .isOneOf(entry$scale, .validScales),
        "`scale` must be 'linear', 'log', 'either', or 'any'."
    )
    outOk <- is.null(entry$outputScale) ||
        .isOneOf(entry$outputScale, .validLayerScales)
    .checkRegistryField(
        outOk,
        sprintf(
            "`outputScale` must be NULL or one of: %s.",
            paste(.validLayerScales, collapse = ", ")
        )
    )
    .checkRegistryField(
        is.character(entry$sets) && all(entry$sets %in% .validSetFlags),
        sprintf(
            "`sets` may only name: %s.", paste(.validSetFlags, collapse = ", ")
        )
    )
    .checkRegistryField(
        .isOneOf(entry$isMode, .validIsModes),
        "`isMode` must be 'sameFactors', 'apply', 'source', 'skip', or 'none'."
    )
    .checkRegistryField(
        .isOneOf(entry$fitOn, .validFitOn),
        "`fitOn` must be 'all', 'pooledQC', or 'study'."
    )
    .checkRegistryField(
        .isOneOf(entry$logFormBase, .validLogFormBase),
        "`logFormBase` must be 'depends' or 'free'."
    )
}

.validateRegistryEntry <- function(entry) {
    .checkRegistryField(
        .isSingleString(entry$step) && entry$step %in% .validSteps,
        "`step` must be a valid processing step."
    )
    .checkRegistryField(.isSingleString(entry$id), "`id` must be non-empty.")
    .checkRegistryField(
        .isSingleString(entry$label), "`label` must be non-empty."
    )
    .validateRegistryFunctions(entry)
    .validateRegistryVocabulary(entry)
    .checkRegistryField(
        all(entry$requires %in% .validNeeds),
        "`requires` contains unknown requirement names."
    )
    .checkRegistryField(
        length(entry$complexity) == 1L && entry$complexity %in% 0:5,
        "`complexity` must be an integer from 0 to 5."
    )
    .checkRegistryField(
        .isNullOrWholeAtLeast(entry$minPooledQC, 1L),
        "`minPooledQC` must be one whole number, at least 1."
    )
    .checkRegistryField(
        is.logical(entry$baselineOnly) && length(entry$baselineOnly) == 1L,
        "`baselineOnly` must be a logical scalar."
    )
    .checkRegistryField(
        is.logical(entry$preservesFoldChange) &&
            length(entry$preservesFoldChange) == 1L,
        "`preservesFoldChange` must be a logical scalar."
    )
    .validateRegistryCitation(entry$citation)
    .validateRegistryEvidence(entry$evidence)
}

.internalWorkerArgs <- c(
    "values", "fitOn", "isValues", "learned", "injectionOrder",
    "batchVec", "groupVec", "sampleRoles", "studyMask", "lipidClass",
    "isLipidClass", "factorValues", "featureMask", "logBase",
    "factorColumnUsed", "factorWarnedSamples", "factorUnscaledMask",
    "factorNonPositiveMask", "ionMode", "halfMinSpec", "aboveLimit",
    "isolateFitMask"
)

.requireBackend <- function(packages, methodId, step = NULL) {
    for (pkg in packages) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            stepHint <- if (!is.null(step)) {
                sprintf("listMethods(\"%s\")", step)
            } else {
                "listMethods()"
            }
            .mastroAbort(
                c(
                    .cliLiteral(sprintf(
                        "Package \"%s\" is required for method \"%s\".",
                        pkg, methodId
                    )),
                    "x" = .cliLiteral(sprintf(
                        "Optional backend \"%s\" is not installed.", pkg
                    )),
                    "i" = .cliLiteral(sprintf(
                        "Install with `BiocManager::install(\"%s\")`.", pkg
                    )),
                    "i" = .cliLiteral(sprintf(
                        "Or inspect built-in alternatives via `%s`.", stepHint
                    ))
                ),
                class = "mastro_error_backend"
            )
        }
    }
    invisible(TRUE)
}

## Stops when a required field was not given (`given`: the names of the
## arguments passed to `.registerMethod()`).
.checkRequiredRegistryFields <- function(given) {
    absent <- setdiff(.requiredRegistryFields, given)
    .checkRegistryField(
        length(absent) == 0L,
        sprintf(
            "required field(s) not given: %s.",
            paste0("`", absent, "`", collapse = ", ")
        )
    )
}

## One method per step and id: registering it again would silently replace
## the method every verb, pipeline and assessment uses.
.checkNewRegistryKey <- function(key) {
    .checkRegistryField(
        !exists(key, envir = .registry, inherits = FALSE),
        sprintf("method \"%s\" is already registered.", key)
    )
}

.registerMethod <- function(
    step,
    id,
    label,
    worker,
    scale,
    logForm = NULL,
    logFormBase = "depends",
    outputScale = NULL,
    sets,
    fitOn = "all",
    requires = character(),
    perIonMode = FALSE,
    isMode,
    usesLabels = FALSE,
    baselineOnly = FALSE,
    preservesFoldChange = TRUE,
    fitted = FALSE,
    stochastic = FALSE,
    complexity = 2L,
    minFeatures = 1L,
    minSamples = 2L,
    minPooledQC = 3L,
    allowsNA = TRUE,
    allowsCentered = FALSE,
    package = character(),
    assumptions = "",
    citation,
    evidence,
    card = NULL
) {
    .checkRequiredRegistryFields(names(as.list(match.call()))[-1L])
    wSym <- substitute(worker)
    lSym <- substitute(logForm)
    entry <- list(
        step = step,
        id = id,
        label = label,
        worker = worker,
        workerName = if (is.symbol(wSym)) as.character(wSym) else NULL,
        scale = scale,
        logForm = logForm,
        logFormName = if (is.symbol(lSym)) as.character(lSym) else NULL,
        logFormBase = logFormBase,
        outputScale = outputScale,
        sets = as.character(sets),
        fitOn = fitOn,
        requires = as.character(requires),
        perIonMode = isTRUE(perIonMode),
        isMode = isMode,
        usesLabels = isTRUE(usesLabels),
        baselineOnly = isTRUE(baselineOnly),
        preservesFoldChange = isTRUE(preservesFoldChange),
        fitted = isTRUE(fitted),
        stochastic = isTRUE(stochastic),
        complexity = as.integer(complexity),
        minFeatures = as.integer(minFeatures),
        minSamples = as.integer(minSamples),
        minPooledQC = minPooledQC,
        allowsNA = isTRUE(allowsNA),
        allowsCentered = isTRUE(allowsCentered),
        package = as.character(package),
        assumptions = as.character(assumptions),
        citation = citation,
        evidence = evidence,
        card = card
    )
    .validateRegistryEntry(entry)
    key <- paste(step, id, sep = ":")
    .checkNewRegistryKey(key)
    assign(key, entry, envir = .registry)
    invisible(entry)
}

.registryEntries <- function(step = NULL) {
    keys <- sort(ls(envir = .registry))
    if (!is.null(step)) {
        validStep <- .isSingleString(step) && step %in% .validSteps
        if (!validStep) {
            .mastroAbort(c(
                "Unknown pipeline step {.val {step}}.",
                "i" = "Valid steps are: {.val {(.validSteps)}}."
            ))
        }
        keys <- keys[startsWith(keys, paste0(step, ":"))]
    }
    lapply(keys, get, envir = .registry)
}

.method <- function(step, id) {
    if (!.isSingleString(id)) {
        .mastroAbort(c(
            "{.arg method} must be a single non-empty character string.",
            "i" = "Call {.code listMethods(\"{step}\")} to see valid options."
        ))
    }
    if (is.na(id)) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "No %s method was given: the method is NA.", step
            )),
            "i" = paste(
                "`suggested()` returns NA when a check does not rank, or when",
                "it ranks but the two halves of its resamples did not name the",
                "same method, so that no single method is suggested."
            ),
            "i" = paste(
                "Read the check's summary (`results(x, name)$summary`); when",
                "it ranked, `results(x, name)$candidateSet` holds the methods",
                "it could not choose between. Then give the method you choose",
                sprintf("(`listMethods(\"%s\")`).", .cliLiteral(step))
            )
        ), class = "mastro_error_input")
    }
    key <- paste(step, id, sep = ":")
    if (!exists(key, envir = .registry, inherits = FALSE)) {
        availableIds <- vapply(
            .registryEntries(step), function(e) e$id, character(1)
        )
        hint <- if (length(availableIds) > 0L) {
            paste0('"', availableIds, '"', collapse = ", ")
        } else {
            "none registered yet"
        }
        .mastroAbort(c(
            .cliLiteral(sprintf("Unknown %s method \"%s\".", step, id)),
            "i" = .cliLiteral(sprintf(
                "Registered %s methods: %s.", step, hint
            )),
            "i" = "See {.code listMethods(\"{step}\")} for details."
        ))
    }
    get(key, envir = .registry, inherits = FALSE)
}

.methodArgs <- function(spec, ...) {
    extra <- list(...)
    if (length(extra) == 0L) {
        return(extra)
    }
    workerFormals <- names(formals(spec$worker))
    if ("..." %in% workerFormals) {
        return(extra)
    }
    allowed <- setdiff(workerFormals, .internalWorkerArgs)
    unknown <- setdiff(names(extra), allowed)
    if (length(unknown) > 0L) {
        allowedHint <- if (length(allowed) > 0L) {
            paste0("`", allowed, "`", collapse = ", ")
        } else {
            "none"
        }
        .mastroAbort(c(
            "Unknown argument(s) for {.val {spec$id}}: {.arg {unknown}}.",
            "x" = .cliLiteral(sprintf(
                "Method \"%s\" accepts: %s.", spec$id, allowedHint
            )),
            "i" = .cliLiteral(sprintf(
                "Check `methodInfo(\"%s\")` for settings.", spec$id
            ))
        ))
    }
    extra
}

## Drift and batch methods that accept explicit `fitOn = "study"` in QC-free
## designs, and methods that run without pooled QCs by default and optionally
## use them when available. Shared across `.methodQCRequirement()`,
## `.reqPooledQCPerBatch()`, `.preflightDrift()`, and `assessPipelines()`.
.driftAllowsStudyFit <- function(methodId) {
    identical(methodId, "linear")
}

.batchAllowsStudyFit <- function(methodId) {
    isTRUE(methodId %in% c("batchRatio"))
}

.methodQCOptional <- function(step, id) {
    (identical(step, "normalization") && isTRUE(id %in% c("pqn", "mdfc"))) ||
        (identical(step, "transformation") && identical(id, "glog"))
}

.methodQCRequirement <- function(entry) {
    needsQC <- any(entry$requires %in% c("pooledQC", "pooledQCPerBatch"))
    if (needsQC) {
        driftStudy <- identical(entry$step, "drift") &&
            .driftAllowsStudyFit(entry$id)
        batchStudy <- identical(entry$step, "batch") &&
            .batchAllowsStudyFit(entry$id)
        if (driftStudy || batchStudy) "qcOrStudy" else "required"
    } else if (.methodQCOptional(entry$step, entry$id)) {
        "optional"
    } else {
        "none"
    }
}

.entriesToDataFrame <- function(entries) {
    if (length(entries) == 0L) {
        return(data.frame(
            step = character(),
            id = character(),
            label = character(),
            scale = character(),
            isMode = character(),
            usesLabels = logical(),
            complexity = integer(),
            grade = character(),
            qcRequirement = character(),
            requires = character(),
            stringsAsFactors = FALSE
        ))
    }
    data.frame(
        step = vapply(entries, `[[`, character(1), "step"),
        id = vapply(entries, `[[`, character(1), "id"),
        label = vapply(entries, `[[`, character(1), "label"),
        scale = vapply(entries, `[[`, character(1), "scale"),
        isMode = vapply(entries, `[[`, character(1), "isMode"),
        usesLabels = vapply(entries, `[[`, logical(1), "usesLabels"),
        complexity = vapply(entries, `[[`, integer(1), "complexity"),
        grade = vapply(entries, function(e) e$evidence$grade, character(1)),
        qcRequirement = vapply(entries, .methodQCRequirement, character(1)),
        requires = vapply(
            entries,
            function(e) paste(e$requires, collapse = ", "),
            character(1)
        ),
        stringsAsFactors = FALSE
    )
}

#' List registered processing methods
#'
#' Returns a table of registered methods across all processing steps or for one
#' step. When a dataset `x` is supplied, each row also reports whether the
#' method can run on `x` and, when it cannot, why. Availability reflects the
#' checks each verb runs before processing the layer it reads by default (the
#' newest layer).
#' - Step-order and scale rules.
#' - Data requirements, with any samples named in `qcSamples` playing the QC
#'   role.
#' - Whether the layer holds values the method accepts (for example no missing
#'   values for methods that need imputed data).
#' - Whether the method's log-scale form needs a log base not recorded in
#'   `layers(x)$logBase`.
#'
#' Pooled-QC minimums are counted in every batch for methods requiring
#' `"pooledQCPerBatch"`, and across the whole run for `"pooledQC"` (`"ruvQC"`).
#'
#' @inheritParams mastroParams
#' @param step Optional character string naming a processing step, or `NULL`
#'     (default) to list all steps. Valid steps are `"drift"`, `"batch"`,
#'     `"normalization"`, `"transformation"`, `"imputation"`, and `"scaling"`.
#' @param x Optional `MastroExperiment` or `SummarizedExperiment` object to
#'     check each method's requirements against.
#'
#' @return A `data.frame` of registered methods. Identification columns are
#'     `step`, `id`, `label`, and `scale`. Metadata columns are `isMode`,
#'     `usesLabels`, `complexity`, and `grade`. Requirement columns are
#'     `qcRequirement` and `requires`. `qcRequirement` classifies each
#'     method's pooled-QC need into four tiers.
#' - `"none"`: requires no pooled QCs. When pooled QCs are present in the
#'   object, methods that fit on all active samples still include them
#'   unless `fitOn` excludes them.
#' - `"optional"`: runs without pooled QCs by default and optionally uses
#'   them when available (`"pqn"`, `"mdfc"`, `"glog"`).
#' - `"qcOrStudy"`: defaults to `fitOn = "pooledQC"` and also supports
#'   explicit `fitOn = "study"`. Methods in this tier are `"linear"` and
#'   `"batchRatio"`.
#' - `"required"`: requires pooled QCs or repeated reference injections
#'   supplied via `qcSamples`.
#'
#' When `x` is provided, two additional columns (`available` and `reason`)
#' are appended. `available` judges whether the data in `x` (layer scale and
#' step order, feature/sample counts, metadata and QC/IS requirements, layer
#' values, and recorded log base) meet the method's needs. It does not check
#' whether optional backend packages are installed: package installation is
#' checked only when a processing verb is called, so a method whose backend
#' package is not installed can still show `available = TRUE` here and stop
#' with `mastro_error_backend` when run.
#'
#' @section What it needs:
#' Nothing when `x = NULL`. When `x` is provided, `x` must be a
#' `MastroExperiment` or `SummarizedExperiment`. Availability depends on its
#' newest layer, `altExp(x, "internal_standards")`, and `qcSamples`. Optional
#' `colData` columns (`sampleType`, `injectionOrder`, `batch`) also affect
#' availability. So do optional `rowData` columns (`ionMode`, `lipidClass`).
#'
#' @family registry
#' @seealso `methodInfo()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' listMethods()
#' ex <- exampleData()
#' listMethods(x = ex)
listMethods <- function(
    step = NULL, x = NULL, qcSamples = NULL, batch = "batch"
) {
    entries <- .registryEntries(step)
    table <- .entriesToDataFrame(entries)
    if (is.null(x) || nrow(table) == 0L) {
        if (!is.null(x)) {
            .convertToMastro(x, verbose = FALSE, warnZeros = FALSE)
            table$available <- logical()
            table$reason <- character()
        }
        return(table)
    }
    mastroObj <- if (methods::is(x, "MastroExperiment")) {
        .asMastro(x, requireRecord = FALSE)
    } else {
        .convertToMastro(x, verbose = FALSE, warnZeros = FALSE)
    }
    rec <- S4Vectors::metadata(mastroObj)$mastroRecord
    if (is.null(rec) || is.null(rec$layers) || nrow(rec$layers) == 0L) {
        table$available <- rep(FALSE, nrow(table))
        table$reason <- rep(
            paste(
                "Assay scale is not declared yet; call asMastro(x,",
                "scale = \"linear\") for raw intensities or asMastro(x,",
                "scale = \"log\", logBase = 2) for log2 values."
            ),
            nrow(table)
        )
        return(table)
    }
    readRow <- .pickTargetLayerRow(
        mastroObj, rec$layers, from = NULL, stepBackScaled = FALSE
    )
    checks <- lapply(entries, function(entry) {
        .listingAvailability(mastroObj, entry, readRow, qcSamples, batch)
    })
    table$available <- vapply(checks, `[[`, logical(1), "ok")
    table$reason <- vapply(checks, `[[`, character(1), "reason")
    table
}

## Whether a method can run on `x` as its verb would decide with `from =
## NULL`: the order and scale rules against the layer it reads (never
## `.resolveLayer()`, which warns and resets the step's warning
## log), then the data requirements and that layer's values, then whether
## the form that would run needs a log base the layer does not record.
.listingAvailability <- function(
    x, spec, layerRow, qcSamples = NULL, batchCol = "batch"
) {
    violation <- .detectOrderViolation(
        spec, layerRow$name, layerRow$scale, .splitSteps(layerRow$steps)
    )
    if (!is.null(violation)) {
        return(list(
            ok = FALSE,
            reason = paste(violation[[1L]], violation[["x"]]),
            errorClass = "mastro_error_order"
        ))
    }
    avail <- .evaluateMethodAvailability(
        x, spec, from = layerRow$name, qcSamples = qcSamples,
        batchCol = batchCol
    )
    if (!isTRUE(avail$ok)) {
        return(avail)
    }
    .listingLogBaseAvailability(x, spec, layerRow, avail)
}

## The log-base rule of `.workerLogBase()` for the listing: unavailable when
## the form that would run on `layerRow` needs a base the layer lacks.
.listingLogBaseAvailability <- function(x, spec, layerRow, avail) {
    worker <- .lookupSpecWorker(spec, .usesLogForm(spec, layerRow$scale))
    full <- .fullLayerTable(x)
    if (!.needsUnrecordedLogBase(full, layerRow$name, worker, spec)) {
        return(avail)
    }
    advice <- .unrecordedLogBaseAdvice(
        .logOriginRow(full, layerRow$name), layerRow$name
    )
    list(
        ok = FALSE,
        reason = paste(
            sprintf(
                "needs the log base of layer \"%s\", which is not recorded.",
                layerRow$name
            ),
            advice$why, advice$fix
        ),
        errorClass = "mastro_error_requirement"
    )
}

.formatCitationText <- function(citation) {
    if (inherits(citation, "bibentry")) {
        return(paste(format(citation, style = "text"), collapse = " "))
    }
    as.character(citation)
}

#' Inspect a registered method's specification and assumptions
#'
#' Prints the bundled Markdown method card (or a human-readable summary from
#' the method registry) for a registered processing method, including its
#' input scale, internal-standard handling mode, data requirements, assumptions,
#' evidence grade, and reference.
#'
#' @param id Character string naming the method identifier (for example
#'     `"pqn"`).
#' @param step Optional character string naming the processing step when the
#'     same `id` exists in more than one step (for example `"none"`).
#'
#' @return Invisibly returns the method's registry list entry.
#'
#' @section What it needs:
#' A registered method identifier `id` (inspect available identifiers with
#' `listMethods()`). Does not require a dataset.
#'
#' @family registry
#' @seealso `listMethods()`, and
#'     `vignette("how-mastrolab-works", package = "MastroLab")`.
#' @export
#' @examples
#' listMethods()
#' methodInfo("pqn")
methodInfo <- function(id, step = NULL) {
    entries <- .registryEntries(step)
    matches <- Filter(function(e) identical(e$id, id), entries)
    if (length(matches) == 0L) {
        .mastroAbort(c(
            "No registered method has id {.val {id}}.",
            "i" = "Call {.code listMethods()} to inspect registered methods."
        ))
    }
    if (length(matches) > 1L) {
        stepsFound <- vapply(matches, `[[`, character(1), "step")
        hintCall <- sprintf(
            "methodInfo(\"%s\", step = \"%s\")", id, stepsFound[1L]
        )
        .mastroAbort(c(
            "Method {.val {id}} exists in multiple steps: {.val {stepsFound}}.",
            "i" = .cliLiteral(sprintf("Supply `step`, e.g. `%s`.", hintCall))
        ))
    }
    entry <- matches[[1L]]
    if (!is.null(entry$card)) {
        cardPath <- system.file("methods", entry$card, package = "MastroLab")
        if (nzchar(cardPath) && file.exists(cardPath)) {
            cardTxt <- paste(readLines(cardPath, warn = FALSE), collapse = "\n")
            message(cardTxt)
            return(invisible(entry))
        }
    }
    reqs <- if (length(entry$requires) > 0L) {
        paste(entry$requires, collapse = ", ")
    } else {
        "feature matrix only"
    }
    if (any(c("pooledQC", "pooledQCPerBatch") %in% entry$requires)) {
        reqs <- sprintf("%s; min pooled QCs: %d", reqs, .minPooledQC(entry))
    }
    assump <- if (nzchar(entry$assumptions)) entry$assumptions else "None."
    citeTxt <- .formatCitationText(entry$citation)
    ev <- entry$evidence
    featTxt <- if (isTRUE(entry$perIonMode) && entry$minFeatures > 1L) {
        sprintf("%d per ion mode", entry$minFeatures)
    } else {
        sprintf("%d", entry$minFeatures)
    }
    cli::cli_inform(c(
        .cliLiteral(sprintf(
            "%s (\"%s\", step: \"%s\")", entry$label, entry$id, entry$step
        )),
        "*" = .cliLiteral(sprintf(
            "Scale: %s | IS mode: %s | fitOn: %s | QC requirement: %s",
            entry$scale, entry$isMode, entry$fitOn, .methodQCRequirement(entry)
        )),
        "*" = .cliLiteral(sprintf(
            "Requires: %s (min features: %s, min samples: %d)",
            reqs, featTxt, entry$minSamples
        )),
        "*" = .cliLiteral(sprintf(
            "Uses labels: %s | Complexity tier: %d",
            entry$usesLabels, entry$complexity
        )),
        "*" = .cliLiteral(sprintf(
            "Evidence: grade %s (reviewed %s)", ev$grade, ev$reviewed
        )),
        "*" = .cliLiteral(sprintf("Assumptions: %s", assump)),
        "*" = .cliLiteral(sprintf("Reference: %s", citeTxt))
    ))
    invisible(entry)
}
