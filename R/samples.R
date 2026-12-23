#' @include asMastro.R
NULL

## Canonical selectors for active features, sample roles, substitute QCs,
## and worker `fitOn` subsets.

.activeFeatures <- function(x) {
    rd <- SummarizedExperiment::rowData(x)
    if ("excluded" %in% colnames(rd)) {
        !as.logical(rd$excluded)
    } else {
        rep(TRUE, nrow(x))
    }
}

.activeSamples <- function(x) {
    cd <- SummarizedExperiment::colData(x)
    if ("excluded" %in% colnames(cd)) {
        !as.logical(cd$excluded)
    } else {
        rep(TRUE, ncol(x))
    }
}

.sampleRoles <- function(x) {
    cd <- SummarizedExperiment::colData(x)
    if ("sampleType" %in% colnames(cd)) {
        as.character(cd$sampleType)
    } else {
        rep("study", ncol(x))
    }
}

.resolveSubstituteQCs <- function(x, qcSamples) {
    nCols <- ncol(x)
    sNames <- colnames(x)
    if (is.character(qcSamples)) {
        missingIds <- setdiff(qcSamples, sNames)
        if (length(missingIds) > 0L) {
            .mastroAbort(paste(
                "Sample ID(s) in {.arg qcSamples} not found in {.arg x}:",
                "{.val {missingIds}}."
            ))
        }
        return(sNames %in% qcSamples)
    }
    if (is.logical(qcSamples)) {
        if (length(qcSamples) != nCols || anyNA(qcSamples)) {
            .mastroAbort(
                "Logical {.arg qcSamples} must have length {nCols} and no NAs."
            )
        }
        return(qcSamples)
    }
    if (is.numeric(qcSamples)) {
        bad <- !is.finite(qcSamples) | qcSamples != floor(qcSamples) |
            qcSamples < 1 | qcSamples > nCols
        if (any(bad)) {
            .mastroAbort(paste(
                "{.arg qcSamples} indices must be whole numbers between",
                "1 and {nCols}."
            ))
        }
        idx <- as.integer(qcSamples)
        mask <- rep(FALSE, nCols)
        mask[idx] <- TRUE
        return(mask)
    }
    .mastroAbort(
        "{.arg qcSamples} must be names, integer indices, or a logical vector."
    )
}

.studySampleMask <- function(x, active, roles, qcSamples) {
    mask <- active & (roles == "study")
    if (!is.null(qcSamples)) {
        mask <- mask & !.resolveSubstituteQCs(x, qcSamples)
    }
    mask
}

.selectSampleMask <- function(x, samples = "study", qcSamples = NULL) {
    active <- .activeSamples(x)
    roles <- .sampleRoles(x)
    if (identical(samples, "all")) {
        return(active)
    }
    if (identical(samples, "nonBlank")) {
        return(active & !(roles %in% c("processBlank", "solventBlank")))
    }
    if (identical(samples, "study")) {
        return(.studySampleMask(x, active, roles, qcSamples))
    }
    if (identical(samples, "qc")) {
        if (!is.null(qcSamples)) {
            return(active & .resolveSubstituteQCs(x, qcSamples))
        }
        return(active & (roles == "pooledQC"))
    }
    if (identical(samples, "blank")) {
        return(active & (roles %in% c("processBlank", "solventBlank")))
    }
    if (samples %in% c("dilutionQC", "reference")) {
        return(active & (roles == samples))
    }
    .mastroAbort(c(
        "Unknown {.arg samples} selection {.val {samples}}.",
        "i" = paste(
            "Choose {.val study}, {.val nonBlank}, {.val qc}, {.val blank},",
            "{.val dilutionQC}, {.val reference}, or {.val all}."
        )
    ))
}

## Maps a `fitOn` specification ("all", "pooledQC", "study", or explicit
## sample names/indices on `x`) to column positions within the active sample
## matrix passed to a worker.
.resolveFitOn <- function(x, fitOn = "all", qcSamples = NULL) {
    activeMask <- .activeSamples(x)
    activeIdx <- which(activeMask)
    if (length(activeIdx) == 0L) {
        .mastroAbort("No active (non-excluded) samples remain in {.arg x}.")
    }
    if (identical(fitOn, "all")) {
        return(seq_along(activeIdx))
    }
    if (identical(fitOn, "pooledQC")) {
        qcMask <- .selectSampleMask(x, samples = "qc", qcSamples = qcSamples)
        relIdx <- which(qcMask[activeIdx])
        if (length(relIdx) == 0L) {
            .mastroAbort(
                c(
                    "Cannot fit on pooled QCs: no active QCs are present.",
                    "i" = paste(
                        "Declare QCs in {.code colData(x)$sampleType}",
                        "or pass {.arg qcSamples}."
                    )
                ),
                class = "mastro_error_requirement"
            )
        }
        return(relIdx)
    }
    if (identical(fitOn, "study")) {
        studyMask <- .selectSampleMask(
            x, samples = "study", qcSamples = qcSamples
        )
        relIdx <- which(studyMask[activeIdx])
        if (length(relIdx) == 0L) {
            .mastroAbort(
                "Cannot fit on study samples: no active study samples exist.",
                class = "mastro_error_requirement"
            )
        }
        return(relIdx)
    }
    customMask <- activeMask & .resolveSubstituteQCs(x, fitOn)
    relIdx <- which(customMask[activeIdx])
    if (length(relIdx) == 0L) {
        .mastroAbort(
            "None of the samples requested for fitting are active in {.arg x}."
        )
    }
    relIdx
}

## Resolves the grouping column checked for study-sample drift fitting:
## explicit `group` (validated against `colData(x)`), else `"group"` when
## present in `colData(x)`, else `NULL`.
.resolveDriftGroupCol <- function(x, group = NULL) {
    cd <- SummarizedExperiment::colData(x)
    if (!is.null(group)) {
        .checkNamedColumn(cd, group, "group", NULL)
        return(group)
    }
    if ("group" %in% colnames(cd)) "group" else NULL
}

## Inspects the resolved active-sample fit indices (`fitOnIdx`, returned by
## `.resolveFitOn()`) to detect whether study-role samples are included and how
## many distinct non-missing group values they carry.
.inspectDriftFitSet <- function(x, fitOnIdx, group = NULL) {
    actIdx <- which(.activeSamples(x))
    fitCols <- actIdx[fitOnIdx]
    cd <- SummarizedExperiment::colData(x)
    hasSampleType <- "sampleType" %in% colnames(cd)
    roles <- .sampleRoles(x)
    fitStudyCols <- fitCols[roles[fitCols] == "study"]
    if (length(fitStudyCols) == 0L) {
        return(list(
            hasStudy = FALSE,
            hasSampleType = hasSampleType,
            fitStudyCols = integer(),
            groupCol = NULL,
            nFitGroups = 0L,
            fitGroups = character()
        ))
    }
    groupCol <- .resolveDriftGroupCol(x, group)
    if (is.null(groupCol)) {
        return(list(
            hasStudy = TRUE,
            hasSampleType = hasSampleType,
            fitStudyCols = fitStudyCols,
            groupCol = NULL,
            nFitGroups = 0L,
            fitGroups = character()
        ))
    }
    gVals <- as.character(cd[[groupCol]][fitStudyCols])
    gValid <- gVals[!is.na(gVals) & nzchar(trimws(gVals))]
    uGroups <- unique(gValid)
    list(
        hasStudy = TRUE,
        hasSampleType = hasSampleType,
        fitStudyCols = fitStudyCols,
        groupCol = groupCol,
        nFitGroups = length(uGroups),
        fitGroups = uGroups
    )
}

.tGAMStudyFitReasonText <- paste(
    "Cannot fit \"tGAM\" on study samples: \"tGAM\" requires pooled QC",
    "samples. Fit on pooled QCs, use method = \"linear\", or use",
    "method = \"none\"."
)

.curveStudyUnknownGroupsText <- paste(
    "This drift curve fit uses study samples, and the groups could not be",
    "checked."
)

.curveStudyUnknownGroupsReason <- paste(
    "not eligible to be suggested: curve fitted on study samples without",
    "checking groups (name `group =`, or use pooled QCs, \"linear\", or",
    "\"none\")"
)

.warnCurveStudyUnknownGroups <- function() {
    .mastroWarn(
        c(
            .curveStudyUnknownGroupsText,
            "!" = paste(
                "A curve fitted across groups removes group differences",
                "that follow the run order."
            ),
            "i" = paste(
                "Name the group column with {.code group =}, or use pooled",
                "QCs, {.val linear}, or {.val none}."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

.abortTGAMStudyFit <- function() {
    .mastroAbort(
        c(
            paste(
                "Cannot fit {.val tGAM} on study samples: {.val tGAM}",
                "requires pooled QC samples."
            ),
            "x" = paste(
                "Fitting a drift curve to study samples can remove",
                "biological differences that follow the run order."
            ),
            "i" = paste(
                "Fit on pooled QCs (default or {.arg qcSamples} naming real",
                "repeated QC injections), use {.code method = \"linear\"}",
                "with {.code fitOn = \"study\"}, or skip drift correction",
                "with {.code method = \"none\"}."
            )
        ),
        class = "mastro_error_requirement"
    )
}

.isViaQcSamples <- function(fitOn, qcSamples) {
    !is.null(qcSamples) && (is.null(fitOn) || identical(fitOn, "pooledQC"))
}

.hasKnownStudyGroups <- function(info) {
    isTRUE(info$hasStudy) && !is.null(info$groupCol) && info$nFitGroups >= 2L
}

.hasUnknownStudyGroups <- function(info) {
    isTRUE(info$hasStudy) && (is.null(info$groupCol) || info$nFitGroups < 2L)
}

## TRUE when `"tGAM"` is asked to fit on study-role samples (always refused,
## groups visible or not). An object without `sampleType` whose samples are
## named through `qcSamples` with fewer than two visible group values is
## treated as naming pooled QCs and stays allowed.
.isTGAMStudyFit <- function(
    x, spec, fitOnIdx, group = NULL, viaQcSamples = FALSE
) {
    if (!identical(spec$step, "drift") || !identical(spec$id, "tGAM")) {
        return(FALSE)
    }
    info <- .inspectDriftFitSet(x, fitOnIdx, group = group)
    if (!isTRUE(info$hasStudy)) {
        return(FALSE)
    }
    isUnknownNoTypeQc <- !isTRUE(info$hasSampleType) &&
        isTRUE(viaQcSamples) && .hasUnknownStudyGroups(info)
    !isUnknownNoTypeQc
}

## TRUE when a non-linear drift curve (excluding `"none"`, `"linear"`, and
## `"tGAM"`) fits on study-role samples whose groups cannot be checked (< 2
## distinct non-missing values visible). Stays FALSE when `sampleType` is
## absent and samples are named through `qcSamples`.
.isCurveStudyUnknownGroups <- function(
    x, spec, fitOnIdx, group = NULL, viaQcSamples = FALSE
) {
    if (!identical(spec$step, "drift") ||
            spec$id %in% c("none", "linear", "tGAM")) {
        return(FALSE)
    }
    info <- .inspectDriftFitSet(x, fitOnIdx, group = group)
    if (!.hasUnknownStudyGroups(info)) {
        return(FALSE)
    }
    isTRUE(info$hasSampleType) || !isTRUE(viaQcSamples)
}

## Plain refusal reason when a non-linear drift curve is asked to fit on
## study-role samples spanning two or more values of `groupCol`, or when
## `"tGAM"` is asked to fit on study-role samples regardless of group
## visibility; `NULL` when allowed.
.driftCurveRefusalReason <- function(
    x, spec, fitOnIdx, group = NULL, viaQcSamples = FALSE
) {
    if (!identical(spec$step, "drift") || spec$id %in% c("none", "linear")) {
        return(NULL)
    }
    info <- .inspectDriftFitSet(x, fitOnIdx, group = group)
    if (.hasKnownStudyGroups(info)) {
        msg <- sprintf(
            paste(
                "Cannot fit drift curve \"%s\" to study samples spanning %d",
                "groups in \"%s\": fitting a curve to study samples across",
                "groups removes biological group differences. Fit on pooled",
                "QCs, use method = \"linear\", or use method = \"none\"."
            ),
            spec$id, info$nFitGroups, info$groupCol
        )
        attr(msg, "errorClass") <- "mastro_error_assumption"
        return(msg)
    }
    if (.isTGAMStudyFit(
        x, spec, fitOnIdx, group = group, viaQcSamples = viaQcSamples
    )) {
        msg <- .tGAMStudyFitReasonText
        attr(msg, "errorClass") <- "mastro_error_requirement"
        return(msg)
    }
    NULL
}

## Refusal reason when a drift curve's QC fit set (`qcSamples` or `pooledQC`)
## resolves to study samples spanning two or more groups, or study-role
## samples for `"tGAM"`; `NULL` otherwise.
.driftQCCurveRefusalReason <- function(
    x, spec, qcSamples = NULL, groupCol = "group"
) {
    if (!identical(spec$step, "drift") || spec$id %in% c("none", "linear")) {
        return(NULL)
    }
    actIdx <- which(.activeSamples(x))
    qcMask <- .selectSampleMask(x, "qc", qcSamples = qcSamples)
    fitIdx <- which(qcMask[actIdx])
    if (length(fitIdx) == 0L) {
        return(NULL)
    }
    cd <- SummarizedExperiment::colData(x)
    gArg <- if (!is.null(groupCol) && groupCol %in% colnames(cd)) {
        groupCol
    } else {
        NULL
    }
    .driftCurveRefusalReason(
        x, spec, fitIdx, group = gArg, viaQcSamples = !is.null(qcSamples)
    )
}

.abortCurveOnStudyGroups <- function(methodId, groupCol, nFitGroups) {
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                paste(
                    "Cannot fit drift curve \"%s\" to study samples spanning",
                    "%d groups in \"%s\"."
                ),
                methodId, nFitGroups, groupCol
            )),
            "x" = paste(
                "Fitting a drift curve to study samples across biological",
                "groups removes group differences that follow the run order."
            ),
            "i" = paste(
                "Fit on pooled QCs (default or {.arg qcSamples} naming real",
                "repeated QC injections), use {.code method = \"linear\"}",
                "with {.code fitOn = \"study\"}, or skip drift correction",
                "with {.code method = \"none\"}."
            )
        ),
        class = "mastro_error_assumption"
    )
}

.fitStudyMask <- function(x, info) {
    mask <- logical(ncol(x))
    cols <- info$fitStudyCols[!is.na(info$fitStudyCols)]
    if (length(cols) > 0L) {
        mask[cols] <- TRUE
    }
    mask
}

## Plain refusal reason when `"linear"` drift correction is asked to fit on a
## resolved fit set holding study-role samples of two or more known groups whose
## run order is severely confounded with group; `NULL` otherwise.
.driftLinearConfoundedReason <- function(
    x, spec, fitOnIdx, group = NULL, batch = "batch", info = NULL
) {
    if (!identical(spec$step, "drift") || !identical(spec$id, "linear")) {
        return(NULL)
    }
    cd <- SummarizedExperiment::colData(x)
    if (!"injectionOrder" %in% colnames(cd) || !is.numeric(cd$injectionOrder)) {
        return(NULL)
    }
    if (is.null(info)) {
        info <- .inspectDriftFitSet(x, fitOnIdx, group = group)
    }
    if (!.hasKnownStudyGroups(info)) {
        return(NULL)
    }
    ro <- .evaluateRunOrderBalance(
        x, info$groupCol, batch, .fitStudyMask(x, info)
    )
    if (!isTRUE(ro$confounded)) {
        return(NULL)
    }
    msg <- sprintf(
        paste(
            "Cannot fit drift method \"%s\" when the fitting samples include",
            "study samples across \"%s\": injection order and \"%s\" are",
            "confounded. %s. Fit on pooled QCs when the run has them,",
            "randomize the run order otherwise, or use method = \"none\"."
        ),
        spec$id, info$groupCol, info$groupCol, sub("[.]\\s*$", "", ro$note)
    )
    attr(msg, "errorClass") <- "mastro_error_assumption"
    attr(msg, "groupCol") <- info$groupCol
    attr(msg, "note") <- ro$note
    msg
}

## Refusal reason when `"linear"` drift correction's QC fit set (`qcSamples` or
## `pooledQC`) resolves to confounded study-role samples across >= 2 groups;
## `NULL` otherwise.
.driftQCLinearConfoundedReason <- function(
    x, spec, qcSamples = NULL, groupCol = "group", batchCol = "batch"
) {
    if (!identical(spec$step, "drift") || !identical(spec$id, "linear")) {
        return(NULL)
    }
    actIdx <- which(.activeSamples(x))
    qcMask <- .selectSampleMask(x, "qc", qcSamples = qcSamples)
    fitIdx <- which(qcMask[actIdx])
    if (length(fitIdx) == 0L) {
        return(NULL)
    }
    cd <- SummarizedExperiment::colData(x)
    gArg <- if (!is.null(groupCol) && groupCol %in% colnames(cd)) {
        groupCol
    } else {
        NULL
    }
    .driftLinearConfoundedReason(
        x, spec, fitIdx, group = gArg, batch = batchCol
    )
}

## Enforces the fit-set restriction at the point `.resolveFitOn()` resolves a
## drift method's fitting samples: every drift method except `"none"` and
## `"linear"` refuses when the resolved fit set holds study-role samples from
## two or more groups, `"tGAM"` refuses study-role samples even when groups are
## not visible, and `"linear"` refuses when the study-role samples in the fit
## set span two or more known groups and have a severely confounded run order.
.checkDriftFitSet <- function(
    x, spec, fitOnIdx, group = NULL, viaQcSamples = FALSE, batch = "batch"
) {
    if (!identical(spec$step, "drift") || identical(spec$id, "none")) {
        return(invisible(NULL))
    }
    info <- .inspectDriftFitSet(x, fitOnIdx, group = group)
    if (!identical(spec$id, "linear") && .hasKnownStudyGroups(info)) {
        .abortCurveOnStudyGroups(spec$id, info$groupCol, info$nFitGroups)
    }
    if (.isTGAMStudyFit(
        x, spec, fitOnIdx, group = group, viaQcSamples = viaQcSamples
    )) {
        .abortTGAMStudyFit()
    }
    linReason <- .driftLinearConfoundedReason(
        x, spec, fitOnIdx, group = group, batch = batch, info = info
    )
    if (!is.null(linReason)) {
        .abortConfoundedStudyDrift(
            spec$id, attr(linReason, "groupCol"), attr(linReason, "note")
        )
    }
    invisible(info)
}

.abortNonNumericMetadata <- function(
    colName, what, detail, sampleHint = NULL
) {
    headMsg <- if (is.null(sampleHint)) {
        sprintf(
            "Column \"%s\" has %s instead of numeric %s values.",
            colName, detail, what
        )
    } else {
        sprintf(
            "Column \"%s\" contains %s that cannot be read as numeric %s: %s.",
            colName, detail, what, sampleHint
        )
    }
    .mastroAbort(
        c(
            .cliLiteral(headMsg),
            "x" = .cliLiteral(sprintf(
                paste(
                    "\"%s\" must hold numeric %s values, not factors (whose",
                    "internal level codes replace measurements), logicals,",
                    "or unparseable text."
                ),
                colName, what
            )),
            "i" = .cliLiteral(sprintf(
                paste(
                    "Convert `colData(x)$%s` to numeric values (for factors",
                    "use `as.numeric(as.character(...))`, not",
                    "`as.numeric(...)`; for decimal commas use",
                    "`as.numeric(sub(\",\", \".\", x, fixed = TRUE))`)."
                ),
                colName
            ))
        ),
        class = "mastro_error_input"
    )
}

## Validates and converts a numeric sample-metadata vector without silently
## coercing factors (which turn labels into integer level codes), non-NA
## logicals, or unparseable text: R's warning on such text is replaced by the
## error below, which names the samples.
.parseNumericMetadataColumn <- function(
    vals, colName, sampleIds = NULL, what = "measured factor"
) {
    if (is.numeric(vals)) {
        return(as.numeric(vals))
    }
    if (is.logical(vals) && all(is.na(vals))) {
        return(rep(NA_real_, length(vals)))
    }
    if (is.character(vals)) {
        trimmed <- trimws(vals)
        isMissTxt <- is.na(vals) | trimmed == "" | trimmed == "NA"
        parsed <- rep(NA_real_, length(vals))
        if (any(!isMissTxt)) {
            parsed[!isMissTxt] <- suppressWarnings(
                as.numeric(trimmed[!isMissTxt])
            )
        }
        badParse <- !isMissTxt & is.na(parsed)
        if (any(badParse)) {
            badIdx <- which(badParse)
            badLabels <- if (!is.null(sampleIds)) {
                sprintf("%s (%s)", sampleIds[badIdx], vals[badIdx])
            } else {
                vals[badIdx]
            }
            .abortNonNumericMetadata(
                colName, what,
                sprintf("%d text value(s)", length(badIdx)),
                .formatExamples(badLabels)
            )
        }
        return(parsed)
    }
    clsTxt <- paste(class(vals), collapse = "/")
    if (is.logical(vals)) {
        badIdx <- which(!is.na(vals))
        badLabels <- if (!is.null(sampleIds)) {
            sprintf("%s (%s)", sampleIds[badIdx], as.character(vals[badIdx]))
        } else {
            as.character(vals[badIdx])
        }
        .abortNonNumericMetadata(
            colName, what,
            sprintf("logical value(s) (%s)", clsTxt),
            .formatExamples(badLabels)
        )
    }
    .abortNonNumericMetadata(colName, what, sprintf("class \"%s\"", clsTxt))
}
