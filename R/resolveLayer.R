#' @include samples.R
NULL

## Layer selection by lineage, unprocessed-NA safeguard, and pretreatment
## order and scale validation.

## Statistics and fold changes read the last unscaled layer. `tbl` is the
## whole lineage, dropped layers included. When the unscaled ancestor's
## values were dropped, this stops: falling back to the scaled layer would
## report effects in SD units.
.stepBackPastScaling <- function(tbl, row) {
    chain <- .lineageNames(tbl, row$name)
    rows <- tbl[match(chain, tbl$name), , drop = FALSE]
    isScaled <- vapply(
        rows$steps, function(st) "scaled" %in% .splitSteps(st), logical(1)
    )
    if (all(isScaled)) {
        return(row)
    }
    target <- rows[which(!isScaled)[1L], , drop = FALSE]
    if (isTRUE(target$dropped)) {
        why <- paste(
            sprintf("Layer \"%s\" is scaled, and statistics and", row$name),
            "fold changes read the last unscaled layer."
        )
        .abortDroppedLayer(target$name, why, row$name)
    }
    target
}

.abortDroppedLayer <- function(layerName, why, rerunFrom) {
    fixCall <- sprintf(
        "x <- pretreat(x, pipelineOf(x, \"%s\"), keepLayers = \"all\")",
        rerunFrom
    )
    .mastroAbort(
        c(
            .cliLiteral(sprintf(
                "The values of layer \"%s\" were dropped from `x`.",
                layerName
            )),
            "x" = .cliLiteral(why),
            "i" = .cliLiteral(sprintf(
                "Rerun the pipeline keeping its layers: `%s`.", fixCall
            ))
        ),
        class = "mastro_error_requirement"
    )
}

.pickNamedLayerRow <- function(x, full, from) {
    if (!is.character(from) || length(from) != 1L) {
        .mastroAbort("{.arg from} must be a single layer name or {.code NULL}.")
    }
    ## The value-status record is not a layer: asked for, it is unknown.
    anames <- .dataAssayNames(x)
    if (from %in% full$name[full$dropped]) {
        .abortDroppedLayer(
            from, "Only its record is kept, for the lineage of later layers.",
            from
        )
    }
    if (!from %in% anames) {
        .mastroAbort(c(
            "Layer {.val {from}} does not exist in {.arg x}.",
            "i" = "Available layers: {.val {anames}}."
        ))
    }
    if (!from %in% full$name) {
        .mastroAbort(c(
            "Layer {.val {from}} was added without declaring its state.",
            "i" = paste(
                "Run {.code x <- declareLayer(x, \"{from}\",",
                "scale = \"linear\")} first."
            )
        ))
    }
    full[match(from, full$name), , drop = FALSE]
}

## `tbl` (the kept-layer table callers hold) only says whether any layer is
## declared; the lineage itself is read from `x`, dropped layers included.
.pickTargetLayerRow <- function(x, tbl, from, stepBackScaled) {
    if (nrow(tbl) == 0L) {
        firstAssay <- .dataAssayNames(x)[1L]
        fixCall <- sprintf(
            "x <- declareLayer(x, \"%s\", scale = \"linear\")", firstAssay
        )
        .mastroAbort(c(
            "No layers in {.arg x} have a declared scale or state.",
            "x" = "MastroLab checks scale and step history before running.",
            "i" = .cliLiteral(sprintf(
                "Declare the layer first: `%s`.", fixCall
            ))
        ))
    }
    full <- .fullLayerTable(x)
    if (!is.null(from)) {
        return(.pickNamedLayerRow(x, full, from))
    }
    live <- full[!full$dropped, , drop = FALSE]
    newest <- live[which.max(live$sequence), , drop = FALSE]
    if (isTRUE(stepBackScaled)) {
        newest <- .stepBackPastScaling(full, newest)
    }
    newest
}

.checkProcessedCoverage <- function(x, layerName) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    proc <- rec$processedSets[[layerName]]
    if (is.null(proc)) {
        return(invisible(NULL))
    }
    incFeats <- rownames(x)[.activeFeatures(x)]
    incSamps <- colnames(x)[.activeSamples(x)]
    missFeats <- setdiff(incFeats, proc$features)
    missSamps <- setdiff(incSamps, proc$samples)
    if (length(missFeats) > 0L || length(missSamps) > 0L) {
        shown <- .formatExamples(c(missFeats, missSamps))
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Layer \"%s\" has unprocessed re-included entries: %s.",
                layerName, shown
            )),
            "x" = paste(
                "Unprocessed entries hold {.code NA} placeholders,",
                "not measured missing values."
            ),
            "i" = .cliLiteral(sprintf(
                "Rerun its steps: `x <- pretreat(x, pipelineOf(x, \"%s\"))`.",
                layerName
            ))
        ))
    }
}

.detectStepRepeatViolation <- function(spec, layerName, priorSteps) {
    if ("scaled" %in% priorSteps && identical(spec$step, "scaling")) {
        return(c(
            sprintf("Layer \"%s\" has already been scaled.", layerName),
            "x" = paste(
                "Scaling twice either overwrites the first scaling or",
                "leaves autoscaled spreads unchanged."
            ),
            "i" = "Scale from an unscaled layer, e.g. {.code from = \"raw\"}."
        ))
    }
    if ("scaled" %in% priorSteps && !isTRUE(spec$allowsCentered)) {
        return(c(
            sprintf(
                "Can't run %s (%s) on scaled layer \"%s\".",
                spec$label, spec$id, layerName
            ),
            "x" = paste(
                "Scaling centers features around zero, producing negative",
                "values that break intensity-based methods."
            ),
            "i" = "Apply scaling last, or pass {.arg from} for unscaled data."
        ))
    }
    isSecondTransform <- "transformed" %in% priorSteps &&
        "transformed" %in% spec$sets &&
        !identical(spec$id, "rankINT")
    if (isSecondTransform) {
        return(c(
            sprintf(
                "Can't apply %s (%s) to already transformed layer \"%s\".",
                spec$label, spec$id, layerName
            ),
            "x" = "Transforming twice distorts variance and fold changes.",
            "i" = "Transform from an untransformed layer via {.arg from}."
        ))
    }
    NULL
}

## Scales on which a method's log-scale form is the same method: dilution is
## a per-sample constant added to log values and log-ratios. On any other
## non-linear scale (square root, Box-Cox, rank scores, ...) neither form is
## equivalent.
.usesLogForm <- function(spec, layerScale) {
    layerScale %in% .logLikeScales &&
        spec$scale %in% c("linear", "either") &&
        !is.null(spec$logForm)
}

.scaleViolationMessage <- function(spec, layerName, layerScale, why, fix) {
    c(
        sprintf(
            "Can't use %s (\"%s\") on layer \"%s\": it holds %s values.",
            spec$label, spec$id, layerName, layerScale
        ),
        "x" = why,
        "i" = fix
    )
}

.detectScaleViolation <- function(spec, layerName, layerScale) {
    isIdentity <- identical(spec$isMode, "none")
    if (identical(spec$scale, "any") || isIdentity) {
        return(NULL)
    }
    if (identical(spec$scale, "log")) {
        if (identical(layerScale, "log")) {
            return(NULL)
        }
        return(.scaleViolationMessage(
            spec, layerName, layerScale,
            sprintf("%s assumes log-transformed values.", spec$label),
            "Transform intensities to a log scale before this step."
        ))
    }
    why <- .linearMethodScaleProblem(spec, layerScale)
    if (is.null(why)) {
        return(NULL)
    }
    .scaleViolationMessage(
        spec, layerName, layerScale, why,
        sprintf(
            "Run on `from = \"raw\"`, or see `methodInfo(\"%s\")`.",
            spec$id
        )
    )
}

## Why a method registered for linear (or linear-or-log) values cannot read
## a layer on `layerScale`; NULL when it can.
.linearMethodScaleProblem <- function(spec, layerScale) {
    if (identical(layerScale, "linear")) {
        return(NULL)
    }
    if (!layerScale %in% .logLikeScales) {
        return(sprintf(
            paste(
                "%s is defined for linear or log values; on the %s",
                "scale neither form is equivalent."
            ),
            spec$label, layerScale
        ))
    }
    if (identical(spec$scale, "linear") && is.null(spec$logForm)) {
        return(sprintf(
            "%s requires linear values and has no %s-scale form.",
            spec$label, layerScale
        ))
    }
    NULL
}

.detectOrderViolation <- function(spec, layerName, layerScale, priorSteps) {
    hit <- .detectStepRepeatViolation(spec, layerName, priorSteps)
    if (!is.null(hit)) {
        return(hit)
    }
    .detectScaleViolation(spec, layerName, layerScale)
}

## The sample normalization a layer already has: the most recent method in
## its lineage that normalized (a "none" step does nothing and is skipped).
## NA when the data arrived normalized (declared at import) or the lineage
## cannot say.
.priorNormalizationId <- function(x, layerName) {
    if (is.null(x)) {
        return(NA_character_)
    }
    tbl <- .fullLayerTable(x)
    rows <- tbl[match(.lineageNames(tbl, layerName), tbl$name), , drop = FALSE]
    byTransform <- rows$step == "transformation" &
        rows$method %in% c("vsn", "clr", "alr")
    bySetter <- if ("scaleSetter" %in% colnames(rows)) {
        rows$scaleSetter %in% c("vsn", "clr", "alr")
    } else {
        rep(FALSE, nrow(rows))
    }
    byStep <- rows$method != "none" &
        (rows$step == "normalization" | byTransform)
    didNormalize <- byStep | bySetter
    if (!any(didNormalize)) {
        return(NA_character_)
    }
    idx <- which(didNormalize)[1L]
    if (bySetter[idx] && !byTransform[idx]) {
        as.character(rows$scaleSetter[idx])
    } else {
        rows$method[idx]
    }
}

## Repeating and combining steps: a sample normalization after another one
## runs with a warning that the first is redundant, except for the two sound
## pairs, in this order only:
##   - internal standards matched to features, then PQN, median or a
##     measured factor (the standards do not remove dilution);
##   - a measured factor, then PQN or MSTUS.
.isSoundNormalizationPair <- function(priorId, spec) {
    if (is.na(priorId)) {
        return(FALSE)
    }
    priorSpec <- tryCatch(
        .method("normalization", priorId), error = function(e) NULL
    )
    afterStandards <- identical(priorSpec$isMode, "source") &&
        spec$id %in% c("pqn", "median", "measuredFactor")
    afterFactor <- identical(priorId, "measuredFactor") &&
        spec$id %in% c("pqn", "mstus")
    afterStandards || afterFactor
}

## Returns TRUE when it warned. `approx` names the transformation whose
## values the log-scale form is about to read when they are not a plain
## logarithm (VSN, CLR, ALR normalize too): the same warning then says that
## the form is an approximation there, so the pair gets one warning.
.warnSecondNormalization <- function(
    spec, layerName, priorSteps, x, approx = NA_character_
) {
    isSecond <- identical(spec$step, "normalization") &&
        "normalized" %in% priorSteps && !identical(spec$isMode, "none")
    if (!isSecond) {
        return(invisible(FALSE))
    }
    priorId <- .priorNormalizationId(x, layerName)
    onlyIdentity <- !is.null(x) && is.na(priorId) &&
        !.declaredNormalized(x, layerName)
    if (onlyIdentity || .isSoundNormalizationPair(priorId, spec)) {
        return(invisible(FALSE))
    }
    .mastroWarn(
        c(
            "Layer {.val {layerName}} was already sample-normalized.",
            "i" = paste(
                "A second per-sample normalization usually replaces",
                "or shifts the earlier factors."
            ),
            "i" = paste(
                "Sound pairs, in this order: internal-standard methods,",
                "then {.val pqn}, {.val median} or {.val measuredFactor};",
                "{.val measuredFactor}, then {.val pqn} or {.val mstus}."
            ),
            .approxLogFormBullets(spec, approx)
        ),
        class = "mastro_warning_order"
    )
    invisible(TRUE)
}

## Transformations whose values are a plain logarithm of the intensities, on
## which a method's log-scale form is mathematically equivalent. Every other
## transformation to a log scale (glog, VSN, CLR, ALR) is not one.
.plainLogSetters <- "log"

## The transformation that put `layerName` on its log scale when its values
## are not a plain logarithm (`.scaleSettingMethod()`); NA for a plain log,
## or for a log scale that was declared or imported.
.nonPlainLogSetter <- function(x, layerName) {
    setter <- .scaleSettingMethod(.fullLayerTable(x), layerName)
    if (is.na(setter) || setter %in% .plainLogSetters) {
        return(NA_character_)
    }
    setter
}

## Why a log-scale form only approximates on the setter's values: what it
## treats as an added constant, and where that holds.
.approxLogFormWhy <- function(step, setter) {
    what <- if (identical(step, "imputation")) {
        "half the minimum is the minimum minus log_b(2)"
    } else {
        sprintf("a %s factor is a constant added to the values", switch(
            step, drift = "drift", batch = "batch", "dilution"
        ))
    }
    where <- switch(
        setter,
        glog = "only for intensities well above lambda",
        vsn = "only for intensities well above VSN's offset",
        clr = paste(
            "only approximately: they are log-ratios to each sample's",
            "geometric mean"
        ),
        alr = "only approximately: they are log-ratios to a reference feature",
        "only approximately"
    )
    sprintf(
        paste(
            "On a plain logarithm %s; on values from",
            "`transformValues(method = \"%s\")`, which are not a plain",
            "logarithm, that holds %s."
        ),
        what, setter, where
    )
}

## The bullets saying that `formLabel` (by default the method's log-scale
## form) approximates on the setter's values, and the exact route; none
## when `approx` is NA.
.approxLogFormBullets <- function(spec, approx, formLabel = NULL) {
    if (is.na(approx)) {
        return(character())
    }
    if (is.null(formLabel)) {
        formLabel <- sprintf("the log-scale form of %s", spec$label)
    }
    verbName <- unname(.stepToVerbMap[spec$step])
    c(
        "!" = .cliLiteral(sprintf(
            "On these values %s is an approximation. %s", formLabel,
            .approxLogFormWhy(spec$step, approx)
        )),
        "i" = .cliLiteral(sprintf(
            paste(
                "For the exact form, run `%s()` before",
                "`transformValues()`, on the layer that transformation read."
            ),
            verbName
        ))
    )
}

## Only a plain logarithm makes a log-scale form exact: running it on glog,
## VSN, CLR or ALR values is an approximation. The values are kept and the
## step emits one classed warning, which its log record keeps.
.warnApproximateLogForm <- function(spec, layerName, approx, formLabel = NULL) {
    if (is.na(approx)) {
        return(invisible(FALSE))
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                "Layer \"%s\" does not hold plain log values.", layerName
            )),
            .approxLogFormBullets(spec, approx, formLabel)
        ),
        class = "mastro_warning_order"
    )
    invisible(TRUE)
}

## TRUE when the root of the lineage arrived already normalized.
.declaredNormalized <- function(x, layerName) {
    tbl <- .fullLayerTable(x)
    chain <- .lineageNames(tbl, layerName)
    rootSteps <- tbl$steps[match(chain[length(chain)], tbl$name)]
    "normalized" %in% .splitSteps(rootSteps)
}

.warnNormalizeAfterImpute <- function(spec, layerName, priorSteps) {
    isLate <- identical(spec$step, "normalization") &&
        "imputed" %in% priorSteps && !identical(spec$isMode, "none")
    if (!isLate) {
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            "Layer {.val {layerName}} was imputed before this normalization.",
            "x" = paste(
                "Missing values and imputation bias the normalization",
                "factors (Low et al. 2024)."
            ),
            "i" = paste(
                "Normalize before imputing, e.g. start again from an",
                "unimputed layer with {.arg from}."
            )
        ),
        class = "mastro_warning_order"
    )
}

## Returns TRUE when the second-normalization warning was raised (it then
## carries the `approx` note).
.warnRedundantCombinations <- function(
    spec, layerName, priorSteps, x = NULL, approx = NA_character_
) {
    warned <- .warnSecondNormalization(spec, layerName, priorSteps, x, approx)
    .warnNormalizeAfterImpute(spec, layerName, priorSteps)
    if (spec$id %in% c("vsn", "clr", "alr") && "normalized" %in% priorSteps) {
        priorId <- .priorNormalizationId(x, layerName)
        onlyIdentity <- !is.null(x) && is.na(priorId) &&
            !.declaredNormalized(x, layerName)
        if (!onlyIdentity) {
            .mastroWarn(
                c(
                    paste(
                        "Layer {.val {layerName}} was already normalized",
                        "before {.val {spec$id}}."
                    ),
                    "i" = paste(
                        "{spec$label} calibrates samples internally,",
                        "making the earlier normalization redundant."
                    )
                ),
                class = "mastro_warning_order"
            )
        }
    }
    if (identical(spec$id, "rankINT") && "transformed" %in% priorSteps) {
        .mastroWarn(
            paste(
                "Rank-based inverse normal transformation ignores the",
                "earlier monotone transformation on {.val {layerName}}."
            ),
            class = "mastro_warning_order"
        )
    }
    invisible(warned)
}

.lookupSpecWorker <- function(spec, useLog) {
    pkgNs <- asNamespace("MastroLab")
    if (isTRUE(useLog)) {
        nm <- spec$logFormName
        if (!is.null(nm) && exists(nm, envir = pkgNs, inherits = FALSE)) {
            return(get(nm, envir = pkgNs, inherits = FALSE))
        }
        return(spec$logForm)
    }
    nm <- spec$workerName
    if (!is.null(nm) && exists(nm, envir = pkgNs, inherits = FALSE)) {
        return(get(nm, envir = pkgNs, inherits = FALSE))
    }
    spec$worker
}

.resolveLayer <- function(
    x, from = NULL, spec = NULL, stepBackScaled = FALSE,
    allowInvalidOrder = FALSE
) {
    if (!is.null(spec)) {
        ## A processing verb starts here: from now on the warnings it shows
        ## are collected for its log record (see `.warningLog`).
        .resetWarningLog()
    }
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    row <- .pickTargetLayerRow(x, tbl, from, stepBackScaled)
    .checkProcessedCoverage(x, row$name)
    if (is.null(spec)) {
        return(list(
            layer = row$name, scale = row$scale, worker = NULL,
            usedLogForm = FALSE, forcedInvalid = FALSE
        ))
    }
    useLog <- .usesLogForm(spec, row$scale)
    approx <- if (useLog) .nonPlainLogSetter(x, row$name) else NA_character_
    exactGlogHalfMin <- identical(spec$step, "imputation") &&
        identical(spec$id, "halfMin") &&
        identical(approx, "glog") &&
        identical(.resolveHalfMinSpec(x, row$name)$kind, "glog")
    if (exactGlogHalfMin) {
        approx <- NA_character_
    }
    forcedInvalid <- .checkStepOrder(x, spec, row, allowInvalidOrder, approx)
    list(
        layer = row$name,
        scale = row$scale,
        worker = .lookupSpecWorker(spec, useLog),
        usedLogForm = useLog,
        forcedInvalid = forcedInvalid,
        approxLogForm = approx
    )
}

.escapeOrderViolation <- function(violation) {
    if (length(violation) == 0L) {
        return(violation)
    }
    violation[[1L]] <- .cliLiteral(violation[[1L]])
    xIdx <- setdiff(which(names(violation) == "x"), 1L)
    for (k in xIdx) {
        violation[[k]] <- .cliLiteral(violation[[k]])
    }
    violation
}

## Order validation at the start of a step: stops on an invalid order unless
## `allowInvalidOrder` (then warns and returns TRUE), warns about redundant
## combinations, and about a log-scale form run on values that are not a
## plain logarithm (`approx`), once.
.checkStepOrder <- function(x, spec, row, allowInvalidOrder, approx) {
    priorSteps <- .splitSteps(row$steps)
    violation <- .detectOrderViolation(spec, row$name, row$scale, priorSteps)
    warned <- FALSE
    if (is.null(violation)) {
        warned <- .warnRedundantCombinations(
            spec, row$name, priorSteps, x, approx
        )
    } else if (!isTRUE(allowInvalidOrder)) {
        .mastroAbort(
            .escapeOrderViolation(violation),
            class = "mastro_error_order"
        )
    } else {
        esc <- .escapeOrderViolation(violation)
        .mastroWarn(
            c(
                esc[1L],
                "!" = paste(
                    "Proceeding because {.code allowInvalidOrder = TRUE};",
                    "downstream results will carry the invalid-order flag."
                )
            ),
            class = "mastro_warning_order"
        )
    }
    if (!isTRUE(warned)) {
        .warnApproximateLogForm(spec, row$name, approx)
    }
    !is.null(violation)
}
