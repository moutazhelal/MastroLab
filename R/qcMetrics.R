#' @include preflight.R
NULL

## Quality-control metrics and rule-based flagging for features, samples, and
## internal standards (Broadhurst et al. 2018, doi:10.1007/s11306-018-1367-3;
## Kirwan et al. 2022, doi:10.1007/s11306-022-01926-3).

.checkUnitFraction <- function(val, argName) {
    ok <- is.numeric(val) && length(val) == 1L && !is.na(val) &&
        val >= 0 && val <= 1
    if (!ok) {
        .mastroAbort(
            "{.arg {argName}} must be a single number between 0 and 1."
        )
    }
}

.checkNonNegativeScalar <- function(val, argName) {
    ok <- is.numeric(val) && length(val) == 1L && !is.na(val) && val >= 0
    if (!ok) {
        .mastroAbort("{.arg {argName}} must be a single non-negative number.")
    }
}

## Validates the QC thresholds and the detection states and returns them as
## the configuration list the QC workers read: the thresholds exactly as
## given, the states as a set (`.checkDetectedStates()`).
.validateQCThresholds <- function(
    maxRSD, maxDRatio, minQCDetection, minStudyDetection,
    maxBlankRatio, minDilutionCor, minSampleDetection,
    outlierAlpha, maxISDeviation, detectedStates
) {
    .checkNonNegativeScalar(maxRSD, "maxRSD")
    .checkNonNegativeScalar(maxDRatio, "maxDRatio")
    .checkUnitFraction(minQCDetection, "minQCDetection")
    .checkUnitFraction(minStudyDetection, "minStudyDetection")
    .checkNonNegativeScalar(maxBlankRatio, "maxBlankRatio")
    .checkUnitFraction(minDilutionCor, "minDilutionCor")
    .checkUnitFraction(minSampleDetection, "minSampleDetection")
    .checkUnitFraction(outlierAlpha, "outlierAlpha")
    .checkNonNegativeScalar(maxISDeviation, "maxISDeviation")
    list(
        maxRSD = maxRSD, maxDRatio = maxDRatio,
        minQCDetection = minQCDetection, minStudyDetection = minStudyDetection,
        maxBlankRatio = maxBlankRatio, minDilutionCor = minDilutionCor,
        minSampleDetection = minSampleDetection, outlierAlpha = outlierAlpha,
        maxISDeviation = maxISDeviation,
        detectedStates = .checkDetectedStates(detectedStates)
    )
}

.pickAutoQCLayer <- function(x, tbl, requireLinear, requireUnimputed) {
    ordered <- tbl[order(tbl$sequence, decreasing = TRUE), , drop = FALSE]
    for (idx in seq_len(nrow(ordered))) {
        row <- ordered[idx, , drop = FALSE]
        steps <- .splitSteps(row$steps)
        scaleOk <- !isTRUE(requireLinear) || identical(row$scale, "linear")
        impOk <- !isTRUE(requireUnimputed) ||
            !any(c("imputed", "scaled") %in% steps)
        if (scaleOk && impOk) {
            .checkProcessedCoverage(x, row$name)
            return(row)
        }
    }
    NULL
}

.resolveQCLayer <- function(
    x, from = NULL, requireLinear = TRUE, requireUnimputed = TRUE
) {
    tbl <- S4Vectors::metadata(x)$mastroRecord$layers
    if (is.null(from) && nrow(tbl) > 0L) {
        picked <- .pickAutoQCLayer(x, tbl, requireLinear, requireUnimputed)
        if (!is.null(picked)) {
            return(picked)
        }
        ordered <- tbl[order(tbl$sequence, decreasing = TRUE), , drop = FALSE]
        from <- ordered$name[1L]
    }
    row <- .pickTargetLayerRow(x, tbl, from, stepBackScaled = FALSE)
    .checkProcessedCoverage(x, row$name)
    steps <- .splitSteps(row$steps)
    if (isTRUE(requireLinear) && !identical(row$scale, "linear")) {
        .mastroAbort(
            c(
                "Layer {.val {row$name}} holds {.val {row$scale}} values.",
                "x" = "RSD, blank ratio, and total signal need linear data.",
                "i" = "Pass {.code from = \"raw\"} or a linear layer."
            ),
            class = "mastro_error_order"
        )
    }
    badStep <- isTRUE(requireUnimputed) &&
        any(c("imputed", "scaled") %in% steps)
    if (badStep) {
        .mastroAbort(
            c(
                "Layer {.val {row$name}} has already been imputed or scaled.",
                "x" = "QC and missingness metrics need unimputed intensities.",
                "i" = "Pass {.code from = \"raw\"} or an unimputed layer."
            ),
            class = "mastro_error_order"
        )
    }
    row
}

## Detection predicate used by every detection rate: a cell is detected when
## its value is a number above zero, or when its value is a gap and its label
## in the record of what each value was (`valueStatus`) is one of `states`
## (`qcMetrics(detectedStates = )`). Where zeros were declared measured
## values at import (`missingAs = "NA"`), a zero is not a detection, so
## detection rates agree with the log-based metrics, which cannot use a zero
## either. `status` holds the labels of the same cells as `values`; without
## it only the values decide.
.isDetected <- function(values, status = NULL, states = character()) {
    detected <- !is.na(values) & (values > 0)
    if (is.null(status) || length(states) == 0L) {
        return(detected)
    }
    counted <- status %in% states
    dim(counted) <- dim(values)
    detected | (is.na(values) & counted)
}

## The labels whose gaps may count as detected, and the default: a value
## above the detection limit but outside the range of quantification.
## "measured" counts only as a number above zero; "notDetected" and "missing"
## never count.
.detectableStates <- c("belowLOD", "belowLOQ", "aboveLOQ")
.defaultDetectedStates <- c("belowLOQ", "aboveLOQ")

## Checks `qcMetrics(detectedStates = )` and returns it as a set, in the
## order of the labels: a character vector of labels from
## `.detectableStates`, possibly empty.
.checkDetectedStates <- function(states) {
    ok <- is.character(states) && all(states %in% .detectableStates)
    if (!ok) {
        .abortDetectedStates(if (is.character(states)) {
            unique(states[!states %in% .detectableStates])
        } else {
            paste("an object of class", class(states)[1L])
        })
    }
    .detectableStates[.detectableStates %in% states]
}

.abortDetectedStates <- function(got) {
    .mastroAbort(c(
        "{.arg detectedStates} must name labels from
        {.val {(.detectableStates)}}, or be {.code character()}.",
        "x" = "Not allowed: {.val {got}}. A measured value counts as
            detected only when it is above zero; {.val notDetected} and
            {.val missing} never count.",
        "i" = "The default {.code c(\"belowLOQ\", \"aboveLOQ\")} counts a
            gap recorded as outside the range of quantification."
    ))
}

## The detection states used by the last `qcMetrics()` call on `x`, stored
## with its result; the default when `qcMetrics()` has not been run yet. A
## stored `character()` is kept.
.storedDetectedStates <- function(x) {
    qcMeta <- S4Vectors::metadata(x)$mastroRecord$results$qcMetrics$value
    if (is.null(qcMeta$detectedStates)) {
        return(.defaultDetectedStates)
    }
    qcMeta$detectedStates
}

## The substitute QC sample selection used by the last `qcMetrics()` call on
## `x`, stored with its result; NULL when default pooledQC labels were used.
.storedQCSamples <- function(x) {
    qcMeta <- S4Vectors::metadata(x)$mastroRecord$results$qcMetrics$value
    qcSamps <- qcMeta$qcSamples
    if (is.null(qcSamps) || length(qcSamps) == 0L) {
        return(NULL)
    }
    qcSamps
}

## What a filter that recomputed the metrics with `states` records in its
## provenance parameters: NULL when `states` matches `.defaultDetectedStates`,
## or `states` itself otherwise.
.recordableStates <- function(states) {
    if (setequal(states, .defaultDetectedStates)) {
        return(NULL)
    }
    states
}

## Relative standard deviation (%) across replicate columns (Broadhurst et al.
## 2018, doi:10.1007/s11306-018-1367-3). Parametric: 100 * SD / |mean|;
## non-parametric: 100 * (1.4826 * MAD) / |median| (MatrixGenerics::rowMads
## applies the 1.4826 consistency factor by default).
.calcRowRSD <- function(values, minN = 3L, robust = FALSE) {
    if (ncol(values) < minN) {
        return(rep(NA_real_, nrow(values)))
    }
    nObs <- MatrixGenerics::rowSums2(!is.na(values))
    if (isTRUE(robust)) {
        spread <- MatrixGenerics::rowMads(values, na.rm = TRUE)
        center <- abs(MatrixGenerics::rowMedians(values, na.rm = TRUE))
    } else {
        spread <- MatrixGenerics::rowSds(values, na.rm = TRUE)
        center <- abs(MatrixGenerics::rowMeans2(values, na.rm = TRUE))
    }
    out <- 100 * spread / center
    bad <- is.na(nObs) | (nObs < minN) | is.na(center) | (center <= 0)
    out[bad] <- NA_real_
    out
}

## Dispersion ratio (%) (Broadhurst et al. 2018, doi:10.1007/s11306-018-1367-3):
## technical spread in pooled QCs divided by biological + technical spread in
## study samples, 100 * SD_QC / SD_study (robust: 100 * MAD_QC / MAD_study).
## Lower is better (0% = no technical noise; <= 50% recommended).
.calcDRatio <- function(qcValues, studyValues, minN = 3L, robust = FALSE) {
    if (ncol(qcValues) < minN || ncol(studyValues) < minN) {
        return(rep(NA_real_, nrow(studyValues)))
    }
    nQC <- MatrixGenerics::rowSums2(!is.na(qcValues))
    nStudy <- MatrixGenerics::rowSums2(!is.na(studyValues))
    if (isTRUE(robust)) {
        num <- MatrixGenerics::rowMads(qcValues, na.rm = TRUE)
        den <- MatrixGenerics::rowMads(studyValues, na.rm = TRUE)
    } else {
        num <- MatrixGenerics::rowSds(qcValues, na.rm = TRUE)
        den <- MatrixGenerics::rowSds(studyValues, na.rm = TRUE)
    }
    out <- 100 * num / den
    bad <- (nQC < minN) | (nStudy < minN) | is.na(den) | (den <= 0)
    out[bad] <- NA_real_
    out
}

## Blank contribution ratio for the blanks of one type: median of the
## observed blank intensities / reference intensity, on linear data
## (Broadhurst et al. 2018, doi:10.1007/s11306-018-1367-3; Schiffman et al.
## 2019, doi:10.1186/s12859-019-2871-9). Non-detects are not counted as zeros:
## one contaminated blank among non-detecting ones still shows. A feature no
## blank of this type detects has ratio 0 (no evidence of contamination); a
## feature without a reference has NA, never Inf.
.calcBlankRatio <- function(blankValues, refMed) {
    if (ncol(blankValues) == 0L) {
        return(rep(NA_real_, length(refMed)))
    }
    blankMed <- MatrixGenerics::rowMedians(blankValues, na.rm = TRUE)
    blankMed[MatrixGenerics::rowSums2(!is.na(blankValues)) == 0L] <- 0
    out <- blankMed / refMed
    out[is.na(refMed) | (refMed <= 0)] <- NA_real_
    out
}

## Reference intensity for the blank ratio: the median over the QC-role
## injections when there are at least 3 of them and one detects the feature,
## otherwise the median over the study samples.
.calcBlankReference <- function(qcMat, stMat) {
    stMed <- MatrixGenerics::rowMedians(stMat, na.rm = TRUE)
    if (ncol(qcMat) < 3L) {
        return(stMed)
    }
    qcMed <- MatrixGenerics::rowMedians(qcMat, na.rm = TRUE)
    ifelse(is.na(qcMed), stMed, qcMed)
}

## Blank ratios per blank type (process, solvent), the worse of the two, the
## text naming the type(s) beyond `limit`, and a note where blank signal has
## no reference to be compared with.
.blankQCMetrics <- function(mat, status, masks, limit) {
    actF <- masks$actFeat
    refMed <- .calcBlankReference(
        mat[actF, masks$qc, drop = FALSE], mat[actF, masks$study, drop = FALSE]
    )
    blankMat <- mat[actF, masks$blank, drop = FALSE]
    ## Blanks whose only signal lies above the limit of quantification hold no
    ## number, but they are not clean: their ratio is unknown (NA), not 0.
    onlyAbove <- function(cols) {
        above <- status[actF, cols, drop = FALSE] == "aboveLOQ"
        measured <- !is.na(mat[actF, cols, drop = FALSE])
        rowSums(above) > 0L & rowSums(measured) == 0L
    }
    proc <- .calcBlankRatio(mat[actF, masks$processBlank, drop = FALSE], refMed)
    solv <- .calcBlankRatio(mat[actF, masks$solventBlank, drop = FALSE], refMed)
    aboveProc <- onlyAbove(masks$processBlank)
    aboveSolv <- onlyAbove(masks$solventBlank)
    proc[aboveProc] <- NA_real_
    solv[aboveSolv] <- NA_real_
    worst <- pmax(proc, solv, na.rm = TRUE)
    unknown <- (aboveProc | aboveSolv) & !(!is.na(worst) & worst > limit)
    worst[unknown] <- NA_real_
    over <- cbind(!is.na(proc) & proc > limit, !is.na(solv) & solv > limit)
    typeText <- c(
        "", " (process blank)", " (solvent blank)",
        " (process and solvent blanks)"
    )
    type <- typeText[1L + over[, 1L] + 2L * over[, 2L]]
    seen <- MatrixGenerics::rowSums2(!is.na(blankMat) & blankMat > 0) > 0L
    noRef <- seen & (is.na(refMed) | refMed <= 0)
    note <- ifelse(
        noRef,
        "blank ratio not computed: not detected in any QC or study sample", ""
    )
    note[unknown] <-
        "blank ratio not computed: blank above the limit of quantification"
    list(
        processBlankRatio = proc, solventBlankRatio = solv,
        blankRatio = worst, type = type, note = note
    )
}

## Dilution-series response correlation across dilutionQC injections (Sands et
## al. 2021, doi:10.1021/acs.analchem.0c03848).
.calcDilutionCor <- function(dilValues, dilFactors, minN = 3L) {
    nFeat <- nrow(dilValues)
    validD <- !is.na(dilFactors)
    if (sum(validD) < minN || stats::sd(dilFactors[validD]) <= 0) {
        return(rep(NA_real_, nFeat))
    }
    vapply(seq_len(nFeat), function(i) {
        y <- dilValues[i, ]
        ok <- !is.na(y) & validD
        if (sum(ok) < minN) {
            return(NA_real_)
        }
        yOk <- y[ok]
        dOk <- dilFactors[ok]
        if (stats::sd(yOk) <= 0 || stats::sd(dOk) <= 0) {
            return(NA_real_)
        }
        stats::cor(yOk, dOk, method = "pearson")
    }, numeric(1))
}

## Modified 80% rule (Yang et al. 2015, doi:10.3389/fmolb.2015.00004): the
## highest detection rate a feature reaches in any biological group. A group
## with a single study sample is not used: one sample cannot show an 80%
## detection rate, and it would rescue every feature detected in it
## spuriously. No usable group gives NA.
## `studyStatus` and `states` are passed on to `.isDetected()`.
.calcMaxGroupDetection <- function(
    studyValues, groupVec, studyStatus = NULL, states = character()
) {
    sizes <- table(groupVec)
    lvls <- names(sizes)[sizes >= 2L]
    if (length(lvls) == 0L) {
        return(rep(NA_real_, nrow(studyValues)))
    }
    perGrp <- vapply(lvls, function(lv) {
        inGrp <- !is.na(groupVec) & groupVec == lv
        subMat <- studyValues[, inGrp, drop = FALSE]
        subStatus <- if (!is.null(studyStatus)) {
            studyStatus[, inGrp, drop = FALSE]
        }
        MatrixGenerics::rowMeans2(.isDetected(subMat, subStatus, states))
    }, numeric(nrow(studyValues)))
    perGrp <- matrix(perGrp, nrow = nrow(studyValues))
    MatrixGenerics::rowMaxs(perGrp, na.rm = TRUE)
}

## Warns about group labels that would distort the modified 80% rule and
## returns the same statements as plain text for the provenance record.
.auditQCGroups <- function(groupVec, group) {
    sizes <- table(groupVec)
    single <- names(sizes)[sizes == 1L]
    lower <- tolower(names(sizes))
    clash <- names(sizes)[lower %in% lower[duplicated(lower)]]
    notes <- character()
    if (length(single) > 0L) {
        .mastroWarn(
            c(
                "Group(s) {.val {single}} in {.code colData(x)${group}} have a
                single study sample and are not used for the detection rule.",
                "x" = "One sample cannot show a detection rate across a group;
                    it would rescue every feature detected in it.",
                "i" = "Correct the label if it is a typing variant of another
                    group."
            ),
            class = "mastro_warning_input"
        )
        notes <- c(notes, paste(
            "groups with a single study sample not used for the detection",
            "rule:", paste(single, collapse = ", ")
        ))
    }
    if (length(clash) > 0L) {
        .mastroWarn(
            c(
                "Group labels {.val {clash}} in {.code colData(x)${group}}
                differ only in letter case and are treated as different
                groups.",
                "i" = "Make the labels identical if they are one group."
            ),
            class = "mastro_warning_input"
        )
        notes <- c(notes, paste(
            "group labels differing only in letter case:",
            paste(clash, collapse = ", ")
        ))
    }
    notes
}

## Per-feature QC metrics on the active features (rows) of `mat`. Technical
## precision is measured on the QC-role injections only, biological spread on
## the study samples only; blanks and dilution QCs enter neither (Broadhurst et
## al. 2018, doi:10.1007/s11306-018-1367-3).
## `status` is the record of what each value was, cell by cell with `mat`.
.featureQCMetrics <- function(mat, status, masks, groupVec, dilFactors, cfg) {
    actF <- masks$actFeat
    qcMat <- mat[actF, masks$qc, drop = FALSE]
    stMat <- mat[actF, masks$study, drop = FALSE]
    qcStatus <- status[actF, masks$qc, drop = FALSE]
    stStatus <- status[actF, masks$study, drop = FALSE]
    states <- cfg$detectedStates
    naVec <- rep(NA_real_, sum(actF))
    blank <- .blankQCMetrics(mat, status, masks, cfg$maxBlankRatio)
    metrics <- data.frame(
        qcDetectionRate = if (ncol(qcMat) > 0L) {
            MatrixGenerics::rowMeans2(.isDetected(qcMat, qcStatus, states))
        } else {
            naVec
        },
        qcN = as.integer(MatrixGenerics::rowSums2(!is.na(qcMat))),
        qcRSD = .calcRowRSD(qcMat, minN = 3L, robust = FALSE),
        qcRobustRSD = .calcRowRSD(qcMat, minN = 3L, robust = TRUE),
        studyDetectionRate = if (ncol(stMat) > 0L) {
            MatrixGenerics::rowMeans2(.isDetected(stMat, stStatus, states))
        } else {
            naVec
        },
        maxGroupDetectionRate = if (!is.null(groupVec)) {
            .calcMaxGroupDetection(stMat, groupVec, stStatus, states)
        } else {
            naVec
        },
        dRatio = .calcDRatio(qcMat, stMat, minN = 3L, robust = FALSE),
        robustDRatio = .calcDRatio(qcMat, stMat, minN = 3L, robust = TRUE),
        blankRatio = blank$blankRatio,
        processBlankRatio = blank$processBlankRatio,
        solventBlankRatio = blank$solventBlankRatio,
        dilutionCor = .calcDilutionCor(
            mat[actF, masks$dil, drop = FALSE], dilFactors, minN = 3L
        ),
        stringsAsFactors = FALSE
    )
    list(
        metrics = metrics, suffix = list(flagBlank = blank$type),
        note = blank$note
    )
}

## The feature rules as data: which stored metric each rule reads (it depends
## on `robust` and on whether group labels are used), the direction, the
## threshold as given by the user, and whether the design allows the rule.
.featureQCRules <- function(cfg, masks, hasGroup) {
    rsdCol <- if (isTRUE(cfg$robust)) "qcRobustRSD" else "qcRSD"
    drCol <- if (isTRUE(cfg$robust)) "robustDRatio" else "dRatio"
    detCol <- if (hasGroup) "maxGroupDetectionRate" else "studyDetectionRate"
    data.frame(
        flag = c(
            "flagQCRSD", "flagDRatio", "flagQCDetection",
            "flagStudyDetection", "flagBlank", "flagDilution"
        ),
        rule = c(
            "qcRSD", "dRatio", "qcDetection", "studyDetection",
            "blankRatio", "dilutionCor"
        ),
        ## The reason text names the statistic that was compared with the
        ## threshold, not the rule name.
        label = c(
            rsdCol, drCol, "qcDetection",
            if (hasGroup) "maxGroupDetection" else "studyDetection",
            "blankRatio", "dilutionCor"
        ),
        metric = c(
            rsdCol, drCol, "qcDetectionRate", detCol, "blankRatio",
            "dilutionCor"
        ),
        above = c(TRUE, TRUE, FALSE, FALSE, TRUE, FALSE),
        limit = c(
            cfg$maxRSD, cfg$maxDRatio, cfg$minQCDetection,
            cfg$minStudyDetection, cfg$maxBlankRatio, cfg$minDilutionCor
        ),
        percent = c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE),
        format = "%s %.2f %s %.2f",
        applies = c(
            TRUE, TRUE, sum(masks$qc) >= 3L, sum(masks$study) >= 1L,
            TRUE, TRUE
        ),
        stringsAsFactors = FALSE
    )
}

## Applies each rule to its metric: a value is flagged when it is observed
## and lies beyond the threshold (strictly). Returns the logical flag matrix
## and one human-readable reason per row, e.g. "qcRSD 34.9% > 30.0%".
## `suffix` (named by flag) adds row-specific text to a rule's reason, such
## as the blank type or the ion mode the value comes from.
.applyQCRules <- function(metrics, rules, suffix = list()) {
    nRows <- nrow(metrics)
    flags <- matrix(
        FALSE, nrow = nRows, ncol = nrow(rules),
        dimnames = list(NULL, rules$flag)
    )
    parts <- matrix("", nrow = nRows, ncol = nrow(rules))
    for (k in seq_len(nrow(rules))) {
        val <- metrics[[rules$metric[k]]]
        beyond <- if (rules$above[k]) {
            val > rules$limit[k]
        } else {
            val < rules$limit[k]
        }
        flags[, k] <- rules$applies[k] & !is.na(val) & beyond
        fmt <- if (rules$percent[k]) {
            "%s %.1f%% %s %.1f%%"
        } else {
            rules$format[k]
        }
        parts[flags[, k], k] <- sprintf(
            fmt, rules$label[k], val[flags[, k]],
            if (rules$above[k]) ">" else "<", rules$limit[k]
        )
        extra <- suffix[[rules$flag[k]]]
        if (!is.null(extra)) {
            parts[flags[, k], k] <- paste0(
                parts[flags[, k], k], extra[flags[, k]]
            )
        }
    }
    reasons <- apply(parts, 1L, function(p) {
        paste(p[nzchar(p)], collapse = "; ")
    })
    list(flags = flags, reasons = as.character(reasons))
}

## Spreads a table computed on the kept rows over all rows: numbers become
## NA, flags FALSE and text "" on the rows that were left out (excluded
## features or samples are excluded from every metric).
.expandRows <- function(df, keep) {
    out <- lapply(df, function(col) {
        fill <- if (is.logical(col)) {
            FALSE
        } else if (is.character(col)) {
            ""
        } else {
            NA
        }
        full <- rep(methods::as(fill, class(col)[1L]), length(keep))
        full[keep] <- col
        full
    })
    as.data.frame(out, stringsAsFactors = FALSE)
}

.batchRSDSuffix <- function(worstBatch, cfg) {
    if (is.null(worstBatch) || !isTRUE(worstBatch$hasMultiBatch)) {
        return(NULL)
    }
    vals <- if (isTRUE(cfg$robust)) {
        worstBatch$qcRobustRSD
    } else {
        worstBatch$qcRSD
    }
    out <- rep(" (per-batch RSD unavailable)", length(vals))
    ok <- is.finite(vals)
    within <- ok & (vals > cfg$maxRSD)
    across <- ok & !within
    if (any(within)) {
        out[within] <- sprintf(
            " (within batch: worst batch %.1f%%)", vals[within]
        )
    }
    if (any(across)) {
        out[across] <- sprintf(
            " (across batches only: worst batch %.1f%% <= %.1f%%)",
            vals[across], cfg$maxRSD
        )
    }
    out
}

.computeFeatureQCTable <- function(
    mat, status, x, masks, groupVec, dilFactors, cfg, worstBatch = NULL
) {
    feat <- .featureQCMetrics(mat, status, masks, groupVec, dilFactors, cfg)
    rules <- .featureQCRules(cfg, masks, hasGroup = !is.null(groupVec))
    suffix <- feat$suffix
    rsdSuf <- .batchRSDSuffix(worstBatch, cfg)
    if (!is.null(rsdSuf)) {
        suffix$flagQCRSD <- rsdSuf
    }
    res <- .applyQCRules(feat$metrics, rules, suffix)
    tbl <- cbind(
        feat$metrics, as.data.frame(res$flags),
        qcFlagged = rowSums(res$flags) > 0L,
        qcFlagReason = res$reasons, qcNote = feat$note,
        stringsAsFactors = FALSE
    )
    .expandRows(tbl, masks$actFeat)
}

## Across-group Relative Log Abundance (De Livera et al. 2012,
## doi:10.1021/ac302748b): subtract each feature's median log2 intensity across
## samples of the same role, then summarize each sample by its median and IQR.
.calcSampleRLA <- function(logMat) {
    if (ncol(logMat) == 0L || nrow(logMat) == 0L) {
        return(list(
            median = rep(NA_real_, ncol(logMat)),
            iqr = rep(NA_real_, ncol(logMat))
        ))
    }
    featMed <- MatrixGenerics::rowMedians(logMat, na.rm = TRUE)
    rla <- logMat - featMed
    list(
        median = MatrixGenerics::colMedians(rla, na.rm = TRUE),
        iqr = MatrixGenerics::colIQRs(rla, na.rm = TRUE)
    )
}

.bowleySkewness <- function(colVals) {
    obs <- colVals[!is.na(colVals)]
    if (length(obs) < 4L) {
        return(0)
    }
    qs <- stats::quantile(obs, probs = c(0.25, 0.50, 0.75), names = FALSE)
    denom <- qs[3L] - qs[1L]
    if (denom <= 0) 0 else (qs[3L] + qs[1L] - 2 * qs[2L]) / denom
}

## Per-sample summaries used by the outlier distance: detection rate, and the
## median, IQR and Bowley skewness of the sample's log2 intensities.
.sampleOutlierSummaries <- function(logStudyMat, detStudy) {
    cbind(
        detection = detStudy,
        median = MatrixGenerics::colMedians(logStudyMat, na.rm = TRUE),
        iqr = MatrixGenerics::colIQRs(logStudyMat, na.rm = TRUE),
        skewness = vapply(seq_len(ncol(logStudyMat)), function(j) {
            .bowleySkewness(logStudyMat[, j])
        }, numeric(1))
    )
}

## Multivariate sample outlier distance across standardized per-sample
## summaries (Matzke et al. 2011, doi:10.1093/bioinformatics/btr479; Stratton
## et al. 2019, doi:10.1021/acs.jproteome.8b00760).
##
## In words: each summary is centered on its median and divided by its MAD;
## the mean and the classical covariance are estimated on the samples whose
## standardized summaries all lie within 3.5 (when at least k + 2 remain); a
## ridge of 0.05 is added to the covariance diagonal; the squared Mahalanobis
## distance of every sample is referred to chi-square(df = k). No flag rate is
## forced.
##
## Assumptions and limits: the chi-square reference holds for a known mean
## and covariance. Here both are estimated, on a trimmed subset, so the
## p-value is approximate and anti-conservative in small studies. Measured
## per-sample false-flag rate (iid Gaussian summaries, k = 4, and clean
## simulateMetabolomics() data; 3e4 to 4e5 p-values per setting) at a
## nominal 0.001: 2.0-2.1% at n = 16, 0.30-0.38% at n = 40, 0.10-0.15% at
## n = 100; at a nominal 0.01: 2.8-3.0%, 0.8-0.9%, 0.7% (conservative).
## The exact small-sample law of an in-sample distance,
## (n - 1)^2 / n * Beta(k / 2, (n - k - 1) / 2) (Gnanadesikan and Kettenring
## 1972, doi:10.2307/2528963), holds only for a mean and covariance fitted on
## all n samples: referred to it, this trimmed fit flags 3.3% at n = 16 (with
## or without the ridge), and dropping the trimming lets two under-injected
## samples mask each other.
## This is neither a robust covariance estimator (MCD) nor a robust-PCA
## score/orthogonal distance.
##
## Samples with a missing summary (no usable values) are left out of the fit
## and get NA; fewer than 6 usable samples give NA for all.
.calcSampleOutlierDist <- function(rawSum) {
    nSamp <- nrow(rawSum)
    out <- list(dist = rep(NA_real_, nSamp), pval = rep(NA_real_, nSamp))
    usable <- stats::complete.cases(rawSum)
    useSum <- rawSum[usable, , drop = FALSE]
    colMed <- apply(useSum, 2L, stats::median)
    colMad <- apply(useSum, 2L, stats::mad)
    keepCols <- !is.na(colMad) & (colMad > 1e-8)
    if (sum(usable) < 6L || sum(keepCols) == 0L) {
        return(out)
    }
    zMat <- sweep(useSum[, keepCols, drop = FALSE], 2L, colMed[keepCols], "-")
    zMat <- sweep(zMat, 2L, colMad[keepCols], "/")
    kUse <- ncol(zMat)
    inliers <- apply(abs(zMat), 1L, max) <= 3.5
    fitMat <- if (sum(inliers) >= (kUse + 2L)) {
        zMat[inliers, , drop = FALSE]
    } else {
        zMat
    }
    covMat <- stats::cov(fitMat) + diag(0.05, kUse)
    d2 <- stats::mahalanobis(zMat, center = colMeans(fitMat), cov = covMat)
    out$dist[usable] <- as.numeric(d2)
    out$pval[usable] <- stats::pchisq(d2, df = kUse, lower.tail = FALSE)
    out
}

.positiveLog2 <- function(mat) {
    mat[!is.na(mat) & mat <= 0] <- NA_real_
    log2(mat)
}

.computeISDriftStats <- function(logIs, cd, actIdx) {
    nIs <- nrow(logIs)
    slopes <- rep(NA_real_, nIs)
    r2s <- rep(NA_real_, nIs)
    if (!"injectionOrder" %in% colnames(cd) || length(actIdx) < 4L) {
        return(list(slope = slopes, r2 = r2s))
    }
    inj <- as.numeric(cd$injectionOrder[actIdx])
    for (i in seq_len(nIs)) {
        yi <- logIs[i, actIdx]
        ok <- !is.na(yi) & !is.na(inj)
        canFit <- (sum(ok) >= 4L) && (stats::sd(yi[ok]) > 0) &&
            (stats::sd(inj[ok]) > 0)
        if (canFit) {
            fit <- stats::lm(yi[ok] ~ I(inj[ok] - mean(inj[ok])))
            slopes[i] <- unname(stats::coef(fit)[2L])
            r2s[i] <- summary(fit)$r.squared
        }
    }
    list(slope = slopes, r2 = r2s)
}

## Per-sample internal-standard deviation: the median, over standards, of the
## absolute robust z-score |log2(IS) - median| / MAD, where median and MAD
## (scaled by 1.4826) are taken per standard over the study and pooled-QC
## injections.
.calcISDeviation <- function(subLog) {
    meds <- MatrixGenerics::rowMedians(subLog, na.rm = TRUE)
    mads <- MatrixGenerics::rowMads(subLog, na.rm = TRUE)
    validR <- !is.na(mads) & (mads > 0)
    if (!any(validR)) {
        return(rep(NA_real_, ncol(subLog)))
    }
    zAbs <- abs(subLog[validR, , drop = FALSE] - meds[validR]) / mads[validR]
    MatrixGenerics::colMedians(zAbs, na.rm = TRUE)
}

## Internal-standard deviation of every sample, computed separately for each
## ion mode so a loss of signal in one mode is not diluted by the standards
## of the other. `worst` is the largest per-mode value and `worstMode` the
## mode it comes from. Standards without a recorded mode form one set and
## give no per-mode columns.
.isDeviationByMode <- function(logIs, modes, actIdx, nCols) {
    worst <- rep(NA_real_, nCols)
    if (length(actIdx) < 3L) {
        return(list(
            worst = worst, worstMode = rep(NA_character_, nCols),
            byMode = data.frame(row.names = seq_len(nCols))
        ))
    }
    known <- !all(is.na(modes))
    modes[is.na(modes)] <- "unspecified"
    lvls <- sort(unique(modes))
    devs <- matrix(NA_real_, nrow = nCols, ncol = length(lvls))
    for (m in seq_along(lvls)) {
        devs[actIdx, m] <- .calcISDeviation(
            logIs[modes == lvls[m], actIdx, drop = FALSE]
        )
    }
    hasAny <- MatrixGenerics::rowSums2(!is.na(devs)) > 0L
    worst[hasAny] <- MatrixGenerics::rowMaxs(
        devs[hasAny, , drop = FALSE], na.rm = TRUE
    )
    worstMode <- rep(NA_character_, nCols)
    worstMode[hasAny] <- lvls[max.col(
        replace(devs[hasAny, , drop = FALSE], is.na(devs[hasAny, ]), -Inf),
        ties.method = "first"
    )]
    byMode <- as.data.frame(devs)
    colnames(byMode) <- paste0(
        "sampleISDeviation", toupper(substring(lvls, 1L, 1L)),
        substring(lvls, 2L)
    )
    list(
        worst = worst,
        worstMode = if (known) worstMode else rep(NA_character_, nCols),
        byMode = if (known) byMode else byMode[, 0L, drop = FALSE]
    )
}

.isStabilityTable <- function(isExp, isMat, logIs, masks, cd, actIdx) {
    drift <- .computeISDriftStats(logIs, cd, actIdx)
    qcIs <- isMat[, masks$qc, drop = FALSE]
    stIs <- isMat[, masks$study, drop = FALSE]
    data.frame(
        standardId = rownames(isExp),
        ionMode = .isIonModes(isExp),
        qcRSD = .calcRowRSD(qcIs, 3L, FALSE),
        qcRobustRSD = .calcRowRSD(qcIs, 3L, TRUE),
        studyRSD = .calcRowRSD(stIs, 3L, FALSE),
        studyRobustRSD = .calcRowRSD(stIs, 3L, TRUE),
        driftSlopeLog2 = drift$slope,
        driftR2 = drift$r2,
        stringsAsFactors = FALSE
    )
}

.isIonModes <- function(isExp) {
    isRd <- SummarizedExperiment::rowData(isExp)
    if ("ionMode" %in% colnames(isRd)) {
        as.character(isRd$ionMode)
    } else {
        rep(NA_character_, nrow(isExp))
    }
}

.computeISTableAndDeviation <- function(x, layerName, masks) {
    none <- list(
        table = data.frame(),
        deviation = .isDeviationByMode(NULL, NULL, integer(), ncol(x))
    )
    isExp <- .internalStandardsOf(x)
    if (is.null(isExp)) {
        return(none)
    }
    hasAssay <- layerName %in% SummarizedExperiment::assayNames(isExp)
    if (nrow(isExp) == 0L || !hasAssay) {
        return(none)
    }
    isMat <- as.matrix(SummarizedExperiment::assay(isExp, layerName))
    logIs <- .positiveLog2(isMat)
    actIdx <- which(masks$actSamp & (masks$roles %in% c("study", "pooledQC")))
    tbl <- .isStabilityTable(
        isExp, isMat, logIs, masks, SummarizedExperiment::colData(x), actIdx
    )
    list(
        table = tbl,
        deviation = .isDeviationByMode(
            logIs, .isIonModes(isExp), actIdx, ncol(x)
        )
    )
}

## Per-sample QC metrics over the active features: detection rate, total
## signal and median log2 intensity for every active sample; Relative Log
## Abundance within the study samples and within the QC-role samples; the
## outlier distance within the study samples. The detection rate reads the
## record `status` with `states`, as every detection rate does.
.sampleQCMetrics <- function(mat, status, masks, isDev, states) {
    naVec <- rep(NA_real_, ncol(mat))
    out <- data.frame(
        sampleDetectionRate = naVec, sampleTotalSignal = naVec,
        sampleMedianLogIntensity = naVec, sampleRLAMedian = naVec,
        sampleRLAIQR = naVec, sampleISDeviation = isDev$worst,
        sampleOutlierDistance = naVec, sampleOutlierPValue = naVec
    )
    out <- cbind(out, isDev$byMode, sampleISWorstMode = isDev$worstMode)
    actS <- masks$actSamp
    if (!any(masks$actFeat)) {
        out$qcSampleNote <- rep("", nrow(out))
        return(out)
    }
    subMat <- mat[masks$actFeat, , drop = FALSE]
    logMat <- .positiveLog2(subMat)
    if (any(actS)) {
        actMat <- subMat[, actS, drop = FALSE]
        actStatus <- status[masks$actFeat, actS, drop = FALSE]
        out$sampleDetectionRate[actS] <- MatrixGenerics::colMeans2(
            .isDetected(actMat, actStatus, states)
        )
        out$sampleTotalSignal[actS] <- MatrixGenerics::colSums2(
            actMat, na.rm = TRUE
        )
        out$sampleMedianLogIntensity[actS] <- MatrixGenerics::colMedians(
            logMat[, actS, drop = FALSE], na.rm = TRUE
        )
    }
    for (role in c("study", "qc")) {
        idx <- masks[[role]]
        if (any(idx)) {
            rla <- .calcSampleRLA(logMat[, idx, drop = FALSE])
            out$sampleRLAMedian[idx] <- rla$median
            out$sampleRLAIQR[idx] <- rla$iqr
        }
    }
    .addSampleOutlier(out, logMat, masks$study)
}

.addSampleOutlier <- function(out, logMat, study) {
    out$qcSampleNote <- rep("", nrow(out))
    if (sum(study) < 6L || nrow(logMat) < 4L) {
        return(out)
    }
    sums <- .sampleOutlierSummaries(
        logMat[, study, drop = FALSE], out$sampleDetectionRate[study]
    )
    res <- .calcSampleOutlierDist(sums)
    out$sampleOutlierDistance[study] <- res$dist
    out$sampleOutlierPValue[study] <- res$pval
    noSummary <- which(study)[!stats::complete.cases(sums)]
    out$qcSampleNote[noSummary] <- paste(
        "outlier distance not computed:",
        "too few observed values to summarize this sample"
    )
    out
}

## The sample rules as data (see .featureQCRules). The outlier rule compares
## a p-value with `outlierAlpha`; the other two compare a metric with a limit.
.sampleQCRules <- function(cfg) {
    data.frame(
        flag = c("flagSampleDetection", "flagSampleOutlier", "flagSampleIS"),
        rule = c("sampleDetection", "sampleOutlier", "sampleIS"),
        label = c("sampleDetection", "outlierP", "ISDeviation"),
        metric = c(
            "sampleDetectionRate", "sampleOutlierPValue", "sampleISDeviation"
        ),
        above = c(FALSE, FALSE, TRUE),
        limit = c(
            cfg$minSampleDetection, cfg$outlierAlpha, cfg$maxISDeviation
        ),
        percent = FALSE,
        format = c("%s %.2f %s %.2f", "%s %.2e %s %.2e", "%s %.2f %s %.2f"),
        applies = TRUE,
        stringsAsFactors = FALSE
    )
}

.computeSampleQCTable <- function(mat, status, x, masks, isDev, cfg) {
    metrics <- .sampleQCMetrics(
        mat, status, masks, isDev, cfg$detectedStates
    )
    ## Detection and IS rules judge study and pooled-QC injections only; the
    ## outlier rule judges study samples only (its p-value exists only there).
    judged <- metrics
    checkRole <- masks$actSamp & (masks$roles %in% c("study", "pooledQC"))
    judged$sampleDetectionRate[!checkRole] <- NA_real_
    judged$sampleISDeviation[!checkRole] <- NA_real_
    judged$sampleOutlierPValue[!masks$study] <- NA_real_
    modeText <- ifelse(
        is.na(isDev$worstMode), "", sprintf(" (%s mode)", isDev$worstMode)
    )
    res <- .applyQCRules(
        judged, .sampleQCRules(cfg), list(flagSampleIS = modeText)
    )
    noteCol <- colnames(metrics) == "qcSampleNote"
    cbind(
        metrics[, !noteCol, drop = FALSE], as.data.frame(res$flags),
        qcSampleFlagged = rowSums(res$flags) > 0L,
        qcSampleFlagReason = res$reasons,
        qcSampleNote = metrics$qcSampleNote, stringsAsFactors = FALSE
    )
}

## Per-batch summary of pooled-QC precision: the median QC RSD of each batch
## and the share of assessable features at or under `maxRSD` (computed per
## batch and overall).
.computeBatchQCRSD <- function(mat, x, batch, masks, cfg) {
    cd <- SummarizedExperiment::colData(x)
    if (is.null(batch) || !batch %in% colnames(cd) || sum(masks$qc) < 3L) {
        return(data.frame())
    }
    bVec <- as.character(cd[[batch]])
    lvls <- unique(bVec[masks$actSamp & !is.na(bVec)])
    if (length(lvls) < 2L) {
        return(data.frame())
    }
    subMat <- mat[masks$actFeat, , drop = FALSE]
    rows <- lapply(lvls, function(lv) {
        bQc <- masks$qc & !is.na(bVec) & (bVec == lv)
        rsds <- .calcRowRSD(subMat[, bQc, drop = FALSE], 3L, cfg$robust)
        validR <- rsds[!is.na(rsds)]
        data.frame(
            batch = lv,
            nQC = sum(bQc),
            medianQCRSD = stats::median(rsds, na.rm = TRUE),
            pctUnderMax = if (length(validR) > 0L) {
                100 * mean(validR <= cfg$maxRSD)
            } else {
                NA_real_
            },
            stringsAsFactors = FALSE
        )
    })
    do.call(rbind, rows)
}

## Per-batch, per-feature QC metrics (computed per batch and overall): QC
## detection rate, QC RSD (parametric and robust) and D-ratio (parametric and
## robust) of every active feature within every batch, with the same
## definitions and the same minimum of 3 observed values as the overall
## metrics. One row per feature and batch; no rows when there is no batch
## column. The detection rate reads the record `status` with `states`, as
## every detection rate does.
.computeBatchFeatureQC <- function(mat, status, x, batch, masks, states) {
    cd <- SummarizedExperiment::colData(x)
    hasBatch <- !is.null(batch) && batch %in% colnames(cd)
    bVec <- if (hasBatch) as.character(cd[[batch]]) else character()
    lvls <- unique(bVec[masks$actSamp & !is.na(bVec)])
    subMat <- mat[masks$actFeat, , drop = FALSE]
    subStatus <- status[masks$actFeat, , drop = FALSE]
    rows <- lapply(lvls, function(lv) {
        inBatch <- !is.na(bVec) & (bVec == lv)
        qcMat <- subMat[, masks$qc & inBatch, drop = FALSE]
        qcStatus <- subStatus[, masks$qc & inBatch, drop = FALSE]
        stMat <- subMat[, masks$study & inBatch, drop = FALSE]
        data.frame(
            featureId = rownames(x)[masks$actFeat],
            batch = lv,
            nQC = ncol(qcMat),
            nStudy = ncol(stMat),
            qcDetectionRate = if (ncol(qcMat) > 0L) {
                MatrixGenerics::rowMeans2(
                    .isDetected(qcMat, qcStatus, states)
                )
            } else {
                NA_real_
            },
            qcRSD = .calcRowRSD(qcMat, 3L, FALSE),
            qcRobustRSD = .calcRowRSD(qcMat, 3L, TRUE),
            dRatio = .calcDRatio(qcMat, stMat, 3L, FALSE),
            robustDRatio = .calcDRatio(qcMat, stMat, 3L, TRUE),
            stringsAsFactors = FALSE
        )
    })
    if (length(rows) == 0L) {
        return(.emptyBatchFeatureQC())
    }
    do.call(rbind, rows)
}

.emptyBatchFeatureQC <- function() {
    data.frame(
        featureId = character(), batch = character(), nQC = integer(),
        nStudy = integer(), qcDetectionRate = numeric(), qcRSD = numeric(),
        qcRobustRSD = numeric(), dRatio = numeric(),
        robustDRatio = numeric(), stringsAsFactors = FALSE
    )
}

## Largest per-batch value of `column` for every feature of `ids`, over the
## batches in which it could be assessed (NA when in none).
.worstBatchValue <- function(byBatch, column, ids) {
    out <- stats::setNames(rep(NA_real_, length(ids)), ids)
    ok <- !is.na(byBatch[[column]])
    if (any(ok)) {
        worst <- tapply(byBatch[[column]][ok], byBatch$featureId[ok], max)
        out[names(worst)] <- as.numeric(worst)
    }
    unname(out)
}

## Everything qcMetrics() measures on one layer, as a list of tables. The
## record of what each value was is read once, at the dimensions of the
## layer, and handed to every detection rate with the values.
.computeQCTables <- function(x, layerName, masks, groupVec, batch, cfg) {
    mat <- as.matrix(SummarizedExperiment::assay(x, layerName))
    status <- as.matrix(.valueStatusOf(x))
    byBatch <- .computeBatchFeatureQC(
        mat, status, x, batch, masks, cfg$detectedStates
    )
    worstRSD <- .worstBatchValue(byBatch, "qcRSD", rownames(x))
    worstRob <- .worstBatchValue(byBatch, "qcRobustRSD", rownames(x))
    featDf <- .computeFeatureQCTable(
        mat, status, x, masks, groupVec,
        .extractDilutionFactors(x, masks$dil, strict = cfg$minDilutionCor > 0),
        cfg,
        worstBatch = list(
            hasMultiBatch = length(unique(byBatch$batch)) >= 2L,
            qcRSD = worstRSD[masks$actFeat],
            qcRobustRSD = worstRob[masks$actFeat]
        )
    )
    featDf$worstBatchQCRSD <- worstRSD
    featDf$worstBatchQCRobustRSD <- worstRob
    isRes <- .computeISTableAndDeviation(x, layerName, masks)
    list(
        features = featDf,
        samples = .computeSampleQCTable(
            mat, status, x, masks, isRes$deviation, cfg
        ),
        internalStandards = isRes$table,
        batchRSD = .computeBatchQCRSD(mat, x, batch, masks, cfg),
        byBatch = byBatch
    )
}

.extractGroupVector <- function(x, group, studyMask) {
    if (is.null(group)) {
        return(NULL)
    }
    cd <- SummarizedExperiment::colData(x)
    validCol <- is.character(group) && length(group) == 1L &&
        group %in% colnames(cd)
    if (!validCol) {
        .mastroAbort(c(
            "Grouping column {.val {group}} not found in {.code colData(x)}.",
            "i" = "Available columns: {.val {colnames(cd)}}."
        ))
    }
    as.character(cd[[group]][studyMask])
}

.validateDilutionAmounts <- function(vals, sampleIds = NULL) {
    nonMissing <- !is.na(vals)
    bad <- nonMissing & (!is.finite(vals) | vals <= 0)
    if (any(bad)) {
        badIdx <- which(bad)
        badLabels <- if (!is.null(sampleIds)) {
            sprintf("%s (%s)", sampleIds[badIdx], as.character(vals[badIdx]))
        } else {
            as.character(vals[badIdx])
        }
        .mastroAbort(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "Column \"dilutionFactor\" contains %d invalid",
                        "dilution amount(s): %s."
                    ),
                    length(badIdx), .formatExamples(badLabels)
                )),
                "x" = paste(
                    "Dilution factors for `dilutionQC` injections must be",
                    "finite positive numbers (or `NA` when missing)."
                ),
                "i" = paste(
                    "Use strictly positive relative amounts (e.g. 0.125,",
                    "0.25, 0.5, 1); record blanks with `sampleType`",
                    "\"solventBlank\" or \"processBlank\"."
                )
            ),
            class = "mastro_error_input"
        )
    }
    vals
}

.extractDilutionFactors <- function(x, dilMask, strict = TRUE) {
    if (!any(dilMask)) {
        return(numeric())
    }
    cd <- SummarizedExperiment::colData(x)
    if (!"dilutionFactor" %in% colnames(cd)) {
        return(rep(NA_real_, sum(dilMask)))
    }
    dilIds <- if (!is.null(colnames(x))) colnames(x)[dilMask] else NULL
    parseFn <- function() {
        vals <- .parseNumericMetadataColumn(
            cd$dilutionFactor[dilMask],
            colName = "dilutionFactor",
            sampleIds = dilIds,
            what = "dilution factor"
        )
        .validateDilutionAmounts(vals, sampleIds = dilIds)
    }
    if (isTRUE(strict)) {
        return(parseFn())
    }
    tryCatch(
        parseFn(),
        mastro_error_input = function(e) {
            .mastroWarn(
                c(
                    paste(
                        "Ignored invalid `dilutionFactor` values because",
                        "dilution correlation was not requested",
                        "(`minDilutionCor = 0`); `dilutionCor` is NA."
                    ),
                    "i" = paste(
                        "Fix `colData(x)$dilutionFactor` before filtering",
                        "with `minDilutionCor > 0`."
                    )
                ),
                class = "mastro_warning_input"
            )
            rep(NA_real_, sum(dilMask))
        }
    )
}

.buildSampleMasks <- function(x, qcSamples) {
    roles <- .sampleRoles(x)
    actSamp <- .activeSamples(x)
    ## A study sample named in `qcSamples` plays the QC role and is no longer
    ## on the study side.
    qc <- .selectSampleMask(x, "qc", qcSamples = qcSamples)
    list(
        actFeat = .activeFeatures(x),
        actSamp = actSamp,
        roles = roles,
        study = .selectSampleMask(x, "study") & !qc,
        qc = qc,
        blank = .selectSampleMask(x, "blank"),
        processBlank = actSamp & (roles == "processBlank"),
        solventBlank = actSamp & (roles == "solventBlank"),
        dil = .selectSampleMask(x, "dilutionQC")
    )
}

## Checks that samples the user put in the QC role cover the run and every
## batch. Warns, and returns the statements as text for the provenance
## record, when a batch holding study samples has no QC-role sample, or when
## study samples were injected before the first or after the last QC-role
## injection. Nothing is checked when the pooled QCs play the role themselves
## (`qcSamples = NULL`).
.auditQCCoverage <- function(x, masks, qcSamples, batch) {
    notes <- character()
    if (is.null(qcSamples) || !any(masks$qc)) {
        return(notes)
    }
    cd <- SummarizedExperiment::colData(x)
    if (!is.null(batch) && batch %in% colnames(cd)) {
        bVec <- as.character(cd[[batch]])
        bare <- setdiff(unique(bVec[masks$study]), bVec[masks$qc])
        bare <- bare[!is.na(bare)]
        if (length(bare) > 0L) {
            .mastroWarn(
                c(
                    "Batch(es) {.val {bare}} hold study samples but no QC-role
                    sample from {.arg qcSamples}.",
                    "x" = "QC precision, and anything fitted on the QC role,
                        says nothing about these batches.",
                    "i" = "Name repeated injections from every batch."
                ),
                class = "mastro_warning_requirement"
            )
            notes <- c(notes, paste(
                "batches with study samples but no QC-role sample:",
                paste(bare, collapse = ", ")
            ))
        }
    }
    c(notes, .auditQCSpan(cd, masks))
}

.auditQCSpan <- function(cd, masks) {
    if (!"injectionOrder" %in% colnames(cd)) {
        return(character())
    }
    inj <- as.numeric(cd$injectionOrder)
    qcRange <- range(inj[masks$qc], na.rm = TRUE)
    nBefore <- sum(inj[masks$study] < qcRange[1L], na.rm = TRUE)
    nAfter <- sum(inj[masks$study] > qcRange[2L], na.rm = TRUE)
    if (nBefore + nAfter == 0L) {
        return(character())
    }
    .mastroWarn(
        c(
            "The QC-role samples do not span the run: {nBefore} study
            sample(s) were injected before the first and {nAfter} study
            sample(s) after the last QC-role injection.",
            "x" = "Trends along the run cannot be judged outside the span of
                the QC-role samples.",
            "i" = "Name repeated injections spread over the whole run."
        ),
        class = "mastro_warning_requirement"
    )
    sprintf(
        paste(
            "QC-role samples do not span the run: %d study sample(s) before",
            "the first and %d after the last QC-role injection"
        ),
        nBefore, nAfter
    )
}

.qcThresholds <- function(cfg) {
    cfg[c(
        "maxRSD", "maxDRatio", "minQCDetection", "minStudyDetection",
        "maxBlankRatio", "minDilutionCor", "minSampleDetection",
        "outlierAlpha", "maxISDeviation"
    )]
}

.ruleSummary <- function(rules, tbl, anyRule, anyCol) {
    data.frame(
        rule = c(rules$rule, anyRule),
        statistic = c(rules$metric, NA_character_),
        threshold = c(rules$limit, NA_real_),
        nFlagged = c(
            vapply(rules$flag, function(f) sum(tbl[[f]]), integer(1)),
            sum(tbl[[anyCol]])
        ),
        row.names = NULL,
        stringsAsFactors = FALSE
    )
}

.assembleQCSummaryResult <- function(
    layerName, masks, qc, cfg, group, qcSamples = NULL, batch = "batch"
) {
    featRules <- .ruleSummary(
        .featureQCRules(cfg, masks, hasGroup = !is.null(group)),
        qc$features, "anyFeatureRule", "qcFlagged"
    )
    sampRules <- .ruleSummary(
        .sampleQCRules(cfg), qc$samples, "anySampleRule", "qcSampleFlagged"
    )
    structure(
        list(
            layer = layerName,
            robust = isTRUE(cfg$robust),
            usedGroupLabels = !is.null(group),
            groupColumn = group,
            batchColumn = batch,
            qcSamples = qcSamples,
            nFeatures = as.integer(nrow(qc$features)),
            nActiveFeatures = as.integer(sum(masks$actFeat)),
            roleCounts = c(
                study = sum(masks$study),
                pooledQC = sum(masks$qc),
                processBlank = sum(masks$processBlank),
                solventBlank = sum(masks$solventBlank),
                dilutionQC = sum(masks$dil)
            ),
            thresholds = .qcThresholds(cfg),
            detectedStates = cfg$detectedStates,
            featureSummary = featRules,
            sampleSummary = sampRules,
            internalStandards = qc$internalStandards,
            batchRSD = qc$batchRSD
        ),
        class = "mastroQCMetrics"
    )
}

## Writes the QC columns to rowData / colData and stores the dataset-level
## summary and the per-batch feature table as whole-dataset results.
.storeQCResults <- function(x, qc, summaryObj, layerName) {
    x <- .storeQCColumns(x, qc$features, qc$samples)
    x <- .storeWholeResult(x, "qcMetrics", summaryObj, "qcMetrics", layerName)
    .storeWholeResult(
        x, "qcMetricsByBatch", qc$byBatch, "qcMetrics", layerName
    )
}

.qcStandardFeatureCols <- c(
    "qcDetectionRate", "qcN", "qcRSD", "qcRobustRSD", "studyDetectionRate",
    "maxGroupDetectionRate", "dRatio", "robustDRatio", "blankRatio",
    "processBlankRatio", "solventBlankRatio", "dilutionCor", "flagQCRSD",
    "flagDRatio", "flagQCDetection", "flagStudyDetection", "flagBlank",
    "flagDilution", "qcFlagged", "qcFlagReason", "qcNote", "worstBatchQCRSD",
    "worstBatchQCRobustRSD"
)

.qcStandardSampleCols <- c(
    "sampleDetectionRate", "sampleTotalSignal", "sampleMedianLogIntensity",
    "sampleRLAMedian", "sampleRLAIQR", "sampleISDeviation",
    "sampleOutlierDistance", "sampleOutlierPValue", "sampleISWorstMode",
    "flagSampleDetection", "flagSampleOutlier", "flagSampleIS",
    "qcSampleFlagged", "qcSampleFlagReason", "qcSampleNote"
)

.isStandardQCSampleCol <- function(cols) {
    cols %in% .qcStandardSampleCols | startsWith(cols, "sampleISDeviation")
}

.qcOwnedColumns <- function(x) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    if (!is.null(rec$qcOwnedColumns)) {
        return(rec$qcOwnedColumns)
    }
    list(features = character(), samples = character())
}

.hasVerifiedQCFlags <- function(x, target = c("features", "samples")) {
    target <- match.arg(target)
    rec <- S4Vectors::metadata(x)$mastroRecord
    if (is.null(rec)) {
        return(FALSE)
    }
    owned <- .qcOwnedColumns(x)
    if (identical(target, "features")) {
        rd <- SummarizedExperiment::rowData(x)
        return(
            "qcFlagged" %in% colnames(rd) &&
                "qcFlagged" %in% owned$features &&
                !anyNA(rd$qcFlagged)
        )
    }
    cd <- SummarizedExperiment::colData(x)
    "qcSampleFlagged" %in% colnames(cd) &&
        "qcSampleFlagged" %in% owned$samples &&
        !anyNA(cd$qcSampleFlagged)
}

.checkQCColumnCollisions <- function(x, featCols, sampCols) {
    owned <- .qcOwnedColumns(x)
    rd <- SummarizedExperiment::rowData(x)
    cd <- SummarizedExperiment::colData(x)
    collFeat <- setdiff(intersect(featCols, colnames(rd)), owned$features)
    collSamp <- setdiff(intersect(sampCols, colnames(cd)), owned$samples)
    if (length(collFeat) == 0L && length(collSamp) == 0L) {
        return(invisible(NULL))
    }
    bullets <- character()
    if (length(collFeat) > 0L) {
        bullets <- c(
            bullets,
            "x" = .cliLiteral(sprintf(
                "Existing `rowData(x)` column(s): %s.",
                .formatExamples(collFeat)
            ))
        )
    }
    if (length(collSamp) > 0L) {
        bullets <- c(
            bullets,
            "x" = .cliLiteral(sprintf(
                "Existing `colData(x)` column(s): %s.",
                .formatExamples(collSamp)
            ))
        )
    }
    .mastroAbort(
        c(
            paste(
                "Refusing to overwrite preexisting annotation column(s) with",
                "`qcMetrics()` output."
            ),
            bullets,
            "i" = paste(
                "Rename or remove the conflicting column(s) before running",
                "`qcMetrics()`."
            )
        ),
        class = "mastro_error_input"
    )
}

.stripUnownedQCColumns <- function(x) {
    owned <- .qcOwnedColumns(x)
    rd <- SummarizedExperiment::rowData(x)
    dropFeat <- setdiff(
        intersect(.qcStandardFeatureCols, colnames(rd)), owned$features
    )
    for (nm in dropFeat) {
        rd[[nm]] <- NULL
    }
    SummarizedExperiment::rowData(x) <- rd
    cd <- SummarizedExperiment::colData(x)
    stdSamp <- colnames(cd)[.isStandardQCSampleCol(colnames(cd))]
    dropSamp <- setdiff(stdSamp, owned$samples)
    for (nm in dropSamp) {
        cd[[nm]] <- NULL
    }
    SummarizedExperiment::colData(x) <- cd
    x
}

.storeQCColumns <- function(x, featDf, sampDf) {
    .checkQCColumnCollisions(x, colnames(featDf), colnames(sampDf))
    rd <- SummarizedExperiment::rowData(x)
    for (nm in colnames(featDf)) {
        rd[[nm]] <- featDf[[nm]]
    }
    SummarizedExperiment::rowData(x) <- rd
    cd <- SummarizedExperiment::colData(x)
    for (nm in colnames(sampDf)) {
        cd[[nm]] <- sampDf[[nm]]
    }
    SummarizedExperiment::colData(x) <- cd
    rec <- S4Vectors::metadata(x)$mastroRecord
    owned <- .qcOwnedColumns(x)
    rec$qcOwnedColumns <- list(
        features = union(owned$features, colnames(featDf)),
        samples = union(owned$samples, colnames(sampDf))
    )
    S4Vectors::metadata(x)$mastroRecord <- rec
    x
}

## The note of qcMetrics() when fewer than 3 QC samples are active.
.informFewQCs <- function(masks, verbose) {
    if (sum(masks$qc) < 3L) {
        .mastroInform(
            c(
                "Fewer than 3 active QC samples ({sum(masks$qc)} active QC
                sample(s) found): {.code qcRSD} and {.code dRatio} are NA
                and the QC detection rule is not applied.",
                "i" = "{.code qcDetectionRate} is still reported when at
                    least one QC is present."
            ),
            verbose = verbose
        )
    }
}

## The message of qcMetrics(): the counts flagged; which study-detection
## rule was used (over all study samples together, or per group of the
## named column), or why it was not applied (no active study sample; with
## `group`, no group with two or more active study samples, the per-group
## rule's minimum); and, when a limit label occurs among the active cells of
## the record, which of those labels counted as detected. The share is shown
## with at most three significant digits.
.informQCOutcome <- function(x, layerName, masks, qc, cfg, group, verbose) {
    .informFewQCs(masks, verbose)
    usable <- is.null(group) ||
        any(table(.extractGroupVector(x, group, masks$study)) >= 2L)
    rule <- if (sum(masks$study) == 0L) {
        c("i" = "The study-detection rule ({.arg minStudyDetection}) was
                not applied: no study sample is active.")
    } else if (!usable) {
        c("i" = "The study-detection rule ({.arg minStudyDetection}) was
                not applied: no group of {.code colData(x)${group}} has
                two or more active study samples.")
    } else if (is.null(group)) {
        c(
            "i" = "Study detection was judged over all study samples
                together: {sum(qc$features$flagStudyDetection)}
                feature(s) detected in less than
                {signif(100 * cfg$minStudyDetection, 3)}% of them were
                flagged by this rule.",
            " " = "To change the rule, give {.arg group} to judge detection
                per group, or set {.arg minStudyDetection}."
        )
    } else {
        c("i" = "Study detection was judged per group of
                {.code colData(x)${group}}: a feature passes when it is
                detected in at least
                {signif(100 * cfg$minStudyDetection, 3)}% of the study
                samples of at least one group.")
    }
    .mastroInform(
        c(
            paste(
                "Computed QC metrics on layer {.val {layerName}}:",
                "{sum(qc$features$qcFlagged)}/{sum(masks$actFeat)} active",
                "feature(s) and",
                "{sum(qc$samples$qcSampleFlagged)}/{sum(masks$actSamp)}",
                "active sample(s) flagged."
            ),
            .qcRuleCountsNote(qc$features),
            rule,
            .detectedStatesNote(x, cfg$detectedStates, masks)
        ),
        verbose = verbose
    )
}

## The line of the qcMetrics() message that counts the flagged features by
## rule, so that the reader sees which rule accounts for the total. A feature
## flagged by two rules is counted under both. No line when none is flagged.
.qcRuleCountsNote <- function(features) {
    rules <- c(
        flagQCRSD = "QC RSD", flagDRatio = "D-ratio",
        flagQCDetection = "QC detection",
        flagStudyDetection = "study detection", flagBlank = "blank ratio",
        flagDilution = "dilution response"
    )
    rules <- rules[names(rules) %in% names(features)]
    n <- vapply(names(rules), function(col) {
        sum(features[[col]] %in% TRUE)
    }, integer(1))
    if (!any(n > 0L)) {
        return(character())
    }
    shown <- paste(sprintf("%s %d", rules[n > 0L], n[n > 0L]), collapse = ", ")
    c("i" = .cliLiteral(paste0(
        "Flagged by rule (one feature can be flagged by several): ", shown, "."
    )))
}

## The line of the qcMetrics() message about the limit labels ("belowLOD",
## "belowLOQ", "aboveLOQ") that occur among the active cells of the record:
## which of them counted as detected (`states`) and which did not. No line
## when none occurs there, since then no gap could count.
.detectedStatesNote <- function(x, states, masks) {
    status <- as.matrix(.valueStatusOf(x))
    status <- status[masks$actFeat, masks$actSamp, drop = FALSE]
    present <- .detectableStates[.detectableStates %in% status]
    if (length(present) == 0L) {
        return(character())
    }
    quoted <- function(labels) .andList(paste0("\"", labels, "\""))
    counted <- present[present %in% states]
    notCounted <- present[!present %in% states]
    text <- if (length(notCounted) == 0L) {
        paste(
            "Gaps labeled", quoted(counted),
            "in the value-status record were counted as detected"
        )
    } else if (length(counted) == 0L) {
        paste(
            "Gaps labeled", quoted(notCounted),
            "in the value-status record were not counted as detected"
        )
    } else {
        paste(
            "Gaps labeled", quoted(counted), "in the value-status record",
            "were counted as detected; gaps labeled", quoted(notCounted),
            "were not"
        )
    }
    c("i" = paste(text, "({.arg detectedStates})."))
}

#' Compute per-feature, per-sample, and internal-standard QC metrics
#'
#' Calculates the Broadhurst/mQACC quality-control metrics on a linear,
#' unimputed layer of `x`. Stores per-feature metrics and rule flags in
#' `rowData(x)`, per-sample metrics and outlier flags in `colData(x)`, a
#' dataset-level summary (including internal-standard stability and per-batch
#' QC RSD) in `results(x, "qcMetrics")`, and per-batch, per-feature QC
#' metrics in `results(x, "qcMetricsByBatch")`. No features or samples are
#' excluded by this call; inspect flags with `flagged(x)` and apply
#' exclusions with `filterFeatures()` and `filterSamples()`.
#'
#' @details
#' Technical precision metrics (`qcRSD`, `dRatio`, `qcDetectionRate`) are
#' evaluated only on pooled-QC replicates (or `qcSamples`). Precision and
#' detection have two separate minima: `qcRSD` and `dRatio` require at least 3
#' observed QC injections and hold `NA` when fewer are present, whereas
#' `qcDetectionRate` is reported from whichever QC injections are present (even
#' 1 or 2 QCs give a rate), while its flagging rule (`minQCDetection`) is
#' applied only when at least 3 QCs are present.
#' Study-sample, blank, and internal-standard metrics still run without QCs.
#'
#' Detection rates include `qcDetectionRate`, `studyDetectionRate`,
#' `maxGroupDetectionRate`, `sampleDetectionRate`, and the per-batch QC
#' detection rate. Each counts a value as detected when it is a number above
#' zero or a gap whose `valueStatus()` label is in `detectedStates`. By
#' default these are the gaps recorded as below the lower or above the upper
#' limit of quantification (`"belowLOQ"`, `"aboveLOQ"`): above the detection
#' limit, but not quantified. A gap recorded as `"notDetected"` or
#' `"missing"` is never a detection. Where zeros were declared measured
#' values at import (`missingAs = "NA"`), a zero is still not a detection, so
#' detection rates agree with the log-based sample metrics, which cannot use
#' a zero either.
#'
#' Samples named in `qcSamples` play the QC role and are not
#' counted on the study side (D-ratio denominator, study detection, outlier
#' check). MastroLab checks that they cover the run and every batch. A
#' warning, kept in provenance, is raised when a batch with study samples has
#' no QC-role sample, or when study samples were injected before the first or
#' after the last QC-role injection.
#'
#' When `group` is supplied, the study-detection rule is the
#' modified 80% rule (Yang et al. 2015): `maxGroupDetectionRate` must reach
#' `minStudyDetection` in at least one group, and provenance records that
#' biological group labels were consulted. A group with a single study sample
#' is not used for the rule (one sample cannot show a detection rate), and
#' group labels that differ only in letter case are reported. Both raise a
#' warning that is kept in the provenance record.
#'
#' @section Per-batch metrics:
#' The QC metrics are computed per batch as well as overall.
#' `results(x, "qcMetricsByBatch")` holds one row per feature and batch with
#' the per-batch QC detection rate, QC RSD, and D-ratio (parametric and robust)
#' inside that batch. These have two separate minima: the per-batch QC detection
#' rate is reported whenever at least one QC injection is present in that batch
#' (for example, 2 QCs give a detection rate), whereas per-batch QC RSD and
#' D-ratio require at least 3 observed values in the batch and hold `NA` when
#' fewer are present.
#' `rowData(x)$worstBatchQCRSD` and `worstBatchQCRobustRSD` hold the largest
#' per-batch RSD of each feature. No rule or threshold is applied to the
#' per-batch values: the flags use the overall metrics only. When two or more
#' batches are present and a feature is flagged by QC RSD, `qcFlagReason`
#' notes whether the limit was exceeded within a batch
#' (`(within batch: worst batch ...)`) or only across batches
#' (`(across batches only: worst batch ... <= ...)`), helping distinguish
#' batch offsets from within-batch instability.
#'
#' @section Metrics on a corrected layer:
#' When `from` names a layer written by `correctDrift()` or `correctBatch()`
#' with a model fitted to the pooled QCs, `qcRSD` and `dRatio` are computed on
#' the QC injections that the model was fitted to. They are in-sample values
#' and read lower than they would on QC injections left out of the fit. The
#' difference grows as the number of QCs per batch falls and as the model
#' becomes more flexible, so it is larger after a LOESS or spline correction
#' than after a linear one. The flags, and therefore `filterFeatures()`, use
#' these values: more features can pass after a correction although the study
#' samples are measured no better. To judge whether a correction helped, use
#' the held-out QC RSD from `assessDrift()` or `assessBatch()`, not the metrics
#' on the corrected layer.
#'
#' @section The sample outlier check is approximate:
#' Each study sample is summarized by its detection rate and by the median,
#' interquartile range and Bowley skewness of its log2 intensities. The
#' summaries are standardized by median and MAD, and a mean and classical
#' covariance (with a ridge of 0.05 on the diagonal) are estimated on samples
#' whose standardized summaries all lie within 3.5. Each sample's squared
#' Mahalanobis distance (`sampleOutlierDistance`) is referred to a chi-square
#' distribution (`sampleOutlierPValue`). This is not a robust covariance
#' estimator and not a robust-PCA distance.
#'
#' The chi-square reference assumes a known mean and covariance, so the
#' p-value is approximate and anti-conservative in small studies: under
#' Gaussian null data with no outlier present, `outlierAlpha = 0.001` flags
#' about 2.0% to 2.1% of study samples at `n = 16` (at least one sample in
#' about 22% of 16-sample studies), 0.3% to 0.4% at `n = 40`, and 0.10% to
#' 0.15% at `n = 100` (2.8% to 3.0%, 0.8% to 0.9%, and 0.7% at
#' `outlierAlpha = 0.01`). The exact small-sample reference for such
#' distances, `(n - 1)^2 / n * Beta(k / 2, (n - k - 1) / 2)` (Gnanadesikan
#' and Kettenring 1972), holds only when the mean and covariance are fitted
#' on all samples. With the trimmed fit it flags even more often, and
#' without the trimming two under-injected samples mask each other. Read a
#' flag as a prompt to inspect the sample, not as a test at the stated level.
#' The check needs at least 6 study samples and 4 active features; a sample
#' with too few observed values to be summarized gets `NA` and the reason in
#' `colData(x)$qcSampleNote`.
#'
#' @inheritParams mastroParams
#' @param maxRSD Numeric scalar (`30` by default): maximum acceptable pooled-QC
#'     relative standard deviation in percent (Broadhurst et al. 2018).
#' @param maxDRatio Numeric scalar (`50` by default): maximum acceptable
#'     dispersion ratio `100 * SD_QC / SD_study` in percent.
#' @param minQCDetection Numeric scalar in `[0, 1]` (`0.70` by default): minimum
#'     fraction of pooled QCs in which a feature must be detected.
#' @param minStudyDetection Numeric scalar in `[0, 1]` (`0.80` by default):
#'     minimum fraction of study samples, or of at least one `group`, in
#'     which a feature must be detected (Bijlsma et al. 2006; Yang et al.
#'     2015).
#' @param maxBlankRatio Numeric scalar (`0.20` by default): maximum acceptable
#'     `median(blank) / median(reference)` ratio on linear intensities. The
#'     ratio is computed separately for process and solvent blanks over the
#'     blank injections that detect the feature (`processBlankRatio`,
#'     `solventBlankRatio`). `blankRatio` is the larger of the two, and a
#'     feature is flagged when either exceeds the threshold, with the blank
#'     type named in the reason. The reference is the pooled-QC median (at
#'     least 3 QCs, at least one detecting the feature), otherwise the
#'     study-sample median; without any reference the ratio is `NA` and
#'     `rowData(x)$qcNote` says why. The same holds when the only values of a
#'     blank type lie above the limit of quantification and no other blank type
#'     exceeds the threshold.
#' @param minDilutionCor Numeric scalar in `[0, 1]` (`0.70` by default): minimum
#'     Pearson correlation of each feature's intensity with
#'     `colData(x)$dilutionFactor` across `dilutionQC` injections when at
#'     least 3 dilution QCs exist (Sands et al. 2021). `dilutionFactor` must be
#'     positive finite numeric (factor columns and non-positive or unparseable
#'     entries abort when `minDilutionCor > 0`, and warn while setting
#'     `dilutionCor = NA` when `minDilutionCor == 0`, such as non-dilution
#'     `filterFeatures()` or `filterSamples()` calls). `dilutionFactor` is
#'     the relative amount of sample injected, as `exampleData()` stores it:
#'     1 for the undiluted QC, 0.5 for a two-fold dilution, 0.25 for a
#'     four-fold dilution, and so on. It is not the fold dilution
#'     (1, 2, 4, ...): that reverses the sign of the correlation, and the
#'     features that respond well to the dilution are then flagged.
#' @param minSampleDetection Numeric scalar in `[0, 1]` (`0.50` by default):
#'     minimum fraction of active features detected in each study or QC sample.
#' @param outlierAlpha Numeric scalar in `[0, 1]` (`0.001` by default):
#'     cutoff on the approximate chi-square tail probability of the
#'     multivariate sample-summary distance of study samples (Matzke et al.
#'     2011). The realized false-flag rate is higher than this value in small
#'     studies; see the section on the sample outlier check.
#' @param maxISDeviation Numeric scalar (`3.5` by default): maximum acceptable
#'     median absolute robust log2 z-score across internal standards per
#'     sample. The deviation is computed separately for the standards of each
#'     ion mode (`sampleISDeviationPositive`, `sampleISDeviationNegative`);
#'     `sampleISDeviation` is the larger, `sampleISWorstMode` names its mode,
#'     and the flag is raised on it.
#' @param robust Logical scalar (`FALSE` by default); when `TRUE`, evaluates
#'     `maxRSD` and `maxDRatio` flags on `qcRobustRSD` and `robustDRatio`. Flag
#'     reasons, `flagged()`, `plotRSD()`
#'     and `plotDRatio()` then name and show these robust statistics.
#' @param detectedStates Character vector (`c("belowLOQ", "aboveLOQ")` by
#'     default): the labels of the value-status record (`valueStatus()`)
#'     whose gaps count as detected in every detection rate. Accepts any of
#'     `"belowLOD"`, `"belowLOQ"`, and `"aboveLOQ"`, or `character()` to
#'     count numbers above zero only. `"measured"`, `"notDetected"`,
#'     `"missing"`, and any other text are refused. The sample outlier
#'     distance (`sampleOutlierDistance`, `sampleOutlierPValue`) summarizes
#'     each sample by its detection rate among other things, so it follows
#'     `detectedStates` too. The labels used are stored with the result
#'     (`results(x, "qcMetrics")$detectedStates`), and `filterFeatures()`
#'     and `filterSamples()` use them again when they recompute the metrics
#'     with thresholds of their own.
#'
#' @return The input `MastroExperiment` with QC columns added to `rowData(x)`
#'     and `colData(x)` and one new provenance record. `qcMetrics()` tracks
#'     ownership of the columns it creates (preserved across
#'     `combineIonModes()`), updates only its own columns on subsequent runs,
#'     and stops (`mastro_error_input`) rather than overwriting preexisting
#'     user columns with colliding names (such as a custom `qcNote`). Summary
#'     tables are stored in `results(x, "qcMetrics")` and
#'     `results(x, "qcMetricsByBatch")`.
#'
#' @section What it needs:
#' A `MastroExperiment` with at least one linear, unimputed, unscaled layer.
#' Optional `colData(x)` columns enable additional metrics when present.
#' - `sampleType` for sample roles. The roles that enable metrics here are
#'   `"pooledQC"`, `"processBlank"`, `"solventBlank"`, and `"dilutionQC"`.
#' - `dilutionFactor` (the relative amount of sample injected; see
#'   `minDilutionCor`).
#' - `injectionOrder` and `batch` for run-order and batch metrics.
#' - Optional `altExp(x, "internal_standards")` enables internal-standard
#'   stability.
#'
#' @references
#' Bijlsma S et al. (2006) Large-scale human metabolomics studies: a strategy
#' for data (pre-)processing and validation. *Anal Chem* 78(2):567-574.
#' \doi{10.1021/ac051495j}
#'
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' De Livera AM et al. (2012) Normalizing and integrating metabolomics data.
#' *Anal Chem* 84(24):10768-10776. \doi{10.1021/ac302748b}
#'
#' Gnanadesikan R, Kettenring JR (1972) Robust estimates, residuals, and
#' outlier detection with multiresponse data. *Biometrics* 28(1):81-124.
#' \doi{10.2307/2528963}
#'
#' Kirwan JA et al. (2022) Quality assurance and quality control reporting in
#' untargeted metabolic phenotyping: mQACC recommendations for analytical
#' quality management. *Metabolomics* 18(9):70.
#' \doi{10.1007/s11306-022-01926-3}
#'
#' Matzke MM et al. (2011) Improved quality control processing of
#' peptide-centric LC-MS proteomics data. *Bioinformatics* 27(20):2866-2872.
#' \doi{10.1093/bioinformatics/btr479}
#'
#' Sands CJ et al. (2021) Representing the metabolome with high fidelity: range
#' and response as quality control factors in LC-MS-based global profiling.
#' *Anal Chem* 93(4):1924-1933. \doi{10.1021/acs.analchem.0c03848}
#'
#' Yang J et al. (2015) A data preprocessing strategy for metabolomics to reduce
#' the mask effect in data analysis. *Front Mol Biosci* 2:4.
#' \doi{10.3389/fmolb.2015.00004}
#'
#' @family qc
#' @seealso `flagged()`, `filterFeatures()`, `filterSamples()`, `plotRSD()`,
#'     `plotFlags()`, `reportQC()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- exampleData()
#' ex <- qcMetrics(ex, verbose = FALSE)
#' head(flagged(ex, "features"))
qcMetrics <- function(
    x,
    from = NULL,
    qcSamples = NULL,
    group = NULL,
    batch = "batch",
    maxRSD = 30,
    maxDRatio = 50,
    minQCDetection = 0.70,
    minStudyDetection = 0.80,
    maxBlankRatio = 0.20,
    minDilutionCor = 0.70,
    minSampleDetection = 0.50,
    outlierAlpha = 0.001,
    maxISDeviation = 3.5,
    robust = FALSE,
    detectedStates = c("belowLOQ", "aboveLOQ"),
    verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    cfg <- .validateQCThresholds(
        maxRSD, maxDRatio, minQCDetection, minStudyDetection,
        maxBlankRatio, minDilutionCor, minSampleDetection,
        outlierAlpha, maxISDeviation, detectedStates
    )
    cfg$robust <- isTRUE(robust)
    layerName <- .resolveQCLayer(
        x, from = from, requireLinear = TRUE, requireUnimputed = TRUE
    )$name
    masks <- .buildSampleMasks(x, qcSamples)
    groupVec <- .extractGroupVector(x, group, masks$study)
    warned <- c(
        .auditQCGroups(groupVec, group),
        .auditQCCoverage(x, masks, qcSamples, batch)
    )
    qc <- .computeQCTables(x, layerName, masks, groupVec, batch, cfg)
    recQCSamps <- if (!is.null(qcSamples)) colnames(x)[masks$qc] else NULL
    summaryObj <- .assembleQCSummaryResult(
        layerName, masks, qc, cfg, group, qcSamples = recQCSamps,
        batch = batch
    )
    x <- .storeQCResults(x, qc, summaryObj, layerName)
    .informQCOutcome(x, layerName, masks, qc, cfg, group, verbose)
    .logStep(
        x = x, verb = "qcMetrics", step = "qc", method = "broadhurst_mqacc",
        from = layerName, output = "qcMetrics",
        parameters = summaryObj$thresholds, warnings = warned,
        diagnostics = list(
            nFeaturesFlagged = sum(qc$features$qcFlagged),
            nSamplesFlagged = sum(qc$samples$qcSampleFlagged),
            usedGroupLabels = !is.null(group)
        )
    )
}

#' Inspect features and samples flagged by quality-control rules
#'
#' Extracts a readable table of features and/or samples flagged by `qcMetrics()`
#' (alongside their current exclusion status and human-readable flag reasons) so
#' you can review borderline calls before running `filterFeatures()` or
#' `filterSamples()`. The feature table shows the statistics the rules were
#' applied to.
#' - `qcRobustRSD` and `robustDRatio` after `qcMetrics(robust = TRUE)`.
#' - `maxGroupDetectionRate` after `qcMetrics(group = )`.
#' - `qcRSD`, `dRatio`, and `studyDetectionRate` otherwise.
#'
#' @inheritParams mastroParams
#' @param what Character string choosing what to return: `"both"` (default),
#'     `"features"`, or `"samples"`. `"both"` returns a named list with
#'     `features` and `samples` tables.
#'
#' @return A `data.frame` when `what` is `"features"` or `"samples"`. When
#'     `what = "both"`, returns a named `list(features = ..., samples = ...)`.
#'
#' @section What it needs:
#' A `MastroExperiment` on which `qcMetrics()` has already been run.
#'
#' @family qc
#' @seealso `qcMetrics()`, `filterFeatures()`, `filterSamples()`, and
#'     `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' flagged(ex, "features")
flagged <- function(x, what = c("both", "features", "samples")) {
    x <- .asMastro(x, requireRecord = FALSE)
    what <- match.arg(what)
    rd <- SummarizedExperiment::rowData(x)
    cd <- SummarizedExperiment::colData(x)
    missingFlags <- !.hasVerifiedQCFlags(x, "features") ||
        !.hasVerifiedQCFlags(x, "samples")
    if (missingFlags) {
        .mastroAbort(c(
            "No verified QC flags from {.code qcMetrics()} found on {.arg x}.",
            "i" = "Run {.code x <- qcMetrics(x)} first."
        ))
    }
    featTbl <- .flaggedTable(
        rd, rownames(x), "featureId", .flaggedFeatureColumns(x),
        "qcFlagged", "qcFlagReason"
    )
    sampTbl <- .flaggedTable(
        cbind(cd, sampleType = .sampleRoles(x)), colnames(x), "sampleId",
        c(
            "sampleType", "sampleDetectionRate", "sampleOutlierPValue",
            "sampleISDeviation"
        ),
        "qcSampleFlagged", "qcSampleFlagReason"
    )
    switch(
        what,
        features = featTbl,
        samples = sampTbl,
        both = list(features = featTbl, samples = sampTbl)
    )
}

## The metric columns `flagged()` shows for features: the statistics the
## stored rules were applied to (robust or parametric RSD and D-ratio; group
## or overall study detection), read from the stored QC summary.
.flaggedFeatureColumns <- function(x) {
    qcItem <- S4Vectors::metadata(x)$mastroRecord$results$qcMetrics
    used <- qcItem$value$featureSummary$statistic
    if (is.null(used)) {
        used <- c(
            "qcRSD", "dRatio", "qcDetectionRate", "studyDetectionRate",
            "blankRatio"
        )
    }
    setdiff(used[!is.na(used)], "dilutionCor")
}

.flaggedTable <- function(tbl, ids, idName, cols, flagCol, reasonCol) {
    idx <- which(as.logical(tbl[[flagCol]]))
    out <- data.frame(ids[idx], stringsAsFactors = FALSE)
    colnames(out) <- idName
    for (nm in cols) {
        out[[nm]] <- tbl[[nm]][idx]
    }
    out$excluded <- if ("excluded" %in% colnames(tbl)) {
        as.logical(tbl$excluded[idx])
    } else {
        rep(FALSE, length(idx))
    }
    out$reason <- as.character(tbl[[reasonCol]][idx])
    out
}
