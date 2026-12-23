#' @include applyStep.R
NULL

## Realistic metabolomics simulator with known ground truth: contiguous batches,
## injection order, pooled QCs, blanks, dilution series, positive/negative ion
## modes, lipid classes, measured osmolality, internal standards, drift, batch
## shifts, sample dilution, and mixed MNAR and MCAR missingness.

.appendScheduleEntry <- function(state, id, type, grp, bName, dil) {
    state$injOrder <- state$injOrder + 1L
    idx <- length(state$rows) + 1L
    state$rows[[idx]] <- data.frame(
        sampleId = id,
        sampleType = type,
        group = grp,
        batch = bName,
        injectionOrder = state$injOrder,
        dilutionFactor = dil,
        stringsAsFactors = FALSE
    )
}

.appendDilutionSeries <- function(state, bName) {
    dils <- c(1.0, 0.5, 0.25, 0.125)
    for (dIdx in seq_along(dils)) {
        .appendScheduleEntry(
            state, sprintf("DQC%02d", dIdx),
            "dilutionQC", NA_character_, bName, dils[dIdx]
        )
    }
}

.appendNextQC <- function(state, bName) {
    state$qcCount <- state$qcCount + 1L
    .appendScheduleEntry(
        state, sprintf("QC%02d", state$qcCount),
        "pooledQC", NA_character_, bName, 1.0
    )
}

.appendNextBlank <- function(state, bName) {
    state$blankCount <- state$blankCount + 1L
    .appendScheduleEntry(
        state, sprintf("BLK%02d", state$blankCount),
        "processBlank", NA_character_, bName, NA_real_
    )
}

.appendBatchPart <- function(state, part, bName) {
    switch(part,
        qc = .appendNextQC(state, bName),
        blank = .appendNextBlank(state, bName),
        dilution = .appendDilutionSeries(state, bName)
    )
}

## What a batch injects before and after its study samples. By default the
## process blank opens the batch, followed by a pooled QC; a pooled QC
## follows the last study sample, and the first batch ends with the dilution
## series. With `qcBrackets`, a pooled QC is the first and the last
## injection of every batch: the blank follows the opening QC and the
## dilution series comes before the closing QC.
.batchEndParts <- function(
    b, includeQCs, includeBlanks, includeDilutionSeries, qcBrackets
) {
    head <- c("blank", "qc")
    tail <- c("qc", "dilution")
    if (isTRUE(qcBrackets)) {
        head <- rev(head)
        tail <- rev(tail)
    }
    keep <- c(
        qc = isTRUE(includeQCs), blank = isTRUE(includeBlanks),
        dilution = b == 1L && isTRUE(includeQCs) &&
            isTRUE(includeDilutionSeries)
    )
    list(head = head[keep[head]], tail = tail[keep[tail]])
}

.populateStudyInjections <- function(
    state, bName, bStudy, studyIds, studyGroups, qcEvery, includeQCs
) {
    nInBatch <- length(bStudy)
    for (k in seq_len(nInBatch)) {
        sPos <- bStudy[k]
        .appendScheduleEntry(
            state, studyIds[sPos], "study", studyGroups[sPos], bName, 1.0
        )
        if (isTRUE(includeQCs) && (k %% qcEvery == 0L) && (k < nInBatch)) {
            .appendNextQC(state, bName)
        }
    }
}

.populateBatchSchedule <- function(
    state, b, bStudy, studyIds, studyGroups, qcEvery,
    includeQCs, includeBlanks, includeDilutionSeries, qcBrackets = FALSE
) {
    bName <- paste0("B", b)
    parts <- .batchEndParts(
        b, includeQCs, includeBlanks, includeDilutionSeries, qcBrackets
    )
    for (part in parts$head) {
        .appendBatchPart(state, part, bName)
    }
    .populateStudyInjections(
        state, bName, bStudy, studyIds, studyGroups, qcEvery, includeQCs
    )
    for (part in parts$tail) {
        .appendBatchPart(state, part, bName)
    }
}

.buildSimulatedSchedule <- function(
    nSamplesPerGroup,
    groups,
    nBatches,
    qcEvery,
    includeQCs,
    includeBlanks,
    includeDilutionSeries,
    qcBrackets = FALSE
) {
    studyTotal <- nSamplesPerGroup * length(groups)
    studyGroups <- rep(groups, each = nSamplesPerGroup)
    studyIds <- sprintf("S%03d", seq_len(studyTotal))
    perm <- sample.int(studyTotal)
    studyGroups <- studyGroups[perm]
    studyIds <- studyIds[perm]
    batchBins <- if (nBatches == 1L) {
        rep(1L, studyTotal)
    } else {
        cut(seq_len(studyTotal), breaks = nBatches, labels = FALSE)
    }
    batchIdx <- split(seq_len(studyTotal), batchBins)

    state <- new.env(parent = emptyenv())
    state$rows <- list()
    state$qcCount <- 0L
    state$blankCount <- 0L
    state$injOrder <- 0L

    for (b in seq_len(nBatches)) {
        .populateBatchSchedule(
            state, b, batchIdx[[b]], studyIds, studyGroups, qcEvery,
            includeQCs, includeBlanks, includeDilutionSeries, qcBrackets
        )
    }
    sched <- do.call(rbind, state$rows)
    rownames(sched) <- sched$sampleId
    sched$sampleId <- NULL
    sched
}

.balancedDiffSigns <- function(modes, nDiff) {
    signs <- numeric(nDiff)
    diffModes <- modes[seq_len(nDiff)]
    for (mode in unique(diffModes)) {
        inMode <- which(diffModes == mode)
        signs[inMode] <- rep(c(1, -1), length.out = length(inMode))
    }
    signs
}

.buildSimulatedFeatures <- function(
    nFeatures, nDiff, log2FoldChange, ionModes = c("positive", "negative")
) {
    fIds <- sprintf("M%04d", seq_len(nFeatures))
    modes <- rep(ionModes, length.out = nFeatures)
    classes <- rep(c("PC", "PE", "TG", "SM", "Polar"), length.out = nFeatures)
    trueFC <- rep(0, nFeatures)
    nDiff <- min(as.integer(nDiff), nFeatures)
    if (nDiff > 0L) {
        signs <- .balancedDiffSigns(modes, nDiff)
        trueFC[seq_len(nDiff)] <- signs * log2FoldChange
    }
    data.frame(
        ionMode = modes,
        lipidClass = classes,
        mz = round(stats::runif(nFeatures, 120, 900), 4),
        rt = round(stats::runif(nFeatures, 0.5, 18.0), 2),
        trueLog2FC = trueFC,
        row.names = fIds,
        stringsAsFactors = FALSE
    )
}

## Planted run-order effects on the log2 scale, per row x injection. Within
## each batch, at relative position p in [0, 1] along its injections: drift
## = slope * p + bow * sin(pi * p), slope ~ N(0, driftStrength) and bow ~
## N(0, driftStrength / 2) per row; every batch after the first adds a
## constant offset ~ N(0, batchShiftSD) per row. `total` is their sum, as
## the data receive it; `drift` and `batch` are kept apart for the truth.
.simulateDriftAndBatch <- function(nRows, sched, driftStrength, batchShiftSD) {
    nSamps <- nrow(sched)
    batches <- unique(sched$batch)
    total <- matrix(0, nrow = nRows, ncol = nSamps)
    drift <- total
    batch <- total
    for (b in seq_along(batches)) {
        bCols <- which(sched$batch == batches[b])
        pos <- seq(0, 1, length.out = length(bCols))
        bShift <- if (b == 1L) 0 else stats::rnorm(nRows, 0, batchShiftSD)
        slope <- stats::rnorm(nRows, 0, driftStrength)
        curve <- stats::rnorm(nRows, 0, driftStrength * 0.5)
        for (j in seq_along(bCols)) {
            total[, bCols[j]] <- bShift + slope * pos[j] +
                curve * sin(pi * pos[j])
            drift[, bCols[j]] <- slope * pos[j] + curve * sin(pi * pos[j])
            batch[, bCols[j]] <- bShift
        }
    }
    list(total = total, drift = drift, batch = batch)
}

## Removes values from non-blank injections: MNAR cells with a probability
## that rises as the log2 intensity falls below a low quantile (logistic,
## scaled to `mnarRate` on average), then cells missing completely at random
## with probability `marRate` (missing completely at random), never both.
.applySimulatedMissingness <- function(
    linearMat, sampleType, mnarRate, marRate
) {
    out <- linearMat
    isBlank <- sampleType %in% c("processBlank", "solventBlank")
    nonBlank <- !isBlank
    vals <- log2(out[, nonBlank, drop = FALSE] + 1e-6)
    mnarMask <- matrix(FALSE, nrow = nrow(out), ncol = ncol(out))
    marMask <- matrix(FALSE, nrow = nrow(out), ncol = ncol(out))

    if (mnarRate > 0 && any(nonBlank)) {
        thresh <- stats::quantile(
            vals, probs = min(0.5, mnarRate * 1.5), na.rm = TRUE
        )
        probBelow <- stats::plogis((thresh - vals) * 2.5)
        scaledProb <- probBelow * (mnarRate / mean(probBelow))
        drawMnar <- matrix(
            stats::runif(length(vals)) < scaledProb,
            nrow = nrow(vals), ncol = ncol(vals)
        )
        mnarMask[, nonBlank] <- drawMnar
    }
    if (marRate > 0 && any(nonBlank)) {
        drawMar <- matrix(
            stats::runif(length(vals)) < marRate,
            nrow = nrow(vals), ncol = ncol(vals)
        )
        marMask[, nonBlank] <- drawMar & !mnarMask[, nonBlank]
    }
    out[mnarMask | marMask] <- NA_real_
    list(values = out, mnarMask = mnarMask, marMask = marMask)
}

.buildSimulatedIS <- function(
    nIS, sched, sens, driftStrength, batchShiftSD
) {
    if (nIS <= 0L) {
        return(NULL)
    }
    nSamps <- nrow(sched)
    isIds <- sprintf("IS%02d", seq_len(nIS))
    isModes <- rep(c("positive", "negative"), length.out = nIS)
    isClasses <- rep(
        rep(c("PC", "PE", "TG", "SM", "Polar"), each = 2L),
        length.out = nIS
    )
    isBase <- stats::rnorm(nIS, mean = 14, sd = 0.8)
    isDrift <- .simulateDriftAndBatch(
        nIS, sched, driftStrength * 0.8, batchShiftSD * 0.8
    )$total
    isModeSens <- matrix(0, nrow = nIS, ncol = nSamps)
    isModeSens[isModes == "positive", ] <- rep(
        sens["positive", ], each = sum(isModes == "positive")
    )
    isModeSens[isModes == "negative", ] <- rep(
        sens["negative", ], each = sum(isModes == "negative")
    )
    isNoise <- matrix(stats::rnorm(nIS * nSamps, 0, 0.07), nrow = nIS)
    isMat <- 2^(
        matrix(isBase, nrow = nIS, ncol = nSamps) +
            isModeSens + isDrift + isNoise
    )
    dimnames(isMat) <- list(isIds, rownames(sched))
    SummarizedExperiment::SummarizedExperiment(
        assays = list(raw = isMat),
        rowData = S4Vectors::DataFrame(
            ionMode = isModes, lipidClass = isClasses, row.names = isIds
        )
    )
}

## Argument checks: every argument the simulator cannot honor stops with
## `mastro_error_input` before any random number is drawn, so the random
## stream of valid calls is not advanced.
.checkSimWhole <- function(val, argName, min) {
    ok <- is.numeric(val) && length(val) == 1L && is.finite(val) &&
        val == round(val) && val >= min
    if (!ok) {
        .mastroAbort(c(
            "{.arg {argName}} must be one whole number of at least {min};
            got {(.formatExamples(val))}.",
            "x" = "The simulator cannot build a design from it."
        ))
    }
}

.checkSimNumber <- function(val, argName, min = -Inf, max = Inf) {
    ok <- is.numeric(val) && length(val) == 1L && is.finite(val) &&
        val >= min && val <= max
    if (!ok) {
        rangeText <- if (is.finite(max)) {
            sprintf(" between %s and %s", min, max)
        } else if (is.finite(min)) {
            sprintf(" of at least %s", min)
        } else {
            ""
        }
        .mastroAbort(c(
            paste0(
                "{.arg {argName}} must be one finite number", rangeText,
                "; got {(.formatExamples(val))}."
            ),
            "x" = "The simulator cannot plant an effect of that size."
        ))
    }
}

.checkSimFlag <- function(val, argName) {
    if (!(is.logical(val) && length(val) == 1L && !is.na(val))) {
        .mastroAbort(
            "{.arg {argName}} must be TRUE or FALSE;
            got {(.formatExamples(val))}."
        )
    }
}

.checkSimGroups <- function(groups) {
    ok <- is.character(groups) && length(groups) >= 2L && !anyNA(groups) &&
        all(nzchar(groups)) && !anyDuplicated(groups)
    if (!ok) {
        .mastroAbort(c(
            "{.arg groups} must name at least 2 distinct groups; got
            {(.formatExamples(groups))}.",
            "x" = "The fold change is planted between the second group and
                the first; with one group the study values would all be
                missing.",
            "i" = "For example {.code groups = c(\"control\", \"treated\")}."
        ))
    }
}

.checkSimulationArgs <- function(args) {
    .checkSimGroups(args$groups)
    for (nm in c("nFeatures", "nSamplesPerGroup", "nBatches", "qcEvery")) {
        .checkSimWhole(args[[nm]], nm, 1L)
    }
    for (nm in c("nDiff", "nInternalStandards")) {
        .checkSimWhole(args[[nm]], nm, 0L)
    }
    for (nm in c("driftStrength", "batchShiftSD", "dilutionSD")) {
        .checkSimNumber(args[[nm]], nm, min = 0)
    }
    for (nm in c("mnarRate", "marRate")) {
        .checkSimNumber(args[[nm]], nm, min = 0, max = 1)
    }
    .checkSimNumber(args$log2FoldChange, "log2FoldChange")
    for (nm in c(
        "includeQCs", "includeBlanks", "includeDilutionSeries", "qcBrackets"
    )) {
        .checkSimFlag(args[[nm]], nm)
    }
    if (args$qcBrackets && !args$includeQCs) {
        .mastroAbort(c(
            "{.arg qcBrackets} = TRUE needs {.arg includeQCs} = TRUE.",
            "x" = "Without pooled QCs no batch can start and end with one.",
            "i" = "Set {.arg qcBrackets} = FALSE for a design without QCs."
        ))
    }
    nStudy <- args$nSamplesPerGroup * length(args$groups)
    if (args$nBatches > nStudy) {
        .mastroAbort(c(
            "{.arg nBatches} ({args$nBatches}) is larger than the {nStudy}
            study samples.",
            "x" = "Every batch needs at least one study sample.",
            "i" = "Lower {.arg nBatches} or raise {.arg nSamplesPerGroup}."
        ))
    }
}

## Clean biological signal on the log2 scale, features x injections: a
## baseline per feature, biological noise (SD 0.35) and the planted fold
## change in study samples, the mean pool profile in pooled and dilution
## QCs, and each injection's true dilution (study: log-normal with SD
## `dilutionSD`; dilution QCs: their dilution factor). Also draws the
## measured osmolality.
.simulateCleanSignal <- function(fMeta, sched, groups, dilutionSD) {
    nFeatures <- nrow(fMeta)
    nSamps <- nrow(sched)
    baseLog2 <- stats::rnorm(nFeatures, mean = 13, sd = 2.0)
    bioLog2 <- matrix(baseLog2, nrow = nFeatures, ncol = nSamps)
    isStudy <- sched$sampleType == "study"
    bioNoise <- matrix(
        stats::rnorm(nFeatures * sum(isStudy), 0, 0.35), nrow = nFeatures
    )
    grpShift <- outer(
        fMeta$trueLog2FC, as.numeric(sched$group[isStudy] == groups[2L])
    )
    bioLog2[, isStudy] <- bioLog2[, isStudy] + bioNoise + grpShift
    if (any(isStudy)) {
        poolProfile <- rowMeans(2^bioLog2[, isStudy, drop = FALSE])
        isPool <- sched$sampleType %in% c("pooledQC", "dilutionQC")
        bioLog2[, isPool] <- log2(poolProfile)
    }
    trueDil <- rep(1.0, nSamps)
    trueDil[isStudy] <- 2^stats::rnorm(sum(isStudy), 0, dilutionSD)
    isDilQC <- sched$sampleType == "dilutionQC"
    trueDil[isDilQC] <- sched$dilutionFactor[isDilQC]
    isBlank <- sched$sampleType %in% c("processBlank", "solventBlank")
    osmolality <- ifelse(
        isBlank, NA_real_,
        round(300 * trueDil * exp(stats::rnorm(nSamps, 0, 0.05)), 1)
    )
    list(
        baseLog2 = baseLog2, trueDil = trueDil, osmolality = osmolality,
        cleanLog2 = sweep(bioLog2, 2L, log2(trueDil), "+")
    )
}

## Technical effects on the log2 scale: one sensitivity per injection and
## ion mode (SD 0.08, shared by the analytes and standards of that mode),
## drift and batch offsets (.simulateDriftAndBatch), measurement noise (SD
## 0.09).
.simulateTechnicalEffects <- function(
    fMeta, sched, driftStrength, batchShiftSD
) {
    nFeatures <- nrow(fMeta)
    nSamps <- nrow(sched)
    sens <- rbind(
        positive = stats::rnorm(nSamps, 0, 0.08),
        negative = stats::rnorm(nSamps, 0, 0.08)
    )
    modeSens <- matrix(0, nrow = nFeatures, ncol = nSamps)
    for (mode in rownames(sens)) {
        isMode <- fMeta$ionMode == mode
        modeSens[isMode, ] <- rep(sens[mode, ], each = sum(isMode))
    }
    runOrder <- .simulateDriftAndBatch(
        nFeatures, sched, driftStrength, batchShiftSD
    )
    noise <- matrix(
        stats::rnorm(nFeatures * nSamps, 0, 0.09), nrow = nFeatures
    )
    list(
        sens = sens, modeSens = modeSens, runOrder = runOrder, noise = noise
    )
}

## Background signal of blank injections: far below each feature's baseline
## (by 5.5 to 9 log2 units) with log-normal noise. Replaces the blanks'
## columns entirely.
.simulateBlankBackground <- function(linearMat, baseLog2, isBlank) {
    if (any(isBlank)) {
        nFeatures <- nrow(linearMat)
        bg <- 2^(baseLog2 - stats::runif(nFeatures, 5.5, 9.0))
        linearMat[, isBlank] <- bg * matrix(
            2^stats::rnorm(nFeatures * sum(isBlank), 0, 0.2),
            nrow = nFeatures
        )
    }
    linearMat
}

## The measured values, drawn in a fixed order (clean signal, technical
## effects, blank background, missingness) so a seed always gives the same
## data: the log2 parts add up, blanks are replaced by background, then
## cells are removed.
.simulateValues <- function(
    fMeta, sched, groups, dilutionSD, driftStrength, batchShiftSD,
    mnarRate, marRate
) {
    sig <- .simulateCleanSignal(fMeta, sched, groups, dilutionSD)
    tech <- .simulateTechnicalEffects(
        fMeta, sched, driftStrength, batchShiftSD
    )
    isBlank <- sched$sampleType %in% c("processBlank", "solventBlank")
    log2Obs <- sig$cleanLog2 + tech$modeSens + tech$runOrder$total +
        tech$noise
    linearMat <- .simulateBlankBackground(2^log2Obs, sig$baseLog2, isBlank)
    dimnames(linearMat) <- list(rownames(fMeta), rownames(sched))
    missRes <- .applySimulatedMissingness(
        linearMat, sched$sampleType, mnarRate, marRate
    )
    list(sig = sig, tech = tech, missRes = missRes, isBlank = isBlank)
}

.simulationTruthText <- c(
    trueSampleDilution = paste(
        "true dilution of each injection (study: log-normal; dilution QCs:",
        "their dilution factor; others 1)"
    ),
    trueDiffFeatures = "features with a planted fold change",
    trueLog2FC = "planted log2 fold change, second group vs first",
    mnarMask = paste(
        "cells removed missing not at random: the lower the intensity, the",
        "likelier"
    ),
    marMask = paste(
        "cells removed completely at random (MCAR): independent of any",
        "value, observed or not"
    ),
    mcarMask = "cells removed completely at random (MCAR)",
    cleanLog2 = paste(
        "log2 clean signal: baseline, biological noise, planted fold change",
        "and the injection's dilution; NA for blanks"
    ),
    modeSensitivity = paste(
        "log2 sensitivity offset per ion mode (rows) and injection (columns),",
        "added to every analyte and internal standard of that mode"
    ),
    drift = paste(
        "log2 within-batch drift per feature and injection; NA for blanks"
    ),
    batchEffect = paste(
        "log2 batch offset per feature and injection (0 in the first",
        "batch); NA for blanks"
    ),
    noise = "log2 measurement noise per feature and injection; NA for blanks",
    reconstruction = paste(
        "log2(raw) = cleanLog2 + modeSensitivity[ionMode, ] + drift +",
        "batchEffect + noise in every non-blank cell not in mnarMask or",
        "marMask; blanks hold background signal only"
    )
)

## Ground-truth simulation record: everything needed to rebuild the data and
## to score drift, batch, normalization and imputation methods against it.
.simulationTruth <- function(vals, fMeta) {
    sig <- vals$sig
    tech <- vals$tech
    missRes <- vals$missRes
    isBlank <- vals$isBlank
    dn <- dimnames(missRes$values)
    blankNA <- function(mat) {
        mat[, isBlank] <- NA_real_
        dimnames(mat) <- dn
        mat
    }
    named <- function(mat) {
        dimnames(mat) <- dn
        mat
    }
    sens <- tech$sens
    colnames(sens) <- dn[[2L]]
    list(
        trueSampleDilution = stats::setNames(sig$trueDil, dn[[2L]]),
        trueDiffFeatures = rownames(fMeta)[fMeta$trueLog2FC != 0],
        trueLog2FC = stats::setNames(fMeta$trueLog2FC, rownames(fMeta)),
        mnarMask = named(missRes$mnarMask),
        marMask = named(missRes$marMask),
        mcarMask = named(missRes$marMask),
        cleanLog2 = blankNA(sig$cleanLog2),
        modeSensitivity = sens,
        drift = blankNA(tech$runOrder$drift),
        batchEffect = blankNA(tech$runOrder$batch),
        noise = blankNA(tech$noise),
        description = .simulationTruthText
    )
}

#' Simulate a realistic metabolomics dataset with known ground truth
#'
#' Generates a `MastroExperiment` with contiguous multi-batch run order,
#' pooled QCs, process blanks, a QC dilution series, positive and negative
#' ion modes, lipid classes, a noisy measured sample factor (`osmolality`),
#' and spiked internal standards. It plants differential metabolites,
#' within-batch signal drift, batch shifts, sample dilution, and mixed
#' missingness: intensity-dependent (MNAR) and completely at random (MCAR).
#' Setting `includeQCs = FALSE` or `nInternalStandards = 0` produces designs
#' without QCs or internal standards.
#'
#' @details
#' On the log2 scale, every non-blank value is the clean signal (baseline,
#' biological noise, planted fold change, true dilution) plus the injection's
#' ion-mode sensitivity, the within-batch drift, the batch offset and
#' measurement noise. Blank injections hold background signal only. Planted
#' fold-change signs alternate (`+`/`-`) within each ion mode so neither mode
#' carries a unidirectional biological shift. Each of these parts is returned
#' in `metadata(x)$simulationTruth`, so drift, batch, normalization and
#' imputation methods can be scored against what was planted;
#' `simulationTruth$description` says what every element holds.
#'
#' The random dropouts controlled by `marRate` (recorded in `mcarMask` and
#' `marMask`) are missing completely at random (MCAR): they depend on no value,
#' observed or not, and `marRate` is applied to the values that survived the
#' intensity-dependent detection-limit (`mnarRate`) step.
#'
#' @param nFeatures Integer number of analyte features (`120L` by default).
#' @param nSamplesPerGroup Integer number of study samples per biological group
#'     (`12L` by default).
#' @param groups Character vector of at least 2 distinct biological group
#'     names (`c("control", "treated")` by default); the fold change is planted
#'     between the second and the first.
#' @param nBatches Integer number of contiguous analytical batches (`2L` by
#'     default), at most the number of study samples.
#' @param nDiff Integer number of truly differential features (`20L` by
#'     default; at most `nFeatures` are used).
#' @param log2FoldChange Numeric magnitude of the planted log2 fold change
#'     between the second group and the first (`1.0` by default).
#' @param qcEvery Integer spacing (at least 1) of pooled QC injections among
#'     study samples (`6L` by default): when `includeQCs = TRUE`, a pooled QC
#'     precedes the first and follows the last study sample of every batch, and
#'     one more follows every `qcEvery`-th study sample in between.
#' @param qcBrackets Logical scalar (`FALSE` by default). `TRUE` places a
#'     pooled QC as the very first and very last injection of every batch: the
#'     process blank follows the opening QC, and the dilution series precedes
#'     the first batch's closing QC. With `FALSE`, the blank opens each batch
#'     before the opening QC, and the dilution series follows the closing QC of
#'     the first batch. Needs `includeQCs = TRUE`.
#' @param includeQCs Logical scalar (`TRUE` by default); include pooled QCs.
#' @param includeBlanks Logical scalar (`TRUE` by default); include one process
#'     blank at the start of each batch.
#' @param includeDilutionSeries Logical scalar (`TRUE` by default); include a
#'     4-point dilution QC series when `includeQCs = TRUE`.
#' @param nInternalStandards Integer number of internal standards in
#'     `altExp(x, "internal_standards")` (`4L` by default; `0L` for none).
#' @param driftStrength Numeric SD of per-feature within-batch drift (`0.25` on
#'     log2 scale).
#' @param batchShiftSD Numeric SD of per-feature inter-batch offsets (`0.35` on
#'     log2 scale).
#' @param dilutionSD Numeric SD of per-sample log2 biological dilution (`0.30`).
#' @param mnarRate Numeric target fraction of intensity-dependent (MNAR)
#'     missing values (`0.06`).
#' @param marRate Numeric target fraction of values missing completely at
#'     random (MCAR; `0.02`).
#' @param platform Character string naming the simulated platform (`"LC-MS"` by
#'     default).
#' @param seed Integer local random-number seed (`1L` by default), or `NULL`;
#'     the caller's global RNG state is not altered.
#' @param verbose Logical scalar (`FALSE` by default): print progress
#'     messages.
#'
#' @return A `MastroExperiment` object on the `"linear"` scale with planted
#'     truth in `metadata(x)$simulationTruth`. The list holds four groups of
#'     truth entries.
#' - Study truth: `trueSampleDilution`, `trueDiffFeatures`, and
#'   `trueLog2FC`.
#' - Missingness masks: `mnarMask`, `mcarMask`, and `marMask` (the MCAR
#'   dropout mask controlled by `marRate`).
#' - Log2 signal components: `cleanLog2`, `modeSensitivity`, `drift`, and
#'   `batchEffect`. Measurement noise is in `noise`.
#' - `description`: a description of each truth element.
#'
#' @section What it needs:
#' Nothing. Generates self-contained synthetic data using a local seed without
#' altering the caller's random-number state.
#'
#' @family data
#' @seealso `exampleData()`, `MastroExperiment()`, and
#'     `vignette("preparing-your-data", package = "MastroLab")`.
#' @export
#' @examples
#' sim <- simulateMetabolomics(nFeatures = 40, nSamplesPerGroup = 6, seed = 42)
#' sim
#' names(S4Vectors::metadata(sim)$simulationTruth)
simulateMetabolomics <- function(
    nFeatures = 120L,
    nSamplesPerGroup = 12L,
    groups = c("control", "treated"),
    nBatches = 2L,
    nDiff = 20L,
    log2FoldChange = 1.0,
    qcEvery = 6L,
    qcBrackets = FALSE,
    includeQCs = TRUE,
    includeBlanks = TRUE,
    includeDilutionSeries = TRUE,
    nInternalStandards = 4L,
    driftStrength = 0.25,
    batchShiftSD = 0.35,
    dilutionSD = 0.30,
    mnarRate = 0.06,
    marRate = 0.02,
    platform = "LC-MS",
    seed = 1L,
    verbose = FALSE
) {
    .checkSimulationArgs(as.list(environment()))
    .withLocalSeed(seed, {
        sched <- .buildSimulatedSchedule(
            as.integer(nSamplesPerGroup), as.character(groups),
            as.integer(nBatches), as.integer(qcEvery), includeQCs,
            includeBlanks, includeDilutionSeries, qcBrackets
        )
        fMeta <- .buildSimulatedFeatures(
            as.integer(nFeatures), as.integer(nDiff), log2FoldChange
        )
        vals <- .simulateValues(
            fMeta, sched, groups, dilutionSD, driftStrength, batchShiftSD,
            mnarRate, marRate
        )
        sched$osmolality <- vals$sig$osmolality
        isExp <- .buildSimulatedIS(
            as.integer(nInternalStandards), sched, vals$tech$sens,
            driftStrength, batchShiftSD
        )
        x <- MastroExperiment(
            assays = list(raw = vals$missRes$values), rowData = fMeta,
            missingAs = "NA",
            colData = sched, internalStandards = isExp, scale = "linear",
            platform = platform, verbose = verbose
        )
        S4Vectors::metadata(x)$simulationTruth <- .simulationTruth(vals, fMeta)
        x
    })
}
