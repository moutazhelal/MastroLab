#' @include normalizeSamples.R
NULL

## Feature intensity transformation verb, pure workers, and registrations.

.transNone <- function(values, fitOn = seq_len(ncol(values))) {
    list(values = values, learned = list())
}

## Logarithm transformation (Li et al. 2016, doi:10.1038/srep38881):
## uses offset = 0 when every finite value in `fitOn` is strictly positive;
## when non-positive values appear in `fitOn`, sets a data-driven offset from
## half the 1st percentile of positive values in `fitOn` (per ion mode),
## applying the same offset to internal standards via `learned$offset`.
.computeDataOffset <- function(mat) {
    pos <- mat[is.finite(mat) & mat > 0]
    if (length(pos) == 0L) {
        .mastroAbort(
            "Cannot compute log offset: no positive values found.",
            class = "mastro_error_assumption"
        )
    }
    0.5 * unname(stats::quantile(pos, probs = 0.01))
}

.validateLogBase <- function(base) {
    valid <- is.numeric(base) && length(base) == 1L && is.finite(base) &&
        base > 0 && base != 1
    if (!valid) {
        .mastroAbort(
            "`base` must be a single finite positive number other than 1."
        )
    }
}

.validateFiniteScalar <- function(val, argName, positive = FALSE) {
    ok <- is.numeric(val) && length(val) == 1L && is.finite(val) &&
        (!positive || val > 0)
    if (!ok) {
        kind <- if (positive) "finite positive number" else "finite number"
        .mastroAbort(
            .cliLiteral(sprintf("`%s` must be a single %s.", argName, kind)),
            class = "mastro_error_input"
        )
    }
    as.double(val)
}

.resolveLogOffset <- function(values, fitOn, offset, learned) {
    if (!is.null(learned$offset)) {
        src <- if (!is.null(learned$offsetSource)) {
            learned$offsetSource
        } else {
            "applied"
        }
        return(list(offset = learned$offset, source = src))
    }
    if (!is.null(offset)) {
        return(list(
            offset = .validateFiniteScalar(offset, "offset"),
            source = "userSupplied"
        ))
    }
    fitMat <- values[, fitOn, drop = FALSE]
    fin <- fitMat[is.finite(fitMat)]
    if (length(fin) > 0L && all(fin > 0)) {
        return(list(offset = 0, source = "positiveData"))
    }
    list(offset = .computeDataOffset(fitMat), source = "dataDriven")
}

.warnNonPositiveProjectedLog <- function(
    values, badProj, usedOffset, isApplied = FALSE
) {
    nBad <- sum(badProj)
    badCols <- which(colSums(badProj) > 0L)
    sNames <- colnames(values)
    affected <- if (!is.null(sNames)) {
        sNames[badCols]
    } else {
        sprintf("col %d", badCols)
    }
    offTxt <- format(signif(usedOffset, 4L), trim = TRUE, scientific = FALSE)
    headMsg <- if (isApplied) {
        sprintf(
            paste(
                "%d non-positive shifted value(s) (`x + offset <= 0` with",
                "applied offset = %s) occurred in %d sample(s) (%s) and were",
                "set to NA."
            ),
            nBad, offTxt, length(affected), .formatExamples(affected)
        )
    } else {
        sprintf(
            paste(
                "%d non-positive shifted value(s) (`x + offset <= 0` with",
                "offset = %s) occurred outside the fitting samples in %d",
                "sample(s) (%s) and were set to NA."
            ),
            nBad, offTxt, length(affected), .formatExamples(affected)
        )
    }
    infoMsg <- if (isApplied) {
        "The log offset learned on the analyte fitting samples is preserved."
    } else {
        paste(
            "Fitting samples determine the log offset so blanks or",
            "held-out samples do not alter study-sample intensities."
        )
    }
    .mastroWarn(
        c(.cliLiteral(headMsg), "i" = infoMsg),
        class = "mastro_warning_assumption"
    )
    affected
}

.transLog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    base = 2,
    offset = NULL,
    learned = NULL
) {
    .validateLogBase(base)
    offInfo <- .resolveLogOffset(values, fitOn, offset, learned)
    usedOffset <- offInfo$offset
    shifted <- values + usedOffset
    fitMask <- rep(FALSE, ncol(values))
    fitMask[fitOn] <- TRUE
    isApplied <- !is.null(learned$offset)
    fitSlice <- shifted[, fitMask, drop = FALSE]
    if (!isApplied && any(!is.na(fitSlice) & fitSlice <= 0)) {
        .mastroAbort(
            c(
                "Shifted values `x + offset` still contain <= 0 entries.",
                "i" = "Supply a larger `offset`, or use `method = \"glog\"`."
            ),
            class = "mastro_error_assumption"
        )
    }
    badProj <- !is.na(shifted) & shifted <= 0
    nBadProj <- sum(badProj)
    projSamples <- character()
    if (nBadProj > 0L) {
        shifted[badProj] <- NA_real_
        projSamples <- .warnNonPositiveProjectedLog(
            values, badProj, usedOffset, isApplied = isApplied
        )
    }
    out <- log(shifted, base = base)
    if (any(is.finite(values) & !badProj & !is.finite(out))) {
        .mastroAbort(
            "Log transformation produced non-finite output from finite inputs.",
            class = "mastro_error_assumption"
        )
    }
    fitValues <- values[, fitOn, drop = FALSE]
    list(
        values = out,
        learned = list(
            base = base, offset = usedOffset, offsetSource = offInfo$source
        ),
        diagnostics = list(
            logBase = base, logOffset = usedOffset,
            logOffsetSource = offInfo$source,
            nonPositiveFitCells = sum(is.finite(fitValues) & fitValues <= 0),
            nonPositiveProjectedCells = as.integer(nBadProj),
            nonPositiveProjectedSamples = projSamples
        )
    )
}

.extractScalarField <- function(x, field) {
    if (is.list(x) && is.numeric(x[[field]]) && length(x[[field]]) == 1L) {
        as.double(x[[field]])
    } else {
        NA_real_
    }
}

## Extracts recorded log offset(s) and base from a provenance entry's `learned`
## payload (either a flat list for single-mode data or a per-mode list).
.extractLogOffsets <- function(learned) {
    if (!is.list(learned) || length(learned) == 0L) {
        return(list(base = NA_real_, offsets = numeric()))
    }
    direct <- .extractScalarField(learned, "offset")
    if (is.finite(direct)) {
        bVal <- .extractScalarField(learned, "base")
        return(list(base = if (is.finite(bVal)) bVal else 2, offsets = direct))
    }
    offs <- vapply(learned, .extractScalarField, numeric(1), field = "offset")
    offs <- offs[is.finite(offs)]
    bases <- vapply(learned, .extractScalarField, numeric(1), field = "base")
    bases <- bases[is.finite(bases)]
    list(base = if (length(bases) > 0L) bases[1L] else 2, offsets = offs)
}

.formatLogOffsetValues <- function(offs) {
    vals <- vapply(offs, function(v) {
        format(signif(v, 4L), trim = TRUE, scientific = FALSE)
    }, character(1))
    nms <- names(offs)
    unnamed <- is.null(nms) || (length(offs) == 1L && !nzchar(nms[1L]))
    if (unnamed) {
        return(paste0("c = ", vals[1L]))
    }
    paste(sprintf("%s: %s", nms, vals), collapse = ", ")
}

.informLogOffset <- function(x, verbose) {
    if (!isTRUE(verbose)) {
        return(invisible(NULL))
    }
    prov <- S4Vectors::metadata(x)$mastroRecord$provenance
    if (length(prov) == 0L) {
        return(invisible(NULL))
    }
    info <- .extractLogOffsets(prov[[length(prov)]]$learned)
    offs <- info$offsets
    if (length(offs) == 0L || all(offs == 0)) {
        return(invisible(NULL))
    }
    baseTxt <- if (is.finite(info$base)) {
        format(info$base, trim = TRUE)
    } else {
        "2"
    }
    msg <- sprintf(
        paste(
            "Log transformation added a nonzero offset (%s; `log%s(x + c)`):",
            "fold changes for intensities near c are attenuated."
        ),
        .formatLogOffsetValues(offs), baseTxt
    )
    .mastroInform(c("i" = .cliLiteral(msg)), verbose = verbose)
}

## The first words of the warning on an offset learned from the data; the
## callers that collect the warnings of many pipelines recognize it by them
## (`.isLogOffsetWarning()`).
.logOffsetWarningHead <- "Log transformation added a nonzero offset learned"

.isLogOffsetWarning <- function(messages) {
    startsWith(gsub("[[:space:]]+", " ", messages), .logOffsetWarningHead)
}

## The offsets of the newest log step that were learned from the data, one
## per ion mode that needed one (named by mode when the modes were fitted
## separately), with the base and the number of zero or negative values on
## the fitting samples behind them; NULL when no offset was learned.
.dataDrivenLogOffsets <- function(x) {
    prov <- S4Vectors::metadata(x)$mastroRecord$provenance
    if (length(prov) == 0L) {
        return(NULL)
    }
    entry <- prov[[length(prov)]]
    flat <- is.list(entry$learned) && !is.null(entry$learned$offsetSource)
    learned <- if (flat) list(entry$learned) else entry$learned
    diagnostics <- if (flat) {
        list(entry$diagnostics)
    } else {
        entry$diagnostics$diagnosticsByMode
    }
    driven <- vapply(learned, function(l) {
        is.list(l) && identical(l$offsetSource, "dataDriven")
    }, logical(1))
    if (length(driven) == 0L || !any(driven)) {
        return(NULL)
    }
    modes <- if (flat) 1L else names(learned)[driven]
    counts <- vapply(diagnostics[modes], function(d) {
        if (is.null(d$nonPositiveFitCells)) {
            NA_integer_
        } else {
            as.integer(d$nonPositiveFitCells)
        }
    }, integer(1))
    list(
        offsets = vapply(learned[driven], `[[`, numeric(1), "offset"),
        base = learned[driven][[1L]]$base,
        nNonPositive = sum(counts)
    )
}

## One classed warning, shown whatever `verbose`, on an offset learned from
## the data: its value, the zero or negative values that made it necessary,
## and what it does to fold changes.
.warnDataDrivenLogOffset <- function(driven) {
    nBad <- driven$nNonPositive
    head <- sprintf(
        paste(
            "%s from the data (%s; `log%s(x + c)`): the fitting samples",
            "hold %d zero or negative %s."
        ),
        .logOffsetWarningHead, .formatLogOffsetValues(driven$offsets),
        format(driven$base, trim = TRUE), nBad,
        if (isTRUE(nBad == 1L)) "value" else "values"
    )
    .mastroWarn(
        c(
            .cliLiteral(head),
            "!" = "Fold changes for intensities near c are attenuated.",
            "i" = .cliLiteral(paste(
                "Pass `offset` to choose the offset; where zeros mean that a",
                "compound was not detected, build the object with",
                "`missingAs = \"zero\"`."
            ))
        ),
        class = "mastro_warning_assumption"
    )
}

## After a log transformation: the warning above when an offset was learned
## from the data, otherwise the message on a nonzero offset the user gave.
.reportLogOffset <- function(x, verbose) {
    driven <- .dataDrivenLogOffsets(x)
    if (is.null(driven)) {
        .informLogOffset(x, verbose = verbose)
        return(x)
    }
    ## The warning is recorded with the step, as the warnings the worker
    ## raises are, and then shown.
    logBefore <- .warningLog$messages
    on.exit(.warningLog$messages <- logBefore, add = TRUE)
    cnd <- tryCatch(.warnDataDrivenLogOffset(driven), warning = identity)
    md <- S4Vectors::metadata(x)
    last <- length(md$mastroRecord$provenance)
    md$mastroRecord$provenance[[last]]$warnings <- unique(c(
        md$mastroRecord$provenance[[last]]$warnings, conditionMessage(cnd)
    ))
    S4Vectors::metadata(x) <- md
    warning(cnd)
    x
}

## Generalized logarithm (Parsons et al. 2007, doi:10.1186/1471-2105-8-234;
## Rocke & Durbin 2003): glog2(x, lambda) = log2((x - y0) + sqrt((x - y0)^2 +
## lambda)) = (asinh((x - y0) / sqrt(lambda)) + 0.5 * log(lambda)) / log(2).
## The `asinh` identity eliminates catastrophic cancellation for negative
## inputs, with an exact log-domain asymptotic for extreme |u| >= 1e150.
.evalGlog2 <- function(mat, lambda, y0 = 0) {
    shifted <- mat - y0
    sqrtLam <- sqrt(lambda)
    u <- shifted / sqrtLam
    out <- (asinh(u) + 0.5 * log(lambda)) / log(2)
    extreme <- is.finite(shifted) & (!is.finite(u) | abs(u) >= 1e150)
    if (any(extreme)) {
        sExt <- shifted[extreme]
        posExt <- sExt > 0
        valExt <- numeric(length(sExt))
        valExt[posExt] <- 1 + log2(sExt[posExt])
        valExt[!posExt] <- log2(lambda) - 1 - log2(abs(sExt[!posExt]))
        out[extreme] <- valExt
    }
    out
}

.fitGlogLambda <- function(fitMat, y0 = 0) {
    pos <- fitMat[is.finite(fitMat) & fitMat > y0]
    if (length(pos) == 0L) {
        return(list(lambda = 1.0, source = "fallbackUnit"))
    }
    noiseFloor <- unname(stats::quantile(pos - y0, probs = 0.05))^2
    if (ncol(fitMat) < 2L) {
        return(list(lambda = max(noiseFloor, 1e-12), source = "noiseFloor"))
    }
    rowN <- rowSums(is.finite(fitMat))
    minRowN <- min(3L, ncol(fitMat))
    usable <- fitMat[rowN >= minRowN, , drop = FALSE]
    if (nrow(usable) < 10L) {
        return(list(lambda = max(noiseFloor, 1e-12), source = "noiseFloor"))
    }
    lo <- log10(max(noiseFloor * 1e-4, 1e-12))
    hi <- log10(max(stats::median(pos - y0)^2, noiseFloor * 1e4, 1e-6))
    objFn <- function(log10Lam) {
        tr <- .evalGlog2(usable, 10^log10Lam, y0 = y0)
        sds <- MatrixGenerics::rowSds(tr, na.rm = TRUE)
        sds <- sds[is.finite(sds) & sds > 0]
        if (length(sds) < 5L) {
            return(Inf)
        }
        stats::sd(sds) / mean(sds)
    }
    opt <- stats::optimize(objFn, interval = c(lo, hi))
    list(lambda = 10^opt$minimum, source = "fittedReplicates")
}

.transGlog <- function(
    values,
    fitOn = seq_len(ncol(values)),
    lambda = NULL,
    y0 = 0,
    learned = NULL
) {
    y0Val <- .validateFiniteScalar(y0, "y0")
    if (!is.null(learned$lambda)) {
        lam <- .validateFiniteScalar(learned$lambda, "lambda", positive = TRUE)
        src <- learned$source
    } else if (!is.null(lambda)) {
        lam <- .validateFiniteScalar(lambda, "lambda", positive = TRUE)
        src <- "userSupplied"
    } else {
        fitInfo <- .fitGlogLambda(values[, fitOn, drop = FALSE], y0 = y0Val)
        lam <- fitInfo$lambda
        src <- fitInfo$source
    }
    out <- .evalGlog2(values, lam, y0 = y0Val)
    if (any(is.finite(values) & !is.finite(out))) {
        .mastroAbort(
            paste(
                "Generalized-log transformation produced non-finite output",
                "from finite inputs."
            ),
            class = "mastro_error_assumption"
        )
    }
    list(
        values = out,
        learned = list(lambda = lam, y0 = y0Val, source = src, base = 2)
    )
}

## Variance-stabilizing normalization (Huber et al. 2002,
## doi:10.1093/bioinformatics/18.suppl_1.s96) via Bioconductor `vsn`.
## `vsn::vsn2()` is fitted on the `fitOn` samples: it learns one offset and
## one scale per sample, and the feature-level reference those samples share.
## Every other sample is then calibrated toward that reference
## (`vsn2(..., reference = fit)`, which uses only the sample's own values and
## the stored reference). Requires >= 42 features in each ion mode.
.fitVsn <- function(values, fitOn, sampleRoles = NULL, ionMode = NULL) {
    fit <- vsn::vsn2(values[, fitOn, drop = FALSE], verbose = FALSE)
    if (identical(as.integer(fitOn), seq_len(ncol(values)))) {
        return(list(vsnFit = fit, skippedBlanks = integer()))
    }
    nStrata <- dim(fit@coefficients)[1L]
    coefs <- array(NA_real_, dim = c(nStrata, ncol(values), 2L))
    coefs[, fitOn, ] <- fit@coefficients
    rest <- setdiff(seq_len(ncol(values)), fitOn)
    isBlank <- .isBlankRole(sampleRoles, ncol(values))
    skippedBlanks <- integer()
    if (length(rest) > 0L) {
        obsRest <- colSums(is.finite(values[, rest, drop = FALSE]))
        sparseBlankMask <- isBlank[rest] & obsRest < 42L
        if (any(sparseBlankMask)) {
            skippedBlanks <- rest[sparseBlankMask]
            rest <- rest[!sparseBlankMask]
        }
    }
    if (length(rest) > 0L) {
        ## A feature without a value in these samples adds nothing to their
        ## calibration, and vsn2() warns that it leaves such rows out.
        calibrate <- function(cols) {
            .withoutWarning(
                vsn::vsn2(
                    values[, cols, drop = FALSE], reference = fit,
                    verbose = FALSE
                ),
                "contained only NA elements"
            )
        }
        nonBlankRest <- rest[!isBlank[rest]]
        blankRest <- rest[isBlank[rest]]
        if (length(nonBlankRest) > 0L) {
            coefs[, nonBlankRest, ] <- calibrate(nonBlankRest)@coefficients
        }
        for (bj in blankRest) {
            resB <- tryCatch(calibrate(bj), error = function(e) NULL)
            if (is.null(resB)) {
                skippedBlanks <- c(skippedBlanks, bj)
            } else {
                coefs[, bj, ] <- resB@coefficients
            }
        }
    }
    if (length(skippedBlanks) > 0L) {
        skippedBlanks <- sort(unique(skippedBlanks))
        coefs[, skippedBlanks, ] <- 0
        .warnUnmeasurableBlanks(
            .sampleLabels(values, skippedBlanks), "VSN", ionMode = ionMode
        )
    }
    vsnFit <- methods::new(
        "vsn",
        coefficients = coefs, strata = fit@strata, mu = fit@mu,
        sigsq = fit@sigsq, hoffset = fit@hoffset, calib = fit@calib,
        lbfgsb = fit@lbfgsb,
        hx = matrix(numeric(0), nrow = 0L, ncol = ncol(values))
    )
    list(vsnFit = vsnFit, skippedBlanks = skippedBlanks)
}

.transVSN <- function(
    values, fitOn = seq_len(ncol(values)), learned = NULL,
    sampleRoles = NULL, ionMode = NULL
) {
    .requireBackend("vsn", "vsn", "transformation")
    if (!is.null(learned$vsnFit)) {
        pred <- vsn::predict(learned$vsnFit, newdata = values)
        if (length(learned$skippedBlanks) > 0L) {
            pred[, learned$skippedBlanks] <- NA_real_
        }
        dimnames(pred) <- dimnames(values)
        return(list(values = pred, learned = learned))
    }
    if (nrow(values) < 42L) {
        .mastroAbort(
            c(
                sprintf(
                    "VSN requires >= 42 features per ion mode (found %d).",
                    nrow(values)
                ),
                "i" = "Use `method = \"glog\"` or `method = \"log\"` instead."
            ),
            class = "mastro_error_requirement"
        )
    }
    fitOut <- .fitVsn(
        values, fitOn, sampleRoles = sampleRoles, ionMode = ionMode
    )
    vsnFit <- fitOut$vsnFit
    pred <- vsn::predict(vsnFit, newdata = values)
    if (length(fitOut$skippedBlanks) > 0L) {
        pred[, fitOut$skippedBlanks] <- NA_real_
    }
    dimnames(pred) <- dimnames(values)
    list(
        values = pred,
        learned = list(
            vsnFit = vsnFit,
            skippedBlanks = fitOut$skippedBlanks,
            sampleIds = colnames(values)
        )
    )
}

## Square-root and cube-root transformations (Wanichthanarak et al. 2024,
## doi:10.1093/gigascience/giae005).
.transSqrt <- function(values, fitOn = seq_len(ncol(values))) {
    obs <- values[!is.na(values)]
    if (length(obs) > 0L && any(obs < 0)) {
        .mastroAbort(
            c(
                "Square-root transformation cannot take negative values.",
                "i" = "Use `method = \"cubeRoot\"` or `method = \"glog\"`."
            ),
            class = "mastro_error_assumption"
        )
    }
    list(values = sqrt(values), learned = list())
}

.transCubeRoot <- function(values, fitOn = seq_len(ncol(values))) {
    out <- sign(values) * (abs(values)^(1 / 3))
    dimnames(out) <- dimnames(values)
    list(values = out, learned = list())
}

## Rank-based inverse normal transformation (Blom 1958; Beuchel et al. 2019,
## doi:10.1016/j.molmet.2019.08.010; Lee et al. 2025,
## doi:10.1126/sciadv.adp4532): normal scores Phi^-1((r - k)/(n - 2k + 1)),
## per feature, with k = 0.375 (Blom), implemented from Blom's formula. The
## ranks come from the feature's observed values in the `fitOn` samples (n of
## them): r = (number of those values below x) + (number equal to x + 1) / 2.
## For a `fitOn` sample this is its average rank; any other sample is placed
## in the same distribution, so a value equal to a `fitOn` value gets that
## value's score and a value between two neighbors gets the rank halfway
## between them. A feature with fewer than 2 observed `fitOn` values has no
## reference distribution: its observed values are set to 0 (the median
## score), and the features are named in a classed warning and in
## `learned$unrankedFeatures` (no published rule covers this case).
.warnUnrankedFeatures <- function(ids, subAbove = NULL, nRows = 2L) {
    if (length(ids) == 0L) {
        return(invisible(NULL))
    }
    if (!is.null(subAbove) && any(subAbove)) {
        info <- .summarizeAboveLimit(subAbove)
        advice <- if (nRows > length(ids)) {
            sprintf(
                paste(
                    "Exclude them explicitly with `filterFeatures(x,",
                    "useQCFlags = FALSE, exclude = %s)`."
                ),
                .excludeAdviceArg(ids)
            )
        } else {
            paste(
                "Excluding them would leave no active features; these cells",
                "stay empty."
            )
        }
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    paste(
                        "%d feature(s) could not be ranked: fewer than 2",
                        "observed values in the fitting samples: %s."
                    ),
                    length(ids), .formatExamples(ids)
                )),
                "x" = .cliLiteral(sprintf(
                    paste(
                        "Their observed values were set to 0; missing entries",
                        "include %s (%s), which MastroLab never fills and",
                        "`qcMetrics()` counts as detected by default, so plain",
                        "`filterFeatures(x)` keeps them."
                    ),
                    .aboveLimitCountText(info), .formatExamples(info$features)
                )),
                "i" = .cliLiteral(advice)
            ),
            class = "mastro_warning_requirement"
        )
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            .cliLiteral(sprintf(
                paste(
                    "%d feature(s) could not be ranked: fewer than 2",
                    "observed values in the fitting samples: %s."
                ),
                length(ids), .formatExamples(ids)
            )),
            "x" = paste(
                "Their observed values were set to 0 (the median normal",
                "score) in every sample."
            ),
            "i" = paste(
                "Exclude features rarely observed in the fitting samples",
                "first with `filterFeatures()`."
            )
        ),
        class = "mastro_warning_requirement"
    )
}

.transRankINT <- function(
    values, fitOn = seq_len(ncol(values)), offset = 0.375, aboveLimit = NULL
) {
    out <- values
    unranked <- logical(nrow(values))
    for (i in seq_len(nrow(values))) {
        rowVec <- values[i, ]
        obs <- which(!is.na(rowVec))
        ref <- sort(rowVec[fitOn])
        nRef <- length(ref)
        if (nRef < 2L) {
            out[i, obs] <- 0
            unranked[i] <- TRUE
            next
        }
        nBelow <- findInterval(rowVec[obs], ref, left.open = TRUE)
        nUpTo <- findInterval(rowVec[obs], ref)
        ranks <- (nBelow + nUpTo + 1) / 2
        probs <- (ranks - offset) / (nRef - 2 * offset + 1)
        probs <- pmin(pmax(probs, 1e-8), 1 - 1e-8)
        out[i, obs] <- stats::qnorm(probs)
    }
    ids <- .skippedFeatureIds(values, unranked)
    subAbove <- if (!is.null(aboveLimit) && any(unranked)) {
        aboveLimit[unranked, fitOn, drop = FALSE]
    } else {
        NULL
    }
    .warnUnrankedFeatures(ids, subAbove, nrow(values))
    list(
        values = out, learned = list(offset = offset, unrankedFeatures = ids)
    )
}

## Compositional log-ratio helpers (Aitchison 1986; Greenacre et al. 2021,
## doi:10.3389/fmicb.2021.727398). Replaces zeros multiplicatively before log
## using thresholds estimated strictly from `fitOn` samples.
## `zCompositions::cmultRepl()` warns when it deletes features or samples with
## too many zeros; the check of the dimensions stops on that.
.runCmultRepl <- function(mat) {
    .requireBackend("zCompositions", "clr", "transformation")
    rawRep <- tryCatch(
        .withoutWarning(zCompositions::cmultRepl(
            t(mat), output = "p-counts", z.warning = 0.8,
            suppress.print = TRUE
        ), "zeros/unobserved values"),
        error = function(e) {
            .mastroAbort(
                c(
                    paste(
                        "`zCompositions::cmultRepl()` could not replace",
                        "zeros in this matrix:",
                        .cliLiteral(conditionMessage(e))
                    ),
                    "i" = paste(
                        "Use `zeroMethod = \"multiplicative\"`, or filter",
                        "high-zero features and samples before",
                        "`transformValues()`."
                    )
                ),
                class = "mastro_error_assumption"
            )
        }
    )
    repMat <- if (is.matrix(rawRep) || is.data.frame(rawRep)) {
        t(as.matrix(rawRep))
    } else {
        NULL
    }
    if (is.null(repMat) || !identical(dim(repMat), dim(mat))) {
        nR <- if (is.null(repMat)) 0L else nrow(repMat)
        nC <- if (is.null(repMat)) 0L else ncol(repMat)
        .mastroAbort(
            c(
                sprintf(
                    paste(
                        "`zCompositions::cmultRepl()` dropped high-zero",
                        "features or samples (returned %d x %d instead of",
                        "%d x %d)."
                    ),
                    nR, nC, nrow(mat), ncol(mat)
                ),
                "i" = paste(
                    "Use `zeroMethod = \"multiplicative\"`, or filter",
                    "features and samples with excessive zeros before",
                    "`transformValues()`."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    dimnames(repMat) <- dimnames(mat)
    repMat
}

.abortNegativeCompositional <- function(nNeg, methodId) {
    .mastroAbort(
        c(
            sprintf(
                paste(
                    "Compositional log-ratio (`%s`) requires non-negative",
                    "values, but found %d negative value(s)."
                ),
                methodId, nNeg
            ),
            "i" = paste(
                "Resolve negative baseline values first (for NMR, run",
                "`transformValues(x, method = \"atnv\")`), or use",
                "`method = \"glog\"` / `\"yeoJohnson\"`."
            )
        ),
        class = "mastro_error_assumption"
    )
}

## Closure-preserving multiplicative adjustment on positive entries
## (Martin-Fernandez et al. 2003): rescale observed positive values per
## sample so the sample total is preserved. When the replaced mass is
## large relative to observed positives (e.g. sparse blanks), rescale
## all finite entries by S / (S + Delta) so values stay strictly
## positive while preserving closure and pairwise ratios.
.rescaleClosureCol <- function(repCol, rawCol, zRows, posRows) {
    sPos <- sum(rawCol[posRows])
    delta <- sum(repCol[zRows])
    if (!is.finite(sPos) || sPos <= 0 || !is.finite(delta) || delta <= 0) {
        return(repCol)
    }
    if (delta < 0.8 * sPos) {
        repCol[posRows] <- rawCol[posRows] * (1 - delta / sPos)
    } else {
        fac <- sPos / (sPos + delta)
        repCol[posRows] <- rawCol[posRows] * fac
        repCol[zRows] <- repCol[zRows] * fac
    }
    repCol
}

.adjustCompositionalClosure <- function(repMat, mat, obs, zeroMask) {
    if (nrow(mat) < 2L) {
        return(repMat)
    }
    for (j in which(colSums(zeroMask) > 0L)) {
        zRows <- zeroMask[, j]
        posRows <- obs[, j] & !zRows
        if (any(posRows)) {
            repMat[, j] <- .rescaleClosureCol(
                repMat[, j], mat[, j], zRows, posRows
            )
        }
    }
    repMat
}

.multiplicativeZeroReplace <- function(mat, obs, zeroMask, fitIdx) {
    thresholds <- stats::setNames(rep(NA_real_, nrow(mat)), rownames(mat))
    repMat <- mat
    for (i in seq_len(nrow(mat))) {
        zCols <- which(zeroMask[i, ])
        if (length(zCols) == 0L) {
            next
        }
        fitRow <- mat[i, fitIdx]
        posRow <- fitRow[!is.na(fitRow) & fitRow > 0]
        lod <- if (length(posRow) > 0L) min(posRow) else 1e-6
        thresholds[i] <- 0.65 * lod
        repMat[i, zCols] <- thresholds[i]
    }
    repMat <- .adjustCompositionalClosure(repMat, mat, obs, zeroMask)
    list(values = repMat, thresholds = thresholds)
}

.replaceCompositionalZeros <- function(
    mat, zeroMethod = "multiplicative", fitOn = seq_len(ncol(mat)),
    methodId = "clr"
) {
    zeroMethod <- match.arg(zeroMethod, c("multiplicative", "cmultRepl"))
    if (identical(zeroMethod, "cmultRepl")) {
        .requireBackend("zCompositions", methodId, "transformation")
    }
    fitIdx <- sort(unique(as.integer(fitOn)))
    fitIdx <- fitIdx[is.finite(fitIdx) & fitIdx >= 1L & fitIdx <= ncol(mat)]
    if (length(fitIdx) == 0L) {
        fitIdx <- seq_len(ncol(mat))
    }
    obs <- !is.na(mat)
    negMask <- obs & (mat < 0)
    if (any(negMask)) {
        .abortNegativeCompositional(sum(negMask), methodId)
    }
    zeroMask <- obs & (mat == 0)
    nZeros <- sum(zeroMask)
    if (nZeros == 0L) {
        return(list(values = mat, nReplaced = 0L, zeroThresholds = NULL))
    }
    if (identical(zeroMethod, "cmultRepl") && length(fitIdx) < ncol(mat)) {
        .mastroAbort(
            c(
                paste(
                    "`zeroMethod = \"cmultRepl\"` cannot isolate out-of-sample",
                    "columns (`fitOn` is a subset of samples)."
                ),
                "i" = paste(
                    "Use `zeroMethod = \"multiplicative\"`, or exclude",
                    "non-fitting samples (such as blanks) before calling",
                    "`transformValues()`."
                )
            ),
            class = "mastro_error_assumption"
        )
    }
    thresholds <- stats::setNames(rep(NA_real_, nrow(mat)), rownames(mat))
    if (identical(zeroMethod, "cmultRepl")) {
        repMat <- .runCmultRepl(mat)
    } else {
        mRes <- .multiplicativeZeroReplace(mat, obs, zeroMask, fitIdx)
        repMat <- mRes$values
        thresholds <- mRes$thresholds
    }
    .mastroWarn(
        sprintf(
            "Replaced %d zero value(s) prior to log-ratio.",
            nZeros
        ),
        class = "mastro_warning_assumption"
    )
    list(values = repMat, nReplaced = nZeros, zeroThresholds = thresholds)
}

## Centered log-ratio: log2 value minus the sample's mean log2 value (the log
## of its geometric mean). The mean is taken over the sample's observed
## features, so with missing values it is biased whenever samples miss
## different features; that is warned about, not corrected.
.warnCLRMissing <- function(nMissing, aboveLimit = NULL, logMat = NULL) {
    if (nMissing == 0L) {
        return(invisible(NULL))
    }
    if (!is.null(aboveLimit) && any(aboveLimit)) {
        info <- .summarizeAboveLimit(aboveLimit, logMat)
        headTxt <- if (info$otherCells == 0L) {
            sprintf(
                "%s (%s) are missing in the input to the CLR.",
                .aboveLimitCountText(info), .formatExamples(info$features)
            )
        } else {
            sprintf(
                paste(
                    "%d value(s) are missing in the input to the CLR,",
                    "including %s (%s)."
                ),
                nMissing, .aboveLimitCountText(info),
                .formatExamples(info$features)
            )
        }
        canDrop <- !is.null(logMat) && (nrow(logMat) - info$nFeatures) >= 2L
        advice <- if (canDrop && info$otherOutsideFeatures == 0L) {
            sprintf(
                paste(
                    "Exclude those feature(s) explicitly with",
                    "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`",
                    "to avoid this bias."
                ),
                .excludeAdviceArg(info$features)
            )
        } else if (canDrop) {
            sprintf(
                paste(
                    "Exclude those feature(s) explicitly with",
                    "`filterFeatures(x, useQCFlags = FALSE, exclude = %s)`",
                    "and run `imputeMissing(x)` for the other %d missing",
                    "value(s) to avoid this bias."
                ),
                .excludeAdviceArg(info$features),
                info$otherOutsideFeatures
            )
        } else {
            paste(
                "Excluding those feature(s) would leave too few for CLR;",
                "these cells stay empty."
            )
        }
        .mastroWarn(
            c(
                .cliLiteral(headTxt),
                "x" = paste(
                    "MastroLab never fills values above the upper limit; each",
                    "sample is centered on the mean log of its observed",
                    "features only, which is biased when samples miss",
                    "different features."
                ),
                "i" = .cliLiteral(advice)
            ),
            class = "mastro_warning_assumption"
        )
        return(invisible(NULL))
    }
    .mastroWarn(
        c(
            sprintf(
                "%d value(s) are missing in the input to the CLR.", nMissing
            ),
            "x" = paste(
                "Each sample is centered on the mean log of its observed",
                "features only, which is biased when samples miss",
                "different features."
            ),
            "i" = paste(
                "Impute or filter first (`imputeMissing()`,",
                "`filterFeatures()`) to avoid it."
            )
        ),
        class = "mastro_warning_assumption"
    )
}

.transCLR <- function(
    values,
    fitOn = seq_len(ncol(values)),
    zeroMethod = "multiplicative",
    learned = NULL,
    aboveLimit = NULL
) {
    clean <- .replaceCompositionalZeros(
        values, zeroMethod = zeroMethod, fitOn = fitOn
    )
    logMat <- log2(clean$values)
    nMissing <- sum(is.na(logMat))
    logGeo <- if (!is.null(learned$logGeoMean)) {
        learned$logGeoMean
    } else {
        .warnCLRMissing(nMissing, aboveLimit, logMat)
        colMeans(logMat, na.rm = TRUE)
    }
    list(
        values = sweep(logMat, 2L, logGeo, "-"),
        learned = list(
            logGeoMean = logGeo,
            nZerosReplaced = clean$nReplaced,
            zeroMethod = match.arg(
                zeroMethod, c("multiplicative", "cmultRepl")
            ),
            zeroThresholds = clean$zeroThresholds,
            nMissing = nMissing,
            base = 2
        )
    )
}

.transALR <- function(
    values,
    fitOn = seq_len(ncol(values)),
    referenceIS = NULL,
    referenceFeature = NULL,
    zeroMethod = "multiplicative",
    isValues = NULL
) {
    clean <- .replaceCompositionalZeros(
        values, zeroMethod = zeroMethod, fitOn = fitOn, methodId = "alr"
    )
    logMat <- log2(clean$values)
    if (!is.null(referenceFeature)) {
        if (!referenceFeature %in% rownames(logMat)) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "Reference feature \"%s\" not found in slice.",
                    referenceFeature
                )),
                class = "mastro_error_input"
            )
        }
        refLog <- as.numeric(logMat[referenceFeature, ])
        refId <- referenceFeature
    } else {
        if (is.null(isValues) || nrow(isValues) == 0L) {
            .mastroAbort(
                "ALR needs `referenceFeature` or internal standards.",
                class = "mastro_error_requirement"
            )
        }
        targetIS <- if (!is.null(referenceIS)) {
            if (!referenceIS %in% rownames(isValues)) {
                .mastroAbort(
                    .cliLiteral(sprintf(
                        "Standard \"%s\" not found.", referenceIS
                    )),
                    class = "mastro_error_input"
                )
            }
            referenceIS
        } else {
            rownames(isValues)[1L]
        }
        ## A single reference IS row cannot enter multivariate cmultRepl
        ## (requires >= 2 parts); apply scalar 0.65 * LOD zero replacement.
        cleanIS <- .replaceCompositionalZeros(
            isValues[targetIS, , drop = FALSE],
            zeroMethod = "multiplicative", fitOn = fitOn, methodId = "alr"
        )
        refLog <- as.numeric(log2(cleanIS$values[1L, ]))
        refId <- targetIS
    }
    list(
        values = sweep(logMat, 2L, refLog, "-"),
        learned = list(
            reference = refId,
            nZerosReplaced = clean$nReplaced,
            zeroMethod = match.arg(
                zeroMethod, c("multiplicative", "cmultRepl")
            ),
            zeroThresholds = clean$zeroThresholds,
            base = 2
        )
    )
}

## Box-Cox (Box & Cox 1964, doi:10.1111/j.2517-6161.1964.tb00553.x) and
## Yeo-Johnson (Yeo & Johnson 2000, doi:10.1093/biomet/87.4.954) per-feature
## power transformations learned on `fitOn` via Gaussian profile log-likelihood
## (written from the published formulas).
.boxCoxVec <- function(x, lam) {
    if (abs(lam) < 1e-6) log(x) else (x^lam - 1) / lam
}

.fitBoxCoxPower <- function(xFit) {
    xObs <- xFit[is.finite(xFit) & xFit > 0]
    n <- length(xObs)
    if (n < 3L || stats::sd(xObs) == 0) {
        return(NA_real_)
    }
    sumLogX <- sum(log(xObs))
    llFn <- function(lam) {
        z <- .boxCoxVec(xObs, lam)
        s2 <- mean((z - mean(z))^2)
        if (!is.finite(s2) || s2 <= 0) {
            return(-Inf)
        }
        -0.5 * n * log(s2) + (lam - 1) * sumLogX
    }
    stats::optimize(llFn, interval = c(-2, 2), maximum = TRUE)$maximum
}

## A power cannot be fitted for a feature with fewer than 3 usable values in
## `fitOn`, or with constant values. The feature then gets `fallback` (0 = a
## natural log for Box-Cox; 1 = values left as they are for Yeo-Johnson),
## and is named in a warning, because it is on another scale than the rest.
.usePowerFallback <- function(
    powers, featureIds, label, fallback, meaning, fitOn = NULL,
    aboveLimit = NULL
) {
    noFit <- is.na(powers)
    powers[noFit] <- fallback
    ids <- if (!is.null(featureIds)) {
        featureIds[noFit]
    } else {
        as.character(which(noFit))
    }
    if (any(noFit)) {
        subAbove <- if (!is.null(aboveLimit)) {
            cols <- if (is.null(fitOn)) seq_len(ncol(aboveLimit)) else fitOn
            aboveLimit[noFit, cols, drop = FALSE]
        } else {
            NULL
        }
        if (!is.null(subAbove) && any(subAbove)) {
            info <- .summarizeAboveLimit(subAbove)
            advice <- if (length(powers) > sum(noFit)) {
                sprintf(
                    paste(
                        "Exclude them explicitly with `filterFeatures(x,",
                        "useQCFlags = FALSE, exclude = %s)`."
                    ),
                    .excludeAdviceArg(ids)
                )
            } else {
                paste(
                    "Excluding them would leave no active features; these",
                    "cells stay empty."
                )
            }
            .mastroWarn(
                c(
                    .cliLiteral(sprintf(
                        "%s could not fit a power for %d feature(s): %s.",
                        label, sum(noFit), .formatExamples(ids)
                    )),
                    "x" = .cliLiteral(sprintf(
                        paste(
                            "Missing entries include %s (%s), which MastroLab",
                            "never fills and `qcMetrics()` counts as detected",
                            "by default, so plain `filterFeatures(x)` keeps",
                            "them; lambda = %s (%s) was used."
                        ),
                        .aboveLimitCountText(info),
                        .formatExamples(info$features),
                        format(fallback), meaning
                    )),
                    "i" = .cliLiteral(advice)
                ),
                class = "mastro_warning_assumption"
            )
            return(list(powers = powers, fallbackFeatures = ids))
        }
        .mastroWarn(
            c(
                .cliLiteral(sprintf(
                    "%s could not fit a power for %d feature(s): %s.",
                    label, sum(noFit), .formatExamples(ids)
                )),
                "x" = .cliLiteral(sprintf(
                    paste(
                        "They have fewer than 3 usable values in the fitting",
                        "samples, or constant values, so lambda = %s (%s)",
                        "was used: they are on another scale than the rest."
                    ),
                    format(fallback), meaning
                )),
                "i" = "Exclude them first with `filterFeatures()`."
            ),
            class = "mastro_warning_assumption"
        )
    }
    list(powers = powers, fallbackFeatures = ids)
}

.transBoxCox <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    fitted <- vapply(seq_len(nrow(values)), function(i) {
        .fitBoxCoxPower(values[i, fitOn])
    }, numeric(1))
    learned <- .usePowerFallback(
        fitted, rownames(values), "Box-Cox", 0, "a natural log",
        fitOn, aboveLimit
    )
    names(learned$powers) <- rownames(values)
    out <- values
    for (i in seq_len(nrow(values))) {
        out[i, ] <- .boxCoxVec(values[i, ], learned$powers[i])
    }
    .warnPowerScale("Box-Cox")
    list(values = out, learned = learned)
}

.yeoJohnsonVec <- function(x, lam) {
    out <- x
    pos <- !is.na(x) & x >= 0
    neg <- !is.na(x) & x < 0
    if (any(pos)) {
        out[pos] <- if (abs(lam) < 1e-6) {
            log1p(x[pos])
        } else {
            ((x[pos] + 1)^lam - 1) / lam
        }
    }
    if (any(neg)) {
        twoMinus <- 2 - lam
        out[neg] <- if (abs(twoMinus) < 1e-6) {
            -log1p(-x[neg])
        } else {
            -((-x[neg] + 1)^twoMinus - 1) / twoMinus
        }
    }
    out
}

.fitYeoJohnsonPower <- function(xFit) {
    xObs <- xFit[is.finite(xFit)]
    n <- length(xObs)
    if (n < 3L || stats::sd(xObs) == 0) {
        return(NA_real_)
    }
    signTerm <- sign(xObs) * log1p(abs(xObs))
    llFn <- function(lam) {
        z <- .yeoJohnsonVec(xObs, lam)
        s2 <- mean((z - mean(z))^2)
        if (!is.finite(s2) || s2 <= 0) {
            return(-Inf)
        }
        -0.5 * n * log(s2) + (lam - 1) * sum(signTerm)
    }
    stats::optimize(llFn, interval = c(-2, 2), maximum = TRUE)$maximum
}

.transYeoJohnson <- function(
    values, fitOn = seq_len(ncol(values)), aboveLimit = NULL
) {
    fitted <- vapply(seq_len(nrow(values)), function(i) {
        .fitYeoJohnsonPower(values[i, fitOn])
    }, numeric(1))
    learned <- .usePowerFallback(
        fitted, rownames(values), "Yeo-Johnson", 1, "values left unchanged",
        fitOn, aboveLimit
    )
    names(learned$powers) <- rownames(values)
    out <- values
    for (i in seq_len(nrow(values))) {
        out[i, ] <- .yeoJohnsonVec(values[i, ], learned$powers[i])
    }
    .warnPowerScale("Yeo-Johnson")
    list(values = out, learned = learned)
}

.warnPowerScale <- function(label) {
    .mastroWarn(
        paste(
            label, "uses feature-specific powers; differences on this layer",
            "are not log fold changes."
        ),
        class = "mastro_warning_assumption"
    )
}

## Affine transformation of negative NMR values (ATNV; Klein 2021,
## doi:10.1021/acs.jproteome.0c00684), wrapping `mrbin::atnv()` (CRAN,
## Suggests). Positive values stay unchanged; non-positive values are mapped
## affinely per feature into `[0.01 * u, u]` where `u` is bounded by the
## lowest positive value and sample noise level. When `fitOn` is a proper
## subset, `fitOn` samples are transformed on `fitOn` alone and each sample
## outside `fitOn` is transformed alongside `fitOn` independently so samples
## outside `fitOn` never affect `fitOn` or one another.
.checkAtnvNoise <- function(noiseLevels, nCols) {
    if (is.null(noiseLevels)) {
        return(NULL)
    }
    valid <- is.numeric(noiseLevels) && all(is.finite(noiseLevels)) &&
        all(noiseLevels > 0)
    if (!valid) {
        .mastroAbort(
            "{.arg noiseLevels} must be positive finite numbers.",
            class = "mastro_error_input"
        )
    }
    if (length(noiseLevels) == 1L) {
        return(rep(as.numeric(noiseLevels), nCols))
    }
    if (length(noiseLevels) != nCols) {
        .mastroAbort(
            paste(
                "{.arg noiseLevels} must have length 1 or match the",
                "active sample count ({nCols}), not {length(noiseLevels)}."
            ),
            class = "mastro_error_input"
        )
    }
    as.numeric(noiseLevels)
}

## Runs `mrbin::atnv()` on a feature-by-sample matrix, preserving `NA`s
## (`mrbin::atnv()` expects samples in rows and complete numeric matrices).
.runMrbinATNV <- function(mat, noiseLevels = NULL) {
    if (nrow(mat) == 0L || ncol(mat) == 0L) {
        return(mat)
    }
    obsPos <- mat[!is.na(mat) & mat > 0]
    if (length(obsPos) == 0L) {
        .mastroAbort(
            paste(
                "ATNV requires at least one positive value in the fitting",
                "samples to anchor the affine range."
            ),
            class = "mastro_error_assumption"
        )
    }
    if (!anyNA(mat)) {
        out <- t(mrbin::atnv(
            t(mat), noiseLevels = noiseLevels, verbose = FALSE
        ))
        dimnames(out) <- dimnames(mat)
        return(out)
    }
    noiseUse <- if (is.null(noiseLevels)) {
        rep(unname(stats::quantile(obsPos, probs = 0.01)), ncol(mat))
    } else {
        noiseLevels
    }
    filled <- mat
    filled[is.na(filled)] <- max(obsPos) + 1
    out <- t(mrbin::atnv(t(filled), noiseLevels = noiseUse, verbose = FALSE))
    out[is.na(mat)] <- NA_real_
    dimnames(out) <- dimnames(mat)
    out
}

.transATNV <- function(
    values, fitOn = seq_len(ncol(values)), noiseLevels = NULL
) {
    .requireBackend("mrbin", "atnv", "transformation")
    nCols <- ncol(values)
    noiseVec <- .checkAtnvNoise(noiseLevels, nCols)
    allIdx <- seq_len(nCols)
    fitIdx <- sort(unique(as.integer(fitOn)))
    fitNoise <- if (is.null(noiseVec)) NULL else noiseVec[fitIdx]
    fitOut <- .runMrbinATNV(
        values[, fitIdx, drop = FALSE], noiseLevels = fitNoise
    )
    if (identical(fitIdx, allIdx)) {
        out <- fitOut
    } else {
        out <- values
        out[, fitIdx] <- fitOut
        for (j in setdiff(allIdx, fitIdx)) {
            subCols <- c(fitIdx, j)
            subNoise <- if (is.null(noiseVec)) NULL else noiseVec[subCols]
            oneOut <- .runMrbinATNV(
                values[, subCols, drop = FALSE], noiseLevels = subNoise
            )
            out[, j] <- oneOut[, ncol(oneOut)]
        }
    }
    list(
        values = out,
        learned = list(
            backend = "mrbin",
            packageVersion = as.character(utils::packageVersion("mrbin")),
            noiseLevels = noiseLevels,
            nReplaced = sum(!is.na(values) & values <= 0)
        )
    )
}

.checkAlrSingleId <- function(val, argName, what) {
    if (!.isSingleString(val) || !nzchar(val)) {
        .mastroAbort(.cliLiteral(sprintf(
            "`%s` for ALR must be a single %s.", argName, what
        )))
    }
    invisible(TRUE)
}

.validateAlrArgs <- function(x, spec, args, layer, qcSamples) {
    refFeat <- args$referenceFeature
    refIS <- args$referenceIS
    if (!is.null(refFeat) && !is.null(refIS)) {
        .mastroAbort(paste(
            "Supply either `referenceFeature` or `referenceIS` for ALR,",
            "not both."
        ))
    }
    if (!is.null(refFeat)) {
        .checkAlrSingleId(refFeat, "referenceFeature", "feature ID")
        if (!refFeat %in% rownames(x)[.activeFeatures(x)]) {
            .mastroAbort(
                .cliLiteral(sprintf(
                    "Reference feature \"%s\" not found among active features.",
                    refFeat
                )),
                class = "mastro_error_input"
            )
        }
        spec$perIonMode <- FALSE
        spec$requires <- setdiff(spec$requires, "internalStandards")
        .preflight(x, spec, layer, qcSamples)
        return(spec)
    }
    if (!is.null(refIS)) {
        .checkAlrSingleId(refIS, "referenceIS", "internal-standard ID")
    }
    .preflight(x, spec, layer, qcSamples)
    spec
}

.reportGlogStudyFallback <- function(out, fitOverride, args) {
    if (!identical(fitOverride, "study") || !is.null(args$lambda)) {
        return(out)
    }
    rec <- S4Vectors::metadata(out)$mastroRecord
    nProv <- length(rec$provenance)
    if (nProv < 1L) {
        return(out)
    }
    tagOne <- function(el) {
        if (!is.list(el)) {
            return(el)
        }
        el$fitSource <- "studyFallback"
        if (identical(el$source, "fittedReplicates")) {
            el$source <- "fittedStudyFallback"
        }
        el
    }
    learned <- rec$provenance[[nProv]]$learned
    if (is.list(learned) && "lambda" %in% names(learned)) {
        rec$provenance[[nProv]]$learned <- tagOne(learned)
    } else if (is.list(learned)) {
        rec$provenance[[nProv]]$learned <- lapply(learned, tagOne)
    }
    S4Vectors::metadata(out)$mastroRecord <- rec
    out
}

## Default fitting sample selector for transformation steps: `glog` fits on
## pooled QCs when at least 3 are active (else study samples); methods whose
## registry default is `fitOn = "all"` (e.g. `log`, `vsn`, `clr`, `alr`,
## `atnv`) fit on the active samples except blanks and dilution QCs, so that
## neither pulls learned offsets or calibrations. Both are still transformed.
.transformFitTarget <- function(x, spec, qcSamples = NULL) {
    if (identical(spec$id, "glog")) {
        nQC <- sum(.selectSampleMask(x, "qc", qcSamples = qcSamples))
        return(if (nQC >= 3L) "pooledQC" else "study")
    }
    if (identical(spec$fitOn, "all")) {
        return(.nonBlankActiveNames(x))
    }
    NULL
}

#' Transform feature intensities to stabilize variance and reduce skew
#'
#' Transforms feature intensities while keeping internal standards in `altExp`
#' synchronized with the same per-mode parameters. Methods by family:
#' - Pass-through baseline: `"none"`.
#' - Variance-stabilizing: `"log"`, `"glog"`, and `"vsn"`.
#' - Root and rank-normal: `"sqrt"`, `"cubeRoot"`, and `"rankINT"`.
#' - Compositional log-ratio: `"clr"` and `"alr"`.
#' - Feature-power (`"boxCox"`, `"yeoJohnson"`) and NMR negative-value
#'   (`"atnv"`).
#'
#' @inheritParams mastroParams
#' @param method Character string naming a registered transformation method
#'     (required; call `listMethods("transformation")` to inspect all 12
#'     options).
#' @param ... Method-specific parameters checked against the chosen method's
#'     definition, such as `base`, `offset`, `lambda`, `y0`, `zeroMethod`,
#'     `referenceIS`, `referenceFeature`, or `noiseLevels`.
#' @param name Character string naming the new layer (`"transformed"` by
#'     default).
#'
#' @details
#' Because neutral benchmarks find no single best transformation across
#' statistical goals (Wanichthanarak et al. 2024; Lee et al. 2025),
#' `transformValues()` has no silent default `method`. Pass `"log"`, `"glog"`,
#' `"vsn"`, or `"rankINT"` (for cohort association tests), or another
#' registered method, explicitly.
#'
#' @section What it needs:
#' An untransformed linear layer is required for most transformations.
#' - Variance-stabilizing and root: `"log"`, `"glog"`, `"vsn"`, `"sqrt"`, and
#'   `"cubeRoot"`.
#' - Log-ratio, power, and NMR: `"clr"`, `"alr"`, `"boxCox"`, `"yeoJohnson"`,
#'   and `"atnv"`.
#' - Any unscaled layer: `"rankINT"` and `"none"`.
#' - `"vsn"`: at least 42 active features per ion mode and optional package
#'   `vsn`.
#' - `"atnv"`: `metadata(x)$mastroRecord$platform == "NMR"` and optional
#'   package `mrbin` (wraps Klein 2021's `mrbin::atnv()`, leaving positive
#'   values unchanged).
#' - `"boxCox"`: strictly positive values.
#' - `"log"` and `"glog"`: scalar parameters (`base`, `offset`, `lambda`, `y0`)
#'   are validated as finite numeric scalars (positive where required). When
#'   `offset = NULL`, `"log"` uses `offset = 0` whenever every finite value on
#'   the fitting set (all active samples except blanks and dilution QCs) is
#'   strictly positive; if non-positive values are present on the fitting set,
#'   it sets a data-driven per-ion-mode offset (`0.5 * quantile(x_pos, 0.01)`).
#'   Values of other samples that are not positive after the offset become `NA`
#'   with a warning. Whenever a nonzero offset `c` is used, it is recorded in
#'   `provenance(x)` and stated in `methodsText()`; an offset learned from the
#'   data is also stated in a warning, with the number of zero or negative
#'   values behind it (also with `verbose = FALSE`); an offset passed as
#'   `offset` is stated in the step message. Downstream `log2FC` values then
#'   equal differences of `log2(x + c)` and attenuate fold changes near `c`.
#' - `"clr"`: at least 10 active features per ion mode and no negative values.
#'   `zeroMethod` must be `"multiplicative"` (default, estimating replacement
#'   thresholds from the fitting samples only: all active samples except blanks
#'   and dilution QCs, or the training subset during held-out assessment) or
#'   `"cmultRepl"` (refused for a table with zeros when the fit uses a subset of
#'   the samples, such as when blanks or dilution QCs are present or during
#'   held-out assessment).
#' - `"alr"`: requires matching internal standards in every active ion mode
#'   (unless `referenceFeature` is given) and valid `referenceIS` /
#'   `referenceFeature` identifiers; enforces the same rules as `"clr"` for
#'   negative values and `zeroMethod`.
#'
#' `"clr"` warns when the input has missing values, because each sample is
#' then centered on its observed features only. `"rankINT"` ranks every sample
#' against the study samples.
#'
#' @return `x` (`MastroExperiment`) with one new assay layer `name`,
#'     synchronized internal standards, and one provenance record.
#'
#' @references
#' Huber W et al. (2002) Variance stabilization applied to microarray data
#' calibration and to the quantification of differential expression.
#' *Bioinformatics* 18(Suppl 1):S96-S104.
#' \doi{10.1093/bioinformatics/18.suppl_1.s96}
#'
#' Parsons HM et al. (2007) Improved classification accuracy in 1- and
#' 2-dimensional NMR metabolomics data using the variance stabilising
#' generalised logarithm transformation. *BMC Bioinformatics* 8(1):234.
#' \doi{10.1186/1471-2105-8-234}
#'
#' Lee S et al. (2025) On the analysis of metabolite quantitative trait loci:
#' impact of different data transformations and study designs. *Sci Adv*
#' 11(15):eadp4532. \doi{10.1126/sciadv.adp4532}
#'
#' Klein MS (2021) Affine transformation of negative values for NMR
#' metabolomics using the mrbin R package. *J Proteome Res* 20(2):1397-1404.
#' \doi{10.1021/acs.jproteome.0c00684}
#'
#' Wanichthanarak K et al. (2024) Data processing solutions to render
#' metabolomics more quantitative: case studies in food and clinical
#' metabolomics using Metabox 2.0. *GigaScience* 13:giae005.
#' \doi{10.1093/gigascience/giae005}
#'
#' @family processing
#' @seealso `normalizeSamples()`, `scaleFeatures()`, `listMethods()`,
#'     `methodInfo()`, and
#'     `vignette("choosing-methods-with-evidence", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' exLog <- transformValues(ex, method = "log", base = 2)
#' exGlog <- transformValues(ex, method = "glog", from = "normalized")
#' layers(exGlog)
transformValues <- function(
    x,
    method,
    ...,
    qcSamples = NULL,
    from = NULL,
    name = "transformed",
    allowInvalidOrder = FALSE,
    seed = NULL,
    verbose = TRUE
) {
    if (missing(method)) {
        .mastroAbort(c(
            "{.arg method} is required for {.fn transformValues}.",
            "i" = paste(
                "No single transformation wins every task; choose e.g.",
                "{.val log}, {.val glog}, {.val vsn}, or {.val rankINT};",
                "see {.code listMethods(\"transformation\")}."
            )
        ))
    }
    x <- .asMastro(x)
    spec <- .method("transformation", method)
    resolved <- .resolveLayer(
        x, from = from, spec = spec, allowInvalidOrder = allowInvalidOrder
    )
    args <- .methodArgs(spec, ...)
    if (identical(method, "alr")) {
        spec <- .validateAlrArgs(x, spec, args, resolved$layer, qcSamples)
    } else {
        .preflight(x, spec, resolved$layer, qcSamples)
    }
    fitOverride <- .transformFitTarget(x, spec, qcSamples = qcSamples)
    if (identical(method, "glog") && identical(fitOverride, "study") &&
            is.null(args$lambda)) {
        .mastroWarn(
            c(
                paste(
                    "Fewer than 3 pooled QCs are available for",
                    "`transformValues(method = \"glog\")`; estimating",
                    "`lambda` from study samples."
                ),
                "x" = paste(
                    "Study-sample variance includes biological variation,",
                    "which can inflate `lambda` and compress small changes."
                ),
                "i" = paste(
                    "Supply pooled QCs, pass an explicit `lambda`, or use",
                    "`method = \"log\"` instead."
                )
            ),
            class = "mastro_warning_assumption"
        )
    }
    out <- .applyStep(
        x = x, step = "transformation", spec = spec, resolved = resolved,
        name = name, args = args, fitOn = fitOverride, qcSamples = qcSamples,
        seed = seed, verb = "transformValues", verbose = verbose
    )
    if (identical(method, "glog")) {
        out <- .reportGlogStudyFallback(out, fitOverride, args)
    }
    if (identical(method, "log")) {
        out <- .reportLogOffset(out, verbose = verbose)
    }
    out
}

## ---- Method registrations (12 transformation methods) ----

.registerMethod(
    step = "transformation", id = "none",
    label = "No transformation",
    worker = .transNone,
    scale = "any", sets = "transformed", fitOn = "all",
    isMode = "none", complexity = 0L,
    assumptions = "Feature variances and skew need no nonlinear transform.",
    citation = "doi:10.1007/s11306-016-1030-9",
    evidence = list(grade = "A", reviewed = "2026-09-25"),
    card = "transformation/none.md"
)

.registerMethod(
    step = "transformation", id = "log",
    label = "Logarithm",
    worker = .transLog,
    scale = "linear", outputScale = "log", sets = "transformed",
    fitOn = "all", perIonMode = TRUE, isMode = "apply",
    fitted = TRUE, complexity = 2L,
    assumptions = "Errors are approximately multiplicative above noise floor.",
    citation = "doi:10.1038/srep38881",
    evidence = list(grade = "A", reviewed = "2026-09-25"),
    card = "transformation/log.md"
)

.registerMethod(
    step = "transformation", id = "glog",
    label = "Generalized logarithm (glog / arsinh)",
    worker = .transGlog,
    scale = "linear", outputScale = "log", sets = "transformed",
    fitOn = "pooledQC", perIonMode = TRUE, isMode = "apply",
    fitted = TRUE, complexity = 2L,
    assumptions = "Constant additive plus proportional variance across range.",
    citation = "doi:10.1186/1471-2105-8-234",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "transformation/glog.md"
)

.registerMethod(
    step = "transformation", id = "vsn",
    label = "Variance-stabilizing normalization (VSN)",
    worker = .transVSN,
    scale = "linear", outputScale = "log",
    sets = c("normalized", "transformed"), fitOn = "all",
    perIonMode = TRUE, isMode = "apply", fitted = TRUE,
    complexity = 4L, minFeatures = 42L, package = "vsn",
    assumptions = "Most features are non-differential; >= 42 per ion mode.",
    citation = "doi:10.1093/bioinformatics/18.suppl_1.s96",
    evidence = list(grade = "A", reviewed = "2026-09-25"),
    card = "transformation/vsn.md"
)

.registerMethod(
    step = "transformation", id = "sqrt",
    label = "Square-root transformation",
    worker = .transSqrt,
    scale = "linear", outputScale = "power", sets = "transformed",
    fitOn = "all", isMode = "apply", complexity = 1L,
    assumptions = "Non-negative intensities with Poisson-like variance.",
    citation = "doi:10.1093/gigascience/giae005",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "transformation/sqrt.md"
)

.registerMethod(
    step = "transformation", id = "cubeRoot",
    label = "Cube-root transformation",
    worker = .transCubeRoot,
    scale = "linear", outputScale = "power", sets = "transformed",
    fitOn = "all", isMode = "apply", complexity = 1L,
    assumptions = "Mild right skew; preserves zero and signed values.",
    citation = "doi:10.1093/gigascience/giae005",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "transformation/cubeRoot.md"
)

.registerMethod(
    step = "transformation", id = "rankINT",
    label = "Rank-based inverse normal transformation",
    worker = .transRankINT,
    scale = "any", outputScale = "normalScore", sets = "transformed",
    fitOn = "study", isMode = "apply", preservesFoldChange = FALSE,
    complexity = 3L,
    assumptions = "For association/regression tests; drops fold-change scale.",
    citation = "doi:10.1126/sciadv.adp4532",
    evidence = list(grade = "A", reviewed = "2026-09-25"),
    card = "transformation/rankINT.md"
)

.registerMethod(
    step = "transformation", id = "clr",
    label = "Centered log-ratio (CLR)",
    worker = .transCLR,
    scale = "linear", outputScale = "log",
    sets = c("normalized", "transformed"), fitOn = "all",
    perIonMode = TRUE, isMode = "apply", preservesFoldChange = FALSE,
    complexity = 2L, minFeatures = 10L,
    assumptions = paste(
        "Compositional data; geometric mean stable across samples;",
        "differences are relative to sample geometric mean, not raw logFC."
    ),
    citation = "doi:10.3389/fmicb.2021.727398",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "transformation/clr.md"
)

.registerMethod(
    step = "transformation", id = "alr",
    label = "Additive log-ratio (ALR)",
    worker = .transALR,
    scale = "linear", outputScale = "log",
    sets = c("normalized", "transformed"), fitOn = "all",
    requires = "internalStandards", perIonMode = TRUE, isMode = "source",
    preservesFoldChange = FALSE, complexity = 2L,
    assumptions = paste(
        "Chosen reference feature or standard is invariant;",
        "differences are log-ratios to the reference, not raw logFC."
    ),
    citation = "doi:10.3389/fmicb.2021.727398",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "transformation/alr.md"
)

.registerMethod(
    step = "transformation", id = "boxCox",
    label = "Per-feature Box-Cox transformation",
    worker = .transBoxCox,
    scale = "linear", outputScale = "power", sets = "transformed",
    fitOn = "study", requires = "positiveValues", isMode = "apply",
    preservesFoldChange = FALSE, fitted = TRUE, complexity = 3L,
    minSamples = 4L,
    assumptions = "Positive values; feature-specific power drops logFC units.",
    citation = "doi:10.1111/j.2517-6161.1964.tb00553.x",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "transformation/boxCox.md"
)

.registerMethod(
    step = "transformation", id = "yeoJohnson",
    label = "Per-feature Yeo-Johnson transformation",
    worker = .transYeoJohnson,
    scale = "linear", outputScale = "power", sets = "transformed",
    fitOn = "study", isMode = "apply", preservesFoldChange = FALSE,
    fitted = TRUE, complexity = 3L, minSamples = 4L,
    assumptions = "Real values; feature-specific power removes logFC units.",
    citation = "doi:10.1093/biomet/87.4.954",
    evidence = list(grade = "C", reviewed = "2026-09-25"),
    card = "transformation/yeoJohnson.md"
)

.registerMethod(
    step = "transformation", id = "atnv",
    label = "Affine transformation of negative values (NMR)",
    worker = .transATNV,
    scale = "linear", outputScale = "linear", sets = "atnv",
    fitOn = "all", requires = "platformNMR", isMode = "apply",
    fitted = TRUE, complexity = 2L, package = "mrbin",
    assumptions = "NMR baseline noise produces negative values below signal.",
    citation = "doi:10.1021/acs.jproteome.0c00684",
    evidence = list(grade = "C", reviewed = "2026-11-28"),
    card = "transformation/atnv.md"
)
