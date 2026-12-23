#' @include testContrast.R
NULL

## Multi-group omnibus statistical testing (`limma` moderated F, Welch
## heteroscedastic one-way F, and Kruskal-Wallis rank test).

.groupSpanAndCounts <- function(matActive, grp, grpLevels) {
    nAct <- nrow(matActive)
    kGrp <- length(grpLevels)
    cntMat <- matrix(0L, nrow = nAct, ncol = kGrp)
    meanMat <- matrix(NA_real_, nrow = nAct, ncol = kGrp)
    for (j in seq_len(kGrp)) {
        subM <- matActive[, grp == grpLevels[j], drop = FALSE]
        cntMat[, j] <- MatrixGenerics::rowSums2(!is.na(subM))
        meanMat[, j] <- MatrixGenerics::rowMeans2(subM, na.rm = TRUE)
    }
    nGroupsOk <- rowSums(cntMat >= 2L)
    nGroupsPresent <- rowSums(cntMat >= 1L)
    nUsed <- rowSums(cntMat)
    span <- MatrixGenerics::rowMaxs(meanMat, na.rm = TRUE) -
        MatrixGenerics::rowMins(meanMat, na.rm = TRUE)
    span[!is.finite(span)] <- NA_real_
    meanMatGe2 <- meanMat
    meanMatGe2[cntMat < 2L] <- NA_real_
    spanGe2 <- MatrixGenerics::rowMaxs(meanMatGe2, na.rm = TRUE) -
        MatrixGenerics::rowMins(meanMatGe2, na.rm = TRUE)
    spanGe2[!is.finite(spanGe2) | nGroupsOk < 2L] <- NA_real_
    list(
        nGroupsOk = nGroupsOk, nGroupsPresent = nGroupsPresent,
        nUsed = nUsed, maxDiff = span, maxDiffGe2 = spanGe2,
        anyEmptyGroup = rowSums(cntMat == 0L) > 0L
    )
}

## Exact per-feature moderated F statistic, numerator and denominator degrees
## of freedom, and p-value (Smyth 2004, doi:10.2202/1544-6115.1027). Complete
## features keep limma::eBayes()'s F and F.p.value verbatim; incomplete features
## use their own observed-design quadratic form `qForm` and `eb$s2.post`. For
## all features, `df2 = df.prior + df.residual` (exact df used for pValue).
.limmaFRows <- function(coreRes, fitRows, tooFew, nAct, df1) {
    out <- matrix(
        NA_real_, nrow = nAct, ncol = 4L,
        dimnames = list(NULL, c("statistic", "df1", "df2", "pValue"))
    )
    eb <- coreRes$eb
    if (length(fitRows) == 0L || is.null(eb)) {
        return(out)
    }
    dfF <- as.numeric(eb$df.prior + eb$df.residual)
    fStat <- as.numeric(eb$F)
    pVal <- as.numeric(eb$F.p.value)
    hasNA <- coreRes$hasNA[coreRes$validMask]
    if (any(hasNA)) {
        qFit <- coreRes$qForm[coreRes$validMask]
        s2Post <- as.numeric(eb$s2.post)
        okInc <- hasNA & is.finite(qFit) & is.finite(s2Post) & s2Post > 0
        fStat[hasNA] <- NA_real_
        pVal[hasNA] <- NA_real_
        if (any(okInc)) {
            fStat[okInc] <- qFit[okInc] / (df1 * s2Post[okInc])
            pVal[okInc] <- stats::pf(
                fStat[okInc], df1, dfF[okInc], lower.tail = FALSE
            )
        }
    }
    keep <- !tooFew[fitRows] & is.finite(pVal)
    out[fitRows[keep], ] <- cbind(
        fStat[keep], rep(df1, sum(keep)), dfF[keep], pVal[keep]
    )
    out
}

.runLimmaANOVA <- function(matActive, sInfo, trend, robust) {
    desInfo <- .buildLimmaDesign(sInfo$grp, sInfo$grpLevels, sInfo$covDf)
    refSafe <- desInfo$safeMap[[1L]]
    otherSafe <- desInfo$safeMap[-1L]
    cExprs <- paste0(otherSafe, " - ", refSafe)
    cMat <- limma::makeContrasts(contrasts = cExprs, levels = desInfo$design)
    elig <- .limmaRowEligibility(matActive, desInfo$design)
    gStats <- .groupSpanAndCounts(matActive, sInfo$grp, sInfo$grpLevels)
    ## An omnibus test across all groups requires usable values in every group;
    ## a feature with an empty group cannot be tested (`insufficientN`), which
    ## is different from having no variance.
    tooFew <- gStats$nGroupsOk < 2L | gStats$anyEmptyGroup
    stVec <- ifelse(tooFew, "insufficientN", "zeroVariance")
    nAct <- nrow(matActive)
    fRows <- .limmaFRows(list(eb = NULL), integer(), tooFew, nAct, ncol(cMat))
    warns <- character()
    corVal <- NA_real_
    trendUsed <- FALSE
    if (any(elig$okPrelim)) {
        coreRes <- .fitLimmaCore(
            matActive[elig$okPrelim, , drop = FALSE], desInfo$design,
            sInfo$blockVec, cMat, trend, robust, requireAllEst = TRUE,
            grpVec = sInfo$grp
        )
        warns <- coreRes$warnings
        corVal <- coreRes$corVal
        trendUsed <- isTRUE(coreRes$trendApplied)
        prelimRows <- which(elig$okPrelim)
        allEst <- (rowSums(coreRes$estMask) == ncol(cMat)) &
            (!coreRes$hasNA | is.finite(coreRes$qForm))
        stVec[prelimRows[!tooFew[prelimRows] & coreRes$dfShort]] <-
            "insufficientN"
        stVec[prelimRows[!tooFew[prelimRows] & !coreRes$dfShort & !allEst]] <-
            "notEstimable"
        fitRows <- prelimRows[coreRes$validMask]
        fRows <- .limmaFRows(coreRes, fitRows, tooFew, nAct, ncol(cMat))
    }
    stVec[is.finite(fRows[, "pValue"])] <- "ok"
    list(
        maxDiff = gStats$maxDiff, statistic = fRows[, "statistic"],
        df1 = fRows[, "df1"], df2 = fRows[, "df2"], pValue = fRows[, "pValue"],
        nUsed = as.integer(gStats$nUsed),
        nGroups = as.integer(gStats$nGroupsPresent), status = stVec,
        statLabel = "moderatedF",
        diagnostics = list(
            consensusCorrelation = corVal,
            trendApplied = trendUsed
        ),
        warnings = warns
    )
}

.onewayFeatureRow <- function(vals, grp, method) {
    keep <- !is.na(vals)
    y <- vals[keep]
    g <- grp[keep]
    tab <- table(g)
    validGrps <- names(tab)[tab >= 2L]
    nValidG <- length(validGrps)
    if (nValidG < 2L) {
        return(c(rep(NA_real_, 4L), length(y), nValidG, 1))
    }
    inValid <- g %in% validGrps
    yv <- y[inValid]
    gv <- factor(g[inValid], levels = validGrps)
    if (stats::sd(yv) <= 1e-12) {
        return(c(rep(NA_real_, 4L), length(yv), nValidG, 2))
    }
    if (identical(method, "welch")) {
        grpSds <- tapply(yv, gv, stats::sd)
        if (any(!is.finite(grpSds) | grpSds <= 1e-12)) {
            return(c(rep(NA_real_, 4L), length(yv), nValidG, 2))
        }
        res <- stats::oneway.test(yv ~ gv, var.equal = FALSE)
        return(c(
            unname(res$statistic), unname(res$parameter[1L]),
            unname(res$parameter[2L]), res$p.value, length(yv), nValidG, 0
        ))
    }
    res <- stats::kruskal.test(yv ~ gv)
    c(
        unname(res$statistic), unname(res$parameter[1L]), NA_real_,
        res$p.value, length(yv), nValidG, 0
    )
}

.runRowwiseANOVA <- function(matActive, sInfo, method) {
    if (!is.null(sInfo$blockVec)) {
        .mastroAbort(c(
            .cliLiteral(sprintf(
                "Method \"%s\" in `testANOVA()` does not model `block`.",
                method
            )),
            "i" = "Use `method = \"limma\"` for blocked multi-group designs."
        ))
    }
    gStats <- .groupSpanAndCounts(matActive, sInfo$grp, sInfo$grpLevels)
    outMat <- vapply(seq_len(nrow(matActive)), function(r) {
        .onewayFeatureRow(matActive[r, ], sInfo$grp, method)
    }, numeric(7))
    stVec <- c("ok", "insufficientN", "zeroVariance")[
        as.integer(outMat[7L, ]) + 1L
    ]
    stLab <- if (identical(method, "welch")) "welchF" else "kruskalChiSq"
    list(
        maxDiff = gStats$maxDiffGe2, statistic = outMat[1L, ],
        df1 = outMat[2L, ], df2 = outMat[3L, ], pValue = outMat[4L, ],
        nUsed = as.integer(outMat[5L, ]), nGroups = as.integer(outMat[6L, ]),
        status = stVec, statLabel = stLab,
        diagnostics = list(), warnings = character()
    )
}

.storeANOVAOutput <- function(
    x, actF, name, eng, adjustMethod, metaInfo, resLayer = NULL
) {
    okIdx <- which(eng$status == "ok")
    if (length(okIdx) == 0L) {
        stepped <- !is.null(resLayer$imputationInfo) &&
            identical(resLayer$imputationInfo$mode, "steppedBack")
        extra <- if (stepped) {
            c("i" = .cliLiteral(sprintf(
                paste(
                    "`testANOVA()` stepped back past imputation in layer",
                    "\"%s\" to measured values in \"%s\"; pass",
                    "`from = \"%s\"` to test imputed values instead."
                ),
                resLayer$imputationInfo$imputedLayer,
                resLayer$imputationInfo$layer,
                resLayer$imputationInfo$imputedLayer
            )))
        }
        msg <- paste(
            "No features had >= 2 observations and variance in >= 2 groups."
        )
        .mastroAbort(c(msg, extra), class = "mastro_error_requirement")
    }
    adjAct <- rep(NA_real_, length(eng$pValue))
    adjAct[okIdx] <- stats::p.adjust(eng$pValue[okIdx], method = adjustMethod)

    nTot <- nrow(x)
    actIdx <- which(actF)
    fillNum <- function(v) {
        out <- rep(NA_real_, nTot)
        out[actIdx] <- v
        out
    }
    fillInt <- function(v) {
        out <- rep(0L, nTot)
        out[actIdx] <- v
        out
    }
    stFull <- rep("excluded", nTot)
    stFull[actIdx] <- eng$status
    df <- data.frame(
        maxGroupDiff = fillNum(eng$maxDiff),
        statistic = fillNum(eng$statistic),
        df1 = fillNum(eng$df1),
        df2 = fillNum(eng$df2),
        pValue = fillNum(eng$pValue),
        adjPValue = fillNum(adjAct),
        nUsed = fillInt(eng$nUsed),
        nGroups = fillInt(eng$nGroups),
        status = stFull,
        row.names = rownames(x),
        stringsAsFactors = FALSE
    )
    metaInfo$mTests <- length(okIdx)
    metaInfo$nSignificant <- sum(adjAct < metaInfo$alpha, na.rm = TRUE)
    list(
        x = .storeFeatureResult(x, name, df, metaInfo),
        nSig = metaInfo$nSignificant
    )
}

.finalizeANOVALog <- function(
    stored, name, layerName, method, nGrps, params, lock, eng, verbose
) {
    .mastroInform(
        .cliLiteral(sprintf(
            paste(
                "Omnibus %s test across %d groups on layer \"%s\": %d",
                "significant feature(s) at %s < %.2f."
            ),
            method, nGrps, layerName, stored$nSig,
            params$adjustMethod, params$alpha
        )),
        verbose = verbose
    )
    .logStep(
        x = stored$x, verb = "testANOVA", step = "statistics", method = method,
        from = layerName, output = name, parameters = params,
        warnings = c(lock$warnings, eng$warnings),
        diagnostics = c(eng$diagnostics, list(
            pipelineHash = lock$pipelineHash, featureHash = lock$featureHash,
            sampleHash = lock$sampleHash, nSignificant = stored$nSig
        ))
    )
}

#' Multi-group omnibus statistical testing across study conditions
#'
#' Runs feature-wise omnibus tests across two or more study groups:
#' - `method = "limma"` (default): empirical Bayes moderated *F*-tests.
#' - `method = "welch"`: Welch's unequal-variance one-way *F*-test.
#' - `method = "kruskal"`: Kruskal--Wallis rank test.
#'
#' When `from = NULL`, `testANOVA()` steps back past scaling, and past
#' imputation when imputation was the last non-scaling step (see *Which values
#' are tested after imputation*); a layer that is
#' itself scaled is refused, as in `testContrast()`. It records the upstream
#' `mastroPipeline` SHA-256 hash (`NA` for an imported or declared layer,
#' which has no recorded pipeline) and stores a row-aligned `DataFrame` in
#' `rowData(x)$mastroResults[[name]]`.
#'
#' With `method = "limma"`, complete features use limma's moderated *F*
#' (`limma::lmFit()`, `limma::contrasts.fit()`, `limma::eBayes()`). For a
#' feature with missing values, `limma::eBayes()`'s `$F` would apply the
#' correlation between the contrasts of the complete design to every feature
#' rather than the feature's own observed design, even when individual
#' contrasts are exact. `?limma::contrasts.fit` notes that "the results from
#' `contrasts.fit` are always exact if the coefficients being compared are
#' statistically independent", which holds for a one-way model without
#' `covariates` or `block` in the group-means parametrization. Applying the
#' complete design's contrast correlation to an incomplete feature makes raw
#' limma's `$F` depend on the choice of reference level and distorts null
#' p-values (conservative when missingness falls in the reference group,
#' anti-conservative when it falls in a non-reference group). Instead,
#' `testANOVA()` computes the exact per-feature moderated *F* for every
#' incomplete feature from its own observed design (OLS, or whitened
#' compound-symmetry GLS when `block` is given, adjusting any `covariates`)
#' and limma's empirical Bayes posterior variance `s2.post`, so the result is
#' invariant to the order of group levels and sample columns. For both complete
#' and incomplete features, `df2` equals
#' `df.prior + df.residual`, the exact denominator degrees of freedom used to
#' compute `pValue`. This includes `Inf` when `df.prior` is infinite.
#'
#' @inheritParams mastroParams
#' @param from Optional layer name in `layers(x)`. When `NULL` (default), steps
#'     back past feature scaling and, when imputation was the last non-scaling
#'     step, steps back once more to the pre-imputation layer to test measured
#'     values; if another step followed imputation, keeps the newest unscaled
#'     layer. Pass `from = "imputed"` (or an explicit layer name) to test
#'     imputed values directly.
#' @param group Character string naming the grouping column in `colData(x)`
#'     (`"group"` by default).
#' @param method Character string selecting the omnibus test:
#' - `"limma"`: moderated *F* (default).
#' - `"welch"`: heteroscedastic one-way *F* (can be liberal in the tail with
#'   only 3--4 values left in a group).
#' - `"kruskal"`: Kruskal--Wallis rank test.
#' @param covariates Optional character vector of covariate columns in
#'     `colData(x)` (adjusted when `method = "limma"`). Include `"batch"` when
#'     the samples come from several batches. Numbers, dates and text enter the
#'     model as described in `?testContrast`.
#' @param block Optional subject-blocking column in `colData(x)` (supported when
#'     `method = "limma"` via `limma::duplicateCorrelation()`). Refuses blocks
#'     completely spanned by the design or giving non-finite intrablock
#'     correlation, and warns (`mastro_warning_assumption`) when blocks are
#'     nested within groups with fewer than 5 between-subject residual degrees
#'     of freedom (`rank([X, Z]) - rank(X) < 5`), advising per-subject
#'     averaging first (see `?testContrast`).
#' @param name Character string naming the stored result in
#'     `rowData(x)$mastroResults` (`"anova"` by default).
#' @param trend Logical scalar (`TRUE` by default): intensity-trended prior
#'     variance in `limma::eBayes()`.
#' @param robust Logical scalar (`TRUE` by default): outlier-robust prior
#'     estimation in `limma::eBayes()`.
#' @param adjustMethod Multiple-testing procedure passed to `stats::p.adjust()`
#'     (`"BH"` by default).
#' @param alpha Numeric FDR significance threshold (`0.05` by default).
#'
#' @return The updated `MastroExperiment` with a row-aligned omnibus `DataFrame`
#'     stored in `rowData(x)$mastroResults[[name]]` and one provenance entry.
#'     Features that cannot be tested stay in the table with a `status`:
#' - `"insufficientN"`: too few values (under `method = "limma"`, also any
#'   feature with no usable value in one of the groups).
#' - `"notEstimable"`: missingness confounds group differences with
#'   covariates.
#' - `"zeroVariance"`: zero variance.
#'
#' @section Which values are tested after imputation:
#' When `from = NULL`, `testANOVA()` steps back past feature scaling and, if
#' the last non-scaling step is imputation, steps back once more to the layer
#' that `imputeMissing()` read so the test runs on measured values with filled
#' cells treated as missing. If a step other than scaling (normalization,
#' transformation, drift correction, or batch correction) followed imputation,
#' stepping back would lose that step, so the newest unscaled layer is kept and
#' a message reports why. Pass `from = "imputed"` (or the name of the imputed
#' layer from `layers(x)`) to test the imputed values instead.
#' `scaleFeatures()`, `fitPCA()` and the multivariate models do not step back
#' past imputation: they read the imputed values when imputation ran.
#' `fitPLSDA()` and `fitOPLSDA()` need a complete or imputed layer; `fitPCA()`
#' can fit a layer with missing values by NIPALS.
#'
#' Single imputation adds no new information about the tested feature and treats
#' a filled cell like a measured observation in the test. In studies with known
#' truth, no single imputer was reliably better than testing measured values;
#' several increased false positives or fold-change error (Di Guida et al.
#' 2016; Karpievitch et al. 2012; O'Brien et al. 2018; Hughes et al. 2019;
#' Li and Smyth 2023; Mou et al. 2025).
#'
#' Testing measured values has limits. Under a detection limit, the lower
#' group loses more values, so the estimated difference of a true effect
#' shrinks toward zero (Karpievitch et al. 2012; O'Brien et al. 2018). When
#' the detection limit differs between groups (for example, across batches or
#' differing matrix suppression), both measured-value tests and single
#' imputation are anti-conservative and report false positives that increase
#' with sample size. In a censored regression setting, deleting below-limit
#' values produced substantial slope bias under censoring (Uh et al. 2008). A
#' feature absent in one group cannot be tested on measured values and belongs
#' to `testDetection()`. Above about 70% missing values in a feature, the
#' available evidence does not establish that testing measured values stays
#' calibrated, so filter high-missingness features with `filterFeatures()`
#' before testing. A
#' statistical model of the detection limit (censored likelihood or multiple
#' imputation from a censoring model) would address censoring bias and
#' is not implemented in this package.
#'
#' Practice differs across software, and the field does not agree on this point.
#' The test functions of widely used tools such as `limma` fit observed values
#' per feature, whereas documented workflows in metabolomics packages
#' such as `notame` and `statTarget` impute missing values first and then run
#' univariate tests on the filled table. Because both practices are in active
#' use, `testANOVA()` leaves the choice to one argument (`from`).
#'
#' One case where filling in yields a valid test is a rank test
#' (`method = "kruskal"`) under one common detection limit with a single
#' constant fill below the smallest measured value, which ties all undetected
#' observations at the bottom rank. This does not hold when random missingness
#' is mixed in or when detection limits differ between batches.
#'
#' @section What it needs:
#' - A `MastroExperiment` or `SummarizedExperiment` with `>= 2` active groups in
#'   `colData(x)[[group]]` (`>= 2` non-missing samples per group).
#'
#' @references
#' Ritchie ME et al. (2015) limma powers differential expression analyses for
#' RNA-sequencing and microarray studies. *Nucleic Acids Res* 43(7):e47.
#' \doi{10.1093/nar/gkv007}
#'
#' Vinaixa M et al. (2012) A guideline to univariate statistical analysis for
#' LC/MS-based untargeted metabolomics-derived data. *Metabolites*
#' 2(4):775-795. \doi{10.3390/metabo2040775}
#'
#' Di Guida R et al. (2016) Non-targeted UHPLC-MS metabolomic data processing
#' methods: a comparative investigation of normalisation, missing value
#' imputation, transformation and scaling. *Metabolomics* 12(5):93.
#' \doi{10.1007/s11306-016-1030-9}
#'
#' Mou X, Du H, Qiao G, Li J (2025) Evaluation of imputation and
#' imputation-free strategies for differential abundance analysis in
#' metaproteomics data. *Brief Bioinform* 26(2):bbaf141.
#' \doi{10.1093/bib/bbaf141}
#'
#' Karpievitch YV, Dabney AR, Smith RD (2012) Normalization and missing value
#' imputation for label-free LC-MS analysis. *BMC Bioinformatics*
#' 13(Suppl 16):S5. \doi{10.1186/1471-2105-13-S16-S5}
#'
#' O'Brien JJ et al. (2018) The effects of nonignorable missing data on
#' label-free mass spectrometry proteomics experiments. *Ann Appl Stat*
#' 12(4):2075-2095. \doi{10.1214/18-AOAS1144}
#'
#' Hughes RA, Heron J, Sterne JAC, Tilling K (2019) Accounting for missing data
#' in statistical analyses: multiple imputation is not always the answer.
#' *Int J Epidemiol* 48(4):1294-1304. \doi{10.1093/ije/dyz032}
#'
#' Li M, Smyth GK (2023) Neither random nor censored: estimating
#' intensity-dependent probabilities for missing values in label-free
#' proteomics. *Bioinformatics* 39(5):btad200.
#' \doi{10.1093/bioinformatics/btad200}
#'
#' Uh H-W, Hartgers FC, Yazdanbakhsh M, Houwing-Duistermaat JJ (2008) Evaluation
#' of regression methods when immunological measurements are constrained by
#' detection limits. *BMC Immunol* 9(1):59. \doi{10.1186/1471-2172-9-59}
#'
#' @family statistics
#' @seealso `testContrast()`, `plotPValues()`, `results()`, and
#'     `vignette("statistics-that-hold-up", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' ex <- testANOVA(
#'     ex, group = "group", covariates = "batch", verbose = FALSE
#' )
#' head(results(ex, "anova"))
testANOVA <- function(
    x, group = "group", method = c("limma", "welch", "kruskal"),
    covariates = NULL, block = NULL, from = NULL, name = "anova",
    samples = "study", trend = TRUE, robust = TRUE, adjustMethod = "BH",
    alpha = 0.05, verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    method <- match.arg(method)
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        .mastroAbort("`name` must be a single non-empty character string.")
    }
    .validateStatsThresholds(adjustMethod, alpha)
    resLayer <- .resolveInferenceLayer(x, from, "testANOVA")
    sInfo <- .extractInferenceSamples(
        x, group, covariates, block, samples, method
    )
    actF <- .requireActiveFeatures(x)
    lock <- .lockInferenceContext(
        x, resLayer$layer, rownames(x)[actF], sInfo$sampleIds,
        comparedIds = sInfo$sampleIds, groupCol = group, grpVec = sInfo$grp
    )
    matAct <- as.matrix(SummarizedExperiment::assay(
        x, resLayer$layer
    )[actF, sInfo$mask, drop = FALSE])
    eng <- if (identical(method, "limma")) {
        .runLimmaANOVA(matAct, sInfo, trend, robust)
    } else {
        .runRowwiseANOVA(matAct, sInfo, method)
    }
    metaInfo <- list(
        verb = "testANOVA", method = method, group = group,
        groups = sInfo$grpLevels, covariates = covariates, block = block,
        layer = resLayer$layer, scale = resLayer$scale,
        statisticLabel = eng$statLabel, adjustMethod = adjustMethod,
        alpha = alpha, lock = lock
    )
    stored <- .storeANOVAOutput(
        x, actF, name, eng, adjustMethod, metaInfo, resLayer = resLayer
    )
    .informInferenceImputation(
        resLayer, "testANOVA",
        list(SummarizedExperiment::rowData(stored$x)$mastroResults[[name]]),
        verbose
    )
    .informBatchLeftOut(
        x, sInfo$sampleIds, sInfo$grp, sInfo$sampleIds, group, covariates,
        block, method, verbose
    )
    .informCovariates(sInfo$covDf, verbose)
    params <- list(
        group = group, covariates = covariates, block = block,
        samples = samples, trend = trend, robust = robust,
        adjustMethod = adjustMethod, alpha = alpha
    )
    .finalizeANOVALog(
        stored, name, resLayer$layer, method, length(sInfo$grpLevels),
        params, lock, eng, verbose
    )
}
