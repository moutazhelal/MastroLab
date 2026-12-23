#' @include plotQC.R
NULL

## Parameterized mQACC HTML quality-control report (Kirwan et al. 2022,
## doi:10.1007/s11306-022-01926-3).

.filterRanAfter <- function(provList, verb) {
    vSeqs <- vapply(provList, function(e) {
        if (identical(e$verb, verb)) as.integer(e$sequence) else NA_integer_
    }, integer(1L))
    fSeqs <- vapply(provList, function(e) {
        if (e$verb %in% c("filterFeatures", "filterSamples")) {
            as.integer(e$sequence)
        } else {
            NA_integer_
        }
    }, integer(1L))
    vSeqs <- vSeqs[!is.na(vSeqs)]
    fSeqs <- fSeqs[!is.na(fSeqs)]
    length(vSeqs) > 0L && length(fSeqs) > 0L && max(fSeqs) > max(vSeqs)
}

.resolveReportQCSamples <- function(x, rec, qcSamples) {
    if (!is.null(qcSamples)) {
        return(qcSamples)
    }
    stored <- rec$results$qcMetrics$value$qcSamples
    if (is.null(stored)) {
        return(NULL)
    }
    kept <- intersect(as.character(stored), colnames(x))
    if (length(kept) > 0L) kept else NULL
}

.qcFeatureCountsStale <- function(x, qcVal) {
    nTot <- as.integer(nrow(x))
    nAct <- as.integer(sum(.activeFeatures(x)))
    totDiff <- !is.null(qcVal$nFeatures) &&
        !identical(as.integer(qcVal$nFeatures), nTot)
    actDiff <- !is.null(qcVal$nActiveFeatures) &&
        !identical(as.integer(qcVal$nActiveFeatures), nAct)
    if (totDiff || actDiff) {
        return(TRUE)
    }
    anyRow <- qcVal$featureSummary$rule == "anyFeatureRule"
    if (any(anyRow)) {
        rd <- SummarizedExperiment::rowData(x)
        curFlag <- as.integer(sum(as.logical(rd$qcFlagged), na.rm = TRUE))
        recFlag <- as.integer(qcVal$featureSummary$nFlagged[anyRow][1L])
        if (!identical(recFlag, curFlag)) {
            return(TRUE)
        }
    }
    FALSE
}

.qcSampleRolesStale <- function(x, qcVal, qcSamples, effQC) {
    missingStored <- is.null(qcSamples) && !is.null(qcVal$qcSamples) &&
        !all(as.character(qcVal$qcSamples) %in% colnames(x))
    if (missingStored) {
        return(TRUE)
    }
    masks <- .buildSampleMasks(x, effQC)
    curRoles <- c(
        study = sum(masks$study),
        pooledQC = sum(masks$qc),
        processBlank = sum(masks$processBlank),
        solventBlank = sum(masks$solventBlank),
        dilutionQC = sum(masks$dil)
    )
    if (!identical(
        unname(as.integer(qcVal$roleCounts)), unname(as.integer(curRoles))
    )) {
        return(TRUE)
    }
    if (!is.null(qcSamples) && !is.null(qcVal$qcSamples)) {
        return(!identical(
            sort(colnames(x)[masks$qc]), sort(as.character(qcVal$qcSamples))
        ))
    }
    FALSE
}

.qcResultStale <- function(x, rec, qcSamples) {
    qcVal <- rec$results$qcMetrics$value
    hasFlags <- "qcFlagged" %in% colnames(SummarizedExperiment::rowData(x))
    if (is.null(qcVal) || !hasFlags) {
        return(TRUE)
    }
    if (.filterRanAfter(rec$provenance, "qcMetrics")) {
        return(TRUE)
    }
    if (.qcFeatureCountsStale(x, qcVal)) {
        return(TRUE)
    }
    effQC <- .resolveReportQCSamples(x, rec, qcSamples)
    .qcSampleRolesStale(x, qcVal, qcSamples, effQC)
}

.missingnessResultStale <- function(x, rec) {
    missVal <- rec$results$missingness$value
    if (is.null(missVal)) {
        return(TRUE)
    }
    if (.filterRanAfter(rec$provenance, "diagnoseMissingness")) {
        return(TRUE)
    }
    actS <- colnames(x)[.activeSamples(x)]
    actF <- rownames(x)[.activeFeatures(x)]
    sampMismatch <- !is.null(missVal$bySample) &&
        !all(as.character(missVal$bySample$sample) %in% actS)
    featMismatch <- !is.null(missVal$byFeature) &&
        !setequal(as.character(missVal$byFeature$feature), actF)
    sampMismatch || featMismatch
}

.dataCheckResultStale <- function(x, rec) {
    chkVal <- rec$results$dataCheck$value
    if (is.null(chkVal)) {
        return(TRUE)
    }
    if (.filterRanAfter(rec$provenance, "checkData")) {
        return(TRUE)
    }
    ov <- chkVal$overview
    actS <- as.integer(sum(.activeSamples(x)))
    actF <- as.integer(sum(.activeFeatures(x)))
    !identical(as.integer(ov$activeSamples), actS) ||
        !identical(as.integer(ov$activeFeatures), actF) ||
        !identical(as.integer(ov$totalSamples), as.integer(ncol(x))) ||
        !identical(as.integer(ov$totalFeatures), as.integer(nrow(x)))
}

.prepareReportObject <- function(x, group, batch, qcSamples) {
    rec <- S4Vectors::metadata(x)$mastroRecord
    workX <- x
    effQC <- .resolveReportQCSamples(workX, rec, qcSamples)
    if (.qcResultStale(workX, rec, qcSamples)) {
        workX <- qcMetrics(
            workX, group = group, batch = batch,
            qcSamples = effQC, verbose = FALSE
        )
    }
    rec <- S4Vectors::metadata(workX)$mastroRecord
    if (.missingnessResultStale(workX, rec)) {
        workX <- diagnoseMissingness(
            workX, group = group, batch = batch,
            qcSamples = effQC, verbose = FALSE
        )
    }
    rec <- S4Vectors::metadata(workX)$mastroRecord
    if (.dataCheckResultStale(workX, rec)) {
        workX <- checkData(
            workX, group = group, batch = batch,
            qcSamples = effQC, verbose = FALSE
        )
    }
    workX
}

## What each filter that ran excluded, read from the provenance log: one row
## per filterFeatures() / filterSamples() record, in the order they ran.
.collectFilterCounts <- function(provList) {
    recs <- Filter(function(e) {
        e$verb %in% c("filterFeatures", "filterSamples")
    }, provList)
    data.frame(
        sequence = vapply(recs, function(e) e$sequence, integer(1)),
        filter = vapply(recs, function(e) e$verb, character(1)),
        newlyExcluded = vapply(recs, function(e) {
            length(e$diagnostics$newlyExcluded)
        }, integer(1)),
        totalExcluded = vapply(recs, function(e) {
            as.integer(e$diagnostics$totalExcluded)
        }, integer(1)),
        stringsAsFactors = FALSE
    )
}

.buildQCReportPayload <- function(workX, title) {
    rec <- S4Vectors::metadata(workX)$mastroRecord
    qcVal <- rec$results$qcMetrics$value
    missVal <- rec$results$missingness$value
    chkVal <- rec$results$dataCheck$value
    tbl <- rec$layers
    lRow <- tbl[match(qcVal$layer, tbl$name), , drop = FALSE]
    stepTxt <- if (nzchar(lRow$steps)) lRow$steps else "raw (unprocessed)"

    structure(
        list(
            title = as.character(title),
            generatedAt = format(
                Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"
            ),
            mastroVersion = as.character(utils::packageVersion("MastroLab")),
            layer = qcVal$layer,
            layerScale = lRow$scale,
            layerSteps = stepTxt,
            overview = chkVal$overview,
            roles = chkVal$roles,
            robust = isTRUE(qcVal$robust),
            thresholds = qcVal$thresholds,
            featureSummary = qcVal$featureSummary,
            sampleSummary = qcVal$sampleSummary,
            internalStandards = qcVal$internalStandards,
            batchRSD = qcVal$batchRSD,
            missingness = list(
                overall = missVal$overall,
                intensityTrend = missVal$intensityTrend,
                pattern = missVal$pattern,
                byBatch = missVal$byBatch
            ),
            design = chkVal$design,
            methodAvailability = chkVal$methodAvailability,
            filters = .collectFilterCounts(rec$provenance),
            hasPCA = "PCA" %in% .reducedDimNamesFast(workX),
            recommendations = chkVal$recommendations
        ),
        class = "mastroQCReport"
    )
}

.renderQCReportHTML <- function(
    workX, payload, outputFile, title, batch, quiet
) {
    for (pkg in c("rmarkdown", "knitr")) {
        if (!requireNamespace(pkg, quietly = TRUE)) {
            .mastroAbort(
                c(
                    paste(
                        "Rendering an HTML QC report requires package",
                        "{.val {pkg}}."
                    ),
                    "i" = paste(
                        "Install it with",
                        "{.code BiocManager::install(\"{pkg}\")}."
                    )
                ),
                class = "mastro_error_backend"
            )
        }
    }
    tplPath <- system.file(
        "rmarkdown", "templates", "qc-report", "skeleton", "skeleton.Rmd",
        package = "MastroLab"
    )
    if (!nzchar(tplPath) || !file.exists(tplPath)) {
        .mastroAbort("QC report R Markdown template not found in MastroLab.")
    }
    outDir <- dirname(outputFile)
    if (!dir.exists(outDir)) {
        dir.create(outDir, recursive = TRUE, showWarnings = FALSE)
    }
    outAbs <- file.path(
        normalizePath(outDir, mustWork = TRUE),
        basename(outputFile)
    )
    workDir <- tempfile("mastro_qcreport_")
    dir.create(workDir, recursive = TRUE)
    on.exit(unlink(workDir, recursive = TRUE), add = TRUE)
    localRmd <- file.path(workDir, "qc-report.Rmd")
    file.copy(tplPath, localRmd, overwrite = TRUE)

    ## render() adds ".html" to a name without an extension.
    outPath <- rmarkdown::render(
        input = localRmd,
        output_file = basename(outAbs),
        output_dir = dirname(outAbs),
        params = list(
            mastroObject = workX,
            reportData = payload,
            reportTitle = title,
            batchCol = batch
        ),
        envir = new.env(parent = globalenv()),
        quiet = isTRUE(quiet)
    )
    normalizePath(outPath, mustWork = TRUE)
}

#' Assemble or render an mQACC quality-control report
#'
#' Collects every mQACC minimal reporting item (Kirwan et al. 2022).
#' - Study and batch layout, sample-role counts, and pooled-QC share.
#' - Evaluated layer, upstream processing state, and acceptance thresholds.
#' - Feature and sample flag counts per rule, per-batch pooled-QC RSD, and
#'   internal-standard stability.
#' - Exclusions from each filter that ran, the missingness mechanism profile,
#'   and per-step method availability with reasons for unavailable methods.
#'
#' Returns a structured `mastroQCReport` object, and optionally renders a
#' self-contained HTML report from MastroLab's R Markdown template
#' (`outputFile`). `reportQC()` is read-only and never modifies `x`.
#'
#' @inheritParams mastroParams
#' @param outputFile Optional character string giving the destination `.html`
#'     path. When `NULL` (default), returns the `mastroQCReport` summary object
#'     invisibly without rendering HTML.
#' @param title Character string setting the HTML report title.
#' @param quiet Logical scalar (`TRUE` by default) passed to
#'     `rmarkdown::render()`.
#'
#' @return When `outputFile = NULL`, a `mastroQCReport` list (invisibly). When
#'     `outputFile` is a file path, renders the HTML file and returns its
#'     normalized path.
#'
#' @section What it needs:
#' A `MastroExperiment` object. If `qcMetrics()`, `diagnoseMissingness()`, or
#' `checkData()` have not yet been run on `x`, `reportQC()` computes them on
#' an internal copy without altering `x`. The PCA overview is drawn only when a
#' PCA is stored (`x <- fitPCA(x)`); the report never fits one. Rendering HTML
#' requires `rmarkdown` and `knitr` (listed in `Suggests`) plus `pandoc`.
#'
#' @references
#' Broadhurst D et al. (2018) Guidelines and considerations for the use of
#' system suitability and quality control samples in mass spectrometry assays
#' applied in untargeted clinical metabolomic studies. *Metabolomics* 14(6):72.
#' \doi{10.1007/s11306-018-1367-3}
#'
#' Kirwan JA et al. (2022) Quality assurance and quality control reporting in
#' untargeted metabolic phenotyping: mQACC recommendations for analytical
#' quality management. *Metabolomics* 18(9):70.
#' \doi{10.1007/s11306-022-01926-3}
#'
#' @family qc
#' @seealso `qcMetrics()`, `diagnoseMissingness()`, `checkData()`, `plotRSD()`,
#'     `plotFlags()`, and `vignette("import-and-qc", package = "MastroLab")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' repSummary <- reportQC(ex, verbose = FALSE)
#' repSummary$featureSummary
reportQC <- function(
    x,
    outputFile = NULL,
    title = "MastroLab Quality Control Report",
    group = NULL,
    batch = "batch",
    qcSamples = NULL,
    quiet = TRUE,
    verbose = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    if (!is.null(outputFile)) {
        validPath <- is.character(outputFile) && length(outputFile) == 1L &&
            nzchar(outputFile)
        if (!validPath) {
            .mastroAbort(
                "{.arg outputFile} must be a single file path or {.code NULL}."
            )
        }
    }
    workX <- .prepareReportObject(x, group, batch, qcSamples)
    payload <- .buildQCReportPayload(workX, title)
    if (is.null(outputFile)) {
        .mastroInform(
            paste(
                "Prepared QC report summary for layer {.val {payload$layer}}",
                "({payload$overview$activeFeatures} active features,",
                "{payload$overview$activeSamples} active samples)."
            ),
            verbose = verbose
        )
        return(invisible(payload))
    }
    outPath <- .renderQCReportHTML(
        workX, payload, outputFile, title, batch, quiet
    )
    .mastroInform(
        "Rendered HTML QC report to {.path {outPath}}.",
        verbose = verbose
    )
    outPath
}
