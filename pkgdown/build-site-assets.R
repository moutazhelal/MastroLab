## Generate MastroLab website assets from exampleData():
##   1. pkgdown/assets/multiverse-data.json and .js (12-pipeline robustness)
##   2. pkgdown/assets/reports/qc-report.html
##   3. pkgdown/assets/reports/assessment-report.html
##   4. pkgdown/assets/reports/results-report.html
##
## Run from repository root:
##   Rscript pkgdown/build-site-assets.R
##   Rscript pkgdown/build-site-assets.R --reports-only <reportsDir>

args <- commandArgs(trailingOnly = TRUE)
reportsOnly <- length(args) >= 1L && identical(args[[1L]], "--reports-only")
if (reportsOnly) {
    if (length(args) < 2L) {
        stop("Usage: Rscript pkgdown/build-site-assets.R --reports-only <dir>")
    }
    reportsDir <- args[[2L]]
    assetsDir <- dirname(reportsDir)
} else {
    assetsDir <- file.path("pkgdown", "assets")
    reportsDir <- file.path(assetsDir, "reports")
}

## Use the package code of the source tree this script belongs to when
## pkgload is available; otherwise the installed package, which must have the
## version of the tree.
scriptFile <- sub(
    "^--file=", "",
    grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
)
root <- if (length(scriptFile) == 1L) {
    dirname(dirname(normalizePath(scriptFile)))
} else {
    normalizePath(".")
}
inSourceTree <- file.exists(file.path(root, "DESCRIPTION"))
suppressPackageStartupMessages({
    if (inSourceTree && requireNamespace("pkgload", quietly = TRUE)) {
        pkgload::load_all(root, quiet = TRUE)
    } else {
        library(MastroLab)
        if (inSourceTree) {
            treeVersion <- read.dcf(
                file.path(root, "DESCRIPTION"), fields = "Version"
            )[1L, 1L]
            installedVersion <- as.character(utils::packageVersion("MastroLab"))
            if (!identical(installedVersion, treeVersion)) {
                stop(
                    "Installed MastroLab ", installedVersion,
                    " differs from the source tree (", treeVersion, "); ",
                    "install pkgload to use the tree.",
                    call. = FALSE
                )
            }
        }
    }
    library(jsonlite)
})

dir.create(reportsDir, recursive = TRUE, showWarnings = FALSE)

## 1. End-to-end exampleData() workflow (drift- and batch-first, measured values)
ex <- exampleData()
ex <- assessDrift(
    ex, candidates = c("none", "linear", "loess"),
    seed = 42L, verbose = FALSE
)
driftMethod <- suggested(ex, "assessDrift")
if (is.na(driftMethod)) {
    driftMethod <- "loess"
}
ex <- correctDrift(ex, method = driftMethod, verbose = FALSE)
ex <- assessBatch(
    ex, candidates = c("none", "batchRatio"),
    seed = 42L, verbose = FALSE
)
ex <- correctBatch(ex, method = "batchRatio", verbose = FALSE)
ex <- qcMetrics(ex, from = "batchCorrected", verbose = FALSE)
ex <- filterFeatures(ex, verbose = FALSE)

pipe <- mastroPipeline(
    normalizeSamples = list(method = "pqn", reference = "pooledQC"),
    transformValues = "log"
)
ex <- suppressWarnings(pretreat(ex, pipe, verbose = FALSE))
ex <- testContrast(
    ex, group = "group", contrast = c("treated", "control"),
    covariates = "batch", verbose = FALSE
)
ex <- fitPCA(ex, verbose = FALSE)

## 2. 12-pipeline multiverse robustness on exampleData()
ex <- suppressWarnings(assessRobustness(
    ex,
    group = "group",
    contrast = c("treated", "control"),
    covariates = "batch",
    from = "raw",
    drift = c("none", "linear", "loess"),
    normalization = c("pqn", "median"),
    transformation = "log",
    imputation = c("halfMin", "minDet"),
    verbose = FALSE
))

if (!reportsOnly) {
    rob <- results(ex, "robustness")
    pt <- rob$pipelineTable
    fs <- rob$featureSummary
    estMat <- rob$matrices$estimate
    qMat <- rob$matrices$adjPValue
    pipeIds <- pt$pipeline

    formatPipeLabel <- function(id, rawLabel) {
        pretty <- gsub(" -> ", " \u2192 ", rawLabel, fixed = TRUE)
        pretty <- gsub("\\blog\\b", "log2", pretty)
        pretty <- gsub("\\bpqn\\b", "PQN", pretty)
        pretty <- gsub("\\bloess\\b", "LOESS", pretty)
        pretty <- gsub("\\blinear\\b", "Linear", pretty)
        pretty <- gsub("\\bnone\\b", "None", pretty)
        pretty <- gsub("\\bmedian\\b", "Median", pretty)
        paste0(id, " \u00b7 ", pretty)
    }

    pipesOut <- lapply(seq_len(nrow(pt)), function(i) {
        list(
            id = pt$pipeline[i],
            label = formatPipeLabel(pt$pipeline[i], pt$label[i]),
            nSignificant = as.integer(pt$nSignificant[i])
        )
    })

    okFs <- fs[fs$status == "ok", , drop = FALSE]
    robUp <- rownames(okFs)[
        okFs$classification == "robust" & okFs$medianEffect >= 0
    ]
    robUp <- robUp[order(-abs(okFs[robUp, "medianEffect"]))]
    robDn <- rownames(okFs)[
        okFs$classification == "robust" & okFs$medianEffect < 0
    ]
    robDn <- robDn[order(-abs(okFs[robDn, "medianEffect"]))]
    sensAll <- rownames(okFs)[okFs$classification == "pipelineSensitive"]
    sensAll <- sensAll[order(-abs(okFs[sensAll, "medianEffect"]))]

    pickIds <- function(preferred, pool, nMax) {
        kept <- intersect(preferred, pool)
        extra <- setdiff(pool, kept)
        head(c(kept, extra), nMax)
    }

    selUp <- pickIds(c("M0013", "M0011"), robUp, 2L)
    selDn <- pickIds(c("M0012", "M0008", "M0016"), robDn, 3L)
    selSens <- pickIds(c("M0026", "M0045", "M0017", "M0033"), sensAll, 4L)
    featuredIds <- c(selUp, selDn, selSens)

    upAngles <- c(35, 74)
    dnAngles <- c(216, 250, 184)
    sensAngles <- c(302, 132, 274, 104)
    baseAngles <- c(
        stats::setNames(upAngles[seq_along(selUp)], selUp),
        stats::setNames(dnAngles[seq_along(selDn)], selDn),
        stats::setNames(sensAngles[seq_along(selSens)], selSens)
    )

    starsOut <- lapply(featuredIds, function(fid) {
        row <- fs[fid, , drop = FALSE]
        fcVec <- as.numeric(estMat[fid, pipeIds])
        qVec <- as.numeric(qMat[fid, pipeIds])
        sigVec <- !is.na(qVec) & qVec < 0.05
        nSig <- sum(sigVec)
        cls <- as.character(row$classification)
        medFc <- as.numeric(row$medianEffect)
        kind <- if (identical(cls, "pipelineSensitive")) {
            "fragile"
        } else if (medFc >= 0) {
            "up"
        } else {
            "down"
        }
        dirText <- if (identical(kind, "fragile")) {
            if (medFc >= 0) {
                "Pipeline-sensitive (higher)"
            } else {
                "Pipeline-sensitive (lower)"
            }
        } else if (identical(kind, "up")) {
            "Robust higher in treated"
        } else {
            "Robust lower in treated"
        }
        list(
            id = fid,
            dir = dirText,
            type = kind,
            theta = as.numeric(baseAngles[[fid]]),
            nSig = as.integer(nSig),
            nPipes = length(pipeIds),
            medianFc = round(medFc, 2),
            fc = round(fcVec, 2),
            q = signif(qVec, 3),
            sig = unname(sigVec)
        )
    })

    bgPool <- rownames(okFs)[okFs$classification == "nonSignificant"]
    bgIds <- head(bgPool, 24L)
    bgOut <- lapply(seq_along(bgIds), function(k) {
        fid <- bgIds[k]
        qVec <- as.numeric(qMat[fid, pipeIds])
        list(
            id = fid,
            theta = ((k - 1L) * 47L + 19L) %% 360L,
            q = signif(qVec, 3)
        )
    })

    payload <- list(
        source = paste0(
            "MastroLab ", as.character(utils::packageVersion("MastroLab")),
            " \u00b7 exampleData() \u00b7 assessRobustness()"
        ),
        alpha = 0.05,
        nTotalFeatures = nrow(ex),
        nActiveFeatures = nrow(okFs),
        nRobust = sum(okFs$classification == "robust"),
        nSensitive = sum(okFs$classification == "pipelineSensitive"),
        pipelines = pipesOut,
        stars = starsOut,
        background = bgOut
    )

    dir.create(assetsDir, recursive = TRUE, showWarnings = FALSE)
    jsonPath <- file.path(assetsDir, "multiverse-data.json")
    jsonText <- jsonlite::toJSON(
        payload, auto_unbox = TRUE, pretty = TRUE, digits = 6, na = "null"
    )
    writeLines(jsonText, jsonPath)
    jsPath <- file.path(assetsDir, "multiverse-data.js")
    writeLines(
        paste0("window.MASTROLAB_MULTIVERSE = ", jsonText, ";"),
        jsPath
    )
    cat("Wrote", jsonPath, "->", file.info(jsonPath)$size, "bytes\n")
    cat("Wrote", jsPath, "->", file.info(jsPath)$size, "bytes\n")
    cat(
        "Multiverse summary:", payload$nRobust, "robust,",
        payload$nSensitive, "pipeline-sensitive;",
        "featured:", paste(featuredIds, collapse = ", "), "\n"
    )
}

## 3. Generate 3 self-contained example HTML reports
cat("Rendering example HTML reports into", reportsDir, "...\n")
suppressWarnings(reportQC(
    ex,
    outputFile = file.path(reportsDir, "qc-report.html"),
    title = "MastroLab Example: Quality Control Report (exampleData)",
    group = "group",
    verbose = FALSE
))
suppressWarnings(reportAssessment(
    ex,
    outputFile = file.path(reportsDir, "assessment-report.html"),
    title = "MastroLab Example: Method Assessment Report (exampleData)",
    verbose = FALSE
))
suppressWarnings(reportResults(
    ex,
    outputFile = file.path(reportsDir, "results-report.html"),
    title = "MastroLab Example: Statistical & Robustness Report (exampleData)",
    verbose = FALSE
))

cat("Generated reports:\n")
print(file.info(list.files(reportsDir, full.names = TRUE))[, "size", drop = FALSE])

## 4. Keep pkgdown/index.md version strings synchronized with DESCRIPTION
if (!reportsOnly) {
    indexPath <- file.path("pkgdown", "index.md")
    if (file.exists(indexPath)) {
        pkgVer <- as.character(utils::packageVersion("MastroLab"))
        idxLines <- readLines(indexPath, warn = FALSE)
        updatedIdx <- gsub(
            "MastroLab [0-9]+\\.[0-9]+\\.[0-9]+",
            paste0("MastroLab ", pkgVer),
            idxLines
        )
        updatedIdx <- gsub(
            "R package version [0-9]+\\.[0-9]+\\.[0-9]+",
            paste0("R package version ", pkgVer),
            updatedIdx
        )
        if (!identical(idxLines, updatedIdx)) {
            writeLines(updatedIdx, indexPath)
            cat("Synchronized pkgdown/index.md version to", pkgVer, "\n")
        }
    }
}
