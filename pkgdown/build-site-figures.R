## Generate MastroLab showcase figures in both house styles ("mastro" and
## "ring") for the pkgdown homepage (pkgdown/assets/figures/).
## Run from repository root:
##   Rscript pkgdown/build-site-figures.R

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
    library(patchwork)
})

outDir <- file.path("pkgdown", "assets", "figures")
dir.create(outDir, recursive = TRUE, showWarnings = FALSE)

## 1. MastroLab quickstart analysis (matches README.Rmd)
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
exPCA <- fitPCA(ex, verbose = FALSE)

## Print exact methodsText(ex) so generated output matches the homepage text
mt <- methodsText(ex)
cat("=== VERBATIM methodsText(ex) ===\n")
print(mt)
cat("Citation count:", length(mt$citations), "\n")
cat("================================\n")

## 2. Multiverse robustness across candidate pipelines
exRob <- suppressWarnings(assessRobustness(
    ex,
    group = "group",
    contrast = c("treated", "control"),
    covariates = "batch",
    from = "raw",
    drift = c("none", "linear", "loess"),
    normalization = c("pqn", "median"),
    transformation = "log",
    imputation = "halfMin",
    verbose = FALSE
))

savePair <- function(p, fileName, width = 10.2, height = 4.6) {
    outPath <- file.path(outDir, fileName)
    if (requireNamespace("ragg", quietly = TRUE)) {
        ragg::agg_png(
            filename = outPath,
            width = width, height = height, units = "in", res = 160,
            background = "#ffffff"
        )
    } else {
        grDevices::png(
            filename = outPath,
            width = width, height = height, units = "in", res = 160,
            bg = "#ffffff"
        )
    }
    on.exit(grDevices::dev.off(), add = TRUE)
    print(p)
}

for (st in c("mastro", "ring")) {
    pDisc <- patchwork::wrap_plots(
        plotScores(exPCA, samples = "study", style = st, subtitle = FALSE),
        plotVolcano(ex, style = st, subtitle = FALSE),
        ncol = 2L
    )
    savePair(pDisc, sprintf("showcase-discovery-%s.png", st))

    pForms <- patchwork::wrap_plots(
        plotFeature(
            ex, features = "M0013", group = "group",
            style = st, subtitle = FALSE
        ),
        plotScree(exPCA, style = st, subtitle = FALSE),
        ncol = 2L
    )
    savePair(pForms, sprintf("showcase-forms-%s.png", st))

    pRob <- patchwork::wrap_plots(
        plotPipelineOverlap(exRob, style = st, subtitle = FALSE),
        plotStageVariance(exRob, style = st, subtitle = FALSE),
        ncol = 2L
    )
    savePair(pRob, sprintf("showcase-robustness-%s.png", st))
}

cat("Generated showcase figures in", outDir, ":\n")
print(file.info(list.files(outDir, full.names = TRUE))[, "size", drop = FALSE])
