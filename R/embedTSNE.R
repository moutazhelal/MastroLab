#' @include embedUMAP.R
NULL

## Non-linear exploratory t-SNE embedding (`embedTSNE` via `Rtsne`) with
## sample-size-aware perplexity clamping and local RNG seeding.

## Says so when the default perplexity had to be lowered below the usual 30.
.informLoweredPerplexity <- function(perpUse, nSamp, shownMax, verbose) {
    if (perpUse >= 30) {
        return(invisible(NULL))
    }
    .mastroInform(
        sprintf(
            paste(
                "t-SNE `perplexity` set to %g, not the usual 30:",
                "%d active samples allow at most %.2f."
            ),
            perpUse, nSamp, shownMax
        ),
        verbose = verbose
    )
}

## Perplexity rule (van der Maaten & Hinton 2008; `Rtsne` needs
## `3 * perplexity <= n - 1`). With `perplexity = NULL` the usual 30 is used
## when the cohort allows it (n >= 93) and otherwise lowered to
## `max(2, floor((n - 1) / 3 - 0.5))`, with a message. An explicit perplexity is
## never changed: it must be at most `(n - 1) / 3` or the call is refused. At
## least 7 samples are required.
.resolveTsnePerplexity <- function(perplexity, nSamp, verbose = TRUE) {
    if (nSamp < 7L) {
        .mastroAbort(
            c(
                sprintf(
                    "`embedTSNE()` requires >= 7 active samples (got %d).",
                    nSamp
                ),
                "i" = "`Rtsne` requires `3 * perplexity <= n - 1`."
            ),
            class = "mastro_error_requirement"
        )
    }
    maxValid <- (nSamp - 1) / 3
    ## Rounded down, so that the limit a message names is accepted.
    shownMax <- floor(100 * maxValid) / 100
    if (is.null(perplexity)) {
        perpUse <- min(30, max(2, floor(maxValid - 0.5)))
        .informLoweredPerplexity(perpUse, nSamp, shownMax, verbose)
        return(perpUse)
    }
    badPerp <- !is.numeric(perplexity) ||
        length(perplexity) != 1L ||
        !is.finite(perplexity) ||
        perplexity <= 0
    if (badPerp) {
        .mastroAbort("`perplexity` must be a positive number or `NULL`.")
    }
    if (perplexity > maxValid) {
        .mastroAbort(c(
            sprintf(
                paste(
                    "`perplexity = %g` is too large for %d samples",
                    "(must be <= %.2f)."
                ),
                perplexity, nSamp, shownMax
            ),
            "i" = "Pass `perplexity = NULL` to adapt automatically to `n`."
        ))
    }
    as.numeric(perplexity)
}

.validateTsneEntry <- function(name) {
    if (!requireNamespace("Rtsne", quietly = TRUE)) {
        .mastroAbort(
            c(
                "`embedTSNE()` requires the CRAN package `Rtsne`.",
                "i" = "Install it with `BiocManager::install(\"Rtsne\")`."
            ),
            class = "mastro_error_requirement"
        )
    }
    if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
        .mastroAbort("`name` must be a single non-empty character string.")
    }
}

.storeTsneMatrix <- function(
    x, name, coords, inp, perpUse, theta, maxIter, seed
) {
    compNames <- paste0("tSNE", seq_len(ncol(coords)))
    fullMat <- matrix(
        NA_real_, nrow = ncol(x), ncol = ncol(coords),
        dimnames = list(colnames(x), compNames)
    )
    fullMat[which(inp$mask), ] <- coords
    seedVal <- if (is.null(seed)) NA_integer_ else as.integer(seed)
    SingleCellExperiment::reducedDim(x, name) <-
        SingleCellExperiment::reduced.dim.matrix(
            fullMat, perplexity = perpUse, theta = theta,
            maxIter = as.integer(maxIter), seed = seedVal,
            inputSource = inp$sourceLabel, visualizationOnly = TRUE
        )
    x
}

#' Compute an exploratory t-SNE embedding on a MastroExperiment
#'
#' Computes a 2D (or `nComp`-D) Student-*t* Stochastic Neighbor Embedding via
#' `Rtsne::Rtsne()` from PCA coordinates (when available) or scaled transformed
#' features, setting `seed` locally. For cohorts too small for perplexity 30
#' (where `Rtsne` requires `3 * perplexity <= n - 1`), the default `perplexity`
#' is lowered to fit. Strictly for exploratory visualization (Kobak &
#' Berens 2019; Chari & Pachter 2023).
#'
#' @section How the perplexity is chosen:
#' With `n` active samples, `Rtsne` needs `3 * perplexity <= n - 1`.
#' - `perplexity = NULL` (default) uses
#'   `min(30, max(2, floor((n - 1) / 3 - 0.5)))`. This gives the usual 30 when
#'   `n >= 93` and a smaller value otherwise (for example 4 for `n = 15`, or 2
#'   for `n` from 7 to 11). A message says so whenever the value is below 30,
#'   and the value used is stored with the embedding and in provenance.
#' - An explicit `perplexity` is never changed: it must be at most
#'   `(n - 1) / 3`, otherwise the call stops with the limit.
#' - Fewer than 7 active samples are refused.
#'
#' @inheritParams mastroParams
#' @param samples Character string selecting the samples to embed: `"nonBlank"`
#'     (default: active study and QC samples, excluding blanks), `"all"`
#'     (all active injections including blanks), `"study"`, or `"qc"`.
#' @param perplexity Optional numeric perplexity (`NULL` by default, choosing
#'     `min(30, max(2, floor((n - 1) / 3 - 0.5)))`; see *How the perplexity
#'     is chosen*).
#' @param theta Numeric Barnes--Hut approximation parameter (`0.5` by default;
#'     `0` for exact t-SNE).
#' @param maxIter Integer maximum optimization iterations (`1000L` by default).
#' @param nComp Integer number of embedding dimensions (`2L` by default).
#' @param useDimred Character string naming an existing reduction (`"auto"` uses
#'     `"PCA"` when present, or `NULL` to embed scaled assay features).
#' @param nDimred Integer maximum number of input components read from
#'     `useDimred` (`10L` by default).
#' @param scale Optional scaling when embedding from an assay layer (`NULL`
#'     uses `"none"` if already scaled, else `"pareto"`).
#' @param name Character string naming the output in `reducedDims(x)`
#'     (`"TSNE"` by default).
#' @param seed Integer local random seed (`42L` by default) or `NULL`.
#'
#' @return The updated `MastroExperiment` with a `reduced.dim.matrix` stored in
#'     `reducedDim(x, name)` and one provenance entry.
#'
#' @section What it needs:
#' - `Rtsne` installed (`Suggests`) and `>= 7` active samples with complete PCA
#'   scores or complete/imputed transformed features.
#'
#' @references
#' Kobak D, Berens P (2019) The art of using t-SNE for single-cell
#' transcriptomics. *Nat Commun* 10(1):5416. \doi{10.1038/s41467-019-13056-x}
#'
#' Chari T, Pachter L (2023) The specious art of single-cell genomics.
#' *PLoS Comput Biol* 19(8):e1011288. \doi{10.1371/journal.pcbi.1011288}
#'
#' @family models
#' @seealso `embedUMAP()`, `fitPCA()`, `plotScores()`, `results()`, and the
#'     website article `r .articleLink("validated-multivariate-models")`.
#' @export
#' @examples
#' if (requireNamespace("Rtsne", quietly = TRUE)) {
#'     ex <- normalizeSamples(exampleData(), method = "pqn", verbose = FALSE)
#'     ex <- transformValues(ex, method = "log", verbose = FALSE)
#'     ex <- fitPCA(ex, nComp = 5L, verbose = FALSE)
#'     ex <- embedTSNE(ex, seed = 42L, verbose = FALSE)
#'     head(results(ex, "TSNE"))
#' }
embedTSNE <- function(
    x, perplexity = NULL, theta = 0.5, maxIter = 1000L, nComp = 2L,
    useDimred = "auto", nDimred = 10L, scale = NULL,
    from = NULL, name = "TSNE", samples = "nonBlank", qcSamples = NULL,
    seed = 42L, verbose = TRUE
) {
    .validateTsneEntry(name)
    x <- .asMastro(x, requireRecord = TRUE)
    inp <- .resolveEmbeddingInput(
        x, useDimred, nDimred, from, scale, samples, qcSamples
    )
    perpUse <- .resolveTsnePerplexity(perplexity, nrow(inp$xMat), verbose)
    if (!is.null(seed)) {
        withr::local_seed(as.integer(seed))
    }
    tsRes <- Rtsne::Rtsne(
        inp$xMat, dims = as.integer(nComp), perplexity = perpUse,
        theta = theta, max_iter = as.integer(maxIter),
        pca = FALSE, check_duplicates = FALSE
    )
    x <- .storeTsneMatrix(
        x, name, tsRes$Y, inp, perpUse, theta, maxIter, seed
    )
    .mastroInform(
        .cliLiteral(sprintf(
            "Computed t-SNE \"%s\" from %s (perplexity = %.1f).",
            name, inp$sourceLabel, perpUse
        )),
        verbose = verbose
    )
    .logStep(
        x = x, verb = "embedTSNE", step = "models", method = "tsne",
        from = inp$layer, output = name, seed = seed,
        parameters = list(
            perplexity = perpUse, theta = theta, maxIter = as.integer(maxIter),
            nComp = as.integer(nComp), inputSource = inp$sourceLabel,
            samples = samples
        ),
        warnings = inp$warnings
    )
}
