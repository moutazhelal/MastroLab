## Generates `inst/methods/<step>/<id>.md` for every registered processing
## method by combining curated method prose (`inst/scripts/method-prose.dcf`)
## with live `.registry` metadata so cards and registry entries stay strictly
## synchronized.

pkgload::load_all(".", quiet = TRUE)

## Required fields of every entry, and optional ones: `missingValues` and
## `pipeline` correct the generated "Missing values" line and "Where it goes
## in a pipeline" text where that generic text is wrong for the method.
loadProseCatalog <- function(dcfPath = "inst/scripts/method-prose.dcf") {
    rawDcf <- as.data.frame(read.dcf(dcfPath), stringsAsFactors = FALSE)
    collapseWs <- function(s) gsub("[[:space:]]+", " ", trimws(s))
    optional <- function(field, i) {
        val <- if (field %in% names(rawDcf)) rawDcf[[field]][i] else NA
        if (is.na(val)) NULL else collapseWs(val)
    }
    out <- list()
    for (i in seq_len(nrow(rawDcf))) {
        k <- trimws(rawDcf$key[i])
        refRaw <- optional("references", i)
        refs <- if (is.null(refRaw) || !nzchar(refRaw)) {
            character()
        } else {
            vals <- trimws(strsplit(refRaw, "[,;[:space:]]+")[[1L]])
            vals[nzchar(vals)]
        }
        out[[k]] <- list(
            oneSentence = collapseWs(rawDcf$oneSentence[i]),
            whenToUse = collapseWs(rawDcf$whenToUse[i]),
            howItWorks = collapseWs(rawDcf$howItWorks[i]),
            evidenceNote = collapseWs(rawDcf$evidenceNote[i]),
            missingValues = optional("missingValues", i),
            pipeline = optional("pipeline", i),
            optionalPackage = optional("optionalPackage", i),
            optionalBackend = optional("optionalBackend", i),
            references = refs
        )
    }
    out
}

isModeProse <- function(mode) {
    switch(
        mode,
        sameFactors = paste(
            "`sameFactors`: per-sample dilution factors (or log shifts)",
            "learned from the analytes are applied unchanged to",
            "`altExp(x, \"internal_standards\")` within each matching ion mode."
        ),
        apply = paste(
            "`apply`: the same transformation or feature-wise model runs on",
            "`altExp(x, \"internal_standards\")` (sharing per-mode `offset` /",
            "`lambda` where applicable) so internal standards stay aligned."
        ),
        source = paste(
            "`source`: spiked internal standards in",
            "`altExp(x, \"internal_standards\")` serve as the reference input",
            "that corrects the analytes, and the IS layer is carried forward."
        ),
        skip = paste(
            "`skip`: internal standards are not modified by this analyte-only",
            "step; their values are copied into the new layer unchanged."
        ),
        none = paste(
            "`none`: no-op baseline; both analytes and internal standards are",
            "copied into the new layer unchanged."
        )
    )
}

normalizationPipelineProse <- function(entry) {
    if (identical(entry$id, "none")) {
        return(paste(
            "Run after any drift/batch adjustment and before",
            "`imputeMissing()` and `scaleFeatures()` to record an explicit",
            "no-normalization decision on linear or log layers."
        ))
    }
    if (identical(entry$scale, "linear")) {
        return(paste(
            "Run on a `\"linear\"` layer (after any drift/batch adjustment)",
            "before `transformValues()`, `imputeMissing()`, and",
            "`scaleFeatures()`; log-transformed layers are refused",
            "(`mastro_error_order`)."
        ))
    }
    if (identical(entry$id, "internalStandard")) {
        return(paste(
            "Run after any drift/batch adjustment and before",
            "`imputeMissing()` and `scaleFeatures()`. Accepts `\"linear\"`",
            "or `\"log\"` layers (before or after `transformValues()`);",
            "linear and zero-offset log routes agree at odd reference",
            "counts and differ slightly at even reference counts or when a",
            "nonzero log offset was used."
        ))
    }
    if (identical(entry$isMode, "source")) {
        return(paste(
            "Run after any drift/batch adjustment and before",
            "`imputeMissing()` and `scaleFeatures()`. Accepts `\"linear\"`",
            "or `\"log\"` layers (before or after `transformValues()` when",
            "`layers(x)$logBase` is recorded); linear and zero-offset log",
            "routes match, differing only when a nonzero log offset was",
            "used."
        ))
    }
    if (identical(entry$id, "measuredFactor")) {
        return(paste(
            "Run after any drift/batch adjustment and before",
            "`imputeMissing()` and `scaleFeatures()`. Accepts `\"linear\"`",
            "or `\"log\"` layers (dividing on linear scale or subtracting",
            "the log factor shift when `layers(x)$logBase` is recorded);",
            "results differ between linear and log routes only when a",
            "nonzero log offset was used."
        ))
    }
    paste(
        "Run before `imputeMissing()` and `scaleFeatures()`. Accepts",
        "`\"linear\"` or `\"log\"` layers: the linear and zero-offset log",
        "forms agree when each median is taken over an odd count of values",
        "and differ slightly when an even count averages two middle values",
        "on the linear vs log scale (on `exampleData()`, up to 0.0122 log2",
        "for `mdfc` with `reference = \"pooledQC\"`, 0.0167 for `median`,",
        "and 0.0067 for `pqn` with `reference = \"pooledQC\"`), or at low",
        "intensities when a nonzero log offset was used."
    )
}

pipelinePositionProse <- function(entry) {
    switch(
        entry$step,
        drift = paste(
            "Run early on `raw` (or normalized/log data when a log-scale",
            "form is supported), before `imputeMissing()` and",
            "`scaleFeatures()`."
        ),
        batch = paste(
            "Run after `correctDrift()` (if needed) and before",
            "`scaleFeatures()`. Log-scale batch models run after",
            "`transformValues()`; `batchRatio` runs on linear or log layers."
        ),
        normalization = normalizationPipelineProse(entry),
        transformation = paste(
            "Run once on an untransformed linear layer (after drift/sample",
            "normalization, before log-scale imputation and scaling).",
            "Transforming twice is refused (`mastro_error_order`)."
        ),
        imputation = paste(
            "Run after `filterFeatures()`, drift/batch adjustment, and",
            "sample normalization (and after `transformValues()` for",
            "`scale = \"log\"` methods), and before `scaleFeatures()`."
        ),
        scaling = paste(
            "Run as the final processing step before unsupervised",
            "multivariate methods (PCA, UMAP, t-SNE). For PLS-DA and OPLS-DA,",
            "scaling is an argument of `fitPLSDA()` / `fitOPLSDA()` applied",
            "inside each cross-validation training fold, and a pre-scaled",
            "layer is refused there (see `?scaleFeatures` and `?fitPLSDA`).",
            "Scaling twice is refused."
        )
    )
}

verbNameForStep <- function(step) {
    switch(
        step,
        drift = "correctDrift",
        batch = "correctBatch",
        normalization = "normalizeSamples",
        transformation = "transformValues",
        imputation = "imputeMissing",
        scaling = "scaleFeatures"
    )
}

qcNoneProse <- function(entry) {
    if (identical(entry$id, "eigenMS")) {
        return(paste(
            "requires no pooled QCs (runs without them; unlabeled pooled QCs",
            "and blanks are excluded from fitting and copied unchanged)"
        ))
    }
    if (identical(entry$id, "ccmn")) {
        return(paste(
            "requires no pooled QCs (runs without them; unlabeled pooled QCs",
            "are excluded from fitting, then projected onto the learned",
            "standard factors)"
        ))
    }
    paste(
        "requires no pooled QCs (runs without them; when pooled QCs are",
        "present, methods that fit on all active samples still include",
        "them)"
    )
}

## Human-readable 4-tier pooled-QC classification derived directly from the
## registry helper `.methodQCRequirement()`.
qcRequirementLine <- function(entry) {
    tier <- MastroLab:::.methodQCRequirement(entry)
    desc <- switch(
        tier,
        none = qcNoneProse(entry),
        optional = if (identical(entry$step, "transformation")) {
            paste(
                "runs without pooled QCs (fits on pooled QCs when >= 3 are",
                "active, otherwise on study samples)"
            )
        } else {
            paste(
                "runs without pooled QCs by default (`reference = \"all\"`),",
                "or uses pooled QCs when `reference = \"pooledQC\"` is passed"
            )
        },
        qcOrStudy = if (identical(entry$step, "batch")) {
            paste(
                "uses pooled QCs by default (`fitOn = \"pooledQC\"`), or",
                "supports `fitOn = \"reference\"` or `fitOn = \"study\"`",
                "without QCs"
            )
        } else {
            paste(
                "uses pooled QCs by default (`fitOn = \"pooledQC\"`), or",
                "study samples (`fitOn = \"study\"`) on QC-free runs with",
                "expected loss computed from the run order"
            )
        },
        required = paste(
            "pooled QCs, or repeated reference injections supplied",
            "via `qcSamples`"
        )
    )
    sprintf("- **QC samples:** `%s`: %s", tier, desc)
}

## What each step verb checks about pooled QCs before the method runs (registry
## field `minPooledQC`, counted per batch for the `pooledQCPerBatch` need and
## over the whole run for `pooledQC`), for methods that need pooled QCs;
## NULL otherwise. The method's own per-batch need, where it differs, is in
## the method's prose.
pooledQCLine <- function(entry) {
    need <- intersect(c("pooledQCPerBatch", "pooledQC"), entry$requires)
    if (length(need) == 0L) {
        return(NULL)
    }
    scope <- if (identical(need[1L], "pooledQCPerBatch")) {
        "in every batch"
    } else {
        "in the whole run"
    }
    tier <- MastroLab:::.methodQCRequirement(entry)
    qual <- if (identical(tier, "qcOrStudy")) {
        paste(
            " (under default `fitOn = \"pooledQC\"`; not required when",
            "`fitOn` uses non-QC samples)"
        )
    } else {
        ""
    }
    sprintf(
        "- **Pooled QCs checked before the run:** at least `%d` %s%s",
        MastroLab:::.minPooledQC(entry), scope, qual
    )
}

## Whether a log layer must record its base (`layers(x)$logBase`) for the
## method's log-scale form (registry field `logFormBase`), for methods whose
## log-scale worker is given the base; NULL otherwise.
logBaseLine <- function(entry) {
    logWorker <- if (MastroLab:::.usesLogForm(entry, "log")) {
        entry$logForm
    } else if (identical(entry$scale, "log")) {
        entry$worker
    }
    takesBase <- is.function(logWorker) &&
        "logBase" %in% names(formals(logWorker))
    if (!takesBase) {
        return(NULL)
    }
    if (MastroLab:::.isBaseFreeLogForm(entry)) {
        return(paste(
            "- **Log base of a log layer:** not needed; the log-scale form",
            "gives the same values in every base (only diagnostics need",
            "the base, and are skipped when `layers(x)$logBase` is `NA`)"
        ))
    }
    paste(
        "- **Log base of a log layer:** must be recorded",
        "(`layers(x)$logBase`); the log-scale form's values depend on it"
    )
}

formatAuthorShort <- function(au) {
    fmtOne <- function(p) {
        fam <- paste(p$family, collapse = " ")
        giv <- paste(p$given, collapse = " ")
        if (!nzchar(giv)) {
            return(fam)
        }
        partMatch <- regexpr(
            "\\s+(De|Van|Von|Di|Da|Del|La|Le)$", giv, perl = TRUE
        )
        if (partMatch > 0L) {
            particle <- trimws(regmatches(giv, partMatch))
            giv <- trimws(substr(giv, 1L, partMatch - 1L))
            fam <- paste(particle, fam)
        }
        if (!nzchar(giv)) {
            return(fam)
        }
        words <- strsplit(giv, "[[:space:].-]+")[[1L]]
        words <- words[nzchar(words)]
        inits <- paste(substr(words, 1L, 1L), collapse = "")
        paste(fam, inits)
    }
    n <- length(au)
    if (n == 0L) {
        return("")
    }
    if (n == 1L) {
        return(fmtOne(au[[1L]]))
    }
    if (n == 2L) {
        return(paste(fmtOne(au[[1L]]), fmtOne(au[[2L]]), sep = " & "))
    }
    if (n == 3L) {
        return(sprintf(
            "%s, %s & %s", fmtOne(au[[1L]]), fmtOne(au[[2L]]), fmtOne(au[[3L]])
        ))
    }
    hasGiven <- vapply(au, function(p) length(p$given) > 0L, logical(1L))
    firstIdx <- if (any(hasGiven)) which(hasGiven)[1L] else 1L
    paste(fmtOne(au[[firstIdx]]), "et al.")
}

formatVenuePart <- function(bib) {
    venue <- if (!is.null(bib$journal)) {
        sprintf("*%s*", as.character(bib$journal)[1L])
    } else if (!is.null(bib$howpublished)) {
        as.character(bib$howpublished)[1L]
    } else {
        ""
    }
    vol <- if (!is.null(bib$volume)) as.character(bib$volume)[1L] else ""
    num <- if (!is.null(bib$number)) {
        sub("^suppl_([0-9]+)$", "Suppl \\1", as.character(bib$number)[1L],
            ignore.case = TRUE)
    } else {
        ""
    }
    pgs <- if (!is.null(bib$pages)) {
        p <- gsub("--", "-", as.character(bib$pages)[1L], fixed = TRUE)
        sub("^([^-]+)-\\1$", "\\1", p, perl = TRUE)
    } else {
        ""
    }
    loc <- if (nzchar(vol) && nzchar(num)) sprintf("%s(%s)", vol, num) else vol
    if (nzchar(pgs)) {
        loc <- if (nzchar(loc)) paste0(loc, ":", pgs) else pgs
    }
    trimws(paste(venue, loc))
}

formatReferenceEntry <- function(doiRaw, prefix = NULL) {
    doiClean <- sub("^doi:", "", trimws(as.character(doiRaw)))
    doiKey <- tolower(doiClean)
    bib <- MastroLab:::.citationCatalog[[doiKey]]
    if (is.null(bib)) {
        stop("DOI not found in .citationCatalog: ", doiClean, call. = FALSE)
    }
    auTxt <- formatAuthorShort(bib$author)
    yrTxt <- if (identical(doiKey, "10.32614/cran.package.imputelcmd")) {
        "2022"
    } else {
        as.character(bib$year)[1L]
    }
    titleTxt <- sub("[.]+$", "", as.character(bib$title)[1L])
    titleTxt <- gsub("\\bbioconductor\\b", "Bioconductor", titleTxt)
    venuePart <- formatVenuePart(bib)
    doiOut <- if (!is.null(bib$doi)) as.character(bib$doi)[1L] else doiKey
    doiLink <- sprintf("[doi:%s](https://doi.org/%s)", doiOut, doiOut)
    core <- if (nzchar(venuePart)) {
        sprintf("%s (%s). %s. %s. %s", auTxt, yrTxt, titleTxt, venuePart,
                doiLink)
    } else {
        sprintf("%s (%s). %s. %s", auTxt, yrTxt, titleTxt, doiLink)
    }
    if (!is.null(prefix)) sprintf("- %s: %s", prefix, core) else
        sprintf("- %s", core)
}

formatReferencesSection <- function(entry, prose) {
    primDoi <- sub("^doi:", "", trimws(as.character(entry$citation)))
    extra <- setdiff(tolower(prose$references), tolower(primDoi))
    c(
        formatReferenceEntry(primDoi, prefix = "Primary citation"),
        vapply(extra, formatReferenceEntry, character(1L), USE.NAMES = FALSE)
    )
}

formatCardLabelNote <- function(entry) {
    if (!isTRUE(entry$usesLabels)) {
        return("label-free by default (`usesLabels = FALSE`).")
    }
    if (identical(entry$step, "batch")) {
        return(paste(
            "uses group labels (`usesLabels = TRUE`), label-aware method",
            "(marked non-suggestable; `assessBatch()` shows numbers only)."
        ))
    }
    "uses group labels (`usesLabels = TRUE`); excluded from rankings."
}

formatCardAssumptionMsg <- function(entry) {
    if (identical(entry$step, "drift") &&
            !entry$id %in% c("none", "linear")) {
        return(paste(
            "resolved fitting samples include study samples from two",
            "or more groups (curve fitting on study samples across",
            "groups is refused), or a numerical assumption check failed."
        ))
    }
    if (identical(entry$step, "drift") && identical(entry$id, "linear")) {
        return(paste(
            "resolved fitting samples include study samples from two",
            "or more groups whose run order is severely confounded",
            "with group, or a numerical assumption check failed."
        ))
    }
    paste(
        "a numerical assumption check failed (e.g. zero variance,",
        "non-positive values, or empty subset)."
    )
}

fitOnProse <- function(entry) {
    if (identical(entry$id, "eigenMS")) {
        return(paste(
            "`all` (active non-blank samples with non-missing `group`",
            "labels; unlabeled pooled QCs and blanks are excluded)"
        ))
    }
    if (identical(entry$id, "ccmn")) {
        return(paste(
            "`all` (reference samples with non-missing `group` labels;",
            "unlabeled pooled QCs and blanks are excluded from fitting)"
        ))
    }
    sprintf("`%s`", entry$fitOn)
}

formatCardAssumptionLine <- function(entry) {
    isNoneImp <- identical(entry$step, "imputation") &&
        identical(entry$id, "none")
    isRobustScale <- identical(entry$step, "scaling") &&
        identical(entry$id, "robust")
    txt <- if (isNoneImp) {
        "Leaves missing entries unimputed for downstream models."
    } else if (isRobustScale) {
        "Centers by median and scales by MAD to resist outliers."
    } else {
        entry$assumptions
    }
    sprintf("- **Core assumption:** %s", txt)
}

formatCardRequirements <- function(entry) {
    if (length(entry$requires) == 0L) {
        return("feature matrix only (no special sample or feature metadata)")
    }
    if (identical(entry$step, "transformation") &&
            identical(entry$id, "alr")) {
        return(paste(
            "`internalStandards` (default `referenceIS`), or a named",
            "`referenceFeature`"
        ))
    }
    if (identical(entry$step, "normalization") &&
            identical(entry$id, "measuredFactor")) {
        return(paste(
            "`measuredFactor` column in `colData(x)` (or a named",
            "`factorColumn` / `factorFeature`)"
        ))
    }
    tokens <- paste0("`", entry$requires, "`")
    if (identical(MastroLab:::.methodQCRequirement(entry), "qcOrStudy")) {
        tokens[entry$requires == "pooledQCPerBatch"] <- paste(
            "`pooledQCPerBatch` (default `fitOn = \"pooledQC\"` only)"
        )
    }
    paste(tokens, collapse = ", ")
}

formatCardPackageText <- function(entry, prose) {
    if (!is.null(prose$optionalPackage)) {
        return(prose$optionalPackage)
    }
    if (length(entry$package) > 0L) {
        return(paste0("`", entry$package, "` (`Suggests`)", collapse = ", "))
    }
    "none beyond `MastroLab` `Imports`"
}

formatCardMissingNote <- function(entry, prose) {
    if (!is.null(prose$missingValues)) {
        return(prose$missingValues)
    }
    if (identical(entry$step, "imputation")) {
        if (identical(entry$id, "none")) {
            return("leaves `NA` entries unimputed.")
        }
        return(paste(
            "imputes missing entries directly (cells marked",
            "`\"aboveLOQ\"` in `valueStatus(x)` are left empty)."
        ))
    }
    if (isTRUE(entry$allowsNA)) {
        return("accepted without prior imputation.")
    }
    "requires a complete matrix (`allowsNA = FALSE`); impute first."
}

formatCardWarningBullets <- function(entry, prose) {
    backendBullet <- if (!is.null(prose$optionalBackend)) {
        paste("- `mastro_error_backend`:", prose$optionalBackend)
    } else if (length(entry$package) > 0L) {
        sprintf(
            paste(
                "- `mastro_error_backend`: optional package `%s` is missing;",
                "install with `BiocManager::install(\"%s\")`."
            ),
            entry$package[1L], entry$package[1L]
        )
    } else {
        character()
    }
    warnBullet <- paste(
        "- `mastro_warning_assumption` / `mastro_warning_requirement` /",
        "`mastro_warning_order`: actionable diagnostic warning recorded in",
        "`provenance(x)`."
    )
    c(backendBullet, warnBullet)
}

formatCardLines <- function(entry, prose) {
    reqs <- formatCardRequirements(entry)
    pkgTxt <- formatCardPackageText(entry, prose)
    vName <- verbNameForStep(entry$step)
    naNote <- formatCardMissingNote(entry, prose)
    placeTxt <- if (!is.null(prose$pipeline)) {
        prose$pipeline
    } else {
        pipelinePositionProse(entry)
    }
    lblNote <- formatCardLabelNote(entry)
    modeSuffix <- if (isTRUE(entry$perIonMode) && entry$minFeatures > 1L) {
        " per ion mode"
    } else {
        ""
    }
    ## The phrase methodsText() writes for this method (default settings,
    ## no seed), so the card and the methods text cannot disagree.
    phrase <- MastroLab:::.methodReportPhrase(entry$step, entry$id)$phrase
    reportSentence <- sprintf(
        paste(
            "> Data were processed at the %s stage with %s, using",
            "`%s(..., method = \"%s\")` in MastroLab."
        ),
        entry$step, phrase, vName, entry$id
    )

    c(
        sprintf("# %s (\"%s\", %s)", entry$label, entry$id, entry$step),
        "",
        "## In one sentence", "", prose$oneSentence, "",
        "## When to use it, and when not", "", prose$whenToUse, "",
        "## How it works", "", prose$howItWorks, "",
        "## Assumptions", "",
        formatCardAssumptionLine(entry),
        sprintf("- **Missing values:** %s", naNote),
        sprintf("- **Biological group labels:** %s", lblNote), "",
        "## What your data need", "",
        sprintf("- **Step verb:** `%s(x, method = \"%s\")`", vName, entry$id),
        sprintf("- **Accepted input scale:** `%s`", entry$scale),
        sprintf(
            "- **Learns parameters from (`fitOn`):** %s",
            fitOnProse(entry)
        ),
        qcRequirementLine(entry),
        sprintf("- **Metadata requirements:** %s", reqs),
        sprintf(
            "- **Minimum active size:** %d feature(s)%s, %d sample(s)",
            entry$minFeatures, modeSuffix, entry$minSamples
        ),
        pooledQCLine(entry),
        logBaseLine(entry),
        sprintf(
            "- **Computed separately per ion mode:** `%s`",
            entry$perIonMode
        ),
        sprintf("- **Complexity tier:** %d (0-5)", entry$complexity),
        sprintf("- **Optional backend package:** %s", pkgTxt), "",
        "## Where it goes in a pipeline", "",
        placeTxt, "",
        "## Internal standards", "", isModeProse(entry$isMode), "",
        "## Evidence", "",
        sprintf(
            "- **Grade:** `%s` (last reviewed `%s`)",
            entry$evidence$grade,
            entry$evidence$reviewed
        ),
        sprintf("- **Summary:** %s", prose$evidenceNote), "",
        "## Messages you may see", "",
        paste(
            "- `mastro_error_order`: input layer scale or step sequence",
            "violates method rules; pass `from` or inspect `layers(x)`."
        ),
        paste(
            "- `mastro_error_requirement`: required QCs, batches, standards,",
            "or metadata columns are absent; run `checkData(x)`."
        ),
        paste("- `mastro_error_assumption`:", formatCardAssumptionMsg(entry)),
        formatCardWarningBullets(entry, prose), "",
        "## How to report it", "", reportSentence, "",
        "## References", "",
        formatReferencesSection(entry, prose)
    )
}

proseCat <- loadProseCatalog()
entries <- MastroLab:::.registryEntries()
for (entry in entries) {
    key <- paste(entry$step, entry$id, sep = ":")
    prose <- proseCat[[key]]
    if (is.null(prose)) {
        stop("Missing curated prose for ", key, call. = FALSE)
    }
    outPath <- file.path("inst", "methods", entry$card)
    dir.create(dirname(outPath), recursive = TRUE, showWarnings = FALSE)
    writeLines(formatCardLines(entry, prose), outPath, useBytes = TRUE)
}
cat("Generated", length(entries), "method cards under inst/methods/.\n")
