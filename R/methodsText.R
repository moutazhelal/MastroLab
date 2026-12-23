#' @include saveFigure.R
#' @include citations.R
NULL

## Provenance-backed Methods-section generator and BibTeX bibliography
## exporter (`methodsText`). Every statement is read from the provenance log,
## the layer lineage, the stored results or the method registry: nothing is
## written that the record does not hold.

.doiOnlyNote <- paste(
    "Reference details not verified: complete this entry from the DOI",
    "before use."
)

.normalizeDoi <- function(doiRaw) {
    doi <- trimws(as.character(doiRaw))
    doi <- sub("^https?://(dx[.])?doi[.]org/", "", doi, ignore.case = TRUE)
    tolower(sub("^doi:[[:space:]]*", "", doi, ignore.case = TRUE))
}

## Entry for a DOI that has no verified record in `.citationCatalog`: only
## what is known to be true (the DOI and its resolver URL), with a note that
## the reference must be completed. No author, year or title is made up.
.doiOnlyBibentry <- function(doi) {
    utils::bibentry(
        bibtype = "Misc",
        key = paste0("doi_", gsub("[^a-z0-9]+", "_", doi)),
        doi = doi, url = sprintf("https://doi.org/%s", doi),
        note = .doiOnlyNote
    )
}

.isDoiOnlyBib <- function(bib) {
    identical(as.character(bib$note), .doiOnlyNote)
}

## Full catalog record for a DOI (`R/citations.R`, Crossref records), or
## the DOI-only entry.
.doiToBibentry <- function(doiRaw) {
    if (inherits(doiRaw, "bibentry")) {
        return(doiRaw)
    }
    doi <- .normalizeDoi(doiRaw)
    if (length(doi) != 1L || !nzchar(doi) || identical(doi, "none")) {
        return(NULL)
    }
    hit <- .citationCatalog[[doi]]
    if (!is.null(hit)) {
        return(hit)
    }
    .doiOnlyBibentry(doi)
}

.doisToBibs <- function(dois) {
    Filter(Negate(is.null), lapply(dois, .doiToBibentry))
}

## MastroLab versions recorded in the provenance log, oldest first.
.recordedVersions <- function(provList) {
    vers <- unique(unlist(lapply(provList, function(e) {
        as.character(e$packageVersion)
    })))
    vers <- vers[!is.na(vers) & nzchar(vers)]
    if (length(vers) == 0L) {
        return(character())
    }
    vers[order(numeric_version(vers))]
}

.formatVersionRange <- function(vers) {
    if (length(vers) == 0L) {
        return("an unrecorded version of MastroLab")
    }
    if (length(vers) == 1L) {
        return(sprintf("MastroLab %s", vers))
    }
    sprintf(
        "MastroLab %s to %s (steps ran under different versions)",
        vers[1L], vers[length(vers)]
    )
}

.makeSoftwareBib <- function(vers) {
    verTxt <- if (length(vers) == 0L) {
        "version not recorded"
    } else {
        paste(vers, collapse = ", ")
    }
    args <- list(
        bibtype = "Manual", key = "MastroLab",
        author = utils::person("Moutaz", "Helal"),
        title = paste(
            "MastroLab: Quality Control, Processing and Statistics",
            "for Metabolomics"
        ),
        note = sprintf("R package version %s", verTxt),
        url = "https://github.com/moutazhelal/MastroLab"
    )
    pkgDate <- utils::packageDate("MastroLab")
    if (!is.na(pkgDate)) {
        args$year <- format(pkgDate, "%Y")
    }
    do.call(utils::bibentry, args)
}

.formatParamValue <- function(val) {
    if (is.character(val)) {
        return(.formatExamples(val))
    }
    if (is.numeric(val)) {
        val <- format(val, digits = 6L, trim = TRUE)
    }
    paste(as.character(val), collapse = ", ")
}

## "name = value" for every recorded setting that is a non-empty atomic
## vector; settings in `skip` and empty or non-atomic ones are left out.
.formatParams <- function(params, skip = character()) {
    keep <- Filter(function(nm) {
        v <- params[[nm]]
        !nm %in% skip && is.atomic(v) && length(v) > 0L && !anyNA(v)
    }, names(params))
    if (length(keep) == 0L) {
        return("")
    }
    paste(
        sprintf(
            "%s = %s", keep,
            vapply(params[keep], .formatParamValue, character(1))
        ),
        collapse = ", "
    )
}

.registrySpec <- function(step, method) {
    key <- paste(step, method, sep = ":")
    if (!exists(key, envir = .registry, inherits = FALSE)) {
        return(NULL)
    }
    get(key, envir = .registry, inherits = FALSE)
}

## Plain-prose description of how `.applyStep()` and `.syncInternalStandards()`
## handle `altExp(x, "internal_standards")` for each registry `isMode` value.
.isModeReportLabels <- c(
    apply = "same method applied to internal standards",
    sameFactors = "same per-sample factors applied to internal standards",
    source = "internal standards used as reference and left unchanged",
    skip = "internal standards left unchanged",
    none = "analytes and internal standards left unchanged"
)

.isModeReportText <- function(isMode) {
    if (length(isMode) != 1L || !nzchar(isMode)) {
        return("")
    }
    txt <- .isModeReportLabels[isMode]
    if (length(txt) == 1L && !is.na(txt)) unname(txt) else ""
}

## Leading words that keep an initial capital mid-sentence: acronyms,
## mixed-case method names, eponymous names and the RUV method title.
.keepLeadCapPattern <- paste0(
    "^(?:[A-Z]{2}|[A-Z][a-z]+[A-Z]|Bayesian\\b|Pareto\\b|",
    "Remove Unwanted Variation\\b)"
)

## Formats a registry method label for mid-sentence prose: lifts any
## parenthetical tag out so the phrase holds a single bracket group, and
## lowercases non-name initial capitals.
.formatReportLabel <- function(label) {
    tag <- ""
    text <- trimws(as.character(label))
    if (grepl("\\([^()]+\\)$", text)) {
        tag <- sub("^.+?\\s*\\(([^()]+)\\)$", "\\1", text)
        text <- sub("\\s*\\([^()]+\\)$", "", text)
    } else if (grepl("\\s+\\([^()]+\\)\\s+", text)) {
        tag <- sub("^.+?\\s+\\(([^()]+)\\)\\s+.+$", "\\1", text)
        text <- sub("\\s+\\([^()]+\\)\\s+", " ", text)
    }
    text <- gsub("\\bk-Nearest Neighbors\\b", "k-nearest neighbors", text)
    if (grepl("^[A-Z]", text) && !grepl(.keepLeadCapPattern, text)) {
        text <- paste0(
            tolower(substr(text, 1L, 1L)), substr(text, 2L, nchar(text))
        )
    }
    list(text = text, tag = tag)
}

## The one phrase that reports a registered method: its label, the step and
## method id, the settings that were used, the seed, how internal standards
## were handled, and the DOI. `methodsText()` uses it for every pretreatment
## step; the method cards' "How to report it" section calls it with the
## method's defaults so that both always say the same thing.
.methodReportPhrase <- function(
    step, method, parameters = list(), seed = NA_integer_, hasIS = TRUE
) {
    spec <- .registrySpec(step, method)
    rawLabel <- if (is.null(spec)) method else spec$label
    lbl <- .formatReportLabel(rawLabel)
    bits <- character()
    if (nzchar(lbl$tag)) {
        bits <- c(bits, lbl$tag)
    }
    bits <- c(bits, sprintf("%s = \"%s\"", step, method))
    parTxt <- .formatParams(parameters, skip = "method")
    if (nzchar(parTxt)) {
        bits <- c(bits, parTxt)
    }
    if (length(seed) == 1L && !is.na(seed)) {
        bits <- c(bits, sprintf("seed = %d", as.integer(seed)))
    }
    isTxt <- if (isTRUE(hasIS) && !is.null(spec)) {
        .isModeReportText(spec$isMode)
    } else {
        ""
    }
    if (nzchar(isTxt)) {
        bits <- c(bits, isTxt)
    }
    dois <- character()
    if (!is.null(spec) && !identical(spec$citation, "none")) {
        dois <- .normalizeDoi(spec$citation)
    }
    citTxt <- if (length(dois) > 0L) {
        paste0("; ", paste0("doi:", dois, collapse = "; "))
    } else {
        ""
    }
    list(
        phrase = sprintf(
            "%s (%s%s)", lbl$text, paste(bits, collapse = ", "), citTxt
        ),
        dois = dois
    )
}

.describeVersions <- function(provList) {
    vers <- .recordedVersions(provList)
    sprintf(
        paste(
            "were processed and analyzed with %s, as recorded in the",
            "provenance log; this text was generated with MastroLab %s in",
            "R %s."
        ),
        .formatVersionRange(vers),
        as.character(utils::packageVersion("MastroLab")),
        paste0(R.version$major, ".", R.version$minor)
    )
}

.describeCohort <- function(x, provList) {
    cd <- SummarizedExperiment::colData(x)
    roleTxt <- if ("sampleType" %in% colnames(cd)) {
        tb <- table(as.character(cd$sampleType))
        paste(sprintf("%d %s", as.integer(tb), names(tb)), collapse = ", ")
    } else {
        sprintf("%d samples", ncol(x))
    }
    sprintf(
        "Metabolomics data (%d features across %d injections: %s) %s",
        nrow(x), ncol(x), roleTxt, .describeVersions(provList)
    )
}

.qcMetricDois <- c("10.1007/s11306-018-1367-3", "10.1007/s11306-022-01926-3")

## What each rule of `qcMetrics()` needs from the design, as its stored
## result counts it (`roleCounts`, the internal-standard table): which count,
## how many (the QC rules and the dilution correlation need 3 observed
## injections, the outlier check 6 study samples; `.featureQCRules()`,
## `.calcRowRSD()`, `.calcDilutionCor()`, `.addSampleOutlier()`), and the
## reason given when there are none or too few.
.qcRuleNeeds <- data.frame(
    rule = c(
        "qcRSD", "dRatio", "qcDetection", "studyDetection", "blankRatio",
        "dilutionCor", "sampleDetection", "sampleOutlier", "sampleIS"
    ),
    threshold = c(
        "maxRSD", "maxDRatio", "minQCDetection", "minStudyDetection",
        "maxBlankRatio", "minDilutionCor", "minSampleDetection",
        "outlierAlpha", "maxISDeviation"
    ),
    count = c(
        "pooledQC", "pooledQC", "pooledQC", "study", "blank", "dilutionQC",
        "none", "study", "internalStandards"
    ),
    need = c(3L, 3L, 3L, 1L, 1L, 3L, 0L, 6L, 1L),
    absent = c(
        rep("no pooled QCs", 3L), "no study samples", "no blanks",
        "no dilution QCs", "", "no study samples", "no internal standards"
    ),
    few = c(
        rep("fewer than 3 pooled QCs", 3L), "", "",
        "fewer than 3 dilution QCs", "", "fewer than 6 study samples", ""
    ),
    stringsAsFactors = FALSE
)

## The design counts of a stored `qcMetrics()` summary.
.qcDesignCounts <- function(s) {
    rc <- s$roleCounts
    c(
        pooledQC = sum(rc["pooledQC"]),
        study = sum(rc["study"]),
        blank = sum(rc[c("processBlank", "solventBlank")]),
        dilutionQC = sum(rc["dilutionQC"]),
        internalStandards = nrow(s$internalStandards),
        none = 0
    )
}

## Whether stored metric column `stat` of `tbl` holds a value for at least
## one feature or sample. TRUE when the column is unknown: nothing then
## shows that the rule did not run.
.qcMetricHasValue <- function(stat, tbl) {
    if (length(stat) != 1L || is.na(stat) || !stat %in% colnames(tbl)) {
        return(TRUE)
    }
    any(!is.na(tbl[[stat]]))
}

.qcRuleReason <- function(n, need, absent, few) {
    if (!is.na(n) && n == 0 && nzchar(absent)) {
        return(absent)
    }
    if (!is.na(n) && n < need && nzchar(few)) {
        return(few)
    }
    "no value could be computed"
}

## The rules of the stored `qcMetrics()` result that could not run, named by
## their threshold and valued by the reason. A rule ran when its metric (the
## column the stored rule summary names) holds a value for at least one
## feature or sample and the design has what the rule needs: with 1 or 2
## pooled QCs `qcDetectionRate` is filled but `minQCDetection` is not
## applied. Empty when the stored result does not say.
.qcRulesNotRun <- function(x) {
    s <- S4Vectors::metadata(x)$mastroRecord$results$qcMetrics$value
    if (is.null(s)) {
        return(character())
    }
    fs <- s$featureSummary
    ss <- s$sampleSummary
    stat <- stats::setNames(c(fs$statistic, ss$statistic), c(fs$rule, ss$rule))
    counts <- .qcDesignCounts(s)
    out <- character()
    for (k in seq_len(nrow(.qcRuleNeeds))) {
        r <- .qcRuleNeeds[k, ]
        tbl <- if (r$rule %in% fs$rule) {
            SummarizedExperiment::rowData(x)
        } else {
            SummarizedExperiment::colData(x)
        }
        n <- counts[[r$count]]
        if (.qcMetricHasValue(stat[r$rule], tbl) && !isTRUE(n < r$need)) {
            next
        }
        out[r$threshold] <- .qcRuleReason(n, r$need, r$absent, r$few)
    }
    out
}

.andList <- function(items) {
    n <- length(items)
    if (n < 2L) {
        return(paste(items, collapse = ""))
    }
    paste(paste(items[-n], collapse = ", "), items[n], sep = " and ")
}

## "the rules for maxRSD, maxDRatio and minQCDetection (no pooled QCs) and
## maxISDeviation (no internal standards) were not applied"; the thresholds
## are grouped by reason.
.describeNotRun <- function(notRun) {
    reasons <- unique(unname(notRun))
    groups <- vapply(reasons, function(r) {
        sprintf("%s (%s)", .andList(names(notRun)[notRun == r]), r)
    }, character(1))
    one <- length(notRun) == 1L
    sprintf(
        "the %s for %s %s not applied", if (one) "rule" else "rules",
        .andList(groups), if (one) "was" else "were"
    )
}

## One `qcMetrics()` call: the thresholds of the rules that ran, the rules
## that did not and why (`notRun`, from `.qcRulesNotRun()`; only the call
## whose result is stored can be checked), and the flagged counts.
.describeQCEntry <- function(e, notRun = character()) {
    thr <- .formatParams(e$parameters, skip = names(notRun))
    rulesTxt <- if (nzchar(thr)) {
        paste(" with the flagging thresholds", thr)
    } else if (length(notRun) == 0L) {
        " with the flagging thresholds (none recorded)"
    } else {
        ""
    }
    if (length(notRun) > 0L) {
        rulesTxt <- paste0(rulesTxt, "; ", .describeNotRun(notRun))
    }
    sprintf(
        paste(
            "Quality-control metrics were computed (`qcMetrics()`; metric",
            "definitions: %s)%s; %d feature(s) and %d sample(s) were",
            "flagged."
        ),
        paste0("doi:", .qcMetricDois, collapse = "; "), rulesTxt,
        as.integer(e$diagnostics$nFeaturesFlagged),
        as.integer(e$diagnostics$nSamplesFlagged)
    )
}

## Which gaps the stored `qcMetrics()` result counted as detected
## (`detectedStates`, kept with the result, not with the thresholds), stated
## only when the labels differ, as a set, from the default; nothing when
## they are the default or when nothing was stored.
.describeDetectedStates <- function(x) {
    states <- .storedDetectedStates(x)
    if (setequal(states, .defaultDetectedStates)) {
        return(character())
    }
    if (length(states) == 0L) {
        return(paste(
            "Detection rates counted a value as detected only when it was",
            "above zero; no missing value was counted, whatever its",
            "recorded state (`detectedStates = character()`)."
        ))
    }
    words <- c(
        belowLOD = "below the limit of detection",
        belowLOQ = "below the lower limit of quantification",
        aboveLOQ = "above the upper limit of quantification"
    )[states]
    orList <- if (length(words) < 2L) {
        words
    } else {
        paste(
            paste(words[-length(words)], collapse = ", "),
            words[length(words)], sep = " or "
        )
    }
    sprintf(
        paste(
            "Detection rates counted a value as detected when it was above",
            "zero, or when it was missing and recorded as %s",
            "(`detectedStates = %s`)."
        ),
        orList, .statesCode(states)
    )
}

## A list of detection states as the R code that gives it, for example
## `"belowLOD"`, `c("belowLOD", "belowLOQ")` or `character()`.
.statesCode <- function(states) {
    if (length(states) == 0L) {
        return("character()")
    }
    paste(deparse(unname(states)), collapse = "")
}

## One filtering call: what it was asked to apply (recorded settings), how
## many features or samples it excluded, manual exclusions and keeps, and
## how many stayed active.
.describeFilterEntry <- function(e) {
    isFeat <- identical(e$verb, "filterFeatures")
    unit <- if (isFeat) "feature(s)" else "sample(s)"
    p <- e$parameters
    d <- e$diagnostics
    rules <- .formatParams(p, skip = c("exclude", "keep", "detectedStates"))
    ## Recorded only when the filter recomputed with labels other than the
    ## default (`.recordableStates()`); then stated as R code.
    if (!is.null(p$detectedStates)) {
        rules <- paste0(
            rules, if (nzchar(rules)) ", " else "",
            "detectedStates = ", .statesCode(p$detectedStates)
        )
    }
    manual <- character()
    if (length(p$exclude) > 0L) {
        manual <- c(manual, sprintf(
            "manually excluded %d %s: %s", length(p$exclude), unit,
            .formatExamples(p$exclude)
        ))
    }
    if (length(p$keep) > 0L) {
        manual <- c(manual, sprintf(
            "manually kept %d %s: %s", length(p$keep), unit,
            .formatExamples(p$keep)
        ))
    }
    nActive <- if (isFeat) d$activeFeatures else d$activeSamples
    sprintf(
        paste(
            "`%s()` (%s%s) excluded %d %s without deleting them, leaving %d",
            "active."
        ),
        e$verb, if (nzchar(rules)) rules else "no settings recorded",
        if (length(manual) > 0L) {
            paste0("; ", paste(manual, collapse = "; "))
        } else {
            ""
        },
        length(d$newlyExcluded), unit, as.integer(nActive)
    )
}

## Features chosen with the group labels (the modified 80% rule of a filter,
## `.labelUsingFilters()`): exclusions hold for every layer, so every test
## and model on the object is label-using, whichever layer it used.
.describeLabelFilters <- function(x) {
    filters <- .labelUsingFilters(x)
    if (length(filters) == 0L) {
        return(character())
    }
    sprintf(
        paste(
            "Note: the features were chosen with the biological group labels",
            "(%s; modified 80%% rule), so every test and model on this object",
            "is flagged as label-using and its p-values may be",
            "anti-conservative."
        ),
        paste(filters, collapse = "; ")
    )
}

.formatSourceHistoryPart <- function(modeNm, hist) {
    lin <- as.character(hist$lineage)
    nonImp <- lin[!startsWith(lin, "import:")]
    if (length(nonImp) == 0L) {
        return(NULL)
    }
    sprintf("%s-mode: %s", modeNm, paste(nonImp, collapse = " -> "))
}

.describeCombineIonModesEntry <- function(e) {
    nf <- e$diagnostics$nFeaturesByMode
    if (length(nf) == 0L) {
        return(character())
    }
    modeParts <- sprintf("%d %s-mode", as.integer(nf), names(nf))
    stage <- if (identical(e$parameters$stage, "postPretreatment")) {
        "after per-mode preprocessing"
    } else {
        "before per-mode preprocessing"
    }
    baseTxt <- sprintf(
        paste(
            "Opposite-polarity data (%s features across %d shared samples)",
            "were combined %s (`combineIonModes()`, layer \"%s\")."
        ),
        .andList(modeParts),
        as.integer(e$diagnostics$nSharedSamples),
        stage,
        as.character(e$output)
    )
    hists <- e$diagnostics$sourceHistories
    isPost <- identical(e$parameters$stage, "postPretreatment")
    if (length(hists) == 0L || !isPost) {
        return(baseTxt)
    }
    hParts <- unlist(Map(.formatSourceHistoryPart, names(hists), hists))
    if (length(hParts) == 0L) {
        return(baseTxt)
    }
    sprintf(
        "%s Per-mode preprocessing prior to combining: %s.",
        baseTxt, paste(hParts, collapse = "; ")
    )
}

.describeCohortAndQC <- function(x, provList) {
    vers <- .recordedVersions(provList)
    parts <- .describeCohort(x, provList)
    bibs <- list(.makeSoftwareBib(vers))
    verbs <- vapply(provList, function(e) as.character(e$verb), "")
    for (e in provList[verbs == "combineIonModes"]) {
        parts <- c(parts, .describeCombineIonModesEntry(e))
    }
    ## Only the newest qcMetrics() call has its result stored in `x`, so only
    ## its sentence can say which rules did not run.
    qcIdx <- which(verbs == "qcMetrics")
    for (i in qcIdx) {
        newest <- i == max(qcIdx)
        notRun <- if (newest) .qcRulesNotRun(x) else character()
        parts <- c(parts, .describeQCEntry(provList[[i]], notRun))
        if (newest) {
            parts <- c(parts, .describeDetectedStates(x))
        }
        bibs <- c(bibs, .doisToBibs(.qcMetricDois))
    }
    isFilter <- verbs %in% c("filterFeatures", "filterSamples")
    for (e in provList[isFilter]) {
        parts <- c(parts, .describeFilterEntry(e))
    }
    if (any(isFilter)) {
        parts <- c(parts, sprintf(
            paste(
                "In the object as analyzed, %d/%d features and %d/%d",
                "samples are active."
            ),
            sum(.activeFeatures(x)), nrow(x), sum(.activeSamples(x)), ncol(x)
        ))
    }
    parts <- c(parts, .describeLabelFilters(x))
    list(text = paste(parts, collapse = " "), bibs = bibs)
}

.assessmentRankingDoi <- "10.1038/s41598-021-82017-6"

.assessmentMargin <- function(aObj, name, provList) {
    if (!is.null(aObj$margin)) {
        return(aObj$margin)
    }
    hits <- Filter(function(e) {
        identical(e$step, "assessment") && identical(e$output, name)
    }, provList)
    if (length(hits) == 0L) {
        return(NULL)
    }
    hits[[length(hits)]]$parameters$margin
}

## Why an assessment of drift corrections suggested nothing when too few
## pooled QCs could be held out, from the numbers the result stored
## (`tooFewHeldOutQCs`, `nEvaluatedQCs`, `minHeldOutQCs`; in a joint check,
## the count of the drift check that gated it).
.tooFewHeldOutReason <- function(diagnostics) {
    if (!isTRUE(diagnostics$tooFewHeldOutQCs)) {
        return("")
    }
    nEval <- diagnostics$driftCheck$diagnostics$nEvaluatedQCs
    if (is.null(nEval)) {
        nEval <- diagnostics$nEvaluatedQCs
    }
    minQC <- diagnostics$minHeldOutQCs
    sprintf(
        paste(
            ", because too few pooled QCs could be held out to compare them",
            "(%d held out; at least %d needed)"
        ),
        as.integer(nEval), as.integer(minQC)
    )
}

## Extracts plain-prose clause(s) from a stored error/exclusion reason for
## `$summary` and `methodsText()`, stripping ANSI codes, CLI glyphs (both
## Unicode `✖`/`ℹ` and ASCII `x `/`i ` bullets under `cli.unicode = FALSE`),
## help-hint bullets, internal layer names (`.pStep_N`), and sentence-ending
## periods while preserving decimal numbers (e.g. `0.75`).
.sanitizeMethodsReason <- function(txt) {
    if (length(txt) == 0L || is.na(txt[[1L]])) {
        return("")
    }
    raw <- gsub("\033\\[[0-9;]*[A-Za-z]", "", as.character(txt[[1L]]))
    raw <- gsub("\r\n?", "\n", raw)
    raw <- gsub("\\s*([\u2716\u2139\u2714\u2022])", "\r\\1", raw)
    raw <- gsub("\n[ \t]*([xvi!*] )", "\r\\1", raw)
    raw <- sub("^[ \t]*([xvi!*] )", "\r\\1", raw)
    segs <- trimws(unlist(strsplit(raw, "\r", fixed = TRUE)))
    segs <- segs[nzchar(segs)]
    xSegs <- segs[grepl("^(\u2716|x )", segs)]
    picked <- if (length(xSegs) > 0L) {
        sub("^(\u2716|x )\\s*", "", xSegs)
    } else {
        keep <- segs[!grepl("^([\u2139\u2714\u2022]|[vi!*] )", segs)]
        if (length(keep) > 0L) keep[[1L]] else ""
    }
    picked <- gsub("[\u2716\u2139\u2714\u2022]+", "", picked)
    picked <- gsub(
        "\\s*on\\s+layer\\s+[\"']\\.?pStep_\\d+[\"']", "", picked, perl = TRUE
    )
    picked <- gsub("\\.?pStep_\\d+", "", picked, perl = TRUE)
    picked <- trimws(gsub("\\s+", " ", picked))
    picked <- gsub("\\.\\s+", "; ", picked)
    picked <- sub("\\.\\s*$", "", picked)
    picked <- picked[nzchar(picked)]
    paste(picked, collapse = "; ")
}

.qcExcludedClause <- function(qcIds, shortBatches, qcCounts) {
    excl <- paste0("\"", qcIds, "\"", collapse = ", ")
    candWord <- if (length(qcIds) == 1L) "candidate" else "candidates"
    verb <- if (length(qcIds) == 1L) "was" else "were"
    hasCounts <- is.character(qcCounts) && length(qcCounts) == 1L &&
        nzchar(qcCounts)
    detail <- if (length(shortBatches) > 0L) {
        bWord <- if (length(shortBatches) == 1L) "batch" else "batches"
        bList <- paste0("\"", shortBatches, "\"", collapse = ", ")
        paste0(
            sprintf("too few pooled QCs in %s %s", bWord, bList),
            if (hasCounts) sprintf("; pooled QCs: %s", qcCounts)
        )
    } else if (hasCounts) {
        sprintf("too few pooled QCs; pooled QCs: %s", qcCounts)
    } else {
        "too few pooled QCs"
    }
    sprintf("drift %s %s %s excluded (%s)", candWord, excl, verb, detail)
}

.holdoutRefusedClause <- function(hoIds) {
    excl <- paste0("\"", hoIds, "\"", collapse = ", ")
    candWord <- if (length(hoIds) == 1L) "candidate" else "candidates"
    sprintf("drift %s %s could not be scored on held-out QCs", candWord, excl)
}

.otherDriftExcludedClause <- function(otherIds, reasons) {
    excl <- paste0("\"", otherIds, "\"", collapse = ", ")
    candWord <- if (length(otherIds) == 1L) "candidate" else "candidates"
    verb <- if (length(otherIds) == 1L) "was" else "were"
    rawR <- if (!is.null(names(reasons))) reasons[otherIds] else reasons
    clean <- unique(vapply(rawR, .sanitizeMethodsReason, character(1)))
    clean <- clean[nzchar(clean)]
    detail <- if (length(clean) > 0L) {
        paste(clean, collapse = "; ")
    } else {
        "excluded"
    }
    sprintf("drift %s %s %s excluded (%s)", candWord, excl, verb, detail)
}

## Why an unranked pipeline check could not compare drift corrections, from
## the stored `diagnostics$driftExclusion` record ("" when absent, as on
## full-QC grids). Contains no internal period so the surrounding sentence
## parses as one sentence.
.driftExclusionReason <- function(diagnostics, hasTooFew = FALSE) {
    de <- diagnostics$driftExclusion
    if (is.null(de) || length(de$excluded) == 0L) {
        return("")
    }
    qcIds <- if (!is.null(de$qcExcluded)) {
        de$qcExcluded
    } else if (length(de$shortBatches) > 0L) {
        de$excluded
    } else {
        character()
    }
    hoIds <- if (!is.null(de$holdoutRefused)) de$holdoutRefused else character()
    otherIds <- setdiff(de$excluded, c(qcIds, hoIds))
    parts <- c(
        if (length(qcIds) > 0L) {
            .qcExcludedClause(qcIds, de$shortBatches, de$qcCounts)
        },
        if (length(hoIds) > 0L) .holdoutRefusedClause(hoIds),
        if (length(otherIds) > 0L) {
            .otherDriftExcludedClause(otherIds, de$reasons)
        }
    )
    prefix <- if (isTRUE(hasTooFew)) ", and " else ", because "
    paste0(prefix, .andList(parts))
}

.describeDriftGatedPipelines <- function(aObj, lead, sgNote = "") {
    otherStages <- setdiff(
        as.character(aObj$diagnostics$variedStages), "drift"
    )
    unrankedClause <- if (length(otherStages) > 0L) {
        sprintf(
            "the remaining varied stage(s) (%s) were not ranked",
            paste(otherStages, collapse = ", ")
        )
    } else {
        "the candidates were not ranked overall"
    }
    list(
        text = paste0(
            sprintf(
                paste0(
                    "%s; pipelines were filtered by the drift check only ",
                    "(%d passing pipeline(s)), while %s and no single ",
                    "pipeline was suggested."
                ),
                lead, length(aObj$passingPipelines), unrankedClause
            ),
            sgNote
        ),
        ranked = FALSE
    )
}

.ungatedPipelineStages <- function(diagnostics) {
    varied <- as.character(diagnostics$variedStages)
    flagOf <- c(
        batch = "batchGated", normalization = "normalizationGated",
        transformation = "transformationGated", imputation = "imputationGated",
        scaling = "scalingGated"
    )
    ungated <- names(flagOf)[vapply(flagOf, function(f) {
        isFALSE(diagnostics[[f]])
    }, logical(1))]
    intersect(varied, ungated)
}

.describeGatedPipelines <- function(aObj, lead, sgNote = "") {
    otherStages <- .ungatedPipelineStages(aObj$diagnostics)
    unrankedClause <- if (length(otherStages) > 0L) {
        sprintf(
            "the remaining varied stage(s) (%s) were not ranked",
            paste(otherStages, collapse = ", ")
        )
    } else {
        "the candidates were not ranked overall"
    }
    filterClause <- if (isTRUE(aObj$diagnostics$stagedCriteria$applied)) {
        sprintf(
            paste(
                "pipelines were filtered in two stages (first the QC",
                "criterion, then the measured factor; %d passing pipeline(s))"
            ),
            length(aObj$passingPipelines)
        )
    } else {
        sprintf(
            paste(
                "pipelines were filtered by the assessment criteria",
                "(%d passing pipeline(s))"
            ),
            length(aObj$passingPipelines)
        )
    }
    list(
        text = paste0(
            sprintf(
                "%s; %s, while %s and no single pipeline was suggested.",
                lead, filterClause, unrankedClause
            ),
            sgNote
        ),
        ranked = FALSE
    )
}

.specificGravityAssessmentNote <- function(aObj) {
    if (!identical(aObj$diagnostics$specificGravityTransform, "SG - 1")) {
        return("")
    }
    paste(
        " The urinary specific-gravity benchmark used solute excess (`SG - 1`)",
        "rather than raw `SG`."
    )
}

## Sentence noting within-batch held-out QC RSD scoring when active.
.withinBatchAssessmentNote <- function(aObj) {
    if (isTRUE(aObj$diagnostics$withinBatchRSD)) {
        return(paste(
            " Held-out QC RSD was computed within-batch (`trainingQCRSD`",
            "remains run-wide across all batches); differences between",
            "batches (batch offsets) are not judged by this check and",
            "require `assessBatch()` or the `batch` stage of",
            "`assessPipelines()`."
        ))
    }
    if (identical(aObj$step, "pipelines") &&
            isTRUE(aObj$diagnostics$driftCheck$diagnostics$withinBatchRSD)) {
        return(paste(
            " The drift gate scored held-out QC RSD within-batch (while",
            "`heldOutRmsRSD` in the pipeline table remains run-wide);",
            "differences between batches (batch offsets) are not judged by",
            "the drift check and require `assessBatch()` or the `batch`",
            "stage of `assessPipelines()`."
        ))
    }
    ""
}

.imputationAssessmentNote <- function(aObj) {
    if (!identical(aObj$step, "imputation")) {
        return("")
    }
    mech <- aObj$diagnostics$mechanism
    notes <- character()
    belowCells <- mech$belowLimitCells
    if (!isTRUE(aObj$ranked) && .isScalarFinite(belowCells) &&
            belowCells > 0) {
        notes <- c(notes, sprintf(
            paste(
                "Ranking was withheld because %d active study cell(s) are",
                "recorded below a detection or quantification limit",
                "(\"belowLOD\" or \"belowLOQ\" in `valueStatus`)."
            ),
            as.integer(belowCells)
        ))
    }
    hasMasks <- isTRUE(aObj$diagnostics$nRepeats > 0L)
    if (hasMasks && isTRUE(mech$overallMissing > 0)) {
        notes <- c(notes, .analyteSpecificLodCaveat)
    }
    if (length(notes) == 0L) {
        return("")
    }
    paste0(" ", paste(notes, collapse = " "))
}

.assessmentModeSuffix <- function(mode) {
    if (!is.null(mode) && nzchar(mode)) sprintf(" (%s mode)", mode) else ""
}

.symmetryByGroupAssessmentNote <- function(aObj) {
    sbg <- if (identical(aObj$step, "normalization")) {
        aObj$diagnostics$symmetryByGroup
    } else {
        NULL
    }
    if (is.null(sbg)) {
        return("")
    }
    gCol <- .orDefault(sbg$groupColumn, "group")
    if (!nzchar(gCol)) {
        gCol <- "group"
    }
    tailTxt <- paste(
        "This label-using diagnostic was reported alongside the check",
        "and did not enter candidate ranking."
    )
    if (isTRUE(sbg$strong)) {
        modeTxt <- .assessmentModeSuffix(sbg$mode)
        return(paste("", .symmetryByGroupHeadline(sbg, gCol, modeTxt), tailTxt))
    }
    bim <- sbg$bimodalShift
    if (isTRUE(bim$detected)) {
        bModeTxt <- .assessmentModeSuffix(bim$mode)
        return(paste("", .bimodalShiftHeadline(bim, gCol, bModeTxt), tailTxt))
    }
    ""
}

.rankedVerbPhrase <- function(aObj) {
    if (isTRUE(aObj$diagnostics$stagedCriteria$applied)) {
        return(paste(
            "they were ranked in two stages (first the QC criterion, then",
            "the measured factor) using"
        ))
    }
    "they were ranked using"
}

## One stored assessment: the step, the layer, the primary criterion, and
## either how it was ranked (number of resamples and improvement margin as
## stored) or that it was not ranked and suggested nothing, so that a method
## applied after it is never reported as suggested. The batch and the
## transformation checks report numbers only: for them the text says so,
## never "suggested", even if a stored result carries a ranking.
.describeOneAssessment <- function(aObj, name, provList) {
    critLabel <- if (.isWithinBatchDriftAssessment(aObj)) {
        sprintf(
            "%s, within-batch pooled held-out QC RSD", aObj$primaryCriterion
        )
    } else {
        aObj$primaryCriterion
    }
    lead <- sprintf(
        paste(
            "Candidate methods for %s were compared on layer \"%s\" without",
            "modifying assay layers (result \"%s\"; primary criterion: %s)"
        ),
        aObj$step, aObj$layer, name, critLabel
    )
    if (aObj$step %in% c("batch", "transformation")) {
        return(list(
            text = paste0(
                lead, "; the check shows its numbers without naming a ",
                "method, and the method applied, if any, was the analyst's ",
                "choice."
            ),
            ranked = FALSE
        ))
    }
    extraNotes <- paste0(
        .specificGravityAssessmentNote(aObj),
        .withinBatchAssessmentNote(aObj),
        .imputationAssessmentNote(aObj),
        .symmetryByGroupAssessmentNote(aObj)
    )
    if (!isTRUE(aObj$ranked)) {
        isGatedPipe <- identical(aObj$step, "pipelines") &&
            isTRUE(aObj$diagnostics$qcGateApplied)
        if (isGatedPipe) {
            if (!is.null(aObj$diagnostics$driftCheck)) {
                return(.describeDriftGatedPipelines(
                    aObj, lead, sgNote = extraNotes
                ))
            }
            return(.describeGatedPipelines(aObj, lead, sgNote = extraNotes))
        }
        tooFew <- .tooFewHeldOutReason(aObj$diagnostics)
        driftExcl <- .driftExclusionReason(
            aObj$diagnostics, hasTooFew = nzchar(tooFew)
        )
        return(list(
            text = paste0(
                lead,
                "; the candidates were not ranked and no method was suggested",
                tooFew, driftExcl, ".", extraNotes
            ),
            ranked = FALSE
        ))
    }
    margin <- .assessmentMargin(aObj, name, provList)
    marTxt <- if (is.null(margin)) {
        "an improvement margin that was not recorded"
    } else {
        sprintf("a %s%% improvement margin", format(100 * margin))
    }
    sugTxt <- if (length(aObj$suggested) == 1L && !is.na(aObj$suggested)) {
        sprintf("; suggested: \"%s\"", aObj$suggested)
    } else {
        ""
    }
    list(
        text = sprintf(
            paste0(
                "%s; %s %d resample(s) and %s ",
                "(doi:%s)%s%s.%s"
            ),
            lead, .rankedVerbPhrase(aObj), as.integer(aObj$nResamples),
            marTxt, .assessmentRankingDoi, .halvesMethodsText(aObj), sugTxt,
            extraNotes
        ),
        ranked = TRUE
    )
}

## Clause when halves were not checked (< 4 resamples) or `cannotTell` held.
.notCheckedMethodsText <- function(aObj) {
    if (isTRUE(aObj$cannotTell)) {
        return(paste(
            "; the comparison cannot tell with these data (\"none\" stayed",
            "inside the top group despite a > 10% score improvement), so no",
            "single method was suggested"
        ))
    }
    notChecked <- length(aObj$nResamples) == 1L &&
        is.finite(aObj$nResamples) && aObj$nResamples < 4L
    if (!notChecked) {
        return("")
    }
    if (length(aObj$suggested) != 1L || is.na(aObj$suggested)) {
        return(paste(
            "; agreement on two halves could not be checked (< 4 resamples),",
            "so no method was suggested"
        ))
    }
    "; the suggestion was not checked on two halves of the resamples"
}

## What the two halves of a ranked check named: the same method, or not, and
## then which, so that a method applied after the halves disagreed is never
## reported as suggested. With fewer than four resamples no halves are formed.
.halvesMethodsText <- function(aObj) {
    ag <- aObj$agreement
    if (is.null(ag)) {
        return(.notCheckedMethodsText(aObj))
    }
    what <- if (is.null(ag$nMasks)) {
        sprintf("resamples (%s)", .halfSizesPhrase(ag$nResamples))
    } else {
        sprintf("masks (%s)", .halfSizesPhrase(ag$nMasks))
    }
    if (isTRUE(ag$referenceInTopGroup)) {
        if (isTRUE(aObj$diagnostics$stagedCriteria$applied)) {
            return(paste(
                "; the reference pipeline (\"none\" at every varied stage,",
                "outside the grid) stayed inside both the stage-1 and stage-2",
                "top groups, so no pipeline was suggested"
            ))
        }
        return(paste(
            "; the reference pipeline (\"none\" at every varied stage,",
            "outside the grid) stayed inside the top group, so no pipeline",
            "was suggested"
        ))
    }
    if (isTRUE(ag$agreed)) {
        if (isTRUE(ag$outsideGrid)) {
            return(sprintf(
                paste(
                    "; the two halves of the drift check's %s both named",
                    "\"%s\" (outside the grid)"
                ),
                what, ag$whole
            ))
        }
        return(sprintf(
            "; the two halves of the %s named the same method", what
        ))
    }
    named <- ifelse(
        is.na(ag$suggested), "no method", sprintf("\"%s\"", ag$suggested)
    )
    halvesAgree <- !anyNA(ag$suggested) &&
        identical(ag$suggested[[1L]], ag$suggested[[2L]])
    sprintf(
        "; %s, so no single method was suggested",
        if (halvesAgree) {
            sprintf(
                paste(
                    "both halves of the %s named %s but all of them",
                    "together \"%s\""
                ),
                what, named[[1L]], ag$whole
            )
        } else {
            sprintf(
                "the two halves of the %s named %s and %s", what, named[[1L]],
                named[[2L]]
            )
        }
    )
}

.describeAssessments <- function(x, provList) {
    rec <- S4Vectors::metadata(x)$mastroRecord$results
    aNames <- Filter(function(nm) {
        inherits(rec[[nm]]$value, "mastroAssessment")
    }, names(rec))
    if (length(aNames) == 0L) {
        return(list(text = NULL, bibs = list()))
    }
    items <- lapply(aNames, function(nm) {
        .describeOneAssessment(rec[[nm]]$value, nm, provList)
    })
    anyRanked <- any(vapply(items, `[[`, logical(1), "ranked"))
    list(
        text = paste(vapply(items, `[[`, "", "text"), collapse = " "),
        bibs = if (anyRanked) {
            .doisToBibs(.assessmentRankingDoi)
        } else {
            list()
        }
    )
}

## Layers the stored statistics and models were computed on, in the order of
## first use, with the calls that used each. When nothing is stored, the
## newest layer.
.analyzedLayers <- function(x, provList) {
    ## A detection result reads the raw values and their record; its own
    ## sentences name the layers it read (.describeDetectionResults()).
    used <- Filter(function(e) {
        e$step %in% c("statistics", "models") && !is.na(e$from) &&
            !identical(e$verb, "testDetection")
    }, provList)
    lTbl <- layers(x)
    if (length(used) == 0L) {
        newest <- lTbl$name[which.max(lTbl$sequence)]
        return(list(layers = newest, users = list(), fromStats = FALSE))
    }
    froms <- vapply(used, function(e) as.character(e$from), "")
    lays <- unique(froms[froms %in% lTbl$name])
    users <- lapply(lays, function(l) used[froms == l])
    list(layers = lays, users = stats::setNames(users, lays), fromStats = TRUE)
}

.lineageStepRecord <- function(row, provList) {
    hits <- Filter(function(e) {
        identical(e$output, row$name) && identical(e$step, row$step)
    }, provList)
    entry <- if (length(hits) > 0L) hits[[length(hits)]] else NULL
    list(
        layer = row$name, step = as.character(row$step),
        method = as.character(row$method),
        parameters = if (is.null(entry)) list() else entry$parameters,
        seed = if (is.null(entry)) NA_integer_ else entry$seed,
        aboveLimitCells = entry$diagnostics$aboveLimitCells,
        learned = if (is.null(entry)) list() else entry$learned,
        usesLabels = isTRUE(row$usesLabels),
        invalidOrder = isTRUE(row$invalidOrder)
    )
}

## The processing steps that produced `layerName`, root first, read from the
## layer table (parent links) and the provenance entry of each layer.
.layerLineage <- function(x, layerName, provList) {
    lTbl <- layers(x)
    cur <- lTbl[match(layerName, lTbl$name), , drop = FALSE]
    chain <- list()
    while (nrow(cur) == 1L && !is.na(cur$parent) && cur$parent %in% lTbl$name) {
        chain <- c(list(.lineageStepRecord(cur, provList)), chain)
        cur <- lTbl[match(cur$parent, lTbl$name), , drop = FALSE]
    }
    list(root = as.character(cur$name), steps = chain)
}

## A locked hash is NA when the tested layer has no recorded pipeline (an
## imported or declared layer).
.lineageHash <- function(x, layerName, users) {
    for (e in users) {
        h <- e$diagnostics$pipelineHash
        isPipe <- is.character(h) && length(h) == 1L && !is.na(h)
        if (isPipe) {
            return(h)
        }
    }
    tryCatch(pipelineOf(x, layerName)$hash, error = function(e) NA_character_)
}

## First step of the lineage at which a sticky flag turned on.
.firstFlaggedStep <- function(steps, flag) {
    on <- vapply(steps, function(s) isTRUE(s[[flag]]), logical(1))
    if (!any(on)) {
        return(NULL)
    }
    k <- which(on)[1L]
    sprintf(
        "step %d (%s = \"%s\")", k, steps[[k]]$step, steps[[k]]$method
    )
}

.describeLineageFlags <- function(steps, layerName) {
    out <- character()
    lbl <- .firstFlaggedStep(steps, "usesLabels")
    if (!is.null(lbl)) {
        out <- c(out, sprintf(
            paste(
                "Note: %s used the biological group labels during",
                "processing, so every result computed on layer \"%s\" is",
                "flagged as label-using and its p-values may be",
                "anti-conservative."
            ),
            lbl, layerName
        ))
    }
    inv <- .firstFlaggedStep(steps, "invalidOrder")
    if (!is.null(inv)) {
        out <- c(out, sprintf(
            paste(
                "Note: %s was run in an order MastroLab classes as invalid,",
                "forced with `allowInvalidOrder = TRUE`; every result",
                "computed on layer \"%s\" carries this flag."
            ),
            inv, layerName
        ))
    }
    out
}

## "Layer "x" (used by `f()`; pipeline SHA-256: abc)": the calls that used
## the layer and the hash locked by them (or rebuilt by `pipelineOf()`).
.layerHeadText <- function(x, layerName, users) {
    bits <- character()
    if (length(users) > 0L) {
        verbs <- unique(vapply(users, function(e) as.character(e$verb), ""))
        bits <- sprintf(
            "used by %s", paste0("`", verbs, "()`", collapse = ", ")
        )
    }
    hash <- .lineageHash(x, layerName, users)
    if (!is.na(hash)) {
        bits <- c(bits, sprintf("pipeline SHA-256: %s", substr(hash, 1L, 12L)))
    }
    if (length(bits) == 0L) {
        return(sprintf("Layer \"%s\"", layerName))
    }
    sprintf("Layer \"%s\" (%s)", layerName, paste(bits, collapse = "; "))
}

.describeOneLineage <- function(x, layerName, users, lin) {
    applied <- Filter(function(s) !identical(s$method, "none"), lin$steps)
    if (length(applied) == 0L) {
        return(list(
            text = sprintf(
                paste(
                    "Layer \"%s\" holds the values of \"%s\" with no",
                    "pretreatment step applied."
                ),
                layerName, lin$root
            ),
            dois = character()
        ))
    }
    hasIS <- .hasInternalStandards(x)
    items <- lapply(applied, function(s) {
        .methodReportPhrase(
            s$step, s$method, s$parameters, s$seed, hasIS = hasIS
        )
    })
    txt <- sprintf(
        "%s was produced from \"%s\" by, in order: %s.",
        .layerHeadText(x, layerName, users), lin$root,
        paste(vapply(items, `[[`, "", "phrase"), collapse = " -> ")
    )
    list(
        text = paste(
            c(
                txt, .describeAboveLimitSteps(applied),
                .describeLogOffsetSteps(applied),
                .describeSpecificGravitySteps(applied),
                .describeStudyLinearDriftSteps(applied),
                .describeLineageFlags(lin$steps, layerName)
            ),
            collapse = " "
        ),
        dois = unlist(lapply(items, `[[`, "dois"))
    )
}

.isStudyLinearDriftStep <- function(s) {
    loss <- s$learned$expectedGroupLoss
    identical(s$step, "drift") &&
        identical(s$method, "linear") &&
        is.numeric(loss) && length(loss) == 1L && is.finite(loss)
}

.elevatedFeatureLossNote <- function(s, loss) {
    maxFeat <- s$learned$maxFeatureExpectedGroupLoss
    nHigh <- s$learned$nFeaturesHighExpectedLoss
    if (!.isScalarFinite(maxFeat) || !.isScalarFinite(nHigh)) {
        return(NULL)
    }
    sprintf(
        paste(
            "Accounting for per-feature missingness, %d active feature(s)",
            "exceeded 10%% expected loss (largest %s)."
        ),
        as.integer(nHigh), .formatExpectedLossPct(maxFeat)
    )
}

.formatOneStudyLinearDriftStep <- function(s) {
    loss <- s$learned$expectedGroupLoss
    pctTxt <- .formatExpectedLossPct(loss)
    gCol <- s$learned$expectedLossGroupCol
    hasCol <- is.character(gCol) && length(gCol) == 1L && nzchar(gCol)
    grpPhrase <- if (hasCol) sprintf(" across \"%s\"", gCol) else ""
    baseTxt <- sprintf(
        paste(
            "Linear drift correction fitted on study samples%s is",
            "expected to remove about %s of a difference between groups,",
            "computed from the run order."
        ),
        grpPhrase, pctTxt
    )
    extra <- .elevatedFeatureLossNote(s, loss)
    if (is.null(extra)) baseTxt else paste(baseTxt, extra)
}

## Linear drift steps fitted on study samples spanning two or more groups:
## states the expected share of a group difference removed, computed from the
## run order. Empty for pooled-QC drift fits.
.describeStudyLinearDriftSteps <- function(steps) {
    hits <- Filter(.isStudyLinearDriftStep, steps)
    if (length(hits) == 0L) {
        return(character())
    }
    vapply(hits, .formatOneStudyLinearDriftStep, character(1))
}

## Log transformation steps that added a nonzero offset `c` (`log(x + c)`).
.describeLogOffsetSteps <- function(steps) {
    hits <- Filter(function(s) {
        identical(s$step, "transformation") && identical(s$method, "log")
    }, steps)
    if (length(hits) == 0L) {
        return(character())
    }
    out <- vapply(hits, function(s) {
        info <- .extractLogOffsets(s$learned)
        offs <- info$offsets
        if (length(offs) == 0L || all(offs == 0)) {
            return("")
        }
        baseTxt <- if (is.finite(info$base)) {
            format(info$base, trim = TRUE)
        } else {
            "2"
        }
        sprintf(
            paste(
                "The log transformation (base %s) added a nonzero offset",
                "(%s; `log%s(x + c)`), which attenuates fold changes for",
                "intensities near c."
            ),
            baseTxt, .formatLogOffsetValues(offs), baseTxt
        )
    }, character(1))
    out[nzchar(out)]
}

## Normalization steps that scaled urinary `specificGravity` using excess
## `SG - 1`; none otherwise.
.describeSpecificGravitySteps <- function(steps) {
    hits <- Filter(function(s) {
        identical(s$step, "normalization") &&
            identical(s$method, "measuredFactor") &&
            identical(s$learned$specificGravityTransform, "SG - 1")
    }, steps)
    if (length(hits) == 0L) {
        return(character())
    }
    paste(
        "Urinary specific-gravity normalization used refractive-index",
        "solute excess (`SG - 1`) rather than raw `SG`."
    )
}

## The imputation steps that left gaps recorded above the upper limit of
## quantification empty, one sentence each; none when no step did.
.describeAboveLimitSteps <- function(steps) {
    hits <- Filter(function(s) {
        identical(s$step, "imputation") && length(s$aboveLimitCells) == 1L &&
            isTRUE(s$aboveLimitCells > 0L)
    }, steps)
    vapply(hits, function(s) {
        sprintf(
            paste(
                "The imputation (\"%s\") left %d values recorded above the",
                "upper limit of quantification empty: their value is known",
                "only to exceed the limit."
            ),
            s$method, s$aboveLimitCells
        )
    }, character(1))
}

## An analyzed layer that lies inside the lineage of another analyzed layer
## is not written out twice: it is named as the point of that lineage it is.
.describeIntermediateLayer <- function(x, layerName, users, lin, holder) {
    last <- lin$steps[[length(lin$steps)]]
    txt <- sprintf(
        paste(
            "%s is an intermediate layer of the lineage of \"%s\": the",
            "steps up to and including %s = \"%s\"."
        ),
        .layerHeadText(x, layerName, users), holder, last$step, last$method
    )
    list(
        text = paste(
            c(txt, .describeLineageFlags(lin$steps, layerName)),
            collapse = " "
        ),
        dois = character()
    )
}

.describeAnalyzedLayers <- function(x, al, provList) {
    lins <- lapply(al$layers, function(l) .layerLineage(x, l, provList))
    stepLayers <- lapply(lins, function(li) {
        vapply(li$steps, function(s) s$layer, "")
    })
    holderOf <- vapply(seq_along(lins), function(i) {
        inOther <- vapply(seq_along(lins), function(j) {
            j != i && al$layers[i] %in% stepLayers[[j]]
        }, logical(1))
        if (any(inOther)) al$layers[which(inOther)[1L]] else NA_character_
    }, character(1))
    items <- lapply(seq_along(lins), function(i) {
        l <- al$layers[i]
        if (is.na(holderOf[i])) {
            return(.describeOneLineage(x, l, al$users[[l]], lins[[i]]))
        }
        .describeIntermediateLayer(
            x, l, al$users[[l]], lins[[i]], holderOf[i]
        )
    })
    items[order(!is.na(holderOf))]
}

## TRUE when `x` holds a stored `mastroRobustness` result.
.hasRobustnessResult <- function(x) {
    rec <- S4Vectors::metadata(x)$mastroRecord$results
    any(vapply(rec, function(it) inherits(it$value, "mastroRobustness"), TRUE))
}

## Describes only the lineage of the layers that the stored statistics and
## models used (or, when none is stored, of the newest layer, saying so):
## the steps in order, skipping steps whose method is "none", with the hash
## of that pipeline. Layers on other branches are not described.
.describePretreatment <- function(x, provList) {
    al <- .analyzedLayers(x, provList)
    items <- .describeAnalyzedLayers(x, al, provList)
    lead <- if (al$fromStats) {
        NULL
    } else if (.hasRobustnessResult(x)) {
        sprintf(
            paste(
                "No standalone statistical or model result is stored; the",
                "newest layer, \"%s\", is described alongside the stored",
                "robustness assessment."
            ),
            al$layers
        )
    } else if (.hasDetectionEntry(provList)) {
        sprintf(
            paste(
                "No statistical or model result other than a detection",
                "test is stored; the newest layer, \"%s\", is described."
            ),
            al$layers
        )
    } else {
        sprintf(
            paste(
                "No statistical or model result is stored; the newest",
                "layer, \"%s\", is described."
            ),
            al$layers
        )
    }
    list(
        text = paste(c(lead, vapply(items, `[[`, "", "text")), collapse = " "),
        bibs = .doisToBibs(unique(unlist(lapply(items, `[[`, "dois"))))
    )
}

.formatContrastParam <- function(con) {
    if (is.null(con)) {
        return("")
    }
    pairs <- if (is.list(con)) con else list(con)
    ok <- Filter(function(p) is.character(p) && length(p) == 2L, pairs)
    if (length(ok) == 0L) {
        return("")
    }
    paste(
        vapply(ok, function(p) sprintf("%s vs %s", p[1L], p[2L]), ""),
        collapse = ", "
    )
}

.wilcoxonModePhrase <- function(se) {
    if (!identical(se$verb, "testContrast") ||
            !identical(se$method, "wilcoxon")) {
        return("")
    }
    paired <- isTRUE(se$diagnostics$paired)
    lbl <- if (paired) {
        c(
            kind = "signed-rank", unit = "pairs",
            tie = "including ties and zero differences"
        )
    } else {
        c(kind = "rank-sum", unit = "observations", tie = "including ties")
    }
    modes <- unique(as.character(se$diagnostics$pMode))
    mode <- if (length(modes) == 1L) modes else "mixed"
    switch(
        mode,
        exact = sprintf(
            "exact conditional Wilcoxon %s p-values (%s; < 50 %s)",
            lbl[["kind"]], lbl[["tie"]], lbl[["unit"]]
        ),
        asymptotic = sprintf(
            "asymptotic continuity-corrected Wilcoxon %s p-values (>= 50 %s)",
            lbl[["kind"]], lbl[["unit"]]
        ),
        sprintf(
            paste(
                "exact conditional Wilcoxon %s p-values for < 50 %s (%s) and",
                "asymptotic continuity-corrected p-values for >= 50 %s"
            ),
            lbl[["kind"]], lbl[["unit"]], lbl[["tie"]], lbl[["unit"]]
        )
    )
}

## TRUE when `layerName` carries values from a non-"none" imputation step or a
## root layer declared/imported as imputed.
.layerIsImputed <- function(layerTbl, layerName) {
    valid <- is.character(layerName) && length(layerName) == 1L &&
        !is.na(layerName) && layerName %in% layerTbl$name
    if (!valid) {
        return(FALSE)
    }
    rows <- layerTbl[
        match(.lineageNames(layerTbl, layerName), layerTbl$name), ,
        drop = FALSE
    ]
    realImp <- any(rows$step == "imputation" & rows$method != "none")
    rootImp <- "imputed" %in% .splitSteps(rows$steps[nrow(rows)])
    realImp || rootImp
}

## TRUE when the object contains (or logged) a non-"none" imputation step or a
## layer declared/imported as imputed.
.objectHasImputation <- function(layerTbl, provList) {
    inLayers <- any(
        (layerTbl$step == "imputation" & layerTbl$method != "none") |
            grepl("(^|;)imputed($|;)", layerTbl$steps)
    )
    inProv <- any(vapply(provList, function(e) {
        identical(e$step, "imputation") && !identical(e$method, "none")
    }, logical(1)))
    isTRUE(inLayers) || isTRUE(inProv)
}

.statEntryParams <- function(se) {
    p <- se$parameters
    skipPars <- c("contrast", "adjustMethod", "alpha")
    if (identical(se$method, "limma")) {
        p$trend <- isTRUE(se$diagnostics$trendApplied)
    } else {
        skipPars <- c(skipPars, "trend", "robust")
    }
    list(params = p, skip = skipPars)
}

## One stored test, with every recorded setting: contrast, grouping column,
## covariates, blocking, multiple-testing adjustment and its scope, whether
## measured or imputed values were tested when imputation exists on `x`, and
## for limma the trend and robust settings.
.describeStatEntry <- function(se, layerTbl = NULL, noteImputed = FALSE) {
    sp <- .statEntryParams(se)
    p <- sp$params
    bits <- .formatContrastParam(p$contrast)
    rest <- .formatParams(p, skip = sp$skip)
    wMode <- .wilcoxonModePhrase(se)
    bits <- c(bits[nzchar(bits)], rest[nzchar(rest)], wMode[nzchar(wMode)])
    valPrefix <- if (isTRUE(noteImputed) && !is.null(layerTbl)) {
        if (.layerIsImputed(layerTbl, se$from)) {
            "imputed values; "
        } else {
            "measured values; "
        }
    } else {
        ""
    }
    adjTxt <- if (is.null(p$adjustMethod) || is.null(p$alpha)) {
        "adjustment not recorded"
    } else {
        sprintf("%s-adjusted p < %s", p$adjustMethod, format(p$alpha))
    }
    dois <- character()
    if (identical(se$method, "limma")) {
        dois <- c("10.1093/nar/gkv007", "10.2202/1544-6115.1027")
        if (isTRUE(p$robust)) {
            dois <- c(dois, "10.1214/16-aoas920")
        }
    } else if (identical(se$method, "wilcoxon")) {
        dois <- "10.2307/3001968"
    }
    if (!is.null(p$adjustMethod) && p$adjustMethod %in% c("BH", "fdr")) {
        dois <- c(dois, "10.1111/j.2517-6161.1995.tb02031.x")
    }
    list(
        text = sprintf(
            "`%s()` via %s on layer \"%s\" (%s%s; %s)",
            se$verb, se$method, se$from, valPrefix,
            paste(bits, collapse = "; "), adjTxt
        ),
        dois = dois
    )
}

.describeModelEntry <- function(me) {
    parTxt <- .formatParams(c(me$parameters, list(seed = me$seed)))
    dois <- character()
    if (me$verb %in% c("fitPLSDA", "fitOPLSDA")) {
        dois <- c("10.1021/acs.jproteome.5b00354", "10.1002/cem.1187")
    }
    ## An embedding of PCA scores has no layer of its own; its parameters name
    ## the scores.
    from <- if (isTRUE(is.na(me$from))) {
        ""
    } else {
        sprintf(" from layer \"%s\"", me$from)
    }
    list(
        text = sprintf(
            "`%s()` (\"%s\"%s%s)", me$verb, me$output, from,
            if (nzchar(parTxt)) paste0("; ", parTxt) else ""
        ),
        dois = dois,
        note = .cvAnovaWithheldNote(me)
    )
}

## The sentence for a PLS-DA or OPLS-DA model whose CV-ANOVA p-value was not
## reported (nested designs with repeated rows per block, or paired and
## crossover designs); NULL otherwise.
.cvAnovaWithheldNote <- function(me) {
    if (is.null(me$diagnostics$cvAnovaWithheld)) {
        return(NULL)
    }
    sprintf(
        paste(
            "The CV-ANOVA p-value of model \"%s\" (doi:10.1002/cem.1187)",
            "was not reported: %s"
        ),
        me$output, .cvAnovaWithheldText(
            me$parameters$block, FALSE, me$diagnostics$blockDesign,
            me$diagnostics$cvAnovaWithheld
        )
    )
}

## ---- Detection results (testDetection()) ------------------------------

.detectionDois <- list(
    fisher = "10.2307/2340521", wilcoxon = "10.2307/3001968",
    batch = "10.1111/j.2517-6161.1964.tb00564.x",
    count = c("10.2307/2531456", "10.1111/j.1467-9876.2005.00475.x"),
    filter = "10.1073/pnas.0914005107", draws = "10.2202/1544-6115.1585"
)

.hasDetectionEntry <- function(provList) {
    any(vapply(provList, function(e) {
        identical(e$verb, "testDetection")
    }, logical(1)))
}

## What counted as detected, in words and as the R code of the setting.
.detectionStatesText <- function(states, logScale) {
    number <- if (isTRUE(logScale)) {
        "a finite number (the layer is on a log scale)"
    } else {
        "a number above zero"
    }
    if (length(states) == 0L) {
        return(sprintf(
            "a value counted as detected only when it was %s",
            paste0(number, " (`detectedStates = character()`)")
        ))
    }
    words <- c(
        belowLOD = "below the limit of detection",
        belowLOQ = "below the lower limit of quantification",
        aboveLOQ = "above the upper limit of quantification"
    )[states]
    orList <- if (length(words) < 2L) {
        words
    } else {
        paste(
            paste(words[-length(words)], collapse = ", "),
            words[length(words)], sep = " or "
        )
    }
    sprintf(
        paste(
            "a value counted as detected when it was %s, or when it was",
            "missing and recorded as %s (`detectedStates = %s`)"
        ),
        number, orList, .statesCode(states)
    )
}

.testedFeaturesWord <- function(n) {
    nInt <- as.integer(n)
    sprintf("%d tested %s", nInt, if (nInt == 1L) "feature" else "features")
}

.detectionTwoPartHowText <- function(e) {
    d <- e$diagnostics
    mode <- .twoPartProcedureMode(d)
    if (identical(mode, "exactUniform")) {
        return(sprintf(
            "all %s assignments of the group labels to the samples",
            format(d$nAssignments, big.mark = ",")
        ))
    }
    if (identical(mode, "exactMulti")) {
        return(sprintf(
            paste(
                "exact enumeration of all group-label assignments per",
                "feature (%s)"
            ),
            .twoPartExactRangeText(d)
        ))
    }
    rngStr <- paste0("\"", d$rngKind, "\"", collapse = ", ")
    mcTxt <- .formatSmallP(.twoPartMcResolution(d))
    if (identical(mode, "random")) {
        return(sprintf(
            paste(
                "%s random assignments of the group labels (seed = %d, kinds",
                "of random number generator %s; p = (b + 1) / (B + 1),",
                "doi:%s; Monte Carlo resolution %s)"
            ),
            format(d$nPermutations, big.mark = ","), as.integer(e$seed),
            rngStr, .detectionDois$draws, mcTxt
        ))
    }
    sprintf(
        paste(
            "exact enumeration of all group-label assignments for %s (%s,",
            "smallest exact p-value %s) and %s random assignments of the",
            "group labels for %s (seed = %d, kinds of random number generator",
            "%s; p = (b + 1) / (B + 1), doi:%s; Monte Carlo resolution %s)"
        ),
        .testedFeaturesWord(d$nExactFeatures), .twoPartExactRangeText(d),
        .formatSmallP(d$exactMinPValue),
        format(d$nPermutations, big.mark = ","),
        .testedFeaturesWord(d$nRandomFeatures), as.integer(e$seed),
        rngStr, .detectionDois$draws, mcTxt
    )
}

## How the p-values of one detection result were computed.
.detectionTestText <- function(e) {
    d <- e$diagnostics
    if (identical(e$method, "fisher") && is.null(d$nBatches)) {
        return(sprintf(
            "Fisher's exact test (two-sided; doi:%s)", .detectionDois$fisher
        ))
    }
    if (identical(e$method, "fisher")) {
        return(sprintf(
            paste(
                "Fisher's exact test carried out within the %d batches of",
                "`%s` (the detections in the first group summed over the",
                "batches, the number of detecting samples held fixed in every",
                "batch; two-sided; doi:%s; doi:%s)"
            ),
            as.integer(d$nBatches), d$batch,
            .detectionDois$fisher, .detectionDois$batch
        ))
    }
    sprintf(
        paste(
            "a two-part permutation test (the squared z of the difference in",
            "detection rate plus the squared z of a Wilcoxon rank-sum on the",
            "values of layer \"%s\" at the detected cells that hold one;",
            "doi:%s), its p-values from %s"
        ),
        d$valueLayer, .detectionDois$wilcoxon, .detectionTwoPartHowText(e)
    )
}

## The features set aside by a detection rule only that were tested, said
## before the count of tested features: the cohort paragraph counts the
## active features only.
.detectionRescuedText <- function(d) {
    nRescued <- as.integer(d$nRescued)
    if (length(nRescued) == 0L || nRescued == 0L) {
        return("")
    }
    sprintf(
        paste(
            "Besides the %d active features, the %d features that",
            "`filterFeatures()` had set aside only for being detected in too",
            "few samples were tested, %d in all. "
        ),
        as.integer(d$nTested) - nRescued, nRescued, as.integer(d$nTested)
    )
}

## Parenthetical count of features excluded by an empty effective group under
## `excludeMissing = TRUE`.
.emptyGroupClause <- function(nEmpty) {
    if (nEmpty == 1L) {
        paste(
            "(1 tested feature had no non-missing cells in at least one",
            "group and received no p-value)"
        )
    } else {
        sprintf(
            paste(
                "(%d tested features had no non-missing cells in at least",
                "one group and received no p-value)"
            ),
            nEmpty
        )
    }
}

## Counting-rule sentence for one stored detection test, adding the
## non-missing group requirement and empty-group count when `nEmpty > 0L`.
.detectionCountRule <- function(e, nEmpty) {
    if (!identical(e$method, "fisher")) {
        if (nEmpty == 0L) {
            return("those detected in at least one compared sample.")
        }
        return(sprintf(
            paste(
                "those with non-missing cells in both groups and detected",
                "in at least one compared sample %s."
            ),
            .emptyGroupClause(nEmpty)
        ))
    }
    inBatch <- !is.null(e$diagnostics$nBatches)
    head <- if (nEmpty == 0L) {
        sprintf(
            paste(
                "those whose smallest possible p-value, given how many",
                "compared samples detected them %s, was at most alpha."
            ),
            if (inBatch) "in each batch" else "in total"
        )
    } else {
        sprintf(
            paste(
                "those with non-missing cells in both groups whose smallest",
                "possible p-value, given how many non-missing compared",
                "samples detected them in total, was at most alpha %s."
            ),
            .emptyGroupClause(nEmpty)
        )
    }
    sprintf(
        paste(
            "%s Leaving out the tests that cannot reach significance is",
            "Tarone's idea (doi:%s), which Gilbert used with the false",
            "discovery rate (doi:%s), both with a stricter threshold than",
            "this one; the rule is valid because it depends only on the",
            "total number of samples with a peak%s, on which the exact test",
            "conditions, so that it is independent of the test under the",
            "null hypothesis (doi:%s)."
        ),
        head, .detectionDois$count[1L], .detectionDois$count[2L],
        if (inBatch) " in each batch" else "", .detectionDois$filter
    )
}

## Which features counted in the adjustment, why, and how many were
## called; "at most" throughout (one convention in the paragraph).
.detectionCountText <- function(e) {
    d <- e$diagnostics
    p <- e$parameters
    nEmpty <- if (isTRUE(p$excludeMissing) && isTRUE(d$nEmptyGroup > 0L)) {
        as.integer(d$nEmptyGroup)
    } else {
        0L
    }
    rule <- .detectionCountRule(e, nEmpty)
    nCalled <- as.integer(d$nCalled)
    called <- if (nCalled == 0L) {
        "No feature was called."
    } else if (nCalled == 1L) {
        "1 feature was called: its adjusted p-value was at most alpha."
    } else {
        sprintf(
            paste(
                "%d features were called: their adjusted p-value was at",
                "most alpha."
            ),
            nCalled
        )
    }
    sprintf(
        paste(
            "%s%d of the %d tested features counted in the %s adjustment at",
            "alpha = %s: %s %s"
        ),
        .detectionRescuedText(d), as.integer(d$nCounted),
        as.integer(d$nTested), p$adjustMethod, format(p$alpha), rule, called
    )
}

## "1 sample", "6 samples".
.samplesWord <- function(n) {
    sprintf("%d %s", as.integer(n), if (n == 1L) "sample" else "samples")
}

.detectionSmallestPText <- function(e) {
    d <- e$diagnostics
    pTxt <- .formatSmallP(d$minPValueDesign)
    if (!identical(e$method, "twoPart")) {
        return(sprintf(
            "The smallest p-value this design could give was %s.", pTxt
        ))
    }
    mode <- .twoPartProcedureMode(d)
    if (identical(mode, "exactUniform")) {
        return(sprintf(
            "The smallest p-value this design could give was %s.", pTxt
        ))
    }
    if (identical(mode, "exactMulti")) {
        return(sprintf(
            paste(
                "The smallest attainable p-value across tested missingness",
                "patterns was %s."
            ),
            pTxt
        ))
    }
    if (identical(mode, "random")) {
        return(sprintf(
            paste(
                "The smallest p-value this design could give was %s (the",
                "Monte Carlo resolution 1 / (B + 1); constant features have",
                "a smallest attainable p-value of 1)."
            ),
            pTxt
        ))
    }
    sprintf(
        paste(
            "The smallest attainable p-value across tested patterns was %s",
            "(exact patterns down to %s; Monte Carlo resolution %s for random",
            "assignments; constant features have a smallest attainable",
            "p-value of 1)."
        ),
        pTxt, .formatSmallP(d$exactMinPValue),
        .formatSmallP(.twoPartMcResolution(d))
    )
}

## The sentences of one stored detection result: the test, what counted as
## detected, the features set aside by a detection rule that were tested,
## which features counted in the adjustment and why, how many were called,
## the smallest possible p-value of the design and, for the two-part test,
## how the assignments were made.
.describeDetectionEntry <- function(e) {
    d <- e$diagnostics
    p <- e$parameters
    con <- as.character(p$contrast)
    exclTxt <- if (isTRUE(p$excludeMissing)) {
        paste(
            " Cells recorded as \"missing\" were excluded per feature from",
            "the comparison (`excludeMissing = TRUE`)."
        )
    } else {
        ""
    }
    sprintf(
        paste(
            "`testDetection()` compared how often each feature was detected",
            "in \"%s\" (%s) and \"%s\" (%s) with %s, reading detection",
            "from layer \"%s\" and the record of what each value was: %s.%s",
            "%s %s"
        ),
        con[1L], .samplesWord(d$nNumerator), con[2L],
        .samplesWord(d$nDenominator), .detectionTestText(e), d$layer,
        .detectionStatesText(p$detectedStates, d$logScale), exclTxt,
        .detectionCountText(e), .detectionSmallestPText(e)
    )
}

## Every stored detection result of the log, one sentence group each, and
## the DOIs they cite.
.describeDetectionResults <- function(provList) {
    entries <- Filter(
        function(e) identical(e$verb, "testDetection"), provList
    )
    if (length(entries) == 0L) {
        return(list(text = character(), dois = character()))
    }
    dois <- unlist(lapply(entries, function(e) {
        adjMethod <- e$parameters$adjustMethod
        adjDoi <- if (!is.null(adjMethod) && adjMethod %in% c("BH", "fdr")) {
            "10.1111/j.2517-6161.1995.tb02031.x"
        }
        if (identical(e$method, "fisher")) {
            c(
                .detectionDois$fisher,
                if (!is.null(e$diagnostics$nBatches)) .detectionDois$batch,
                .detectionDois$count, .detectionDois$filter, adjDoi
            )
        } else {
            c(
                .detectionDois$wilcoxon,
                if (!isTRUE(e$diagnostics$exact)) .detectionDois$draws,
                adjDoi
            )
        }
    }))
    list(
        text = vapply(entries, .describeDetectionEntry, character(1)),
        dois = unique(dois)
    )
}

## The paragraph of the detection results (`testDetection()`), separate from
## the other analyses: a detection result is called at an adjusted p-value of
## at most alpha, a contrast below alpha, so each paragraph uses one
## convention.
.describeDetection <- function(x, provList) {
    det <- .describeDetectionResults(provList)
    if (length(det$text) == 0L) {
        return(list(text = NULL, bibs = list()))
    }
    list(
        text = paste(det$text, collapse = " "),
        bibs = .doisToBibs(det$dois)
    )
}

.describeStatsAndModels <- function(x, provList) {
    steps <- vapply(provList, function(e) as.character(e$step), "")
    isDet <- vapply(provList, function(e) {
        identical(e$verb, "testDetection")
    }, logical(1))
    layerTbl <- layers(x)
    hasImp <- .objectHasImputation(layerTbl, provList)
    items <- c(
        lapply(
            provList[steps == "statistics" & !isDet],
            .describeStatEntry, layerTbl = layerTbl, noteImputed = hasImp
        ),
        lapply(provList[steps == "models"], .describeModelEntry)
    )
    if (length(items) == 0L) {
        return(list(text = NULL, bibs = list()))
    }
    notes <- unlist(lapply(items, `[[`, "note"))
    list(
        text = paste(c(
            sprintf(
                "Statistical and multivariate analyses: %s.",
                paste(vapply(items, `[[`, "", "text"), collapse = "; ")
            ),
            notes
        ), collapse = " "),
        bibs = .doisToBibs(unique(unlist(lapply(items, `[[`, "dois"))))
    )
}

.robustnessDois <- c("10.1177/1745691616658637", "10.1038/s41562-020-0912-z")

.describeRobustness <- function(x) {
    rec <- S4Vectors::metadata(x)$mastroRecord$results
    robs <- Filter(function(it) inherits(it$value, "mastroRobustness"), rec)
    if (length(robs) == 0L) {
        return(list(text = NULL, bibs = list()))
    }
    sents <- vapply(robs, function(it) it$value$sentence, "")
    list(
        text = paste(
            sprintf(
                "Cross-pipeline multiverse sensitivity (%s):",
                paste0("doi:", .robustnessDois, collapse = "; ")
            ),
            paste(sents, collapse = " ")
        ),
        bibs = .doisToBibs(.robustnessDois)
    )
}

## One entry per reference: by DOI when the entry has one, otherwise by key.
## Two different references are never merged because their keys coincide: a
## repeated key gets a numeric suffix.
.deduplicateBibList <- function(bibList) {
    clean <- Filter(Negate(is.null), bibList)
    if (length(clean) == 0L) {
        return(utils::bibentry())
    }
    ids <- vapply(clean, function(b) {
        doi <- as.character(b$doi)
        if (length(doi) == 1L) tolower(doi) else as.character(b$key)[1L]
    }, "")
    clean <- clean[!duplicated(ids)]
    keys <- make.unique(
        vapply(clean, function(b) as.character(b$key)[1L], ""), sep = "_"
    )
    for (i in seq_along(clean)) {
        clean[[i]]$key <- keys[i]
    }
    do.call(c, clean)
}

.doiOnlyDois <- function(cits) {
    if (length(cits) == 0L) {
        return(character())
    }
    isStub <- vapply(seq_along(cits), function(i) {
        .isDoiOnlyBib(cits[i])
    }, logical(1))
    as.character(unlist(cits[isStub]$doi))
}

.escapeBibtexAmpersand <- function(bibLines) {
    rawField <- grepl("^\\s*(doi|url)\\s*=", bibLines, ignore.case = TRUE)
    bibLines[!rawField] <- gsub(
        "(?<!\\\\)&", "\\\\&", bibLines[!rawField], perl = TRUE
    )
    bibLines
}

#' Generate a provenance-backed Methods section and BibTeX bibliography
#'
#' Writes a Methods narrative from what is recorded on `x`: `provenance(x)`,
#' `layers(x)`, `results(x)` and MastroLab's method registry. Every number and
#' setting in the text is read from the record.
#' - The MastroLab version(s) stored in the provenance log (a range when
#'   steps ran under different versions). The session's versions are named
#'   only as those that generated the text.
#' - Each quality-control and filtering call with its thresholds, how many
#'   features or samples it excluded, and manual exclusions or keeps. For
#'   the stored `qcMetrics()` call, only thresholds of rules that ran are
#'   given, and others are named with the reason (such as no pooled QCs,
#'   blanks, dilution QCs, or internal standards). A rule did not run when
#'   its metric is missing for every feature or sample, or when the design
#'   lacks what it needs. Its `detectedStates` are stated when they differ
#'   from the default.
#' - Each stored assessment with its primary criterion, whether candidates
#'   were ranked, and the resamples and improvement margin used. For batch
#'   and transformation checks, the text notes that numbers are shown
#'   without naming a method (never that a method was suggested); the
#'   applied method appears under pretreatment.
#' - The pretreatment lineage of the layer(s) used by stored statistics and
#'   models (or of the newest layer when none is stored, saying so), in
#'   order, with settings, internal-standard modes, seeds, and the
#'   pipeline's SHA-256 digest. Steps whose method is `"none"` and layers on
#'   other branches are not described.
#' - A plain sentence when that lineage used group labels during processing
#'   or was forced past an invalid step order, naming the step. Another
#'   sentence names any filter that chose features with group labels
#'   (`filterFeatures(group = )`, or `qcMetrics(group = )` flags it
#'   applied), in which case every result on the object is label-using.
#' - Statistical tests (contrasts, covariates, blocking, adjustment) and
#'   models with their recorded settings, plus cross-pipeline robustness.
#'
#' References come from a catalog of full records generated from the DOI
#' registrar's records (Crossref), with documented corrections. A DOI without
#' a full catalog record is exported as a DOI-only entry (DOI, URL, and a
#' note that the reference must be completed; no author, year, or title is
#' made up). `print()` says how many such entries there are and lists them,
#' and they are returned in `$doiOnly`.
#'
#' @inheritParams mastroParams
#' @param format Output prose format: `"text"` (default single/multi-paragraph
#'     plain text) or `"markdown"` (sectioned Markdown).
#' @param includeBibtex Logical scalar (`TRUE` by default): format `$bibtex` via
#'     base R `utils::toBibtex()`.
#'
#' @return An S3 `mastroMethodsText` list with six elements: `text` (character
#'     string), `paragraphs` (named character vector), `citations`
#'     (`utils::bibentry`), `bibtex` (character string), `doiOnly` (DOIs
#'     exported without a full catalog reference), and `format` (the output
#'     format).
#'
#' @section What it needs:
#' - A `MastroExperiment` (or `SummarizedExperiment` exported by
#'   `asSummarizedExperiment()`).
#'
#' @references
#' Kirwan JA et al. (2022) Quality assurance and quality control reporting in
#' untargeted metabolic phenotyping: mQACC recommendations for analytical
#' quality management. *Metabolomics* 18(9):70.
#' \doi{10.1007/s11306-022-01926-3}
#'
#' Sumner LW et al. (2007) Proposed minimum reporting standards for chemical
#' analysis: Chemical Analysis Working Group (CAWG) Metabolomics Standards
#' Initiative (MSI). *Metabolomics* 3(3):211-221.
#' \doi{10.1007/s11306-007-0082-2}
#'
#' @family reporting
#' @seealso `provenance()`, `reportQC()`, `reportAssessment()`,
#'     `reportResults()`, and the website article
#'     `r .articleLink("figures-and-reporting")`.
#' @export
#' @examples
#' ex <- qcMetrics(exampleData(), verbose = FALSE)
#' ex <- filterFeatures(ex, verbose = FALSE)
#' ex <- normalizeSamples(ex, method = "pqn", verbose = FALSE)
#' ex <- transformValues(ex, method = "log", verbose = FALSE)
#' mt <- methodsText(ex)
#' mt
methodsText <- function(
    x, format = c("text", "markdown"), includeBibtex = TRUE
) {
    x <- .asMastro(x, requireRecord = TRUE)
    format <- match.arg(format)
    provList <- provenance(x, asList = TRUE)
    secs <- list(
        "Quality control and cohort" = .describeCohortAndQC(x, provList),
        "Method assessment" = .describeAssessments(x, provList),
        "Data pretreatment" = .describePretreatment(x, provList),
        "Statistical and multivariate analysis" =
            .describeStatsAndModels(x, provList),
        "Detection test" = .describeDetection(x, provList),
        "Cross-pipeline robustness" = .describeRobustness(x)
    )
    keptSecs <- unlist(Filter(Negate(is.null), lapply(secs, `[[`, "text")))
    fullTxt <- if (identical(format, "markdown")) {
        paste(
            sprintf("### %s\n\n%s", names(keptSecs), unname(keptSecs)),
            collapse = "\n\n"
        )
    } else {
        paste(unname(keptSecs), collapse = "\n\n")
    }
    cits <- .deduplicateBibList(
        unlist(lapply(secs, `[[`, "bibs"), recursive = FALSE)
    )
    bibStr <- if (isTRUE(includeBibtex) && length(cits) > 0L) {
        paste(
            .escapeBibtexAmpersand(as.character(utils::toBibtex(cits))),
            collapse = "\n"
        )
    } else {
        ""
    }
    structure(
        list(
            text = fullTxt, paragraphs = keptSecs, citations = cits,
            bibtex = bibStr, doiOnly = .doiOnlyDois(cits), format = format
        ),
        class = "mastroMethodsText"
    )
}

#' @export
print.mastroMethodsText <- function(x, ...) {
    cat(x$text, "\n", sep = "")
    cat(sprintf(
        "\n[%d citation(s) available in `$citations` and `$bibtex`]\n",
        length(x$citations)
    ))
    nStub <- length(x$doiOnly)
    if (nStub > 0L) {
        cat(sprintf(
            paste0(
                "[%d of them are DOI-only: no verified full reference is ",
                "on file. Complete them from the DOI before use: %s]\n"
            ),
            nStub, paste(x$doiOnly, collapse = ", ")
        ))
    } else {
        cat("[All of them are full references; none is DOI-only.]\n")
    }
    invisible(x)
}

#' @export
as.character.mastroMethodsText <- function(x, ...) {
    x$text
}
