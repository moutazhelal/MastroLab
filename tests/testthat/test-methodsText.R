## Every assertion below compares the text with what was actually run:
## non-default arguments are used so that a hard-coded sentence cannot pass.

methodsFixture <- function() {
    ex <- qcMetrics(exampleData(), maxRSD = 27, verbose = FALSE)
    ex <- suppressWarnings(filterFeatures(
        ex, maxRSD = 25, exclude = rownames(ex)[1L], verbose = FALSE
    ))
    suppressWarnings(filterSamples(ex, verbose = FALSE))
}

test_that("QC and filtering text reports the thresholds and counts used", {
    skipIfFastTests()
    ex <- methodsFixture()
    prov <- provenance(ex, asList = TRUE)
    verbs <- vapply(prov, `[[`, "", "verb")
    qcE <- prov[[which(verbs == "qcMetrics")]]
    ffE <- prov[[which(verbs == "filterFeatures")]]
    fsE <- prov[[which(verbs == "filterSamples")]]
    txt <- methodsText(ex)$paragraphs[["Quality control and cohort"]]

    ## Thresholds given in the calls, not the defaults (30 and NULL).
    expect_match(txt, "flagging thresholds maxRSD = 27,", fixed = TRUE)
    expect_match(txt, "(useQCFlags = TRUE, maxRSD = 25;", fixed = TRUE)
    expect_no_match(txt, "maxRSD = 30", fixed = TRUE)
    expect_no_match(txt, "followed Broadhurst/mQACC recommendations")
    ## Counts equal the provenance diagnostics of each call.
    expect_match(txt, sprintf(
        "%d feature(s) and %d sample(s) were flagged",
        qcE$diagnostics$nFeaturesFlagged, qcE$diagnostics$nSamplesFlagged
    ), fixed = TRUE)
    expect_match(txt, sprintf(
        "excluded %d feature(s) without deleting them, leaving %d active",
        length(ffE$diagnostics$newlyExcluded), ffE$diagnostics$activeFeatures
    ), fixed = TRUE)
    expect_match(txt, sprintf(
        "manually excluded 1 feature(s): \"%s\"", rownames(ex)[1L]
    ), fixed = TRUE)
    expect_match(txt, sprintf(
        "excluded %d sample(s) without deleting them, leaving %d active",
        length(fsE$diagnostics$newlyExcluded), fsE$diagnostics$activeSamples
    ), fixed = TRUE)
    expect_match(txt, sprintf(
        "%d/%d features and %d/%d samples are active",
        sum(MastroLab:::.activeFeatures(ex)), nrow(ex),
        sum(MastroLab:::.activeSamples(ex)), ncol(ex)
    ), fixed = TRUE)

    ## No QC or filtering call: none is described.
    bare <- normalizeSamples(exampleData(), method = "median", verbose = FALSE)
    bareTxt <- methodsText(bare)$text
    expect_no_match(bareTxt, "qcMetrics")
    expect_no_match(bareTxt, "filterFeatures")
    expect_no_match(bareTxt, "Method assessment")
    expect_no_match(bareTxt, "robustness")
})

## The QC sentence of `methodsText()`, cut out of the first paragraph.
qcSentence <- function(x) {
    txt <- methodsText(x, includeBibtex = FALSE)$paragraphs[[
        "Quality control and cohort"
    ]]
    regmatches(txt, regexpr(
        "Quality-control metrics.*?were flagged[.]", txt, perl = TRUE
    ))
}

test_that("QC text gives the thresholds only of the rules that could run", {
    skipIfFastTests()
    ## The example design has pooled QCs, blanks, dilution QCs and internal
    ## standards: every rule runs, so the sentence lists every threshold.
    expect_identical(
        qcSentence(qcMetrics(exampleData(), verbose = FALSE)),
        paste(
            "Quality-control metrics were computed (`qcMetrics()`; metric",
            "definitions: doi:10.1007/s11306-018-1367-3;",
            "doi:10.1007/s11306-022-01926-3) with the flagging thresholds",
            "maxRSD = 30, maxDRatio = 50, minQCDetection = 0.7,",
            "minStudyDetection = 0.8, maxBlankRatio = 0.2, minDilutionCor =",
            "0.7, minSampleDetection = 0.5, outlierAlpha = 0.001,",
            "maxISDeviation = 3.5; 41 feature(s) and 1 sample(s) were flagged."
        )
    )

    ## No pooled QCs, blanks, dilution QCs or internal standards: six of the
    ## nine rules had nothing to act on (their metrics are NA throughout).
    bare <- simulateMetabolomics(
        nSamplesPerGroup = 8, nBatches = 1, includeQCs = FALSE,
        includeBlanks = FALSE, nInternalStandards = 0, seed = 1
    )
    bare <- qcMetrics(bare, verbose = FALSE)
    txt <- qcSentence(bare)
    notRun <- c(
        "maxRSD", "maxDRatio", "minQCDetection", "maxBlankRatio",
        "minDilutionCor", "maxISDeviation"
    )
    for (p in notRun) {
        expect_no_match(txt, paste(p, "="), fixed = TRUE)
    }
    expect_match(txt, paste(
        "with the flagging thresholds minStudyDetection = 0.8,",
        "minSampleDetection = 0.5, outlierAlpha = 0.001; the rules for",
        "maxRSD, maxDRatio and minQCDetection (no pooled QCs), maxBlankRatio",
        "(no blanks), minDilutionCor (no dilution QCs) and maxISDeviation",
        "(no internal standards) were not applied;"
    ), fixed = TRUE)
    ## Unapplied thresholds are recorded in provenance.
    prov <- provenance(bare, asList = TRUE)
    expect_named(prov[[length(prov)]]$parameters[notRun], notRun)

    ## Without internal standards only their rule drops out.
    noIS <- qcMetrics(exampleData(includeIS = FALSE), verbose = FALSE)
    expect_match(qcSentence(noIS), paste(
        "outlierAlpha = 0.001; the rule for maxISDeviation (no internal",
        "standards) was not applied; 41 feature(s)"
    ), fixed = TRUE)
})

test_that("QC text: two pooled QCs give a QC detection rate, not its rule", {
    skipIfFastTests()
    ex <- exampleData()
    qcIds <- colnames(ex)[ex$sampleType == "pooledQC"]
    expect_warning(
        ex <- filterSamples(ex, exclude = qcIds[-(1:2)], verbose = FALSE),
        class = "mastro_warning_requirement"
    )
    ex <- qcMetrics(ex, verbose = FALSE)
    ## qcDetectionRate is filled with 1 or 2 QCs, but minQCDetection is
    ## applied only with 3 or more (?qcMetrics, Details).
    rd <- SummarizedExperiment::rowData(ex)
    expect_true(any(!is.na(rd$qcDetectionRate)))
    txt <- qcSentence(ex)
    expect_match(txt, paste(
        "the rules for maxRSD, maxDRatio and minQCDetection (fewer than 3",
        "pooled QCs) were not applied;"
    ), fixed = TRUE)
    expect_match(txt, "flagging thresholds minStudyDetection = 0.8,",
        fixed = TRUE
    )
})

test_that("QC text: only the run whose result is stored is checked", {
    skipIfFastTests()
    bare <- simulateMetabolomics(
        nSamplesPerGroup = 8, nBatches = 1, includeQCs = FALSE,
        includeBlanks = FALSE, nInternalStandards = 0, seed = 1
    )
    bare <- qcMetrics(bare, maxRSD = 25, verbose = FALSE)
    bare <- qcMetrics(bare, verbose = FALSE)
    txt <- methodsText(bare)$paragraphs[["Quality control and cohort"]]
    ## The earlier call's result was replaced: its sentence lists what it
    ## recorded, while the stored call's sentence names the rules that
    ## did not run.
    expect_match(txt, "flagging thresholds maxRSD = 25,", fixed = TRUE)
    hits <- regmatches(txt, gregexpr("were not applied", txt, fixed = TRUE))
    expect_identical(lengths(hits), 1L)
})

test_that("assessment text reports the stored margin, resamples and ranking", {
    skipIfFastTests()
    ex <- methodsFixture()
    ex <- suppressWarnings(assessDrift(
        ex, candidates = c("none", "loess"), nBoot = 30L, margin = 0.25,
        seed = 11L, verbose = FALSE
    ))
    ex <- suppressWarnings(assessNormalization(
        ex, candidates = c("none", "pqn"), nBoot = 40L, margin = 0.15,
        seed = 11L, verbose = FALSE
    ))
    drift <- results(ex, "assessDrift")
    norm <- results(ex, "assessNormalization")
    txt <- methodsText(ex)$paragraphs[["Method assessment"]]
    parts <- strsplit(txt, "Candidate methods for ", fixed = TRUE)[[1L]]
    driftTxt <- parts[startsWith(parts, "drift")]
    normTxt <- parts[startsWith(parts, "normalization")]

    expect_no_match(txt, "10% improvement margin", fixed = TRUE)
    expect_no_match(txt, "complexity-tier parsimony")
    expect_match(driftTxt, drift$primaryCriterion, fixed = TRUE)
    expect_identical(
        grepl("were not ranked", driftTxt, fixed = TRUE), !drift$ranked
    )
    if (drift$ranked) {
        expect_match(driftTxt, sprintf(
            "ranked using %d resample(s) and a 25%% improvement margin",
            drift$nResamples
        ), fixed = TRUE)
        expect_identical(drift$nResamples, 30L)
    }
    ## Normalization without a measured factor is not ranked: the text says
    ## so and gives no margin or resample count for it.
    expect_false(norm$ranked)
    expect_match(normTxt, "were not ranked", fixed = TRUE)
    expect_no_match(normTxt, "improvement margin")
    expect_no_match(normTxt, "resample")
})

test_that("pretreatment text describes only the analyzed lineage", {
    skipIfFastTests()
    ex <- methodsFixture()
    ## A dead branch that no statistic uses.
    ex <- suppressWarnings(normalizeSamples(
        ex, method = "median", from = "raw", name = "deadBranch",
        verbose = FALSE
    ))
    pipe <- mastroPipeline(
        correctDrift = "none", normalizeSamples = "pqn",
        transformValues = "glog",
        imputeMissing = list(method = "knnFeature", k = 7),
        scaleFeatures = "none"
    )
    ex <- suppressWarnings(pretreat(
        ex, pipe, from = "raw", seed = 3L, verbose = FALSE
    ))
    con <- c("treated", "control")
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = con, covariates = "batch",
        from = "imputed", robust = FALSE, alpha = 0.01, name = "tc",
        verbose = FALSE
    ))
    lock <- S4Vectors::metadata(results(ex, "tc"))$lock
    usedLayer <- S4Vectors::metadata(results(ex, "tc"))$layer
    mt <- methodsText(ex)
    txt <- mt$paragraphs[["Data pretreatment"]]

    ## The layer the test used, with the hash locked by that test.
    expect_match(
        txt, sprintf("Layer \"%s\" (used by `testContrast()`", usedLayer),
        fixed = TRUE
    )
    expect_match(txt, sprintf(
        "pipeline SHA-256: %s)", substr(lock$pipelineHash, 1L, 12L)
    ), fixed = TRUE)
    expect_identical(lengths(regmatches(txt, gregexpr("SHA-256", txt))), 1L)
    ## Steps that ran, in order, with the settings and seeds recorded.
    expect_match(
        txt,
        paste0(
            "normalization = \"pqn\".*transformation = \"glog\".*",
            "imputation = \"knnFeature\", k = 7"
        )
    )
    prov <- provenance(ex, asList = TRUE)
    impE <- Filter(function(e) e$step == "imputation", prov)[[1L]]
    expect_match(
        txt,
        sprintf(
            "k = 7, seed = %d, internal standards left unchanged", impE$seed
        ),
        fixed = TRUE
    )
    ## "none" steps and the dead branch are not written up.
    expect_no_match(txt, "\"none\"", fixed = TRUE)
    expect_no_match(txt, "drift = ", fixed = TRUE)
    expect_no_match(txt, "scaling = ", fixed = TRUE)
    expect_no_match(mt$text, "deadBranch", fixed = TRUE)
    expect_no_match(mt$text, "normalization = \"median\"", fixed = TRUE)
    expect_no_match(mt$bibtex, "Broadhurst2018.*Broadhurst2018")

    ## Statistics: contrast, covariate, adjustment and limma settings as run;
    ## the robust-eBayes paper is cited only when robust = TRUE.
    st <- mt$paragraphs[["Statistical and multivariate analysis"]]
    expect_match(st, "treated vs control", fixed = TRUE)
    expect_match(st, "covariates = \"batch\"", fixed = TRUE)
    expect_match(st, "robust = FALSE", fixed = TRUE)
    expect_match(st, "BH-adjusted p < 0.01", fixed = TRUE)
    expect_match(mt$bibtex, "@Article{Ritchie2015,", fixed = TRUE)
    expect_no_match(mt$bibtex, "Phipson2016", fixed = TRUE)
    exRob <- suppressWarnings(testContrast(
        ex, group = "group", contrast = con, from = "imputed", robust = TRUE,
        name = "tc2", verbose = FALSE
    ))
    expect_match(
        methodsText(exRob)$bibtex, "@Article{Phipson2016,", fixed = TRUE
    )
})

test_that("without stored statistics the newest layer is described", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "median", verbose = FALSE)
    ex <- transformValues(ex, method = "log", verbose = FALSE)
    newest <- layers(ex)$name[which.max(layers(ex)$sequence)]
    txt <- methodsText(ex)$paragraphs[["Data pretreatment"]]
    expect_match(txt, sprintf(
        "No statistical or model result is stored; the newest layer, \"%s\"",
        newest
    ), fixed = TRUE)
    expect_match(txt, substr(pipelineOf(ex)$hash, 1L, 12L), fixed = TRUE)

    ## A test on the root layer: no pretreatment is claimed.
    root <- suppressWarnings(testContrast(
        exampleData(), group = "group", contrast = c("treated", "control"),
        from = "raw", method = "welch", verbose = FALSE
    ))
    rootTxt <- methodsText(root)$paragraphs[["Data pretreatment"]]
    expect_match(rootTxt, "with no pretreatment step applied", fixed = TRUE)
    expect_no_match(rootTxt, "SHA-256")
})

test_that("label-using and forced-order lineages are stated in prose", {
    skipIfFastTests()
    ex <- methodsFixture()
    clean <- suppressWarnings(pretreat(
        ex, mastroPipeline(normalizeSamples = "pqn", transformValues = "log"),
        verbose = FALSE
    ))
    expect_no_match(methodsText(clean)$text, "Note:", fixed = TRUE)

    lbl <- suppressWarnings(pretreat(
        ex,
        mastroPipeline(
            normalizeSamples = "classQuantile", transformValues = "log"
        ),
        verbose = FALSE
    ))
    expect_true(any(layers(lbl)$usesLabels))
    lblTxt <- methodsText(lbl)$text
    expect_match(
        lblTxt,
        paste(
            "Note: step 1 (normalization = \"classQuantile\") used the",
            "biological group labels during processing"
        ),
        fixed = TRUE
    )

    inv <- suppressWarnings(pretreat(
        ex,
        suppressWarnings(mastroPipeline(
            transformValues = "log", normalizeSamples = "totalSum",
            allowInvalidOrder = TRUE
        )),
        verbose = FALSE
    ))
    expect_true(any(layers(inv)$invalidOrder))
    invTxt <- methodsText(inv)$text
    expect_match(
        invTxt,
        "Note: step 2 (normalization = \"totalSum\") was run in an order",
        fixed = TRUE
    )
    expect_match(invTxt, "allowInvalidOrder = TRUE", fixed = TRUE)
})

test_that("features chosen with the group labels are stated in prose", {
    skipIfFastTests()
    ## The modified 80% rule of filterFeatures(group = ) keeps a feature
    ## detected in 80% of the samples of one group: the labels chose the
    ## features. No pretreatment step used them, so no layer is flagged; the
    ## note must come from the filter's log record, for every analyzed layer.
    ex <- filterFeatures(
        exampleData(), minStudyDetection = 0.8, group = "group",
        verbose = FALSE
    )
    expect_false(any(layers(ex)$usesLabels))
    note <- paste(
        "Note: the features were chosen with the biological group labels",
        "(filterFeatures() (log entry 2, group = \"group\"); modified 80%",
        "rule), so every test and model on this object is flagged as",
        "label-using and its p-values may be anti-conservative."
    )
    ## Nothing analyzed yet: the raw layer is described.
    rawTxt <- methodsText(ex)$paragraphs[["Quality control and cohort"]]
    expect_match(rawTxt, note, fixed = TRUE)

    tested <- suppressWarnings(testContrast(
        transformValues(
            normalizeSamples(ex, "pqn", verbose = FALSE), "log",
            verbose = FALSE
        ),
        contrast = c("treated", "control"), verbose = FALSE
    ))
    txt <- methodsText(tested)$text
    expect_match(txt, note, fixed = TRUE)

    ## The same filter without `group` uses no labels and gets no note.
    free <- filterFeatures(
        exampleData(), minStudyDetection = 0.8, verbose = FALSE
    )
    expect_no_match(methodsText(free)$text, "group labels", fixed = TRUE)
})

test_that("versions come from the provenance record, not the session", {
    skipIfFastTests()
    ex <- normalizeSamples(exampleData(), method = "median", verbose = FALSE)
    session <- as.character(utils::packageVersion("MastroLab"))
    setVersions <- function(obj, vers) {
        rec <- S4Vectors::metadata(obj)$mastroRecord
        for (i in seq_along(rec$provenance)) {
            rec$provenance[[i]]$packageVersion <- vers[i]
        }
        S4Vectors::metadata(obj)$mastroRecord <- rec
        obj
    }
    nProv <- length(provenance(ex, asList = TRUE))
    pinned <- setVersions(ex, rep("1.0.0", nProv))
    mtPinned <- methodsText(pinned)
    expect_match(
        mtPinned$text, "processed and analyzed with MastroLab 1.0.0,",
        fixed = TRUE
    )
    expect_match(
        mtPinned$text, sprintf("generated with MastroLab %s in R", session),
        fixed = TRUE
    )
    expect_match(mtPinned$bibtex, "R package version 1.0.0", fixed = TRUE)
    mixed <- setVersions(ex, c("1.0.0", rep("1.1.0", nProv - 1L)))
    expect_match(
        methodsText(mixed)$text,
        "MastroLab 1.0.0 to 1.1.0 (steps ran under different versions)",
        fixed = TRUE
    )
})

test_that("every registry citation has a full record, except those listed", {
    skipIfFastTests()
    reg <- MastroLab:::.registry
    keys <- ls(reg)
    expect_gt(length(keys), 50L)
    cat <- MastroLab:::.citationCatalog
    expect_false(anyDuplicated(vapply(cat, function(b) b$key, "")) > 0L)
    ## Registry DOIs with no verified record in the catalog would be
    ## exported as DOI-only entries (counted and listed by print()). Since the
    ## citation catalog is complete, every registry DOI has one, including
    ## boxCox and yeoJohnson (Box & Cox 1964; Yeo & Johnson 2000) and qrilc
    ## (the imputeLCMD CRAN package, a `Misc` entry). A DOI without a full
    ## record fails this test.
    knownDoiOnly <- stats::setNames(character(), character())
    doiOnly <- stats::setNames(character(), character())
    for (k in keys) {
        cit <- get(k, envir = reg)$citation
        if (identical(cit, "none")) next
        bib <- MastroLab:::.doiToBibentry(cit)
        expect_identical(
            tolower(bib$doi), MastroLab:::.normalizeDoi(cit), info = k
        )
        if (MastroLab:::.isDoiOnlyBib(bib)) {
            doiOnly[[k]] <- MastroLab:::.normalizeDoi(cit)
            expect_null(bib$author)
            expect_null(bib$year)
            expect_null(bib$title)
            next
        }
        expect_match(
            paste(as.character(utils::toBibtex(bib)), collapse = "\n"),
            "author = \\{", info = k
        )
        expect_gte(length(bib$author), 1L)
        expect_match(as.character(bib$year), "^[12][0-9]{3}$", info = k)
        expect_gt(nchar(bib$title), 10L)
        venue <- if (identical(attr(unclass(bib)[[1L]], "bibtype"), "Misc")) {
            bib$howpublished
        } else {
            bib$journal
        }
        expect_gt(nchar(venue), 2L, label = paste(k, "journal"))
    }
    expect_identical(doiOnly[sort(names(doiOnly))], knownDoiOnly)
    ## No field holds R code (e.g. a list-valued issue date).
    fields <- unlist(lapply(cat, function(b) unlist(unclass(b)[[1L]])))
    expect_false(any(grepl("list(", fields, fixed = TRUE)))
    expect_null(cat[["10.1016/j.aca.2018.08.002"]]$number)
    qr <- cat[["10.32614/cran.package.imputelcmd"]]
    expect_identical(attr(unclass(qr)[[1L]], "bibtype"), "Misc")
    expect_identical(qr$howpublished, "CRAN: Contributed Packages")
    ## Verified citation catalog records: full titles and complete author
    ## lists.
    kir <- cat[["10.1007/s11306-022-01926-3"]]
    expect_match(kir$title, "for analytical quality management$")
    expect_length(kir$author, 11L)
    expect_match(
        cat[["10.1021/ac051632c"]]$title, "Application in 1H NMR Metabonomics$"
    )
    expect_match(
        cat[["10.1214/16-aoas920"]]$title, "to detect differential expression$"
    )
    expect_match(
        cat[["10.1021/acs.jproteome.5b00354"]]$title,
        "with Age, Body Mass Index, and Gender"
    )
    expect_length(cat[["10.1093/nar/gkv007"]]$author, 7L)
})

test_that("the exported Yeo-Johnson reference names both authors", {
    skipIfFastTests()
    ## Crossref's record of doi:10.1093/biomet/87.4.954 lists only I.-K. Yeo;
    ## the paper (Biometrika 87(4):954-959, 2000) is by In-Kwon Yeo and
    ## Richard A. Johnson.
    x <- suppressWarnings(
        transformValues(exampleData(), "yeoJohnson", verbose = FALSE)
    )
    mt <- methodsText(x)
    hit <- vapply(seq_along(mt$citations), function(i) {
        identical(tolower(mt$citations[i]$doi), "10.1093/biomet/87.4.954")
    }, logical(1))
    expect_identical(sum(hit), 1L)
    yj <- mt$citations[hit]
    expect_identical(
        as.character(yj$author$family), c("Yeo", "Johnson")
    )
    expect_match(
        mt$bibtex, "author = {In-Kwon Yeo and Richard A. Johnson}",
        fixed = TRUE
    )
})

test_that("a DOI without a verified record is exported as DOI-only", {
    bib <- MastroLab:::.doiToBibentry("doi:10.9999/Not.In-Catalogue")
    expect_true(MastroLab:::.isDoiOnlyBib(bib))
    expect_null(bib$author)
    expect_null(bib$year)
    expect_null(bib$title)
    expect_identical(bib$doi, "10.9999/not.in-catalogue")
    expect_identical(bib$url, "https://doi.org/10.9999/not.in-catalogue")
    expect_match(bib$note, "complete this entry from the DOI")
    ## Two methods called "median" have distinct keys: keys come from
    ## the reference, and two DOI-only entries never collide.
    other <- MastroLab:::.doiToBibentry("10.9999/another")
    both <- MastroLab:::.deduplicateBibList(list(bib, other, bib))
    expect_length(both, 2L)
    expect_false(anyDuplicated(unlist(both$key)) > 0L)
    expect_identical(
        MastroLab:::.doiOnlyDois(both),
        c("10.9999/not.in-catalogue", "10.9999/another")
    )

    mt <- structure(
        list(
            text = "Text.", citations = both,
            doiOnly = MastroLab:::.doiOnlyDois(both)
        ),
        class = "mastroMethodsText"
    )
    out <- capture.output(print(mt))
    expect_true(any(grepl("2 of them are DOI-only", out, fixed = TRUE)))
    expect_true(any(grepl("10.9999/another", out, fixed = TRUE)))
    bibtex <- paste(as.character(utils::toBibtex(both)), collapse = "\n")
    expect_no_match(bibtex, "author|year|title")
})

test_that("methodsText output formats, printing and the shared phrase", {
    skipIfFastTests()
    ex <- methodsFixture()
    ex <- suppressWarnings(pretreat(
        ex,
        mastroPipeline(
            normalizeSamples = "median", imputeMissing = "median",
            transformValues = "log"
        ),
        verbose = FALSE
    ))
    ex <- suppressWarnings(testContrast(
        ex, group = "group", contrast = c("treated", "control"),
        verbose = FALSE
    ))
    mt <- methodsText(ex, format = "text")
    expect_s3_class(mt, "mastroMethodsText")
    expect_s3_class(mt$citations, "bibentry")
    expect_match(mt$bibtex, "@Manual{MastroLab,", fixed = TRUE)
    expect_match(mt$bibtex, "author = {", fixed = TRUE)
    ## Both "median" methods have their own reference.
    medNorm <- MastroLab:::.normalizeDoi(
        get("normalization:median", envir = MastroLab:::.registry)$citation
    )
    medImp <- MastroLab:::.normalizeDoi(
        get("imputation:median", envir = MastroLab:::.registry)$citation
    )
    expect_false(identical(medNorm, medImp))
    dois <- tolower(unlist(mt$citations$doi))
    expect_true(all(c(medNorm, medImp) %in% dois))
    expect_length(mt$doiOnly, 0L)

    mtMd <- methodsText(ex, format = "markdown", includeBibtex = FALSE)
    expect_match(mtMd$text, "### Data pretreatment")
    expect_identical(mtMd$bibtex, "")
    expect_identical(as.character(mtMd), mtMd$text)
    outPrint <- capture.output(res <- print(mt))
    expect_identical(res, mt)
    expect_true(any(grepl("citation\\(s\\) available", outPrint)))
    expect_true(any(grepl("none is DOI-only", outPrint, fixed = TRUE)))

    ## One function writes the method phrase for the text and the cards.
    ph <- MastroLab:::.methodReportPhrase(
        "imputation", "knnFeature", list(method = "knnFeature", k = 7), 6L
    )
    spec <- get("imputation:knnFeature", envir = MastroLab:::.registry)
    expect_identical(
        ph$phrase,
        sprintf(
            paste(
                "k-nearest neighbors imputation (feature-wise,",
                "imputation = \"knnFeature\", k = 7, seed = 6,",
                "internal standards left unchanged; doi:%s)"
            ),
            MastroLab:::.normalizeDoi(spec$citation)
        )
    )
})

test_that("the text names the seed of a model that has one", {
    entry <- list(
        verb = "fitPLSDA", output = "PLSDA", from = "imputed", seed = 3L,
        parameters = list(nPerm = 200L), diagnostics = list()
    )
    expect_match(
        MastroLab:::.describeModelEntry(entry)$text, "nPerm = 200, seed = 3",
        fixed = TRUE
    )
    entry$seed <- NA_integer_
    expect_no_match(MastroLab:::.describeModelEntry(entry)$text, "seed")
    ## An embedding of PCA scores has no layer.
    entry <- list(
        verb = "embedUMAP", output = "UMAP", from = NA_character_, seed = 42L,
        parameters = list(inputSource = "reducedDim:PCA[1:5]")
    )
    expect_identical(
        MastroLab:::.describeModelEntry(entry)$text, paste(
            "`embedUMAP()` (\"UMAP\"; inputSource = \"reducedDim:PCA[1:5]\",",
            "seed = 42)"
        )
    )
})
