## Dates, times and other numbers whose mean lies far above their spread, as
## covariates of the linear model.

covariateStudy <- function(
    nFeatures = 40L, nPerGroup = 14L, days = 5L, missing = 0, seed = 11L
) {
    nS <- 2L * nPerGroup
    withr::with_seed(seed, {
        day <- sample(rep_len(seq_len(days), nS))
        mat <- matrix(
            stats::rnorm(nFeatures * nS, 12, 0.5), nFeatures, nS,
            dimnames = list(
                sprintf("F%02d", seq_len(nFeatures)),
                sprintf("S%02d", seq_len(nS))
            )
        )
        mat <- mat + outer(stats::rnorm(nFeatures, 0, 0.1), day)
        treated <- seq.int(nPerGroup + 1L, nS)
        mat[1:6, treated] <- mat[1:6, treated] + 1.2
        if (missing > 0) {
            mat[sample(length(mat), round(missing * length(mat)))] <- NA
        }
        age <- round(stats::runif(nS, 25, 75))
        subject <- sprintf("P%02d", rep(seq_len(nPerGroup), 2L))
    })
    date <- as.Date("2025-03-01") + day - 1L
    MastroExperiment(
        assays = list(log2 = mat),
        colData = data.frame(
            sampleType = "study",
            group = rep(c("control", "treated"), each = nPerGroup),
            day = day, date = date,
            dateNumber = as.numeric(format(date, "%Y%m%d")),
            time = as.POSIXct(date, tz = "UTC") + 3600 * 9,
            seconds = as.numeric(as.POSIXct(date, tz = "UTC")),
            year = 2020 + day, age = age, subject = subject,
            row.names = colnames(mat)
        ),
        scale = "log", logBase = 2, verbose = FALSE
    )
}

dateForms <- c("date", "dateNumber", "time", "seconds", "year")

contrastTable <- function(x, covariates, ...) {
    as.data.frame(results(testContrast(
        x, contrast = c("treated", "control"), covariates = covariates,
        verbose = FALSE, ...
    ), "treated_vs_control"))
}

anovaTable <- function(x, covariates, ...) {
    as.data.frame(results(testANOVA(
        x, covariates = covariates, verbose = FALSE, ...
    ), "anova"))
}

test_that("a date gives the result of the day number", {
    x <- covariateStudy()
    contrast <- contrastTable(x, "day")
    anova <- anovaTable(x, "day")
    expect_true(all(contrast$status == "ok"))
    expect_true(all(anova$status == "ok"))
    expect_equal(contrastTable(x, "dateNumber"), contrast, tolerance = 1e-6)
    expect_equal(anovaTable(x, "date"), anova, tolerance = 1e-6)
})

test_that("large counts and small concentrations work as covariates", {
    x <- covariateStudy()
    x$cells <- 1e6 + 1e4 * x$age
    x$molar <- 1e-9 * x$age
    anova <- anovaTable(x, "age")
    expect_true(all(anova$status == "ok"))
    for (form in c("cells", "molar")) {
        expect_equal(
            anovaTable(x, form), anova, tolerance = 1e-6, info = form
        )
    }
})

test_that("a date, a time or a year works with and without missing values", {
    skipIfFastTests()
    for (missing in c(0, 0.1)) {
        x <- covariateStudy(missing = missing)
        contrast <- contrastTable(x, "day")
        anova <- anovaTable(x, "day")
        expect_true(all(contrast$status == "ok"))
        expect_true(all(anova$status == "ok"))
        for (form in dateForms) {
            expect_equal(
                contrastTable(x, form), contrast, tolerance = 1e-6,
                info = form
            )
            expect_equal(
                anovaTable(x, form), anova, tolerance = 1e-6, info = form
            )
        }
    }
})

test_that("dates work with a subject column and a second covariate", {
    skipIfFastTests()
    x <- covariateStudy(missing = 0.05)
    ref <- suppressWarnings(
        contrastTable(x, c("day", "age"), block = "subject")
    )
    for (form in dateForms) {
        got <- suppressWarnings(
            contrastTable(x, c(form, "age"), block = "subject")
        )
        expect_equal(got, ref, tolerance = 1e-6, info = form)
    }
})

test_that("the test agrees with least squares feature by feature", {
    skipIfFastTests()
    x <- covariateStudy()
    mat <- SummarizedExperiment::assay(x, "log2")
    cd <- SummarizedExperiment::colData(x)
    slope <- vapply(seq_len(nrow(mat)), function(i) {
        stats::coef(stats::lm(
            mat[i, ] ~ factor(cd$group) + I(cd$day - mean(cd$day))
        ))[[2L]]
    }, numeric(1L))
    for (form in dateForms) {
        expect_equal(
            contrastTable(x, form)$log2FC, slope, tolerance = 1e-6, info = form
        )
    }
})

test_that("a date that follows the group is still refused", {
    x <- covariateStudy()
    cd <- SummarizedExperiment::colData(x)
    shift <- ifelse(cd$group == "treated", 1, 0)
    x$date <- as.Date("2025-03-01") + shift
    x$dateNumber <- 20250301 + shift
    x$seconds <- 1.74e9 + 86400 * shift
    for (form in c("date", "dateNumber", "seconds")) {
        expect_error(
            contrastTable(x, form), "confounded",
            class = "mastro_error_assumption"
        )
    }
    expect_error(
        anovaTable(x, "date"), "confounded", class = "mastro_error_assumption"
    )
})

test_that("a covariate that differs by rounding only counts as constant", {
    x <- covariateStudy()
    x$date <- as.Date("2025-03-01")
    x$total <- rep_len(c(0.1 + 0.2, 0.3), ncol(x))
    expect_gt(length(unique(x$total)), 1L)
    for (form in c("date", "total")) {
        expect_error(
            contrastTable(x, form), "constant",
            class = "mastro_error_assumption"
        )
        expect_error(
            anovaTable(x, form), "constant",
            class = "mastro_error_assumption"
        )
    }
})

test_that("infinite covariate values are named", {
    x <- covariateStudy()
    x$age[3L] <- Inf
    x$scores <- cbind(x$day, x$age)
    expect_error(
        contrastTable(x, "scores"), "scores.*infinite.*S03",
        class = "mastro_error_input"
    )
    expect_error(
        contrastTable(x, "age"), "age.*infinite.*S03",
        class = "mastro_error_input"
    )
    expect_error(
        anovaTable(x, "age"), "age.*infinite.*S03",
        class = "mastro_error_input"
    )
})

test_that("a feature seen on one day only is still not estimable", {
    skipIfFastTests()
    x <- covariateStudy()
    mat <- SummarizedExperiment::assay(x, "log2")
    mat[1L, x$day != 2] <- NA
    SummarizedExperiment::assay(x, "log2") <- mat
    oneDay <- function(covariate) {
        withCallingHandlers(
            contrastTable(x, covariate),
            mastro_warning_input = function(w) invokeRestart("muffleWarning")
        )
    }
    ref <- oneDay("day")
    for (form in dateForms) {
        got <- oneDay(form)
        expect_identical(got$status, ref$status, info = form)
        expect_equal(got$pValue, ref$pValue, tolerance = 1e-6, info = form)
    }
})

test_that("numbered batches enter as categories", {
    x <- covariateStudy()
    number <- rep_len(c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L), ncol(x))
    x$batch <- paste("run", number)
    contrast <- contrastTable(x, c("batch", "age"))
    anova <- anovaTable(x, c("batch", "age"))
    x$batch <- number
    expect_equal(contrastTable(x, c("batch", "age")), contrast)
    expect_equal(anovaTable(x, c("batch", "age")), anova)
})

test_that("a refused model says that numbered batches are categories", {
    x <- covariateStudy()
    ## The position in the run, not a batch.
    x$batch <- seq_len(ncol(x))
    expect_error(
        contrastTable(x, "batch"), "`batch` count as 28 categories",
        fixed = TRUE, class = "mastro_error_assumption"
    )
    x$batch <- pmax(1L, x$batch - 1L)
    expect_error(
        contrastTable(x, "batch"), "`batch` count as 27 categories",
        fixed = TRUE, class = "mastro_error"
    )
})

test_that("any other number is one trend until it is a factor", {
    skipIfFastTests()
    x <- covariateStudy()
    x$batch <- rep_len(c(1L, 1L, 2L, 2L, 3L, 3L, 4L, 4L), ncol(x))
    byBatch <- contrastTable(x, "batch")
    x$plate <- x$batch
    trend <- contrastTable(x, "plate")
    expect_gt(max(abs(trend$log2FC - byBatch$log2FC)), 0.01)
    x$plate <- factor(x$plate)
    expect_equal(contrastTable(x, "plate"), byBatch)
})

test_that("the tests say how each covariate entered", {
    x <- covariateStudy()
    x$batch <- rep_len(c(1L, 1L, 2L, 2L, 3L, 3L), ncol(x))
    x$plate <- rep_len(1:3, ncol(x))
    said <- paste(
        "Covariates in the model: `batch` (3 categories),",
        "`plate` (linear trend)."
    )
    expect_message(
        testContrast(
            x, contrast = c("treated", "control"),
            covariates = c("batch", "plate")
        ),
        said, fixed = TRUE
    )
    expect_message(
        testANOVA(x, covariates = c("batch", "plate")), said, fixed = TRUE
    )
    x$plate <- factor(x$plate)
    expect_message(
        testANOVA(x, covariates = "plate"), "`plate` (3 categories)",
        fixed = TRUE
    )
})

## Every batch measured on one day and at one humidity.
batchStudy <- function() {
    x <- covariateStudy()
    x$batch <- rep_len(c("a", "a", "b", "b", "c", "c"), ncol(x))
    x$`batch day` <- as.Date("2025-03-01") + c(a = 0, b = 2, c = 7)[x$batch]
    x$humidity <- c(a = 40, b = 55, c = 43)[x$batch]
    x$plate <- paste("plate", x$batch)
    x$ageInDays <- 365.25 * x$age
    x
}

test_that("covariates the other ones already cover are named", {
    x <- batchStudy()
    leaveOut <- list(
        list(c("batch", "batch day"), "`batch day`"),
        list(c("batch day", "batch"), "`batch day`"),
        list(c("batch", "batch day", "humidity"), "`batch day`, `humidity`"),
        list(c("batch", "age", "plate", "ageInDays"), "`plate`, `ageInDays`")
    )
    for (design in leaveOut) {
        expect_error(
            contrastTable(x, design[[1L]]),
            paste0("covered by the other covariates: ", design[[2L]], "[.]"),
            class = "mastro_error_assumption"
        )
    }
    expect_error(
        anovaTable(x, c("batch", "humidity")), "Leave out `humidity`[.]",
        class = "mastro_error_assumption"
    )
    ## The advice is enough, and it leaves the comparison as it is.
    advised <- contrastTable(x, c("batch", "age"))
    expect_true(all(advised$status == "ok"))
    expect_equal(contrastTable(x, c("plate", "ageInDays")), advised)
})

test_that("a group that the covariates explain is named as confounded", {
    skipIfFastTests()
    x <- batchStudy()
    treated <- x$group == "treated"
    ## Two batches for each group, one day for each batch.
    x$batch <- paste0(ifelse(treated, "t", "c"), rep_len(1:2, ncol(x)))
    x$`batch day` <- match(x$batch, c("c1", "c2", "t1", "t2"))^2
    x$ageAndGroup <- x$age + 3 * treated
    designs <- list(
        "batch", c("batch", "batch day"), c("batch", "age", "ageInDays"),
        c("age", "ageAndGroup", "ageInDays")
    )
    for (covariates in designs) {
        for (test in list(contrastTable, anovaTable)) {
            expect_error(
                test(x, covariates), "confounded with `group`",
                class = "mastro_error_assumption"
            )
        }
    }
})

test_that("covariates that overlap in part get a message of their own", {
    x <- covariateStudy()
    ## Operators A and B ran batches 1 and 2, operators C and D the others.
    half <- rep(c(1L, 2L), length.out = ncol(x))
    x$batch <- paste0("b", 2L * half - rep_len(c(0L, 0L, 1L, 1L), ncol(x)))
    x$operator <- c("A", "C")[half]
    second <- rep_len(c(0L, 0L, 0L, 0L, 1L, 1L, 1L, 1L), ncol(x)) == 1L
    x$operator[second] <- c("B", "D")[half][second]
    expect_error(
        contrastTable(x, c("age", "batch", "operator")),
        "Covariates `batch`, `operator` overlap",
        class = "mastro_error_assumption"
    )
})

test_that("a labeled column counts as its numbers", {
    ## Such columns come from haven; they refuse as.numeric() without it.
    age <- c(31, 45, 52, 60, 28, 39)
    labeled <- structure(
        age, label = "Age", class = c("mastro_test_labeled", "double")
    )
    testthat::local_mocked_s3_method(
        "as.double", "mastro_test_labeled", function(x, ...) stop("no method")
    )
    expect_error(as.numeric(labeled), "no method")
    expect_equal(
        MastroLab:::.standardizedCovariate(labeled),
        MastroLab:::.standardizedCovariate(age)
    )
    ids <- paste0("S", seq_along(age))
    expect_null(MastroLab:::.checkFiniteCovariate(labeled, "age", ids))
    labeled[2L] <- Inf
    expect_error(
        MastroLab:::.checkFiniteCovariate(labeled, "age", ids),
        "infinite values in: .*S2"
    )
})
