
<!-- README.md is generated from README.Rmd. Please edit that file. -->

<a href="https://moutazhelal.github.io/MastroLab/"><picture>
<source media="(prefers-color-scheme: dark)" srcset="man/figures/banner-dark.svg">
<source media="(prefers-color-scheme: light)" srcset="man/figures/banner-light.svg">
<img src="man/figures/banner-light.svg" alt="MastroLab: Quality Control, Processing and Statistics for Metabolomics" width="100%">
</picture></a>

<p>

<a href="https://github.com/moutazhelal/MastroLab/actions/workflows/check.yaml"><img src="https://github.com/moutazhelal/MastroLab/actions/workflows/check.yaml/badge.svg" alt="R CMD check" height="20"></a>
<a href="LICENSE.md"><img src="man/figures/badge-license.svg" alt="License: MIT" height="20"></a>
<img src="man/figures/badge-r.svg" alt="R >= 4.6.0" height="20">
</p>

# MastroLab

MastroLab is an R package for metabolomics data. It compares candidate
processing methods on your own data and reports which ones the data can
tell apart (with few pooled QCs, or drift affecting only some features,
the comparison can miss a needed correction). It also shows which
findings stay consistent across the processing pipelines you list, and
produces journal-sized figures, a Methods paragraph and HTML reports.

<p>

<a href="https://moutazhelal.github.io/MastroLab/articles/getting-started.html"><img src="man/figures/btn-start.svg" alt="Run your first analysis" height="36"></a> 
<a href="https://moutazhelal.github.io/MastroLab/articles/from-a-spreadsheet.html"><picture><source media="(prefers-color-scheme: dark)" srcset="man/figures/btn-import-dark.svg"><source media="(prefers-color-scheme: light)" srcset="man/figures/btn-import-light.svg"><img src="man/figures/btn-import-light.svg" alt="Import your spreadsheet" height="36"></picture></a> 
<a href="https://moutazhelal.github.io/MastroLab/articles/pipelines-at-a-glance.html"><picture><source media="(prefers-color-scheme: dark)" srcset="man/figures/btn-workflow-dark.svg"><source media="(prefers-color-scheme: light)" srcset="man/figures/btn-workflow-light.svg"><img src="man/figures/btn-workflow-light.svg" alt="Choose a workflow for your study" height="36"></picture></a>
</p>

<img src="man/figures/README-hero-1.png" alt="Two MastroLab figures of the example data: a scores plot of a principal component analysis with the two groups named on the plot, and a volcano plot with the counts of features higher and lower in the treated group."  />

<picture>
<source media="(prefers-color-scheme: dark)" srcset="man/figures/rule-dark.svg">
<source media="(prefers-color-scheme: light)" srcset="man/figures/rule-light.svg">
<img src="man/figures/rule-light.svg" alt="" width="100%"> </picture>

## What it does

### <img src="man/figures/ring-1.svg" alt="" width="20" height="15" valign="middle">Method assessment

Three assessment functions compare candidate methods on your own data
without using group labels and name one when both halves of the
resamples agree: `assessDrift()`, `assessNormalization()` (with a
measured dilution factor such as osmolality) and `assessImputation()`
(without detection-limit censoring). `assessBatch()`,
`assessTransformation()`, `assessScaling()` and `assessNormalization()`
without a measured factor show diagnostic numbers only and name no
method. None of the assessments modifies your data; you choose which
method to apply. See [Choosing methods with
evidence](https://moutazhelal.github.io/MastroLab/articles/choosing-methods-with-evidence.html).

### <img src="man/figures/ring-2.svg" alt="" width="20" height="15" valign="middle">Designs with and without pooled QCs

59 of 68 registered processing methods work without pooled QC samples.
Of these, 2 do so through an explicit `fitOn = "study"`. On study
samples, `"linear"` drift correction reports expected group-difference
loss from the run order and warns above 10%, while curve drift smoothers
require pooled QCs. `checkData()` and `assessDrift()` report a
descriptive per-batch summary of study-sample run-order association
without a drift verdict. `listMethods()` gives every method its
`qcRequirement` tier. The tiers are `"none"`, `"optional"`,
`"qcOrStudy"` and `"required"`.

- [Preparing your
  data](https://moutazhelal.github.io/MastroLab/articles/preparing-your-data.html)
- [Method
  reference](https://moutazhelal.github.io/MastroLab/articles/method-reference.html)
- [Two groups, no pooled
  QCs](https://moutazhelal.github.io/MastroLab/articles/two-groups-without-qcs.html)

### <img src="man/figures/ring-3.svg" alt="" width="20" height="15" valign="middle">Robustness of findings

`assessRobustness()` reruns your comparison under every combination of
processing steps you list and reports, for each feature, the larger of
the two directional significance shares (proportion significant higher
or significant lower in the numerator group) over the pipelines that
ran. See [Statistics that hold
up](https://moutazhelal.github.io/MastroLab/articles/statistics-that-hold-up.html).

### <img src="man/figures/ring-4.svg" alt="" width="20" height="15" valign="middle">Figures, Methods text and reports

Each figure has one function (`plotVolcano()`, `plotScores()`, …), sized
for a journal with `figureSpec()` and `saveFigure()`. `methodsText()`
writes the Methods section and its references from what was run.
`reportQC()`, `reportAssessment()` and `reportResults()` assemble HTML
reports. See [Figures and
reporting](https://moutazhelal.github.io/MastroLab/articles/figures-and-reporting.html).

## Install

Install the release version from Bioconductor (after acceptance), or the
development version from GitHub (requires R \>= 4.6.0).

**Bioconductor:**

``` r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager")
}
BiocManager::install("MastroLab")
```

**Development version (GitHub):**

``` r
install.packages("remotes")
remotes::install_github("moutazhelal/MastroLab")
```

On macOS, SVG export and font embedding in PDF and EPS figures require
[XQuartz](https://www.xquartz.org) (see [CRAN’s macOS R
page](https://cran.r-project.org/bin/macosx/)). Without it,
`saveFigure()` still writes PDF, EPS, PNG and TIFF files and warns that
fonts are not embedded.

## A first analysis

The package’s example data are a simulated two-batch LC-MS dataset of
110 features across 32 injections: two groups of study samples, with
pooled QCs, dilution QCs and blanks. These lines compare drift
corrections and apply the drift step first, inspect inter-batch numbers
and align batches with `"batchRatio"` before judging and filtering
features on `"batchCorrected"`, process from the aligned layer, test
treated against control with batch in the model, and draw the volcano
plot above. On these example data `assessDrift()` names `"none"`, so
`correctDrift()` passes the values through unchanged, and aligning
batches before `qcMetrics()` prevents inter-batch offsets from flagging
features whose within-batch repeatability is good (`qcFlagReason`
separates within-batch from across-batch QC RSD).

When `assessDrift()` names no method (`NA`) on your own data (for
instance, when too few pooled QCs can be held out, or when `"none"`
stays inside the bootstrap interval despite a \>10% improvement from a
drift fitter), the workflow applies `"loess"` as a stated default rather
than picking a candidate from an unseparated score. Because that
fallback was not tested on your data, still read
`results(ex, "assessDrift")$summary` and inspect `plotRunOrder(ex)`.

`correctBatch()` aligns the batches by their pooled QCs. A difference
between batches that the pooled QCs do not show stays in the study
samples, and when the groups are uneven over the batches it counts as a
group difference. With `covariates = "batch"` the groups are compared
within the batches.

`testContrast()` compares amounts, so it cannot judge a metabolite that
is present in one group and mostly absent in the other: such a feature
has few measured values, and the filter often sets it aside.
`testDetection()` compares how often each feature was detected in the
two groups, within the batches with `batch = "batch"`, and also tests
the features that only a detection rule set aside. Report both results;
on the example data the second test calls no feature.

The two batch lines and the arguments `covariates = "batch"` and
`batch = "batch"` apply to studies with two or more batches. For a
single batch, leave them out and compute the feature metrics on the
drift-corrected values with `qcMetrics(ex, from = "driftCorrected")`, as
in the first recipe of [Pipelines at a
glance](https://moutazhelal.github.io/MastroLab/articles/pipelines-at-a-glance.html).
A table without an injection order allows no drift correction: leave out
`assessDrift()` and `correctDrift()` and start at the batch step or, for
a single batch, at `qcMetrics(ex, from = "raw")`.

The contrast is tested on the transformed, unimputed values as measured;
imputation is kept for downstream methods that require a complete matrix
(such as PLS-DA or OPLS-DA, which scale inside cross-validation folds),
while `fitPCA()` handles missing values by NIPALS and applies Pareto
scaling internally unless the layer is already scaled. The other
processing methods are examples, as in the [Getting
started](https://moutazhelal.github.io/MastroLab/articles/getting-started.html)
tutorial; choose yours with the assessments.

``` r
library(MastroLab)
ex <- exampleData()
ex <- assessDrift(ex, candidates = c("none", "linear", "loess"), seed = 42L)
driftMethod <- suggested(ex, "assessDrift")
if (is.na(driftMethod)) driftMethod <- "loess"
ex <- correctDrift(ex, method = driftMethod)
ex <- assessBatch(ex, candidates = c("none", "batchRatio"), seed = 42L)
ex <- correctBatch(ex, method = "batchRatio")
ex <- qcMetrics(ex, from = "batchCorrected")
ex <- filterFeatures(ex)
pipe <- mastroPipeline(
    normalizeSamples = list(method = "pqn", reference = "pooledQC"),
    transformValues = "log"
)
ex <- pretreat(ex, pipe)
ex <- testContrast(ex, group = "group", contrast = c("treated", "control"),
                   covariates = "batch")
ex <- testDetection(ex, group = "group", contrast = c("treated", "control"),
                    batch = "batch")
plotVolcano(ex)
methodsText(ex)
```

When sample quotients are strongly asymmetric on a cohort,
`normalizeSamples()` raises a sampling-aware symmetry warning naming the
affected non-blank samples; inspect it with `assessNormalization()`,
`plotSymmetry()` and `assessRobustness()` rather than switching methods
on the warning alone.

<details>

<summary>

The Methods paragraph these lines produce
</summary>

    #> Metabolomics data (110 features across 32 injections: 4 dilutionQC, 10 pooledQC, 2 processBlank, 16 study) were processed and analyzed with MastroLab 0.99.1, as recorded in the provenance log; this text was generated with MastroLab 0.99.1 in R 4.6.2. Quality-control metrics were computed (`qcMetrics()`; metric definitions: doi:10.1007/s11306-018-1367-3; doi:10.1007/s11306-022-01926-3) with the flagging thresholds maxRSD = 30, maxDRatio = 50, minQCDetection = 0.7, minStudyDetection = 0.8, maxBlankRatio = 0.2, minDilutionCor = 0.7, minSampleDetection = 0.5, outlierAlpha = 0.001, maxISDeviation = 3.5; 20 feature(s) and 0 sample(s) were flagged. `filterFeatures()` (useQCFlags = TRUE) excluded 20 feature(s) without deleting them, leaving 90 active. In the object as analyzed, 90/110 features and 32/32 samples are active.
    #> 
    #> Candidate methods for drift were compared on layer "raw" without modifying assay layers (result "assessDrift"; primary criterion: heldOutMedianRSD, within-batch pooled held-out QC RSD); they were ranked using 10000 resample(s) and a 10% improvement margin (doi:10.1038/s41598-021-82017-6); the two halves of the resamples (5000 each) named the same method; suggested: "none". Held-out QC RSD was computed within-batch (`trainingQCRSD` remains run-wide across all batches); differences between batches (batch offsets) are not judged by this check and require `assessBatch()` or the `batch` stage of `assessPipelines()`. Candidate methods for batch were compared on layer "driftCorrected" without modifying assay layers (result "assessBatch"; primary criterion: heldOutRmsRSD); the check shows its numbers without naming a method, and the method applied, if any, was the analyst's choice.
    #> 
    #> Layer "transformed" (used by `testContrast()`; pipeline SHA-256: 597659a99de5) was produced from "raw" by, in order: concurrent QC / reference-material batch ratio scaling (batch = "batchRatio", same method applied to internal standards; doi:10.1186/s13059-023-03047-z) -> probabilistic quotient normalization (normalization = "pqn", reference = "pooledQC", same per-sample factors applied to internal standards; doi:10.1021/ac051632c) -> logarithm (transformation = "log", base = 2, same method applied to internal standards; doi:10.1038/srep38881).
    #> 
    #> Statistical and multivariate analyses: `testContrast()` via limma on layer "transformed" (treated vs control; group = "group", covariates = "batch", samples = "study", trend = TRUE, robust = TRUE, adjustScope = "perContrast"; BH-adjusted p < 0.05).
    #> 
    #> `testDetection()` compared how often each feature was detected in "treated" (8 samples) and "control" (8 samples) with Fisher's exact test carried out within the 2 batches of `batch` (the detections in the first group summed over the batches, the number of detecting samples held fixed in every batch; two-sided; doi:10.2307/2340521; doi:10.1111/j.2517-6161.1964.tb00564.x), reading detection from layer "raw" and the record of what each value was: a value counted as detected when it was a number above zero, or when it was missing and recorded as below the lower limit of quantification or above the upper limit of quantification (`detectedStates = c("belowLOQ", "aboveLOQ")`). Besides the 90 active features, the 12 features that `filterFeatures()` had set aside only for being detected in too few samples were tested, 102 in all. 10 of the 102 tested features counted in the BH adjustment at alpha = 0.05: those whose smallest possible p-value, given how many compared samples detected them in each batch, was at most alpha. Leaving out the tests that cannot reach significance is Tarone's idea (doi:10.2307/2531456), which Gilbert used with the false discovery rate (doi:10.1111/j.1467-9876.2005.00475.x), both with a stricter threshold than this one; the rule is valid because it depends only on the total number of samples with a peak in each batch, on which the exact test conditions, so that it is independent of the test under the null hypothesis (doi:10.1073/pnas.0914005107). No feature was called. The smallest p-value this design could give was 0.00032.
    #> 
    #> [16 citation(s) available in `$citations` and `$bibtex`]
    #> [All of them are full references; none is DOI-only.]

</details>

## Where next

- New to metabolomics? Start with the three-part Learn metabolomics
  guide:
  - [Introduction to
    metabolomics](https://moutazhelal.github.io/MastroLab/articles/intro-to-metabolomics.html)
  - [Choosing the right strategy for your
    samples](https://moutazhelal.github.io/MastroLab/articles/sample-strategies.html)
  - [How metabolomics analysis works, step by
    step](https://moutazhelal.github.io/MastroLab/articles/analysis-roadmap.html)
- [Getting
  started](https://moutazhelal.github.io/MastroLab/articles/getting-started.html):
  a complete analysis, step by step.
- Short guides, one task each:
  - [From your
    spreadsheet](https://moutazhelal.github.io/MastroLab/articles/from-a-spreadsheet.html)
  - [Two groups without pooled
    QCs](https://moutazhelal.github.io/MastroLab/articles/two-groups-without-qcs.html)
  - [Reading your
    results](https://moutazhelal.github.io/MastroLab/articles/reading-your-results.html)
  - [One figure at a journal’s
    size](https://moutazhelal.github.io/MastroLab/articles/a-figure-for-a-journal.html)
  - [Your Methods
    paragraph](https://moutazhelal.github.io/MastroLab/articles/your-methods-paragraph.html)
  - [When MastroLab says
    no](https://moutazhelal.github.io/MastroLab/articles/when-mastrolab-says-no.html)
  - [Glossary](https://moutazhelal.github.io/MastroLab/articles/glossary.html)
- [All
  tutorials](https://moutazhelal.github.io/MastroLab/articles/index.html)
  and [case studies on public
  data](https://moutazhelal.github.io/MastroLab/articles/case-study-mtbls79.html).
- [Every
  function](https://moutazhelal.github.io/MastroLab/reference/index.html).

## Citation, help and license

- To cite MastroLab, run `citation("MastroLab")`.
- Questions and problems: open an issue on the [GitHub
  repository](https://github.com/moutazhelal/MastroLab/issues).
- MastroLab is free software under the MIT license.

## Authorship

MastroLab was written by Moutaz Helal (ORCID
[0000-0002-9561-1669](https://orcid.org/0000-0002-9561-1669)). AI coding
assistants (Claude by Anthropic, Gemini by Google DeepMind and ChatGPT
by OpenAI) were used to develop and refactor the package; the author
directed and reviewed the work and takes full responsibility for it.

<picture>
<source media="(prefers-color-scheme: dark)" srcset="man/figures/rule-dark.svg">
<source media="(prefers-color-scheme: light)" srcset="man/figures/rule-light.svg">
<img src="man/figures/rule-light.svg" alt="" width="100%"> </picture>

<p align="center">

<picture>
<source media="(prefers-color-scheme: dark)" srcset="man/figures/foot-dark.svg">
<source media="(prefers-color-scheme: light)" srcset="man/figures/foot-light.svg">
<img src="man/figures/foot-light.svg" alt="" width="34" height="34">
</picture> <br> MIT license
</p>
