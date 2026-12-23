# MastroLab 0.99.1

## Changes in results

- `testContrast()`, `testANOVA()`, and `assessRobustness()` take the batches as
  categories with `covariates = "batch"`, also when they are numbered. Batches
  1, 2, and 3 entered as one linear trend before, so that a test over three or
  more numbered batches was only partly adjusted for them. Such a test should be
  repeated. A test whose numbered batches are confounded with the group, or
  leave no residual degrees of freedom, now stops, as it already did for batches
  stored as text. Any other numeric covariate enters as one linear trend:
  numbered categories, such as plates, need `factor()`.
- The same functions handle covariates whose numbers are very large, very
  small, or far above their own spread, such as a date, a time, a year, a cell
  count, or a concentration in mol/L. `testANOVA()` could stop for them or leave
  features without a test. `testContrast()` could refuse a date written as a
  number, such as `20250301`, as confounded with the group, give inexact
  p-values and, for features with missing values, a wrong fold change or no
  test. The results for covariates such as age stay the same.
- Drift correction stops when the numbers in `injectionOrder` start with a date,
  such as `20250301080000`, and jump where it changes within a batch. The drift
  curve was fitted to injections that seemed far apart before, and part of the
  drift stayed in the data. Such a correction should be repeated. The message
  says how to give positions in the run instead (1, 2, 3, and so on).
- `correctDrift(method = "linear")`, the straight lines of `plotFeatureOrder()`,
  and the trend of the internal standards in `qcMetrics()` keep their slope when
  the numbers of the run order are large compared with the length of the run,
  such as `20250301001` to `20250301048`. The slope was lost without a message
  before, and the drift stayed in the data.
- `correctDrift(method = "loess")` limits the noise that the fitted curve adds
  to the corrected values. Where pooled QCs are few or unevenly placed, the fit
  uses a local line or a wider span until the variance of the curve is at most
  `maxNoiseGain` times the variance of one QC measurement (1 by default). A
  warning counts these fits and names the longest stretch of the run without a
  pooled QC. `maxNoiseGain = Inf` restores the previous fit.
- The default reference of `normalizeSamples()`, and of `transformValues()`
  with `"vsn"` or `"atnv"`, leaves out dilution QCs as well as blanks. So do
  the offset that `"log"` learns for a table with zeros and
  `featureSubset = "complete"`. The detection filter of `"median"`,
  `"totalSum"`, and `"mstus"`, which counted every sample before, leaves out
  both. Values change only for tables with such injections. When only dilution
  QCs hold zeros, `"log"` adds no offset and sets these zeros to `NA` with a
  warning.
- `normalizeSamples(method = "eigenMS")` runs separately in each ion mode.
- `normalizeSamples(method = "lipidClassIS")` sets a value to `NA` when no
  internal standard of its lipid class was measured in the sample. Such values
  were left uncorrected before.
- `imputeMissing(method = "hybrid")` fits sub-methods that learn from other
  features, such as `"minDet"` or `"qrilc"`, on the full table instead of on
  their own part of the features. The default sub-methods give the same values
  as before.
- `transformValues()` with `"clr"` or `"alr"` stops when the table holds
  negative values, which were replaced like zeros before. The replacement of
  zeros keeps the total of each sample and derives its detection limits without
  the dilution QCs. With `zeroMethod = "cmultRepl"`, both methods therefore stop
  for a table with zeros and dilution QCs, as they already did for a table with
  zeros and blanks.
- `assessTransformation()` marks `"clr"` and `"alr"` as not compatible with
  fold changes, because their differences are log-ratios. With the default
  `goal = "foldChange"`, `assessPipelines()` no longer suggests a pipeline that
  uses them.
- `testContrast(method = "wilcoxon")` keeps features whose confidence interval
  cannot be computed in the adjustment for multiple testing. Their adjusted
  p-value was `NA` before. A strong increase in a comparison of 50 or more
  samples or pairs keeps its very small p-value, which could be inexact or
  exactly 0 before.
- `filterFeatures()` with thresholds of its own applies the dilution rule only
  when `minDilutionCor` is given. `filterFeatures(x, maxRSD = 30)` also excluded
  features whose signal falls with the concentration of the dilution QCs before.
- `filterFeatures()` refuses `group` without `minStudyDetection`. Next to
  another threshold, such a `group` had no effect on which features were
  excluded. Without one, the features flagged by `qcMetrics()` were kept. Later
  tests were reported as using the group labels in both cases.
- `qcMetrics()` gives no blank ratio, with a note, for a feature whose blanks
  hold only values above the limit of quantification. The ratio was 0 before, as
  for a clean blank.
- `assessPipelines()` compares the normalization step alone with a measured
  dilution factor, so that drift and batch correction do not count as
  normalization. The calibration of the samples within `"vsn"` and `"clr"`
  counts as normalization. No pipeline is named when the data cannot separate
  the candidates from the reference pipeline.
- `assessImputation()` measures the gain of each method against `"median"`
  instead of `"min"` when missing values show no relation to low intensity. The
  margin becomes narrower, so that a more accurate method can be suggested in
  place of a simpler one. Its `correlationError` uses features from the whole
  table instead of the first 40 masked ones. The reference pipeline of
  `assessPipelines()` also imputes with `"median"`.
- The cross-validation and permutation statistics of `fitPLSDA()` can change
  for three or more groups, because the iterative fit in each fold starts closer
  to its solution. The model itself, its VIP values, and models of two groups
  stay the same.
- `scaleFeatures(method = "center")` stops when a feature has no value in the
  samples that define its center, by default the study samples. The other values
  of such a feature became `NaN` before.
- `scaleFeatures(method = "none")` no longer marks a layer as scaled, so that
  the layer can still be scaled later.

## New features

- `testDetection()` has a new argument, `batch`. With `batch = "batch"`,
  Fisher's exact test compares the groups within each batch, so that a feature
  detected less often in one batch does not count as a difference between
  groups that are uneven over the batches.
- `normalizeSamples()` and `assessNormalization()` compare the symmetry factors
  of the study samples between the study groups. A strong difference suggests a
  change that runs mostly in one direction in one group, which biases
  normalization factors that assume balanced change. A second check covers the
  case in which a large part of the features shifts together while the symmetry
  factors stay near 1. Neither check changes a factor or a ranking. After
  `assessNormalization()`, `plotSymmetry(byGroup = TRUE)` shows the factors by
  group, and `methodsText()` reports a strong difference.
- `assessRobustness()` reports the median rank correlation of the pipelines and
  the median Jaccard index of their significant sets in place of the effective
  number of pipelines. For contrasts it adds `vibrationRatio`, the range of an
  effect across the pipelines relative to the width of its confidence interval.
  Pairs of pipelines without a defined correlation are `NA`.
- `listMethods()` has a new argument, `batch`, and `checkData()` judges which
  methods can run by the batch column that it is given, and stops if this
  column does not exist. Batch correction was listed as unavailable before if
  the column had another name than `batch`.
- `readMsdial()` keeps the annotation columns of the MS-DIAL export in
  `rowData(x)`.

## Messages and warnings

- `testContrast()`, `testANOVA()`, and `assessRobustness()` report how each
  covariate entered the model, for example "`batch` (4 categories), `age`
  (linear trend)". When covariates repeat each other, such as the batch and the
  day of measurement, the message names those to leave out instead of the group.
  Infinite values of a covariate are named with their samples.
- `testContrast()`, `testANOVA()`, `testDetection()`, and `assessRobustness()`
  say so when the compared samples come from several batches and the batch is
  not taken into account.
- `qcMetrics()` counts the flagged features by rule. `filterFeatures()` counts
  the features that failed only a detection rule and refers to
  `testDetection()`, because a metabolite present in one group only can be
  among them.
- A step that stops for too few features states how many are excluded and that
  the reasons are in `rowData(x)$excludedReason`.
- `correctDrift()` and `correctBatch()` name the way forward for a table without
  an injection order and for a study with a single batch.
- `checkData()` raises fewer false alarms about the run order in studies with
  several small batches, and refers to `listMethods(x = x)` for the reason why
  a method cannot run.
- `normalizeSamples()` also checks the symmetry factors of single samples after
  `"totalSum"` and `"mstus"`.
- `normalizeSamples()` and `transformValues(method = "vsn")` set blanks with too
  few usable values to `NA` and name them in a warning. Most of these methods
  stopped before. `"nomis"` and `"ccmn"` report internal standards without
  usable values.
- `transformValues(method = "vsn")` no longer passes on the warning of the vsn
  package about features without a value in the samples outside the fit.
- `transformValues(method = "glog")` warns when it estimates its parameter from
  the study samples because fewer than three pooled QCs are available.
- The warning about a second normalization covers
  `transformValues(method = "alr")` as well and no longer appears after
  `normalizeSamples(method = "none")`.
- `assessDrift()` includes the warning "NaNs produced" of its trend smoother in
  the summary of numerical warnings.

## Figures

- `plotFeatureOrder()` draws the LOESS curve that `correctDrift()` removed.
- `plotDetection()` stays readable in large groups: above 12 samples in a group
  the frames carry no number, and above 24 points replace the squares. The
  numbers of its color bar no longer overlap for large counts.
- `plotRunOrder()` shows the batches in the order of the run instead of the
  alphabet. When the run order starts again in every batch, they follow the
  sample table.
- `plotFeatureOrder()`, `plotRLA()`, `plotInternalStandards()`, and
  `plotAssessmentRLE()` place the batches one after the other when the run order
  starts again in every batch. The batches were drawn on top of each other
  before.
- `plotFeatureOrder()` follows the factor levels of the group column, so that a
  group has the same color and place as in the other figures.
- `saveFigure()` reports the exact pixel size of PNG and TIFF files. For a
  composed figure, it names relative widths or heights that are text, infinite,
  or all zero, instead of calling the figure too small.

## Bug fixes and performance

- `testContrast()` and `testANOVA()` accept covariates with unused factor
  levels, ordered factors, and levels such as `"Plate-1"`. These stopped with an
  error before.
- `testContrast(method = "limma")` with `block` also tests features with fewer
  than three complete pairs when each group has at least two unpaired subjects.
  The result of such a design has no column `nCompletePairs`.
- `imputeMissing(method = "halfMin")` accepts a zero in a feature without
  missing values on a log layer with an offset.
- `testANOVA(method = "kruskal")` names its own method when it refuses
  `covariates`.
- `fitPLSDA()` and `fitOPLSDA()` with one sample per block state when no
  permutation p-value can reach 0.05. Such models were reported as overfitted
  before.
- `embedTSNE()` accepts the largest valid `perplexity`, and its message states
  this limit.
- `plotData()` returns the tables of nested patchwork figures.
- `testDetection()` and `methodsText()` write p-values below 0.0001 with an
  exponent.
- `suggested()` returns the suggestion of the assessment that ran last, also
  when an assessment is repeated.
- `methodsText()` names the seed of PLS-DA, OPLS-DA, t-SNE, and UMAP models, and
  no longer names a layer "NA" for an embedding of PCA scores.
- `reportResults()` writes DOIs as `https://doi.org` links and shows feature
  names that contain `<` in full. `reportResults()`, `reportQC()`, and
  `reportAssessment()` accept a file name without an extension. They stopped
  after writing the file before.
- `assessDrift()` takes less time on runs with several batches.

## Documentation

- In the README, the help examples, and the tutorials, `"limma"` comparisons of
  a study with several batches include the batch in the model. The README and
  "Getting started with MastroLab" also follow `testContrast()` with
  `testDetection()`.
- The help page of `normalizeSamples()` explains how to read a comparison of
  `"pqn"` with `"mdfc"` after a symmetry warning.
- The method cards of `"clr"` and `"alr"` state that their differences are
  log-ratios and not fold changes.
- "Getting started with MastroLab" describes how to proceed without an injection
  order and with a single batch.
- The package is listed under the biocViews term `DataImport`.

# MastroLab 0.99.0

Initial Bioconductor submission of MastroLab, an R package for metabolomics
data processing, quality control, statistical analysis, and reporting.

## Data object, import, and quality control

- `MastroExperiment()` extends `SingleCellExperiment` and
  `SummarizedExperiment` to store assay layers, sample and feature metadata,
  value-status labels, synchronized internal standards, and append-only
  provenance.
- Importers read spreadsheets and text tables with `readTable()` and
  `readTemplate()`. `asMastro()` wraps `SummarizedExperiment` objects,
  including those returned by `xcms::quantify()`. Dedicated readers support
  MS-DIAL with `readMsdial()`, MZmine with `readMzmine()`, and MetaboAnalyst
  CSV files with `readMetaboanalyst()`; `exportMetaboanalyst()` writes them.
- `combineIonModes()` combines positive and negative ion modes while keeping
  mode-specific processing separate.
- `checkData()` inventories sample roles, batches, injection order, internal
  standards, measured factors, and design balance. `qcMetrics()` computes
  pooled-QC RSD, D-ratio, blank ratio, dilution correlation, and detection
  rates.
- `filterFeatures()` and `filterSamples()` flag excluded entries without
  deleting raw intensities, and exclusions can be audited or reversed.

## Method registry and processing

- Registers 68 processing methods across six stages: 9 for drift correction,
  7 for batch correction, 15 for sample normalization, 12 for transformation,
  17 for imputation, and 8 for scaling.
- `listMethods()` gives every method its `qcRequirement` tier. The four tiers
  are `"none"`, `"optional"`, `"qcOrStudy"`, and `"required"`. Of the 68
  methods, 59 work without pooled QC samples, including 2 through an explicit
  `fitOn = "study"`.
- `methodInfo()` displays curated method cards covering assumptions, data
  requirements, internal-standard handling, evidence grade, and references.
- `mastroPipeline()` defines and `pretreat()` runs reproducible multi-step
  pipelines while enforcing input-scale and step-order rules.
- On study samples without pooled QCs, `"linear"` drift correction reports
  the expected group-difference loss from the run order, warns above 10%, and
  refuses a run order that is severely confounded with the groups. Curve
  drift smoothers require pooled QCs.

## Label-free method assessment

- `assessDrift()`, `assessNormalization()` (with a measured dilution factor
  such as osmolality), and `assessImputation()` (without detection-limit
  censoring) compare candidate methods on the user's data without using group
  labels and name a method when both halves of the resamples agree.
- `assessBatch()`, `assessTransformation()`, `assessScaling()`, and
  `assessNormalization()` without a measured factor show diagnostic numbers
  only and name no method.
- `assessPipelines()` compares multi-step candidate pipelines under held-out
  QC criteria and optional external dilution factors.
- `diagnoseMissingness()` tests for intensity-dependent missingness before
  imputation.
- `checkData()` and `assessDrift()` report a descriptive per-batch summary of
  study-sample run-order association without a drift verdict when pooled QCs
  are absent.

## Statistical analysis, multivariate models, and robustness

- `testContrast()` tests declared group comparisons with `limma`, Welch
  t-tests, or Wilcoxon rank-sum tests, supporting covariates and blocking for
  repeated measures. `testANOVA()` fits multi-group omnibus models, and
  `testDetection()` compares detection rates between groups.
- By default, univariate tests skip scaled and imputed layers so group
  comparisons test transformed, unfilled values, unless another layer is
  requested with `from`.
- `fitPCA()` performs unsupervised ordination with SVD or NIPALS and optional
  passive QC projection. `fitPLSDA()` and `fitOPLSDA()` run repeated
  stratified cross-validation with in-fold scaling and whole-procedure
  permutation testing. `embedUMAP()` and `embedTSNE()` provide exploratory
  non-linear embeddings.
- `assessRobustness()` reruns a declared comparison across a user-specified
  or assessed set of processing pipelines and reports per-feature significance
  consistency, partial-conjunction p-values, and Janus sign reversals.

## Figures, Methods text, and reports

- Provides dedicated plotting functions for quality control, method
  assessment, group comparisons, multivariate models, and robustness analyses
  sharing one set of options (`?figureOptions`), six styles, and
  colorblind-safe palettes (`mastroPalette()`, `themeMastro()`).
- `figureSpec()`, `setFigureDefaults()`, and `saveFigure()` size and export
  figures to journal column widths as PDF, SVG, EPS, PNG, or TIFF.
  `plotData()` returns the underlying table of any plot.
- `methodsText()` generates a provenance-backed Methods paragraph with a
  SHA-256 pipeline digest and BibTeX references from what was run.
- `reportQC()`, `reportAssessment()`, and `reportResults()` assemble
  self-contained HTML reports.
