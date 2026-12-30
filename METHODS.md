# Can a cytolytic RNA score improve prediction of complete response?

The two fitted models gave nearly identical probabilities. For these patients, even the most favorable assignment of binary responses could yield at most **0.003851** and **0.004763** nats of mean gain. Both ceilings fall below the internally prespecified 0.010. This diagnostic was added retrospectively. It constrains the fitted predictions on the observed covariates. It cannot exclude useful information in other measurements, models or populations.

## Cohorts and eligibility

One unit is a patient with one pretreatment tumor array. The endpoint is the deposited surgical pathologic complete response (pCR) call. A separate residual cancer burden category including RCB-I is ineligible as a substitute. We cannot readjudicate pathology from these arrays.

| Source and role | Arrays screened | Eligible | pCR / other | Submitted response codes |
|---|---:|---:|---:|---|
| [GSE25055](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25055), fit | 310 | 287 | 52 / 235 | pCR / RD |
| [GSE41998](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41998), primary external test | 279 | 112 | 33 / 79 | Yes / No |
| [GSE32646](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32646), Osaka external check | 115 | 81 | 15 / 66 | pCR / nCR |

[Hatzis et al.](https://pubmed.ncbi.nlm.nih.gov/21558518/) studied neoadjuvant taxane–anthracycline therapy. Training includes 227 MD Anderson and 60 I-SPY cases. Individual treatment sequences are incompletely specified. The primary test uses the paclitaxel arm after doxorubicin and cyclophosphamide in [NCT00455533](https://clinicaltrials.gov/study/NCT00455533). The [Osaka study](https://pubmed.ncbi.nlm.nih.gov/22320227/) used paclitaxel followed by fluorouracil, epirubicin and cyclophosphamide. Recruitment histories support separation. Checking for duplicate GEO accessions and submitter aliases cannot rule out overlap between separately coded participants.

Require age 18–120, binary measured ER, explicitly negative HER2, eligible treatment and a documented binary surgical response. The exact field names and values appear in `SPECS` and `exclusion_flags` in [study.py](study.py). The analysis uses sample-level receptor fields even when a series description calls the cohort HER2-negative. Exclusion reasons overlap.

- GSE25055 lost 23 records. Five lacked binary ER, 19 lacked documented HER2 negativity and four lacked an interpretable outcome.
- GSE41998 lost 167. The treatment restriction removed 138 ixabepilone and 14 unassigned records. There were also 28 HER2-positive and 26 unavailable responses, including 20 coded zero and six blanks. A zero was never interpreted as a negative outcome.
- GSE32646 lost 34 HER2-positive cases. All three cohorts passed the original minimum sizes of 200, 100 and 75 and the respective minimum of 25, 15 and 10 in each response class.

## Measurement and model

The verifier checks exact matrix-to-metadata column order and sorts eligible GSM accessions lexicographically before resampling. It verifies probe-to-gene and Entrez mappings against [GPL96](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL96), [GPL571](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL571) and [GPL570](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL570). Use the released log-scale values directly. Sample value descriptions document [scaled MAS5](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM615096), [RMA](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1030081) and [log₂ MAS5](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM809185), respectively.

Take arithmetic means across four MKI67 probes, across CD3D and CD3E for a T-cell proxy, and across GZMA and PRF1 for the cytolytic feature. Require finite values and positive variance. Standardize each feature using the mean and sample SD of the entire eligible cohort separately. This retrospective step uses external covariate distributions and limits single-patient deployment. Bulk RNA also mixes cell abundance and cellular activity.

The coefficient order is intercept, (age − 55)/10, ER-positive indicator, standardized MKI67, standardized CD3D/CD3E, then standardized GZMA/PRF1 for the augmented model only. Fit by minimizing summed logistic loss plus half the sum of squared slopes, leaving the intercept unpenalized. Use GSE25055 alone. Its fitted cytolytic slope was +0.025053. No external recalibration or tuning was performed.

## Frozen decision and retrospective bound

The original protocol was internally frozen. Both sets of predictions were saved before the original external response scoring. An endpoint parsing correction handled leading unselected blanks in GSE41998 without changing the models or roster. This reproduction reads the public combined matrix including outcome availability and constructs both sets of predictions before scoring. It does not recreate blinding or establish public preregistration.

For each patient subtract augmented log loss from baseline log loss using natural logarithms and probabilities clipped to [10⁻¹², 1 − 10⁻¹²] for loss calculations. Hold both models and transformations fixed. Resample patients jointly across models without stratification 10,000 times per cohort using NumPy PCG64 seeds 840217 and 840218, respectively. Report the 2.5th and 97.5th percentiles using linear interpolation. These intervals condition on the fitted models and scaling.

| External cohort | Mean gain | 95% percentile interval | Maximum mean | Maximum 97.5th percentile |
|---|---:|---:|---:|---:|
| GSE41998 | +0.000512 | −0.000417 to +0.001499 | 0.003851 | 0.004806 |
| GSE32646 | +0.000023 | −0.000802 to +0.000875 | 0.004763 | 0.006180 |

Support requires a positive training slope and lower limit above 0.010. An upper limit below 0.010 weakens the prediction. All other qualified outcomes are inconclusive. **Both tests weakened the meaningful-gain prediction.** Osaka cannot override the primary test. Neither interval establishes a positive gain. AUC and Brier scores in [expected.json](expected.json) are descriptive.

For clipped probabilities b (baseline) and a (augmented), the possible gains are ln(a/b) and ln((1−a)/(1−b)). Take the larger for each patient. The average is the exact unconstrained binary-outcome ceiling. Choosing that same maximizing label per patient maximizes every fixed bootstrap resample simultaneously, including repeated draws. The 97.5th percentile of those resampled maxima bounds the corresponding percentile for every assignment, even allowing event counts outside the protocol. These are retrospective bounds on this sample and resampling scheme, with no population confidence interpretation.

[Prior work on GSE41998, Results and Table S5](https://doi.org/10.1093/bioadv/vbag300) reported added cytolytic information under a different comparison using transcriptome-derived axes. That analysis used 253 responses. Its association test and this fixed-model external gain address different questions. For a new test, check the attainable gain after fixing predictions and before examining outcomes, and evaluate any redesigned model in fresh cohorts.

## Reproduction boundary

This is a Python reproduction from processed public arrays and platform annotations. [inputs.json](inputs.json) pins the six archives. The reference values come from the original assay, model and validation results plus a separate calculation on saved predictions for the bounds. During migration, all selected sample and alias pairs, response labels, design rows and 193 pairs of external predictions matched the original records. Raw CEL processing, pathology review and a new prospective cohort are outside scope. Download data from GEO under its [data-use notice](https://www.ncbi.nlm.nih.gov/geo/info/disclaimer.html). The release contains code and aggregate results only.
