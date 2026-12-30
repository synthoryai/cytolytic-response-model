# How much could two RNA markers improve prediction?

For these patients and fitted probabilities, adding GZMA and PRF1 changed breast cancer response predictions too little to reach the planned gain under any assignment of binary outcomes.

[Interactive article](https://synthoryai.github.io/cytolytic-response-model/) · [Methods and decisions](METHODS.md) · [Full verification runs](https://github.com/synthoryai/cytolytic-response-model/actions/workflows/verify.yml) · [CSV](docs/estimates.csv) · [JSON](docs/evidence.json)

## Study

We trained two ridge logistic models in GSE25055 (287 patients, 52 complete responses). Both used age, estrogen receptor status, MKI67 and CD3D/CD3E. One added mean log expression of GZMA and PRF1. Validation used retrospective HER2-negative subsets of two other cohorts.

There were 33 complete responses among 112 patients in GSE41998 and 15 among 81 in GSE32646. After fitting on 287 patients, observed log-loss gains were +0.000512 nats per patient in 112 patients and +0.000023 in 81. Both 95% intervals included zero. The prespecified gain was +0.010. Both tests weakened the planned gain hypothesis.

For these exact patients and predictions, no assignment of binary outcomes could yield that mean gain. The small effect constrains these models. It cannot settle whether cytolytic activity is useful in a different model or assay. Cohort-level standardization also limits individual deployment. An earlier association analysis used a different comparison.

## Reproduce

**Processed-data reproduction** · 287 training patients · 112 and 81 external patients

The run rebuilds cohort-specific preprocessing, the two ridge models, predictions, bootstrap intervals and a retrospective feasibility bound. The validation cohorts use their own predictor distributions for scaling.

Inputs include three GEO series matrices and three platform annotation files. [Manifest](inputs.json) · [Reference answers](expected.json) · [Study implementation](study.py)

Use 64-bit CPython 3.13.5. The example below uses Windows PowerShell.

```powershell
git clone https://github.com/synthoryai/cytolytic-response-model.git
cd cytolytic-response-model
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: -r requirements.txt
.\.venv\Scripts\python.exe reproduce.py
```

On Linux or macOS, use the same clone and directory, followed by

```sh
python3.13 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: -r requirements.txt
.venv/bin/python reproduce.py
```

In an activated 3.13 environment the full command is `python reproduce.py`. Input transfer is 103.4 MB from public sources, plus the Python environment. Allow up to 2 GB of working disk space and 4 GB of available RAM as planning estimates. Runtime depends on download speed. Allow several minutes. No token or model API is required.

The command checks the inputs and calculates new results before reading out agreement. It compares keys, order, counts, categories and decisions exactly and uses absolute tolerance 1e-12 and relative tolerance 0 for floating-point estimates. It exits with a failure on drift. Field counts include metadata. They do not measure confidence in a biological conclusion.

Open `work/report/index.html` for your calculation and its CSV, JSON and verification receipt. Prior successful outputs are moved out of the current report on rerun. Downloaded files in `work/cache` are checked again before use. To run from empty storage use a new clone. The [published figure](https://synthoryai.github.io/cytolytic-response-model/) reads only the reviewed reference data at build time.

## Test and inspect

Run `python -m unittest -v` for offline regression tests and `python build_page.py` to rebuild the published page. Check `git diff --exit-code -- docs`. GitHub Actions performs the full calculation on a fresh runner and stores only aggregate outputs. Open a successful run to download its reproduction artifact and see the exact source revision.

## Interpretation

For baseline probability b and augmented probability a, take the larger of ln(a/b) and ln((1−a)/(1−b)) per patient, then average. The ceilings are 0.003851 and 0.004763. Even the upper 97.5th percentiles of these ceilings over the same 10,000 paired resamples were 0.004806 and 0.006180. The original verdict stands. This diagnostic was retrospective.

Freeze a new model and check its attainable improvement before revealing outcomes in new validation cohorts.

Synthory conducted a secondary analysis with internal AI review. The numerical check does not validate the upstream research process or establish a clinical decision rule. Original investigators and data providers retain credit for the studies linked below. Follow each provider’s terms for access and reuse.

- [Hatzis et al. · neoadjuvant chemotherapy, training cohort and response definition](https://pubmed.ncbi.nlm.nih.gov/21558518/)
- [GSE25055 · Development cohort · taxane and anthracycline chemotherapy](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE25055)
- [Saura et al. · randomized trial, paclitaxel subgroup](https://pmc.ncbi.nlm.nih.gov/articles/PMC3720631/)
- [GSE41998 · First test · pretreatment breast biopsies](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE41998)
- [Miyake et al. · paclitaxel followed by FEC](https://pubmed.ncbi.nlm.nih.gov/22320227/)
- [GSE32646 · Second test · preoperative chemotherapy cohort](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE32646)
- [Rooney et al. · cytolytic RNA signature](https://pmc.ncbi.nlm.nih.gov/articles/PMC4856474/)
- [Chiu · association analysis in GSE41998](https://doi.org/10.1093/bioadv/vbag300)
