"""Rebuild two frozen ridge models and test attainable and observed pCR gains."""
import csv
import gzip
import re
from collections import Counter
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Spec:
    screened: int
    eligible: int
    platform: str
    processing: str
    alias: str
    age: str
    er: str
    her2: str
    endpoint: str
    codes: tuple
    floor: int


SPECS = {
    "GSE25055": Spec(310, 287, "GPL96", "MAS5 algorithm", "sample id", "age_years",
                     "er_status_ihc", "her2_status", "pathologic_response_pcr_rd", ("RD", "pCR"), 25),
    "GSE41998": Spec(279, 112, "GPL571", "RMA background", "specimen name", "age",
                     "er", "her2stat", "pcr", ("No", "Yes"), 15),
    "GSE32646": Spec(115, 81, "GPL570", "MAS 5.0", "!Sample_title", "age", "er status ihc",
                     "her2 status fish", "pathologic response pcr ncr", ("nCR", "pCR"), 10),
}
PROBES = {
    "205488_at": ("GZMA", "3001"), "214617_at": ("PRF1", "5551"),
    "213539_at": ("CD3D", "915"), "205456_at": ("CD3E", "916"),
    **{f"21202{i}_s_at": ("MKI67", "4288") for i in range(4)},
}
SEEDS = {"GSE41998": 840217, "GSE32646": 840218}
MARGIN = 0.010
ROLES = ("proliferation", "t_cell_proxy", "cytolytic")


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def validate_probes(path):
    mapped = {}
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        for line in stream:
            probe, _, rest = line.partition("\t")
            if probe in PROBES:
                require(probe not in mapped, "Duplicate platform annotation")
                mapped[probe] = tuple(rest.split("\t")[1:3])
    require(mapped == PROBES, "Platform annotation disagrees with the eight-probe panel")


def table(path, spec):
    # Some response fields start with blanks. Read field labels by column.
    clinical = [{} for _ in range(spec.screened)]
    arrays = {}
    simple = {"!Sample_title", "!Sample_geo_accession", "!Sample_molecule_ch1",
              "!Sample_platform_id", "!Sample_data_processing"}
    with gzip.open(path, "rt", encoding="utf-8-sig") as stream:
        for line in stream:
            tag = line.partition("\t")[0].strip()
            if tag == "!series_matrix_table_begin":
                break
            if tag not in simple | {"!Sample_characteristics_ch1"}:
                continue
            fields = next(csv.reader([line], delimiter="\t"))[1:]
            for record, field in zip(clinical, fields, strict=True):
                if not field:
                    continue
                if tag in simple:
                    key, value = tag, field
                else:
                    key, _, value = field.partition(":")
                require(key not in record, "Repeated sample characteristic")
                record[key] = value.strip()
        else:
            raise ValueError("Missing matrix")
        ids = [record["!Sample_geo_accession"] for record in clinical]
        require(len(set(ids)) == len(ids) and all(re.fullmatch(r"GSM\d+", s) for s in ids),
                "Invalid or duplicate GEO accessions")
        require(next(csv.reader([next(stream)], delimiter="\t")) == ["ID_REF", *ids],
                "Clinical and assay columns do not agree")
        for line in stream:
            if line.startswith("!series_matrix_table_end"):
                break
            name = line.partition("\t")[0].strip('"')
            if name in PROBES:
                require(name not in arrays, "Duplicated expression probe")
                arrays[name] = next(csv.reader([line], delimiter="\t"))[1:]
                require(len(arrays[name]) == len(ids), "Ragged expression row")
        else:
            raise ValueError("Truncated matrix")
    require(arrays.keys() == PROBES.keys(), "Incomplete probe coverage")
    return ids, clinical, arrays


def exclusion_flags(record, spec):
    age = record[spec.age]
    er = record[spec.er]
    return {
        "age": not (re.fullmatch(r"\d+(?:\.\d+)?", age) and 18 <= float(age) <= 120),
        "er": er not in (("N", "P") if spec.platform == "GPL96" else ("negative", "positive")),
        "her2": record[spec.her2] != ("N" if spec.platform == "GPL96" else "negative"),
        "arm": spec.platform == "GPL571" and record.get("treatment arm") != "Paclitaxel",
        "response": record.get(spec.endpoint) not in spec.codes,
    }


def cohort(files, series):
    spec = SPECS[series]
    validate_probes(files[f"{spec.platform}.annot.gz"])
    ids, records, arrays = table(files[f"{series}_series_matrix.txt.gz"], spec)
    aliases = [row[spec.alias].removeprefix("Breast cancer tumor ") for row in records]
    require(all(aliases) and len(set(aliases)) == len(ids), "Missing or repeated submitter alias")
    if spec.alias == "!Sample_title":
        require(all(re.fullmatch(r"OU-\d+", a) for a in aliases), "Unexpected sample title")
    excluded = Counter()
    selected = []
    for i in sorted(range(len(ids)), key=ids.__getitem__):
        row = records[i]
        flags = exclusion_flags(row, spec)
        excluded.update(flags)
        if any(flags.values()):
            continue
        require(row["!Sample_molecule_ch1"] == "total RNA" and row["!Sample_platform_id"] == spec.platform
                and spec.processing in row["!Sample_data_processing"], "RNA assay verification failed")
        selected.append(i)
    require(len(selected) == spec.eligible, "Eligibility count changed")
    raw = np.array([[float(arrays[p][i]) for p in PROBES] for i in selected])
    require(np.isfinite(raw).all(), "Nonfinite expression in a selected sample")
    features = np.column_stack([raw[:, cols].mean(axis=1) for cols in
                                (slice(4, 8), slice(2, 4), slice(0, 2))])
    center, sd = features.mean(axis=0), features.std(axis=0, ddof=1)
    require(np.all(sd > 0) and np.isfinite(sd).all(), "Degenerate composite")
    age = [(float(records[i][spec.age]) - 55) / 10 for i in selected]
    er = [records[i][spec.er] in {"positive", "P"} for i in selected]
    x = np.column_stack((np.ones(len(selected)), age, er, (features - center) / sd))
    require(np.linalg.matrix_rank(x) == x.shape[1], "Rank deficient design")
    codes = [records[i][spec.endpoint] for i in selected]
    qc = dict(screened=len(ids), eligible=len(selected), excluded=len(ids)-len(selected),
              overlapping_exclusions=dict(excluded), platform=spec.platform, finite_values=int(raw.size),
              composite_mean=dict(zip(ROLES, center.tolist())),
              composite_sample_sd=dict(zip(ROLES, sd.tolist())))
    return x, codes, [(ids[i], aliases[i]) for i in selected], qc


def outcomes(series, codes):
    spec = SPECS[series]
    y = np.array([spec.codes.index(code) for code in codes])
    count = int(y.sum())
    require(min(count, len(y) - count) >= spec.floor, "Inconclusive due to insufficient cases")
    return y, dict(n=len(y), pcr=count, non_pcr=len(y) - count)


def logistic(eta):
    return np.exp(-np.logaddexp(0, -eta))


def fit(x, y):
    penalty = np.eye(x.shape[1])
    penalty[0, 0] = 0
    beta = np.zeros(x.shape[1])
    for _ in range(100):
        p = logistic(x @ beta)
        gradient = x.T @ (p - y) + penalty @ beta
        if np.max(np.abs(gradient)) <= 1e-9:
            return beta
        hessian = x.T @ ((p * (1 - p))[:, None] * x) + penalty
        beta -= np.linalg.solve(hessian, gradient)
    raise ValueError("Ridge fit did not converge")


def metrics(y, p):
    q = np.clip(p, 1e-12, 1 - 1e-12)
    loss = -np.where(y, np.log(q), np.log1p(-q))
    diff = p[y == 1, None] - p[None, y == 0]
    auc = ((diff > 0).sum() + 0.5 * (diff == 0).sum()) / diff.size
    return loss, dict(log_loss=float(loss.mean()), brier=float(np.mean((y-p)**2)), auc=float(auc))


def ceiling(baseline, augmented):
    b, a = (np.clip(p, 1e-12, 1 - 1e-12) for p in (baseline, augmented))
    return np.maximum(np.log(a) - np.log(b), np.log1p(-a) - np.log1p(-b))


def decision(low, high, slope):
    if high < MARGIN:
        return "weakened"
    return "supported" if slope > 0 and low > MARGIN else "inconclusive"


def score(series, codes, baseline, augmented, slope):
    seed = SEEDS[series]
    best = ceiling(baseline, augmented)
    y, counts = outcomes(series, codes)
    base_loss, base = metrics(y, baseline)
    full_loss, full = metrics(y, augmented)
    observed = base_loss - full_loss
    require(np.all(observed <= best + 1e-14), "Outcome bound violated")
    indices = np.random.Generator(np.random.PCG64(seed)).integers(len(y), size=(10_000, len(y)))
    interval = np.quantile(observed[indices].mean(axis=1), [0.025, 0.975], method="linear").tolist()
    upper = float(np.quantile(best[indices].mean(axis=1), 0.975, method="linear"))
    return dict(**counts, seed=seed, baseline=base, augmented=full,
                log_loss_improvement=float(observed.mean()), interval_95=interval,
                verdict=decision(*interval, slope),
                retrospective=dict(maximum_possible_mean=float(best.mean()),
                                   maximum_bootstrap_upper=upper, upper_below_margin=upper < MARGIN))


def run(files, progress):
    data = {}
    for j, series in enumerate(SPECS):
        progress(0.24*j, f"Checking {series} eligibility, eight probe mappings and RNA scaling")
        data[series] = cohort(files, series)
    keys = [key for _, _, patients, _ in data.values() for key in patients]
    require(all(len(set(ids)) == len(keys) for ids in zip(*keys)), "Shared samples or aliases")
    progress(0.73, "Fitting ridge models in GSE25055 and predicting both external cohorts")
    x, codes, _, _ = data["GSE25055"]
    y, development = outcomes("GSE25055", codes)
    baseline, augmented = fit(x[:, :-1], y), fit(x, y)
    predictions = {s: (logistic(data[s][0][:, :-1] @ baseline), logistic(data[s][0] @ augmented))
                   for s in SEEDS}
    results = {}
    for j, series in enumerate(SEEDS):
        progress(0.80 + 0.10*j, f"Scoring {series} observed and attainable gains in 10,000 resamples")
        results[series] = score(series, data[series][1], *predictions[series], augmented[-1])
    progress(1.0, "Both external comparisons complete")
    return dict(assays={s: data[s][3] for s in data}, development=development,
                baseline_coefficients=baseline.tolist(), augmented_coefficients=augmented.tolist(),
                meaningful_gain_nats=MARGIN, primary_verdict=results["GSE41998"]["verdict"],
                cohorts=results)
