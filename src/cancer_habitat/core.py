"""Fit regional habitat models and apply a frozen model to subregions."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import multivariate_normal
from sklearn.mixture import GaussianMixture
from sklearn.preprocessing import StandardScaler


KEYS = ["case_id", "cohort", "region", "subregion_id", "volume_mm3"]
ASSIGNMENT_COLUMNS = ["habitat_id", "assignment_probability"]


def read_subregions(path, case_column="case_id", cohort_column="cohort"):
    aliases = {case_column: "case_id", cohort_column: "cohort"}
    if len(aliases) != 2:
        raise ValueError("Case and cohort columns must be distinct")
    frame = pd.read_csv(path, dtype={case_column: str, cohort_column: str, "region": str})
    frame = frame.rename(columns=aliases)
    if frame.empty or frame.columns.has_duplicates or not set(KEYS).issubset(frame):
        raise ValueError(f"Expected a nonempty table with columns {KEYS}")
    for name in KEYS[:3]:
        if frame[name].isna().any() or frame[name].str.strip().eq("").any():
            raise ValueError(f"Blank {name} in feature table")
    ids = pd.to_numeric(frame.subregion_id, errors="raise").to_numpy(dtype=float)
    volumes = pd.to_numeric(frame.volume_mm3, errors="raise").to_numpy(dtype=float)
    if not np.isfinite(ids).all() or (ids < 1).any() or (ids % 1 != 0).any() or (ids > np.iinfo(np.int32).max).any():
        raise ValueError("Subregion IDs must be positive 32-bit integers")
    if not np.isfinite(volumes).all() or (volumes <= 0).any():
        raise ValueError("Subregion volumes must be finite and positive")
    frame["subregion_id"], frame["volume_mm3"] = ids.astype(np.int32), volumes
    if frame.duplicated(["case_id", "region", "subregion_id"]).any():
        raise ValueError("A case-region-subregion key is duplicated")
    if frame.groupby("case_id").cohort.nunique().gt(1).any():
        raise ValueError("A case appears in multiple cohorts")
    return frame.sort_values(["case_id", "region", "subregion_id"]).reset_index(drop=True)


def feature_matrix(frame, names):
    missing = set(names) - set(frame)
    if missing:
        raise ValueError(f"Missing model features: {sorted(missing)}")
    values = frame[names].apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise ValueError("Model features must be finite")
    return values


def fit_habitats(frame, settings):
    names = settings["features"]
    if not names or len(set(names)) != len(names) or set(names) & set(KEYS + ASSIGNMENT_COLUMNS):
        raise ValueError("Specify a nonempty, unique list of numeric feature columns")
    anchor = names.index(settings["anchor_feature"])
    components = settings["components"]
    if not isinstance(components, int) or isinstance(components, bool) or components < 2:
        raise ValueError("At least two GMM components are required")
    training = frame.loc[frame.cohort.eq(settings["training_cohort"])]
    regions = sorted(frame.region.unique())
    models = {}
    for region in regions:
        group = training.loc[training.region.eq(region)]
        if len(group) < components:
            raise ValueError(f"Insufficient training subregions in {region}")
        x = feature_matrix(group, names)
        if len(np.unique(x, axis=0)) < components:
            raise ValueError(f"Too few distinct training feature vectors in {region}")
        scale = StandardScaler().fit(x)
        gmm = GaussianMixture(
            n_components=components, covariance_type="full", random_state=settings["seed"],
            n_init=settings["n_init"], reg_covar=settings["reg_covar"], max_iter=settings["max_iter"],
        ).fit(scale.transform(x))
        if not gmm.converged_:
            raise ValueError(f"GMM failed to converge in {region}")
        order = sorted(range(components), key=lambda i: (gmm.means_[i, anchor], *gmm.means_[i]))
        models[region] = {
            "center": scale.mean_.tolist(), "scale": scale.scale_.tolist(),
            "weights": gmm.weights_[order].tolist(), "means": gmm.means_[order].tolist(),
            "covariances": gmm.covariances_[order].tolist(),
            "training_cases": int(group.case_id.nunique()), "training_subregions": len(group),
        }
    return {"schema_version": 1, "feature_names": names, "settings": settings, "regions": models}


def assign_habitats(frame, model):
    if model.get("schema_version") != 1:
        raise ValueError("Unsupported habitat model schema")
    missing = set(frame.region) - model["regions"].keys()
    if missing:
        raise ValueError(f"No fitted model for regions: {sorted(missing)}")
    assigned = []
    for region, group in frame.groupby("region", sort=True):
        m = model["regions"][region]
        z = (feature_matrix(group, model["feature_names"]) - m["center"]) / m["scale"]
        joint = np.column_stack([
            np.log(weight) + multivariate_normal.logpdf(z, mean=mean, cov=covariance)
            for weight, mean, covariance in zip(m["weights"], m["means"], m["covariances"], strict=True)
        ])
        posterior = np.exp(joint - logsumexp(joint, axis=1, keepdims=True))
        if not np.isfinite(posterior).all():
            raise ValueError(f"Nonfinite posterior probabilities in {region}")
        assigned.append(group.assign(habitat_id=posterior.argmax(axis=1) + 1, assignment_probability=posterior.max(axis=1)))
    return pd.concat(assigned, ignore_index=True).sort_values(["case_id", "region", "subregion_id"])


def aggregate_habitats(assigned, model):
    rows = []
    for (case, cohort, region), group in assigned.groupby(["case_id", "cohort", "region"], sort=True):
        count = len(group)
        volume = float(group.volume_mm3.sum())
        by_class = group.groupby("habitat_id").volume_mm3.agg(["size", "sum"])
        for habitat_id in range(1, len(model["regions"][region]["weights"]) + 1):
            n, mm3 = by_class.loc[habitat_id] if habitat_id in by_class.index else (0, 0.0)
            rows.append({
                "case_id": case, "cohort": cohort, "region": region, "habitat_id": habitat_id,
                "subregion_count": int(n), "subregion_count_fraction": n / count,
                "volume_mm3": mm3, "volume_fraction": mm3 / volume,
                "classified_subregion_count": count, "classified_volume_mm3": volume,
            })
    return pd.DataFrame(rows)


def write_model(path, model):
    with Path(path).open("x", encoding="utf-8") as stream:
        json.dump(model, stream, indent=2, allow_nan=False)
        stream.write("\n")
