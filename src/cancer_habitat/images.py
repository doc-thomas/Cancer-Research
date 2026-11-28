"""Extract physical ROI subregions and map fitted habitats back to images."""

from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt
import SimpleITK as sitk
from skimage.segmentation import slic

from .nifti import read_image, write_image


def file_key(value):
    if not re.fullmatch(r"[A-Za-z0-9_-]+", value):
        raise ValueError(f"Unsupported image output key: {value!r}")
    if re.fullmatch(r"CON|PRN|AUX|NUL|COM[0-9]|LPT[0-9]", value, re.IGNORECASE):
        raise ValueError(f"Reserved image output key: {value!r}")
    return value


def read_cases(path):
    path = Path(path).resolve()
    frame = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = ["case_id", "cohort", "image", "mask"]
    if frame.empty or not set(required).issubset(frame) or frame[required].apply(lambda c: c.str.strip().eq("")).any().any():
        raise ValueError(f"Expected a nonempty case manifest with columns {required}")
    if frame.case_id.str.casefold().duplicated().any():
        raise ValueError("Each case_id must be unique across all cohorts")
    for case in frame.to_dict("records"):
        file_key(case["case_id"])
        for key in ("image", "mask", "support_mask"):
            if case.get(key):
                case[key] = path.parent / case[key]
        yield case


def geometry(image, mask, role):
    if mask.GetDimension() != 3 or mask.GetNumberOfComponentsPerPixel() != 1 or not image.IsSameImageGeometryAs(mask):
        raise ValueError(f"{role} must be a scalar 3D image on the input image grid")


def prepare_case(case, settings):
    image = read_image(case["image"])
    if image.GetDimension() != 3 or image.GetNumberOfComponentsPerPixel() != 1:
        raise ValueError("Select a scalar 3D image before extraction")
    mask = read_image(case["mask"])
    geometry(image, mask, "ROI mask")
    label = settings.get("roi_label")
    mask = (mask > 0) if label is None else (mask == label)
    support = None
    if case.get("support_mask"):
        support = read_image(case["support_mask"])
        geometry(image, support, "Support mask")
        support = support > 0
    image = sitk.Cast(image, sitk.sitkFloat32)
    spacing = settings.get("spacing_mm")
    if spacing is not None:
        if len(spacing) != 3 or not np.isfinite(spacing).all() or not all(v > 0 for v in spacing):
            raise ValueError("spacing_mm must contain positive x, y and z spacing")
        size = [max(1, round((n - 1) * old / new) + 1) for n, old, new in zip(image.GetSize(), image.GetSpacing(), spacing)]
        grid = sitk.Image(size, sitk.sitkFloat32)
        grid.SetOrigin(image.GetOrigin())
        grid.SetDirection(image.GetDirection())
        grid.SetSpacing(spacing)
        image = sitk.Resample(image, grid, sitk.Transform(), sitk.sitkLinear)
        mask = sitk.Resample(mask, grid, sitk.Transform(), sitk.sitkNearestNeighbor)
        if support is not None:
            support = sitk.Resample(support, grid, sitk.Transform(), sitk.sitkNearestNeighbor)
    roi = sitk.GetArrayFromImage(mask).astype(bool)
    if not roi.any():
        raise ValueError("The selected ROI is empty after preprocessing")
    boundary = settings.get("shell_edges_mm", [])
    sampling = np.asarray(image.GetSpacing()[::-1])
    margin = np.ceil(max(boundary, default=0) / sampling).astype(int) + 1
    occupied = np.where(roi)
    start = [max(0, int(p.min()) - int(pad)) for p, pad in zip(occupied, margin)]
    stop = [min(n, int(p.max()) + int(pad) + 1) for n, p, pad in zip(roi.shape, occupied, margin)]
    crop = tuple(slice(lo, hi) for lo, hi in zip(start, stop))
    values = sitk.GetArrayFromImage(image)[crop].copy()
    roi = roi[crop].copy()
    if not np.isfinite(values[roi]).all():
        raise ValueError("Nonfinite intensity inside the ROI")
    normalization = settings.get("normalization", "none")
    if normalization == "roi_zscore":
        level = values[roi]
        std = float(level.std())
        values = (values - level.mean()) / (std if std > 0 else 1.0)
    elif normalization != "none":
        raise ValueError("normalization must be none or roi_zscore")
    support_crop = sitk.GetArrayFromImage(support)[crop].astype(bool) if support is not None else None
    return image, crop, values, roi, support_crop, sampling


def regions(roi, support, sampling, edges):
    yield "roi", roi
    if edges:
        distances = distance_transform_edt(~roi, sampling=sampling)
        previous = 0
        for i, edge in enumerate(edges, start=1):
            ring = (~roi) & (distances > previous) & (distances <= edge)
            if support is not None:
                ring &= support
            yield f"shell_{i}", ring
            previous = edge


def write_labels(array, reference, path):
    result = sitk.GetImageFromArray(array.astype(np.uint32, copy=False))
    result.CopyInformation(reference)
    path.parent.mkdir(parents=True, exist_ok=True)
    write_image(result, path)


def features(values):
    p10, median, p90 = np.percentile(values, (10, 50, 90))
    return {"intensity_mean": float(values.mean()), "intensity_std": float(values.std()),
            "intensity_median": float(median), "intensity_p10": float(p10), "intensity_p90": float(p90)}


def make_radiomics(parameters):
    if parameters is None:
        return None
    try:
        from radiomics.featureextractor import RadiomicsFeatureExtractor
    except ImportError as exc:
        raise ValueError("Install PyRadiomics to use --radiomics-parameters") from exc
    return RadiomicsFeatureExtractor(str(parameters))


def extract_case(case, settings, output, extractor):
    image, crop, values, roi, support, sampling = prepare_case(case, settings)
    voxel_volume = float(np.prod(sampling))
    rows, qc = [], []
    for region, active in regions(roi, support, sampling, settings.get("shell_edges_mm", [])):
        voxels = int(active.sum())
        report = {"case_id": case["case_id"], "region": region, "roi_voxels": voxels}
        if voxels < settings["min_region_voxels"]:
            if region == "roi":
                raise ValueError("The ROI is smaller than min_region_voxels")
            qc.append({**report, "status": "too_small", "subregions": 0})
            continue
        if not np.isfinite(values[active]).all():
            raise ValueError(f"Nonfinite intensity in {region}")
        planned = round(voxels * voxel_volume / settings["target_subregion_mm3"])
        segments = min(voxels, settings["max_segments"], max(settings["min_segments"], planned))
        labels = slic(np.where(active, values, 0), mask=active, n_segments=segments,
                      compactness=settings["compactness"], spacing=sampling, channel_axis=None, start_label=1)
        if not np.array_equal(labels > 0, active):
            raise ValueError(f"SLIC labels do not cover {region} exactly")
        if extractor is not None:
            itk_index = [s.start for s in crop[::-1]]
            patch = sitk.GetImageFromArray(values)
            patch.SetSpacing(image.GetSpacing())
            patch.SetDirection(image.GetDirection())
            patch.SetOrigin(image.TransformIndexToPhysicalPoint(itk_index))
            label_patch = sitk.GetImageFromArray(labels.astype(np.uint32))
            label_patch.CopyInformation(patch)
        ids = np.unique(labels[active])
        for subregion_id in ids:
            selected = labels == subregion_id
            row = {"case_id": case["case_id"], "cohort": case["cohort"], "region": region,
                   "subregion_id": int(subregion_id), "volume_mm3": int(selected.sum()) * voxel_volume}
            row.update(features(values[selected]))
            if extractor is not None:
                result = extractor.execute(patch, label_patch, label=int(subregion_id))
                row.update({name: float(np.asarray(v).item()) for name, v in result.items()
                            if not name.startswith("diagnostics_") and np.asarray(v).size == 1})
            rows.append(row)
        label_volume = np.zeros(image.GetSize()[::-1], dtype=np.uint32)
        label_volume[crop] = labels
        write_labels(label_volume, image, output / "labels" / case["case_id"] / f"{region}.nii.gz")
        qc.append({**report, "status": "ok", "subregions": len(ids)})
    return rows, qc


def extract_manifest(manifest, settings, output, parameters=None):
    edges = settings.get("shell_edges_mm", [])
    if not np.isfinite(edges).all() or any(x <= 0 for x in edges) or sorted(set(edges)) != edges:
        raise ValueError("shell_edges_mm must be positive and strictly increasing")
    for name in ("target_subregion_mm3", "min_region_voxels", "min_segments", "max_segments", "compactness"):
        if not np.isfinite(settings[name]) or settings[name] <= 0:
            raise ValueError(f"{name} must be positive")
    if settings["min_segments"] > settings["max_segments"]:
        raise ValueError("min_segments must not exceed max_segments")
    for name in ("min_region_voxels", "min_segments", "max_segments"):
        if type(settings[name]) is not int:
            raise ValueError(f"{name} must be an integer")
    cases = list(read_cases(manifest))
    extractor = make_radiomics(parameters)
    output.mkdir(parents=True, exist_ok=False)
    all_rows, qc, failures = [], [], []
    for case in cases:
        try:
            rows, audit = extract_case(case, settings, output, extractor)
            all_rows.extend(rows)
            qc.extend(audit)
        except (RuntimeError, ValueError, OSError) as exc:
            failures.append({"case_id": case["case_id"], "error": str(exc)})
    pd.DataFrame(qc).to_csv(output / "qc.csv", index=False)
    if failures:
        pd.DataFrame(failures).to_csv(output / "failures.csv", index=False)
        raise ValueError(f"Extraction failed for {len(failures)} case(s); see failures.csv")
    pd.DataFrame(all_rows).to_csv(output / "subregions.csv", index=False)


def map_habitats(assigned, labels_dir, output):
    for (case, region), group in assigned.groupby(["case_id", "region"], sort=True):
        relative = Path(file_key(case)) / f"{file_key(region)}.nii.gz"
        labels = read_image(labels_dir / relative)
        values = sitk.GetArrayFromImage(labels)
        occupied = np.nonzero(values)
        ids, inverse = np.unique(values[occupied], return_inverse=True)
        mapping = dict(zip(group.subregion_id, group.habitat_id))
        if set(ids) != set(mapping):
            raise ValueError(f"Subregion table differs from label image for {case}/{region}")
        mapped = np.zeros(values.shape, dtype=np.uint32)
        mapped[occupied] = np.array([mapping[i] for i in ids], dtype=np.uint32)[inverse]
        write_labels(mapped, labels, output / relative)
