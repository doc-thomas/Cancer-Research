# Imaging habitat analysis

This package partitions a three-dimensional region of interest (ROI) into SLIC subregions, measures their features and groups them into habitats. Image extraction and habitat fitting are separate commands. The same workflow applies to any scalar 3D image with a defined ROI and already aligned inputs. It does not require an organ or diagnosis field.

## Run the synthetic example

From this directory, use a Python 3.11 or later environment:

```sh
python -m pip install -e '.[image]'
python examples/make_phantoms.py demo/images
habitat extract --cases demo/images/cases.csv --config examples/phantom.toml --out demo/extract
habitat fit --features demo/extract/subregions.csv --config examples/phantom.toml --model demo/model.json
habitat transform --features demo/extract/subregions.csv --model demo/model.json --labels-dir demo/extract/labels --out demo/result
```

The example values are for the generated phantoms. Set the imaging and model parameters independently for each application. A run uses new output paths so that an earlier result cannot be overwritten.

## Inputs and outputs

| Step | Input | Output |
|---|---|---|
| `extract` | Case manifest, scalar 3D NIfTI images, aligned masks and extraction settings | One SLIC label map per case and region, a long subregion feature table and a QC table |
| `fit` | Subregion feature table and fit settings | JSON with the scaler, GMM parameters, component order and feature order for each region |
| `transform` | A compatible feature table and the fitted JSON | Subregion assignments, per-case habitat fractions and optional NIfTI habitat maps |

The case manifest uses `case_id,cohort,image,mask`, with optional `support_mask` to clip the external shells. Paths are relative to the manifest location or absolute. Use one row per case for a single scalar image run. The image and masks must already share physical geometry. `spacing_mm` optionally resamples the image and masks to a common grid. Set `roi_label` when selecting a specific mask label. Omit `shell_edges_mm` for ROI-only analysis. Shell distances are in millimetres, and consecutive shells are nonoverlapping.

On Windows, NIfTI paths containing non-ASCII characters are staged through a temporary directory before being passed to SimpleITK. If your system temporary directory also contains non-ASCII characters, set `HABITAT_TEMP_DIR` to an existing ASCII-only directory.

The default feature set contains intensity summaries and physical subregion volume. To extract additional radiomics, install PyRadiomics in a supported environment and pass your own YAML or JSON file to `extract --radiomics-parameters`. The v1 quick start uses the intensity summaries. For texture-based models, configure the feature column names returned by the chosen extraction settings. [PyRadiomics parameters](https://pyradiomics.readthedocs.io/en/latest/customization.html)

To start from an existing feature table, install with `python -m pip install -e .` and run `fit` and `transform` directly. The required columns are `case_id,cohort,region,subregion_id,volume_mm3` and the configured numeric features. Use `--case-column` and `--cohort-column` to map different names. Supply the same measurement and feature definitions when applying a model to a new cohort. Provide aligned label maps from `extract` if you also want spatial outputs.

The fitter estimates the scaler and the GMM using only the configured training cohort. Component IDs are ordered by the configured anchor feature. The case summary reports both the fraction of classified subregions and the fraction of classified volume. Their denominators are recorded as `classified_subregion_count` and `classified_volume_mm3`. A small shell may be absent and is reported in QC. An extraction error yields a failure log and a nonzero exit status.

Published example inputs are generated from code. Study data, fitted parameters and study-specific settings belong outside the source package.
