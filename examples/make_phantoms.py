"""Create artificial image/ROI pairs for the quick start."""

import argparse
import csv
from pathlib import Path

import numpy as np
import SimpleITK as sitk

from cancer_habitat.nifti import write_image


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    root = parser.parse_args().output
    root.mkdir(parents=True, exist_ok=False)
    coordinates = np.indices((28, 34, 38), dtype=float)
    z, y, x = coordinates
    rng = np.random.default_rng(819)
    rows = []
    for i in range(5):
        case = f"phantom_{i + 1}"
        shift = (i - 2) / 3
        radius = ((z - 13) / 6) ** 2 + ((y - 17 + shift) / 8) ** 2 + ((x - 19) / 9) ** 2
        roi = radius <= 1
        intensity = 3 * np.sin(y / 5) + 8 * (x >= 19 + shift) - 2 * radius + rng.normal(0, 0.4, x.shape)
        image = sitk.GetImageFromArray(intensity.astype(np.float32))
        image.SetSpacing((1.1, 1.4, 2.2))
        image.SetOrigin((10.0, -15.0, 20.0))
        mask = sitk.GetImageFromArray(roi.astype(np.uint8))
        mask.CopyInformation(image)
        image_name, mask_name = f"{case}_image.nii.gz", f"{case}_roi.nii.gz"
        write_image(image, root / image_name)
        write_image(mask, root / mask_name)
        rows.append((case, "training" if i < 3 else "validation", image_name, mask_name))
    with (root / "cases.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(("case_id", "cohort", "image", "mask"))
        writer.writerows(rows)


if __name__ == "__main__":
    main()
