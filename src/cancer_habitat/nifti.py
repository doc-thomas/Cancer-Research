"""NIfTI file I/O, including Unicode paths on Windows."""

import os
from pathlib import Path
import shutil
from tempfile import TemporaryDirectory

import SimpleITK as sitk


def temporary_nifti(path):
    name = path.name.lower()
    if name.endswith(".nii.gz"):
        return "volume.nii.gz"
    if name.endswith(".nii"):
        return "volume.nii"
    raise ValueError("Expected a .nii or .nii.gz file")


def read_image(path):
    path = Path(path)
    if os.name != "nt" or str(path.resolve()).isascii():
        return sitk.ReadImage(str(path))
    with TemporaryDirectory(dir=os.environ.get("HABITAT_TEMP_DIR")) as folder:
        temporary = Path(folder) / temporary_nifti(path)
        if not str(temporary).isascii():
            raise ValueError("Set HABITAT_TEMP_DIR to an ASCII-only temporary directory")
        shutil.copyfile(path, temporary)
        return sitk.ReadImage(str(temporary))


def write_image(image, path):
    path = Path(path)
    if os.name != "nt" or str(path.resolve()).isascii():
        sitk.WriteImage(image, str(path), useCompression=True)
        return
    with TemporaryDirectory(dir=os.environ.get("HABITAT_TEMP_DIR")) as folder:
        temporary = Path(folder) / temporary_nifti(path)
        if not str(temporary).isascii():
            raise ValueError("Set HABITAT_TEMP_DIR to an ASCII-only temporary directory")
        sitk.WriteImage(image, str(temporary), useCompression=True)
        shutil.copyfile(temporary, path)
