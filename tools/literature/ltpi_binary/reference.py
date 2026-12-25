"""Run LTPI 1.0 with an explicit legacy NumPy seed using the authors' archived files."""
import hashlib
from pathlib import Path
import runpy
import sys
from zipfile import ZipFile

ARCHIVE_SHA256 = "8f9c76dcf068aa0490eb97e262a2d50c46dabb876a54d1907ced3e41d50d43cc"


def unpack(archive, directory):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != ARCHIVE_SHA256:
        raise ValueError("Expected LTPI-main.zip from Zenodo record 14531633")
    directory.mkdir()
    with ZipFile(archive) as z:
        for relative in ["LTPI.py", "framework/ltpi_utils.py", "framework/est_maxlikelihood.py",
                         "framework/ghk_algorithm.py", "framework/r2_selection.py",
                         "example/binput.txt", "example/prevalence.txt", "example/qinput.txt",
                         "example/genetic_covariance_bin.txt", "example/genetic_covariance_con.txt"]:
            path = directory / relative
            path.parent.mkdir(exist_ok=True)
            path.write_bytes(z.read("LTPI-main/" + relative))


if __name__ == "__main__":
    import numpy as np
    root, seed, *flags = sys.argv[1:]
    sys.path.insert(0, root)
    sys.argv = [str(Path(root) / "LTPI.py"), *flags]
    np.random.seed(int(seed))
    runpy.run_path(sys.argv[0], run_name="__main__")
