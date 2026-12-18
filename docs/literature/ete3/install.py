# SPDX-License-Identifier: GPL-3.0-or-later
"""Install the ETE 3.1.2 workflow in a new private Linux directory."""
import argparse
import hashlib
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import venv

CHANNEL = "https://conda.anaconda.org/etetoolkit/linux-64/"
PACKAGES = [
    ("clustalo", "clustalo-1.2.4-h4346872_0.tar.bz2",
     "b827a4aa52ca1bdf51c6b841d93462a918982ea732d5816b79b9f20cf1893629"),
    ("statal", "trimal-1.4-h87cb4c3_0.tar.bz2",
     "f7cb56984e052cf5c219957b08b9e3a6499f0813755d72ebed8e5d3789c9b121"),
    ("libargtable2.so.0", "argtable2-2.13-0.tar.bz2",
     "701ef7a975c0cdf4c602fe8fbba5de91b5e85a731676bbf78f4f49536081555b")]
ETE = ("https://files.pythonhosted.org/packages/8d/ec/2273049ca13684998d7b6925d7c13fcd"
       "0b774453860e6f4904d5c4d0ae2d/ete3-3.1.2.tar.gz")
ETE_HASH = "4fc987b8c529889d6608fab1101f1455cb5cbd42722788de6aea9c7d0a8e59e9"


def download(url, digest, tmp):
    data = Path(tmp) / url.rsplit("/", 1)[1]
    with urlopen(url, timeout=120) as response, data.open("xb") as dst:
        shutil.copyfileobj(response, dst)
    if hashlib.sha256(data.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Source hash changed for {data.name}")
    return data


def install(root):
    if sys.platform != "linux" or platform.machine() != "x86_64" or sys.version_info[:2] != (3, 8):
        raise OSError("Use Linux x86-64 and Python 3.8 with venv and pip.")
    if not re.fullmatch(r"[/a-zA-Z0-9._-]+", str(root)):
        raise ValueError("Choose a plain directory path with no whitespace or shell metacharacters.")
    root.mkdir(mode=0o700)
    bindir = root / "bin"
    bindir.mkdir()
    python = root / "env/bin/python"
    venv.create(root / "env", with_pip=True, symlinks=True)
    pip = [str(python), "-m", "pip", "--disable-pip-version-check", "install", "--no-cache-dir"]
    subprocess.run(pip + ["--only-binary=:all:", "pip==24.3.1"], check=True)
    with TemporaryDirectory(dir=root) as tmp:
        for name, package, expected in PACKAGES:
            member = "lib/libargtable2.so.0.1.8" if name.startswith("lib") else "bin/ete3_apps/bin/" + name
            archive = download(CHANNEL + package, expected, tmp)
            dest = bindir / name
            with tarfile.open(archive, "r:bz2") as tar:
                item = tar.getmember(member)
                if not item.isfile():
                    raise ValueError(f"Unexpected member type for {member}")
                with tar.extractfile(item) as src, dest.open("xb") as dst:
                    shutil.copyfileobj(src, dst)
            dest.chmod(0o700)
        src = download(ETE, ETE_HASH, tmp)
        subprocess.run(pip + ["--only-binary=:all:", "setuptools==69.5.1", "wheel==0.43.0", "six==1.16.0",
                               "numpy==1.24.4", "scipy==1.10.1", "PyQt5==5.15.11",
                               "PyQt5-Qt5==5.15.15", "PyQt5-sip==12.15.0"], check=True)
        subprocess.run(pip + ["--no-build-isolation", "--no-deps", str(src)], check=True)
    env = dict(os.environ, LD_LIBRARY_PATH=str(bindir), PYTHONNOUSERSITE="1")
    subprocess.run([bindir / "clustalo", "--version"], env=env, check=True)
    subprocess.run([python, "-c", "import ete3; from ete3 import TextFace; print(ete3.__version__); "
                    "raise SystemExit(ete3.__version__ != '3.1.2')"], env=env, check=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allow-download", action="store_true")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if not args.allow_download:
        parser.exit(3, "SKIP3. No download authorized. Supply an installed runtime or skip.\n")
    try:
        install(args.out.absolute())
    except (ValueError, OSError, subprocess.SubprocessError, KeyError, tarfile.TarError) as exc:
        parser.exit(3, f"SKIP3. {exc}. Check versions, downloads and permissions. "
                       "Retry in a fresh directory or skip ETE.\n")
