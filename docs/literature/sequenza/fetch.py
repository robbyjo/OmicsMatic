# SPDX-License-Identifier: GPL-3.0-or-later
"""Retrieve the five public, version-pinned inputs for the Sequenza comparisons."""
import argparse
import hashlib
from pathlib import Path
import shutil
import tempfile
import urllib.request

REV = "ff4d27a3d5f78dae7ffa6587943a315dce12d6fe"
CRAN = "https://cran.r-project.org/src/contrib/Archive/sequenza/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
FILES = {
    "sequenza_3.0.0.tar.gz": (CRAN + "sequenza_3.0.0.tar.gz",
                              "038cd9f65aaab83471e9bdcf7b93aa29507055c77d486f9275c7b1c61435818e"),
    "sequenza_2.1.2.tar.gz": (CRAN + "sequenza_2.1.2.tar.gz",
                              "ae074c880dfa3b3e9d3ebead6bd8cbf493b1c1ebd96c5a23e621af8d4d926a38"),
    "P042.xml": (PMC + "PMC12851938.1/PMC12851938.1.xml",
                 "f0afc65188e9145ff67bf07b2368a662d51fa8661da21a7cad0ea07e94230c9d"),
    "P137.xml": (PMC + "PMC12695633.1/PMC12695633.1.xml",
                 "7624e120d8d8c4dedd44a2c9747667ca0122063cd2a0795b72c14cb845420ddc"),
    "P042.zip": ("https://codeload.github.com/RyulKim-Inocras/breast_cancer/zip/" + REV,
                  "799cce68ae4e41fcc2d9d6e21561b1d25e342bb32605c9cc1a84677f670fbb6b"),
}


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(folder):
    for name, (_, expected) in FILES.items():
        if digest(folder / name) != expected:
            raise ValueError("Changed file or incomplete transfer of " + name)


if __name__ == "__main__":
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument("--out", required=True, type=Path)
    dest = a.parse_args().out
    if dest.exists():
        a.error("Choose a new destination")
    with tempfile.TemporaryDirectory(dir=dest.parent) as tmp:
        ready = Path(tmp) / "inputs"
        ready.mkdir()
        for name, (url, _) in FILES.items():
            with urllib.request.urlopen(url, timeout=120) as src, (ready / name).open("xb") as f:
                shutil.copyfileobj(src, f)
        verify(ready)
        ready.rename(dest)
