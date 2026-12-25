# SPDX-License-Identifier: GPL-3.0-or-later
"""Retrieve only the EPICC author's tagged tables and analysis script. Never execute downloaded code."""
from pathlib import Path
from urllib.request import Request, urlopen
from hashlib import sha256
import argparse

# Lakatos et al., doi:10.1038/s41588-025-02349-1, Zenodo 10.5281/zenodo.16599726.
ROOT = "https://raw.githubusercontent.com/elakatos/EPICC_immune_analysis/1d5bfff4f311dec7d08b5456e2bb6b29ea93e13e/"
FILES = {
    "wgs.txt": ("EPICC_example/Burden/Burden_master_table.allsample.txt",
                "c0e6a25735db702cbeb77755a9e5f894811514680df63cbc62aeb9b06e311cb8"),
    "ffpe.txt": ("EPICC_example/Burden/Burden_master_table.allsample.FFPE.txt",
                "c04f4f36ba4b43b921b9c01579f3ad8481fa0a0e15acab7c01d4ec91efa11976"),
    "study.R": ("5.fig.intra-tumour_differences.R",
                "4d511fadec9cea0ec2acef45b4f2a0f7e128f3211f0198bb9219822ae2a980ff"),
}


def verify(directory, download=False):
    for name, (path, digest) in FILES.items():
        file = directory/name
        if download and not file.exists():
            with urlopen(Request(ROOT+path, headers={"User-Agent": "OmicsMatic-study-regression"}), timeout=90) as response:
                data = response.read(1024*1024)
            if sha256(data).hexdigest() != digest:
                raise ValueError(f"Unexpected download checksum for {name}. Check the source revision")
            with file.open("xb") as stream:
                stream.write(data)
        if sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Restore an unmodified {name} from the recorded source")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    args.directory.mkdir()
    verify(args.directory, download=True)
    print("Verified both burden tables and the source script")
