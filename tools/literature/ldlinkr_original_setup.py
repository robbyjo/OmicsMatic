"""Install the four checksum-pinned CRAN releases for LDlinkR validation in private, separate libraries."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import tarfile
import urllib.request

RELEASES = {
    "1.1.2": "ef23b6c0219606d77785d277de3a6e0c698aa2053cbb7956ce537fa549ddcab1",
    "1.2.3": "3cbe6aee8c8657b63bde27cb9e2fe20e96694f47dbbb8ada98d33128c18179d1",
    "1.3.0": "81dbe6817b6bab6c44f1d34f509123e0242360348285d5377624bc831b33832a",
    "1.4.0": "b25380a0897aebe0004ed933e1936c4bc2dcd4fb769417134ac31acdbd373229",
}


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage", required=True, type=Path)
    cli.add_argument("--r", default="R")
    args = cli.parse_args()
    for version, digest in RELEASES.items():
        stage = args.stage.resolve() / version
        library = stage / "lib"
        library.mkdir(parents=True, exist_ok=True)
        archive = stage / f"LDlinkR_{version}.tar.gz"
        if not archive.exists():
            for prefix in ("Archive/LDlinkR/", ""):
                url = "https://cran.r-project.org/src/contrib/" + prefix + archive.name
                try:
                    with urllib.request.urlopen(url, timeout=60) as response:
                        data = response.read()
                except urllib.error.HTTPError as error:
                    if error.code == 404:
                        continue
                    raise
                if hashlib.sha256(data).hexdigest() != digest:
                    raise ValueError(f"CRAN archive SHA-256 mismatch for {version}")
                archive.write_bytes(data)
                break
        if not archive.is_file() or hashlib.sha256(archive.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Restore the published CRAN archive for LDlinkR {version}")
        with tarfile.open(archive) as source:
            description = source.extractfile("LDlinkR/DESCRIPTION").read().decode("utf-8")
            if f"\nVersion: {version}\n" not in description or "\nLicense: GPL (>= 2)\n" not in description:
                raise ValueError(f"Unexpected package metadata for {version}")
        subprocess.run([args.r, "CMD", "INSTALL", "--no-multiarch", "-l", str(library), str(archive)], check=True)


if __name__ == "__main__":
    main()
