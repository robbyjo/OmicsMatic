#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare the optional pathfindR 1.6.4 search JAR and versioned control data."""
import argparse
import hashlib
from io import BytesIO
import json
from pathlib import Path
import sys
import tarfile
from urllib.request import urlopen
from urllib.error import URLError

PACKAGES = {
    "pathfindR": ("1.6.4", "fe48e9389c67a0279ec16fb54cf19f5572b02d503d4b945fcd7d4cced9301590", (
        "inst/java/ActiveSubnetworkSearch.jar", "R/active_snw_functions.R", "R/core_functions.R",
        "R/enrichment_functions.R")),
    "pathfindR.data": ("1.1.2", "d4a5f63c47392b47ad9615b5dc01e349ac8e54e025dac7d4028477589eb3115c", (
        "R/sysdata.rda", "data/RA_input.rda", "data/kegg_genes.rda", "data/kegg_descriptions.rda",
        "data/go_all_genes.rda", "data/reactome_genes.rda", "data/reactome_descriptions.rda")),
}


def prepare(archives, destination):
    if destination.exists():
        raise ValueError("Choose a new output directory")
    payload = {}
    provenance = {}
    for package, (version, digest, members) in PACKAGES.items():
        name = f"{package}_{version}.tar.gz"
        url = f"https://cran.r-project.org/src/contrib/Archive/{package}/{name}"
        if archives:
            raw = (archives / name).read_bytes()
        else:
            with urlopen(url, timeout=120) as response:
                raw = response.read(5_000_000)
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError("Check the exact CRAN release and checksum for " + name)
        with tarfile.open(fileobj=BytesIO(raw), mode="r:gz") as tar:
            for member in ("DESCRIPTION", "LICENSE", *members):
                key = package + "/" + member
                info = tar.getmember(key)
                if not info.isfile():
                    raise ValueError("Expected regular archive member " + key)
                payload[key] = tar.extractfile(info).read()
        provenance[name] = dict(url=url, sha256=digest, bytes=len(raw))
    hashes = {key: hashlib.sha256(data).hexdigest() for key, data in payload.items()}
    destination.mkdir()
    for key, data in payload.items():
        target = destination / key
        target.parent.mkdir(parents=True, exist_ok=True)
        with target.open("xb") as f:
            f.write(data)
    with (destination / "prepared.json").open("x", encoding="utf-8") as f:
        json.dump(dict(archives=provenance, members=hashes), f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--archives", type=Path, help="Directory of the two original release archives")
    source.add_argument("--download", action="store_true", help="Download both pinned archives from CRAN")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        prepare(args.archives, args.out)
    except (FileNotFoundError, PermissionError, URLError, TimeoutError) as exc:
        print("SKIP3. Restore both archives or enable download and choose a writable folder."
              " Skip search until prepared.json exists.", exc, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, tarfile.TarError) as exc:
        print("FAIL2. Inspect the release and retry in a fresh directory.", exc, file=sys.stderr)
        sys.exit(2)
    print("Prepared search and reference files in", args.out)
