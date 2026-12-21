#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Download the pinned public R052 study inputs into a new directory."""
import argparse
import hashlib
from pathlib import Path
import urllib.request
import time
from http.client import HTTPException
from study import PINS

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12081281.1/"
CATALOG = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90503001-GCST90504000/"


def download(directory):
    # Validate every response before opening any output files.
    data = {}
    for name, (size, digest, _) in PINS.items():
        base = CATALOG + name.split(".")[0] + "/" if name.startswith("GCST") else PMC
        request = urllib.request.Request(base + name, headers={"User-Agent": "OmicsMatic-literature-verification"})
        for attempt in range(3):
            try:
                with urllib.request.urlopen(request, timeout=90) as response:
                    raw = response.read(size + 1)
                break
            except (OSError, HTTPException) as exc:
                if attempt == 2:
                    raise OSError(f"Cannot download {name}. {exc}") from exc
                time.sleep(2 ** attempt)
        if len(raw) != size or hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"Unexpected content for {name}. Retrieve the exact version listed in study.py.")
        data[name] = raw
    directory.mkdir(parents=True)
    for name, content in data.items():
        with (directory / name).open("xb") as stream:
            stream.write(content)
    print(f"Verified {len(data)} originals in {directory}")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True, metavar="NEW")
    dest = cli.parse_args().out
    if dest.exists():
        cli.exit(2, "FAIL2. Use a new directory or run study.py with existing references.\n")
    try:
        download(dest)
    except (OSError, TimeoutError) as exc:
        cli.exit(3, f"SKIP3. {exc}. Check network and write access or supply local references to study.py.\n")
    except ValueError as exc:
        cli.exit(2, f"FAIL2. {exc}\n")
