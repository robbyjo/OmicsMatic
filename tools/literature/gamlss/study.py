#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check P155's public mouse data and fit the released count and survival models.

Use study.py --out NEW [--rscript PATH]. The downloaded scripts are used for
provenance only. reference.R fits the original formulas on the verified data.
Read WARNINGS.md before interpreting the comparisons.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import time
import urllib.error
import urllib.request

COMMIT = "9959035b61bc83ef55df2bc9d73ccb0938ad5daa"
BASE = (f"https://raw.githubusercontent.com/igorchern/jclabcode/{COMMIT}/"
        "RaoEtAlNatureGenetics2025/Fig_1f_2ef_3fg_4abc/")
PINS = {
    "code/Fig4b.r": "ae31d9f73ec78f39164c43a197365a77d5977bb29464c8ab8b8367cb17e4bf04",
    "code/Fig4c.r": "9c9fa5ca5de06b99268913099ed16459c5ccc4bdec8735ad88c86feceaaf050e",
    "data/Fig4b.rdata": "5ca77125d615d10720ee5c188d6ccec9d891506bac7b915b3b9b07f416edb37f",
    "data/Fig4c.rdata": "65d75c8795bbbe256ccd9e0be06b7045393de0d0cf436f8d37b48dc890604ec9",
    "code/Fig2e.r": "752372b06efa7946241b32a7ac377baf58dc49bf5196dd4185c3c22b9d57a3f3",
    "data/Fig2e.rdata": "038f41c5e3a1f9b4044ca3336091d74b8d66669b568f5d46881040d47cbb460a"
}
NOTES = """# Read before using the P155 controls

**Use only a directory with PASS in metadata.json.** Retry failed checks in a
fresh directory. Review versions.tsv and warnings.tsv. The authors did not
specify exact runtime versions.

* Fig4b.r fits NBI. The Poisson fit checks the family named in the caption.
  All four NBI fits reach the Poisson density threshold. Do not interpret
  the raw summary's dispersion estimates, standard errors or tests.
* Fig4c.r uses the supplied right-censored Surv object. Four time values
  differ from raw follow-up. Use the exported time and event columns.
* Fig2e has 13 observations per group despite the 46 and 40 in id.group.
  The check uses survdiff on the observed rows with all events, following
  the released script. It does not establish the Methods' Wilcoxon result.
* These mouse data check model calculations only. No plot, global multiple
  testing procedure or biological conclusion is reproduced.
"""


def skip(message):
    print(message, file=sys.stderr)
    sys.exit(3)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch(name, expected, out):
    request = urllib.request.Request(BASE + name, headers={"User-Agent": "OmicsMatic-P155"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                payload = response.read(65536)
            break
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            if attempt == 2:
                skip(f"SKIP3. Cannot download {name}. Check GitHub access and retry in a new folder. {exc}")
            time.sleep(attempt + 1)
    if hashlib.sha256(payload).hexdigest() != expected:
        raise ValueError(f"Unexpected SHA-256 for {name}. Check the pinned commit before retrying")
    with (out / name).open("xb") as handle:
        handle.write(payload)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="New directory for source files and control tables")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    runner = shutil.which(args.rscript)
    if runner is None:
        skip("SKIP3. Supply --rscript PATH to an installation of R with gamlss, gamlss.dist, gamlss.data, gamlss.cens and survival.")
    reference = Path(__file__).resolve().with_name("reference.R")
    if not reference.is_file():
        skip("SKIP3. Restore reference.R alongside study.py before retrying.")
    out = args.out.resolve()
    out.mkdir(parents=True)
    (out / "WARNINGS.md").write_text(NOTES, encoding="utf-8", newline="\n")
    for folder in ("code", "data"):
        (out / folder).mkdir()
    for name, expected in PINS.items():
        fetch(name, expected, out)
    if any(digest(out / name) != expected for name, expected in PINS.items()):
        raise ValueError("An input changed before fitting")
    env = dict(os.environ, TMP=str(out), TEMP=str(out), TMPDIR=str(out), LC_ALL="C", LANG="C",
               OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    result = subprocess.run([str(Path(runner).resolve()), "--vanilla", reference, out], cwd=out, env=env)
    if result.returncode == 3:
        skip("SKIP3. Install the R packages listed in the diagnostic for the specified Rscript and rerun in a new directory.")
    if result.returncode:
        raise ValueError("The R check failed. Review the R diagnostics and installed versions")
    if any(digest(out / name) != expected for name, expected in PINS.items()):
        raise ValueError("An input changed while fitting")
    tables = {file.relative_to(out).as_posix(): digest(file) for file in sorted(out.rglob("*.tsv"))}
    if set(tables) != {name + ".tsv" for name in (
            "Fig2e", "Fig4b", "Fig4c", "fits", "estimates", "fitted", "km", "logrank", "versions", "warnings")}:
        raise ValueError("Incomplete model outputs")
    metadata = dict(status="PASS", study="P155", doi="10.1038/s41588-025-02389-7",
                    commit=COMMIT, base_url=BASE, input_sha256=PINS, table_sha256=tables,
                    reference_sha256=digest(reference), study_sha256=digest(Path(__file__)),
                    fits=12, nbi_boundary_inference=False)
    with (out / "metadata.json").open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(metadata, handle, indent=2)
        handle.write("\n")
    print("PASS. Verified six pinned study files and twelve fits plus KM and log-rank controls. Review WARNINGS.md.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        print(f"FAIL2. {error}. Check the inputs and runtime and retry in a new folder.", file=sys.stderr)
        sys.exit(2)
