#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify P155's published files and generate eight independent nlme controls.

Use study.py --out NEW [--rscript PATH] with R and nlme installed. The downloaded
scripts are provenance only. reference.R fits the original formulas using the
verified data. See WARNINGS.md in the result directory for scope and limitations.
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
    "code/Fig2f.r": "3f0e28313faa7b47ed570f16333459f3081263bee384a4e7bd3ac7e8caa3ae5a",
    "code/Fig3g.r": "d765f65278e904e255024c47cdcbdb07c1d54f39861bfd6861bbf8941dc679ee",
    "code/Fig4a.r": "3e79b5a81ee83c1d03a155dfd1ad3328ad612b635fc9654c2a0ca66429199d7f",
    "data/Fig2f.rdata": "d14286e26bebd70662d297d4ba05efc927a05bdb91539e4f88616d84c759e0ac",
    "data/Fig3g.rdata": "d80aa206c4e08b818af7ec5ee4b98bb18621df5f1b310ef6ed194cb58764a691",
    "data/Fig4a.rdata": "23aeb503458ffab716e17e71c6c03b328d1e4e38e031dc8508ccd22a00076ab2",
}
NOTES = """# P155 validation limits

**Use these tables only when metadata.json reports PASS.** A partial directory
after a failed check must be replaced by running the check in a new directory.

* The measurements are from mice. Use the authors' figure filenames for alignment.
  The growth-curve Methods reference different panel numbers. The study's nlme
  version is unspecified. See runtime.tsv for the verification versions.
* The scripts use REML by default. Fig2f refits both models by ML for the likelihood
  ratio. The extra ML fits for Fig3g and Fig4a are validation controls.
* Fig3g uses the released design and the first five columns of K. No search for a
  time lag by AIC is reproduced. Fig4a uses a random slope and group-by-day columns.
  Its plotting code uses exp(linear predictor) + 1. The exports stay on log1p scale.
* The paper describes an iterative bootstrap to address left truncation. The
  released growth scripts do not supply that algorithm. No bootstrap or Bonferroni
  inference is inferred from the separate glht contrasts. Use the released REML
  model tables for the corresponding glht checks.
* summary.lme adjusts standard errors for ML by default. fixed.tsv preserves those
  t tables, while covariance.tsv preserves vcov(fit) directly.
"""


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
                sys.exit(f"SKIP3. Cannot download {name}. Check GitHub access and retry in a new folder. {exc}")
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
        sys.exit("SKIP3. Supply --rscript PATH to an installation of R with the nlme package.")
    reference = Path(__file__).resolve().with_name("reference.R")
    if not reference.is_file():
        sys.exit("SKIP3. Restore reference.R alongside study.py before retrying.")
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
        sys.exit("SKIP3. Install nlme for the specified Rscript and rerun in a new directory.")
    if result.returncode:
        raise ValueError("The nlme check failed. Review the R diagnostics and installed versions")
    if any(digest(out / name) != expected for name, expected in PINS.items()):
        raise ValueError("An input changed while fitting")
    tables = {file.relative_to(out).as_posix(): digest(file) for file in sorted(out.rglob("*.tsv"))}
    if sum(key.endswith("/fit.tsv") for key in tables) != 8 or "lrt.tsv" not in tables:
        raise ValueError("Incomplete model outputs")
    metadata = dict(status="PASS", study="P155", doi="10.1038/s41588-025-02389-7",
                    commit=COMMIT, base_url=BASE, input_sha256=PINS, table_sha256=tables,
                    reference_sha256=digest(reference), study_sha256=digest(Path(__file__)),
                    fits=8, bootstrap_reproduced=False, lag_search_reproduced=False)
    with (out / "metadata.json").open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(metadata, handle, indent=2)
        handle.write("\n")
    print("PASS. Verified six pinned study files and eight nlme fits. Review WARNINGS.md.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        sys.exit(f"FAIL2. {error}. Check the inputs and runtime and retry in a new folder.")
