"""Compare the original 0.5 HMM with a packaged adapter on two authors' examples.

Run under the original 0.5 Python. Working outputs include ancient sample identifiers.
Keep those outputs on the approved host. The JSON contains technical assertions only.
"""
import argparse
import contextlib
import hashlib
import importlib.metadata
import json
from pathlib import Path
import subprocess
import sys

from ancIBD.run import hapBLOCK_chroms
import numpy as np


PACKAGE_SHA = "3a28d083197f39b2179c4cfeac5701958119778d756e4140ae6b281501ec281f"
SOURCE_REVISION = "78787ce133de03f47cc32ebb2d853d2d0bf3f050"
CH20_SHA = "18f51a6f1ff2713299eefd6f9ebf2f9dd5b2d656c4a2263d024270c60b54f7e4"
PAIR = ("I12440", "I12438")  # Pair printed in the release's original unit test.
COLUMNS = ["Start", "End", "StartM", "EndM", "length", "lengthM", "ch", "iid1", "iid2"]


def digest(path):
    result = hashlib.sha256()
    with path.open("rb") as handle:
        for part in iter(lambda: handle.read(1024 * 1024), b""):
            result.update(part)
    return result.hexdigest()


def invoke(jar, root, path, chromosome, minimum, label, first=PAIR[0], af="variants/AF_ALL"):
    out = root / (label + ".packaged")
    with (root / (label + ".cli.log")).open("x") as log:
        status = subprocess.run([
            "java", "-Xmx512m", "-jar", str(jar), "ancibd", "pair", "--python", sys.executable,
            "--hdf5", str(path), "--chrom", str(chromosome), "--iid1", first, "--iid2", PAIR[1],
            "--af-column", af, "--min-cm", str(minimum), "--out", str(out),
        ], stdout=log, stderr=subprocess.STDOUT).returncode
    return status, out


def positive(jar, root, path, chromosome, minimum, label):
    suffix = str(chromosome) + ".h5"
    if not path.name.endswith(suffix):
        raise ValueError("The original HDF5 loader requires a chromosome suffix")
    with (root / (label + ".original.log")).open("x") as log, contextlib.redirect_stdout(log):
        original = hapBLOCK_chroms(
            folder_in=str(path)[:-len(suffix)], iids=list(PAIR), run_iids=[PAIR], ch=chromosome,
            l_model="h5", e_model="haploid_gl", h_model="FiveStateScaled", t_model="standard",
            p_model="hapROH", p_col="variants/AF_ALL", ibd_in=1, ibd_out=10, ibd_jump=400,
            min_cm=minimum, cutoff_post=0.99, max_gap=0.0075, processes=1,
        )
    if list(original.columns) != COLUMNS:
        raise ValueError("Unexpected original segment schema")
    direct = root / (label + ".original.tsv")
    original.to_csv(direct, sep="\t", index=False)
    status, out = invoke(jar, root, path, chromosome, minimum, label)
    if status:
        raise ValueError("Packaged positive control failed: " + label)
    same = direct.read_bytes() == (out / "results" / "segments.tsv").read_bytes()
    case = {"original_and_packaged_bytes_identical": same, "nonempty_original": not original.empty,
            "original_columns_checked": COLUMNS, "explicit_af_dataset": "variants/AF_ALL",
            "minimum_cm": minimum, "adapter_exit": status}
    if chromosome == 3:
        case["release_numerical_assertion_passed"] = bool(
            not original.empty and np.isclose(original["lengthM"].max(), 0.658, atol=0.01))
        if not case["release_numerical_assertion_passed"]:
            raise ValueError("The independently published release unit-test assertion failed")
    if not same:
        raise ValueError("Original and packaged TSVs differ")
    return case


def negative(jar, root, path, label, **arguments):
    status, out = invoke(jar, root, path, 20, 8, label, **arguments)
    case = {"exit": status, "results_absent": not (out / "results").exists(),
            "warning_present": (out / "WARNINGS.md").is_file()}
    if status != 2 or not case["results_absent"] or not case["warning_present"]:
        raise ValueError("Fail-closed control did not reject the invalid input: " + label)
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "h5-chr3", "h5-chr20", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    root.mkdir(mode=0o700)
    jar = args.jar.resolve()
    chr3, chr20 = args.h5_chr3.resolve(), args.h5_chr20.resolve()
    if importlib.metadata.version("ancIBD") != "0.5" or digest(chr20) != CH20_SHA:
        raise ValueError("Unexpected release or chromosome 20 author fixture")
    cases = {"chromosome3_release_test": positive(jar, root, chr3, 3, 6, "chr3"),
             "chromosome20_author_hdf5": positive(jar, root, chr20, 20, 8, "chr20"),
             "missing_iid": negative(jar, root, chr20, "invalid_iid", first="NO_SUCH_CONTROL_IID"),
             "missing_af": negative(jar, root, chr20, "invalid_af", af="variants/NO_SUCH_CONTROL_AF")}
    receipt = {"original_release": "0.5", "source_archive_sha256": PACKAGE_SHA,
               "source_release_commit": SOURCE_REVISION, "license": "GPLv3",
               "upstream_unit_test": "https://github.com/hringbauer/ancIBD/blob/" + SOURCE_REVISION +
                                     "/notebook/tests/unit_tests.ipynb",
               "packaged_jar_sha256": digest(jar), "cases": cases,
               "comparison": "Exact TSV bytes, including row order and all nine release columns. "
                             "The chromosome 3 check independently applies the published lengthM assertion. "
                             "The controls qualify one-autosome ordered-pair inference."}
    (root / "ORIGINAL-PAIR.json").write_text(json.dumps(receipt, indent=2) + "\n")


if __name__ == "__main__":
    main()
