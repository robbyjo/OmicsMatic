# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent regression and published-table checks for the packaged LDSC-SEG workflow."""

import argparse
import hashlib
import json
from pathlib import Path

from papers import check_papers
from reference import check_models


SOURCES = {
    "P244.xlsx": ("PMC12461026.1/mmc2.xlsx",
                  "a7d1b1f61656657d055d457e97088d2fa64c6e301f563726b6ebb94122ab830e"),
    "P244.xml": ("PMC12461026.1/PMC12461026.1.xml",
                 "250ef7fbc9597963ec0d7314ab4d2953be35ad0df78845173024dcbd652f0b8d"),
    "P150.xlsx": ("PMC11549047.1/41588_2024_1933_MOESM4_ESM.xlsx",
                  "da262037585d3247156b02c3fe2205b00a121c4002bf8f53669b670d0a46b506"),
    "P162.xlsx": ("PMC13447099.1/41588_2026_2704_MOESM4_ESM.xlsx",
                  "57ddbd9a9dcfb5a97d47d4e6fb6f26b7eadd1d6c5598572ca3fdcabf6ad4660a"),
    "P150.xml": ("PMC11549047.1/PMC11549047.1.xml",
                 "4c0034dab25c088fac21ec8e9ce629d76f79665046059e36bd7053bab6777f91"),
    "P162.xml": ("PMC13447099.1/PMC13447099.1.xml",
                 "1f1d4b8eb03a53709a11d3296915ed22763c2cc953b307cbdb5bdc31a925adb5"),
}
BASE = "https://pmc-oa-opendata.s3.amazonaws.com/"


def sha(file):
    with file.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def check_selected(dataset, output, java, jar):
    """Compare unadjusted positive-tail tests on GLEANR leads only."""
    import csv
    import math
    import subprocess
    import sys
    from openpyxl import load_workbook

    book = load_workbook(dataset / "P244.xlsx", read_only=True, data_only=True)
    try:
        sheet = book["Table S5"]
        data = sheet.iter_rows(min_row=2, max_col=10, values_only=True)
        if next(data) != ("Name", "tissue", "mark", "Category", "Factor", "Coefficient",
                          "Coefficient_std_error", "Coefficient_P_value", "global_fdr", "Factor_specific_fdr"):
            raise ValueError("Check P244 Table S5 header")
        values = list(data)
    finally:
        book.close()
    factors = {v[4] for v in values}
    tissues = {v[1] for v in values}
    if (len(values), len(factors), len(tissues), len({(v[4], v[1]) for v in values})) != (6380, 58, 110, 6380):
        raise ValueError("Check factor and tissue completeness in P244")
    source = Path(__file__).with_name("SelectedCoefficients.java")
    request = "".join(f"{i}\t{v[5]}\t{v[6]}\n" for i, v in enumerate(values, 3))
    result = subprocess.run([java, "-cp", jar, source], input=request, text=True, check=True,
                            stdout=subprocess.PIPE, timeout=180)
    worst = relative = 0.
    with (output / "P244-leads.tsv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["row", "factor", "tissue", "name", "z", "p", "reported_p"])
        for i, (v, line) in enumerate(zip(values, result.stdout.splitlines(), strict=True), 3):
            row, z, p = line.split("\t")
            ref = .5 * math.erfc(v[5] / v[6] / math.sqrt(2))
            if (int(row) != i or float(z) != v[5] / v[6] or v[7] <= 0 or
                    not all(math.isclose(float(p), x, rel_tol=1e-11) for x in (ref, v[7]))):
                raise ValueError(f"Review P244 Table S5 row {i}")
            worst = max(worst, abs(float(p) - v[7]))
            relative = max(relative, abs(float(p) - v[7]) / v[7])
            writer.writerow([i, v[4], v[1], v[0], z, p, v[7]])
    print("WARNING. P244 supplies selected leads. Do not recompute family adjustments on this subset.",
          file=sys.stderr)
    return dict(rows=len(values), factors=len(factors), tissues=len(tissues), max_abs_p_error=worst,
                max_relative_p_error=relative, complete_family=False, fdr_recomputed=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--ldsc", required=True, type=Path, help="ldsc.py from an unpacked ldsc 2.0.1 wheel")
    parser.add_argument("--inputs", required=True, type=Path, help="Directory with pinned PMC files")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    pin = sha(jar)
    archive = Path(__file__).resolve().parents[3] / "docs/literature/ldsc-stratified-development/checks.zip"
    if sha(args.ldsc) != "54407516590cfa771be596f0ebc0527ffa5999adb52ef48220c59d3a829884c1":
        raise ValueError("Supply the original ldsc.py script from the unpacked 2.0.1 wheel")
    for name, (relative, digest) in SOURCES.items():
        if sha(args.inputs / name) != digest:
            raise ValueError(f"Check {name} against {BASE}{relative}")
    args.out.mkdir(parents=True)
    models, studies = args.out / "models", args.out / "studies"
    models.mkdir()
    studies.mkdir()
    regression = check_models(models, args.java, jar, args.ldsc, archive)
    audit = check_papers(args.inputs, studies, args.java, jar)
    leads = check_selected(args.inputs, studies, args.java, jar)
    if sha(jar) != pin or any(sha(args.inputs / k) != v[1] for k, v in SOURCES.items()):
        raise ValueError("Package or study input changed during the check")
    result = dict(jar_sha256=pin, archive_sha256=sha(archive), ldsc_script_sha256=sha(args.ldsc),
                  sources={k: dict(url=BASE+v[0], sha256=v[1]) for k, v in SOURCES.items()},
                  regression=regression, published=audit, selected=leads, study_regressions_reproduced=False)
    (args.out / "checked.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print("Verified", regression["models"], "conditional models and", audit["rows"], "complete-family tests and", leads["rows"], "selected leads.")


if __name__ == "__main__":
    main()
