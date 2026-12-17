# SPDX-License-Identifier: GPL-3.0-or-later
"""Numerical checks only. Supply the unmodified public sources listed in population-diversity.md."""
import argparse
import csv
from hashlib import sha256
from itertools import combinations
import json
import math
from pathlib import Path
import runpy
import subprocess
import tempfile
import warnings
import xml.etree.ElementTree as ET

import numpy as np

PINS = {
    "p109.xml": "ddb4ebf0e06bd316f81b0f5dc36492f936c780b17170af20dce7817240f5f6a3",
    "genomics.py": "a203a8dac5cd028718669a0561f5c19c238c4fc48b40419d695f9e379a019d1a",
    "popgenWindows.py": "58be253a0652251041c69b97c67a497d73c7bd1dbeab40a20c07938db53c5b4b",
}


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def check(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify(a, root):
    for name, pin in PINS.items():
        check(digest(a.source / name) == pin, "Check source " + name)
    upstream = runpy.run_path(str(a.source / "genomics.py"))
    methods = "".join(ET.parse(a.source / "p109.xml").getroot().itertext())
    check("genomics_general" in methods and "vcftools" in methods, "Study attribution")

    def cli(name, mode, text, *opts, code=0):
        path, out = root / (name + ".tsv"), root / name
        if text is not None:
            path.write_text(text, encoding="utf-8")
        cmd = [a.java, "-jar", a.jar, "population-diversity", mode, "--input", path,
               "--out", out, *opts, "--no-config", "--no-log"]
        p = subprocess.run(cmd, cwd=root, timeout=90, capture_output=True)
        check(p.returncode == code, (name, p.returncode, p.stdout[-800:], p.stderr[-800:]))
        if code:
            check((b"SKIP3" if code == 3 else b"FAIL2") in p.stderr, name)
            check(not any((out / x).exists() for x in ["populations.tsv", "pairs.tsv"]), name)
        return out

    rng = np.random.default_rng(109)
    groups = np.array(list("ABCBACBCB"))
    labels = list(dict.fromkeys(groups.tolist()))
    complete = {"complete": rng.integers(0, 4, (9, 53)), "fixed": np.zeros((9, 8), int),
                "split": np.repeat(np.arange(3)[np.searchsorted(labels, groups), None], 13, axis=1)}
    all_windows = dict(complete)
    for name, prob in [("some", 0.2), ("many", 0.66), ("none", 1.0)]:
        data = rng.integers(0, 4, (9, 37))
        data[rng.random(data.shape) < prob] = -1
        all_windows[name] = data

    def make_input(matrices, counts):
        header = labels if counts else [f"{g}:copy{i}" for i, g in enumerate(groups)]
        lines = ["\t".join(["window", "site", *header])]
        for name, matrix in matrices.items():
            for i, col in enumerate(matrix.T):
                if counts:
                    values = [",".join(map(str, np.bincount(col[groups == g], minlength=4))) for g in labels]
                else:
                    values = [str(n) if n >= 0 else "." for n in col]
                lines.append("\t".join([name, str(i), *values]))
        return "\n".join(lines) + "\n"

    errors, missing = [], 0

    def compare(value, ref):
        nonlocal missing
        if np.isnan(ref):
            check(value == "NA", (value, ref))
            missing += 1
        else:
            check(math.isclose(float(value), ref, abs_tol=1e-13, rel_tol=1e-12), (value, ref))
            errors.append(abs(float(value) - float(ref)))

    profiles = {}
    for name, mode, matrices, minimum, fraction in [
            ("default", "windows", all_windows, 1, 0.01),
            ("sites", "windows", all_windows, 5, 0.01),
            ("threshold", "windows", all_windows, 3, 0.5),
            ("high", "windows", all_windows, 3, 0.7),
            ("counts", "counts", complete, 1, 0.01)]:
        out = cli(name, mode, make_input(matrices, mode == "counts"),
                  "--min-sites", str(minimum), "--min-data", str(fraction))
        pop = rows(out / "populations.tsv")
        pairs = rows(out / "pairs.tsv")
        expected = len(matrices) * 3
        check(len(pop) == len(pairs) == expected, name)
        obs_pi = {(r["window"], r["population"]): r["pi"] for r in pop}
        obs_pairs = {(r["window"], r["population1"], r["population2"]): r for r in pairs}
        for win, matrix in matrices.items():
            # Populate only numeric state to avoid any sequence conversion or file processing.
            model = object.__new__(upstream["Alignment"])
            model.numArray = matrix
            model.N, model.l = matrix.shape
            model.nanMask = matrix >= 0
            model.groups = groups
            model._distMat_ = model._pairNonNan_ = None
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                ref = model.groupDistStats(minSites=minimum, minData=fraction)
            for g in labels:
                compare(obs_pi[win, g], ref["pi_" + g])
            for left, right in combinations(labels, 2):
                row = obs_pairs[win, left, right]
                for field, prefix in (("dxy", "dxy"), ("fst", "Fst")):
                    compare(row[field], ref[f"{prefix}_{left}_{right}"])
        profiles[name] = {"windows": len(matrices), "populations": len(pop), "pairs": len(pairs)}

    # Fig. 3h lists counts for two genotype categories at each marker.
    summary = "window\tsite\treported\n"
    worked = {}
    for marker, n0, n1 in [("BeWi", 272, 51), ("SSC", 288, 58)]:
        check(f"0/0={n0},nGT0/1={n1}" in "".join(methods.split()), "Check Fig. 3h counts")
        a0, a1 = 2 * n0 + n1, n1
        summary += f"{marker}\t1\t{a0},{a1},0,0\n"
        worked[marker] = float(upstream["baseCountPi"]([a0, a1, 0, 0]))
    out = cli("reported", "counts", summary)
    data = rows(out / "populations.tsv")
    check([r["window"] for r in data] == list(worked), "Missing reported group")
    for row in data:
        compare(row["pi"], worked[row["window"]])
    cli("missing", "windows", None, code=3)
    cli("bad", "windows", "window\tsite\tX:a\tX:b\nw\t1\t1\t4\n", code=2)
    cli("varying", "counts", "window\tsite\tX\nw\t1\t1,2,0,0\nw\t2\t1,1,0,0\n", code=2)
    return dict(jar_sha256=digest(a.jar), source_sha256=PINS, numpy=np.__version__,
                original_commit="39243440565d138f3eedd1f99b62916254706f71", profiles=profiles,
                finite=len(errors), max_abs_error=max(errors), undefined=missing,
                fig3h_reported_categories_only=worked, study_windows_reproduced=False,
                diagnostics={"missing": 3, "invalid_category": 2, "varying_total": 2})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--" + key, required=True, type=lambda x: Path(x).absolute())
    args = parser.parse_args()
    check(not args.out.exists(), "Specify a new output")
    with tempfile.TemporaryDirectory(dir=args.out.parent, prefix="diversity-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print(result["finite"], result["undefined"], result["max_abs_error"], result["fig3h_reported_categories_only"])
