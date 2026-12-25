# SPDX-License-Identifier: GPL-3.0-or-later
"""Check exhaustive P144 precision and effects against the two Perseus modes.

Run after verify_exhaustive.py. The second effects profile is an identity
control for matching and panel handling. It is not a new MaxQuant search.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from collections import Counter

import verify_exhaustive as check

CONTROL = Path(__file__).resolve().parents[3] / "tools/literature/tmt_precision"
sys.path.insert(0, str(CONTROL))
from control import control, PROTEIN_GROUPS


def table(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def write(path, header, rows):
    with path.open("x", encoding="utf8", newline="") as stream:
        out = csv.writer(stream, delimiter="\t", lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


def main():
    if not __debug__:
        raise RuntimeError("Do not use python -O for verification")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for opt in ("jar", "source", "comparison", "out"):
        parser.add_argument("--" + opt, type=Path, required=True)
    args = parser.parse_args()
    out, prior = args.out.resolve(), args.comparison.resolve()
    out.mkdir(parents=True, exist_ok=False)
    original = args.source / "p144.tsv"
    assert hashlib.sha256(original.read_bytes()).hexdigest() == PROTEIN_GROUPS
    groups = out / "proteinGroups.txt"
    shutil.copyfile(original, groups)
    raw = table(groups)
    assert len(raw) == len({r["id"] for r in raw}) == 9280
    ttest, anova = [{raw[int(r["protein_id"])]["id"]: r for r in table(prior / (k + ".tsv"))}
                    for k in ("ttest", "anova")]
    assert len(ttest) == 8558 and ttest.keys() == anova.keys()
    java = shutil.which(args.java) or str(Path(args.java).resolve())

    def run(name, operation, *options):
        dest = out / name
        subprocess.run([java, "-Xmx2g", "-jar", args.jar.resolve(), "maxquant-tmt", operation,
                        "--groups", groups, "--no-config", "--no-log", "--out", dest, *options],
                       cwd=out, timeout=480, check=True)
        assert json.loads((dest / "analysis-status.json").read_text())["exit_code"] == 0
        return dest

    results = {}
    rows = {}
    for mode in ("250", "all"):
        folder = run("precision-" + mode, "precision", "--permutations", mode)
        if mode == "all":
            orders = list(check.paths([3, 3]))
        else:
            lines = (prior / "runs/draws.txt").read_text().splitlines()
            orders = [tuple(map(int, line.split(","))) for line in lines[100000:100250]]
        reference = control(out, orders)
        errors = Counter()
        records = table(folder / "precision.tsv")
        assert [r["group_id"] for r in records] == list(ttest)
        for row in records:
            key = row["group_id"]
            expected = reference["rows"][int(key)]
            for metric in ("effect", "se", "p", "q"):
                for suffix, value in zip(("_low", "", "_high"), expected[metric], strict=True):
                    diff = abs(float(row[metric + suffix]) - value)
                    assert diff <= (0 if metric == "q" else 1e-9), (key, metric, diff)
                    errors[metric] = max(diff, errors[metric])
            assert row["status"] == expected["status"]
            assert row["selected"] == str(expected["selected"]).lower() == ttest[key]["pass_" + mode]
            assert row["q"] == ttest[key]["q_" + mode]
        rows[mode] = {r["group_id"]: r for r in records}
        results[mode] = dict(counts=reference["audit"], maximum_errors=errors)
    compare = []
    for key in ttest:
        a, b = rows["250"][key], rows["all"][key]
        assert all(a[k] == b[k] for k in ("effect", "se", "p", "effect_low", "effect_high", "p_low", "p_high"))
        if a["status"] != b["status"] or a["selected"] != b["selected"] or "UNRESOLVED" in (a["status"], b["status"]):
            compare.append([key, *[r[k] for r in (a, b) for k in ("q_low", "q", "q_high", "selected", "status")]])
    write(out / "sensitivity.tsv", ["group_id", *[k + "_" + suffix for suffix in ("250", "all")
                         for k in ("q_low", "q", "q_high", "selected", "status")]], compare)
    results["changed_status"] = sum(rows["250"][k]["status"] != rows["all"][k]["status"] for k in ttest)
    results["unresolved_selected_all"] = [k for k, row in rows["all"].items()
                                           if row["selected"] == "true" and row["status"] == "UNRESOLVED"]

    # Round-trip the deposited values in a second profile. Check both comparisons in
    # every reported panel against the independent outputs of verify_exhaustive.py.
    cols = ["id", "Protein IDs", "Unique peptides", "Razor + unique peptides",
            "Reverse", "Potential contaminant", "Only identified by site",
            *["Reporter intensity corrected " + str(i) for i in range(1, 11)]]
    write(out / "same.tsv", [*cols, "Selected peptides"],
          ([*[r[k] for k in cols], r["Razor + unique peptides"]] for r in raw))
    write(out / "profiles.tsv", ["profile", "policy", "file"], [["identity", "razor", "same.tsv"]])
    write(out / "channels.tsv", ["channel", "group"],
          zip((3, 5, 7, 2, 4, 6, 8, 9, 10), ["group33"]*3 + ["control"]*3 + ["group10"]*3))
    folder = run("effects", "effects", "--permutations", "all", "--profiles", out / "profiles.tsv",
                 "--design", out / "channels.tsv")
    seen = set()
    for r in table(folder / "selections.tsv"):
        group = r["id"]
        seen.add((r["panel"], r["profile"], group))
        for prefix, expected in (("t_", ttest[group]), ("anova_", anova[group])):
            assert r[prefix + "p"] == expected["p_s0"]
            assert r[prefix + "q"] == expected["q_all"]
            assert r[prefix + "pass"] == expected["pass_all"]
    assert seen == {(panel, profile, key) for panel in ("own", "common")
                    for profile in ("published", "identity") for key in ttest}
    results["identity_profile_panel_rows"] = len(seen)
    with (out / "summary.json").open("x", encoding="utf8", newline="\n") as stream:
        json.dump(results, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
