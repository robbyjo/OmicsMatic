#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the paired P144 exports, Java row decisions, and Pyteomics 4.7.5 q-values."""
import argparse
import csv
import hashlib
import importlib.metadata
import json
import sys
from collections import Counter
from decimal import Decimal
from pathlib import Path

import numpy as np
from pyteomics.auxiliary import target_decoy

ROOT = Path(__file__).resolve().parents[3]
ENGINE = "e59a8db934508f795980f9e4db4f4211c6c81bdabe9906a6b08d81179f3bd8de"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(p):
    with p.open("r", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def inspect_source(src, result, exclude):
    peptide_flags, by_id, expected, best, lowest, chosen, scans = {}, {}, {}, {}, {}, {}, Counter()
    for r in rows(src / "peptides.txt"):
        i = r["id"]
        peptide_flags[i] = (r["Reverse"] == "+", r["Potential contaminant"] == "+")
        by_id[i] = (i, Decimal(r["PEP"]), *peptide_flags[i], None)
        linked = r["MS/MS IDs"].split(";") if r["MS/MS IDs"] else []
        best[i] = (len(linked), r["Best MS/MS"])
        for m in linked:
            require(m not in expected, "Repeated spectrum link")
            expected[m] = i
    psms = {}
    for r in rows(src / "msms.txt"):
        i, parent = r["id"], r["Peptide ID"]
        require(expected.pop(i) == parent, "Cross-file peptide ID mismatch")
        scan = (r["Raw file"], r["Scan number"])
        scans[scan] += 1
        pep = Decimal(r["PEP"])
        psms[i] = (parent, pep, *peptide_flags[parent], scan)
        lowest[parent] = min(pep, lowest.get(parent, pep))
        if i == best[parent][1]:
            chosen[parent] = pep
    require(not expected and len(psms) == 335307 and len(by_id) == 99225, "Unexpected P144 population")
    summary = {}
    for r in rows(result / "links.tsv"):
        i = r["peptide_id"]
        n, top = best.pop(i)
        same = by_id[i][1] == chosen.get(i)
        minimum = chosen.get(i) == lowest.get(i)
        status = "NO_LINKED_PSM" if not n else "AGREE" if same and minimum else "REVIEW"
        require((int(r["linked_psms"]), r["best_msms"], r["status"]) == (n, top, status), "Link state")
        require(Decimal(r["pep"]) == by_id[i][1], "Peptide probability")
        if n:
            require(Decimal(r["best_pep"]) == chosen[i] and Decimal(r["minimum_pep"]) == lowest[i],
                    "Linked probabilities")
            require([int(r["equals_best"]), int(r["best_is_minimum"])] == [int(same), int(minimum)],
                    "Link flags")
        else:
            require(not any(r[k] for k in ("best_pep", "minimum_pep", "equals_best", "best_is_minimum")),
                    "Unexpected value on unlinked peptide")
        summary[status] = summary.get(status, 0) + 1
    require(not best, "Missing link rows")
    report = {"links": summary, "distinct_scans": len(scans),
              "repeated_scans": sum(n > 1 for n in scans.values())}
    summaries = list(rows(result / "summary.tsv"))
    require([r["level"] for r in summaries] == ["PEPTIDE", "PSM"], "Summary levels")
    for level, name, inputs, totals in zip(("PEPTIDE", "PSM"), ("peptides.tsv", "psms.tsv"),
                                            (by_id, psms), summaries):
        curve = {Decimal(r["pep"]): r for r in rows(result / "curves.tsv") if r["level"] == level}
        scores, decoys = [], []
        counted = Counter()
        for r in rows(result / name):
            parent, pep, rev, bad, scan = inputs.pop(r["id"])
            included = not (exclude and bad)
            require(r["peptide_id"] == parent and Decimal(r["pep"]) == pep, "Input identity")
            require([int(r[k]) for k in ("reverse", "contaminant", "in_curve")] ==
                    [int(rev), int(bad), int(included)], "Row flags")
            require(r["scan_multiplicity"] == (str(scans[scan]) if scan else ""), "Scan count")
            counted["rows"] += 1
            counted["contaminants"] += bad
            if included:
                scores.append(float(pep))
                decoys.append(rev)
                counted["zero_pep"] += pep == 0
                counted["decoys" if rev else "targets"] += 1
            counted["reportable_targets"] += not (rev or bad)
            for flag in ("mean_pass", "decoy_pass", "plus_one_pass"):
                v = "" if rev or bad else curve[pep][flag]
                require(r[flag] == v, "Row decision: " + flag)
                counted[flag] += v == "1"
        counted["blocks"] = len(curve)
        require(not inputs and all(int(totals[k]) == v for k, v in counted.items()), "Summary mismatch")
        score = np.array(scores)
        order = np.argsort(score, kind="stable")
        score, isdecoy = score[order], np.array(decoys)[order]
        ends = np.flatnonzero(np.r_[score[:-1] != score[1:], True])
        require(np.array_equal(score[ends], np.array([float(p) for p in curve])), "PEP tie mismatch")
        forward = score[~isdecoy]
        pep_q = target_decoy._calculate_qvalues(forward, forward, peps=True)
        n = np.cumsum(~isdecoy)[ends]
        valid = n > 0
        refs = {"mean_pep": pep_q[n[valid] - 1]}
        with np.errstate(divide="ignore", invalid="ignore"):
            for correction, field in enumerate(("decoy_q", "plus_one_q")):
                q = target_decoy._calculate_qvalues(score, isdecoy, formula=1, correction=correction,
                                                   ratio=1, remove_decoy=True)
                refs[field] = np.minimum(1, q[ends[valid]])
        errors = {}
        for field, ref in refs.items():
            actual = np.array([float(r[field] or "nan") for r in curve.values()])[valid]
            errors[field] = float(np.max(np.abs(actual - ref)))
            require(errors[field] < 2e-13, field + " diverges from Pyteomics")
        report[level] = {"counts": dict(counted), "max_abs_error": errors}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--results", type=Path, required=True)
    parser.add_argument("--contaminants", choices=("include", "exclude"), required=True)
    a = parser.parse_args()
    version = importlib.metadata.version("pyteomics")
    require(version == "4.7.5" and sha(Path(target_decoy.__file__)) == ENGINE, "Restore Pyteomics 4.7.5")
    spec = json.loads((ROOT / "docs/literature/maxquant-tmt/sources.json").read_text())
    for name in ("peptides.txt", "msms.txt"):
        require(sha(a.inputs / name) == spec["files"][name]["sha256"], "Restore " + name)
    report = inspect_source(a.inputs, a.results, a.contaminants == "exclude")
    report.update(pyteomics=version, numpy=np.__version__, engine_sha256=ENGINE)
    print(json.dumps(report, sort_keys=True, indent=2))


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as e:
        print("SKIP3. Restore the missing input or paired output:", e.filename, file=sys.stderr)
        sys.exit(3)
    except (ValueError, KeyError, OSError, IndexError) as e:
        print("FAIL2. Check P144 file identities and analysis settings:", e, file=sys.stderr)
        sys.exit(2)
