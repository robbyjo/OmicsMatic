# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare the native R053 workflow to the supplement and upstream R functions."""
import argparse
import hashlib
import json
import math
import subprocess
from collections import Counter
from decimal import Decimal
from pathlib import Path

from reference import URLS, PARENT, fit, read_tables, rows


def keyed(path, names):
    result = {}
    for r in rows(path):
        key = tuple(r[k] for k in names.split())
        assert key not in result, (path, key)
        result[key] = r
    return result


def action(args, name, source, path, *flags, code=0):
    folder = args.out / name
    cmd = [args.java, "-jar", args.jar, "study-stats", "mr-replication", "--source", source,
           "--input", path, *flags, "--out", folder, "--no-config", "--no-log"]
    proc = subprocess.run(cmd, capture_output=True, timeout=180)
    assert proc.returncode == code, (name, proc.returncode, proc.stderr[-500:])
    status = json.loads((folder / "analysis-status.json").read_text(encoding="utf-8"))
    assert status["exit_code"] == code
    info = (folder / "WARNINGS.md").read_text(encoding="utf-8")
    if code:
        assert ("FAIL2" if code == 2 else "SKIP3") in info and not list(folder.glob("*.tsv"))
    return folder, info


def compare(args, directory, replay):
    ins, counts, groups, published, sig = read_tables(args.workbook)
    r_version, expected = fit(args.out, args.rscript, groups)
    assert len(ins) == 56420 and len(counts) - len(groups) == 5057
    fields = "stage outcome cell gene"
    observed = keyed(directory / "instruments.tsv", fields + " snp")
    assert ins.keys() == observed.keys()
    for key, record in observed.items():
        assert tuple(record[k] for k in "exposure_ea exposure_oa outcome_ea outcome_oa bx sx by sy px orientation disposition".split()) == ins[key], key
    dispositions = Counter(r[-1] for r in ins.values())
    assert dispositions == {"USED": 47775, "PALINDROME": 8600, "MISSING_SX": 36, "PALINDROME,MISSING_SX": 9}
    missing = keyed(directory / "unestimated.tsv", fields)
    assert missing.keys() == counts.keys() - groups.keys()
    for key, r in missing.items():
        assert int(r["input_snps"]) == counts[key] and r["reason"] == "NO_ELIGIBLE_INSTRUMENTS"
    labels = keyed(directory / "cells.tsv", "fine")
    assert {k: v["broad"] for (k,), v in labels.items()} == PARENT
    estimates = keyed(directory / "estimates.tsv", fields)
    plain = keyed(replay / "estimates.tsv", fields)
    assert estimates.keys() == plain.keys() == expected.keys()
    families = Counter(k[:3] for k in groups)
    errors = {k: dict.fromkeys(["beta", "se", "p", "q"], 0.0) for k in ("paper", "R")}
    for key, record in estimates.items():
        check = expected[key]
        method, n, *stats = published[key]
        assert record["method"] == method and record["audit"] == "MATCH"
        assert int(record["family_size"]) == families[key[:3]] and int(record["input_snps"]) == counts[key]
        assert int(record["nsnp"]) == int(n) == len(groups[key]) == int(check["n"])
        assert plain[key]["audit"] == "NO_REFERENCE"
        for field, value in record.items():
            if field != "audit" and not field.startswith("reported_"):
                assert value == plain[key][field]
        for field, variable, ref in zip(["beta", "se", "p", "q"], ["b", "se", "p", "q"], stats):
            assert float(record["reported_" + field]) == float(ref)
            for engine, y in [("paper", float(ref)), ("R", float(check[variable]))]:
                error = abs(float(record[field]) - y)
                assert math.isfinite(error) and error <= 1e-10 * max(abs(y), 1e-12), (key, field, engine, error)
                errors[engine][field] = max(errors[engine][field], error)
        assert (record["significant"] == "true") == (float(stats[-1]) < .05) == (float(check["q"]) < .05)
    linked = associations(directory, published, sig)
    totals = {k[0]: {var: int(value) for var, value in r.items() if var != "outcome"}
              for k, r in keyed(directory / "summary.tsv", "outcome").items()}
    for outcome, values in {"CAD": [11671,134,97,15,14,17,3,17,12,10,9], "LAS": [11400,59,51,7,3,3,1,3,3,3,3],
                            "PAD": [11276,247,170,19,17,18,6,18,8,8,7], "ALL": [34347,440,318,41,34,38,10,38,23,21,17]}.items():
        assert list(totals[outcome].values()) == values
    return dict(inputs=URLS, r=r_version, instruments=len(ins), dispositions=dispositions,
                unestimated=len(missing), matched=len(groups), methods=Counter(v[0] for v in published.values()),
                families=len(families), max_abs_error=errors, links=linked, counts=totals, exact_table_replay=True)


def associations(directory, published, sig):
    hits = {k[1:]: v for k, v in published.items() if k[0] == "discovery" and float(v[-1]) < .05}
    rep = {k[1:]: v for k, v in published.items() if k[0] == "replication"}
    linked = keyed(directory / "associations.tsv", "outcome fine_cell gene")
    signals = keyed(directory / "signals.tsv", "outcome cell gene")
    assert hits.keys() == linked.keys()
    used = set()
    parents = set()
    states = Counter()
    for key, first in hits.items():
        y, cell, gene = key
        row = linked[key]
        parent = (y, PARENT[cell], gene)
        parents.add(parent)
        assert row["broad_cell"] == parent[1]
        second = rep.get(parent)
        status = "UNAVAILABLE" if second is None else "REPLICATED" if float(second[-1]) < .05 else "FDR_FAIL"
        states[status] += 1
        assert status == row["replication_status"]
        for label, estimate in [("discovery", first), ("replication", second)]:
            for field, i in [("nsnp", 1), ("beta", 2), ("q", 5)]:
                value = row[label + "_" + field]
                if estimate is None:
                    assert value == "NA"
                else:
                    assert math.isclose(float(value), float(estimate[i]), rel_tol=1e-10, abs_tol=1e-22)
        direction = "NA" if second is None else "OPPOSITE" if float(first[2])*float(second[2]) < 0 else "SAME"
        assert row["direction"] == direction
        if status != "REPLICATED":
            assert row["coloc_status"] == "NOT_REACHED" and key not in signals
            continue
        external = key if key in sig else parent
        assert external not in used and external in sig
        used.add(external)
        assert external == key or (external, key) == (("LAS", "Mono", "LIPA"), ("LAS", "MonoC", "LIPA"))
        assert row["cell_match"] == ("EXACT" if external == key else "UNIQUE_PARENT")
        assert row["source_cell"] == external[1] == signals[key]["source_cell"]
        assert row["max_signal"] == signals[key]["signal"] == "S9"
        assert Decimal(row["max_pph4"]) == Decimal(signals[key]["pph4"]) == Decimal(sig[external])
        assert row["coloc_status"] == ("PASS" if Decimal(sig[external]) >= Decimal(".8") else "BELOW")
    assert used == sig.keys() and len(parents) == 414 and len(signals) == 38 and len(hits) == 440
    return dict(eligible_broad=len(parents), fine_status=states, supplied=len(used))


def main():
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ["jar", "workbook", "out"]:
        parser.add_argument("--" + flag, type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    args = parser.parse_args()
    if hashlib.sha256(args.workbook.read_bytes()).hexdigest() != URLS["workbook"][1]:
        parser.error("Restore the original mmc2.xlsx")
    args.out = args.out.resolve()
    args.out.mkdir(parents=True, exist_ok=False)
    source, warnings = action(args, "published", "r053", args.workbook)
    for note in ["DISCREPANCY", "UNIQUE_PARENT (1)", "OPPOSITE (10)", "ALIGNED PALINDROMES (4)", "EXCLUDED 8645"]:
        assert note in warnings
    replay, _ = action(args, "replay", "tables", source / "instruments.tsv",
                       "--map", source / "cells.tsv", "--signals", source / "signals.tsv")
    for name in ["associations", "summary", "instruments", "cells", "signals", "unestimated"]:
        assert (source / (name + ".tsv")).read_bytes() == (replay / (name + ".tsv")).read_bytes()
    action(args, "wrong", "r053", source / "cells.tsv", code=2)
    action(args, "missing", "tables", source / "instruments.tsv", code=3)
    late = args.out / "invalid.tsv"
    late.write_bytes((source / "signals.tsv").read_bytes() + b"\nCAD\tBM\tX\tBM\tnew\t1.1\n")
    action(args, "invalid", "tables", source / "instruments.tsv", "--map", source / "cells.tsv", "--signals", late, code=2)
    result = compare(args, source, replay)
    print(json.dumps(dict(result, exit_checks=[2, 3, 2]), indent=2))


if __name__ == "__main__":
    main()
