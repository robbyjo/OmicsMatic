# SPDX-License-Identifier: GPL-3.0-or-later
"""Validate native observed-set inference on PXD057390. No licensed executable is used."""
import argparse
from collections import Counter, defaultdict
import csv
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

import inference_reference
import prepare


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


FIELDS = ["Reporter intensity " + label + str(i) for label in ("", "corrected ", "count ") for i in range(1, 11)]


def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t", quoting=csv.QUOTE_NONE)


def half(value):
    return 0 if not value else 0.5 * 10 ** (math.floor(math.log10(value)) - 4)


def sums(data, ids):
    return [math.fsum(col) for col in zip(*(data[i] for i in ids))] if ids else [0] * 30


def signals(folder, out):
    """Recompute each output cell. Then compare observed vs released uniqueness."""
    data, released = {}, set()
    for row in table(folder / "peptides.txt"):
        i = row["id"]
        data[i] = [float(row[f]) for f in FIELDS]
        if row["Unique (Groups)"] == "yes":
            released.add(i)
    members, unique, razor = (defaultdict(set) for _ in range(3))
    for row in table(out / "assignments.tsv"):
        i, key = row["id"], row["razor"]
        if key:
            razor[key].add(i)
            if row["unique"] == "yes":
                unique[key].add(i)
        if row["groups"]:
            for name in row["groups"].split(";"):
                members[name].add(i)
    result = Counter()
    for name, policy in [("unique", unique), ("razor", razor)]:
        seen = set()
        for row in table(out / (name + ".tsv")):
            key = row["group"]
            require(key not in seen and key in members, "Unexpected group " + key)
            seen.add(key)
            require(len(policy[key]) == int(row["selected"]), "Selection mismatch " + key)
            for j, (field, value) in enumerate(zip(FIELDS, sums(data, policy[key]))):
                ok = int(row[field]) == value if j >= 20 else math.isclose(float(row[field]), value, rel_tol=2e-12)
                require(ok, (key, field, row[field], value))
                result[name + "_cells_checked"] += 1
        require(seen == members.keys(), "Missing groups in " + name)
    lookup = {frozenset(v): k for k, v in members.items()}
    for row in table(folder / "proteinGroups.txt"):
        ids = frozenset(row["Peptide IDs"].split(";"))
        chosen = ids & released
        reference = sums(data, chosen)
        key = lookup.get(ids)
        result["published_groups_checked"] += 1
        if key:
            result["paired"] += 1
            inferred = sums(data, unique[key])
            delta = unique[key] ^ chosen
            result["selection_differences"] += bool(delta)
            result["selection_changed_ids"] += len(delta)
            result["changed_ids_with_signal"] += sum(any(data[i]) for i in delta)
        changed = False
        for j, field in enumerate(FIELDS):
            target = float(row[field])
            tolerance = 0 if j >= 20 else (
                half(target) + math.fsum(half(data[i][j]) for i in chosen) + 1e-10 * max(target, 1))
            require(abs(reference[j] - target) <= tolerance, (row["id"], field, reference[j], target, tolerance))
            if key and abs(inferred[j] - target) > tolerance:
                require(bool(delta), "Unexplained disagreement " + key)
                changed = True
                result["count_differences" if j >= 20 else "intensity_differences"] += 1
        result["paired_groups_different"] += changed
    return dict(result)


HERE = Path(__file__).resolve().parent
FILES = ("parameters.txt", "mqpar.xml", "peptides.txt", "proteinGroups.txt")
SOURCE = json.loads((HERE / "sources.json").read_text(encoding="utf-8"))
REPORTS = ("summary", "assignments", "groups", "proteins", "unique", "razor")


def check_inputs(folder):
    hashes = {}
    for name in FILES:
        info, path = SOURCE["files"][name], folder / name
        require(path.stat().st_size == info["bytes"], "Unexpected size " + name)
        hashes[name] = prepare.sha(path)
        require(hashes[name] == info["sha256"], "Source mismatch " + name)
    settings = (folder / "parameters.txt").read_text(encoding="utf-8-sig").splitlines()
    for line in ("Version\t1.6.14.0", "Peptides used for protein quantification\tUnique",
                 "Razor protein FDR\tTrue"):
        require(line in settings, line)
    xml = (folder / "mqpar.xml").read_text(encoding="utf-8-sig")
    require("<maxQuantVersion>1.6.14.0</maxQuantVersion>" in xml, "Wrong version")
    return hashes


def fetch(folder):
    require(not folder.exists(), "Use a new input directory")
    archive = SOURCE["archive"]
    with tempfile.TemporaryDirectory(dir=folder.parent) as tmp:
        tmp = Path(tmp)
        n = archive["tail_bytes"]
        tail = prepare.request(archive["url"], n, archive["bytes"] - n, archive["bytes"])
        import hashlib
        require(hashlib.sha256(tail).hexdigest() == archive["tail_sha256"], "ZIP tail mismatch")
        for name in FILES:
            prepare.extract(tmp, name, archive, SOURCE["files"][name])
        print(check_inputs(tmp))
        folder.mkdir()
        for name in FILES:
            (tmp / name).rename(folder / name)


def blind(original, dest):
    fields = ["id", "Sequence", "Proteins", "Score"] + FIELDS
    lines = []
    for row in table(original):
        row["Proteins"] = ";".join(reversed(row["Proteins"].split(";")))
        lines.append("\t".join(row[k] for k in fields) + "\n")
    random.Random(144).shuffle(lines)
    with dest.open("x", encoding="utf-8", newline="") as f:
        f.write("\t".join(fields) + "\n")
        f.writelines(lines)
    return "\t".join(fields) + "\n" + lines[0] * 2


def execute(args, src, dst, expected):
    cmd = [args.java, "-Xmx2g", "-jar", args.jar, "maxquant-tmt", "infer",
           "--peptides", src, "--out", dst, "--no-config", "--no-log"]
    rc = subprocess.run(cmd, timeout=600).returncode
    require(rc == expected, (rc, expected))
    status = json.loads((dst / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == expected, status)
    require((dst / "WARNINGS.md").stat().st_size > 0, "Missing warning")
    tables = [dst / (k + ".tsv") for k in REPORTS]
    if expected:
        require(not any(p.exists() for p in tables), "Partial output")
        return rc
    return {p.name: prepare.sha(p) for p in tables}


def validate(args, tmp):
    inputs = check_inputs(args.inputs)
    jar = prepare.sha(args.jar)
    original = args.inputs / "peptides.txt"
    projection = tmp / "blinded.tsv"
    duplicate = tmp / "bad.tsv"
    duplicate.write_text(blind(original, projection), encoding="utf-8")
    pred = tmp / "prediction"
    results = execute(args, projection, pred, 0)
    require(results == execute(args, original, tmp / "original", 0), "Order or metadata dependency")
    skipped = execute(args, tmp / "missing", tmp / "skip", 3)
    failed = execute(args, duplicate, tmp / "failure", 2)
    reference = inference_reference.verify(original, args.inputs / "proteinGroups.txt", pred)
    report = reference["publication"]
    require((reference["peptide_rows"], reference["proteins"], reference["maximal_groups"],
             report["signatures"], report["exact_members"], report["exact_majority"]) ==
            (99225, 21870, 9111, 9109, 8809, 9032), reference)
    require(report["shared_razor"] == dict(match=8079, unresolved=2, mismatch=0)
            and report["unresolved_ids"] == ["88254", "88255"], report)
    totals = signals(args.inputs, pred)
    require(totals == dict(unique_cells_checked=273330, razor_cells_checked=273330,
                           published_groups_checked=9280, paired=9109, selection_differences=293,
                           selection_changed_ids=776, changed_ids_with_signal=591,
                           paired_groups_different=212, intensity_differences=4240,
                           count_differences=2120), totals)
    require(jar == prepare.sha(args.jar) and inputs == check_inputs(args.inputs), "Input drift")
    scripts = {n: prepare.sha(HERE / n) for n in ("verify_inference.py", "inference_reference.py",
                                                  "prepare.py", "sources.json")}
    return dict(status="PASS", paper="P144", licensed_search="SKIPPED", jar_sha256=jar,
                inputs=inputs, scripts=scripts, outputs=results, shuffled_blind_equal=True,
                duplicate_exit=failed, missing_exit=skipped, reference=reference, signals=totals)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fetch", type=Path, help="Download four verified study files and exit")
    p.add_argument("--java", default="java")
    p.add_argument("--jar", type=Path)
    p.add_argument("--inputs", type=Path)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.fetch:
        if args.jar or args.out or args.inputs:
            p.error("Run --fetch separately")
        fetch(args.fetch)
        return
    if not (args.jar and args.inputs and args.out) or args.out.exists():
        p.error("Provide --jar, --inputs and a new --out file")
    with tempfile.TemporaryDirectory() as tmp:
        result = validate(args, Path(tmp))
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True)
        f.write("\n")
    print("PASS. Review the published differences in", args.out)


if __name__ == "__main__":
    main()
