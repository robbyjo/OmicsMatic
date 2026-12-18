"""Verify the archived CICERO 0.3.0 GRCh37-lite ranking and its downstream report."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

PINS = Path(__file__).with_name("sources.json")
INPUT = "annotated.all.txt.frame.tab"
FINAL = "final_fusions.txt"
NAMES = (INPUT, FINAL, "known_fusions.txt", "known_ITDs.txt")
ORDER = [19, 14, 21, 23, 20, 25, 22, 18, 24]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def sources(folder):
    files = json.loads(PINS.read_text(encoding="utf-8"))["files"]
    checked = {}
    for name in NAMES:
        path = folder / name
        expected = files[name]
        checked[name] = {"bytes": path.stat().st_size, "sha256": sha(path)}
        require(all(expected[k] == v for k, v in checked[name].items()),
                "Wrong size or SHA-256 for " + name)
    return checked


def table(path):
    # CICERO uses unquoted tabs. Never include a data field or a sequence in diagnostics.
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t", quoting=csv.QUOTE_NONE)
        header = next(reader, [])
        require(header and len(set(header)) == len(header), "Check header in " + path.name)
        rows = []
        for number, fields in enumerate(reader, 1):
            require(len(header) == len(fields), f"Check {path.name} width at data row {number}")
            rows.append(dict(zip(header, fields)))
    return header, rows


def invoke(args, target, command):
    result = subprocess.run([args.java, "-jar", args.jar, *command, "--out", target],
                            cwd=target.parent, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=180)
    if result.returncode == 3:
        raise FileNotFoundError("Restore the required analysis inputs and retry")
    require(result.returncode == 0, command[0] + " failed. Check the JAR and input formats")
    require((target / "analysis-status.json").is_file(), "Missing status for " + command[0])
    status = json.loads((target / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == 0 and status["status"] in ("completed", "completed-with-warnings"),
            "Unexpected status for " + command[0])
    require((target / "WARNINGS.md").is_file(), "Missing diagnostic file for " + command[0])


def decision_check(folder, source_rows, result):
    path = folder / "decisions.tsv"
    header, entries = table(path)
    required = {"row", "decision", "score", "initial_rating", "rating", "medal", "duplicate_of", "rank", "posB"}
    require(required <= set(header) and len(entries) == len(source_rows), "Incomplete decision log")
    decisions = {int(r["row"]): r for r in entries}
    require(set(decisions) == set(range(1, 26)), "Duplicate or missing decision row")
    counts = Counter()
    order = [None] * len(result)
    for i, src in enumerate(source_rows, 1):
        d = decisions[i]
        kind = d["decision"]
        counts[kind] += 1
        require(kind in {"KEEP", "BAD", "DUPLICATE"}, f"Invalid decision at row {i}")
        adjusted = src["sv_posB_adjusted"].split(",")
        pos = adjusted[0] if len(adjusted) > 1 and adjusted[0].isdigit() else src["posB"]
        require(d["posB"] == pos, f"Incorrect second coordinate at row {i}")
        if kind == "DUPLICATE":
            parent = int(d["duplicate_of"])
            require(0 < parent < i and decisions[parent]["decision"] != "DUPLICATE"
                    and not d["score"] and not d["rank"], f"Invalid duplicate at row {i}")
            continue
        require(not d["duplicate_of"] and math.isfinite(float(d["score"])) and d["initial_rating"],
                f"Missing score or rating at row {i}")
        if kind == "BAD":
            require(not d["rank"], f"Unexpected rank at excluded row {i}")
            continue
        rank = int(d["rank"])
        require(1 <= rank <= len(result) and order[rank - 1] is None, "Invalid or duplicate rank")
        order[rank - 1] = i
        emitted = result[rank - 1]
        require(all(d[key] == emitted[key] for key in ("posB", "rating", "medal"))
                and abs(float(d["score"]) - float(emitted["score"])) <= 0.00500000001,
                f"Decision and emitted values differ at row {i}")
        require(all(src[key] == emitted[key] for key in ("sample", "chrA", "posA", "chrB", "readsA", "readsB")),
                f"Source and emitted identifiers differ at row {i}")
    require(None not in order and counts["KEEP"] == len(result), "Incomplete rank list")
    return dict(decisions_sha256=sha(path), decisions=dict(counts), ranked_input_rows=order)


def ranking(args, root, length, inputs, reference):
    folder = root / f"rank-{length}"
    invoke(args, folder, ["cicero-fusion", "rank", "--input", args.inputs / INPUT,
                          "--known-fusions", args.inputs / NAMES[2], "--known-itds", args.inputs / NAMES[3],
                          "--read-length", str(length)])
    path = folder / FINAL
    require(path.is_file() and (folder / "decisions.tsv").is_file(), "Missing ranking outputs")
    header, rows = table(path)
    require(header == reference[0], "Unexpected final report columns or order")
    checks = decision_check(folder, inputs, rows)
    exact = path.read_bytes() == (args.inputs / FINAL).read_bytes()
    if length == 100:
        diagnostics = (folder / "WARNINGS.md").read_text(encoding="utf-8")
        require("295 descending reference pairs" in diagnostics and "KMT2A" in diagnostics
                and "ignores that interval" in diagnostics, "Missing archived reference warnings")
        require(checks["ranked_input_rows"] == ORDER, "Unexpected retained input rows or ranking")
        require(len(rows) == 9, "Expected nine final results")
        for rank, (actual, published) in enumerate(zip(rows, reference[1]), 1):
            for col in header:
                require(actual[col] == published[col], f"Mismatch in final row {rank}, column {col}")
        require(exact, "Final report fields agree but byte representation differs")
        checks["exact_fields"] = len(rows) * len(header)
    else:
        require(not exact, f"Expected a sensitivity difference at read length {length}")
    checks.update(final_sha256=sha(path), final_rows=len(rows), columns=len(header), byte_exact=exact)
    return checks


def check_combine(args, root, rows):
    manifest = root / "reports.tsv"
    manifest.write_text(f"caller\tfile\nCICERO\trank-100/{FINAL}\n", encoding="utf-8")
    folder = root / "combine"
    invoke(args, folder, ["fusion-reports", "combine", "--input", manifest])
    warning = (folder / "WARNINGS.md").read_text(encoding="utf-8").lower()
    require("unresolved" in warning and "8" in warning, "Missing unresolved-partner warning")
    expected = []
    for i, row in enumerate(rows, 1):
        a, b = (row[k].split(",", 1)[0] for k in ("geneA", "geneB"))
        expected.append((i, a, b, int(row["readsA"]) + int(row["readsB"])))
    # EnFusion ranks by support before taking one vote per unordered, resolved pair.
    expected.sort(key=lambda record: -record[3])
    ranks, votes, summary = [], [], []
    unresolved = 0
    seen = set()
    for rank, (i, a, b, support) in enumerate(expected, 1):
        pair = tuple(sorted((a, b)))
        missing = "NA" in pair
        unresolved += int(missing)
        keep = not missing and pair not in seen
        ranks.append(["CICERO", str(i), a, b, str(support), str(rank), "9", str(keep).lower()])
        if keep:
            seen.add(pair)
            votes.append([*pair, "CICERO", str(i), str(rank), "9", str(support)])
            summary.append([*pair, "1", str(float(rank)), "false", "false"])
    require(unresolved == 8 and len(votes) == 1, "Unexpected partner counts in archived control")
    hashes = {}
    for name, columns, truth in [
        ("ranks.tsv", "caller row first second support rank total retained", ranks),
        ("evidence.tsv", "first second caller row rank total support", votes),
        ("consensus.tsv", "first second callers mean_rank overlap at_least_three", summary),
    ]:
        path = folder / name
        require(path.is_file(), "Missing downstream table " + name)
        fields, data = table(path)
        require(fields == columns.split() and [list(r.values()) for r in data] == truth,
                "Mismatch in downstream " + name)
        hashes[name] = sha(path)
    return dict(ranked_rows=len(ranks), unresolved=unresolved, retained_pairs=len(votes),
                rank_order=[r[0] for r in expected], output_sha256=hashes)


def verify(args):
    if args.out.exists() or args.out.is_symlink():
        raise ValueError("Choose a new comparison file")
    if Path(args.java).is_file():
        args.java = Path(args.java).resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    args.inputs = args.inputs.resolve(strict=True)
    checks = sources(args.inputs)
    inputs = table(args.inputs / INPUT)
    reference = table(args.inputs / FINAL)
    require(len(inputs[1]) == 25 and len(reference[0]) == 55 and len(reference[1]) == 9,
            "Unexpected dimensions for the GRCh37-lite comparison")
    report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)), sources_sha256=sha(PINS),
                  inputs=checks, input_rows=len(inputs[1]), input_columns=len(inputs[0]),
                  scope="CICERO 0.3.0 GRCh37-lite ranking on annotated data. Read length 100 inferred. "
                        "The comparison does not test read processing or establish R006 eligibility.")
    with TemporaryDirectory() as directory:
        root = Path(directory)
        report["ranking"] = ranking(args, root, 100, inputs[1], reference)
        report["sensitivity"] = {str(n): ranking(args, root, n, inputs[1], reference) for n in (99, 101)}
        report["combine"] = check_combine(args, root, reference[1])
    require(checks == sources(args.inputs) and report["jar_sha256"] == sha(args.jar)
            and report["sources_sha256"] == sha(PINS) and report["verifier_sha256"] == sha(Path(__file__)),
            "Files changed during comparison")
    report["status"] = "PASS"
    content = json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n"
    with args.out.open("x", encoding="utf-8") as f:
        f.write(content)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for option in ("jar", "inputs", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, PermissionError) as error:
        print("SKIP3. Supply readable pinned controls, sources.json, Java, the JAR and a writable output "
              "directory, or skip.", error, file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, OverflowError, KeyError, TypeError, csv.Error, subprocess.TimeoutExpired) as error:
        print("FAIL2. Check the JAR, pinned release files, ranking and destination. Use a fresh report path.",
              error, file=sys.stderr)
        sys.exit(2)
