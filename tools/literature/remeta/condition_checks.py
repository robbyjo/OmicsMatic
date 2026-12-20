"""Validate the condition-list command against the captured original susieR effects, offline."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tempfile
import zipfile


ROOT = Path(__file__).resolve().parents[3]
FIXTURE = ROOT / "src/test/resources/org/jlinalg/omics/susie-workflow/reference-20261119.zip"
FIXTURE_SHA = "be7ca436a6d7478503e25b42f583b52c5ff0d1dbc3ce6a92d92100b234924235"
COLUMNS = ("set_id effect_index variant_id conditional_pip members tied_maxima source_record "
           "condition_index duplicate_lead").split()


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def captured(z, case, name):
    pin = case["files"][name]
    raw = z.read("blobs/" + pin["sha256"])
    assert len(raw) == pin["bytes"] and hashlib.sha256(raw).hexdigest() == pin["sha256"]
    return raw


def rows(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t", quoting=csv.QUOTE_NONE))


def expected(members, scores):
    """Rank by the separately exported effect matrix on the original member rows."""
    by_set = defaultdict(list)
    for number, row in enumerate(members, 1):
        if row.get("in_credible_set", "true") == "false":
            continue
        effect = row.get("effect_index", ".")
        key = (row.get("set_id", effect), effect)
        variant = row["variant_id"]
        probability = float(row["conditional_pip"] if "conditional_pip" in row else row["alpha"])
        if scores is not None:
            name, alpha = scores[(effect, row["variant_index"])]
            assert variant == name and probability == alpha
            probability = alpha
        by_set[key].append((number, variant, probability))
    result, exported = [], {}
    for (label, effect), group in by_set.items():
        best = max(s for _, _, s in group)
        tied = [x for x in group if x[2] == best]
        number, variant, _ = tied[0]
        repeated = variant in exported
        index = exported.setdefault(variant, len(exported) + 1)
        result.append(dict(set_id=label, effect_index=effect, variant_id=variant,
                           conditional_pip=best, members=str(len(group)), tied_maxima=str(len(tied)),
                           source_record=str(number), condition_index=str(index),
                           duplicate_lead=str(repeated).lower()))
    return result


def check(command, work, label, fmt, source, leads, reason=None, first=False):
    dest = work / label
    args = command + ["susie-tools", "condition-list", "--input", source, "--format", fmt, "--out", dest]
    if first:
        args.extend(["--ties", "first"])
    process = subprocess.run(args, cwd=work, capture_output=True, timeout=90)
    code = 3 if reason == "missing" else 2 if reason else 0
    assert process.returncode == code, (label, process.returncode, process.stderr[-600:])
    status = json.loads((dest / "analysis-status.json").read_bytes())
    assert status["exit_code"] == code
    listing, audit = dest / "condition-list.txt", dest / "leads.tsv"
    warning_file = dest / "WARNINGS.md"
    if code:
        tag = "SKIP3" if code == 3 else "FAIL2"
        assert status["status"] == ("skipped" if code == 3 else "failed")
        text = warning_file.read_text(encoding="utf-8")
        assert tag in text and tag.encode() in process.stderr, label
        message = {"invalid_id": "contains whitespace", "empty": "No credible sets",
                   "tie": "Tied maximum", "missing": "Restore", "marginal": "conditional_pip",
                   "late": "Record 2"}[reason]
        assert message in text, (label, text)
        assert not listing.exists() and not audit.exists() and not (dest / "work").exists()
        return tag
    unique = dict.fromkeys(row["variant_id"] for row in leads)
    assert listing.read_bytes() == "".join(x + "\n" for x in unique).encode("utf-8"), label
    with audit.open(encoding="utf-8", newline="") as f:
        reported = csv.DictReader(f, delimiter="\t")
        assert reported.fieldnames == COLUMNS
        for observed, wanted in zip(reported, leads, strict=True):
            observed["conditional_pip"] = float(observed["conditional_pip"])
            assert observed == wanted, (label, observed, wanted)
    if first or len(unique) != len(leads):
        assert status["status"] == "completed-with-warnings"
        warning = warning_file.read_text(encoding="utf-8")
        assert ("--ties first" if first else "duplicate_lead") in warning
    else:
        assert status["status"] == "completed"
    return "PASS"


def captures(command, work):
    counts, cases = Counter(), {}
    with zipfile.ZipFile(FIXTURE) as z:
        for case in json.loads(z.read("INDEX.json"))["cases"]:
            name = case["name"]
            assert name not in cases
            counts["captures"] += 1
            state = json.loads(captured(z, case, "analysis-status.json"))
            if case["project_exit"] != 0:
                assert not case["original_converged"] and state["results_admitted"] is False
                counts["excluded_nonconverged"] += 1
                cases[name] = {"default": "EXCLUDED_NONCONVERGED"}
                continue
            assert case["original_converged"] and state["results_admitted"] is True
            counts["admitted"] += 1
            raw = captured(z, case, "worker/credible-sets.tsv")
            members = rows(raw)
            effects = rows(captured(z, case, "worker/effect-results.tsv"))
            matrix = {(r["effect_index"], r["variant_index"]): (r["variant_id"], float(r["alpha"]))
                      for r in effects}
            assert len(matrix) == len(effects)
            leads = expected(members, matrix)
            counts["sets"] += len(leads)
            counts["members"] += len(members)
            reason = None
            if not leads:
                reason = "empty"
            elif any(int(r["tied_maxima"]) > 1 for r in leads):
                reason = "tie"
            elif any(any(c.isspace() for c in r["variant_id"]) for r in leads):
                reason = "invalid_id"
            counts[reason or "default_pass"] += 1
            source = work / (name + ".tsv")
            source.write_bytes(raw)
            result = check(command, work, name, "worker", source, leads, reason)
            cases[name] = dict(default=result, reason=reason, expected_leads=leads)
            if reason == "tie":
                cases[name]["first"] = check(command, work, name + "-first", "worker", source, leads, first=True)
                counts["first_pass"] += 1
    assert counts == dict(captures=41, admitted=38, excluded_nonconverged=3, sets=57, members=399,
                          default_pass=10, invalid_id=22, empty=3, tie=3, first_pass=3), counts
    return counts, cases


def controls(command, work):
    # Five-marker synthetic model from FineMappingCliTest. Select from the actual Java effects export.
    summary, ld, fit = work / "summary.tsv", work / "ld.tsv", work / "fit.tsv"
    summary.write_bytes(b"SNP\tbeta\tse\nrs1\t1.2\t0.1\nrs2\t0.02\t0.1\nrs3\t-0.01\t0.1\n"
                        b"rs4\t-1.0\t0.1\nrs5\t0.03\t0.1\n")
    order = ["rs3", "rs1", "rs5", "rs4", "rs2"]
    with ld.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["variant_id", *order])
        for name in order:
            writer.writerow([name, *(int(name == other) for other in order)])
    subprocess.run(command + ["susie", "--summary", summary, "--ld", ld, "--sample-size", "1000",
                              "--effects", "2", "--fixed-residual-variance", "--tolerance", "1e-8",
                              "--out", fit], cwd=work, check=True, timeout=90)
    effects = Path(str(fit) + ".effects.tsv")
    leads = expected(rows(effects.read_bytes()), None)
    assert len(leads) == 2 and {r["variant_id"] for r in leads} == {"rs1", "rs4"}
    result = {"effects": check(command, work, "effects", "effects", effects, leads)}
    conditional = work / "conditional.tsv"
    conditional.write_bytes(b"set_id\tvariant_id\tconditional_pip\tpip\nA\tv1\t.2\t.99\n"
                            b"A\tv2\t.8\t.9\nB\tv2\t.9\t.9\n")
    leads = expected(rows(conditional.read_bytes()), None)
    assert [r["variant_id"] for r in leads] == ["v2", "v2"]
    result["conditional"] = check(command, work, "conditional", "conditional", conditional, leads)
    for label, data in [("missing", None), ("marginal", b"set_id\tvariant_id\tpip\nA\tv1\t1\n"),
                        ("late", b"set_id\tvariant_id\tconditional_pip\nA\tv1\t1\nB\tv2\tNaN\n")]:
        source = work / (label + ".tsv")
        if data is not None:
            source.write_bytes(data)
        result[label] = check(command, work, label, "conditional", source, [], label)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Use Python without -O to enable all checks")
    assert sha(FIXTURE) == FIXTURE_SHA
    jar = args.jar.resolve(strict=True)
    pin = sha(jar)
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        command = [args.java, "-Djava.io.tmpdir=" + folder, "-jar", jar]
        counts, cases = captures(command, work)
        extra = controls(command, work)
    assert sha(jar) == pin
    with args.report.open("x", encoding="utf-8") as f:
        json.dump(dict(jar_sha256=pin, fixture_sha256=FIXTURE_SHA, counts=dict(counts),
                       cases=cases, controls=extra), f, sort_keys=True, indent=2)
        f.write("\n")
    print(dict(counts), extra)


if __name__ == "__main__":
    main()
