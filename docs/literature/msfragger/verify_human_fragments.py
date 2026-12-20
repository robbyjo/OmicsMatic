"""Validate both human-fragments modes against the pinned human controls. Python 3.11+."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def related(folder, table):
    """Compare separate first-hit files without pooling search settings or labels."""
    values = {}
    for _, node in ET.iterparse(next(folder.glob("*.pepXML")), events=("end",)):
        if node.tag.split("}")[-1] != "spectrum_query":
            continue
        hit, = node.findall("{*}search_result/{*}search_hit")
        scores = {item.get("name"): float(item.get("value")) for item in hit.findall("{*}search_score")}
        key = (node.get("start_scan"), node.get("assumed_charge"))
        require(key not in values and hit.get("hit_rank") == "1", "Repeated or non-primary pepXML hit.")
        values[key] = (hit.get("peptide"), scores["hyperscore"], scores["nextscore"], int(hit.get("num_matched_ions")))
        node.clear()
    pin = set()
    delta_errors = 0
    with next(folder.glob("*.pin")).open(encoding="utf-8") as source:
        for row in csv.DictReader(source, delimiter="\t", quoting=csv.QUOTE_NONE):
            charge = row["SpecId"].rsplit(".", 1)[1].split("_")[0]
            key = (row["ScanNr"], charge)
            require(key in values and key not in pin, "PIN scan and charge did not pair with pepXML.")
            pin.add(key)
            _, top, second, matched = values[key]
            require(abs(top-float(row["hyperscore"])) <= 1e-5 and int(row["matched_ion_num"]) == matched,
                    "PIN and pepXML hit fields disagree.")
            delta_errors += abs(top-second-float(row["delta_hyperscore"])) > 1e-5
    require(pin == values.keys(), "Incomplete PIN coverage.")
    seen = set()
    overlap = sequence = hyperscore = second_score = 0
    with table.open(encoding="utf-8") as source:
        for row in csv.DictReader(source, delimiter="\t", quoting=csv.QUOTE_NONE):
            if row["hit_rank"] != "1":
                continue
            key = (row["scannum"], row["charge"])
            require(key not in seen, "Duplicate top hit.")
            seen.add(key)
            if key in values:
                overlap += 1
                peptide, top, second, _ = values[key]
                if peptide == row["peptide"]:
                    sequence += 1
                    hyperscore += abs(top-float(row["hyperscore"])) <= 1e-5
                    second_score += abs(second-float(row["nextscore"])) <= 1e-5
    return dict(fragpipe_hits=len(pin), pin_delta_discrepancies=delta_errors, standalone_top_hits=len(seen),
                shared_scan_charge=overlap, same_peptide=sequence, same_peptide_and_score=hyperscore,
                same_peptide_and_nextscore=second_score)



def verify(args, scratch):
    folder = args.inputs.resolve()
    scripts = ["prepare_human_controls.py", "check_export.py", "check_peaks.py"]
    validate, exports, peaks = [runpy.run_path(str(HERE / script)) for script in scripts]
    validate["verify"](folder)
    hela = next(folder.glob("201*.tsv"))
    histone = next(folder.glob("F14*.tsv"))
    spectra = next(folder.glob("*.mzML"))
    outcomes = {}

    def run(name, mode, *options, expected="completed"):
        target = scratch / name
        code = {"completed": 0, "skipped": 3, "failed": 2}[expected]
        proc = subprocess.run([args.java, "-XX:ActiveProcessorCount=2", "-Xmx2g", "-jar",
                               args.jar.resolve(), "human-fragments", mode, *options,
                               "--out", target, "--no-config", "--no-log"],
                              capture_output=True, timeout=900, cwd=scratch)
        require(proc.returncode == code, f"{name} returned {proc.returncode}: {proc.stderr[-500:]!r}")
        status = json.loads((target / "analysis-status.json").read_text(encoding="utf-8"))
        require(status["status"] == expected and status["exit_code"] == code, f"{name} status")
        warnings = (target / "WARNINGS.md").read_text(encoding="utf-8")
        require(warnings.strip(), f"{name} warning missing")
        if code:
            require(not list(target.glob("*.tsv")), f"{name} retained a result")
        else:
            require("Licensed MSFragger execution skipped" in warnings, f"{name} license warning")
        outcomes[name] = {"status": expected, "exit_code": code}
        return target

    run("absent", "export", "--input", scratch / "absent.tsv", expected="skipped")
    bad = scratch / "bad.tsv"
    with hela.open(encoding="utf-8") as source:
        bad.write_text(source.readline() + source.readline() + "1\t2\n", encoding="utf-8")
    run("truncated", "export", "--input", bad, expected="failed")
    report = {"jar_sha256": sha(args.jar), "script_sha256": {p: sha(HERE / p) for p in scripts + [Path(__file__).name]},
              "outcomes": outcomes, "separate_searches": related(folder, hela)}
    for name, table in [("hela", hela), ("histone", histone)]:
        result = run(name, "export", "--input", table)
        report[name] = exports["check"](table, result)
    result = run("match", "match", "--spectra", spectra, "--input", hela,
                 "--da", "0.02", "--exclude-precursor", "1.5")
    report["match"] = peaks["check"](spectra, hela, result)
    report["status"] = "PASS"
    report["scope"] = "Independent calculations on human controls only. Licensed MSFragger and study searches skipped."
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    require(not args.out.exists(), "Choose a new report path.")
    with TemporaryDirectory(prefix="verify-human-fragments-") as scratch:
        report = verify(args, Path(scratch))
    with args.out.open("x", encoding="utf-8") as sink:
        json.dump(report, sink, indent=2, sort_keys=True, allow_nan=False)
        sink.write("\n")
    print("PASS. Independent human control checks only. See the JSON for disagreements with deposited scores.")


if __name__ == "__main__":
    main()
