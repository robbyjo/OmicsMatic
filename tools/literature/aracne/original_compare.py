#!/usr/bin/env python3
"""Independently run and compare the privately supplied 2016 software and the packaged CLI."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def network(path):
    with path.open() as f:
        rows = csv.DictReader(f, delimiter="\t")
        assert rows.fieldnames in (["Regulator", "Target", "MI"], ["Regulator", "Target", "MI", "pvalue"])
        result = {}
        for row in rows:
            key = row["Regulator"], row["Target"]
            assert key not in result, key
            result[key] = tuple(float(row[x]) for x in rows.fieldnames[2:])
        return result


def compare(left, right):
    a, b = network(left), network(right)
    common = a.keys() & b.keys()
    return {
        "direct_edges": len(a), "compared_edges": len(b), "matched_keys": len(common),
        "only_direct": len(a.keys() - b.keys()), "only_compared": len(b.keys() - a.keys()),
        "max_abs_mi": max((abs(a[k][0] - b[k][0]) for k in common), default=0),
        "max_abs_pvalue": max((abs(a[k][1] - b[k][1]) for k in common if len(a[k]) == 2), default=None),
        "identical_numeric_rows": sum(a[k] == b[k] for k in common),
    }


def canonical_bootstraps(folder):
    hashes = []
    for path in folder.glob("bootstrapNetwork_*.txt"):
        rows = sorted(path.read_bytes().splitlines())
        hashes.append(hashlib.sha256(b"\n".join(rows)).hexdigest())
    return sorted(hashes)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("jar", "java8", "omicsmatic", "reference", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--java", default="java", help="Modern JVM for OmicsMatic")
    p.add_argument("--prepare", type=Path, default=Path(__file__).with_name("original_bcell_panel.R"))
    a = p.parse_args()
    base = a.out.absolute()
    base.mkdir(mode=0o700)
    ar = a.jar.absolute()
    ref = a.reference.absolute()
    assert sha(ar) == "7fefa7ff7b908decfba46a0c1517f709cb1a7494b287afab85d7da758f2da5d1"
    assert sha(ref) == "dbf484e65770ed662c08c31c61138895fc281959b869f95f0b926bf1d9956261"
    app = [a.java, "-jar", a.omicsmatic.absolute(), "aracne-ap"]
    original = [a.java8.absolute(), "-Xmx1g", "-jar", ar]
    info = {"sourceforge_release": "2016-04-01", "aracne_jar_sha256": sha(ar),
            "omicsmatic_jar_sha256": sha(a.omicsmatic), "reference_sha256": sha(ref),
            "bcellViper_release": "1.48.0", "seed_first": 11, "pvalue": 0.01,
            "samples_per_class": {"Cord blood": 5, "N": 5, "M": 5, "CB": 5, "CC": 5}, "panels": {}}
    info["java8_version"] = subprocess.run([a.java8, "-version"], capture_output=True, text=True, check=True).stderr.strip()
    def run(cmd, name, required=True):
        with (base / (name + ".log")).open("wb") as f:
            return subprocess.run(cmd, stdout=f, stderr=subprocess.STDOUT, check=required, timeout=7200).returncode
    def compare_result(path, result):
        return compare(path, result / "network.tsv")
    for panel in ("compact", "full"):
        source = base / panel
        run(["Rscript", "--vanilla", a.prepare.absolute(), ref, source] + (["full"] if panel == "full" else []), panel + "-prepare")
        x, r = source / "expression.tsv", source / "regulators.txt"
        counts = {"genes": sum(1 for _ in x.open()) - 1, "regulators": len(r.read_text().splitlines()),
                  "samples": 25, "expression_sha256": sha(x), "regulators_sha256": sha(r), "comparisons": {}}
        info["panels"][panel] = counts
        owner = ["-e", x, "-t", r, "-p", ".01", "--threads", "2"]
        wrapped = ["--expression", x, "--regulators", r, "--pvalue", ".01", "--threads", "2",
                   "--seed", "11", "--jar", ar, "--java8", a.java8.absolute()]
        if panel == "compact":
            d = base / "direct-calibration"
            d.mkdir()
            run(original + owner + ["-s", "11", "-o", d, "--calculateThreshold"], "calculate")
            calibration, = d.glob("miThreshold_*.txt")
            info["calibrated_mi_threshold_nats"] = float(calibration.read_text())
            info["calibration_sha256"] = sha(calibration)
        for condition in ("no-dpi", "dpi"):
            d = base / f"{panel}-direct-{condition}"
            d.mkdir()
            shutil.copy(calibration, d)
            out = base / f"{panel}-packaged-{condition}"
            run(original + owner + ["-o", d, "-s", "11", "--nobootstrap"] + (["--nodpi"] if condition == "no-dpi" else []), d.name)
            optional = [] if panel == "compact" and condition == "no-dpi" else ["--calibration", calibration]
            run(app + ["infer-original"] + wrapped + ["--out", out] + optional + (["--no-dpi"] if condition == "no-dpi" else []), out.name)
            entry = compare_result(d / "nobootstrap_network.txt", out)
            packaged_cal, = (out / "upstream").glob("miThreshold_*.txt")
            entry["calibration_matches"] = sha(packaged_cal) == sha(calibration)
            counts["comparisons"][condition] = entry
        d = base / f"{panel}-direct-no-dpi" / "nobootstrap_network.txt"
        expected = base / f"{panel}-direct-dpi" / "nobootstrap_network.txt"
        counts["direct_dpi_edges_removed"] = len(network(d).keys() - network(expected).keys())
        out = base / f"{panel}-native-dpi"
        code = run(app + ["dpi", "--edges", d, "--out", out], out.name, required=False)
        if code:
            counts["comparisons"]["native_dpi_from_original_mi"] = {
                "exit_code": code, "warning": (out / "WARNINGS.md").read_text().strip()}
        else:
            counts["comparisons"]["native_dpi_from_original_mi"] = compare_result(expected, out)
        if panel == "full":
            continue
        d = base / "direct-bootstrap"
        d.mkdir()
        shutil.copy(calibration, d)
        for seed in range(11, 31):
            run(original + owner + ["-s", str(seed), "-o", d], f"bootstrap-{seed}")
        for correction in ("bonferroni", "uncorrected"):
            run(original + ["-o", d, "--consolidate"] + (["--nobonferroni"] if correction == "uncorrected" else []), correction)
            out = base / ("packaged-" + correction)
            run(app + ["network-original"] + wrapped + ["--bootstraps", "20", "--calibration", calibration, "--out", out]
                + (["--no-bonferroni"] if correction == "uncorrected" else []), out.name)
            entry = compare_result(d / "network.txt", out)
            h, g = canonical_bootstraps(d), canonical_bootstraps(out / "upstream")
            entry["direct_bootstraps"], entry["packaged_bootstraps"] = len(h), len(g)
            entry["identical_bootstrap_set"] = h == g
            counts["comparisons"][correction] = entry
    entries = [v for panel in info["panels"].values() for v in panel["comparisons"].values()]
    info["all_checks_passed"] = all((e.get("exit_code", 0) == 0 and e["only_direct"] == e["only_compared"] == 0 and e["max_abs_mi"] <= 1e-12
            and (e["max_abs_pvalue"] or 0.0) <= 1e-12 and e.get("calibration_matches", True)
            and e.get("identical_bootstrap_set", True)) for e in entries)
    (base / "ORIGINAL-RESULTS.json").write_text(json.dumps(info, indent=2) + "\n")
    if not info["all_checks_passed"]:
        raise SystemExit("At least one comparator differs. Inspect ORIGINAL-RESULTS.json.")


if __name__ == "__main__":
    main()
