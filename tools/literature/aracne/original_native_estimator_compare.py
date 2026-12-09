#!/usr/bin/env python3
"""Compare native AP edge selection and MI separately from the process adapter and DPI-only tests."""
import argparse
import csv
import json
from pathlib import Path
import subprocess
from original_compare import compare, sha


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--qualification", required=True, type=Path, help="Completed private original_compare.py output directory")
    p.add_argument("--omicsmatic", required=True, type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    original = json.loads((a.qualification / "ORIGINAL-RESULTS.json").read_text())
    assert sha(a.omicsmatic) == original["omicsmatic_jar_sha256"]
    a.out.mkdir(mode=0o700)
    result = {"scope": "Native published-method AP versus direct unresampled ARACNe-AP on identical measured human expression",
              "calibrated_mi_threshold_nats": original["calibrated_mi_threshold_nats"],
              "omicsmatic_jar_sha256": sha(a.omicsmatic), "panels": {}}
    for panel in ("compact", "full"):
        src = a.qualification / panel
        x, r = src / "expression.tsv", src / "regulators.txt"
        assert sha(x) == original["panels"][panel]["expression_sha256"]
        assert sha(r) == original["panels"][panel]["regulators_sha256"]
        with x.open() as f:
            rows = csv.reader(f, delimiter="\t")
            next(rows)
            ties = sum(len(set(map(float, row[1:]))) < len(row) - 1 for row in rows)
        entry = {"expression_sha256": sha(x), "regulators_sha256": sha(r), "within_gene_tied_rows": ties}
        assert ties == 0
        result["panels"][panel] = entry
        for mode in ("no-dpi", "dpi"):
            dest = a.out / f"{panel}-{mode}"
            cmd = [a.java, "-Xmx2g", "-jar", a.omicsmatic.absolute(), "aracne-ap", "infer",
                   "--expression", x.absolute(), "--regulators", r.absolute(),
                   "--mi-threshold", str(original["calibrated_mi_threshold_nats"]), "--out", dest.absolute()]
            if mode == "no-dpi":
                cmd.append("--no-dpi")
            subprocess.run(cmd, check=True, timeout=3600)
            expected = a.qualification / f"{panel}-direct-{mode}" / "nobootstrap_network.txt"
            entry[mode] = compare(expected, dest / "network.tsv")
    (a.out / "ORIGINAL-NATIVE-ESTIMATOR.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
