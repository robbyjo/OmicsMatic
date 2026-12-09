"""Verify ordered, signed DoRothEA imports through the packaged Java CLI."""
import argparse
import csv
import json
import subprocess
from collections import Counter
from itertools import zip_longest
from pathlib import Path

from confidence_sensitivity import DATA, LEVELS, sha


def verify(jar, source, context, folder):
    expected_hash, count = DATA[context]
    if sha(source) != expected_hash:
        raise ValueError(f"Wrong canonical TSV for {context}")
    output = folder / context
    command = ["java", "-Xmx1g", "-jar", str(jar.resolve()), "dorothea", "annotate",
               "--collection", f"human-{context}", "--regulons", str(source.resolve()),
               "--min-confidence", "E", "--out", str(output.resolve())]
    run = subprocess.run(command, cwd=folder, capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(f"Java {context} import failed ({run.returncode}): {run.stderr[-1200:]}")
    status = json.loads((output / "analysis-status.json").read_bytes())
    if status != {"status": "completed", "exit_code": 0}:
        raise ValueError(f"Unexpected full-import status: {status}")
    if (output / "query-summary.tsv").exists():
        raise ValueError("An unrequested query summary appeared on the full-table import")
    modes = Counter()
    records = 0
    annotation = output / "annotations.tsv"
    with source.open(encoding="utf8", newline="") as a, annotation.open(encoding="utf8", newline="") as b:
        incoming = csv.reader(a, delimiter="\t")
        outgoing = csv.reader(b, delimiter="\t")
        header = next(incoming)
        if header != ["tf", "confidence", "target", "mor"] or next(outgoing) != header + ["query_overlap"]:
            raise ValueError("Four-column source projection changed")
        for no, pair in enumerate(zip_longest(incoming, outgoing), 1):
            original, native = pair
            if original is None or native != original + ["ALL"]:
                raise ValueError(f"Ordered signed annotation differs on {context} row {no}")
            modes[(original[1], original[3])] += 1
            records += 1
    if records != count:
        raise ValueError(f"Incomplete {context} source or output")
    with (output / "confidence-counts.tsv").open(encoding="utf8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if [r["confidence"] for r in rows] != list(LEVELS):
        raise ValueError("Missing confidence tiers")
    for row in rows:
        for sign, mode in (("positive", "1"), ("negative", "-1")):
            for scope in ("source", "selected", "reported"):
                if int(row[f"{scope}_{sign}"]) != modes[row["confidence"], mode]:
                    raise ValueError(f"Grade/sign count mismatch in {context}")
    return {"source_tsv_sha256": expected_hash, "ordered_exact_records": records,
            "ordered_source_field_values": 4 * records, "all_overlap_labels_verified": records,
            "grade_sign_scope_counts_verified": 30, "annotation_sha256": sha(annotation),
            "confidence_counts_sha256": sha(output / "confidence-counts.tsv")}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--human-global", type=Path, required=True)
    p.add_argument("--human-pancancer", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    folder = a.out.resolve()
    folder.mkdir()
    reports = {key: verify(a.jar, path, key, folder) for key, path in
               (("global", a.human_global), ("pancancer", a.human_pancancer))}
    print(json.dumps({"status": "PASS", "jar_sha256": sha(a.jar), "confidence_cutoff": "E",
                      "query": None, "comparisons": reports, "program_sha256": sha(Path(__file__)),
                      "source_pins_program_sha256": sha(Path(__file__).with_name("confidence_sensitivity.py"))},
                     indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
