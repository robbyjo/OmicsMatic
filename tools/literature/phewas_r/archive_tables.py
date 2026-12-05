"""Archive just the three PheWAS 0.99.6 release tables for Java-only restoration."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original


PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/phewas/0.99.6/tsv-v1/"
COMMIT = "e6a726dd4c5a5a3365e484254aa9fadfcb24c001"
PINS = {
    "phecode_map.tsv": (84532, 1743851, "a472a37371719bb67052387395e485899601de7cd40bb0f36787f7c6dfb081f6"),
    "phecode_map_icd10.tsv": (9505, 159629, "0dd5b9ec52983d5e19a9fd4cf84e0ba25d0a3a2411fec7aea8c39ca9e0392f1b"),
    "phecode_rollup_map.tsv": (3319, 36237, "b685cc40e41da76ca926bc72e5c378678497ae22150c6dea29e57028a79f7a72")}


def archive(export, destination):
    manifest = json.loads((export/"reference-export.json").read_text())
    if manifest["commit"] != COMMIT or set(manifest["tables"]) != set(PINS):
        raise ValueError("Expected the exact 0.99.6 reference export")
    records = []
    for name, (rows, size, sha) in PINS.items():
        path = export/name
        content = path.read_bytes()
        row = {"rows": rows, "bytes": size, "sha256": sha}
        if (len(content) != size or hashlib.sha256(content).hexdigest() != sha or
                content.count(b"\n") != rows+1 or manifest["tables"][name] != row):
            raise ValueError("Release TSV changed: " + name)
        row["source_rda"] = "data/" + path.stem + ".rda"
        records.append(mirror_original(path, name, row, PREFIX))
    receipt = {"release": "0.99.6", "commit": COMMIT, "prefix": PREFIX, "files": records,
               "total_bytes": sum(spec[1] for spec in PINS.values()),
               "encoding": "UTF-8, tabs, LF, header present; literal strings in original row order."}
    destination.write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, required=True)
    parser.add_argument("--receipt", type=Path, required=True)
    args = parser.parse_args()
    archive(args.export, args.receipt)
