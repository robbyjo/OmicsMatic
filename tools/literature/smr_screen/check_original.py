# SPDX-License-Identifier: GPL-3.0-or-later
"""Check SMR selection against all captured original 1.3.1 and 1.4.3 result tables."""

import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess
from zipfile import ZipFile


ARCHIVE = (Path(__file__).resolve().parents[3] /
           "src/test/resources/org/jlinalg/mr/smr/workflow-controls-v2.zip")
ARCHIVE_SHA256 = "76b092f99248904a62605bfa529dfbf870c6ec713cd9a57739b731530d81a57c"
# Tables, rows, header-only tables, unavailable HEIDI, included, excluded, skipped.
EXPECTED = {"p107": (18, 64, 2, 32, 32, 16, 16), "p189": (45, 162, 2, 108, 50, 45, 67)}
LEDGER = ("PROBE", "Decision", "SMR", "HEIDI", "COUNT")


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _table(raw, label):
    reader = csv.reader(io.StringIO(raw.decode("utf-8"), newline=""), delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader, [])
    _require(header and len(header) == len(set(header)), f"{label} missing or duplicate columns")
    rows = list(reader)
    _require(all(len(row) == len(header) for row in rows), f"{label} inconsistent row width")
    return header, rows


def _classify(row, multi):
    def criterion(name, test):
        if row[name] == "NA":
            return "MISSING"
        return "PASS" if test(Decimal(row[name])) else "FAIL"

    if multi:
        smr = criterion("p_SMR_multi", lambda p: p < Decimal("6.12e-6"))
        heidi = criterion("p_HEIDI", lambda p: p > Decimal(".01"))
        count = criterion("nsnp_HEIDI", lambda n: n > 3)
    else:
        smr = criterion("p_SMR", lambda p: p < Decimal(".05"))
        heidi = criterion("p_HEIDI", lambda p: p > Decimal(".05"))
        count = "UNUSED"
    statuses = (smr, heidi, count)
    decision = "EXCLUDE" if "FAIL" in statuses else "SKIP" if "MISSING" in statuses else "INCLUDE"
    return (row["probeID"], decision, *statuses)


def _case(cmd, folder, raw, name, profile, counts):
    folder.mkdir()
    source = folder / Path(name).name
    source.write_bytes(raw)
    dest = folder / "screen"
    header, rows = _table(raw, name)
    expected = [_classify(dict(zip(header, row)), profile == "p107") for row in rows]
    selected = [row for row, entry in zip(rows, expected) if entry[1] == "INCLUDE"]

    subprocess.run([*cmd, "--profile", profile, "--input", source, "--out", dest], check=True)
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    _require(status["exit_code"] == 0, f"{name} invalid analysis status")
    warnings = (dest / "WARNINGS.md").read_text(encoding="utf-8")
    _require(warnings.strip(), f"{name} missing warnings")
    if not rows:
        _require(re.search(r"\b(empty|header|zero|0|no)\b", warnings, re.IGNORECASE),
                 f"{name} missing header-only warning")

    fields, ledger = _table((dest / "eligibility.tsv").read_bytes(), name + " eligibility")
    _require(set(LEDGER) <= set(fields), f"{name} missing decision columns")
    indices = [fields.index(k) for k in LEDGER]
    actual = [tuple(row[i] for i in indices) for row in ledger]
    _require(len(actual) == len(expected), f"{name} wrong decision count")
    for found, wanted in zip(actual, expected):
        _require(found == wanted, f"{name} expected {wanted}, observed {found}")
    output = _table((dest / "selected.tsv").read_bytes(), name + " selected")
    _require(output == (header, selected), f"{name} changed selected header, values or row order")
    _require(source.read_bytes() == raw, f"{name} original result changed")

    counts["tables"] += 1
    counts["empty"] += int(not rows)
    counts["rows"] += len(rows)
    for _, decision, _, heidi, _ in actual:
        counts["missing_heidi"] += int(heidi == "MISSING")
        counts["decisions"][decision] += 1


def validate(cmd, root):
    """Run the CLI once per original file. Return deterministic counts by study profile."""
    raw = ARCHIVE.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    _require(digest == ARCHIVE_SHA256, "Restore the pinned SMR workflow-controls-v2.zip")
    root = Path(root)
    root.mkdir(parents=True, exist_ok=False)
    report = {"archive_sha256": digest}
    with ZipFile(io.BytesIO(raw)) as archive:
        for profile, suffix in (("p107", ".msmr"), ("p189", ".smr")):
            counts = dict(tables=0, rows=0, empty=0, missing_heidi=0,
                          decisions={"INCLUDE": 0, "EXCLUDE": 0, "SKIP": 0})
            names = sorted(name for name in archive.namelist() if name.endswith(suffix))
            for i, name in enumerate(names, 1):
                _case(cmd, root / f"{profile}-{i:02d}", archive.read(name), name, profile, counts)
            observed = (counts["tables"], counts["rows"], counts["empty"], counts["missing_heidi"],
                        *counts["decisions"].values())
            _require(observed == EXPECTED[profile], f"{profile} unexpected inventory {observed}")
            report[profile] = counts
    return report
