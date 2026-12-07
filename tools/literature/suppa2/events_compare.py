#!/usr/bin/env python3
"""Compare every event, transcript membership and browser exon from two generateEvents output trees."""
import argparse
import collections
import hashlib
import json
from pathlib import Path

PROFILES = ("strict", "variable", "pool", "ioi", "pool-ioi")
TYPES = ("SE", "A3", "A5", "MX", "RI", "AF", "AL")


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def table(path):
    with path.open() as source:
        header = source.readline()
        data = {}
        for line in source:
            seqname, gene, eid, positive, total = line.rstrip("\n").split("\t")
            key = (seqname, gene, eid)
            if key in data:
                raise ValueError(f"Duplicate event {key!r} in {path}")
            data[key] = (tuple(positive.split(",")), tuple(total.split(",")))
    return header, data


def compare_table(expected, actual):
    h1, left = table(expected)
    h2, right = table(actual)
    assert h1 == h2
    shared = left.keys() & right.keys()
    diff_positive = [key for key in shared if sorted(left[key][0]) != sorted(right[key][0])]
    diff_ordered = [key for key in shared if left[key][0] != right[key][0]]
    diff_total = [key for key in shared if sorted(left[key][1]) != sorted(right[key][1])]
    error = (set(left) ^ set(right)) | set(diff_positive) | set(diff_total)
    signs = collections.Counter(key[2].rsplit(":", 1)[-1] for key in left) if expected.suffix == ".ioe" else {}
    return {
        "original_rows": len(left), "java_rows": len(right), "original_positive_memberships": sum(len(row[0]) for row in left.values()),
        "original_denominator_memberships": sum(len(row[1]) for row in left.values()), "strand_counts": dict(signs),
        "missing": len(left.keys() - right.keys()), "extra": len(right.keys() - left.keys()),
        "positive_mismatches": len(diff_positive), "positive_order_mismatches": len(diff_ordered),
        "denominator_mismatches": len(diff_total), "original_sha256": digest(expected), "java_sha256": digest(actual),
        "byte_identical": digest(expected) == digest(actual),
        "example_mismatches": [dict(id=key, original=left.get(key), java=right.get(key)) for key in sorted(error)[:3]],
    }


def compare_track(expected, actual):
    # Source ordering of independent intervals is immaterial. Preserve duplicate records and both form IDs.
    left, right = (collections.Counter(p.read_text().splitlines()) for p in (expected, actual))
    return {"annotation_lines": sum(left.values()) - 1, "missing": sum((left - right).values()),
            "extra": sum((right - left).values()), "original_sha256": digest(expected), "java_sha256": digest(actual)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("original", "java", "gtf", "out"):
        ap.add_argument("--" + key, required=True, type=Path)
    ap.add_argument("--jar", type=Path)
    opts = ap.parse_args()
    records = []
    for profile in PROFILES:
        ref, new = opts.original / profile, opts.java / profile
        ioi = profile.endswith("ioi")
        tables = ["events.ioi"] if ioi else [
            f"events_{kind}_{'variable_10' if profile == 'variable' else 'strict'}.ioe" for kind in TYPES]
        for name in tables:
            record = {"profile": profile, "table": name, **compare_table(ref / name, new / name)}
            if not ioi:
                track = Path(name).with_suffix(".gtf")
                record["track"] = compare_track(ref / track, new / track)
            records.append(record)
    mismatch = sum(r["positive_mismatches"] + r["denominator_mismatches"] + r["missing"] + r["extra"] +
                   r.get("track", {}).get("missing", 0) + r.get("track", {}).get("extra", 0) for r in records)
    info = {"status": "PASS" if not mismatch else "FAIL", "profiles": list(PROFILES), "release": "SUPPA 2.3",
            "gtf_sha256": digest(opts.gtf), "jar_sha256": digest(opts.jar) if opts.jar else None, "comparisons": records,
            "matched_event_or_isoform_rows": sum(r["original_rows"] for r in records) if not mismatch else None,
            "visualization_exons": sum(r.get("track", {}).get("annotation_lines", 0) for r in records),
            "differing_positive_order": sum(r["positive_order_mismatches"] for r in records),
            "canonical_comparison": "Keyed alternative membership retains multiplicity. The source writes total transcripts using unordered Python sets. Browser tracks retain each original interval and alternative-form identifier."}
    opts.out.write_text(json.dumps(info, indent=2) + "\n")
    print({k:v for k,v in info.items() if k not in ("comparisons","profiles","canonical_comparison")})
    if mismatch:
        for record in records:
            if record["example_mismatches"]: print(record["table"], record["example_mismatches"][:1])
        raise SystemExit(1)


if __name__ == "__main__":
    main()
