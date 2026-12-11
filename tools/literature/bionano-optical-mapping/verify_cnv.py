"""Compare native inclusive CNV intervals with the original calls and per-label measurements."""
import argparse
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from statistics import fmean


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def records(path, first):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as stream:
        for line in stream:
            names = line.rstrip("\r\n").removeprefix("#h\t").removeprefix("#h ").lstrip("#").strip().split("\t")
            if names[0] == first:
                yield from csv.DictReader((line for line in stream if not line.startswith("#")),
                                          delimiter="\t", fieldnames=names)
                return
    raise ValueError(f"Missing {first} header in {path}")


def verify(calls, labels, output, minimum, maximum, exclude):
    grouped = defaultdict(list)
    for site in records(labels, "CMapId"):
        if int(site["LabelChannel"]) != 0:
            grouped[site["CMapId"]].append((float(site["Position"]),*[site[k] for k in
                        ("Coverage", "NormalizedCoverage", "fractionalCopyNumber")]))
    for sites in grouped.values():
        sites.sort()
    positions = {chrom:[s[0] for s in sites] for chrom,sites in grouped.items()}
    states, types = Counter(), Counter()
    raw_rows = aligned_sites = numerical_means = 0
    for row, observed in zip(records(calls, "Id"), records(output, "Id"), strict=True):
        assert all(row[k] == observed[k] for k in row), row["Id"]
        lo, hi, chrom = int(row["Start"]), int(row["End"]), row["Chromosome"]
        indices = positions.get(chrom, [])
        selected = grouped[chrom][bisect_left(indices,lo):bisect_right(indices,hi)]
        assert len(selected) == int(observed["labels"])
        rejected, unknown = False, False
        for threshold, column, above in [(minimum, "Confidence", False), (maximum, "Mask_overlap_fract", True)]:
            if threshold is None:
                continue
            if row[column] in {"", "NA", "NaN", "."}:
                unknown = True
            else:
                value = float(row[column])
                rejected |= (value > threshold) if above else (value < threshold)
        rejected |= exclude and row["Type"].endswith("_masked")
        state = "filtered" if rejected else "unassessable" if unknown else "retained"
        assert state == observed["review"], row["Id"]
        states[state] += 1
        types[row["Type"]] += 1
        raw_rows += 1
        aligned_sites += len(selected)
        for i, metric in enumerate(("raw_coverage", "normalized_coverage", "fractional_cn"), 1):
            vals = [float(s[i]) for s in selected if s[i] not in {"", ".", "NA", "NaN"}]
            assert len(vals) == int(observed[metric+"_n"])
            if vals:
                assert math.isclose(fmean(vals),float(observed[metric+"_mean"]),abs_tol=1e-10,rel_tol=1e-12), (row["Id"],metric)
                numerical_means += 1
            else:
                assert observed[metric+"_mean"] == "NA"
    return dict(matched_call_records=raw_rows, observed_label_sites=sum(map(len,grouped.values())),
                matched_label_assignments=aligned_sites, matched_finite_interval_means=numerical_means,
                call_types=dict(types), decisions=dict(states),calls_sha256=digest(calls),labels_sha256=digest(labels),
                checked_output_sha256=digest(output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("calls","labels","output"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--min-confidence",type=float)
    parser.add_argument("--max-mask-fraction",type=float)
    parser.add_argument("--exclude-masked",action="store_true")
    args = parser.parse_args()
    print(json.dumps(verify(args.calls,args.labels,args.output,args.min_confidence,args.max_mask_fraction,args.exclude_masked)))
