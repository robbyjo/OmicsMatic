"""Score P078 Hazleton calls against the authors' two ancIBD interval releases.

Both references are outputs of another caller. Summaries measure agreement;
the four Afanasievo individuals used to benchmark GERMLINE2 are a separate cohort.
"""

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import io
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

from study_run import records, sha256


def person_pair(s1, s2):
    return tuple(sorted((s1, s2)))


def interval(row):
    left, right = float(row["StartM"]) * 100, float(row["EndM"]) * 100
    if left >= right:
        raise ValueError("Invalid published interval endpoints")
    return (person_pair(row["iid1"], row["iid2"]), left, right)


def span_covered(start, end, intervals):
    length, previous = 0, start
    for left, right in sorted(intervals):
        left = max(start, left, previous)
        right = min(end, right)
        if right > left:
            length += right - left
            previous = right
    return length


def compare(g2, reference):
    def overlaps(source, target):
        by_pair = defaultdict(list)
        for pair, left, right in target:
            by_pair[pair].append((left, right))
        return [
            (right - left, span_covered(left, right, by_pair[pair]))
            for pair, left, right in source
        ]

    obs = overlaps(g2, reference)
    ref = overlaps(reference, g2)
    length = sum(value for value, _ in ref)
    qualified = sum(value for value, overlap in ref if overlap >= value / 2)
    return {
        "reference_intervals": len(ref),
        "reference_pairs": len({pair for pair, _, _ in reference}),
        "between_person_calls": len(obs),
        "reference_segments_at_least_half_covered": sum(
            overlap >= value / 2 for value, overlap in ref
        ),
        "fraction_total_reference_length_in_at_least_half_covered_segments": round(
            qualified / length, 7
        )
        if length
        else None,
        "mean_reference_fraction_covered": round(
            sum(overlap / value for value, overlap in ref) / len(ref), 7
        )
        if ref
        else None,
        "reference_total_cM": round(length, 6),
        "covered_reference_cM": round(sum(overlap for _, overlap in ref), 6),
        "calls_at_least_half_covered_by_reference": sum(
            overlap >= value / 2 for value, overlap in obs
        ),
    }


def genetic_coordinates(map_path):
    positions, distances = [], []
    with map_path.open() as stream:
        next(stream)
        for line in stream:
            pos, _, cm = line.split()
            positions.append(int(pos))
            distances.append(float(cm))

    def interp(pos):
        i = bisect_left(positions, pos)
        if i == len(positions):
            return distances[-1]
        if positions[i] == pos or i == 0:
            return distances[i]
        fraction = (pos - positions[i - 1]) / (positions[i] - positions[i - 1])
        return distances[i - 1] + fraction * (distances[i] - distances[i - 1])

    return interp


def publication(refs, people):
    ancient = {"I2105", "I3950", "I5273", "I5279"}
    scope = {}
    intervals = defaultdict(list)
    path = refs / "ibd220.ibd.v54.1.pub.tsv.zip"
    counts = Counter()
    observed = set()
    with zipfile.ZipFile(path) as archive:
        with archive.open("ibd220.ibd.v54.1.pub.tsv") as member:
            for row in csv.DictReader(io.TextIOWrapper(member), delimiter="\t"):
                pair = {row["iid1"], row["iid2"]}
                observed.update(pair & (people | ancient))
                counts["all_rows"] += 1
                if pair <= people and len(pair) == 2:
                    counts["hazleton_pair_rows_all_chromosomes"] += 1
                    intervals[int(row["ch"])].append(interval(row))
                if pair <= ancient and len(pair) == 2:
                    counts["afanasievo_pair_rows_all_chromosomes"] += 1
    scope.update(counts)
    scope["hazleton_ids_present_anywhere_by_exact_label"] = sorted(observed & people)
    scope["afanasievo_ids_present_anywhere_by_exact_label"] = sorted(observed & ancient)
    scope["hazleton_rows_by_chromosome"] = {
        str(ch): len(v) for ch, v in sorted(intervals.items())
    }
    scope["comparison_labels"] = "Exact published IDs, without alias rewriting."
    return intervals, scope


def workbook_sheets(path):
    with zipfile.ZipFile(path) as archive:
        root = ET.fromstring(archive.read("xl/workbook.xml"))
    ns = {"x": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    return [s.attrib["name"] for s in root.findall(".//x:sheet", ns)]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("refs", "inputs", "runs", "output"):
        p.add_argument(key, type=Path)
    a = p.parse_args()
    panels = json.loads((a.inputs / "STUDY-INPUTS.json").read_text())
    report = json.loads((a.runs / "RUNS.json").read_text())
    with (a.refs / "reported-chr20.tsv").open() as stream:
        example = [interval(r) for r in csv.DictReader(stream, delimiter="\t")]
    archive, report["zenodo_published_release"] = publication(
        a.refs, set(panels["samples"])
    )
    report["extended_data_figure_2_sheets"] = workbook_sheets(a.refs / "P078-ED2.xlsx")
    report["reference_note"] = (
        "Pairwise genetic cM overlap with published ancIBD using the union of "
        "segments for the same two individuals. These released outputs are reference calls, "
        "not confirmed genealogical truth. Null ratios have a zero denominator."
    )
    report["input_manifest_sha256"] = sha256(a.inputs / "STUDY-INPUTS.json")
    maps = {
        name: genetic_coordinates(a.inputs / name / "input.map")
        for name in panels["profiles"]
    }
    for r in report["runs"]:
        prof = r["profile"]
        setting = r["setting"]
        calls = records(a.runs / prof / setting / "direct.match")
        between = []
        map_length_error = []
        for sid1, sid2, left, right, cm, _, _ in calls:
            pair = person_pair(sid1.split(".")[0], sid2.split(".")[0])
            if any(person not in panels["samples"] for person in pair):
                raise ValueError("Unknown individual in GERMLINE2 calls")
            start, end = maps[prof](left), maps[prof](right)
            if end <= start:
                raise ValueError("Non-positive map span")
            map_length_error.append(abs((end - start) - cm))
            if pair[0] != pair[1]:
                between.append((pair, start, end))
        r["within_person_calls"] = len(calls) - len(between)
        r["between_person_calls"] = len(between)
        r["between_person_pairs"] = len({pair for pair, _, _ in between})
        r["maximum_absolute_map_length_minus_printed_cM"] = round(
            max(map_length_error, default=0), 8
        )
        ch = int(prof.split("-")[0][3:])
        r["zenodo_exact_labels"] = compare(between, archive[ch])
        if ch == 20:
            r["author_chr20_testfile"] = compare(between, example)
    report["executions"] = len(report["runs"]) * 3
    if any(
        not all(r["all_seven_fields_equal_as_multisets"].values())
        for r in report["runs"]
    ):
        report["status"] = "DISCREPANCY"
    else:
        report["status"] = "PASS"
    with a.output.open("x") as out:
        json.dump(report, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
