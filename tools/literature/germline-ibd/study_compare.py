"""Score ancient-panel classic GERMLINE calls against two author-released ancIBD interval sets."""
import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import runpy
import sys


def read_map(path):
    lookup = {}
    with path.open() as src:
        for line in src:
            ch, marker, cm, pos = line.split()
            lookup[int(pos)] = (ch, marker, float(cm))
    return lookup


def get_intervals(path, people, lookup):
    between, counts, max_cm_rounding = [], Counter(), 0.0
    with path.open() as src:
        for line in src:
            fid1, iid1, fid2, iid2, ch, bp1, bp2, id1, id2, _, length, unit, _, _, _ = line.split()
            if fid1 != iid1 or fid2 != iid2 or iid1 not in people or iid2 not in people:
                raise ValueError("Unexpected person identifier")
            c1, m1, cm1 = lookup[int(bp1)]
            c2, m2, cm2 = lookup[int(bp2)]
            if (c1, m1, c2, m2) != (ch, id1, ch, id2) or cm1 > cm2 or int(bp1) > int(bp2):
                raise ValueError("Output endpoint differs from the supplied map")
            counts[unit] += 1
            if unit == "cM":
                max_cm_rounding = max(max_cm_rounding, abs(float(length) - (cm2-cm1)))
            elif unit != "MB":
                raise ValueError("Unexpected distance unit")
            if iid1 != iid2 and cm1 < cm2:
                between.append((tuple(sorted((iid1, iid2))), cm1, cm2))
            else:
                counts["within_person" if iid1 == iid2 else "zero_genetic_span"] += 1
    return between, dict(counts), round(max_cm_rounding, 8)


def analyze(cfg, previous):
    manifest = json.loads((cfg.inputs / "STUDY-INPUTS.json").read_bytes())
    people = set(manifest["people"])
    report = json.loads((cfg.runs / "RUNS.json").read_bytes())
    with (cfg.refs / "reported-chr20.tsv").open() as src:
        example = [previous["interval"](row) for row in csv.DictReader(src, delimiter="\t")]
    if len(example) != 7:
        raise ValueError("Unexpected number of released chromosome 20 test intervals")
    publication, review = previous["publication"](cfg.refs, people)
    maps = {k: read_map(cfg.inputs / k / "input.map") for k in manifest["profiles"]}
    for row in report["runs"]:
        profile, setting = row["profile"], row["setting"]
        path = cfg.direct / profile / setting / "direct.match"
        if previous["sha256"](path) != row["output_sha256"]["direct"]:
            raise ValueError("Direct match file has changed")
        calls, counts, error = get_intervals(path, people, maps[profile])
        if sum(counts.get(k, 0) for k in ("cM", "MB")) != row["rows"]:
            raise ValueError("Unexpected match count")
        row["record_summary"] = counts
        row["max_genetic_map_minus_reported_cM"] = error
        ch = int(profile.split("-")[0][3:])
        row["zenodo_exact_labels"] = previous["compare"](calls, publication[ch])
        if ch == 20:
            row["chr20_seven_published_intervals"] = previous["compare"](calls, example)
    report["genomewide_release"] = review
    report["extended_data_figure_2_sheets"] = previous["workbook_sheets"](cfg.refs / "P078-ED2.xlsx")
    report["comparison"] = ("Same-pair cM intersection of the union of independent caller intervals. "
                            "Reference calls measure overlap on the Hazleton panels. Genealogical truth is unknown.")
    report["direct_executions"] = len(report["runs"])
    report["packaged_executions"] = sum(len(q["differences"]) for q in report["runs"])
    return report


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("refs", "inputs", "direct", "runs", "output"):
        p.add_argument(key, type=Path)
    p.add_argument("--previous-scripts", type=Path, default=Path(__file__).resolve().parent.parent / "germline2")
    args = p.parse_args()
    sys.path.insert(0, str(args.previous_scripts.resolve()))
    previous = runpy.run_path(str(args.previous_scripts / "study_compare.py"))
    result = analyze(args, previous)
    with args.output.open("x") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
