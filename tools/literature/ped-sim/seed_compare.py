"""Compare seeded P078 simulations against the source-data workbook and filtered notebook example."""
import argparse
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path

from bisect import bisect_right

def interpolate(grid, point):
    left = bisect_right(grid, point)-1
    if left==len(grid)-1 or grid[left]==point:
        return float(left)
    return left+(point-grid[left])/(grid[left+1]-grid[left])

CLASSES = {"Parent":"parent", "Full Sib":"sib", "Via Full Sib Deg. 6":"av5"}
CUTS = (8, 12, 16, 20)
FIELDS = ["max_IBD", *[f"{v}_IBD>{c}" for c in CUTS for v in ("sum","n")]]

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def segments(path, merge):
    pending = None
    with path.open() as f:
        for line in f:
            a,b,ch,start,end,state,first,last,length = line.split()
            row = [(a,b),int(ch),int(start),int(end),float(first),float(last),float(length)]
            if merge and pending and pending[:2]==row[:2] and pending[3]+1==row[2]:
                pending[3],pending[5] = row[3],row[5]
                pending[6] = pending[5]-pending[4]
            else:
                if pending:
                    yield pending
                pending = row
    if pending:
        yield pending

def measures(lengths):
    return [max((x for x in lengths if x>CUTS[0]),default=0), *[v for c in CUTS for v in
            (sum(x for x in lengths if x>c),sum(x>c for x in lengths))]]

def compare(group,target):
    counts = dict.fromkeys(FIELDS,0)
    maxima = dict.fromkeys(FIELDS,0.0)
    matched = 0
    for key,expected in target.items():
        flags = []
        for field,observed,source in zip(FIELDS,measures(group[key]),expected):
            diff = abs(observed-source)
            equal = diff <= (0.0 if field.startswith("n_") else 1e-5)
            maxima[field] = max(maxima[field],diff)
            counts[field] += int(equal)
            flags.append(equal)
        matched += int(all(flags))
    return {"rows":len(target),"all_fields_match":matched,"matching_by_field":counts,"maximum_absolute_difference":maxima}

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("run",type=Path)
    ap.add_argument("table",type=Path,help="P078 Table2_3b, exported with full precision")
    ap.add_argument("markers",type=Path,help="sorted chromosome/morgan TSV")
    ap.add_argument("--package-prefix",help="Directory prefix for three Java summaries")
    args = ap.parse_args()
    target = defaultdict(dict)
    with args.table.open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            if row["relationship"] in CLASSES:
                target[CLASSES[row["relationship"]]][(row["iid1"],row["iid2"])] = [float(row[k]) for k in FIELDS]
    assert {g:len(v) for g,v in target.items()}=={"parent":1,"sib":100,"av5":100}
    maps = defaultdict(list)
    with args.markers.open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            maps[int(row["chromosome"])].append(float(row["morgan"]))
    assert set(maps)==set(range(1,23)) and all(all(a<=b for a,b in zip(v,v[1:])) for v in maps.values())
    results = {}
    for group,expected in target.items():
        raw,marker = defaultdict(list),defaultdict(list)
        for key,ch,start,end,m1,m2,cm in segments(args.run/(group+".seg"),group=="sib"):
            if key not in expected or not cm>4:
                continue
            if (end-start)/cm>220:
                raw[key].append(cm)
            grid = maps[ch]
            left,right = [min(grid[-1],max(grid[0],v*.01)) for v in (m1,m2)]
            if right>left and (interpolate(grid,right)-interpolate(grid,left))/cm>220:
                marker[key].append(cm)
        results[group] = {"raw_against_workbook":compare(raw,expected),"marker_filtered_against_workbook":compare(marker,expected)}
        if args.package_prefix:
            packaged = Path(args.package_prefix+group)/"summary.tsv"
            with packaged.open() as f:
                observed = {(r["iid1"],r["iid2"]):[float(r[k]) for k in FIELDS] for r in csv.DictReader(f,delimiter="\t")}
            wanted = {k:observed[k] for k in expected if k in observed}
            tally = compare(marker,wanted)
            absent = set(expected)-set(wanted)
            correct = all(not marker[k] for k in absent)
            tally.update({"reported_pairs":len(wanted),"absent_prefiltered_pairs":len(absent),
                          "correct_absence":correct,"summary_sha256":digest(packaged)})
            if not correct or tally["all_fields_match"]!=len(wanted):
                raise ValueError(f"Packaged and independent summaries disagree for {group}: {tally}")
            results[group]["packaged_against_independent_marker_filter"] = tally
        if group=="parent":
            key = next(iter(expected))
            actual = measures(marker[key])
            results[group]["saved_filtered_parent"] = {"observed":dict(zip(FIELDS,actual)),"expected_n12":20,
                    "expected_sum12":3174.062140,"matched":actual[4]==20 and abs(actual[3]-3174.062140)<=1e-5}
    print(json.dumps({"program_sha256":digest(Path(__file__)),"marker_grid_sha256":digest(args.markers),
        "source_workbook_sha256":"289e60b2b78b909482f06ec1b2c0ec72faea0071b12782c56ca848c7af024f63",
        "nine_fields":FIELDS,"tolerance":"Exact counts and 0.00001 cM absolute for lengths",
        "filtered_comparison":"The deposited workbook and marker-filtered notebook use different processing.",
        "relationships":results},indent=2))

if __name__=="__main__":
    main()
