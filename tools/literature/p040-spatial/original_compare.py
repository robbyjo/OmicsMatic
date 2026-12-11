"""Compare direct imcRtools outputs, the two original study fields and coordinate calculations."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path


def table(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def number(value):
    return math.nan if value in ("NA","NaN") else float(value)


def equal(x, y):
    return (math.isnan(x) and math.isnan(y)) or math.isclose(x, y, rel_tol=1e-12, abs_tol=1e-10)


def nearest(cell, group, membership):
    """Independent signed minimum in the Euclidean coordinate system of one field."""
    x, y = number(cell["x"]), number(cell["y"])
    target = membership[cell["cell_id"]]
    opposite = [a for a in group if membership[a["cell_id"]] != target]
    if not opposite:
        return math.nan
    d = min(math.hypot(number(a["x"])-x, number(a["y"])-y) for a in opposite)
    return -d if target else d


def analyze(directory, deposited):
    run = json.loads((directory/"run.json").read_bytes())
    cells = {r["cell_id"]:r for r in table(directory/"cells.tsv")}
    assert set(cells) == set(deposited) and len(cells) == run["cells"] == 5860
    by_roi = defaultdict(list)
    for r in cells.values():
        by_roi[r["roi"]].append(r)
    assert set(by_roi) == {"P007_9","P016_8"}
    as_edges = lambda name: [(r["from"],r["to"]) for r in table(directory/name)]
    stored = as_edges("stored-edges.tsv")
    rebuilt = as_edges("rebuilt-edges.tsv")
    assert len(stored) == len(set(stored)) and set(stored) == set(rebuilt) and len(stored)==len(rebuilt)
    assert set(stored) == {(j,i) for i,j in stored}
    for i,j in stored:
        a,b = cells[i],cells[j]
        assert i!=j and a["roi"]==b["roi"] and math.hypot(number(a["x"])-number(b["x"]),number(a["y"])-number(b["y"]))<=20+1e-10

    counts = Counter((i,cells[j]["level2"]) for i,j in stored)
    degree = Counter(i for i,j in stored)
    subtypes = {cell["level2"] for cell in cells.values()}
    count_compared = prop_compared = 0
    for field,prop in (("counts.tsv",False),("proportions.tsv",True)):
        rows = table(directory/field)
        assert {r["cell_id"] for r in rows} == set(cells)
        for row in rows:
            i = row.pop("cell_id")
            assert set(row)==subtypes
            for label,s in row.items():
                n=counts[(i,label)]
                if prop:
                    assert equal(number(s),n/degree[i] if degree[i] else 0)
                    prop_compared+=1
                else:
                    assert int(s)==n
                    count_compared+=1

    targets = {field:{i:r["level1"] == lab for i,r in cells.items()}
               for field,lab in (("distance_dc","DC"),("distance_cd8","CD8T"))}
    targets["distance_dyad"] = {i:(r["level1"]=="CD8T" and number(r["distance_dc"])<15 or
                                    r["level1"]=="DC" and number(r["distance_cd8"])<15)
                                for i,r in cells.items()}
    for field,ref in (("distance_dc","Distance_to_DC"),("distance_cd8","Distance_to_CD8"),
                      ("distance_dyad","Distance_to_DC_CD8_dyad")):
        for i,cell in cells.items():
            actual = number(cell[field]); expected = nearest(cell,by_roi[cell["roi"]],targets[field])
            assert equal(actual,expected) and equal(actual,number(deposited[i][ref])),(i,field,actual,expected)
            if field == "distance_dyad":
                assert (cell["dyad"]=="TRUE")==targets[field][i]==(deposited[i]["CD8_DC_dyad"]=="TRUE")
                assert cell["dyad_distance_bin"] == deposited[i]["Distance_to_CD8_DC_dyad_binned"]
    totals=Counter((r["roi"],r["level1"]) for r in cells.values())
    interactions=Counter((cells[i]["roi"],cells[i]["level1"],cells[j]["level1"]) for i,j in stored)
    observed = table(directory/"observed-classic.tsv")
    tested = table(directory/"tested-classic.tsv")
    keyed = lambda r:(r["group_by"],r["from_label"],r["to_label"])
    observed_counts = {keyed(r):number(r["ct"]) for r in observed}
    assert set(observed_counts)=={keyed(r) for r in tested} and len(observed)==len(tested)==run["interaction_rows"]
    for r in tested:
        key=keyed(r); n=totals[key[:2]]
        expected = interactions[key]/n if n and totals[(key[0],key[2])] else math.nan
        assert equal(expected,observed_counts[key]) and equal(number(r["ct"]),observed_counts[key])
    return dict(version=run["versions"]["imcRtools"],distance_function=run["distance_api"],roi_cells={k:len(v) for k,v in by_roi.items()},
                matched_directed_delaunay_edges=len(stored),matched_neighborhood_counts=count_compared,
                matched_neighborhood_proportions=prop_compared,coordinate_and_deposited_distance_comparisons=3*len(cells),
                matched_dyad_membership_and_bin_rows=len(cells),matched_classic_mean_rows=len(tested),
                direction_counts=dict(Counter(r["interaction"] for r in tested)),
                significance_scores=dict(Counter(r["sigval"] for r in tested)),
                permutations=run["permutations"],rng=run["permutation_rng_seed"],
                files_sha256={f.name:sha(f) for f in sorted(directory.glob("*.tsv"))})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("deposited",type=Path)
    p.add_argument("versions",type=Path,nargs="+")
    a=p.parse_args()
    source={r["cell_id"]:r for r in table(a.deposited)}
    results=[analyze(path,source) for path in a.versions]
    original_tables=[table(path/"tested-classic.tsv") for path in a.versions]
    common = set.intersection(*(set(rows[0]) for rows in original_tables))
    comparisons = {}
    for j,rows in enumerate(original_tables[1:],1):
        assert len(rows)==len(original_tables[0])
        columns = {key:sum(left[key]!=right[key] for left,right in zip(original_tables[0],rows))
                   for key in sorted(common)}
        comparisons[results[j]["version"]]=dict(differing_rows_by_shared_column=columns,
                                                    additional_columns=sorted(set(rows[0])-common))
    print(json.dumps(dict(status="PASS",cross_version_permutations=comparisons,source_fields=["P007_9","P016_8"],deposited_sha256=sha(a.deposited),cases=results),indent=2))
