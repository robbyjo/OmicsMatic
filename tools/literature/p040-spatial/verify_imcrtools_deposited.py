"""Compare exported P040 distances and dyads with packaged Java, preserving observed discrepancies."""
import argparse
from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path

TARGETS = {
    "Distance_to_CD8": ("celltype_level1", "CD8T"),
    "Distance_to_CD8_nonNaive": ("celltype_level2", "CD8_nonNaive"),
    "Distance_to_CD8_Naive": ("celltype_level2", "CD8_Naive"),
    "Distance_to_DC": ("celltype_level1", "DC"),
    "Distance_to_MO": ("celltype_level1", "Macrophages"),
    "Distance_to_Treg": ("celltype_level1", "Tregs"),
    "Distance_to_Treg_nonNaive": ("celltype_level2", "Tregs_nonNaive"),
    "Distance_to_Treg_Naive": ("celltype_level2", "Tregs_Naive"),
    "Distance_to_CD4": ("celltype_level1", "CD4T"),
    "Distance_to_CD4_nonNaive": ("celltype_level2", "CD4_nonNaive"),
    "Distance_to_CD4_Naive": ("celltype_level2", "CD4_Naive"),
}


def rows(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def value(s):
    return math.nan if s in ("", "NA", "NaN") else float(s)


def compare(source, generated, source_name, output_name, kind):
    table={r["cell_id"]:r[output_name] for r in rows(generated)}
    n=0
    exact=Counter()
    error=0.0
    for r in rows(source):
        wanted,actual=r[source_name],table.pop(r["cell_id"])
        if kind=="numeric":
            a,b=value(wanted),value(actual)
            if math.isnan(a) or math.isnan(b):
                exact["matching_missing" if math.isnan(a) and math.isnan(b) else "different_missingness"]+=1
            else:
                exact["matching_finite" if math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-8) else "different_finite"]+=1
                error=max(error,abs(a-b))
        else:
            a,b=wanted.strip().lower().replace(" ",""),actual.strip().lower().replace(" ","")
            exact["matching" if a==b else "different"]+=1
        n+=1
    assert not table
    return dict(cells=n,counts=dict(exact),maximum_absolute_finite_difference=error if kind=="numeric" else None)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for x in ("cells","output-root","out"):
        p.add_argument("--"+x, type=Path, required=True)
    a=p.parse_args()
    results={}
    for name in TARGETS:
        results[name]=compare(a.cells,a.output_root/name/"distances.tsv",name,"signed_distance","numeric")
    for name,field,kind in [
            ("Distance_to_DC_CD8_dyad","distance_to_dyad","numeric"),
            ("CD8_DC_dyad","CD8_DC_dyad","boolean"),
            ("Distance_to_CD8_DC_dyad_binned","distance_bin","factor")]:
        results[name]=compare(a.cells,a.output_root/"dyads/dyads.tsv",name,field,kind)
    with a.out.open("x",encoding="utf8") as f:
        json.dump(dict(status="compared",source="Deposited P040 SpatialExperiment colData",targets=results),f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
