"""Qualify the packaged imcRtools commands against independently executed original R operations."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path


def rows(p):
    with p.open(encoding="utf8", newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def number(a,b):
    if a in ("NA","NaN","") or b in ("NA","NaN",""):
        return a in ("NA","NaN","") and b in ("NA","NaN","")
    try:
        return math.isclose(float(a),float(b),rel_tol=1e-10,abs_tol=1e-8)
    except ValueError:
        return a==b


def keyed(path,keys):
    result={}
    for row in rows(path):
        key=tuple(row.pop(k) for k in keys)
        if key in result:
            raise ValueError("Duplicate key in "+str(path))
        result[key]=row
    return result


def full_table(left,right,keys):
    a,b=keyed(left,keys),keyed(right,keys)
    assert a.keys()==b.keys(),(left.name,"source identifiers")
    fields=0
    for key,row in a.items():
        assert row.keys()==b[key].keys(), (left.name,"source columns")
        for k,x in row.items():
            assert number(x,b[key][k]),(left.name,key,k)
            fields+=1
    return dict(rows=len(a),data_fields=fields)


def sums(directory):
    return {p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(directory.glob("*.tsv"))}


def inspect(project,direct,kmeans):
    a=Counter((r["from"],r["to"]) for r in rows(direct/"rebuilt-edges.tsv"))
    b=Counter((r["from"],r["to"]) for r in rows(project/"graph/edges.tsv"))
    assert a==b
    stored=Counter((r["from"],r["to"]) for r in rows(direct/"stored-edges.tsv"))
    controls=keyed(direct/"cells.tsv",["cell_id"])
    distances=keyed(project/"distances/distances.tsv",["cell_id"])
    dyads=keyed(project/"dyads/dyads.tsv",["cell_id"])
    assert controls.keys()==distances.keys()==dyads.keys()
    for key,row in controls.items():
        assert row["sample_id"]==distances[key]["image"]==dyads[key]["image"]
        assert number(distances[key]["signed_distance"],row["distance_dc"])
        assert number(dyads[key]["distance_to_DC"],row["distance_dc"])
        assert number(dyads[key]["distance_to_CD8T"],row["distance_cd8"])
        assert dyads[key]["CD8_DC_dyad"]==row["dyad"].lower()
        assert number(dyads[key]["distance_to_dyad"],row["distance_dyad"])
        assert dyads[key]["distance_bin"].replace(" ","")==row["dyad_distance_bin"].replace(" ","")
    neighbors={}
    for name in ("counts.tsv","proportions.tsv"):
        source=keyed(direct/name,["cell_id"])
        actual=keyed(project/"neighbors"/name,["cell_id"])
        assert source.keys()==actual.keys()==controls.keys()
        checked=0
        for key,row in source.items():
            arow=actual[key]
            assert set(arow)=={"image","degree",*("phenotype:"+k for k in row)}
            for label,v in row.items():
                assert number(v,arow["phenotype:"+label])
                checked+=1
        neighbors[name]=checked
    clusters=keyed(project/"neighborhoods/clusters.tsv",["cell_id"])
    reference=keyed(kmeans/"clusters.tsv",["cell_id"])
    assert reference.keys()==clusters.keys()
    assert all(clusters[k]["cluster"]==r["cluster"] for k,r in reference.items())
    return dict(status="PASS",cells=len(controls),matched_rebuilt_edges=sum(b.values()),
                deposited_edges=sum(stored.values()),rebuilt_edges_also_deposited=sum((stored&b).values()),
                raw_distance_values_checked=4*len(controls),dyad_labels_and_bins_checked=2*len(controls),
                neighbor_matrix_fields=neighbors,
                original_interactions=full_table(direct/"tested-classic.tsv",project/"interactions/interactions.tsv",
                                                 ["group_by","from_label","to_label"]),
                original_kmeans=dict(assignments=len(reference),centers=full_table(kmeans/"centers.tsv",project/"neighborhoods/centers.tsv",["cluster"])),
                direct_sha256=sums(direct),direct_kmeans_sha256=sums(kmeans),
                packaged_sha256={op:sums(project/op) for op in ("graph","distances","dyads","neighbors","interactions","neighborhoods")})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("project","direct","kmeans","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    result=inspect(a.project,a.direct,a.kmeans)
    with a.out.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
