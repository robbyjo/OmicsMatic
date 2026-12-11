"""Report source-graph and regenerated Delaunay edge differences for all P040 images."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path


def rows(p):
    with p.open(encoding="utf8",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read_graph(path,cells,cutoff):
    pairs=set()
    repeats=too_long=0
    maximum=0
    for r in rows(path):
        i,j=int(r["from"]),int(r["to"])
        im,x,y=cells[i]
        dest,a,b=cells[j]
        assert im==dest and 0<i<2**32 and 0<j<2**32
        d=math.hypot(x-a,y-b)
        maximum=max(maximum,d)
        too_long+=d>cutoff+1e-9
        key=(i<<32)|j
        repeats+=key in pairs
        pairs.add(key)
    return pairs,dict(unique_directed_edges=len(pairs),duplicate_rows=repeats,edges_over_cutoff=too_long,
                      max_distance=maximum,sha256=sha(path))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("cells","deposited","regenerated","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    cells={int(r["cell_id"]):(r["image"],float(r["x"]),float(r["y"])) for r in rows(a.cells)}
    stored,s=read_graph(a.deposited,cells,20)
    built,b=read_graph(a.regenerated,cells,20)
    assert not b["edges_over_cutoff"] and not b["duplicate_rows"]
    lost=Counter(cells[k>>32][0] for k in stored if k not in built)
    gained=Counter(cells[k>>32][0] for k in built if k not in stored)
    with a.out.open("x",encoding="utf8") as f:
        json.dump(dict(status="compared",cells=len(cells),images=len({v[0] for v in cells.values()}),
                       deposited=s,regenerated=b,matching=len(stored)-sum(lost.values()),
                       deposited_only=sum(lost.values()),regenerated_only=sum(gained.values()),
                       images_with_different_edges=len(set(lost)|set(gained))),f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
