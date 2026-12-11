"""Compare native imcRtools results to source-rule calculations on complete, ID-matched cell and edge tables."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path


def data(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf8", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def checksum(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(2**20), b""):
            h.update(block)
        return h.hexdigest()


class Coordinates:
    """Exact nearest distance, expanding in ascending bound on absolute x-axis distance."""
    def __init__(self, cells):
        self.points = sorted((x, y) for name,x,y in cells)
        self.x = [x for x,y in self.points]

    def nearest(self, x, y):
        right = bisect_left(self.x, x)
        left = right - 1
        best = float("inf")
        while left >= 0 or right < len(self.points):
            a = x-self.x[left] if left >= 0 else float("inf")
            b = self.x[right]-x if right < len(self.points) else float("inf")
            dx = min(a,b)
            if dx*dx >= best:
                break
            if a < b:
                dy = self.points[left][1]-y
                left -= 1
            else:
                dy = self.points[right][1]-y
                right += 1
            best = min(best, dx*dx+dy*dy)
        return math.sqrt(best)


def signed(cells, targets):
    pos = Coordinates(row for row in cells if row[0] in targets)
    neg = Coordinates(row for row in cells if row[0] not in targets)
    if not pos.points or not neg.points:
        return dict.fromkeys((name for name,x,y in cells), math.nan)
    return {name:(-neg.nearest(x,y) if name in targets else pos.nearest(x,y)) for name,x,y in cells}


def same(text, expected):
    if math.isnan(expected):
        return text == "NA"
    return math.isclose(float(text), expected, rel_tol=1e-11, abs_tol=1e-9)


def verify(args):
    images,labels,nlabels={}, {}, {}
    for row in data(args.cells):
        name=row["cell_id"]
        if name in labels:
            raise ValueError("Duplicate source cell "+name)
        image=row["image"]
        labels[name]=(image,row[args.type_column])
        nlabels[name]=row[args.neighbor_column]
        images.setdefault(image,[]).append((name,float(row["x"]),float(row["y"])))
    levels=sorted(set(nlabels.values()))
    counts=defaultdict(Counter)
    edge_count=0
    for row in data(args.edges):
        start,end=row["from"],row["to"]
        assert labels[start][0]==labels[end][0]
        counts[start][nlabels[end]]+=1
        edge_count+=1
    columns=["phenotype:"+v for v in levels]
    seen=set()
    for raw,prop in zip(data(args.neighbors/"counts.tsv"),data(args.neighbors/"proportions.tsv"),strict=True):
        assert list(raw)[3:]==list(prop)[3:] and set(list(raw)[3:])==set(columns)
        name=raw["cell_id"]
        assert name not in seen and prop["cell_id"]==name and raw["image"]==prop["image"]==labels[name][0]
        seen.add(name)
        expected=counts.get(name,{})
        degree=sum(expected.values())
        assert int(raw["degree"])==int(prop["degree"])==degree
        for label,col in zip(levels,columns):
            n=expected.get(label,0)
            assert int(raw[col])==n and same(prop[col], n/degree if degree else 0), (name,label)
    assert seen==set(labels)
    distance_rows=iter(data(args.distances/"distances.tsv"))
    dyad_rows=iter(data(args.dyads/"dyads.tsv"))
    per_image={}
    for image, cells in images.items():
        select=lambda typ:{name for name,x,y in cells if labels[name][1]==typ}
        dc,cd8=signed(cells,select("DC")),signed(cells,select("CD8T"))
        uncertain,dyads=set(),set()
        for name,x,y in cells:
            typ=labels[name][1]
            if typ not in ("DC","CD8T"):
                continue
            v=cd8[name] if typ=="DC" else dc[name]
            if math.isnan(v):
                uncertain.add(name)
            if math.isnan(v) or v<15:
                dyads.add(name)
        to_dyad=signed(cells,dyads)
        by_bin=Counter()
        for name,x,y in cells:
            d,r=next(distance_rows),next(dyad_rows)
            assert d["cell_id"]==r["cell_id"]==name and d["image"]==r["image"]==image
            assert d["target"]=="DC" and same(d["signed_distance"],dc[name]) and same(r["distance_to_DC"],dc[name])
            assert same(r["distance_to_CD8T"],cd8[name])
            assert (r["source_NA_replaced"]=="true")==(name in uncertain)
            assert (r["CD8_DC_dyad"]=="true")==(name in dyads)
            v=to_dyad[name]
            interval="NA" if math.isnan(v) else "(-Inf,0]" if v<=0 else "(0,15]" if v<=15 else "(15,30]" if v<=30 else "(30, Inf]"
            assert same(r["distance_to_dyad"],v) and r["distance_bin"]==interval, name
            by_bin[interval]+=1
        per_image[image]=dict(cells=len(cells),dyad_cells=len(dyads),missing_dyads_promoted=len(uncertain),dyad_distance_bins=dict(by_bin))
    assert next(distance_rows,None) is None and next(dyad_rows,None) is None
    return dict(status="PASS",cells=len(labels),images=len(images),directed_edges=edge_count,phenotypes=levels,
                raw_neighbor_values=len(labels)*len(levels),proportion_values=len(labels)*len(levels),
                signed_distance_values=4*len(labels),dyad_cells=sum(r["dyad_cells"] for r in per_image.values()),
                missing_dyads_promoted=sum(r["missing_dyads_promoted"] for r in per_image.values()),
                dyad_distance_bins=dict(sum((Counter(x["dyad_distance_bins"]) for x in per_image.values()),Counter())),
                source_sha256={"cells":checksum(args.cells),"edges":checksum(args.edges)},
                output_sha256={f.name:checksum(f) for f in (args.neighbors/"counts.tsv",args.neighbors/"proportions.tsv",
                                                           args.distances/"distances.tsv",args.dyads/"dyads.tsv")})


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("cells","edges","neighbors","distances","dyads","out"):
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--type-column",default="celltype_level1")
    parser.add_argument("--neighbor-column",default="celltype_level2")
    args=parser.parse_args()
    result=verify(args)
    with args.out.open("x",encoding="utf8") as fp:
        json.dump(result,fp,indent=2)
        fp.write("\n")
