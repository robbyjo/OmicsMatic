#!/usr/bin/env python3
"""Independent P145 geometry controls. No author field measurements are assumed."""
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import csv
import sys
import numpy as np
from scipy.spatial.distance import cdist


def table(file):
    with file.open(encoding="utf8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(jar, d, dims):
    rng = np.random.default_rng(145)
    truth = []
    counts = []
    with (d/"spots.tsv").open("w", encoding="utf8") as s, (d/"fields.tsv").open("w", encoding="utf8") as f:
        print("image\ttime\tgroup\tid\tx\ty\tz",file=s)
        print("image\ttime\tplate\twell\tarea_um2\tkeep",file=f)
        for i in range(5):
            print("img",i,"plate","A",100+i,str(i!=2).lower(),sep="\t",file=f)
            q = rng.uniform(0,10,(240,3))
            ref = rng.uniform(0,10,(180,3))
            if dims == 2:
                q[:,2] = ref[:,2] = 0
            q[:2] = [-2,0,0]
            ref[0] = [-3,0,0]
            ref[1] = [-1,0,0]
            for group,points in (("HOMER1",q),("Syp",ref)):
                for j,p in enumerate(points):
                    print("img",i,group,j,*map(float,p),sep="\t",file=s)
            if i == 2:
                continue
            a = cdist(q,ref)
            best = a.argmin(axis=1)
            dist = a.min(axis=1)
            truth.extend((i,j,k,t) for j,(k,t) in enumerate(zip(best,dist)))
            counts.append(len(set(best[dist <= 1])))
    subprocess.run(["java","-jar",jar,"matlab-synapses","density","--spots",d/"spots.tsv",
                    "--fields",d/"fields.tsv","--dimensions",str(dims),"--out",d/"check",
                    "--no-log","--no-config"],check=True)
    rows = table(d/"check"/"assignments.tsv")
    assert len(rows)==len(truth)
    for row,(i,j,k,t) in zip(rows,truth):
        assert tuple(int(row[key]) for key in ("time","HOMER1","nearest_Syp")) == (i,j,k)
        assert abs(float(row["distance_um"])-t) < 1e-12
        assert row["assigned"] == str(bool(t<=1)).lower()
    fields = table(d/"check"/"fields.tsv")
    assert fields[2]["assigned_Syp"] == "NA"
    assert [int(row["assigned_Syp"]) for row in fields if row["keep"]=="true"] == counts
    well, = table(d/"check"/"wells.tsv")
    assert int(well["assigned_Syp"]) == sum(counts)
    assert abs(float(well["density_per_um2"]) - sum(counts)/408) < 1e-12
    print(dims, len(truth), sum(counts), sum(counts)/408)


if __name__ == "__main__":
    for dims in (2,3):
        with TemporaryDirectory() as folder:
            check(Path(sys.argv[1]).resolve(), Path(folder), dims)
