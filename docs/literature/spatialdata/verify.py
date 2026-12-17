"""Check the published plotting selections on synthetic measurements and render a test Zarr."""
import argparse
from collections import Counter
import csv
import hashlib
import math
import re
import subprocess
import tempfile
import os
import sys
import json
from pathlib import Path
os.environ.update(MPLBACKEND="Agg",MPLCONFIGDIR=str(Path(tempfile.gettempdir())/"mpl"),NUMBA_CACHE_DIR=str(Path(tempfile.gettempdir())/"numba"),USE_PYGEOS="0",NUMBA_NUM_THREADS="1")
import spatialdata as sd
import spatialdata_plot
import scanpy as sc
import geopandas as gp
import pandas as pd
import numpy as np
from scipy.sparse import csr_matrix
from spatialdata.models import ShapesModel, TableModel, PointsModel
import anndata as ad
from PIL import Image
from shapely.geometry import Polygon
from spatialdata.transformations import Translation


def fixture(root):
    # A small, deliberately shuffled slide with translated transcript coordinates.
    ids = ["aa-1","bb-1","cc-1","dd-1","ee-1","ff-1"]
    geometries = []
    for i in range(6):
        x,y = i%3*20, i//3*20
        geometries.append(Polygon([(x+1,y+4),(x+4,y+1),(x+14,y+3),(x+16,y+11),(x+12,y+15),(x+1,y+13)]))
    frame = gp.GeoDataFrame({"geometry":geometries},index=ids)
    shapes = ShapesModel.parse(frame.iloc[[2,0,5,4,1,3]].copy())
    t=PointsModel.parse(pd.DataFrame({"x":[2.,4.,15.,22.,31.,52.,200.],"y":[3.,7.,4.,28.,9.,22.,20.],
                           "feature_name":["FKBP5","FKBP5","X","FKBP5","X","FKBP5","X"]}),
                      feature_key="feature_name", transformations={"global":Translation([2.,-1.],axes=("x","y"))})
    counts=np.array([[1,3],[2,6],[20,4],[0,0],[1,1],[9,3]],dtype=np.float32)
    obs=pd.DataFrame({"region":["cell_boundaries"]*6,"cell_id":ids},index=ids)
    a=ad.AnnData(csr_matrix(counts),obs=obs,var=pd.DataFrame(index=["FKBP5","X"]))
    a=TableModel.parse(a,region="cell_boundaries",region_key="region",instance_key="cell_id")
    s=sd.SpatialData(shapes={"cell_boundaries":shapes},points={"transcripts":t},tables={"table":a})
    s.write(root/"sample.zarr")
    (root/"types.tsv").write_text("cellid\tcelltype\nbb\tEND\naa\tAST\ncc\tEND\ndd\tEND\nee\tMIC\n")



def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def workload(source, root, run):
    hashes = {
        "plot_scxenium_slide.py": "d93a1a05eb5cd03edd8faf770adeb65781f16969aacefca6f68e02ecaedfe505",
        "plot_snxenium_slide.py": "c7d65514ea5ba2d9a354cf01a6899b9dc71e776666c6eb341b1c854be8642ff3",
        "plot_scxenium_jobs.txt": "eb19e9c001ce854af74c71cf94eaf4980e2a0bf2c4028494865c9ccce8030487",
        "plot_snxenium_jobs.txt": "6a98ca6018c1207fb40a7d0342c852cac191ab0d9ba28230f20e7f500d824ee4"
    }
    for name, checksum in hashes.items():
        check(digest(source/name) == checksum, name)
    def pairs(name):
        jobs = (source/name).read_text()
        return Counter(re.findall(r"--celltype\s+(\S+)\s+--gene\s+(\S+)", jobs))
    jobs = pairs("plot_scxenium_jobs.txt")
    check(jobs == pairs("plot_snxenium_jobs.txt") and len(jobs) == 35 and set(jobs.values()) == {3}, "job lists")
    genes = sorted({g for _, g in jobs})
    labels = sorted({t for t, _ in jobs})
    rng = np.random.default_rng(105)
    x = rng.poisson(3, (70,len(genes)+3)).astype(np.float32)
    x[0] = 0
    obs = ad.AnnData(csr_matrix(x))
    sc.pp.normalize_total(obs)
    sc.pp.log1p(obs)
    reference = obs.X.toarray()
    types = (labels*10)
    with (root/"all-types.tsv").open("x") as f:
        print("cellid\tcelltype",file=f)
        for i in reversed(range(70)):
            print("id"+str(i),types[i],sep="\t",file=f)
    largest = 0
    for col,g in enumerate(genes):
        file = root/("counts"+str(col)+".tsv")
        with file.open("x") as f:
            print("cell_id\tgene_count\ttotal_count",file=f)
            for i,row in enumerate(x):
                print("id"+str(i)+"-1",int(row[col]),int(row.sum()),sep="\t",file=f)
        for j,t in enumerate(labels):
            result = run(f"mask-{col}-{j}",0,"expression","--annotations",root/"all-types.tsv",
                         "--counts",file,"--cell-type",t)
            rows = read(result/"expression.tsv")
            check(len(rows) == 70, "missing cells")
            for i,r in enumerate(rows):
                check(r["cell_type"] == types[i] and r["cell_id"] == "id"+str(i)+"-1", "label join")
                ref = float(reference[i,col])
                largest = max(largest, abs(ref-float(r["log1p_normalized"])),
                              abs((ref if t == types[i] else 0)-float(r["displayed"])))
    check(largest < 1e-5, largest)
    return dict(unique_selections=len(jobs), genes=len(genes), cell_types=len(labels), study_jobs_per_mode=sum(jobs.values()),
                synthetic_cell_rows=len(jobs)*len(types), max_scanpy_error=largest)


def overlays(root, python, run):
    fixture(root)
    common = ["slide","--zarr",root/"sample.zarr","--cell-type","END","--annotations",root/"types.tsv",
              "--gene","FKBP5","--dpi","88"]
    run("missing-python",3,*common,"--mode","cell")
    (root/"bad.tsv").write_text("cell_id\tgene_count\ttotal_count\naa-1\t5\t1\n")
    run("bad-count",2,"expression","--counts",root/"bad.tsv","--annotations",root/"types.tsv","--cell-type","END")
    summaries = {}
    panels = {}
    for mode in ("cell","nucleus"):
        result = run(mode,0,*common,"--mode",mode,"--python",python)
        warnings = (result/"WARNINGS.md").read_text()
        check("zero-total" in warnings and "no assigned type" in warnings, "missing warnings")
        check(("magnified" in warnings) == (mode == "nucleus"), "scale warning")
        spots = read(result/"transcripts.tsv")
        check([(float(r["x"]),float(r["y"])) for r in spots] == [(4,2),(6,6),(24,27),(54,21)], "coordinate transform")
        check(all(r["feature_name"] == "FKBP5" for r in spots), "feature selection")
        rows = read(result/"expression.tsv")
        check([r["cell_type"] for r in rows] == ["AST","END","END","END","MIC","NA"], "instance matching")
        for row,expected in zip(rows,[0,math.log(3),math.log1p(20/3),0,0,0],strict=True):
            check(abs(float(row["displayed"])-expected) < 1e-12, row)
        panels[mode] = {}
        for name in ("expression","locations"):
            with Image.open(result/(name+".png")) as image:
                rgb = np.array(image.convert("RGB"))
                check(min(rgb.shape[:2]) > 200 and np.ptp(rgb) > 120, "blank or incomplete image")
                panels[mode][name] = rgb
        summaries[mode] = dict(transcripts=len(spots),cells=len(rows),counts_sha256=digest(result/"expression.tsv"))
    check(np.array_equal(panels["cell"]["locations"],panels["nucleus"]["locations"]), "overlay changed with scale")
    check(not np.array_equal(panels["cell"]["expression"],panels["nucleus"]["expression"]), "missing magnification")
    # With reordered polygons, the intense red third cell must remain to the right of the moderate second.
    rgb = panels["cell"]["expression"]
    row = rgb[int(rgb.shape[0]*0.3)]
    left, middle, right = [row[int(i*len(row))] for i in (0.13,0.45,0.79)]
    check(min(left) > 230 and middle[0] > 225 and middle[1] < 15 and 90 < right[0] < 170 and right[1] < 15,
          "unexpected expression map positions")
    return summaries


def main():
    parser = argparse.ArgumentParser()
    for field in ("source","java","jar","work","receipt","python"):
        parser.add_argument("--"+field,type=Path,required=True)
    opt = parser.parse_args()
    root = opt.work.resolve()
    root.mkdir()
    jar = opt.jar.resolve()
    codes = Counter()

    def run(name, expected, *args):
        out = root/name
        proc = subprocess.run([opt.java.resolve(),"-jar",jar,"spatialdata",*args,"--out",out,"--no-log","--no-config"],
                              cwd=root,capture_output=True,timeout=440)
        check(proc.returncode == expected, (name,proc.stderr[-650:]))
        check(json.loads((out/"analysis-status.json").read_bytes())["exit_code"] == expected,name)
        if expected:
            check(not list(out.glob("*.tsv")) and not list(out.glob("*.png")), "partial output")
            check(("SKIP3" if expected == 3 else "FAIL2") in (out/"WARNINGS.md").read_text(), name)
        codes[str(expected)] += 1
        return out

    report = dict(jar_sha256=digest(jar),workload=workload(opt.source,root,run),
                  overlays=overlays(root,opt.python.resolve(),run),exit_checks=codes)
    with opt.receipt.open("x",encoding="utf8") as f:
        json.dump(report,f,indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
