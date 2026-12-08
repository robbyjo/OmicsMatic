"""Run the original HapNe v1.20240807 entrypoints. Scientific files are written by HapNe."""
import configparser
import csv
import gzip
import hashlib
import importlib.metadata
import json
import logging
import math
import os
from pathlib import Path
import random
import shutil
import sys
import tempfile
import traceback

class Skip(Exception):
    """Analysis inputs or the qualified runtime are unavailable."""

PIN = {
    "backend/HapNe.py":"8497b2a7e689139abfdd6356f0129fe965b2362c962cf6bd26704bfaba653a7b",
    "backend/IO.py":"ca35bda2ff9df6299aa6fb91a13725c683bcae60bb21ec06a48d8cd892826ae1",
    "backend/StatsModel.py":"d19a4fc517204040f41eb6c359d98596d80b9d692cfe723d832f22a8f02d45f6",
    "backend/DemographicHistory.py":"b74b696d1c51f33856e42b9430c85a972e7206e12af0e4a2a9aa2e24e8266248",
    "backend/DemographicHistory2StatsModelAdapter.py":"8b62cd2bdd79d939a725819cd905be56775e28af88da6df6ad226fd0ad4bcfb3",
    "fit.py":"1aefd3de03a54256606a9dff5a3f4e08ae4d05eb0ba8a3d0ca7d8133c8beb8cc",
    "ibd.py":"02c121ec455c30acb0187f5349f2179276f0bd1d55020e04d47941dd1e1a4228",
    "utils.py":"30eff4fb54a8ea795353c63bd968480986e0e013f2de9945a0bbe127320ebb53",
    "output.py":"f01b7a806a4f57568943cbbb0b872c1956ccb8af7b7f2a72727774e99db47736",
    "files/regions_grch37.txt":"3ecedd63e3ef02a4aa7e6bc8c67d7f5c9887ce734fd124f392f30f97937e49bb",
    "files/regions_grch38.txt":"ad35b4c5526a9381d412f7b1933dc09b0754160a257b6150f8c7dbd1ea80ad1e"
}
def digest(p):
    with p.open("rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(1024*1024),b""):h.update(block)
        return h.hexdigest()
def runtime():
    try:
        import hapne
        version=importlib.metadata.version("hapne")
    except (ImportError,importlib.metadata.PackageNotFoundError) as e:
        raise Skip("Install HapNe 1.20240807 and its numerical dependencies, then select its --python interpreter. "+str(e)) from e
    src=Path(hapne.__file__).parent
    if version!="1.20240807" or any(not (src/f).is_file() or digest(src/f)!=h for f,h in PIN.items()):
        raise Skip("Restore the pinned HapNe 1.20240807 wheel and its original source files; this environment differs.")
    return src
def histogram_table(path):
    edges=[];counts=[]
    with path.open() as f:
        for line in csv.reader(f,delimiter="\t"):
            if len(line)!=3:raise ValueError(f"{path.name} must have three tab-separated columns without a header")
            lo,hi,count=map(float,line)
            if not all(map(math.isfinite,(lo,hi,count))) or lo<0 or hi<=lo or count<0 or not count.is_integer():
                raise ValueError(f"{path.name} contains an invalid Morgan bin or count")
            if edges and not math.isclose(edges[-1][1],lo,rel_tol=1e-11,abs_tol=1e-12):
                raise ValueError(f"Bins in {path.name} must be contiguous and increasing")
            edges.append((lo,hi));counts.append(int(count))
    if not edges:raise ValueError(f"Empty histogram {path.name}; supply explicit count bins")
    return edges,counts
def source_segments(folder,staged,regions,opts,report):
    for prog in ("ls","gunzip","awk"):
        if not shutil.which(prog):raise Skip(f"Install {prog} on a supported Unix host before running the original histogram program.")
    col=opts["cm_column"]-1;missing=[];expected={}
    for region in regions:
        matches=sorted(folder.glob(region+"*.ibd.gz"));counts=[0]*40
        if not matches:
            if opts["missing_regions"]=="fail":raise Skip(f"No segment shard for {region}. Supply every arm, or use --missing-regions empty only for confirmed zero-segment arms.")
            missing.append(region)
            with gzip.open(staged/(region+".0000.ibd.gz"),"wb"):pass
        for i,path in enumerate(matches):
            report["inputs"][path.name]=digest(path)
            with gzip.open(path,"rt") as stream:
                for num,line in enumerate(stream,1):
                    fields=line.rstrip("\r\n").split("\t")
                    try:v=float(fields[col])
                    except (IndexError,ValueError) as e:raise ValueError(f"{path.name}, line {num}: no numeric cM length in column {col+1}") from e
                    if not math.isfinite(v) or v<0:raise ValueError(f"{path.name}, line {num}: invalid segment length")
                    b=math.floor(2*v)
                    if 1<=b<=40:counts[b-1]+=1
            os.symlink(path,staged/(region+f".{i:05d}.ibd.gz"))
        expected[region]=counts
    if len(missing)==len(regions):raise Skip("No matching segment shard for any of the 39 arms. Check the selected genome build and file names.")
    if missing:print(f"WARNING. {len(missing)} region files were absent and --missing-regions empty supplied explicit zeros. Verify that those arms were measured.",flush=True)
    return expected
def model_inputs(folder,regions,cfg,report):
    common=None;total=0
    for region in regions:
        p=folder/(region+".ibd.hist")
        if not p.is_file():raise Skip(f"Histogram for {region} is missing. Restore all 39 region histograms for this genome build.")
        edges,counts=histogram_table(p)
        if common is None:common=edges
        elif common!=edges:raise ValueError(f"{p.name} uses different bin boundaries from the other chromosome arms")
        total+=sum(n for (lo,hi),n in zip(edges,counts) if lo>=float(cfg.get("u_min",.02)) and lo<float(cfg.get("u_max",.5)))
        report["inputs"][p.name]=digest(p)
    if total==0:raise Skip("There are zero counted segments in the requested interval. Check cM-to-Morgan units, the 39 arms and the distance cutoffs.")
    report.update(counted_in_requested_interval=total,bins_per_arm=len(common))
def validate_fit(opts,report):
    import numpy as np
    p=Path("HapNe")
    with (p/"hapne.csv").open() as f:
        reader=csv.reader(f);header=next(reader,[])
        if header!=["TIME","Q0.025","Q0.25","Q0.5","Q0.75","Q0.975"]:raise ValueError("Unexpected HapNe trajectory columns")
        rows=np.asarray(list(reader),dtype=float)
    if rows.ndim!=2 or not len(rows) or rows.shape[1]!=6 or not np.all(np.isfinite(rows)):
        raise ValueError("Original HapNe produced no finite demographic history. Inspect the input counts and upstream log.")
    if not np.array_equal(rows[:,0],np.arange(1,len(rows)+1)) or np.any(rows[:,1:]<=0) or np.any(np.diff(rows[:,1:],axis=1)<0):
        raise ValueError("Invalid original generation, population-size or quantile ordering")
    boots=np.loadtxt(p/"hapne.boot",ndmin=2)
    if boots.shape[0]!=opts["nb_bootstraps"] or boots.shape[1]<len(rows) or not np.all(np.isfinite(boots)) or np.any(boots<=0):
        raise ValueError("Original bootstrap matrix is incomplete or has invalid effective sizes")
    report.update(generations=len(rows),bootstrap_rows=boots.shape[0],bootstrap_columns=boots.shape[1],quantiles=header[1:])
def run(opts):
    src=runtime()
    import numpy as np
    from hapne.fit import hapne_ibd
    from hapne.ibd import build_hist
    cfg=configparser.ConfigParser();cfg["CONFIG"]={"output_folder":".","population_name":"HapNe_qualification","genome_build":opts["genome_build"]};c=cfg["CONFIG"]
    with (src/"files"/("regions_"+opts["genome_build"]+".txt")).open() as f:regions=[x["NAME"] for x in csv.DictReader(f,delimiter="\t")]
    report={"version":"1.20240807","region_count":len(regions),"inputs":{},"options":opts}
    if len(regions)!=39:raise ValueError("Invalid HapNe region reference")
    folder=Path(opts["input"]).resolve()
    if not folder.is_dir():raise Skip("Input directory is missing. Supply the directory of chromosome-arm files.")
    if opts.get("seed") is not None:
        random.seed(opts["seed"]);np.random.seed(opts["seed"])
    if opts["operation"]=="original-hist":
        with tempfile.TemporaryDirectory(prefix="segments-",dir=".") as tmp:
            stage=Path(tmp);counts=source_segments(folder,stage,regions,opts,report);c["ibd_files"]=stage.name;c["column_cm_length"]=str(opts["cm_column"]);build_hist(cfg)
        for region in regions:
            edges,observed=histogram_table(Path("HIST")/(region+".ibd.hist"))
            if len(edges)!=40 or observed!=counts[region]:raise ValueError(f"Original histogram failed its input count check for {region}")
        report["binned_segments"]=sum(sum(v) for v in counts.values())
    else:
        for k in ("mode","nb_samples","nb_bootstraps","yearly_rate_growth","t_max","u_min","u_max","sigma2","filter_regions","nb_parameters","bootstrap_time_update"):
            if k in opts:c[k]=str(opts[k])
        c["hist_files"]=str(folder);c["save_bootstraps"]="True"
        model_inputs(folder,regions,c,report);logging.basicConfig(level=logging.INFO);hapne_ibd(cfg);validate_fit(opts,report)
    Path("qualification.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":
    try:run(json.loads(Path(sys.argv[1]).read_text()))
    except Skip as e:print("SKIP3.",str(e),flush=True);sys.exit(3)
    except Exception as e:
        traceback.print_exc();print("FAIL2.",str(e),flush=True);sys.exit(2)
