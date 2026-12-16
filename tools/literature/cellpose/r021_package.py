"""Replay R021 source measurements through the standard package and compare raster values and scores."""
import argparse
import csv
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import tifffile
from r021_compare import compare

MODELS = {"cyto2":"cyto2torch_0","cyto3":"cyto3","nuclei":"nucleitorch_0"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("stage","jar","python","weights"):
        p.add_argument("--"+name,required=True,type=Path)
    p.add_argument("--expected-sha256",required=True)
    p.add_argument("--workers",default=2,type=int)
    args=p.parse_args()
    root=args.stage.resolve()
    assert hashlib.sha256(args.jar.read_bytes()).hexdigest()==args.expected_sha256

    def run(name,options,out):
        cmd=["java","-Xmx2g","-jar",str(args.jar),"cellpose",name,*map(str,options),"--out",str(out),"--no-log","--no-config"]
        result=subprocess.run(cmd,capture_output=True,text=True)
        if result.returncode:
            raise RuntimeError((name, out.name, result.returncode, result.stdout[-1200:], result.stderr[-1200:]))

    def fit(case):
        model,folder=case
        out=root/"package"/model/folder.name
        out.mkdir(parents=True,exist_ok=True)
        seg=out/"segment"
        run("segment-original",["--image",folder/"raw.tif","--model",model,"--weights",args.weights/MODELS[model],
                                "--python",args.python,"--diameter",70,"--channels","0,0","--threads",2,
                                "--expected-major",3,"--expected-version","3.0"],seg)
        pred=tifffile.imread(str(seg/"masks.tif"))
        direct=root/"direct"/model/folder.name
        dp=tifffile.imread(str(direct/"raw.tif"))
        changed=int(np.sum(pred!=dp))
        assert changed==0, (model,folder.name,"independent inference",changed)
        exp=out/"expand"
        run("expand-labels",["--labels",seg/"masks.tif","--distance",10],exp)
        e=tifffile.imread(str(exp/"expanded.tif"))
        dx=tifffile.imread(str(direct/"expanded10.tif"))
        deposit=tifffile.imread(str(folder/"label.tif"))
        record={"source_mask_differences":changed,"skimage_expansion_pixel_differences":int(np.sum(e!=dx)),
                "scores":{}}
        for label,mask,path in [("raw",pred,seg/"masks.tif"),("expanded10",e,exp/"expanded.tif")]:
            check=out/("compare-"+label)
            run("compare",["--reference",folder/"label.tif","--prediction",path,"--thresholds","0.5,0.75"],check)
            content=compare(deposit,mask)
            with (check/"scores.tsv").open() as f:
                rows=list(csv.DictReader(f,delimiter="\t"))
            assert len(rows)==2
            for row in rows:
                s=content[str(float(row["iou_threshold"]))]
                assert int(row["reference_objects"])==content["deposited_labels"]
                assert int(row["predicted_objects"])==content["predicted_labels"]
                assert all(int(row[k])==s[k] for k in ("tp","fp","fn"))
                assert abs(float(row["average_precision"])-s["ap"])<1e-12
            record["scores"][label]=content
        (out/"check.json").write_text(json.dumps(record,indent=2,sort_keys=True)+"\n")
        print(model,folder.name,changed,record["skimage_expansion_pixel_differences"],flush=True)
        return model+"/"+folder.name,record

    cases=[(model,folder) for model in MODELS for folder in sorted((root/"fields").iterdir())]
    with ThreadPoolExecutor(args.workers) as pool:
        results=dict(pool.map(fit,cases))
    (root/"package-results.json").write_text(json.dumps(results,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
