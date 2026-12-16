"""Confirm the replacement package on the 24 real radius-10 masks and one original inference."""
import argparse
import csv
import hashlib
import json
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
import tifffile


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ("stage","jar","python","weights"):
        ap.add_argument("--"+k,type=Path,required=True)
    ap.add_argument("--expected-sha256",required=True)
    opt=ap.parse_args()
    assert sha(opt.jar)==opt.expected_sha256
    stage=opt.stage
    old=stage/"package"
    new=stage/"package-final"
    new.mkdir(exist_ok=True)
    def run(op,args,dest):
        p=subprocess.run(["java","-Xmx2g","-jar",str(opt.jar),"cellpose",op,*map(str,args),"--out",str(dest),
                          "--no-log","--no-config"],capture_output=True,text=True)
        if p.returncode:
            raise RuntimeError((op,dest.name,p.returncode,p.stdout[-500:],p.stderr[-500:]))
    sample="joint-left"
    run("segment-original",["--image",stage/"fields"/sample/"raw.tif","--model","cyto2","--weights",opt.weights/"cyto2torch_0",
                            "--python",opt.python,"--diameter",70,"--threads",2,"--channels","0,0","--expected-version","3.0",
                            "--expected-major",3],new/"segment")
    assert sha(new/"segment"/"masks.tif")==sha(old/"cyto2"/sample/"segment"/"masks.tif")
    def check(case):
        model,field=case
        files=old/model/field
        dest=new/model/field
        dest.mkdir(exist_ok=True,parents=True)
        output=dest/"expand"
        run("expand-labels",["--labels",files/"segment"/"masks.tif","--distance",10],output)
        assert sha(output/"expanded.tif")==sha(files/"expand"/"expanded.tif")
        pix=np.count_nonzero(tifffile.imread(str(output/"expanded.tif"))!=
                             tifffile.imread(str(stage/"direct"/model/field/"expanded10.tif")))
        for mode,path in [("raw",files/"segment"/"masks.tif"),("expanded10",output/"expanded.tif")]:
            metrics=dest/("compare-"+mode)
            run("compare",["--reference",stage/"fields"/field/"label.tif","--prediction",path,"--thresholds","0.5,0.75"],metrics)
            for tab in ("scores.tsv","matches.tsv","overlaps.tsv","objects.tsv"):
                assert sha(metrics/tab)==sha(files/("compare-"+mode)/tab), (model,field,mode,tab)
        return model+"/"+field,{"expanded_tiff_identical":True,"skimage_pixel_differences":int(pix),
                                "identical_metric_tables":8,"thresholds":[0.5,0.75]}
    cases=[(m,f.name) for m in ("cyto2","cyto3","nuclei") for f in sorted((stage/"fields").iterdir())]
    with ThreadPoolExecutor(3) as pool:
        results=dict(pool.map(check,cases))
    evidence={"jar_sha256":sha(opt.jar),"original_case":sample+"/cyto2","original_tiff_identical":True,"cases":results}
    (stage/"package-final-results.json").write_text(json.dumps(evidence,indent=2,sort_keys=True)+"\n")


if __name__=="__main__":
    main()
