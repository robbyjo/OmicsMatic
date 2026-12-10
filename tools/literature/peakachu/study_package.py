"""Verify packaged scores and the resulting pools against the original Peakachu on the same P003 measurements."""
import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from study_direct import MODELS, THRESHOLDS


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(file):
    data={}
    with file.open() as stream:
        for row in csv.reader(stream,delimiter="\t"):
            if len(row)!=8:
                raise ValueError(f"Expected 8 BEDPE fields in {file}")
            key=tuple(row[:6])
            if key in data:
                raise ValueError(f"Duplicate coordinates {key}")
            data[key]=tuple(map(float,row[6:]))
    return data


def compare(gold,observed):
    a,b=load(gold),load(observed)
    missing=a.keys()-b.keys()
    extra=b.keys()-a.keys()
    common=a.keys() & b.keys()
    errors=[[abs(a[k][j]-b[k][j]) for k in common] for j in (0,1)]
    maximum=[max(col,default=0.) for col in errors]
    if any(not math.isfinite(v) for col in errors for v in col):
        raise ValueError("Nonfinite original or packaged value")
    return {"reference_rows":len(a),"packaged_rows":len(b),"shared_coordinates":len(common),
            "missing":len(missing),"extra":len(extra),"first_missing":sorted(missing)[:2],
            "first_extra":sorted(extra)[:2],"coordinate_order_identical":list(a)==list(b),
            "max_absolute_probability_error":maximum[0],"max_absolute_center_signal_error":maximum[1],
            "reference_sha256":sha(gold),"packaged_sha256":sha(observed),
            "status":"PASS" if not missing and not extra and list(a)==list(b) and max(maximum)<2e-10 else "DIFFERENCE"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["jar","python","map-root","models","forests","direct","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--holdout",type=Path,help="Single held-out assay directory from study_holdout.py")
    p.add_argument("--exporter",type=Path,help="Authenticated forest conversion helper for the held-out model")
    p.add_argument("--workers",type=int,default=3)
    args=p.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONHASHSEED="0")
    def run(argv):
        cp=subprocess.run(list(map(str,argv)),capture_output=True,text=True,env=env)
        if cp.returncode:
            raise RuntimeError(f"{argv[0]} failed with {cp.returncode}: {cp.stderr[-1400:]}")
    java=["java","-Xmx1400m","-jar",args.jar,"peakachu"]
    holdout_train=None
    if args.holdout:
        h=json.loads((args.holdout/"holdout.json").read_text())
        train=args.out/"train-original"
        run(java+["train-original","--map",args.holdout/"three-chromosomes.cool","--positives",args.holdout/"training.bedpe",
                  "--resolution","5000","--weight","raw","--width",str(h["width"]),"--nproc","1","--seed",str(h["seed"]),
                  "--python",args.python,"--timeout-seconds","1800","--out",train])
        hs={p.name:{"direct_sha256":sha(p),"adapter_sha256":sha(train/"models"/p.name)}
            for p in (args.holdout/"models").glob("*.pkl")}
        holdout_train={"models":hs,"byte_identical":all(v["direct_sha256"]==v["adapter_sha256"] for v in hs.values())}
        if set(hs)!={"chr20.pkl","chr21.pkl","chr22.pkl"} or not holdout_train["byte_identical"]:
            raise ValueError("Packaged training did not reproduce all three seeded original models")
        model=train/"models/chr21.pkl"
        hf=args.out/"heldout.tsv.gz"
        run([args.python,args.exporter,"--model",model,"--trusted-model-sha256",sha(model),"--out",hf])
    def one(t):
        assay,engine=t
        input_dir=args.map_root/assay
        meta=json.loads((input_dir/"map.json").read_text())
        plac=assay=="HFF-PLAC"
        res=str(meta["resolution"])
        weight="raw" if plac else "weight"
        root=args.out/(assay+"-"+engine)
        root.mkdir()
        target=root/"score"
        params=["--map",input_dir/"chr.cool","--chromosome","chr21","--weight",weight,"--resolution",res,
                "--lower","6","--upper","300","--minimum-prob","0.5","--out",target]
        if args.holdout:
            pickle=model
            digest=h["trained_model_sha256"]
            forest=hf
            gold=args.holdout
        else:
            name,digest=MODELS["plac" if plac else "hic"]
            pickle=args.models/name
            forest=args.forests/("plac-5kb.tsv.gz" if plac else "hic-10kb.tsv.gz")
            gold=args.direct/assay
        assert sha(pickle)==digest
        if engine=="native":
            run(java+["score-chromosome","--forest",forest,*params])
        else:
            run(java+["score-original","--python",args.python,"--model",pickle,"--trusted-model-sha256",digest,*params])
        observed=target/"scores.bedpe"
        outputs={"score":compare(gold/"scores.bedpe",observed)}
        for t in THRESHOLDS:
            dest=root/("pool-"+t)
            flags=(["pool"] if engine=="native" else ["pool-original","--python",args.python])
            run(java+flags+["--scores",observed,"--threshold",t,"--resolution",res,"--out",dest])
            outputs[t]=compare(gold/("loops-"+t+".bedpe"),dest/"loops.bedpe")
        return assay+"-"+engine,outputs
    assays=["HFF-PLAC"] if args.holdout else sorted(d.name for d in args.map_root.iterdir() if (d/"map.json").is_file())
    with ThreadPoolExecutor(args.workers) as pool:
        output=dict(pool.map(one,[(assay,e) for assay in assays for e in ["native","original"]]))
    passed=all(x["status"]=="PASS" for r in output.values() for x in r.values())
    report={"status":"PASS" if passed else "DIFFERENCE","package_sha256":sha(args.jar),"results":output,
            "training":holdout_train}
    (args.out/"study-comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    if not passed:
        raise SystemExit("Packaged and original numerical/coordinate results differ; inspect the comparison record")


if __name__=="__main__":
    main()
