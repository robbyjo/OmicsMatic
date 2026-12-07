"""Run each packaged original-mixture stage on real GWAS and compare its science with the direct 1.3.0 process."""
import argparse
import concurrent.futures
import hashlib
import json
import math
import os
import subprocess
import time
from pathlib import Path


def walk(a,b,stats):
    if isinstance(a,dict):
        if not isinstance(b,dict) or a.keys()!=b.keys():raise ValueError("unequal fields")
        for k in a:walk(a[k],b[k],stats)
    elif isinstance(a,list):
        if not isinstance(b,list) or len(a)!=len(b):raise ValueError("unequal array lengths")
        for x,y in zip(a,b):walk(x,y,stats)
    elif isinstance(a,(float,int)) and not isinstance(a,bool):
        if not isinstance(b,(float,int)):raise TypeError(type(b))
        stats["numeric"]+=1
        if a==b or (math.isnan(a) and math.isnan(b)):
            stats["equal"]+=1
            return
        if not math.isfinite(a) or not math.isfinite(b):raise ValueError("different nonfinite values")
        stats["max_abs"]=max(stats["max_abs"],abs(a-b))
        stats["max_scaled"]=max(stats["max_scaled"],abs(a-b)/max(1,abs(a),abs(b)))
        if not math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-10):stats["outside_tolerance"]+=1
    elif a!=b:raise ValueError("unequal nonnumeric result")


def serial_pair(args, env):
    """Compare independent original and packaged one-thread fits on exactly the same real inputs."""
    command = json.loads((args.fits/"rep1/ADHD_AN.fit2.receipt").read_bytes())["command"]
    tokens = command[command.index("fit2")+1:command.index("--out")]
    tokens[tokens.index("--threads")+1] = "1"
    destinations = {"direct":args.out/"direct", "packaged":args.out/"packaged"}
    original_prefix = destinations["direct"]/"model"
    destinations["direct"].mkdir()
    commands = {
        "direct":command[:command.index("fit2")+1]+tokens+["--out",str(original_prefix)],
        "packaged":["java","-jar",str(args.jar),"mixer","fit2","--runtime-dir",str(args.runtime)]
                   +tokens+["--out",str(destinations["packaged"])]}
    env.update(OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    def execute(label):
        with (args.out/(label+".console")).open("x") as stream:
            subprocess.run(commands[label],env=env,stdout=stream,stderr=subprocess.STDOUT,check=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(execute,commands))
    outputs={"direct":Path(str(original_prefix)+".json"),"packaged":destinations["packaged"]/"original/model.json"}
    first,second=(json.loads(outputs[label].read_bytes()) for label in ("direct","packaged"))
    sections={}
    for key in first.keys()-{"options"}:
        stats=dict(numeric=0,equal=0,max_abs=0,max_scaled=0,outside_tolerance=0)
        walk(first[key],second[key],stats)
        sections[key]=stats
    scientific = {k:first["ci"][k]["point_estimate"] for k in ("rg","dice","rho_beta","nc12@p9")}
    with args.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    report=dict(status="PASS" if all(s["outside_tolerance"]==0 for s in sections.values()) else "DIFFERENCES",
            jar_sha256=sha,replicate=1,trait="ADHD_AN",stage="fit2",threads=1,
            matching_input_parameters=True,sections=sections,source_parameters=scientific,
            source_json_sha256=hashlib.sha256(outputs["direct"].read_bytes()).hexdigest(),
            packaged_json_sha256=hashlib.sha256(outputs["packaged"].read_bytes()).hexdigest())
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")


def precision_report(args):
    """Report every fitted pair parameter and the optimizer budget for each independent execution."""
    packaged = args.four_thread_replay
    serial = args.single_thread_replay
    replay = json.loads((packaged/"comparison.json").read_bytes())
    control = json.loads((serial/"comparison.json").read_bytes())
    files = {"four_thread_direct":args.fits/"rep1/ADHD_AN.fit2.json",
             "four_thread_packaged":packaged/"ADHD_AN.fit2/original/model.json",
             "one_thread_direct":serial/"direct/model.json",
             "one_thread_packaged":serial/"packaged/original/model.json"}
    runs = {label:json.loads(path.read_bytes()) for label,path in files.items()}
    parameters = {}
    for key in runs["four_thread_direct"]["ci"]:
        parameters[key] = {label:x["ci"][key]["point_estimate"] for label,x in runs.items()}
    criteria = {}
    for label,data in runs.items():
        stages = data["optimize"]
        best = stages[-1][1]
        grid = dict(stages)["brute1"]["Jout"]
        criteria[label] = dict(objective=best["fun"],AIC=best["AIC"],BIC=best["BIC"],
            best_vs_min_AIC=2*(grid[0]-best["fun"])-2,best_vs_max_AIC=2*(grid[-1]-best["fun"])-2,
            steps={step:{k:v[k] for k in ("success","nfev","nit","fun") if k in v} for step,v in stages})
    warnings = {}
    for stage in ("ADHD.fit1","AN.test1","ADHD_AN.fit2","ADHD_AN.test2"):
        dest = packaged/stage
        warning = dest/"WARNINGS.md"
        warnings[stage] = dict(status=json.loads((dest/"analysis-status.json").read_bytes())["status"],
                                warnings=warning.read_text().strip().split("\n\n") if warning.exists() else [])
    summary = dict(jar_sha256=replay["jar_sha256"],four_thread_replay=replay,single_thread_pair_control=control,
                   pair_parameters=parameters,pair_model_selection=criteria,packaged_warnings=warnings)
    (args.out/"precision.json").write_text(json.dumps(summary,indent=2)+"\n")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","runtime","fits","out"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--single-thread-control",action="store_true")
    parser.add_argument("--four-thread-replay",type=Path)
    parser.add_argument("--single-thread-replay",type=Path)
    args=parser.parse_args()
    args.out.mkdir(mode=0o700,parents=True,exist_ok=False)
    env=dict(os.environ,OMP_NUM_THREADS="4",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    if args.four_thread_replay and args.single_thread_replay:
        precision_report(args)
        return
    if args.single_thread_control:
        serial_pair(args,env)
        return
    def one(job):
        trait,stage=job
        prefix=args.fits/"rep1"/(trait+"."+stage)
        # Adapter must get the identical input parameters for this stage.
        launch=Path(str(prefix)+".log")
        deadline=time.monotonic()+10800
        while not launch.exists():
            if time.monotonic()>deadline:raise TimeoutError(str(launch))
            time.sleep(5)
        # Parameter files come from completed, release-verified direct fits.
        kinds={"fit1":["--trait1-file",str(args.fits.parent/"ADHD-qc/trait.sumstats")],
               "test1":["--trait1-file",str(args.fits.parent/"AN-qc/trait.sumstats"),"--load-params",str(args.fits/"rep1/AN.fit1.json")],
               "fit2":["--trait1-file",str(args.fits.parent/"ADHD-qc/trait.sumstats"),"--trait2-file",str(args.fits.parent/"AN-qc/trait.sumstats"),
                       "--trait1-params",str(args.fits/"rep1/ADHD.fit1.json"),"--trait2-params",str(args.fits/"rep1/AN.fit1.json")],
               "test2":["--trait1-file",str(args.fits.parent/"ADHD-qc/trait.sumstats"),"--trait2-file",str(args.fits.parent/"AN-qc/trait.sumstats"),
                        "--load-params",str(args.fits/"rep1/ADHD_AN.fit2.json")]}
        reference=json.loads((args.fits/"rep1/ADHD.fit1.receipt").read_bytes())["command"]
        def setting(key):return [key,reference[reference.index(key)+1]]
        options=setting("--bim-file")+setting("--ld-file")+setting("--threads")+setting("--seed")+setting("--chr2use")
        if stage.startswith("fit"):options+=setting("--extract")
        dest=args.out/(trait+"."+stage)
        command=["java","-jar",str(args.jar),"mixer",stage,"--runtime-dir",str(args.runtime)]+options+kinds[stage]+["--out",str(dest)]
        with (args.out/(trait+"."+stage+".console")).open("x") as log:
            subprocess.run(command,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
        receipt=Path(str(prefix)+".receipt")
        while not receipt.exists():
            if time.monotonic()>deadline:raise TimeoutError(str(receipt))
            time.sleep(5)
        original=json.loads(Path(str(prefix)+".json").read_bytes());packaged=json.loads((dest/"original/model.json").read_bytes())
        if original.keys()!=packaged.keys():raise ValueError("different model schemas")
        sections={}
        for key in original:
            if key=="options":continue
            stats=dict(numeric=0,equal=0,max_abs=0,max_scaled=0,outside_tolerance=0)
            walk(original[key],packaged[key],stats);sections[key]=stats
        return dict(stage=stage,trait=trait,replicate=1,chromosome=21,sections=sections,
                    outside_tolerance=sum(r["outside_tolerance"] for r in sections.values()))
    jobs=[("ADHD","fit1"),("AN","test1"),("ADHD_AN","fit2"),("ADHD_AN","test2")]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(one,jobs))
    with args.jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    report=dict(status="PASS" if all(r["outside_tolerance"]==0 for r in results) else "DIFFERENCES",
                jar_sha256=sha,stages=results,scope="Scientific fields in original per-stage JSON, excluding CLI-specific paths and options.")
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
