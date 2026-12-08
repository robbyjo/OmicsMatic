"""Run the qualified Java and R adapters on authentic P005 worksheet-derived inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
from scipy.stats import spearmanr

from study_inputs import PANELS


def tables(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def invoke(jar, work, name, op, opts):
    directory = work/name
    cmd = ["java","-Xmx6g","-jar",str(jar),"nichenet",op]
    for key, val in opts.items():
        cmd.extend(["--"+key, str(val)])
    cmd.extend(["--out",str(directory)])
    with (work/(name+".log")).open("w") as log:
        subprocess.run(cmd,cwd=work,stdout=log,stderr=subprocess.STDOUT,check=True)
    return directory


def activities(rows):
    return {x["test_ligand"]:{k:float(x[k]) for k in ("auroc","aupr","aupr_corrected","pearson")} for x in rows}


def assess(jar, d, root, prior, mode):
    prefix = "" if prior=="2022" else "v1-"
    current = activities(tables(d/(prefix+"direct-"+mode+".tsv")))
    supported = d/(prefix+"modeled-ligands.txt")
    # Direct source result contains every retained candidate once. Use input order for tied ranks.
    allowed = [v for v in (d/"ligands.txt").read_text().splitlines() if v in current]
    assert set(allowed)==set(current)
    if not supported.exists():
        supported.write_text("".join(v+"\n" for v in allowed))
    assert supported.read_text().splitlines()==allowed
    fixed = dict(model=root/(prefix+"model.tsv.gz"),geneset=d/"geneset.txt",
                 background=d/("background-"+mode+".txt"),ligands=supported,**{"rank-by":"pearson"})
    native=invoke(jar,d,prefix+"native-"+mode,"activity",fixed)
    source=invoke(jar,d,prefix+"original-"+mode,"original",dict(fixed,**{"r-library":Path.home()/".local/opt/omicsmatic/nichenet/2.2.0/R-library"}))
    n=activities(tables(native/"activities.tsv"));r=activities(tables(source/"activities.tsv"))
    assert n.keys()==r.keys()==current.keys()
    errors = {k:max(abs(n[j][k]-r[j][k]) for j in n) for k in next(iter(n.values()))}
    orig = {k:max(abs(r[j][k]-current[j][k]) for j in n) for k in errors}
    assert max(errors.values())<5e-9 and max(orig.values())<5e-12,(errors,orig)
    src={x["ligand"]:x for x in tables(d/"published.tsv")}
    comparisons={}
    for k in ("auroc","aupr","pearson"):
        keys=[j for j in n if src[j][k]!=""]
        if keys:
            a,b=[float(src[j][k]) for j in keys],[n[j][k] for j in keys]
            comparisons[k]=dict(n=len(keys),rank_rho=float(spearmanr(a,b)[0]),max_abs_error=max(abs(x-y) for x,y in zip(a,b)))
    payload=dict(native_vs_source_max_abs=errors,adapter_vs_direct_max_abs=orig,
                 compared_ligands=len(n),unmodeled_published_ligands=sorted(set(src)-set(n)),compared_to_published= comparisons)
    with (d/(prefix+"design-"+mode+".tsv")).open() as f:
        payload["input"]={line.split()[0]:int(line.split()[1]) for line in f}
    return payload


def main(stage, jar, sha, models):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==sha
    stage=stage.resolve();root=stage/"analysis"
    tasks=[(p,m,t) for p in PANELS for m in models for t in ("tested","sensitivity")]
    def compute(task):
        p,m,t=task;return p,m,t,assess(jar,root/p,root,m,t)
    with ThreadPoolExecutor(4) as ex:
        fits={p+":"+m+":"+t:r for p,m,t,r in ex.map(compute,tasks)}
    cr={}
    for p in PANELS:
        d=root/p; result=invoke(jar,d,"candidates","candidates",dict(sender=d/"senders.txt",
                         receiver=d/"background-sensitivity.txt",**{"lr-network":root/"lr.tsv"}))
        expected=(d/"direct-candidates.txt").read_text().splitlines()
        actual=(result/"candidates.txt").read_text().splitlines()
        assert actual==expected
        pub=(d/"ligands.txt").read_text().splitlines()
        cr[p]=dict(ordered_candidates=len(actual),published_ligands_in_reconstructed_pool=sum(x in actual for x in pub),
                   published_ligands=len(pub))
    d=root/"observed-control"; prof=invoke(jar,d,"native","expressed",{
        "matrix-mtx":d/"matrix.mtx.gz","features":d/"features.tsv","barcodes":d/"barcodes.tsv","feature-key":"id","pct":"0.1"})
    want=tables(d/"direct-detection.tsv");seen=tables(prof/"detection.tsv")
    assert len(seen)==len(want)
    for a,b in zip(seen,want):
        assert a["gene"]==b["gene"] and a["detected_cells"]==b["detected_cells"] and a["selected_cells"]==b["selected_cells"]
        frac=int(b["detected_cells"])/int(b["selected_cells"])
        assert abs(float(a["fraction"])-frac)<1e-12 and (a["expressed"].lower()=="true")== (frac>=.1)
    expr=json.loads((d/"design.json").read_bytes());expr.update(exact_detection_rows=len(seen),expressed=sum(x["expressed"].lower()=="true" for x in seen))
    result=dict(status="PASS_WITH_STUDY_LIMITS",jar_sha256=sha,original_version="2.2.0",directional_fits=fits,
        candidate_sensitivities=cr,measured_control=expr,
        limitation="Release version and receiver expression lists are unknown. Same-input software agreement and published output comparisons have different denominators.")
    (stage/"STUDY-PACKAGE.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path)
    p.add_argument("--sha256",required=True);p.add_argument("--models",nargs="+",default=["2022"])
    a=p.parse_args();main(a.stage,a.jar,a.sha256,a.models)
