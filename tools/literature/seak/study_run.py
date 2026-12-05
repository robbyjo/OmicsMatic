"""Run the original or packaged score tests on the prespecified observed human datasets."""
import argparse
import csv
import json
import os
import subprocess
import sys
from pathlib import Path

os.environ.update(OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")


def matrix(path):
    import numpy as np
    with path.open(encoding="utf-8",newline="") as src:
        rows=csv.reader(src,delimiter="\t");head=next(rows)
        data=list(rows)
    return [r[0] for r in data],head[1:],np.array([r[1:] for r in data],dtype=float)


def original(samples, scores, condition, trait, covariates, kernel, conditioning):
    import numpy as np
    from seak.scoretest import ScoretestNoK, ScoretestLogit
    ids,columns,obs=matrix(samples)
    gids,names,G=matrix(scores)
    if gids!=ids:
        raise ValueError("Study genotype and phenotype axes differ")
    y=obs[:,[columns.index("phenotype")]]
    cov=obs[:,[columns.index(name) for name in covariates]]
    X=np.column_stack([np.ones(len(y)),cov])
    if kernel=="burden":
        G=np.sum(G,axis=1,keepdims=True)
    G2=None
    if conditioning!="none":
        cids,cnames,C=matrix(condition)
        if cids!=ids:
            raise ValueError("Study condition axis differs")
        if conditioning=="covariate":
            X=np.column_stack([X,C])
        else:
            G2=C
    model=(ScoretestNoK if trait=="quantitative" else ScoretestLogit)(y,X)
    stats=model._score(G) if G2 is None else model._score_conditional(G,G2)
    p=float(model.pv_alt_model(G,G2,method="davies"))
    method="davies"
    if p<0:
        method="saddle";p=float(model.pv_alt_model(G,G2,method="saddle"))
    beta=None;variance=None
    if trait=="quantitative" and G.shape[1]==1 and G2 is None:
        co=model.coef(G)
        beta=float(co["beta"].ravel()[0]);variance=float(co["var_beta"].ravel()[0])
    return {"statistic":float(np.ravel(stats[0])[0]),"p_value":p,"method":method,"beta":beta,"variance":variance}


def run(source,dest,engine,jar,runtime):
    cases=json.loads((source/"cases.json").read_text())
    result={};dest.mkdir()
    for dataset,case in cases.items():
        base=source/dataset
        for kernel in ("linear","burden"):
            modes=("none","covariate","g2") if case["trait"]=="quantitative" else ("none",)
            for mode in modes:
                name=f"{dataset}-{kernel}-{mode}"
                if engine=="direct":
                    result[name]=original(base/"samples.tsv",base/"scores.tsv",base/"condition.tsv",case["trait"],case["covariates"],kernel,mode)
                    continue
                operation="test-native" if engine=="native" else "test"
                cmd=["java","-jar",str(jar),"seak",operation,"--samples",str(base/"samples.tsv"),
                     "--scores",str(base/"scores.tsv"),"--sets",str(base/"sets.tsv"),"--trait",case["trait"],
                     "--kernel",kernel,"--method","auto","--out",str(dest/name)]
                if case["covariates"]:
                    cmd.extend(["--covariates",",".join(case["covariates"])])
                if mode!="none":
                    cmd.extend(["--condition",str(base/"condition.tsv"),"--condition-mode",mode])
                if engine=="original":
                    cmd.extend(["--python",str(runtime)])
                with (dest/(name+".log")).open("w") as log:
                    ans=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
                if ans.returncode:
                    raise RuntimeError("Packaged "+engine+" failed for "+name+"; see retained log")
                with (dest/name/"results/tests.tsv").open() as out:
                    tested=list(csv.DictReader(out,delimiter="\t"))
                if len(tested)!=1:
                    raise ValueError("Expected one tested set")
                result[name]=tested[0]
    (dest/"results.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("prepared",type=Path);p.add_argument("new_output",type=Path)
    p.add_argument("--engine",choices=["direct","original","native"],required=True)
    p.add_argument("--jar",type=Path);p.add_argument("--python",type=Path,default=Path(sys.executable))
    a=p.parse_args()
    run(a.prepared.resolve(),a.new_output.resolve(),a.engine,a.jar.resolve() if a.jar else None,a.python)
