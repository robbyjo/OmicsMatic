"""Compare the original source, packaged original and native flow optimizer on identical models."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess


def table(p):
    with p.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def objective(x,c,y):
    if any(v<0 for v in x) or any(v<=0 and obs>0 for v,obs in zip(x,y)):
        return math.inf
    return sum(ci*v-(obs*math.log(v) if obs else 0.) for ci,obs,v in zip(c,y,x))


def models(jar,source,python,inputs,out):
    out.mkdir(mode=0o700,parents=True,exist_ok=False)
    cases=[]
    for edges in sorted(inputs.glob("flow-*-edges.tsv")):
        tag=edges.name[:-len("-edges.tsv")]
        balance=inputs/(tag+"-balance.tsv")
        expected=table(inputs/(tag+"-original.tsv"))
        e=table(edges)
        labels=[r["edge"] for r in e]
        c=[float(r["c"]) for r in e];obs=[float(r["observed"]) for r in e]
        assert len(set(labels))==len(e) and all(v>=0 for v in obs)
        lookup={key:i for i,key in enumerate(labels)}
        rows={}
        for v in table(balance):
            rows.setdefault(v["constraint"],[]).append((lookup[v["edge"]],float(v["coefficient"])))
        def copies(result):
            assert [v["edge"] for v in result]==labels
            x=[float(v["copy_number"]) for v in result]
            assert all(math.isfinite(v) and v>=-1e-7 for v in x)
            return x
        xref=copies(expected)
        base=objective(xref,c,obs)
        assert math.isfinite(base)
        case={"name":tag,"sequence_edges":sum(s.startswith("S") for s in labels),"junction_edges":sum(s.startswith("J") for s in labels),
              "constraints":len(rows),"observed_count_sum":sum(obs),"source_objective":base}
        for op in ("fit-flow-original","fit-flow"):
            dest=out/(tag+"-"+op)
            cmd=["java","-jar",str(jar),"ampliconarchitect",op,"--edges",str(edges),"--balance",str(balance),"--out",str(dest)]
            if op.endswith("-original"):cmd+=["--source",str(source),"--python",str(python)]
            with (out/(tag+"-"+op+".log")).open("x") as log:
                proc=subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT)
            if proc.returncode:raise RuntimeError(f"{op} exited {proc.returncode}; inspect {dest}")
            product=copies(table(dest/"copies.tsv"))
            cost=objective(product,c,obs)
            absdiff=[abs(v-u) for v,u in zip(product,xref)]
            resid=max(abs(sum(product[i]*coef for i,coef in terms)) for terms in rows.values())
            result={"exit":0,"copies_checked":len(product),"source_objective":base,"objective":cost,
                    "absolute_objective_difference":abs(cost-base),
                    "relative_objective_difference":abs(cost-base)/(1+abs(base)),
                    "maximum_balance_residual":resid,"maximum_absolute_copy_difference":max(absdiff),
                    "maximum_scaled_copy_difference":max(v/(1+abs(u)) for v,u in zip(absdiff,xref)),
                    "all_copies_identical":product==xref}
            case[op]=result
            assert math.isfinite(cost) and resid<=1e-5*max(1.,max(abs(v) for v in product)),result
            if op.endswith("-original"):assert result["all_copies_identical"],result
            else:assert result["relative_objective_difference"]<=2e-5 and result["maximum_scaled_copy_difference"]<3e-3,result
        cases.append(case)
    if len(cases)==0: raise ValueError("No original solver models")
    return cases


def main():
    p=argparse.ArgumentParser(__doc__)
    for k in ("jar","source","python","models","out"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    rows=models(a.jar.resolve(),a.source.resolve(),a.python.absolute(),a.models.resolve(),a.out.resolve())
    with a.jar.open("rb") as f: h=hashlib.file_digest(f,"sha256").hexdigest()
    (a.out/"comparison.json").write_text(json.dumps({"status":"PASS","jar_sha256":h,"models":rows},indent=2)+"\n")
    print("verified",len(rows),"models")


if __name__=="__main__":
    main()
