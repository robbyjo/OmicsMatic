"""Compare packaged Java numeric and metadata output to the released decoupler oracle."""
import argparse
import ast
import csv
import hashlib
import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path


def tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.reader(handle, delimiter="\t"))


def measure(options, edition, name, settings):
    source = options.references / ("expanded-"+edition)
    ref = source / name
    expected = json.loads((source/"results.json").read_text())["cases"][name]
    opts = {"min_cells":1,"min_counts":1,"groups_col":"group",**settings}
    output = options.output / (edition+"-"+name)
    command = [str(options.java),"-jar",str(options.jar),"decoupler","pseudobulk",
               "--edition",edition,"--counts",str(ref/"input.tsv"),"--metadata",str(ref/"metadata.tsv"),
               "--cell-col","cell","--sample-col","sample","--out",str(output)]
    for key,flag in [("min_cells","min-cells"),("min_counts","min-counts"),("min_prop","min-prop"),
                     ("min_smpls","min-samples"),("dtype","dtype"),("skip_checks","skip-checks")]:
        if key in opts: command.extend(["--"+flag,str(opts[key]).lower()])
    group=opts["groups_col"]
    if isinstance(group,list): command.extend(["--group-cols",",".join(group)])
    elif group is not None: command.extend(["--group-col",group])
    completed=subprocess.run(command,capture_output=True,text=True,timeout=120)
    if "error" in expected:
        assert completed.returncode==2,(name,completed.returncode,expected)
        return {"status":"matching failure","original_error":expected["error"]}
    assert completed.returncode==0,(name,completed.returncode,completed.stderr[-450:])
    cells=0
    max_delta=0.
    for filename in ["counts.tsv","proportions.tsv"]:
        a,b=tsv(ref/filename),tsv(output/filename)
        assert a[0]==b[0] and [r[0] for r in a]==[r[0] for r in b],(name,filename,"labels",a[:1],b[:1])
        for left,right in zip(a[1:],b[1:]):
            assert len(left)==len(right)
            for x,y in zip(left[1:],right[1:]):
                delta=abs(float(x)-float(y));max_delta=max(max_delta,delta)
                assert math.isclose(float(x),float(y),rel_tol=1e-15,abs_tol=1e-15),(name,filename,x,y)
                cells+=1
    obs=tsv(ref/"obs.tsv")
    heading=obs[0]
    originals={r[0]:dict(zip(heading,r)) for r in obs[1:]}
    profiles=tsv(output/"profiles.tsv")
    assert [r[0] for r in profiles[1:]]==list(originals)
    for ident,sample,group_id,ncell,total in profiles[1:]:
        assert sample==originals[ident]["sample"]
        assert float(ncell)==float(originals[ident]["psbulk_n_cells"])
        assert float(total)==float(originals[ident]["psbulk_counts"])
    metadata=tsv(output/"metadata.tsv")
    assert metadata[0]==heading,(name,heading,metadata[0])
    for left,right in zip(obs[1:],metadata[1:]):
        assert len(left)==len(right)
        for col,x,y in zip(heading,left,right):
            assert float(x)==float(y) if col in ("psbulk_n_cells","psbulk_counts") else x==y,(name,col,x,y)
    membership=tsv(output/"membership.tsv")
    raw=tsv(ref/"metadata.tsv")
    desired={}
    for r in raw[1:]:
        row=dict(zip(raw[0],r))
        groupval="_".join(row[k] for k in group) if isinstance(group,list) else row[group] if group and group!="sample" else ""
        ident=row["sample"]+("_"+groupval if groupval else "")
        if ident in originals: desired[row["cell"]]=(row["sample"],groupval,ident)
    assert sorted(tuple(r) for r in membership[1:])==sorted((k,*v) for k,v in desired.items()),(name,"membership")
    return {"status":"matched","profiles":len(originals),"genes":len(expected["features"]),
            "count_and_proportion_values":cells,"membership":len(desired),"max_abs_difference":max_delta}


if __name__=="__main__":
    arg=argparse.ArgumentParser(description=__doc__)
    for option in ["java","jar","references","output","oracle"]:
        arg.add_argument("--"+option,type=Path,required=True)
    opts=arg.parse_args()
    opts.output.mkdir()
    tree=ast.parse(opts.oracle.read_text())
    expr=next(n.value for n in tree.body if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=="CASES")
    cases=eval(compile(ast.Expression(expr),"<fixture cases>","eval"),{"__builtins__":{}})
    jobs=[(v,k,s) for v in ("1.4.0","1.5.0") for k,s in cases.items() if s.get("mode","sum")=="sum"]
    def job(entry):
        v,k,s=entry
        try: return v+"/"+k,measure(opts,v,k,s)
        except Exception as err: return v+"/"+k,{"status":"discrepancy","description":repr(err)}
    with ThreadPoolExecutor(max_workers=3) as pool: result=dict(pool.map(job,jobs))
    report={"jar_sha256":hashlib.sha256(opts.jar.read_bytes()).hexdigest(),"cases":result}
    (opts.output/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    discrep={k:r for k,r in result.items() if r["status"]=="discrepancy"}
    print(json.dumps(discrep,indent=2))
    print("cases",len(result),"discrepancies",len(discrep))
    raise SystemExit(bool(discrep))
