"""Evaluate only the released public AA test models with their genuine Clarabel optimizer."""
import argparse
import ast
import csv
import inspect
import json
from pathlib import Path
import sys


def table(path, header, rows):
    with path.open("x",newline="") as out:
        w=csv.writer(out,delimiter="\t",lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def main():
    p=argparse.ArgumentParser(__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    test=a.source/"tests/compare_clarabel_mosek.py"
    module=ast.parse(test.read_text())
    code,=[node for node in module.body if isinstance(node,ast.FunctionDef) and node.name=="synthetic_problems"]
    # This original function returns only data literals. Loading the entire development
    # test script would import a proprietary solver which none of these controls use.
    if any(isinstance(node,(ast.Import,ast.ImportFrom)) for node in ast.walk(code)):
        raise ValueError("Release test fixture semantics changed")
    namespace={}
    exec(compile(ast.fix_missing_locations(ast.Module(body=[code],type_ignores=[])),str(test),"exec"),namespace)
    sys.path.insert(0,str((a.source/"src").resolve()))
    from clarabel_solver import call_clarabel, _objective, _flow_residual
    import numpy as np
    a.out.mkdir(parents=True,exist_ok=False)
    result=[]
    for i,case in enumerate(namespace["synthetic_problems"](),1):
        name,n,m,indices,coefs,c,f,*unused=case
        sol=call_clarabel(n,m,indices,coefs,c,f)
        assert len(sol)==n+m
        labels=[f"S{j+1}" for j in range(n)]+[f"J{j+1}" for j in range(m)]
        prefix=f"flow-{i}-"
        table(a.out/(prefix+"edges.tsv"),["edge","c","observed"],zip(labels,c,[-x for x in f]))
        table(a.out/(prefix+"balance.tsv"),["constraint","edge","coefficient"],[(f"R{k+1}",labels[j],v) for k,(js,vs) in enumerate(zip(indices,coefs)) for j,v in zip(js,vs)])
        table(a.out/(prefix+"original.tsv"),["edge","copy_number"],zip(labels,sol))
        result.append(dict(name=name,sequence_edges=n,junction_edges=m,objective=_objective(np.array(sol),c,f),
                           max_balance_residual=_flow_residual(sol,indices,coefs)))
    (a.out/"cases.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    main()
