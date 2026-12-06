"""Call the original AA program while recording unmodified optimizer inputs and return values."""
import argparse
import csv
import os
from pathlib import Path
import runpy
import sys


def main():
    p=argparse.ArgumentParser(__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--models",type=Path,required=True)
    p.add_argument("upstream_args",nargs=argparse.REMAINDER)
    a=p.parse_args()
    dest=a.models.resolve()
    dest.mkdir(mode=0o700,parents=True,exist_ok=False)
    src=a.source.resolve()
    sys.path.insert(0,str(src))
    import clarabel_solver
    call=clarabel_solver.call_clarabel
    runs=0
    def recorded(n,m,asub,aval,c,f):
        nonlocal runs
        result=call(n,m,asub,aval,c,f)
        runs+=1
        name=f"flow-{runs}"
        labels=[f"S{i+1}" for i in range(n)]+[f"J{i+1}" for i in range(m)]
        assert len(labels)==len(c)==len(f)==len(result) and len(asub)==len(aval)==2*n
        def write(suffix,header,rows):
            with (dest/f"{name}-{suffix}.tsv").open("x",newline="") as out:
                writer=csv.writer(out,delimiter="\t",lineterminator="\n")
                writer.writerow(header)
                writer.writerows(rows)
        write("edges",["edge","c","observed"],[(label,float(ci),-float(fi)) for label,ci,fi in zip(labels,c,f)])
        write("balance",["constraint","edge","coefficient"],[(f"R{i+1}",labels[j],float(v)) for i,(js,vs) in enumerate(zip(asub,aval)) for j,v in zip(js,vs)])
        write("original",["edge","copy_number"],zip(labels,map(float,result)))
        return result
    clarabel_solver.call_clarabel=recorded
    script=src/"AmpliconArchitect.py"
    args=a.upstream_args
    if args and args[0]=="--":
        args=args[1:]
    sys.argv=[str(script),*args]
    runpy.run_path(str(script),run_name="__main__")


if __name__=="__main__":
    main()
