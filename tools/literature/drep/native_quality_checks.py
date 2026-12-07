"""Generate original dRep 2.6.2 filter/representative results, then compare a packaged Java command to them."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile
import zipfile


def save(path, data):
    with path.open("x", encoding="utf8") as out:
        json.dump(data,out,indent=2,allow_nan=False)
        out.write("\n")


def prepare(path):
    import drep
    from drep import d_choose, d_filter
    import pandas as pd
    path.mkdir(exist_ok=False)
    assert (Path(drep.__file__).parent/"VERSION").read_text().strip()=="2.6.2"
    rng=random.Random(786)
    rows=[]
    members=[]
    for i in range(72):
        name=f"assembly-{i:02}"
        rows.append([name, rng.choice([10000,49999,50000,50001,120000]),rng.choice([1,10,100,3279]),
                    rng.choice([74.9,75,90,95,100]),rng.choice([0,5,5.1,10,25,30]),rng.choice([0,5,40,100])])
        members.append([name,f"cluster-{i//6}"])
    # Give the duplicate pair the maximal default score in its cluster; reverse identifier order in Cdb.
    rows[0][1:]=[100000,10000,100,0,0]
    rows[1][1:]=rows[0][1:]
    members[0],members[1]=members[1],members[0]
    rows[10][-1]=math.nan
    rows[13][3]=math.nan
    info=pd.DataFrame(rows,columns=["genome","length","N50","completeness","contamination","strain_heterogeneity"])
    info["location"]=info["genome"].map(lambda x:"/example/"+x+".fa")
    cdb=pd.DataFrame(members,columns=["genome","secondary_cluster"])
    info.to_csv(path/"info.csv",index=False)
    cdb.to_csv(path/"Cdb.csv",index=False)
    summary=[]
    cases=[(1,5,1,.5,0,False),(2,4,3,0,.75,False),(1,1,1,1,1,False),(1,5,1,.5,0,True)]
    for comp,con,strain,n50,size,ignore in cases:
        s,w=d_choose.choose_winners(cdb,info,completeness_weight=comp,contamination_weight=con,
                                  strain_heterogeneity_weight=strain,N50_weight=n50,size_weight=size,ignoreGenomeQuality=ignore)
        vals=[None if math.isnan(value) else float(value) for value in s["score"]]
        summary.append(dict(operation="choose",weights=[comp,con,strain,n50,size],ignore=ignore,
                  genomes=s["genome"].tolist(),scores=vals,winners=list(zip(w["genome"],w["cluster"]))))
    for length,comp,con,ignore in [(50000,75,25,False),(50000,90,5,False),(1,0,0,False),(50000,90,0,False),(50001,0,5,True)]:
        bdb=info[["genome","location"]].copy()
        if length>1:
            bdb=d_filter._filter_bdb_length(bdb,info,length)
        if not ignore:
            bdb=d_filter.filter_bdb(bdb,info,completeness=comp,contamination=con)
        summary.append(dict(operation="filter",length=length,comp=comp,con=con,ignore=ignore,passed=bdb["genome"].tolist()))
    save(path/"expected.json",summary)
    with zipfile.ZipFile(path.with_suffix(".zip"),"x",compression=zipfile.ZIP_DEFLATED) as z:
        for src in sorted(path.iterdir()):
            z.write(src,src.name)


def read(path):
    with path.open(newline="", encoding="utf8") as f:
        return list(csv.DictReader(f))


def verify(path,jar,receipt):
    cases=json.loads((path/"expected.json").read_bytes())
    metrics=[]
    with tempfile.TemporaryDirectory(dir=receipt.parent,prefix="drep-quality-") as d:
        for i,case in enumerate(cases):
            op=case["operation"]
            out=Path(d)/str(i)
            args=["java","-jar",str(jar.resolve()),"drep",op,"--genome-info",str(path/"info.csv"),"--out",str(out),
                  "--ignore-genome-quality",str(case["ignore"]).lower()]
            if op=="choose":
                args+=["--clusters",str(path/"Cdb.csv")]
                for opt,value in zip(["completeness","contamination","strain","n50","size"],case["weights"]):
                    args+=["--"+opt+"-weight",str(value)]
            else:
                args+=["--min-length",str(case["length"]),"--completeness",str(case["comp"]),"--contamination",str(case["con"])]
            r=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
            if r.returncode:
                raise ValueError(r.stderr)
            if op=="choose":
                scores=read(out/"Sdb.csv")
                winners=read(out/"Wdb.csv")
                assert [r["genome"] for r in scores]==case["genomes"]
                assert [[r["genome"],r["cluster"]] for r in winners]==case["winners"]
                errors=[]
                for row,score in zip(scores,case["scores"]):
                    if score is None:
                        assert row["score"]==""
                    else:
                        got=float(row["score"])
                        assert math.isclose(got,score,rel_tol=2e-15,abs_tol=3e-14)
                        errors.append(abs(got-score))
                metrics.append(dict(operation=op,genomes=len(scores),winners=len(winners),weights=case["weights"],ignore=case["ignore"],
                                    missing_scores=len(scores)-len(errors),maximum_absolute_score_error=max(errors)))
            else:
                got=[r["genome"] for r in read(out/"genomeInformation.csv")]
                assert got==case["passed"]
                metrics.append(dict(operation=op,genomes=72,passed=len(got),length=case["length"],completeness=case["comp"],
                                    contamination=case["con"],ignore=case["ignore"],ordered_membership_exact=True))
    with jar.open("rb") as stream:
        digest=hashlib.file_digest(stream,"sha256").hexdigest()
    save(receipt,{"status":"PASS","jar_sha256":digest,"original_release":"2.6.2","cases":metrics})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    modes=p.add_subparsers(dest="mode",required=True)
    modes.add_parser("prepare").add_argument("directory",type=Path)
    v=modes.add_parser("verify")
    v.add_argument("directory",type=Path)
    v.add_argument("--jar",required=True,type=Path)
    v.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    if a.mode=="prepare":
        prepare(a.directory)
    else:
        verify(a.directory,a.jar,a.out)
