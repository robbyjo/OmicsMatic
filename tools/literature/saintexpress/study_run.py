"""Run recovered P032 spectral counts through the direct and packaged scoring operations."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

from study_compare import compare, table
from study_prepare import prepare

ORIGINAL_SHA="03b0d5c929bf9634c29fba2d25f13a89c9a7531a3d78e31c7066d4f78fe349a0"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def run(argv, cwd, name):
    with (cwd/(name+".log")).open("xb") as f:
        subprocess.run([str(a) for a in argv],cwd=cwd,stdout=f,stderr=subprocess.STDOUT,check=True)


def direct(stage,binary):
    if not (stage/"panel").exists():
        prepare(stage/"journal.xlsx",stage/"panel")
    base=stage/"direct"
    base.mkdir()
    for case in ["T1","T2","pooled"]:
        d=stage/"panel"/case
        for scenario in ["keep","omit","top3"]:
            w=base/(case+"-"+scenario)
            w.mkdir()
            interaction=d/("interactions-"+("omit" if scenario=="top3" else scenario)+".txt")
            options=["-L3"] if scenario=="top3" else []
            run([binary,*options,interaction,d/"prey.txt",d/"bait.txt"],w,"runtime")


def selected(java, file, dest):
    run([*java,"select","--list",file,"--max-bfdr","0.05","--out",dest],dest.parent,dest.name)
    rows=table(file)
    expected={key:r for key,r in rows.items() if float(r["BFDR"])<=.05}
    got=table(dest/"selected.tsv")
    if list(expected.items())!=list(got.items()):
        raise ValueError("Selection changed the expected row order, precision, strictness or columns.")
    groups={}
    for b in sorted({k[0] for k in rows}):
        by=[r for (k,_),r in rows.items() if k==b]
        groups[b]=dict(rows=len(by),selected=sum(float(r["BFDR"])<=.05 for r in by),
                       at_threshold=sum(float(r["BFDR"])==.05 for r in by))
    return groups


def packaged(stage,binary,jar,out):
    base=out.resolve()
    base.mkdir()
    java=["java","-jar",jar,"saintexpress"]
    source=table(stage/"panel/published.tsv")
    answer=dict(status="MEASURED",jar_sha256=sha(jar),original_binary_sha256=sha(binary),release="3.6.1",
                published_rows=len(source),published_selection=selected(java,stage/"panel/published.tsv",base/"published-selected"),
                cases={})
    for case,group,opts in [("T1","T1",[]),("T2","T2",[]),("pooled","pooled",[]),("pooled-top3","pooled",["--ncontrols","3"])]:
        sc=base/case
        sc.mkdir()
        p=stage/"panel"/group
        prepared=sc/"prepared"
        run([*java,"prepare","--counts",p/"counts.tsv","--design",p/"design.tsv","--preys",p/"preys.tsv",
             "--zeros","omit","--out",prepared],sc,"prepare")
        for f,expected in [("interactions.txt","interactions-omit.txt"),("prey.txt","prey.txt"),("bait.txt","bait.txt")]:
            assert Counter((prepared/f).read_text().splitlines())==Counter((p/expected).read_text().splitlines())
        direct_out=sc/"direct"
        direct_out.mkdir()
        run([binary,*(["-L3"] if opts else []),prepared/"interactions.txt",prepared/"prey.txt",prepared/"bait.txt"],direct_out,"run")
        inputs=["--interactions",prepared/"interactions.txt","--prey",prepared/"prey.txt","--bait",prepared/"bait.txt",*opts]
        for op,extra in [("score-original",["--binary",binary]),("score",[])]:
            run([*java,op,*inputs,*extra,"--out",sc/op],sc,"run-"+op)
        refs=table(direct_out/"list.txt")
        previous=table(stage/"direct"/(group+("-top3" if opts else "-omit"))/"list.txt")
        if refs!=previous:
            raise ValueError("The direct fitter changed its values after matrix re-ordering.")
        scores=table(sc/"score/list.txt")
        adapter=table(sc/"score-original/list.txt")
        assert refs==adapter
        sub={k:v for k,v in source.items() if k[0]==group or group=="pooled"}
        both=compare(refs,scores)
        answer["cases"][case]=dict(rows=len(refs),prepared_counts_match=True,direct_input_reordering_same_values=True,
                 original_adapter_list_identical=(direct_out/"list.txt").read_bytes()==(sc/"score-original/list.txt").read_bytes(),
                 direct_sha256=sha(direct_out/"list.txt"),original_adapter_sha256=sha(sc/"score-original/list.txt"),
                 native_sha256=sha(sc/"score/list.txt"),native_versus_original=both,native_versus_published=compare(sub,scores),
                 native_order_equal=list(scores)==list(refs),direct_selection=selected(java,direct_out/"list.txt",sc/"direct-selected"),
                 native_selection=selected(java,sc/"score/list.txt",sc/"native-selected"))
    return answer


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action",choices=["direct","packaged"])
    cli.add_argument("--stage",type=Path,required=True)
    cli.add_argument("--binary",type=Path,required=True)
    cli.add_argument("--jar",type=Path)
    cli.add_argument("--out",type=Path)
    a=cli.parse_args()
    stage=a.stage.resolve(strict=True)
    binary=a.binary.resolve(strict=True)
    if sha(binary)!=ORIGINAL_SHA:
        cli.error("Use the verified release 3.6.1 spectral-count executable.")
    if a.action=="direct":
        direct(stage,binary)
    else:
        if a.jar is None or a.out is None:
            cli.error("The packaged comparison needs --jar and a fresh --out directory.")
        result=packaged(stage,binary,a.jar.resolve(strict=True),a.out)
        with (a.out/"qualification.json").open("x") as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write("\n")
