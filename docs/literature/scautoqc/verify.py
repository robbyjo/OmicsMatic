"""Compare packaged OmicsMatic against direct SCTK output. Use absolute paths."""
import argparse
import csv
from hashlib import file_digest
import json
import os
from pathlib import Path
import subprocess


def sha(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(opts):
    src = opts.fixture
    dest = opts.work
    dest.mkdir()
    exe = opts.python
    environment = dict(os.environ, TMP=str(dest), TEMP=str(dest),
                       MPLCONFIGDIR=str(dest/"mpl"), NUMBA_CACHE_DIR=str(src.parent/"numba"))
    def run(case,python,code):
        output = dest/case
        args = [opts.java]
        if opts.pilot:
            args.extend(["-cp",str(opts.pilot)+os.pathsep+str(opts.jar),"org.jlinalg.cli.ScAutoQcPilot"])
        else:
            args.extend(["-jar",opts.jar,"scautoqc"])
        args.extend(["classify","--input",src/"input.tsv","--python",python,"--out",output])
        if not opts.pilot:
            args.extend(["--no-log","--no-config"])
        z = subprocess.run(args,cwd=dest,env=environment,timeout=900,capture_output=True)
        if z.returncode!=code:
            raise RuntimeError((z.returncode,z.stderr[-750:]))
        assert json.loads((output/"analysis-status.json").read_text())["exit_code"]==code
        if code:
            assert b"SKIP3" in z.stderr and not (output/"cells.tsv").exists()
        return output
    target = run("analysis",exe,0)
    run("missing",dest/"missing-runtime",3)
    direct = rows(src/"expected.tsv")
    result = rows(target/"cells.tsv")
    index = lambda row: (row["sample"],row["cell"])
    assert len(direct)==len(result)==600
    assert [index(row) for row in result]==[index(row) for row in rows(src/"input.tsv")]
    actual = {index(row):row for row in result}
    label_path=dest/"labels.tsv"
    def cell_type(row):
        return "Neutrophils" if int(row["cell"][2:])%3==0 else "Other"
    with label_path.open("w",encoding="utf8",newline="") as f:
        print("sample\tcell\tcelltypist",file=f)
        for row in reversed(direct):
            print(*index(row),cell_type(row),sep="\t",file=f)
    args=[opts.java]
    if opts.pilot:
        args.extend(["-cp",str(opts.pilot)+os.pathsep+str(opts.jar),"org.jlinalg.cli.ScAutoQcPilot"])
    else:
        args.extend(["-jar",opts.jar,"scautoqc"])
    args.extend(["review","--cells",target/"cells.tsv","--labels",label_path,"--limit","20","--out",dest/"review"])
    if not opts.pilot:
        args.extend(["--no-log","--no-config"])
    subprocess.run(args,cwd=dest,env=environment,check=True,timeout=60)
    failures=rows(dest/"review"/"failed.tsv")
    assert {index(row):row["celltypist"] for row in failures}=={
        index(row):cell_type(row) for row in direct if row["cluster_20"]=="False"}
    delta=0
    summaries={}
    for row in direct:
        test=actual[index(row)]
        for key in ("qc_cluster","pass_auto_filter","good_qc_cluster"):
            assert test[key]==row[key],(key,test,row)
        for axis in ("umap1","umap2"):
            gap=abs(float(test[axis])-float(row[axis]))
            assert gap < 1e-5,(gap,test,row)
            delta=max(delta,gap)
        for limit in ("20","50","80"):
            for flag in ("cell_","cluster_"):
                field=flag+limit
                assert row[field] in ("True","False")
                assert int(test[field])==int(row[field]=="True"),(field,test,row)
            key=(row["sample"],row["qc_cluster"],limit)
            pair=summaries.setdefault(key,[0,0])
            pair[0]+=1
            pair[1]+=int(row["cell_"+limit]=="True")
    for row in rows(target/"clusters.tsv"):
        n,k=summaries.pop((row["sample"],row["qc_cluster"],row["limit"]))
        assert int(row["cells"])==n and int(row["passed"])==k
        assert float(row["fraction"])==k/n and int(row["cluster_pass"])==int(k/n>=.5)
    assert not summaries
    details=dict(jar_sha256=sha(opts.jar),pilot=bool(opts.pilot),input_sha256=sha(src/"input.tsv"),
                 direct_sha256=sha(src/"expected.tsv"),versions=rows(target/"runtime.tsv"),
                 samples=2,cells=600,per_limit_indicators=3600,tiers=1200,
                 cluster_limit_rows=len(rows(target/"clusters.tsv")),missing_runtime=3,reviewed_cells=len(failures),
                 max_absolute_umap_error=delta)
    opts.receipt.write_text(json.dumps(details,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(details))

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for key in ["java","jar","python","fixture","work","receipt"]:
        parser.add_argument("--"+key,type=Path,required=True)
    parser.add_argument("--pilot",type=Path)
    check(parser.parse_args())
