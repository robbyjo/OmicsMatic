"""Verify the packaged metilene entry points against an earlier, separate original run."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import statistics
import subprocess
from original_direct import PROFILES, sha

NAMES = {1: "original-discover", 2: "original-regions", 3: "original-cpg"}
FLAGS = {"-c":"adjust", "-m":"min-cpgs", "-d":"min-diff", "-M":"max-distance", "-G":"max-segment",
         "-v":"valley", "-X":"min-a", "-Y":"min-b", "-s":"seed", "-t":"threads"}

def run_jar(jar, op, args, dest, code=0):
    proc = subprocess.run(["java", "-jar", str(jar), "metilene", op, *map(str,args), "--out", str(dest)],
                          capture_output=True, text=True, timeout=3600)
    (dest.parent/(dest.name + ".console")).write_text(proc.stdout + proc.stderr)
    if proc.returncode != code:
        raise RuntimeError(f"{op}/{dest.name}: expected {code}, got {proc.returncode}: {(proc.stderr+proc.stdout)[-1500:]}")
    return proc.stderr+proc.stdout

def package(jar, binary, root, out):
    result = {}
    for case,(panel,mode,options) in PROFILES.items():
        a,b = ("normal","tumor") if case=="reversed-regions" else ("tumor","normal")
        args = ["--matrix",root/"human"/(panel+".tsv"),"--group-a",a,"--group-b",b,"--executable",binary]
        if mode==2:
            args += ["--regions",root/"human"/(panel+".bed")]
        for flag, value in zip(options[::2],options[1::2]):
            args += ["--"+FLAGS[flag], ("bh" if value=="2" else "bonferroni") if flag=="-c" else value]
        dest=out/case
        run_jar(jar,NAMES[mode],args,dest)
        direct=root/"direct"/(case+".tsv")
        package_rows=(dest/"original.tsv").read_text().splitlines()
        direct_rows=direct.read_text().splitlines()
        labeled=(dest/"results.tsv").read_text().splitlines()
        expected="chrom start end qvalue mean_diff num_cpg p_mwu p_2dks mean_a mean_b".split()
        assert labeled[0].split("\t")==expected and labeled[1:]==package_rows
        assert collections.Counter(direct_rows)==collections.Counter(package_rows),case
        pattern=r"Number of Tests:\s*(\d+)"
        nsource=int(re.findall(pattern,(root/"direct"/(case+".log")).read_text())[-1])
        nwrapped=int(re.findall(pattern,(dest/"source.log").read_text())[-1])
        assert nsource==nwrapped
        result[case]={"rows":len(direct_rows),"reported_tests":nsource,"all_ten_columns_and_multiplicities_match":True,
                      "source_order_matches":package_rows==direct_rows, "source_sha256":sha(direct),
                      "packaged_sha256":sha(dest/"original.tsv")}
    return result

def group_means(root):
    observations={}
    with (root/"human/complete.tsv").open() as src:
        header=next(src).rstrip().split("\t")
        a=[i for i,s in enumerate(header) if s.startswith("tumor")]
        b=[i for i,s in enumerate(header) if s.startswith("normal")]
        for row in csv.reader(src,delimiter="\t"):
            observations[(row[0],int(row[1]))]=(statistics.mean(float(row[i]) for i in a),
                                                statistics.mean(float(row[i]) for i in b))
    err=[0.,0.,0.]; n=0
    with (root/"direct/cpg-default.tsv").open() as f:
        for row in csv.reader(f,delimiter="\t"):
            x,y=observations[(row[0],int(row[2]))]
            assert int(row[2])==int(row[1])+1
            for i,(reported,mean) in enumerate(zip(map(float,(row[8],row[9],row[4])),(x,y,x-y))):
                err[i]=max(err[i], abs(reported-mean))
            n+=1
    assert n>100 and max(err)<1e-5,err
    return {"observed_sites_checked":n,"max_abs_error_source_display_precision":{
        "tumor_mean":err[0],"normal_mean":err[1],"tumor_minus_normal":err[2]}}

def controls(jar,binary,root,out):
    args=["--group-a","tumor","--group-b","normal","--executable",binary]
    cases={}
    source=(root/"human/small.tsv").read_text().splitlines()
    control_dir=out/"controls";control_dir.mkdir()
    for name, data, extra, code, phrase in [
        ("unavailable",source[:21],[],3,"Install metilene"),
        ("duplicate-cpg",source[:3]+[source[2]],[],2,"strictly increasing"),
        ("fraction-invalid",source[:2]+["\t".join(source[2].split("\t")[:2]+["1.4"]+source[2].split("\t")[3:])],[],2,"[0,1]"),
        ("empty-finding",source[:201],["--min-diff","1"],0,"no results")]:
        if name=="empty-finding":
            # Measured group A copied verbatim to B constructs an explicit, identical-groups software control.
            data=[data[0]]+["\t".join(v[:5]+v[2:5]) for v in (s.split("\t") for s in data[1:])]
        mat=control_dir/(name+".tsv");mat.write_text("\n".join(data)+"\n")
        local=list(args)
        if name=="unavailable":local[-1]=out/"absent-metilene"
        dest=control_dir/name
        message=run_jar(jar,NAMES[3],["--matrix",mat,*local,*extra],dest,code)
        warning=message + ((dest/"WARNINGS.md").read_text() if (dest/"WARNINGS.md").exists() else "")
        assert phrase.lower() in warning.lower(), (name,warning)
        if code:assert not (dest/"results.tsv").exists()
        else:assert len((dest/"results.tsv").read_text().splitlines())==1
        cases[name]={"status":code,"diagnostic_verified":True,"scientific_rows":0}
    return cases

def main():
    p=argparse.ArgumentParser()
    for name in ("root","jar","binary","out"):p.add_argument(name,type=Path)
    p.add_argument("jar_sha256")
    args=p.parse_args()
    assert sha(args.jar)==args.jar_sha256 and sha(args.binary)=="41d56a10b8c6330df1cf56ad19a9e8e70be98d5b70c7305a6a504fc21892c026"
    args.out.mkdir(parents=True,exist_ok=False)
    profiles=package(args.jar,args.binary,args.root,args.out)
    independent=group_means(args.root)
    checks=controls(args.jar,args.binary,args.root,args.out)
    report={"status":"PASS","jar_sha256":args.jar_sha256,"public_wgbs":"Hansen et al., 2011, three normal and three tumor colon samples",
            "source_profiles":profiles,"independent_data_mean_check":independent,"diagnostic_controls":checks}
    (args.root/"ORIGINAL-COMPARISON.json").write_text(json.dumps(report,sort_keys=True,indent=2)+"\n")
    print(len(profiles),"profiles",sum(i["rows"] for i in profiles.values()),"rows",checks)
if __name__=="__main__":main()
