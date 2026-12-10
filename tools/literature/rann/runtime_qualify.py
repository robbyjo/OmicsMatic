"""Run raw RANN and the ordinary packaged CLI on a numeric point benchmark."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys


def sha(path):
    with path.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def check(value, message):
    if not value: raise ValueError(message)


def table(path):
    with path.open(encoding="utf8",newline="") as f: return list(csv.DictReader(f,delimiter="\t"))


def geometry(reference, queries, rows, case):
    # Use an exhaustive Euclidean oracle independent of both RANN and the Java bridge.
    # At tied distances the source is free to select/order the tied positions.
    def points(path):
        data=table(path)
        return {r["id"]:tuple(float(v) for k,v in r.items() if k!="id") for r in data}
    data, q = points(reference), points(queries)
    indexed=list(data.items())
    distances={qid:sorted(math.dist(coord,x) for x in data.values()) for qid,coord in q.items()}
    eps=float(case["eps"]); radius=float(case["radius"])
    maximum=0.0
    for row in rows:
        qid,rank,idx=row["query_id"],int(row["rank"])-1,int(row["index"])
        best=distances[qid][rank]
        bounded=case["search"]=="radius"
        if not idx:
            if eps==0:check(bounded and best>radius,"Exact search omitted an in-radius neighbor")
            continue
        label,coords=indexed[idx-1]
        value=float(row["distance"]);actual=math.dist(q[qid],coords)
        check(label==row["neighbor_id"] and math.isclose(value,actual,rel_tol=1e-14,abs_tol=1e-14),
              "Reported neighbor distance/ID disagrees with exhaustive geometry")
        maximum=max(maximum,abs(value-actual))
        if eps==0:
            check(math.isclose(value,best,rel_tol=1e-14,abs_tol=1e-14),"Wrong exact neighbor distance")
        elif not bounded:
            check(value <= (1+eps)*best+1e-12,"Approximation exceeds original geometric guarantee")
        if bounded:check(value<=radius+1e-13,"A radius result exceeded its boundary")
    return maximum


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--jar-sha256",required=True)
    p.add_argument("--version",choices=["2.6.2","2.6.3"],required=True)
    p.add_argument("--r-library",type=Path,required=True)
    p.add_argument("--rscript",default="Rscript")
    p.add_argument("--work",type=Path,required=True)
    a=p.parse_args()
    out=a.work.resolve();out.mkdir();lib=a.r_library.resolve()
    jar=a.jar.resolve();check(sha(jar)==a.jar_sha256,"Incorrect JAR")
    env=dict(os.environ,R_LIBS_USER=str(lib),LC_ALL="C",OPENBLAS_NUM_THREADS="1")
    direct=out/"direct"
    with (out/"direct.log").open("w") as log:
        subprocess.run([a.rscript,"--vanilla",str(Path(__file__).with_name("runtime_reference.R")),a.version,str(direct)],
                       env=env,stdout=log,stderr=subprocess.STDOUT,check=True)
    def run(name,flags,expected=0):
        dest=out/name
        opts={"--rscript":a.rscript,"--r-library":str(lib),"--version":a.version,"--out":str(dest),**flags}
        cmd=["java","-jar",str(jar),"rann","nn2-original"]
        for k,v in opts.items():cmd.extend([k,str(v)])
        with (out/(name+".log")).open("w") as log:
            code=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT).returncode
        check(code==expected,f"{name}: expected exit {expected}, obtained {code}; inspect {dest}/WARNINGS.md")
        return dest
    result={}
    cached={}
    sentinel=math.sqrt(sys.float_info.max)
    header=["query_id","rank","index","neighbor_id","distance"]
    for case in table(direct/"cases.tsv"):
        name=case["name"]
        flags={"--data":direct/(case["data"]+".tsv"),"--treetype":case["tree"],"--searchtype":case["search"],
               "--radius":case["radius"],"--eps":case["eps"]}
        if case["k"]:flags["--k"]=case["k"]
        if case["query"]:flags["--query"]=direct/(case["query"]+".tsv")
        dest=run(name,flags); actual=dest/"neighbors.tsv"; raw=direct/(name+".tsv")
        got=table(actual); ref=table(raw)
        check(len(got)==len(ref)==int(case["query_count"])*int(case["neighbors"]),name+" shape")
        check(list(got[0])==header and list(ref[0])==header,name+" header")
        zeros=0
        for arow,brow in zip(got,ref,strict=True):
            check([arow[k] for k in header[:-1]]==[brow[k] for k in header[:-1]],name+" ID/rank mismatch")
            a_dist,b_dist=float(arow["distance"]),float(brow["distance"])
            check(a_dist==b_dist and math.isfinite(a_dist),name+" distance mismatch")
            if arow["index"]=="0":
                check(arow["neighbor_id"]=="NA" and a_dist==sentinel,name+" lost original sentinel")
                zeros+=1
        check(zeros==int(case["empty"]),name+" empty slot count")
        if zeros: check("empty" in (dest/"WARNINGS.md").read_text(),name+" missing warning")
        settings={r["key"]:r["value"] for r in table(dest/"settings.tsv")}
        check(settings["RANN"]==a.version and int(settings["empty_slots"])==zeros,name+" unverified actual edition")
        result[name]={"rows":len(got),"empty_slots":zeros,"indices_and_order_exact":True,"max_abs_distance_error":0.0,
                      "byte_identical":sha(raw)==sha(actual),"direct_sha256":sha(raw),"packaged_sha256":sha(actual)}
        result[name]["max_abs_euclidean_reconstruction_error"]=geometry(
            direct/(case["data"]+".tsv"),direct/((case["query"] or case["data"])+".tsv"),got,case)
        result[name]["exhaustive_geometry_verified"]=True
        cached[name]=got
    boundary=cached["exact-boundary"]
    check({int(v["index"]) for v in boundary if v["query_id"]=="origin"}=={0,1,2,3,4,5},"Exact boundary of unit circle")
    check(all(v["index"]=="0" for v in boundary if v["query_id"]=="far"),"Far query retained an unexpected point")
    check([r["index"] for r in cached["singleton-self"]]==["1"],"Singleton self")
    approx={}
    for tree in ("kd","bd"):
        for search in ("standard","priority","radius"):
            prefix="random-"+tree+"-"+search+"-"
            exact,approximate=cached[prefix+"0"],cached[prefix+"1.25"]
            approx[prefix.rstrip("-")]=sum(x["index"]!=y["index"] for x,y in zip(exact,approximate,strict=True))
    check(sum(approx.values())>0,"No detectable approximate-search case")
    failures={}
    def reject(name,flags,code,contains):
        dest=run(name,flags,code)
        text=(dest/"WARNINGS.md").read_text()
        check(contains.lower() in text.lower() and not (dest/"neighbors.tsv").exists(),name+" recovery/partial results")
        failures[name]={"exit":code,"message_contains":contains}
    base={"--data":direct/"cross.tsv"}
    reject("excessive-k",{**base,"--k":"7"},2,"k must be in")
    reject("negative-eps",{**base,"--eps":"-1"},2,"nonnegative")
    reject("different-axes",{**base,"--query":direct/"line-q.tsv"},2,"coordinate")
    reject("bd-duplicates",{"--data":direct/"duplicates.tsv","--treetype":"bd"},2,"--treetype kd")
    reject("wrong-version",{**base,"--version":"2.6.3" if a.version=="2.6.2" else "2.6.2"},3,"install RANN")
    reject("missing-runtime",{**base,"--rscript":out/"missing-r"},3,"runtime_install.py")
    reject("radius-square-overflow",{**base,"--searchtype":"radius","--radius":"1e200"},2,"original.log")
    # Run the known BD-tree degeneracy in a disposable child with core dumps disabled.
    import resource
    def no_core():resource.setrlimit(resource.RLIMIT_CORE,(0,0))
    raw=subprocess.run([a.rscript,"--vanilla","-e","RANN::nn2(matrix(c(0,0,1,2,3,3),ncol=1),k=2,treetype='bd')"],
                       env=env,capture_output=True,text=True,timeout=15,preexec_fn=no_core)
    check(raw.returncode!=0 and "stack" in (raw.stdout+raw.stderr).lower(),"Expected raw BD failure")
    report={"status":"PASS","version":a.version,"jar_sha256":a.jar_sha256,
            "dataset":"Publicly reproducible numeric benchmark with exact, approximate and tied distances.",
            "cases":result,"failure_controls":failures,"successful_cases":len(result),"failed_or_skipped_controls":len(failures),
            "ranked_slots":sum(x["rows"] for x in result.values()),"approximate_vs_exact_changed_indices":approx,
            "raw_bd_duplicate_failure":{"exit":raw.returncode,"error":"stack overflow"}}
    (out/"qualification.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__": main()
