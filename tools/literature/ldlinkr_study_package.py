"""Verify study pairs and full-window discoveries through the packaged LD proxy command."""
import argparse
from collections import defaultdict,Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

from ldlinkr_study_inputs import dump
from ldlinkr_p072_windows import WINDOWS


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def split_input(path,folder):
    folder.mkdir(exist_ok=True,parents=True)
    headers=[]
    output=None
    previous=None
    seen=set()
    try:
        with gzip.open(path,"rt") as stream:
            for line in stream:
                if line.startswith("#"):
                    headers.append(line)
                    continue
                chrom=line.split("\t",1)[0]
                if chrom!=previous:
                    if chrom in seen:
                        raise ValueError("Unsorted reference chromosome groups")
                    seen.add(chrom)
                    if output:
                        output.close()
                    output=(folder/(chrom+".vcf")).open("w")
                    output.writelines(headers)
                    previous=chrom
                output.write(line)
    finally:
        if output:
            output.close()


def run_command(args,source,directory,query,population,cutoff):
    directory.parent.mkdir(parents=True,exist_ok=True)
    cmd=["java","-Xmx768m","-XX:ActiveProcessorCount=1","-jar",str(args.jar.resolve()),"ldlinkr","proxy",
         "--input",str(source.resolve()),"--panel",str(args.panel.resolve()),"--population",population,
         "--build","grch37","--query",query,"--window","500000","--r2-gt",str(cutoff),
         "--out",str(directory.resolve()),"--no-config","--no-log"]
    log=directory.parent/(directory.name+".log")
    if directory.exists() or log.exists():
        raise ValueError("Expected new qualification directory: "+str(directory))
    with log.open("xb") as f:
        child=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT)
    if child.returncode:
        return None
    if not all((directory/name).is_file() for name in ("proxy.tsv","manifest.yaml","analysis-status.json")):
        raise ValueError("Incomplete successful run "+str(directory))
    return read(directory/"proxy.tsv")


def verify_window(args,query,population,chrom,center):
    direct=read(args.independent/(query+"-expected.tsv"))
    expected={(r["marker"],int(r["pos"]),r["ref"],r["alt"]):r for r in direct}
    fit=args.out/"complete-windows"/query
    found=run_command(args,args.windows/(query+".vcf.gz"),fit,query,population,0.8)
    if found is None:
        raise ValueError("Whole-window command failed for "+query)
    got={(r["RS_Number"],int(r["Coord"].split(":")[-1]),r["VCF_REF"],r["VCF_ALT"]):r for r in found}
    if set(expected)!=set(got) or len(found)!=len(expected):
        raise ValueError("Independent and packaged full-window rosters differ at "+query)
    errors=Counter()
    maxerr=0.
    for key,e in expected.items():
        r=got[key]
        for native,external in [("H00","n00"),("H01","n01"),("H10","n10"),("H11","n11"),("N_HAPLOTYPES","haplotypes"),("Distance","dist")]:
            if int(r[native])!=int(e[external]):
                errors[native]+=1
        for native,external in [("R2_FULL","r2"),("DPRIME_FULL","dprime"),("MAF_FULL","maf")]:
            maxerr=max(maxerr,abs(float(r[native])-float(e[external])))
    if errors or maxerr>1e-12:
        raise ValueError("Whole-window paired numerical fields differ")
    return {"query":query,"population":population,"chromosome":chrom,"center":center,"window":500000,
            "eligible_results":len(found),"max_abs_error":maxerr,"all_haplotype_counts_distances_and_full_fields_match":True,
            "source_vcf_sha256":sha(args.windows/(query+".vcf.gz")),"package_result_sha256":sha(fit/"proxy.tsv")}


def check_query(spec):
    args,paper,pop,query,chrom,rows=spec
    fit=args.out/"paper-queries"/paper/pop/query
    cutoff=.8 if paper=="P072" else .6
    values=run_command(args,args.out/"chromosome-input"/(str(chrom)+".vcf"),fit,query,pop,cutoff)
    stat={"paper":paper,"population":pop,"query":query,"chrom":chrom,"workbook_rows":len(rows),
          "comparable_rows":0,"expected_passing":0,"matched_passing":0,"matched_absent":0,"mismatches":0,
          "max_abs_r2_error":0.,"unresolved_author_rows":sum(r["status"]!="compared" for r in rows),
          "exit_status":"success" if values is not None else "failed"}
    if values is None:
        return stat
    by_id=defaultdict(list)
    for v in values:
        by_id[v["RS_Number"]].append(v)
    for row in rows:
        if row["status"]!="compared":
            continue
        stat["comparable_rows"]+=1
        expected=row["gt_threshold_4dp"]=="1"
        found=by_id[row["source_proxy_id"]]
        if not expected:
            if found:
                stat["mismatches"]+=1
            else:
                stat["matched_absent"]+=1
            continue
        stat["expected_passing"]+=1
        exact=[r for r in found if all(int(r[f"H{i}{j}"])==int(row[f"n{i}{j}"]) for i,j in [(0,0),(0,1),(1,0),(1,1)])]
        if len(exact)!=1:
            stat["mismatches"]+=1
            continue
        err=abs(float(exact[0]["R2_FULL"])-float(row["r2"]))
        stat["max_abs_r2_error"]=max(err,stat["max_abs_r2_error"])
        if err>1e-12:
            stat["mismatches"]+=1
        else:
            stat["matched_passing"]+=1
    return stat


def run(args):
    if sha(args.jar)!=args.jar_sha256:
        raise ValueError("Wrong packaged executable")
    if sha(args.reference)!="9249d2104134475aae44dd690baa297f065352740c6536280944be09bbf79f66":
        raise ValueError("Wrong paper-coordinate VCF")
    args.out.mkdir(parents=True,exist_ok=False)
    split_input(args.reference,args.out/"chromosome-input")
    windows=[verify_window(args,*params) for params in WINDOWS]
    (args.out/"P072-PACKAGED-WINDOWS.json").write_text(json.dumps({"jar_sha256":args.jar_sha256,"runs":windows},indent=2)+"\n")
    jobs=[]
    for paper in ("P072","P035"):
        groups=defaultdict(list)
        for row in read(args.comparisons/(paper+"-rows-compared.tsv")):
            groups[row["population"],row["lead"],row["chrom"]].append(row)
        jobs.extend((args,paper,pop,query,chrom,rows) for (pop,query,chrom),rows in sorted(groups.items()))
    results=[]
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for result in pool.map(check_query,jobs):
            results.append(result)
            if len(results)%50==0:
                print(f"{len(results)} / {len(jobs)} queries",flush=True)
    dump(args.out/"query-verification.tsv",list(results[0]),results)
    report={"jar_sha256":args.jar_sha256,"input_sha256":sha(args.reference),"panel_sha256":sha(args.panel),
            "candidate_scope":"Only released paper coordinates in these 531 query runs. Two independent complete windows have their own result receipt.",
            "by_paper":{},"total_queries":len(results)}
    for paper in ("P035","P072"):
        selected=[v for v in results if v["paper"]==paper]
        stats={k:sum(row[k] for row in selected) for k in ("workbook_rows","unresolved_author_rows","comparable_rows","expected_passing","matched_passing","matched_absent","mismatches")}
        stats.update(queries=len(selected),failed_queries=sum(row["exit_status"]!="success" for row in selected),
                     max_abs_r2_error=max(row["max_abs_r2_error"] for row in selected))
        report["by_paper"][paper]=stats
    (args.out/"PACKAGED-STUDY-QUERIES.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ("jar","panel","reference","windows","independent","comparisons","out"):
        p.add_argument("--"+flag,type=Path,required=True)
    p.add_argument("--jar-sha256",required=True)
    p.add_argument("--workers",type=int,default=3)
    run(p.parse_args())
