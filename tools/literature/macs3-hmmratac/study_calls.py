"""Run the historical 3.0.3 caller and packaged routes on the same RPE1 alignment; retain every stage outcome."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import threading
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def run_command(cmd,log):
    env={**os.environ, "OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1","OMP_NUM_THREADS":"1","PYTHONHASHSEED":"0"}
    start=time.time()
    with log.open("wb") as stream:
        code=subprocess.run(list(map(str,cmd)),stdout=stream,stderr=subprocess.STDOUT,env=env).returncode
    return dict(returncode=code,seconds=round(time.time()-start,2),command=list(map(str,cmd)),log_sha256=sha(log))

def filter_counts(path):
    text=path.read_text()
    def get(pattern):return int(re.search(pattern,text)[1])
    return {"parsed_fragments":get(r"total fragments/pairs in alignment file: (\d+)"),
            "retained_fragments":get(r"tags after filtering in alignment file: (\d+)"),
            "effective_cap":get(r"by allowing at most (\d+) tag")}

def per_chrom_fragments(path):
    # Whole rows are hashed in their upstream order per chromosome. No sort or deduplication.
    blobs={};counts={}
    with path.open("rb") as f:
        for row in f:
            chrom=row.partition(b"\t")[0].decode()
            if chrom not in blobs:blobs[chrom]=hashlib.sha256();counts[chrom]=0
            blobs[chrom].update(row);counts[chrom]+=1
    return {c:(counts[c],v.hexdigest()) for c,v in blobs.items()}

def product_table(folder,name):
    results={}
    for suffix in ("model.json","states.bed","accessible_regions.narrowPeak","cutoff_analysis.tsv"):
        files=list(folder.rglob(name+"_"+suffix))
        if len(files)>1:raise ValueError(f"Multiple candidate outputs for {suffix} in {folder}")
        if not files:continue
        p=files[0];obj={"file":str(p.relative_to(folder)),"bytes":p.stat().st_size,"sha256":sha(p)}
        if suffix!="model.json":
            with p.open("rb") as f:obj["rows"]=sum(1 for row in f if row.strip() and not row.startswith((b"#",b"track",b"browser")))
        else:
            parsed=json.loads(p.read_bytes());obj["json_fields"]=sorted(parsed)
        results[suffix]=obj
    return results

def warning_lines(path):
    return [line.strip()[:500] for line in path.read_text(errors="replace").splitlines() if re.search(r"warning|not converg|traceback|error|abort",line,re.I)][:30]

def evaluate(stage,jar,macs,output,workers):
    out=stage/output;out.mkdir()
    bam=stage/"alignment/all.sorted.bam"
    if not bam.is_file() or not (stage/"STUDY-ALIGNMENT.json").is_file():
        raise ValueError("Finish the full original RPE1 paired alignment first.")
    result={"status":"RUNNING","scope":"Full RPE1 wild-type mock ATAC lane, one biological sample. Source specified tools and versions. Source omitted optional alignment, filtering and caller settings.","jar_sha256":sha(jar),"bam_sha256":json.loads((stage/"STUDY-ALIGNMENT.json").read_text())["bam_sha256"],"macs3_version":subprocess.check_output([macs,"--version"],text=True).strip(),"cases":{}}
    assert result["macs3_version"]=="macs3 3.0.3"
    lock=threading.Lock()
    def write_report():
        tmp=out/"STUDY-RESULTS.pending"
        tmp.write_text(json.dumps(result,indent=2)+"\n");tmp.replace(out/"STUDY-RESULTS.json")
    java=["java","-XX:ActiveProcessorCount=4","-Xmx10g","-jar",jar,"macs3"]
    def qualify(item):
        label,cap=item
        work=out/label;work.mkdir();case={}
        def save():
            with lock:
                result["cases"][label]=deepcopy(case);write_report()
        filter_option=[] if cap=="auto" else ["--keep-dup","1"]
        orig_frag=work/"direct.bedpe";up=work/"original-filter.log"
        case["direct_filter"]=run_command([macs,"filterdup","-i",bam,"-f","BAMPE","-g","hs",*filter_option,"-o",orig_frag],up)
        case["direct_filter"]["warnings"]=warning_lines(up);save()
        if case["direct_filter"]["returncode"]!=0:return
        case["direct_filter"].update(filter_counts(up))
        native=work/"native-filter";case["native_filter"]=run_command([*java,"filterdup","--input",bam,"--format","BAMPE","--gsize","hs",*filter_option,"--out",native],work/"native-filter.log")
        if case["native_filter"]["returncode"]==0:
            native_frag=native/"fragments.bedpe"
            with (native/"summary.tsv").open() as f:summary=next(csv.DictReader(f,delimiter="\t"))
            case["native_filter"]["summary"]=summary
            hashes=[sha(p) for p in (orig_frag,native_frag)]
            case["native_filter"]["identical_entire_stream_sha256"]=hashes[0]==hashes[1]
            case["native_filter"]["sha256_direct_native"]=hashes
            if hashes[0]!=hashes[1]:
                by_chrom=[per_chrom_fragments(p) for p in (orig_frag,native_frag)]
                case["native_filter"]["chromosome_mismatches"]=sorted(c for c in set(by_chrom[0])|set(by_chrom[1]) if by_chrom[0].get(c)!=by_chrom[1].get(c))
            else:case["native_filter"]["chromosome_mismatches"]=[]
            case["fragment_comparison_pass"]=not case["native_filter"]["chromosome_mismatches"] and all(case["direct_filter"][k]==int(summary[k]) for k in ("parsed_fragments","retained_fragments","effective_cap"))
        save()
        direct=work/"direct-hmm";direct.mkdir();pk="RPE1";log=work/"direct-hmm.log"
        case["direct_hmm"]=run_command([macs,"hmmratac","-i",orig_frag,"-f","BEDPE","-n",pk,"--save-states","--outdir",direct],log)
        case["direct_hmm"]["products"]=product_table(direct,pk);case["direct_hmm"]["warnings"]=warning_lines(log);save()
        package=work/"packaged-hmm"
        # Use exact original fragment order to isolate caller parity. Native output order is checked independently above.
        case["packaged_hmm"]=run_command([*java,"hmmratac","--input",orig_frag,"--format","BEDPE","--name",pk,"--macs3",macs,"--save-states","--out",package],work/"packaged-hmm.log")
        case["packaged_hmm"]["products"]=product_table(package,pk)
        case["packaged_hmm"]["warnings"]=[]
        for p in sorted(package.glob("**/WARNINGS.md")):case["packaged_hmm"]["warnings"]+=p.read_text().splitlines()[:20]
        if case["direct_hmm"]["returncode"]==0 and case["packaged_hmm"]["returncode"]==0:
            a,b=case["direct_hmm"]["products"],case["packaged_hmm"]["products"]
            case["different_products"]=[s for s in sorted(set(a)|set(b)) if a.get(s,{}).get("sha256")!=b.get(s,{}).get("sha256")]
            case["identical_caller_products"]=not case["different_products"] and all(x in a for x in ("model.json","states.bed","accessible_regions.narrowPeak"))
        save()
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(qualify,[("primary","auto"),("strict","1")]))
    ok=all(c.get("fragment_comparison_pass") and c.get("identical_caller_products") for c in result["cases"].values())
    result["status"]="PASS" if ok else "REVIEW"
    write_report()

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    for k in ("stage","jar","macs3"):parser.add_argument("--"+k,type=Path,required=True)
    parser.add_argument("--output",default="study-calls")
    parser.add_argument("--workers",type=int,choices=(1,2),default=2)
    x=parser.parse_args();evaluate(x.stage.resolve(),x.jar.resolve(),x.macs3.resolve(),x.output,x.workers)
