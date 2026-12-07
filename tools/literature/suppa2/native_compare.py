"""Compare measured GEUVADIS TPMs and splice inclusion with original SUPPA and independent sums."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
from native_references import SAMPLES

def digest(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def run(args,log):
    with log.open("w") as out:
        job=subprocess.run(list(map(str,args)),stdout=out,stderr=subprocess.STDOUT,timeout=1800)
    if job.returncode:raise ValueError(str((job.returncode,args,log.read_text()[-700:])))

def quant_matrix(root):
    values={}
    for j,s in enumerate(SAMPLES):
        seen=set()
        with gzip.open(root/"inputs"/(s+".quant.sf.gz"),"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):
                tid=r["Name"]
                if tid in seen or (j and tid not in values):raise ValueError("Unexpected transcript axis")
                seen.add(tid);values.setdefault(tid,[]).append(float(r["TPM"]))
        if seen!=values.keys():raise ValueError("Incomplete sample")
    return values

def write_values(path,rows):
    with path.open("w") as f:
        f.write("\t".join(SAMPLES)+"\n")
        for k,v in rows.items():f.write(k+"\t"+"\t".join(map(str,v))+"\n")

def read_values(p):
    values={}
    with p.open() as f:
        if f.readline().rstrip("\r\n").split("\t")!=list(SAMPLES):raise ValueError("Sample axis: "+str(p))
        for fields in csv.reader(f,delimiter="\t"):
            if len(fields)!=len(SAMPLES)+1 or fields[0] in values:raise ValueError("Invalid result row: "+str(p))
            values[fields[0]]=[None if x=="NA" else float(x) for x in fields[1:]]
    return values

def read_rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))

def generate(p,exe,script):
    d=p/"direct"
    for fmt in ["ioe","ioi"]:
        cmd=[exe,script,"generateEvents","-i",p/"inputs/chr17.gtf","-f",fmt,"-o",d/"chr17"]
        if fmt=="ioe":cmd+=["-e","SE","SS","MX","RI","FL","-b","S"]
        run(cmd,d/("original-"+fmt+".log"))
    rows=[r for file in sorted(d.glob("chr17_*_strict.ioe")) for r in read_rows(file)]
    if len({r["event_id"] for r in rows})!=len(rows):raise ValueError("Duplicate combined event")
    with (d/"combined.ioe").open("w") as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(rows)

def compare(expected,actual,name):
    if expected.keys()!=actual.keys():raise ValueError(f"{name} axis difference: {len(expected.keys() ^ actual.keys())}")
    stats=Counter();error=0
    for k,v in expected.items():
        for a,b in zip(v,actual[k],strict=True):
            if a is None:
                if b is not None:raise ValueError("NA mismatch for "+k)
                stats["NA"]+=1
            elif math.isnan(a):
                if b is None or not math.isnan(b):raise ValueError("nan mismatch for "+k)
                stats["nan"]+=1
            else:
                if b is None or not math.isclose(a,b,rel_tol=3e-13,abs_tol=3e-13):
                    raise ValueError(str((name,k,a,b)))
                stats["finite"]+=1
                error=max(error,abs(a-b))
    return dict(rows=len(expected),cells=sum(stats.values()),categories=dict(stats),max_abs_finite_error=error,
                row_order_matches=list(expected)==list(actual))

def oracle(rows,values,cutoff,iso):
    psi={};totals={}
    for r in rows:
        key=r["isoform_id" if iso else "event_id"]
        include=r["inclusion_transcripts" if iso else "alternative_transcripts"].split(",")
        denom=r["total_transcripts"].split(",")
        if iso:
            if include[0] not in values:continue
            denom=[t for t in denom if t in values]
        if any(t not in values for t in include+denom):
            psi[key]=totals[key]=[None]*len(SAMPLES);continue
        s=[math.fsum(values[t][j] for t in denom) for j in range(len(SAMPLES))]
        m=[math.fsum(values[t][j] for t in include) for j in range(len(SAMPLES))]
        psi[key]=[x/y if y and y>=cutoff else math.nan for x,y in zip(m,s)]
        totals[key]=s
    return psi,totals

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root",type=Path,required=True);ap.add_argument("--runtime",type=Path,required=True)
    ap.add_argument("--jar",type=Path);ap.add_argument("--out",type=Path)
    ap.add_argument("--stage",choices=["direct","package"],required=True)
    a=ap.parse_args();p=a.root.resolve();d=p/"direct";d.mkdir(exist_ok=True)
    exe,script=a.runtime/"bin/python",a.runtime/"suppa.py"
    if a.stage=="direct":generate(p,exe,script)
    defs=read_rows(d/"combined.ioe");ioi=read_rows(d/"chr17.ioi")
    full=quant_matrix(p)
    included=Counter(t for r in defs for t in r["total_transcripts"].split(",") if t in full)
    removed=included.most_common(1)[0][0]
    subset={k:v for k,v in full.items() if k!=removed}
    if a.stage=="direct":
        write_values(d/"full.tsv",full);write_values(d/"one-omitted.tsv",subset)
    else:
        prod=p/("native-"+digest(a.jar)[:12]);prod.mkdir(exist_ok=True)
        java=["java","-Xmx1400m","-XX:ActiveProcessorCount=2","-jar",a.jar,"suppa2"]
        matrix=prod/"matrix"
        run(java+["salmon-matrix","--samples",p/"inputs/quant-samples.tsv","--out",matrix],prod/"matrix.log")
        check=compare(full,read_values(matrix/"expression.tsv"),"complete Salmon matrix")
        if check["max_abs_finite_error"]!=0 or not check["row_order_matches"]:raise ValueError("Salmon axis or value mismatch")
        report=dict(status="PASS",jar_sha256=digest(a.jar),release="2.3",sample_source="Six measured GEUVADIS TSI LCL RNA-seq samples, Salmon 0.8.2, GENCODE 27",
                    original_event_type_counts=dict(Counter(r["event_id"].split(";")[1].split(":")[0] for r in defs)),
                    original_isoforms=len(ioi),matrix=check,deliberate_missing_control_transcript=removed,comparisons=[])
    profiles=[("event",0,False,False),("threshold",10,False,False),("missing",0,False,True),
              ("isoform",0,True,False),("isoform-missing",0,True,True)]
    for name,cut,iso,missing in profiles:
        expression=d/("one-omitted.tsv" if missing else "full.tsv")
        base=d/name
        if a.stage=="direct":
            if iso:cmd=[exe,script,"psiPerIsoform","-g",p/"inputs/chr17.gtf"]
            else:cmd=[exe,script,"psiPerEvent","-i",d/"combined.ioe","-s","-f",str(cut)]
            run(cmd+["-e",expression,"-o",base],d/(name+".log"));continue
        out=prod/name
        if iso:args=["isoform-psi","--gtf",p/"inputs/chr17.gtf"]
        else:args=["psi","--ioe",d/"combined.ioe","--save-tpm","true","--total-filter",str(cut)]
        run(java+args+["--expression",expression if missing else matrix/"expression.tsv","--out",out],prod/(name+".log"))
        expected,tpm=oracle(ioi if iso else defs,subset if missing else full,cut,iso)
        actual=read_values(out/("isoforms.psi" if iso else "events.psi"))
        source=read_values(Path(str(base)+("_isoform.psi" if iso else ".psi")))
        result=dict(case=name,independent_psi=compare(expected,actual,name),original_psi=compare(source,actual,name))
        if not iso:
            tot=read_values(out/"events.tpm")
            result["independent_total_tpm"]=compare(tpm,tot,name)
            result["original_total_tpm"]=compare(read_values(Path(str(base)+".tpm")),tot,name)
        report["comparisons"].append(result)
    if a.stage=="package":
        a.out.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
        print(report["matrix"])
        for r in report["comparisons"]:print(r["case"],r["original_psi"])
if __name__=="__main__":main()
