"""Compare the ANGSD source executables and the installed adapter on independently measured human X reads."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from original_reference import REGION,ROOT,sha

CASES={"p002-ceu":("0.935","NA12889",True,1,7,False,False,2,200,.05),
       "gbr":("0.935","HG00096",False,2,7,False,False,2,200,.05),
       "measured-mixture":("0.935","measured-mix",True,2,7,False,False,2,200,.05),
       "current-mixture":("0.944","measured-mix",True,2,7,False,False,2,200,.05),
       "transversions":("0.944","measured-mix",False,2,13,True,True,3,50,.10),
       "no-covered-sites":("0.935","HG00096",False,2,7,False,False,9000,9001,.05)}
ROW=re.compile(r"Method([12]): (old_llh|new_llh) Version: MoM:(\S+) SE\(MoM\):(\S+) ML:(\S+) SE\(ML\):(\S+)")
PANEL=ROOT/"runtime/0.935/RES/HapMapChrX.gz"

def bam(id_):
    return ROOT/("mixture" if id_=="measured-mix" else "references")/(id_+".bam")

def run(name,jar):
    rev,id_,from_bam,threads,seed,trans,skip,lo,hi,maf=CASES[name]
    v=ROOT/"runtime"/rev
    out=ROOT/("package" if jar else "source")/name
    out.parent.mkdir(exist_ok=True)
    assert not out.exists()
    pre=ROOT/"direct"/id_/"counts.icnts.gz"
    if jar:
        cmd=["java","-jar",str(jar),"angsd","original","--revision",rev,"--runtime",str(ROOT/"installer-tests"/rev),
             "--hapmap",str(PANEL),"--out",str(out),"--threads",str(threads),"--seed",str(seed),"--min-maf",str(maf),
             "--min-depth",str(lo),"--max-depth",str(hi),"--start","20000000","--stop","21000000","--max-jackknife","100",
             "--print-counts","true","--skip-transitions",str(trans).lower(),"--skip-ml",str(skip).lower()]
        cmd+=(["--bam",str(bam(id_)),"--region",REGION,"--min-baseq","30","--min-mapq","30"] if from_bam else ["--counts",str(pre)])
        with (out.parent/(name+".console")).open("xb") as log:
            subprocess.run(cmd,cwd=out.parent,stdout=log,stderr=subprocess.STDOUT,check=True)
    else:
        out.mkdir()
        if from_bam:
            counter=[str(v/"angsd"),"-i",str(bam(id_)),"-r",REGION,"-doCounts","1","-iCounts","1","-minMapQ","30","-minQ","30","-out","counts"]
            with (out/"counter.log").open("xb") as log: subprocess.run(counter,cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
            pre=out/"counts.icnts.gz"
        cmd=[str(v/"misc/contamination"),"-h",str(PANEL),"-a",str(pre),"-p",str(threads),"-s",str(seed),"-b","20000000",
             "-c","21000000","-m",str(maf),"-d",str(lo),"-e",str(hi),"-f",str(int(trans)),"-l",str(int(skip)),"-j","100"]
        with (out/"estimator.log").open("xb") as log: subprocess.run(cmd,cwd=out,stdout=log,stderr=subprocess.STDOUT,check=True)
        with (out/"source-counts.tsv").open("xb") as debug,(out/"site-selection.log").open("xb") as diag:
            subprocess.run(cmd+["-k","1"],cwd=out,stdout=debug,stderr=diag,check=True)
    return name

def gzsha(path):
    with gzip.open(path,"rb") as src: return hashlib.file_digest(src,"sha256").hexdigest()

def compare(jar):
    rows={}
    for name,(v,id_,from_bam,threads,seed,trans,skip,lo,hi,maf) in CASES.items():
        source,out=ROOT/"source"/name,ROOT/"package"/name
        assert json.loads((out/"analysis-status.json").read_bytes())["exit_code"]==0
        expected=ROW.findall((source/"estimator.log").read_text())
        actual=[tuple(line.split("\t")) for line in (out/"estimates.tsv").read_text().splitlines()[1:]]
        assert len(expected)==len(actual)==4 and ROW.findall((out/"estimator.log").read_text())==actual
        for a,b in zip(expected,actual):
            assert (a if threads>1 else a[:-1])==(b if threads>1 else b[:-1]),(name,a,b)
        warn=(out/"WARNINGS.md").read_text() if (out/"WARNINGS.md").is_file() else ""
        if threads==1: assert "jackknife" in warn
        if skip: assert "Method 2" in warn and all(row[4]=="-1.000000" for row in actual[:2])
        if name=="no-covered-sites": assert "non-finite" in warn and all("nan" in r[2].lower() for r in actual)
        assert sha(source/"source-counts.tsv")==sha(out/"source-counts.tsv")
        lines=(out/"source-counts.tsv").read_text().splitlines()
        snps=sum(l.startswith("hapmap\t") for l in lines)
        counts=sum(l.startswith("counts\t") for l in lines)
        if name!="no-covered-sites": assert snps>0 and counts==9*snps
        rec=dict(revision=v,input=id_,from_bam=from_bam,seed=seed,threads=threads,depth=[lo,hi],maf=maf,
             transversions_only=trans,skip_method1_ml=skip,source_rows=expected,packaged_rows=actual,
             matching_fields="all four tabulated fields" if threads>1 else "MoM, SE(MoM), ML. SE(ML) from the historical single-thread optimizer-context defect is recorded separately.",
             retained_snps=snps,flanking_count_rows=counts,debug_sha256=sha(out/"source-counts.tsv"))
        if from_bam:
            assert gzsha(source/"counts.icnts.gz")==gzsha(out/"counts.icnts.gz")
            rec["count_bytes_sha256"]=gzsha(out/"counts.icnts.gz")
        rows[name]=rec
    report=dict(status="PASS",package_sha256=sha(jar),coordinate_build="GRCh37/hg19",region=REGION,
        hapmap_sha256=sha(PANEL),profiles=rows,measured_mixture="All NA12889 interval reads plus HG00096 read templates selected with samtools view -s 7.35; an analytical control.")
    with (ROOT/"ORIGINAL-COMPARISON.json").open("x") as f:
        json.dump(report,f,indent=2);f.write("\n")
    print("PASS",len(rows),"profiles;",sum(len(d["packaged_rows"]) for d in rows.values()),"rows")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase",choices=["direct","package","compare"]);p.add_argument("--jar",type=Path)
    a=p.parse_args()
    if a.phase=="compare": compare(a.jar.resolve(strict=True))
    else:
        jar=a.jar.resolve(strict=True) if a.phase=="package" else None
        with concurrent.futures.ThreadPoolExecutor(2) as pool: print(list(pool.map(lambda n:run(n,jar),CASES)))
