"""Exercise a singular genotype, an authentic partition failure and external PSI shards."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import os
from runtime_qualify import table, indexed, sha, check

def run(a):
    r=a.out.resolve()
    r.mkdir()
    q=a.qualification.resolve()
    src=a.source_dir.resolve()
    jar=a.jar.resolve()
    check(sha(jar)==a.jar_sha256,"Wrong packaged JAR")
    fixture=q/"fixture"
    expr=fixture/"junction.bed.gz"
    totals=fixture/"total.bed.gz"
    rows=table(fixture/"genotypes.vcf")
    for row in rows:
        if not row[0].startswith("#"):
            row[9:]=["0/0"]*(len(row)-9)
            break
    vcf=indexed(r/"constant.vcf",rows,"vcf")
    env=dict(os.environ, OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    env.pop("PYTHONPATH",None)
    def call(cmd,name,code):
        with (r/(name+".log")).open("w") as f:
            ret=subprocess.run([str(x) for x in cmd],cwd=r,stdout=f,stderr=subprocess.STDOUT,env=env,timeout=180).returncode
        check(ret==code,f"{name} returned {ret}, expected {code}")
    app=["java","-jar",jar,"majiqtl","associate-original","--source-dir",src,"--python",sys.executable]
    direct=[sys.executable,src/"src/sqtl/majiqtl_sqtl.py"]
    flags=["--vcf",vcf,"--mode","count","--window","1000"]
    for label,workers,dc,pc in [("singular",1,0,0),("partition",10,1,2)]:
        dest=r/("pkg-"+label)
        prefix=r/label
        call(direct+flags+["--bed",expr,totals,"-J",workers,"--window_pos","gene","--out",prefix],label+"-source",dc)
        call(app+flags+["--bed",expr,"--total-bed",totals,"--threads",workers,"--window-pos","gene","--out",dest,"--no-config","--no-log"],label+"-app",pc)
    ref=r/"singular.1.tmp"
    dest=r/"pkg-singular"
    check(ref.read_bytes()==(dest/"shards/association.1.tmp").read_bytes(),"Source singular counts differ")
    output=table(dest/"associations.tsv")
    singular=[row for row in output[1:] if row[7]=="v1_1"]
    check(len(singular)==3 and all(row[11].lower()=="nan" and float(row[15])!=1 for row in singular),"Expected three unidentifiable counts")
    check("nonfinite" in (dest/"WARNINGS.md").read_text(),"Missing singular fit diagnostic")
    pdir=r/"pkg-partition"
    check(all("ZeroDivisionError" in p.read_text() for p in [r/"partition-source.log",pdir/"original.log"]),"Expected actual source zero partition failure")
    check(not (pdir/"associations.tsv").exists(),"Failed source published a table")
    dest=r/"external"
    original=q/"package/sgene-seed77/shards/gene.1.sgene.tmp"
    call(["java","-jar",jar,"majiqtl","sgene-original","--source-dir",src,"--python",sys.executable,"--vcf",fixture/"genotypes.vcf.gz","--bed",fixture/"null.bed.gz","--window",1000,"--seed",77,"--association-prefix",q/"direct/psi-null","--out",dest,"--no-config","--no-log"],"external",0)
    check(original.read_bytes()==(dest/"shards/gene.1.sgene.tmp").read_bytes(),"Raw PSI handoff differs")
    report=dict(status="PASS",jar_sha256=sha(jar),singular=dict(rows=len(output)-1,source_byte_identical=True,unidentified_rows=len(singular),source_status=singular[0][15],raw_sha256=sha(ref)),too_many_workers=dict(direct_exit=1,packaged_exit=2,samples=60,junctions=9,workers=10,exception="ZeroDivisionError",no_scientific_table=True),raw_psi_handoff=dict(genes=3,seed=77,source_byte_identical=True,raw_sha256=sha(original)))
    (r/"ORIGINAL-BOUNDARIES.json").write_text(json.dumps(report,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["out","jar","source-dir","qualification"]:
        p.add_argument("--"+k,required=True,type=Path)
    p.add_argument("--jar-sha256",required=True)
    run(p.parse_args())
