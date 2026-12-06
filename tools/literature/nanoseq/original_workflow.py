"""Run and compare the complete original NanoSeq pipeline on the public human and computational positive controls."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import yaml

from original_control import SUB, WHOLE_INDEL, run
from original_compare import compare_rows, check, read_lines, body, vcf


def render(renderer, file):
    with tempfile.TemporaryDirectory() as d:
        subprocess.run([renderer,"-r","96",file,Path(d)/"page"],check=True,stdout=subprocess.DEVNULL)
        pages=sorted(Path(d).glob("page-*.ppm"))
        check(bool(pages),"PDF has no renderable pages")
        return [hashlib.sha256(p.read_bytes()).hexdigest() for p in pages]


def command(jar,test,w,runtime,q,case):
    data=w/("real" if case=="genuine" else "positive")
    bam=test/"duplex.bam" if case=="genuine" else data/"software-positive.bam"
    settings=q/(case+".tsv")
    settings.write_text("".join(stage+"\t"+k+"\t"+v+"\n" for stage,d in [("var",SUB),("indel",WHOLE_INDEL)] for k,v in d.items()))
    argv=["java","-jar",jar,"nanoseq","run-original","--runtime-dir",runtime,
          "--normal",test/"normal.bam","--duplex",bam,"--reference",w/"real/ref.fa","--include","1",
          "--snp-mask",test/"SNP.sorted.bed.gz","--noise-mask",test/"NOISE.sorted.bed.gz","--parameters",settings,
          "--jobs","1","--threads","1","--out",q/case]
    run(argv,q,dict(os.environ),case)


def compare(original,d,renderer,expected,stages=None):
    tree=original/"tmpNanoSeq";post=tree/"post"
    stage_exit=dict(line.split() for line in read_lines(original/"status"))
    check(list(stage_exit)==(stages or ["cov","part","dsa","var","indel","post"]) and all(x=="0" for x in stage_exit.values()),
          "Incomplete original workflow")
    stage={}
    aliases={"normal","duplex","ref","snp","mask","out","name"}
    for phase in stage_exit:
        src=json.loads((tree/phase/"args.json").read_text())
        pkg=json.loads((d/"stage-settings"/(phase+".json")).read_text())
        check(src.keys()==pkg.keys(),"Unexpected settings change")
        for k,v in src.items():
            if k in aliases:check((v is None)==(pkg[k] is None),"A path setting is missing")
            else:check(v==pkg[k],f"Parameter differs in {phase}: {k}")
        stage[phase]=dict(original_exit=0,packaged_settings_equal=True)
    checked={}
    outputs={p.name for p in post.iterdir() if p.name not in ("1.done","args.json")}
    for name in sorted(outputs):
        original_file=post/name
        packaged_file=d/name.replace("genuine.","results.",1)
        check(packaged_file.is_file(),f"Missing output {name}")
        if name.endswith(".vcf.gz"):
            checked[packaged_file.name]=vcf(original_file,packaged_file,True)
        elif name.endswith(".bed.gz"):
            r=compare_rows(body(original_file),body(packaged_file),"coverage BED")
            for f in [original_file,packaged_file]:
                query=subprocess.check_output(["tabix",f,"1:1-1005060"],text=True).splitlines()
                check(query==body(f),"Indexed query lost a coverage record")
            r["indexed_query_complete"]=True
            checked[packaged_file.name]=r
        elif name.endswith(".tbi"):
            check(packaged_file.stat().st_size>0,"Empty tabix index")
        elif name.endswith(".pdf"):
            left,right=render(renderer,original_file),render(renderer,packaged_file)
            check(left==right,f"Rendered PDF differs: {name}")
            checked[packaged_file.name]={"pages":len(left),"all_pixels_identical_at_96dpi":True,"page_sha256":left}
        else:
            checked[packaged_file.name]=compare_rows(read_lines(original_file),read_lines(packaged_file),name)
    info = dict(stages=stage, output_files=len(outputs), products=checked)
    for phase,name in [("var","results.muts.vcf.gz"),("indel","results.indel.vcf.gz")]:
        if phase in stage:
            check(checked[name]["pass"]==expected and checked[name]["unique_alleles"]==int(bool(expected)),"Whole-pipeline truth mismatch")
        else:
            check(name not in checked,"Unexpected output from unrequested caller")
    if "indel" in stage:info["passing_indel_observations"]=checked["results.indel.vcf.gz"]["pass"]
    if "var" in stage:
        with (d/"variants.csv").open() as f:events=list(csv.DictReader(f))
        unique=len({(r["chrom"],r["chromStart"],r["pyrsub"]) for r in events})
        check(len(events)==expected and unique==int(bool(expected)),"Unique SNV evidence mismatch")
        r=read_lines(d/"results.mut_burden.tsv")[1].split("\t")
        info.update(substitution_observations=len(events), distinct_substitution_loci=unique,
                    unmasked_opportunities=int(r[2]), raw_observed_burden=float(r[3]))
    status=json.loads((d/"analysis-status.json").read_text())
    check(status["exit_code"]==0 and (expected>0 or (d/"WARNINGS.md").exists()),"Missing workflow status/warning")
    counts=yaml.safe_load((d/"manifest.yaml").read_text())["analysis"]
    checked_counts={}
    for phase,kind in [("var","substitution"),("indel","indel")]:
        if phase in stage:
            for key,truth in [(kind+"_vcf_records",expected),("pass_"+kind+"_observations",expected),
                              ("distinct_"+kind+"_alleles",int(bool(expected))),("distinct_pass_"+kind+"_alleles",int(bool(expected)))]:
                check(counts[key]==truth, "Manifest disagrees with VCF field "+key)
                checked_counts[key]=counts[key]
    info["manifest_allele_counts"]=checked_counts
    info["warnings_file"]=(d/"WARNINGS.md").is_file()
    return info


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["run","compare"])
    for key in ("test","work","runtime","jar","qualified"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--out",type=Path);p.add_argument("--pdftoppm",default="pdftoppm")
    a=p.parse_args();q=a.qualified.resolve();w=a.work.resolve()
    if a.operation=="run":
        q.mkdir();jobs=[]
        from concurrent.futures import ThreadPoolExecutor
        with ThreadPoolExecutor(max_workers=2) as pool:
            for case in ("genuine","constructed"):jobs.append(pool.submit(command,a.jar.resolve(),a.test.resolve(),w,a.runtime.resolve(),q,case))
            for future in jobs:future.result()
    else:
        if not a.out:p.error("--out is required for comparison")
        result={"status":"PASS","source_version":"3.5.5","jar_sha256":hashlib.file_digest(a.jar.open("rb"),"sha256").hexdigest(),"cases":{}}
        for case,n in [("genuine",0),("constructed",7)]:
            src=w/("full-"+case)
            if case=="genuine" and not src.exists():src=w/"full-original"
            result["cases"][case]=compare(src,q/case,a.pdftoppm,n)
        result["warning"]="The original summary.txt assumes a populated variant-count row. Its empty-case metric vector recycles values onto the wrong labels. For repeated observations, original unique() considers full rows. Use the VCF/CSV, distinct chromosome-position-substitution identities and detailed R burden tables."
        with a.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")


if __name__=="__main__":main()
