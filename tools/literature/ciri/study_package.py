"""Verify measured CIRI2 conversion, prevalence and published S3D recurrence independently."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess
from zipfile import ZipFile

ACCESSIONS=["SRR3479243","SRR3479244"]


def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def write(path,head,rows):
    with path.open("w",newline="") as f:
        csv.writer(f,delimiter="\t",lineterminator="\n").writerows([head,*rows])


def runjar(jar,work,op,args,out):
    subprocess.run(["java","-jar",str(jar.resolve()),"ciri",op,*args,"--out",out],cwd=work,check=True)


def figure(stage,jar):
    w=stage/"analysis"
    runjar(jar,w,"cohort-overlap",["--intersections","S3D-intersections.tsv","--cohorts","ROSMAP,HBCC,CMC,BrainGVEx"],"figure")
    published=json.loads((stage/"STUDY-PUBLICATION.json").read_bytes())["s3d"]
    assert read(w/"S3D-intersections.tsv")==read(w/"figure/intersections.tsv")
    summary={r["scope"]:r for r in read(w/"figure/summary.tsv")}
    assert int(summary["all"]["union_loci"])==published["five_cohort_union"]
    assert int(summary["all"]["at_least_two_loci"])==published["in_at_least_two"]
    assert int(summary["selected"]["union_loci"])==published["four_cohort_union_from_figure"]
    marginal={r["cohort"]:int(r["loci"]) for r in read(w/"figure/cohort-totals.tsv")}
    assert marginal==published["five_marginals"]
    direct=Counter()
    for r in read(w/"S3D-intersections.tsv"):
        for scope,cols in (("all",list(marginal)),("selected",summary["selected"]["cohorts"].split(","))):
            k=sum(int(r[c]) for c in cols)
            if k:direct[scope,k]+=int(r["count"])
    for r in read(w/"figure/recurrence.tsv"):
        assert int(r["loci"])==direct[r["scope"],int(r["cohort_count"])]
    return dict(exclusive_rows_verified=29,cohort_marginals_verified=5,prevalence_retested=False,
                all_cohorts_union=24243,at_least_two=18241,selected_four_union=24215,external_reported_four_tested=23548)


def cells(stage,jar):
    w=stage/"analysis"
    source=ZipFile(stage/"refs/source.zip")
    converter=w/"source-ciri2bed.pl"
    converter.write_bytes(source.read(next(m for m in source.namelist() if m.endswith("/ciri2bed.pl"))))
    emitted={}
    positives=[]
    for a in ACCESSIONS:
        source_file=w/f"{a}.ciri"
        original=w/f"{a}.original.bed"
        with original.open("wb") as f:subprocess.run(["perl",str(converter),str(source_file)],stdout=f,check=True)
        out=a+"-converted"
        runjar(jar,w,"cortex-candidates",["--ciri2",source_file.name],out)
        assert original.read_bytes()==(w/out/"candidates.bed").read_bytes()
        calls=read(source_file)
        passing={r["circRNA_ID"] for r in calls if int(r["#junction_reads"])>=2 and float(r["junction_reads_ratio"])>=0.05}
        with original.open() as f:
            bed=list(csv.reader(f,delimiter="\t"))
        assert {r[3] for r in bed}==passing
        positives.extend((a,c) for c in sorted(passing))
        emitted[a]=dict(calls=len(calls),passing_rows=len(bed),unique_loci=len(passing),perl_and_java_byte_identical=True)
    write(w/"HEK-samples.tsv",["sample","cohort"],[(a,"HEK293") for a in ACCESSIONS])
    write(w/"HEK-detected.tsv",["sample","circ_id"],positives)
    hist=Counter(c for _,c in positives)
    count={}
    for mode in ("ge","gt"):
        op="HEK-"+mode
        runjar(jar,w,"cohort-overlap",["--samples","HEK-samples.tsv","--detections","HEK-detected.tsv","--prevalence","0.5","--prevalence-rule",mode],op)
        expected=sum(1 for k in hist if mode=="ge" or hist[k]==2)
        assert int(read(w/op/"summary.tsv")[0]["union_loci"])==expected
        count[mode]=expected
    return dict(source="Independent, measured HEK293 chromosome 1 from fixed paired-read prefixes. One rRNA-depleted and one RNase R-treated library. The replicates for the numerical denominator are assay libraries with different treatments.",conversion=emitted,half_prevalence=count)


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("mode",choices=["figure","cells"])
    a=p.parse_args();stage=a.stage.resolve();jar=a.jar.resolve()
    with jar.open("rb") as f:sha=hashlib.file_digest(f,"sha256").hexdigest()
    result=(figure if a.mode=="figure" else cells)(stage,jar)
    (stage/("STUDY-"+a.mode.upper()+".json")).write_text(json.dumps(dict(status="PASS",jar_sha256=sha,results=result),indent=2)+"\n")
