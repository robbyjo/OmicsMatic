"""Compare the genuine external RNA experiments with the packaged original, model counting, and TPM."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

from study_inputs import RUNS
from study_science import counts


def rows(p):
    op=gzip.open if p.name.endswith(".gz") else open
    with op(p,"rt") as f:
        return Counter(line.rstrip("\r\n") for line in f if line.strip() and not line.startswith("#"))


def run(stage,jar,wanted,iq):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==wanted
    a=stage/"analysis";report={}
    def java(args,out):
        if out.exists():raise ValueError("Choose a fresh study output directory: "+str(out))
        with (a/(out.name+".log")).open("w") as log:
            subprocess.run(["java","-Xmx4g","-jar",str(jar),"isoquant",*map(str,args),"--out",str(out)],check=True,stdout=log,stderr=subprocess.STDOUT)
    def one(acc):
        d=a/("direct-"+acc)/acc;wrapped=a/("package-"+acc)
        java(["original","--isoquant",iq,"--reference",a/"WBcel235.fa","--annotation",a/"host-panel.gtf","--data-type","nanopore",
              "--bam",a/(acc+".bam"),"--prefix",acc,"--threads","2","--check-canonical","true"],wrapped)
        new=wrapped/"original"/acc
        products=("gene_counts.tsv","gene_tpm.tsv","transcript_counts.tsv","transcript_tpm.tsv","transcript_model_counts.tsv","transcript_model_tpm.tsv",
             "transcript_model_reads.tsv.gz","read_assignments.tsv.gz","corrected_reads.bed.gz","extended_annotation.gtf","transcript_models.gtf")
        equal={}
        for name in products:
            old=rows(d/(acc+"."+name));n=rows(new/(acc+"."+name))
            assert old==n,(acc,name,sum((old-n).values()),sum((n-old).values()))
            equal[name]=sum(old.values())
        native=a/("modelcounts-"+acc)
        java(["model-counts","--mapping",d/(acc+".transcript_model_reads.tsv.gz"),"--check-counts",d/(acc+".transcript_model_counts.tsv")],native)
        orig=counts(d/(acc+".transcript_model_counts.tsv"));ct=counts(native/"counts.tsv")
        assert ct=={k:v for k,v in orig.items() if not k.startswith("__")}
        stats={k:float(v) for k,v in csv.reader((native/"counts.tsv.stats").read_text().splitlines(),delimiter="\t")}
        assert all(stats[k]==v for k,v in orig.items() if k.startswith("__"))
        assert counts(native/"tpm.tsv")==counts(d/(acc+".transcript_model_tpm.tsv"))
        tpm={}
        for kind in ("gene","transcript","transcript_model"):
            target=a/("tpm-"+kind+"-"+acc)
            java(["tpm","--counts",d/(acc+"."+kind+"_counts.tsv")],target)
            assert counts(target/"tpm.tsv")==counts(d/(acc+"."+kind+"_tpm.tsv"))
            tpm[kind]=len(counts(target/"tpm.tsv"))-1
        return acc,dict(original_full_product_rows=equal,all_eleven_products_equal=True,
              native_unique_counted_models=len(ct),native_unique_model_reads=int(sum(ct.values())),native_source_stats=stats,
              native_model_count_and_tpm_match=True,original_checks_with_native_tpm=tpm,all_native_tpm_values_equal_at_source_precision=True)
    with ThreadPoolExecutor(2) as ex:report=dict(ex.map(one,RUNS))
    (stage/"STUDY-PACKAGE.json").write_text(json.dumps(dict(status="PASS_EXTERNAL_HOST_CONTROL",jar_sha256=wanted,runs=report,
       label="External C. elegans young-adult technical replicates. All scientific rows compared as multisets, preserving duplicates; header provenance lines and ordering can differ."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256");p.add_argument("--isoquant",required=True,type=Path)
    v=p.parse_args();run(v.stage.resolve(),v.jar.resolve(),v.sha256,v.isoquant)
