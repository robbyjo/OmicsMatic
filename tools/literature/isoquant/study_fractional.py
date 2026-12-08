"""Check the original optional fractional read allocation and usable-read normalization on real host genes."""
import argparse
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

from study_inputs import RUNS
from study_science import counts


def compare(stage,iq=None,jar=None,sha=None):
    a=stage/"analysis";runs=[]
    if jar:assert hashlib.sha256(jar.read_bytes()).hexdigest()==sha
    def one(acc):
        root=a/("fractional-"+acc);source=root/acc
        if iq is not None:
            with (a/("fractional-"+acc+".log")).open("w") as f:
                subprocess.run([str(iq),"--data_type","nanopore","--reference",str(a/"WBcel235.fa"),"--genedb",str(a/"host-panel.gtf"),"--bam",str(a/(acc+".bam")),"--output",str(root),"--prefix",acc,"--threads","2","--check_canonical","--transcript_quantification","with_ambiguous","--normalization_method","usable_reads"],check=True,stdout=f,stderr=subprocess.STDOUT)
        if not jar:return
        target=a/("fractional-native-"+acc)
        with (a/("fractional-native-"+acc+".log")).open("w") as f:subprocess.run(["java","-jar",str(jar),"isoquant","model-counts","--mapping",str(source/(acc+".transcript_model_reads.tsv.gz")),"--strategy","with_ambiguous","--normalization-method","usable_reads","--check-counts",str(source/(acc+".transcript_model_counts.tsv")),"--out",str(target)],check=True,stdout=f,stderr=subprocess.STDOUT)
        readm=defaultdict(list)
        with gzip.open(source/(acc+".transcript_model_reads.tsv.gz"),"rt") as f:
            for r in csv.DictReader(f,delimiter="\t"):readm[r["#read_id"]].append(r["transcript_id"])
        calc=Counter()
        for models in readm.values():
            if models!=["*"]:
                for ident in models:calc[ident]+=1/len(models)
        sc=counts(source/(acc+".transcript_model_counts.tsv"));src={k:v for k,v in sc.items() if not k.startswith("__")}
        assert src==counts(target/"counts.tsv") and src=={k:round(v,2) for k,v in calc.items()}
        t=counts(target/"tpm.tsv");st=counts(source/(acc+".transcript_model_tpm.tsv"))
        assert t==st, (acc,t,st)
        return dict(run=acc,usable_reads=len(readm),fractionally_counted_models=len(src),full_precision_assigned_read_mass=sum(calc.values()),
             rounded_source_count_total=sum(src.values()),fractional_source_features=sum(not x.is_integer() for x in src.values()),
             residual_tpm=t["__unassigned"],full_original_and_native_count_and_tpm_equality=True)
    with ThreadPoolExecutor(2) as ex:runs=list(ex.map(one,RUNS))
    if jar:(stage/"STUDY-FRACTIONAL.json").write_text(json.dumps(dict(status="PASS_EXTERNAL_HOST_CONTROL",jar_sha256=sha,
         design="Independent genuine original optional fractional-count/usable-read fit and native reallocation, both technical libraries.",runs=runs),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("--isoquant",type=Path);p.add_argument("--jar",type=Path);p.add_argument("--sha256")
    x=p.parse_args();assert x.isoquant or x.jar;compare(x.stage.resolve(),x.isoquant,x.jar,x.sha256)
