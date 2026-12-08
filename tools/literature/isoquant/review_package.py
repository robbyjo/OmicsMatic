"""Compare native TPM/counts and the source adapter with four original physical RNA fits."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def table(path):
    with path.open() as f:
        return {r[0]:float(r[1]) for r in csv.reader(f,delimiter="\t") if r and not r[0].startswith("#")}


def digest(path):
    with (gzip.open if path.name.endswith(".gz") else open)(path,"rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def run(root,jar,execute):
    identity=digest(jar)
    assert identity=="1669f71331545fcb71c314c3fdd93203463b7f5b74bafc5b834ae217cd6b63f5"
    out=root/"packaged";out.mkdir(exist_ok=True)
    profiles={}
    for chemistry in ("R10","R9"):
        for annotation in ("reduced","expressed"):
            name=chemistry+"-"+annotation
            raw=root/"direct"/name/"SIRV"
            def src(kind):return raw/("SIRV."+kind)
            def command(verb,suffix,*args):
                destination=out/(name+"-"+suffix)
                if execute:
                    cmd=["java","-Xmx1g","-jar",str(jar),"isoquant",verb,*map(str,args),"--out",str(destination)]
                    subprocess.run(cmd,check=True)
                return destination
            models=command("model-counts","models","--mapping",src("transcript_model_reads.tsv.gz"),"--check-counts",src("transcript_model_counts.tsv"))
            counts=table(src("transcript_model_counts.tsv"));stats={k:v for k,v in counts.items() if k.startswith("__")}
            values={k:v for k,v in counts.items() if not k.startswith("__")}
            assert values==table(models/"counts.tsv")
            assert all(table(models/"counts.tsv.stats")[k]==v for k,v in stats.items())
            def check_tpm(actual,kind):
                a=table(actual);b=table(src(kind+"_tpm.tsv"))
                assert a.keys()==b.keys()
                error=max(abs(a[k]-b[k]) for k in a)
                assert error<=1.0001e-6
                return dict(features=len(a),maximum_absolute_difference=error)
            tpm={"model_mapping":check_tpm(models/"tpm.tsv","transcript_model")}
            for k in ("gene","transcript","transcript_model"):
                got=command("tpm","tpm-"+k,"--counts",src(k+"_counts.tsv"))
                tpm[k]=check_tpm(got/"tpm.tsv",k)
            data=root/"data/primary"
            suffix={"R9":"R9.4.Q12","R10":"R10.4"}[chemistry]
            wrapper=command("original","upstream","--reference",data/"SIRV_isoforms_multi-fasta_200709a.fasta",
                "--annotation",data/("SIRV_isoforms_multi-fasta-annotation."+annotation+".gtf"),
                "--bam",root/"refs"/("Lexogen.SIRVs.Set4.ONT_cDNA."+suffix+".sorted.bam"),"--data-type","nanopore",
                "--prefix","SIRV","--threads","2","--isoquant",Path.home()/".local/opt/omicsmatic/isoquant/3.5.0/bin/isoquant")
            checks={}
            for f in sorted(raw.glob("SIRV.*")):
                g=wrapper/"original/SIRV"/f.name
                if digest(f)==digest(g): checks[f.name]="identical uncompressed bytes"
                else:
                    opener=gzip.open if f.name.endswith(".gz") else open
                    def rows(path):
                        with opener(path,"rb") as stream:return sorted(line for line in stream if line.strip() and not line.startswith(b"#"))
                    assert rows(f)==rows(g),f.name
                    checks[f.name]="identical records after excluding comments and sorting"
            assert len(checks)>=10
            profiles[name]=dict(model_count_rows=len(values),source_special_counts=stats,all_counts_equal=True,tpm=tpm,original_products=checks)
    out=dict(status="PASS",jar_sha256=identity,source_tag="3.5.0",profiles=profiles,
        total_model_count_rows=sum(v["model_count_rows"] for v in profiles.values()),
        total_normalized_abundances=sum(t["features"] for p in profiles.values() for t in p["tpm"].values()),
        total_original_product_checks=sum(len(p["original_products"]) for p in profiles.values()))
    (root/"REVIEW-COMPARISON.json").write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("jar",type=Path)
    p.add_argument("--run",action="store_true",help="Execute all commands before checking existing products")
    args=p.parse_args();run(args.root.resolve(),args.jar.resolve(),args.run)
