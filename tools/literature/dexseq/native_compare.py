"""Validate the packaged DEXSeq native commands on public Pasilla and airway data using the original R functions."""
import argparse
import csv
import gzip
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import re
import subprocess

ACCESSIONS = ["SRR1039508", "SRR1039509"]
GTF_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_29/gencode.v29.annotation.gtf.gz"

def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def save(p, obj):
    p.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")

def prepare(work, airway, gtf):
    gene = {}
    with gzip.open(gtf,"rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            chrom,source,typ,start,end,score,strand,frame,attr = line.split("\t",8)
            if typ != "transcript":
                continue
            tid=re.search(r'(?:^|; )transcript_id "([^"]+)"',attr).group(1)
            gid=re.search(r'(?:^|; )gene_id "([^"]+)"',attr).group(1)
            if tid in gene and gene[tid]!=gid:
                raise ValueError(f"Ambiguous transcript {tid}")
            gene[tid]=gid
    with (airway/"sample_table.csv").open() as f:
        meta={r["Run"]:r for r in csv.DictReader(f)}
    assert [meta[s]["dex"] for s in ACCESSIONS]==["untrt","trt"]
    assert meta[ACCESSIONS[0]]["cell"]==meta[ACCESSIONS[1]]["cell"]
    quants=[]
    input_digests={}
    for acc in ACCESSIONS:
        fname=airway/"quants"/acc/"quant.sf.gz"
        input_digests[acc]=digest(fname)
        cfg=json.loads((fname.parent/"cmd_info.json").read_text())
        assert "gencode.v29" in cfg["index"]
        with gzip.open(fname,"rt") as f:
            q={}
            for row in csv.DictReader(f,delimiter="\t"):
                if row["Name"] in q:
                    raise ValueError("Duplicate measured transcript "+row["Name"])
                q[row["Name"]]=row["TPM"]
            quants.append(q)
    assert set(quants[0])==set(quants[1])
    unmapped=[n for n in quants[0] if n not in gene]
    matched=[n for n in quants[0] if n in gene]
    if not matched:
        raise ValueError("No exact versioned GENCODE v29 transcript matches")
    with (work/"airway.tsv").open("w",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["gene_id","feature_id",*ACCESSIONS])
        for n in matched:
            w.writerow([gene[n],n,quants[0][n],quants[1][n]])
    (work/"airway-samples.tsv").write_text("sample_id\tcondition\n"+"\n".join(f"{a}\t{meta[a]['dex']}" for a in ACCESSIONS)+"\n")
    save(work/"inputs.json",{"source_annotation":GTF_URL,"annotation_sha256":digest(gtf),"quant_sha256":input_digests,
        "measured_transcripts_each":len(quants[0]),"matched_versioned_transcripts":len(matched),
        "matched_genes":len({gene[t] for t in matched}),"unmapped_transcripts":len(unmapped),"unmapped_examples":unmapped[:10],
        "donors":1,"conditions":["untrt","trt"]})

def run(jar, dest, op, **opts):
    args=["java","-XX:ActiveProcessorCount=3","-Xmx6g","-jar",str(jar),"dexseq",op,"--out",str(dest)]
    for k,v in opts.items():
        args+=["--"+k.replace("_","-"),str(v)]
    subprocess.run(args,check=True)

def r_oracle(work, original, src):
    pas=original/"src/pasilla_1.40.0/pasilla/inst/extdata"
    env=dict(os.environ,R_LIBS_USER=str(Path.home()/".local/opt/omicsmatic/dexseq/1.58.0/library"))
    subprocess.run(["Rscript",str(src),str(original/"inputs/pasilla/count-files.tsv"),
        str(pas/"Dmel.BDGP5.25.62.DEXSeq.chr.gff"),str(work/"airway.tsv"),str(work/"oracle")],env=env,check=True)

def execute(jar,work,original,run_dir):
    run_dir.mkdir(exist_ok=False)
    pas=original/"src/pasilla_1.40.0/pasilla/inst/extdata"
    run(jar,run_dir/"htseq","prepare-counts",count_files=original/"inputs/pasilla/count-files.tsv",
        flattened_gff=pas/"Dmel.BDGP5.25.62.DEXSeq.chr.gff",normalize="true")
    run(jar,run_dir/"airway","usage",abundance=work/"airway.tsv",samples=work/"airway-samples.tsv",reference="untrt",test="trt")
    for design in ("standard","covariate"):
        run(jar,run_dir/("pasilla-"+design),"per-gene-qvalue",results=original/"direct/pasilla"/design/"results.tsv")

def num(s):
    return math.nan if s in ("NA","NaN","") else float(s)

def compare(expected, actual, ids, numeric, texts=()):
    # No order-dependent data join except for the primary table key, which is checked on every row.
    counts=dict(rows=0,numeric_checks=0,labels=0,missing_checks=0,disagreements=0,max_scaled_error=0,examples=[])
    with expected.open() as fa, actual.open() as fb:
        a=csv.DictReader(fa,delimiter="\t");b=csv.DictReader(fb,delimiter="\t")
        if not all(n in a.fieldnames and n in b.fieldnames for n in [*ids,*numeric,*texts]):
            raise ValueError("Unexpected table header "+str((expected,actual)))
        for ra,rb in itertools.zip_longest(a,b):
            if ra is None or rb is None or any(ra[k]!=rb[k] for k in ids):
                raise ValueError(f"Row identity/length differs at {counts['rows']} in {actual}")
            counts["rows"]+=1
            for k in texts:
                counts["labels"]+=1
                if ra[k]!=rb[k]:
                    counts["disagreements"]+=1
                    if len(counts["examples"])<4:
                        counts["examples"].append([ra[ids[0]],k,ra[k],rb[k]])
            for k in numeric:
                x,y=num(ra[k]),num(rb[k]);counts["numeric_checks"]+=1
                if math.isnan(x):
                    counts["missing_checks"]+=1
                if math.isfinite(x) and math.isfinite(y):
                    counts["max_scaled_error"]=max(counts["max_scaled_error"],abs(x-y)/max(abs(x),1))
                if (math.isnan(x) and math.isnan(y)) or math.isclose(x,y,abs_tol=1e-14,rel_tol=1e-11):
                    continue
                counts["disagreements"]+=1
                if len(counts["examples"])<4:
                    counts["examples"].append([ra[ids[0]],k,ra[k],rb[k]])
    counts["passed"]=counts["disagreements"]==0 and counts["rows"]>0
    return counts

def verify(jar,work,original,run_dir,receipt):
    r=work/"oracle";j=run_dir/"htseq"
    with (r/"counts.tsv").open() as f:
        samples=next(csv.reader(f,delimiter="\t"))[2:]
    key=["gene_id","feature_id"]
    checks={}
    for n in ("counts.tsv","other-counts.tsv","normalized-counts.tsv"):
        checks[n]=compare(r/n,j/n,key,samples)
    for n,cols,texts in (("feature-summary.tsv",["exonBaseMean","exonBaseVar"],[]),
                         ("ranges.tsv",["start","end"],["chromosome","strand","transcripts"])):
        checks[n]=compare(r/n,j/n,key,cols,texts)
    checks["size-factors"]=compare(r/"size-factors.tsv",j/"size-factors.tsv",["sample_id"],["sizeFactor"])
    for design in ("standard","covariate"):
        checks["qvalues-"+design]=compare(original/"direct/pasilla"/design/"gene-qvalues.tsv",
            run_dir/("pasilla-"+design)/"gene-qvalues.tsv",["groupID"],["qvalue"])
    checks["airway-fractions"]=compare(r/"airway-fractions.tsv",run_dir/"airway/fractions.tsv",key,ACCESSIONS)
    checks["airway-usage"]=compare(r/"airway-usage.tsv",run_dir/"airway/usage.tsv",key,["IF1","IF2","IF_overall","dIF"])
    success=all(c["passed"] for c in checks.values())
    save(receipt,dict(passed=success,jar_sha256=digest(jar),dexseq="1.58.0",pasilla="1.40.0",airway="1.32.0",
        human_input=json.loads((work/"inputs.json").read_text()),checks=checks))
    if not success:
        raise ValueError("Native/R comparison differences: "+str(receipt))

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action",choices=["reference","run","compare"])
    for opt in ("original","work","jar","run-dir","receipt"):
        ap.add_argument("--"+opt,type=Path,required=opt in ("original","work"))
    a=ap.parse_args()
    if a.action=="reference":
        prepare(a.work,a.original/"src/airway_1.32.0/airway/inst/extdata",a.work/"gencode.v29.annotation.gtf.gz")
        r_oracle(a.work,a.original,Path(__file__).with_name("native_oracle.R"))
    elif not a.jar or not a.run_dir:
        ap.error("--jar and --run-dir are required")
    elif a.action=="run":
        execute(a.jar,a.work,a.original,a.run_dir)
    elif a.receipt:
        verify(a.jar,a.work,a.original,a.run_dir,a.receipt)
    else:
        ap.error("--receipt is required")
