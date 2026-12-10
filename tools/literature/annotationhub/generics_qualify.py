"""Check original BiocGenerics dispatch and tabular exports on actual cache IDs and R vector classes."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def rows(file):
    with file.open(newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def check(jar, reference, ensdb, rscript, library, out):
    out.mkdir(parents=True, exist_ok=False)
    versions=(reference/"versions.txt").read_text().splitlines()
    common=["--rscript",str(rscript),"--r-library",str(library),"--version",versions[1]]
    cli=["java","-jar",str(jar),"biocgenerics"]
    def run(label, op, options, expected=0):
        dest=out/label
        q=subprocess.run(cli+[op,*options,*common,"--out",str(dest)],capture_output=True,text=True)
        assert q.returncode==expected,(label,q.returncode,q.stderr[-1000:])
        return dest
    cases={}
    for c in rows(reference/"cases.tsv"):
        name=c["case"]
        for kind in ("rds","tsv"):
            if kind=="tsv" and name not in ("character_ids","integer_ids","numeric"):
                continue
            opts=["--rds",str(reference/(name+".input.rds"))] if kind=="rds" else [
                "--values",str(reference/(name+".tsv")),"--type",{"character_ids":"character","integer_ids":"integer","numeric":"double"}[name]]
            label=name+"-"+kind
            dest=run(label,"sort-original",opts+["--decreasing",c["decreasing"],"--na-placement",c["placement"]])
            meta={r["setting"]:r["value"] for r in rows(dest/"dispatch.tsv")}
            assert meta["BiocGenerics"]==versions[1] and meta["object_class"]==c["input_class"] and meta["result_class"]==c["output_class"]
            assert int(meta["output_length"])==int(c["length"])
            cases[label]=dict(reference=name,length=int(c["length"]),result_class=c["output_class"])
    env=dict(os.environ,R_LIBS_USER=str(library))
    rcode="""suppressPackageStartupMessages(library(S4Vectors))
a <- commandArgs(TRUE)
for (key in a[-(1:2)]) {
  n <- sub("-(rds|tsv)$","",key)
  expected <- readRDS(file.path(a[1],paste0(n,".expected.rds")))
  actual <- readRDS(file.path(a[2],key,"sorted.rds"))
  stopifnot(identical(expected,actual))
  df <- read.delim(file.path(a[2],key,"sorted.tsv"),na.strings=character(),colClasses="character",check.names=FALSE)
  labels <- names(expected)
  if (is.null(labels)) labels <- rep("",length(expected))
  values <- as.character(expected)
  values[is.na(values)] <- ""
  stopifnot(identical(df$position,as.character(seq_along(expected))),identical(df$name,labels),
            identical(df$value,values),identical(df$is_na,as.character(as.logical(is.na(expected)))))
}"""
    subprocess.run([str(rscript),"--vanilla","-e",rcode,str(reference),str(out),*cases],env=env,check=True)
    organism=run("organism","organism-original",["--ensdb",str(ensdb)])
    assert rows(organism/"organism.tsv")==[{"organism":(reference/"organism.txt").read_text().strip()}]
    assert rows(organism/"organism.tsv")[0]["organism"]=="Homo sapiens"
    invalid=out/"invalid.tsv"
    invalid.write_text("value\n1.5\n"); bad=run("noninteger","sort-original",["--values",str(invalid),"--type","integer"],2)
    assert not (bad/"sorted.rds").exists() and "Invalid integer" in (bad/"WARNINGS.md").read_text()
    receipt=dict(status="PASS",jar_sha256=sha(jar),versions=versions,typed_sort_cases=cases,reference_organism="Homo sapiens",
                 all_sorted_rds_identical=True,all_display_columns_identical=True,invalid_integer_exit=2,ensdb_sha256=sha(ensdb))
    if "historical_uid-rds" in cases:
        receipt["historical_trace"]=dict(
            input_sha256=sha(reference/"historical_uid.input.rds"),
            direct_sorted_sha256=sha(reference/"historical_uid.expected.rds"),
            named_integers=cases["historical_uid-rds"]["length"])
    (out/"qualification.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","reference","ensdb","rscript","library","out"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    check(a.jar.resolve(),a.reference.resolve(),a.ensdb.resolve(),a.rscript.absolute(),a.library.resolve(),a.out.resolve())
