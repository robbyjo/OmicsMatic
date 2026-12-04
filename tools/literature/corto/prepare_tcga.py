"""Prepare P117's four published signature definitions and the public 79-tumor TCGA-ACC matrix."""
import argparse
import csv
import gzip
import hashlib
import html
import json
import math
from pathlib import Path
import re
import subprocess

RMD = "Cholesterol_proliferation.Rmd"
HTML = "Cholesterol_proliferation.nb.html"
INPUT = "TCGA-ACC-HiSeqV2.tsv.gz"
METADATA = "TCGA-ACC-HiSeqV2.metadata.json"
CYCLE = "Human_Cell_Cycle_genes.rds"
NOTEBOOK = "https://doi.org/10.5281/zenodo.20258071"
XENA = "https://tcga.xenahubs.net/download/TCGA.ACC.sampleMap/HiSeqV2.gz"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def read_published(work):
    md = (work/RMD).read_text(encoding="utf-8")
    markup = (work/HTML).read_text(encoding="utf-8")
    if "minsize = 2" not in md or 'TCGAdataSurv.rds")$BulkRNAseq' not in md:
        raise ValueError("The tumor scoring command or reported source matrix changed")
    def members(group):
        found = re.search(re.escape(group) + r'\s*=\s*c\(([^)]+)\)', md)
        if not found:
            raise ValueError("Study group missing: " + group)
        return re.findall(r'"([A-Za-z0-9-]+)"', found[1])
    source = members("AcetylCoA_to_Lanosterol")+members("Lanosterol_to_Cholesterol")+["LDLR","SCARB1","LIPE"]
    consume = [g for g in members("Steroidogenesis_and_Redulatory_receptors") if g not in ("AGTR1","MC2R")]
    consume.extend(["SOAT1","MYLIP"])
    progenitors = []
    for tag, text in re.findall(r"<script([^>]*)>(.*?)</script>", markup, re.S):
        if "data-pagedtable-source" not in tag:
            continue
        table = json.loads(text)
        cols = {x["label"][0]:str(x["name"][0]) for x in table["columns"]}
        if {"gene", "cluster", "myAUC"} <= cols.keys():
            if progenitors or any(str(row[cols["cluster"]])!="9" for row in table["data"]):
                raise ValueError("Ambiguous fetal marker table")
            progenitors = [row[cols["gene"]] for row in table["data"]]
    cycle = subprocess.check_output(["Rscript","--vanilla","-e",
        "writeLines(unique(Reduce(c,readRDS(commandArgs(TRUE)[1]))))",str(work/CYCLE)],text=True).splitlines()
    groups = dict(Progenitors=progenitors, CellCycle=cycle, CholSource=source, CholConsum=consume)
    if [len(set(x)) for x in groups.values()] != [232,1042,25,13]:
        raise ValueError("Signature membership differs from the original notebook")
    comparisons = {}
    for text in re.findall(r"<pre(?:\s+[^>]*)?>(.*?)</pre>", markup, re.S):
        text = html.unescape(re.sub("<[^>]*>", "", text)).strip()
        if "Pearson's product-moment correlation" not in text or "df = 77" not in text:
            continue
        names = re.search(r"data:\s+ssGSEAscores\$(\w+) and ssGSEAscores\$(\w+)",text)
        if names:
            comparisons["/".join(names.groups())] = float(text.splitlines()[-1])
    if len(comparisons) != 5:
        raise ValueError("Expected five saved Pearson correlations over 79 tumors")
    return groups, comparisons


def prepare(work, out):
    if out.exists():
        raise FileExistsError("Choose a new preparation directory")
    out.mkdir()
    groups, endpoints = read_published(work)
    meta = json.loads((work/METADATA).read_bytes())
    if meta["unit"] != "log2(norm_count+1)":
        raise ValueError("Unexpected public TCGA expression scale")
    samples, genes, columns = [], [], []
    with gzip.open(work/INPUT, "rt", encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        samples = next(rows)[1:]
        if len(set(samples)) != 79 or any(not s.startswith("TCGA-") for s in samples):
            raise ValueError("Unexpected TCGA-ACC specimen identities")
        columns = [[] for _ in samples]
        for row in rows:
            if len(row) != 1 + len(samples):
                raise ValueError("Ragged tumor matrix")
            genes.append(row[0])
            for col, value in zip(columns,row[1:]):
                col.append(value)
    if len(set(genes)) != len(genes) or len(genes) != 20530:
        raise ValueError("Unexpected TCGA-ACC gene universe")
    for scale in ["xena-log2", "inverse-rsem"]:
        with (out/(scale+".tsv")).open("x",encoding="utf-8",newline="") as f:
            writer=csv.writer(f,delimiter="\t",lineterminator="\n")
            writer.writerow(["sample_id",*genes])
            for sample, row in zip(samples,columns):
                values = row if scale=="xena-log2" else [
                    format(math.expm1(float(x)*math.log(2)), ".17g") if x not in ("NA","NaN","") else "NA" for x in row]
                writer.writerow([sample,*values])
    with (out/"signatures.gmt").open("x",encoding="utf-8",newline="") as f:
        for name,group in groups.items():
            f.write("\t".join([name,"P117 human adrenal study",*group])+"\n")
    gene_set = set(genes)
    data=dict(paper="P117", notebook=NOTEBOOK, input_source=XENA, xena_unit=meta["unit"],
        xena_release=meta["version"], samples=len(samples), unique_features=len(genes),
        comparison_scope="Same 79-sample TCGA-ACC cohort size and study signature lists. The authors' TCGAdataSurv.rds is absent from the deposited archive; sample identities and matrix preprocessing cannot be established from that intermediate.",
        reconstruction_scales=["UCSC Xena published log2(normalized count + 1)", "inverse of the published logarithm, subject to source rounding"],
        original_figure_correlations=endpoints, signature_membership={k:{"listed":len(v),"matched":len(gene_set.intersection(v))} for k,v in groups.items()},
        minsize=2, cohort_scale=True, source_sha256={n:sha(work/n) for n in (RMD,HTML,CYCLE,INPUT,METADATA)},
        prepared_sha256={p.name:sha(p) for p in out.iterdir()})
    (out/"TCGA-PREPARATION.json").write_text(json.dumps(data,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    prepare(args.source,args.out)
