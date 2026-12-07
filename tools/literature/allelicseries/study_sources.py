"""Report source metadata and verify the privately retained, already harmonized regional study inputs."""
import argparse
import csv
import json
from pathlib import Path
import re
from study_prepare import TRAITS

BASE="https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/analyses/GIA/"
PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12808971.1/"


def main(a):
    preparation=json.loads((a.study/"preparation.json").read_bytes());records=[]
    for result in preparation:
        trait=result["trait"];variable=TRAITS[trait];batch=2 if trait in {"HDL","LDL"} else 3
        url=BASE+f"MVP_R4.1000G_AGR.GIA.Labs_batch{batch}.tar_expanded/Labs/MVP_R4.1000G_AGR.{variable}_Mean_INT.EUR.GIA.dbGaP"
        metadata=(a.metadata/(variable+".metadata.txt")).read_text()
        n=int(re.search(r"Total Sample Size=(\d+)",metadata).group(1))
        cases={}
        with (a.study/(trait+"-source.tsv")).open() as source:
            for r in csv.DictReader(source,delimiter="\t"):
                if int(r["n"])!=n:raise ValueError("Unexpected per-variant sample size")
                cases.setdefault(r["gene"],[]).append({k:r[k] for k in ["id","anno","beta","se","maf"]})
        for rec in result["studies"]:
            gene=rec["gene"];rows=cases.get(gene,[])
            assert len(rows)==rec["variants"]
            inputs=a.study/"inputs"/trait/gene
            if len(rows)<3:
                assert not inputs.exists()
                continue
            with (inputs/"sumstats.tsv").open() as infile:assert list(csv.DictReader(infile,delimiter="\t"))==rows
            ids=[r["id"] for r in rows]
            with (inputs/"ld.tsv").open() as matrix:
                rdr=csv.reader(matrix,delimiter="\t");assert next(rdr)==["id",*ids]
                assert list(rdr)==[[key,*[str(int(i==j)) for j in range(len(ids))]] for i,key in enumerate(ids)]
        records.append({"trait":trait,"upstream_summary":url+".txt.gz","metadata":url+".metadata.txt",
            "complete_source_bytes":result["bytes"],"complete_source_sha256":result["checksum"],
            "complete_source_rows":result["filter_counts"]["GWAS_rows"],"selected_allele_gene_rows":sum(map(len,cases.values())),"source_sample_size":n})
    out={"source_paper":"10.1126/science.adj1182","study_source_accession_as_printed":"phs001672.v11.p1",
        "public_verma_release_accession":"phs002453","population":"MVP European (GIA)","sources":records,
        "regional_input_verification":"PASS: all accepted allele records reproduce every eligible input row and identity LD cell.",
        "sources_of_reference":{"journal_pdf":PMC+"PMC12808971.1.pdf","supplement":PMC+"mmc1.pdf","gencode":"https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV35.txt.gz",
        "gnomAD_genomes":"https://storage.googleapis.com/gcp-public-data--gnomad/release/3.1.2/vcf/genomes/","MVP_public_documentation":"https://ftp.ncbi.nlm.nih.gov/dbgap/studies/phs002453/analyses/README_MVP_gwPheWAS_20240719.docx"}}
    a.out.write_text(json.dumps(out,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["study","metadata","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
