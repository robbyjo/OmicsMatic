"""Read the two published hg38 archives and retain source records for lead/figure verification."""
import argparse
import csv
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import tarfile

RECORD = "https://zenodo.org/records/16647432"
LEADS = "SuppTable2_SkeleMuscleLeadVariants_hg38.txt"
MARGINAL = "Muscle_eQTL_MetaAnalysis_fullMarginalSumStats_hg38.tar.gz"
ISOLATED = "Muscle_eQTL_MetaAnalysis_fullAB1SumStats_hg38.tar.gz"
GENE = b"ENSG00000156463"  # Figure 2, SH3RF2.
MD5 = {MARGINAL:"1fcd7c70dfedaeb819f97f223dcf300d", ISOLATED:"700d9e64f5801f7c73f8203c451a1ac0",
       LEADS:"86cb95a7c4defbb6dad5f6f01e633f04"}


def canonical_variant(row):
    alleles=sorted([row["EA"],row["NEA"]])
    return "_".join([row["Chr"],row["Position"],*alleles])


def lead_keys(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    keys={}
    for row in rows:
        gene=row["Gene"].encode()
        variant=canonical_variant(row).encode()
        if variant in keys.setdefault(gene,set()):
            raise ValueError("Duplicate gene/lead "+str((gene,variant)))
        keys[gene].add(variant)
    return keys


def file_hashes(path):
    digests=[hashlib.md5(),hashlib.sha256()]
    with path.open("rb") as f:
        while block:=f.read(1024*1024):
            for digest in digests:
                digest.update(block)
    return [x.hexdigest() for x in digests]


def extract(archive,keys,out):
    name=archive.name
    branch="marginal" if name==MARGINAL else "isolated"
    md5,sha256=file_hashes(archive)
    if md5!=MD5[name]:raise ValueError("Unexpected published archive MD5: "+name)
    total_rows=0
    selected=0
    figure=0
    member_rows={}
    header=None
    outfiles=[out/f"{branch}-all-lead-variants.tsv.gz",out/f"{branch}-SH3RF2.tsv.gz"]
    # Each output is deterministic and preserves the exact column order, allele coding and precision of selected rows.
    with outfiles[0].open("xb") as a,outfiles[1].open("xb") as b, \
            gzip.GzipFile(filename="",mode="wb",fileobj=a,mtime=0) as lead_out, \
            gzip.GzipFile(filename="",mode="wb",fileobj=b,mtime=0) as gene_out, \
            subprocess.Popen(["gzip","-dc",str(archive)],stdout=subprocess.PIPE) as proc:
        with tarfile.open(fileobj=proc.stdout,mode="r|",bufsize=65536) as tar:
            for member in tar:
                if not member.isfile():
                    continue
                if not member.name.endswith("_hg38.txt"):
                    raise ValueError("Unexpected member "+member.name)
                payload=tar.extractfile(member)
                first=payload.readline()
                if header is None:
                    header=first
                    lead_out.write(first)
                    gene_out.write(first)
                elif first!=header:
                    raise ValueError("Inconsistent column headers: "+member.name)
                if not first.startswith(b"gene\tSNP_hg38\t"):
                    raise ValueError("Unexpected summary schema")
                n=0
                for line in payload:
                    gene,variant,_=line.split(b"\t",2)
                    if variant in keys.get(gene, ()):
                        lead_out.write(line)
                        selected+=1
                    if gene==GENE:
                        gene_out.write(line)
                        figure+=1
                    n+=1
                member_rows[member.name]=n
                total_rows+=n
        # gzip may have unread tar padding after the end-of-archive marker.
        while proc.stdout.read(1048576): pass
        if proc.wait()!=0:
            raise RuntimeError("Archive decompression failed")
    if len(member_rows)!=22 or not selected or not figure:
        raise ValueError(f"Incomplete archive: {member_rows}, {selected}, {figure}")
    return {"file":name,"bytes":archive.stat().st_size,"sha256":sha256,"zenodo_md5":md5,
            "columns":header.decode().strip().split("\t"),"member_data_rows":member_rows,"data_rows":total_rows,
            "all_lead_variant_rows":selected,"SH3RF2_rows":figure,
            "retained_sha256":{p.name:file_hashes(p)[1] for p in outfiles}}


def main(source,out):
    keys=lead_keys(source/LEADS)
    if file_hashes(source/LEADS)[0]!=MD5[LEADS]:raise ValueError("Unexpected source lead table")
    out.mkdir(exist_ok=False,parents=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        jobs=[pool.submit(extract,source/name,keys,out) for name in (MARGINAL,ISOLATED)]
        reports=[job.result() for job in jobs]
    with (out/"STUDY-EXTRACTION.json").open("x",encoding="utf-8") as f:
        json.dump({"status":"PASS","record":RECORD,"releases":reports},f,indent=2)
        f.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source_dir",type=Path)
    parser.add_argument("new_output_dir",type=Path)
    a=parser.parse_args()
    main(a.source_dir,a.new_output_dir)
