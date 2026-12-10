"""Reconcile the author's GEO consensus peaks with supplemental Data S2 and enumerate released ataqv-relevant files."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import openpyxl
import pymupdf
import requests
from study_prepare import P,digest

BASE="https://pmc-oa-opendata.s3.amazonaws.com/PMC12805840.2/"


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);a=p.parse_args();r=a.root
    urls={"mmc1.pdf":BASE+"mmc1.pdf","mmc2.xlsx":BASE+"mmc2.xlsx","mmc3.xlsx":BASE+"mmc3.xlsx",
          "series":"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE296875&targ=self&form=text&view=full",
          "raw-list":"https://ftp.ncbi.nlm.nih.gov/geo/series/GSE296nnn/GSE296875/suppl/filelist.txt",
          "run-ncbi.csv":"https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX28772771",
          "sra-locate.json":"https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc=SRR33538858&accept-alternate-locations=yes"}
    sources={}
    for n,url in urls.items():
        path=r/n
        if not path.exists():
            result=requests.get(url,timeout=120);result.raise_for_status();path.write_bytes(result.content)
        sources[n]={"url":url,"sha256":digest(path),"bytes":path.stat().st_size}
    peak_by_coordinate={}
    with gzip.open(r/"public"/P,"rt") as h:
        for chrom,start,end,name,groups in csv.reader(h,delimiter="\t"):
            ident=f"{chrom}-{start}-{end}";peak_by_coordinate[ident]=(name,set(groups.split(",")))
    w=openpyxl.load_workbook(r/"mmc3.xlsx",read_only=True,data_only=True)
    it=w.active.values;next(it);next(it);header=next(it)
    total=ids=groups=unavailable=0;rows_by_id=0;same_start_plus_one=0;converted_ids=0;converted_groups=0;seen=set()
    for row in it:
        x=dict(zip(header,row))
        if not x.get("snPeak_genome_range"):continue
        total+=1
        key=x["snPeak_genome_range"]
        if key in seen:continue
        seen.add(key)
        chrom,start,end=key.rsplit("-",2)
        prev=f"{chrom}-{int(start)-1}-{end}"
        if key not in peak_by_coordinate:
            unavailable+=1
            if prev in peak_by_coordinate:
                same_start_plus_one+=1
                original,names=peak_by_coordinate[prev]
                converted_ids+=str(x["snPeakID"])==original
                converted_groups+=set(str(x["snPeak_celltypes"]).split(","))==names
            continue
        original,names=peak_by_coordinate[key]
        rows_by_id+=1;ids+=x["snPeakID"]==original;groups+=names==set(str(x["snPeak_celltypes"]).replace("; ",",").split(","))
    w.close()
    pfile=pymupdf.open(r/"mmc1.pdf");text=" ".join(pfile[2].get_text().split())
    assert "Transcription start site (TSS) enrichment scores per nucleus calculated using EnsDb.Hsapiens.v86" in text
    geo=(r/"series").read_text().splitlines()
    files=[v.split(" = ",1)[-1] for v in geo if v.startswith("!Series_supplementary_file = ")]
    raw=list(csv.DictReader((r/"raw-list").open(),delimiter="\t"));raw_names=[row["Name"] for row in raw if row["#Archive/File"]=="File"]
    sra=list(csv.DictReader((r/"run-ncbi.csv").open()))
    located=json.loads((r/"sra-locate.json").read_text())["result"][0]["files"]
    w=openpyxl.load_workbook(r/"mmc2.xlsx",read_only=True,data_only=True);sheets=w.sheetnames;w.close()
    report={"paper":"P187","source_files":sources,"GEO_series_files":files,"GEO_sample_supplement_names":raw_names,
      "selected_well":"GSM8979151 (well 1, ATAC)","well1_SRA_run_accessions":[row["Run"] for row in sra],
      "well1_selected_run_submitted_file_types":{q["name"]:q["type"] for q in located},
      "release_inventory_warning":"The inspected GEO series and public sample files provide fragments, indexes, counts, per-barcode Cell Ranger metrics, consensus peak membership and the curated Seurat object. No original grouped BAM, original pseudobulk ataqv JSON, pseudobulk TSS BED, or author command script was found.",
      "table_workbook_sheets":sheets,"figure_S2":{"page":3,"panels":"A Signac per-nucleus TSS; B fragments in prior bulk liver peaks; C corresponding fraction; D total fragments.",
          "unit":"Single nucleus aggregated by 39 donors. It does not identify the grouped ataqv outputs."},
      "GEO_consensus_vs_mmc3":{"supplement_rows_with_peaks":total,"unique_supplement_coords":len(seen),"GEO_unique_coords":len(peak_by_coordinate),
         "exact_coordinate_matches":rows_by_id,"same_name_among_exact":ids,"same_cell_type_membership_among_exact":groups,
         "no_exact_coord":unavailable,"start_minus_one_matches_among_remaining":same_start_plus_one,"same_id_after_coordinate_conversion":converted_ids,"same_cell_membership_after_coordinate_conversion":converted_groups}}
    (r/"STUDY-SOURCES.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":main()
