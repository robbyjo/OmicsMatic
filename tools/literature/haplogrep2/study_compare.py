"""Compare original and packaged HaploGrep with literal author calls on public human mitogenomes."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

import openpyxl
import xlrd

PATCHES = ("2.1.16", "2.1.25", "2.4.0")
# Published S1 uses one historical C number twice. These four matches use
# site and excavation number as independent evidence before examining labels.
CROSSWALK = {
    "Shimao_DM_K6_8": ("C316", "C316", "Shimao_Dongmen", "K6–8", "K6-8"),
    "Shimao_HYW_T1M2a": ("C316", "C316-HYW", "Shimao_Houyangwan", "T1–M2", "T1-M2"),
    "XH_M1b": ("C355", "C355–2", "Xinhua", "99SX, M1", "99SX, M1"),
    "XH_M58b": ("C355", "C355-1", "Xinhua", "99SX, M58", "99SX, M58"),
}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def workbook(path, sheet):
    book=openpyxl.load_workbook(path,read_only=True,data_only=True)
    try:
        return list(book[sheet].values)
    finally:
        book.close()


def recover_ids(root, records):
    current=workbook(root/"P071.xlsx","S1.Sample info.")
    if [current[1][i] for i in (0,2,22,24,27)] != ["Sample ID","label_kinship","Site","Archaeological ID2","Haplogroup_mtDNA"]:
        raise ValueError("P071 workbook schema changed")
    rows=current[2:209]
    by_id={row[0]:row for row in rows}
    by_alias={row[2]:row for row in rows}
    if len(by_id)!=207 or len(by_alias)!=207 or any(not r[0] or not r[2] for r in rows):
        raise ValueError("Missing or repeated P071 sample keys")
    older=xlrd.open_workbook(str(root/"DataSheet2.xls")).sheet_by_name("TableS1 Ancient Shimao")
    if [older.cell_value(1,i) for i in (0,1,4,11)]!=["Individual ID","C number","Archaeological Number","Haplotype"]:
        raise ValueError("Prior author crosswalk schema changed")
    previous={}
    for i in range(2,174):
        isolate,cid,archaeology,label=[str(older.cell_value(i,k)).strip() for k in (0,1,4,11)]
        isolate=re.sub(r" \((?:high conta|kinship with [^()]*)\)$","",isolate)
        if isolate in previous: raise ValueError("Duplicate GWH isolate")
        previous[isolate]=(cid,archaeology,label)
    mapping,old_calls,methods={}, {}, Counter()
    for record in records:
        key, alias=record["accession"],record["isolate"]
        if record["source"]=="GenBase":
            row=by_alias[alias]
            method="current GenBase isolate to P071 kinship label"
        else:
            cid,archaeology,old_label=previous[alias]
            old_calls[key]=old_label
            if cid=="C4694":
                # Two study rows describe the same M27 tomb owner. The older accession
                # cannot identify which 2025 specimen supplied it.
                if alias!="Shimao_HJGD_M27O" or not all("M27" in by_id[k][24] for k in ("C4694–1","C4694-2")):
                    raise ValueError("Unrecognized historical split")
                methods["ambiguous historical accession"]+=1
                continue
            if alias in CROSSWALK:
                expected_cid,study_id,site,new_arch,old_arch=CROSSWALK[alias]
                row=by_id[study_id]
                if cid!=expected_cid or row[22]!=site or new_arch not in row[24] or archaeology!=old_arch:
                    raise ValueError("Inconsistent excavation crosswalk for "+alias)
                method="C number and independent excavation identifiers"
            else:
                row=by_id[cid]
                method="historical C number to P071 sample ID"
        methods[method]+=1
        mapping[key]=(row[0],str(row[27]).strip(),record["source"])
    if len({v[0] for v in mapping.values()})!=len(mapping) or len(old_calls)!=172:
        raise ValueError("Duplicate or incomplete crosswalk")
    unmatched=sorted(set(by_id)-{v[0] for v in mapping.values()})
    return mapping,old_calls,dict(methods),unmatched,rows


def execute(jar, engine, version, fasta, work):
    work.mkdir()
    direct=work/"original.tsv"
    base=["java","-Xmx2g","-jar",str(engine)]+(["classify"] if version=="2.4.0" else [])
    with (work/"direct.log").open("wb") as log:
        subprocess.run(base+["--in",str(fasta),"--format","fasta","--phylotree","17","--out",str(direct)],
                       stdout=log,stderr=subprocess.STDOUT,check=True,cwd=work)
    result=work/"package"
    with (work/"package.log").open("wb") as log:
        subprocess.run(["java","-Xmx2g","-jar",str(jar),"haplogrep","classify-original","--input",str(fasta),
                        "--format","fasta","--phylotree","17","--release",version,"--haplogrep-jar",str(engine),
                        "--out",str(result)],stdout=log,stderr=subprocess.STDOUT,check=True,cwd=work)
    report=result/"classifications.tsv"
    if report.read_bytes()!=direct.read_bytes():
        raise ValueError("Direct and packaged reports differ for "+str(work))
    with report.open(encoding="utf8",newline="") as f: rows=list(csv.DictReader(f,delimiter="\t"))
    if not rows or len({v["SampleID"] for v in rows})!=len(rows):
        raise ValueError("Incomplete or duplicate classifications")
    return {r["SampleID"]:r["Haplogroup"] for r in rows},dict(
        reference_tree="17",release=version,upstream_jar_sha256=sha(engine),input_sha256=sha(fasta),
        report_sha256=sha(report),direct_and_packaged_byte_identical=True,classification_rows=len(rows))


def agreement(pairs):
    pairs=list(pairs)
    errors=Counter((old,new) for old,new in pairs if old!=new)
    return dict(compared=len(pairs),exact=sum(old==new for old,new in pairs),different=sum(errors.values()),
                discordant_label_pairs=[dict(published=a,reclassified=b,n=n) for (a,b),n in sorted(errors.items())])


def compare(root,jar,engines,out):
    root,jar,engines,out=[p.resolve() for p in (root,jar,engines,out)]
    out.mkdir()
    sources=json.loads((root/"recovered/records.json").read_bytes())
    source_by_acc={r["accession"]:r for r in sources}
    mapping,old_calls,methods,unmatched,rows=recover_ids(root,sources)
    known=lambda x:x not in ("","–","-","None")
    china=dict(study_rows=len(rows),study_rows_with_reported_call=sum(known(str(r[27]).strip()) for r in rows),
               accessions=len(sources),unambiguous_matches=len(mapping),join_counts=methods,
               unmatched_current_rows=len(unmatched),
               linked_rows_with_missing_author_call=sum(not known(v[1]) for v in mapping.values()),comparisons={})
    for version in PATCHES:
        calls,check=execute(jar,engines/version/"haplogrep.jar",version,root/"recovered/assemblies.fasta",out/("P071-"+version))
        if calls.keys()!=source_by_acc.keys():raise ValueError("The Shimao accession sets differ")
        check["study"]=agreement((v[1],calls[k]) for k,v in mapping.items() if known(v[1]))
        check["by_archive"]={name:agreement((v[1],calls[k]) for k,v in mapping.items() if v[2]==name and known(v[1]))
                             for name in ("GenBase","GWH")}
        check["Xue_2022_source_table"]=agreement((v,calls[k]) for k,v in old_calls.items())
        china["comparisons"][version]=check
    south=workbook(root/"P045.xlsx","Supplementary Data File 1")
    if [south[0][i] for i in (0,1,20)]!=["Sample ID","Lab ID","Mitochondria haplogroup"]:
        raise ValueError("P045 workbook schema changed")
    original={r[1]:str(r[20]).strip() for r in south[2:30]}
    ena=json.loads((root/"p045-recovered/recover.json").read_bytes())
    public={r["lab_id"] for r in ena["records"]}
    africa=dict(study_rows=len(original),study_labels_starting_L0d=sum(v.startswith("L0d") for v in original.values()),
                public_indexed_bams=len(public),comparisons={})
    for profile,(mq,bq,depth) in ena["profiles"].items():
        calls,check=execute(jar,engines/"2.1.16"/"haplogrep.jar","2.1.16",root/("p045-recovered/"+profile+".fasta"),out/("P045-"+profile))
        if calls.keys()!=public or not public<=original.keys(): raise ValueError("P045 deposited and reported IDs differ")
        check.update(mapping_quality=mq,base_quality=bq,depth=depth,agreement=agreement((original[k],calls[k]) for k in calls))
        africa["comparisons"][profile]=check
    return dict(status="PASS",producer_sha256=sha(jar),P045=africa,P071=china)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("root","jar","engines","work","report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    result=compare(a.root,a.jar,a.engines,a.work)
    a.report.write_bytes((json.dumps(result,indent=2)+"\n").encode())
    for patch,x in result["P071"]["comparisons"].items():print("P071",patch,x["study"]["exact"],x["study"]["compared"])
    for name,x in result["P045"]["comparisons"].items():print("P045",name,x["agreement"]["exact"],x["agreement"]["compared"])
