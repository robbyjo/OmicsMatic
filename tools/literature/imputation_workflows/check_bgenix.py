#!/usr/bin/env python3
"""Cross-read native and original BGENIX indexes and compare complete extracted BGEN bytes."""
import argparse
import csv
import hashlib
import io
import json
import sqlite3
import struct
import subprocess
from pathlib import Path

FIELDS = "chromosome,position,rsid,number_of_alleles,allele1,allele2,file_start_position,size_in_bytes".split(",")
ORDER = "chromosome,position,rsid,allele1,allele2,file_start_position"
OPTIONS = {"ii":("-incl-rsids","--include-rsids"),"ir":("-incl-range","--include-ranges"),
           "ei":("-excl-rsids","--exclude-rsids"),"er":("-excl-range","--exclude-ranges")}

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def call(cmd,log,product=None,expected=0):
    with log.open("wb") as err:
        if product:
            with product.open("wb") as out:
                p=subprocess.run([str(x) for x in cmd],stdout=out,stderr=err)
        else:
            p=subprocess.run([str(x) for x in cmd],stdout=err,stderr=subprocess.STDOUT)
    if p.returncode!=expected:
        raise ValueError(f"Expected exit {expected}, got {p.returncode} (see {log})")

def rows(bgi):
    with sqlite3.connect(bgi.as_uri()+"?mode=ro",uri=True) as db:
        sql="SELECT "+",".join(FIELDS)+" FROM Variant ORDER BY "+ORDER
        return db.execute(sql).fetchall()

def original_index(exe,bgen,idx,log):
    call([exe,"-g",bgen,"-index","-i",idx],log)

def sample_header(data):
    offset=4+struct.unpack_from("<I",data,0)[0]
    length,count,samples=struct.unpack_from("<III",data,4)
    return samples,data[4+length:offset],offset

def build_fixture(source,original_indices,out):
    # Create an explicitly structural control from real blocks, with duplicate IDs and shuffled coordinates.
    data=source.read_bytes()
    blocks=[]
    for src,key,chrom,pos in [(3,"repeat","2",11),(1,"ten","10",2),(2,"repeat","2",3),(3,"repeat","2",11)]:
        offset,size=original_indices[src][-2:]
        row=data[offset:offset+size]
        id_len=struct.unpack_from("<H",row)[0]
        ptr=2+id_len
        old_r=struct.unpack_from("<H",row,ptr)[0]
        chrptr=ptr+2+old_r
        old_c=struct.unpack_from("<H",row,chrptr)[0]
        end=chrptr+2+old_c+4
        rs=key.encode("utf8")
        ct=chrom.encode("utf8")
        blocks.append(row[:ptr]+struct.pack("<H",len(rs))+rs+struct.pack("<H",len(ct))+ct+
                      struct.pack("<I",pos)+row[end:])
    before=sample_header(data)[2]
    out.write_bytes(data[:8]+struct.pack("<I",len(blocks))+data[12:before]+b"".join(blocks))

def selected(row,config):
    chromosome,pos,rsid=row[:3]
    def matches(ranges):
        for region in ranges:
            c,coords=region.split(":")
            first,last=map(int,coords.split("-"))
            if chromosome==c and first<=pos<=last:
                return True
        return False
    inclusion=(not config.get("ii") and not config.get("ir")) or rsid in config.get("ii",[]) or matches(config.get("ir",[]))
    return inclusion and rsid not in config.get("ei",[]) and not matches(config.get("er",[]))

def builtin_config(fixture,names):
    if fixture:
        return {"all":{},"repeats":{"ii":["repeat"]},"union":{"ii":["repeat"],"ir":["10:2-2"]},
                "exclude":{"ei":["ten"],"er":["2:3-3"]},"empty":{"ii":["OMICS_UNMATCHED"]}}
    return {"all":{},"published":{"ii":names},"range":{"ir":["5:1285800-1286000"]},
            "union":{"ir":["5:1099667-1099667"],"ii":["rs7705526"]},
            "minus-id":{"ir":["5:1099667-1099667"],"ii":["rs7705526"],"ei":["rs4975650"]},
            "minus-range":{"ii":names,"er":["5:1285859-1285859"]},
            "exclusion-only":{"ei":["rs7705526"],"er":["5:1285800-1286000"]},"empty":{"ii":["OMICS_UNMATCHED"]}}

def check_cohort(args,bgen,dest,config):
    dest.mkdir()
    direct=dest/"original.bgi"
    original_index(args.original,bgen,direct,dest/"original-index.log")
    direct_rows=rows(direct)
    data=bgen.read_bytes()
    samples,identifiers,start=sample_header(data)
    result={"input_sha256":sha(bgen),"input_variants":len(direct_rows),"samples":samples,
            "sample_identifier_bytes":len(identifiers),"cases":{}}
    java=["java","-jar",args.jar,"bgenix"] if args.jar else []
    if java:
        native=dest/"native-index"
        call(java+["index","--input",bgen,"--out",native,"--no-config","--no-log"],dest/"native-index.log")
        other=native/"data.bgen.bgi"
        if rows(other)!=direct_rows:
            raise ValueError("Native and original index rows or file offsets differ")
        result["index_variant_rows_identical"]=True
        for src in [other,direct]:
            with sqlite3.connect(src.as_uri()+"?mode=ro",uri=True) as db:
                size,prefix=db.execute("SELECT file_size,first_1000_bytes FROM Metadata").fetchone()
                if size!=len(data) or prefix!=data[:1000]:
                    raise ValueError("Index metadata does not identify the source")
    for case,spec in config.items():
        case_dir=dest/case
        case_dir.mkdir()
        u,n=[],[]
        for k,values in spec.items():
            f=case_dir/(k+".txt")
            f.write_text("".join(x+"\n" for x in values))
            u.extend([OPTIONS[k][0],f])
            n.extend([OPTIONS[k][1],f])
        expected=[row for row in direct_rows if selected(row,spec)]
        # Use the native index when available, establishing cross-reader portability.
        read_index=other if java else direct
        direct_bgen=case_dir/"original.bgen"
        call([args.original,"-g",bgen,"-i",read_index,*u],case_dir/"original.log",direct_bgen)
        text=case_dir/"original.tsv"
        call([args.original,"-g",bgen,"-i",read_index,*u,"-list"],case_dir/"original-list.log",text)
        with text.open() as f:
            listed=list(csv.DictReader((line for line in f if not line.startswith("#")),delimiter="\t"))
        if [(k["chromosome"],int(k["position"]),k["rsid"]) for k in listed]!=[r[:3] for r in expected]:
            raise ValueError(f"Original selection differs from independent union/exclusion rules for {case}")
        packaged=direct_bgen.read_bytes()
        n_samples,ids,offset=sample_header(packaged)
        if n_samples!=samples or ids!=identifiers or struct.unpack_from("<I",packaged,8)[0]!=len(expected):
            raise ValueError("Extracted BGEN header or sample identity differs")
        if packaged[offset:]!=b"".join(data[r[-2]:r[-2]+r[-1]] for r in expected):
            raise ValueError("An original probability block changed or moved out of selected order")
        rec={"variants":len(expected),"extract_sha256":sha(direct_bgen),"sample_ids_unchanged":True,
             "original_probability_blocks_unchanged":True}
        if java:
            for op in ["list","extract"]:
                target=case_dir/op
                call(java+[op,"--input",bgen,"--index",direct,*n,"--out",target,"--no-config","--no-log"],
                     case_dir/(op+".log"))
                with (target/"variants.tsv").open() as f:
                    table=list(csv.DictReader(f,delimiter="\t"))
                parsed=[tuple(int(row[k]) if k in ["position","number_of_alleles","file_start_position","size_in_bytes"]
                              else row[k] for k in FIELDS) for row in table]
                if parsed!=expected:
                    raise ValueError("Native listing disagrees with direct selection or original offsets")
                if op=="extract" and (target/"data.bgen").read_bytes()!=packaged:
                    raise ValueError("Native extraction differs byte for byte from original BGENIX")
            rec["native_extract_byte_identical"]=True
            rec["native_list_identical"]=True
        result["cases"][case]=rec
    return result

def run(args):
    work=args.out.resolve()
    work.mkdir(parents=True,exist_ok=False)
    args.original=args.original.resolve(strict=True)
    if args.jar:
        args.jar=args.jar.resolve(strict=True)
    bgen=args.input.resolve(strict=True)
    ids=[s.strip() for s in args.rsids.read_text().splitlines() if s.strip()]
    if "rs7705526" not in ids:
        raise ValueError("Use the reported R003 study rsIDs from the preparation step")
    report={"upstream_sha256":sha(args.original),"jar_sha256":sha(args.jar) if args.jar else None}
    real=work/"measured"
    report["measured"]=check_cohort(args,bgen,real,builtin_config(False,ids))
    fixture=work/"reordered-duplicates.bgen"
    build_fixture(bgen,rows(real/"original.bgi"),fixture)
    report["structural"]=check_cohort(args,fixture,work/"control",builtin_config(True,[]))
    if args.jar:
        cmd=["java","-jar",args.jar,"bgenix"]
        stale=work/"wrong-index"
        call(cmd+["extract","--input",bgen,"--index",work/"control/original.bgi",
                  "--out",stale,"--no-config","--no-log"],work/"wrong-index.log",expected=2)
        if (stale/"data.bgen").exists():
            raise ValueError("Mismatched input/index pair published a BGEN")
        report["wrong_index_rejected_without_output"]=True
    (work/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")
    print(f'{report["measured"]["input_variants"]} markers, {report["measured"]["samples"]} samples, '
          f'{len(report["measured"]["cases"])+len(report["structural"]["cases"])} selections')

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input",type=Path,required=True,help="BGEN prepared by prepare_r003.py")
    p.add_argument("--rsids",type=Path,required=True,help="reported-rsids.txt from prepare_r003.py")
    p.add_argument("--original",type=Path,required=True,help="Original BGENIX 1.1.7 executable")
    p.add_argument("--jar",type=Path,help="OmicsMatic JAR; omit to characterize original selections alone")
    p.add_argument("--out",type=Path,required=True)
    run(p.parse_args())
