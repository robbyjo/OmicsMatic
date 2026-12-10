"""Audit every deposited P242 SME summary row and reconcile all reported genome-wide hits."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile

ARCHIVE_SHA="09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36"
REPORT_SHA="3c82cb529d9f9fea0004e25db34045b0fcfdda1d537b3a794c2c999435115761"
COLUMNS=["id","chromosome","position","p","pve","trait","external_data"]
NAMES={"S4_MCH":("MCH","DHS"),"S5_MCHC":("MCHC","DHS"),"S6_MCV":("MCV","DHS"),"S7_HCT":("HCT","DHS"),
       "S8_HEIGHT":("HEIGHT","GWAS"),"S09_MCH":("MCH","GWAS"),"S10_URATE":("URATE","GWAS"),"S11_VITD":("VITD","GWAS")}
MASK={"DHS":"Erythroid Differentiation DHS Mask","GWAS":"GWAS Variants"}

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,required=True)
    p.add_argument("--reported",type=Path,required=True,help="Previously verified author Tables 2/S3/S12 receipt")
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    if digest(a.archive)!=ARCHIVE_SHA or digest(a.reported)!=REPORT_SHA:
        raise ValueError("The archived SME release or original printed table receipt differs")
    auth=json.loads(a.reported.read_bytes())["rows"]
    target={(r["trait"].upper(),"DHS" if r["source_table"]=="Table 2" else "GWAS",r["snp"]):r for r in auth}
    states={};records={};hits={};file_order=list(NAMES)
    with zipfile.ZipFile(a.archive) as z:
        files={Path(n).stem.removeprefix("table_"):n for n in z.namelist() if n.endswith(".csv")}
        if set(files)!=set(NAMES):
            raise ValueError("Inspect changed released summary inventory")
        for idx,key in enumerate(file_order):
            trait,mask=NAMES[key];flag=1<<idx
            raw=z.read(files[key]);rawsha=hashlib.sha256(raw).hexdigest()
            result=csv.DictReader(io.TextIOWrapper(io.BytesIO(raw),encoding="utf8"))
            if result.fieldnames!=COLUMNS:
                raise ValueError("Unexpected release schema")
            counts=Counter();chrom_counts=Counter();minp=1.;maxp=0.;minpve=math.inf;maxpve=-math.inf
            first=None;last=None;previous=None;hit_records=[]
            for row in result:
                rs=row["id"];chrom=int(row["chromosome"]);bp=int(row["position"]);coord=(chrom,bp)
                if not rs or not 1<=chrom<=22 or bp<=0 or (row["trait"],row["external_data"])!=(trait,MASK[mask]):
                    raise ValueError("Invalid variant, location or study label in "+key)
                counts["rows"]+=1;chrom_counts[chrom]+=1
                first=first if first is not None else rs;last=rs
                if previous is not None and coord<previous:counts["out_of_coordinate_order"]+=1
                previous=coord
                if rs not in states:states[rs]=[chrom,bp,0]
                info=states[rs]
                if info[:2]!=[chrom,bp]:raise ValueError("Cross-file location conflict for "+rs)
                if info[2]&flag:raise ValueError("Duplicate variant ID in "+key+": "+rs)
                info[2]|=flag
                pv=float(row["p"]) if row["p"]!="NA" else math.nan
                pve=float(row["pve"]) if row["pve"]!="NA" else math.nan
                if math.isfinite(pv):
                    if not 0<=pv<=1:raise ValueError("Invalid P value for "+rs)
                    counts["finite_p"]+=1;counts["p_equal_zero"]+=pv==0;counts["p_equal_one"]+=pv==1
                    minp=min(minp,pv);maxp=max(maxp,pv)
                else:counts["missing_p"]+=1
                if math.isfinite(pve):
                    counts["finite_pve"]+=1;counts["negative_pve"]+=pve<0;minpve=min(minpve,pve);maxpve=max(maxpve,pve)
                else:counts["missing_pve"]+=1
                if pv<5e-8:
                    record=dict(snp=rs,chromosome=chrom,position=bp,p=row["p"],pve=row["pve"])
                    hit_records.append(record);hits[trait,mask,rs]=record
            records[key]=dict(trait=trait,annotation=mask,file=files[key],sha256=rawsha,bytes=len(raw),counts=dict(counts),
                              chromosome_rows=dict(chrom_counts),first_id=first,last_id=last,p_range=[minp,maxp],
                              pve_range=[minpve,maxpve],genomewide_hits=hit_records)
    if set(hits)!=set(target):
        raise ValueError("All reported genome-wide hit identities must be reconciled: "+str(sorted(set(hits)^set(target))))
    for k,r in target.items():
        seen=hits[k]
        if r["coordinates"]!=str(seen["chromosome"])+":"+str(seen["position"]) or Decimal(seen["p"])!=Decimal(r["released_SME_p"]):
            raise ValueError("Author/release hit identity or full-precision statistic differs")
        seen.update(printed_table=r["source_table"],printed_p=r["sme_reported"],printed_MAPIT_subsample_p=r["mapit_reported"])
    multisite=Counter((c,b) for c,b,m in states.values())
    all_count=sum(m==(1<<len(NAMES))-1 for c,b,m in states.values())
    for i,key in enumerate(file_order):
        missing=Counter(c for c,b,m in states.values() if not m&(1<<i))
        records[key]["omitted_from_union_by_chromosome"]=dict(sorted(missing.items()))
        records[key]["missing_union_ids"]=sum(missing.values())
    receipt=dict(status="PASS",study="P242",archive_sha256=ARCHIVE_SHA,reported_evidence_sha256=REPORT_SHA,summary_file_count=len(records),
                 rows_scanned=sum(x["counts"]["rows"] for x in records.values()),variant_union=len(states),
                 variants_shared_by_all_eight=all_count,unique_positions=len(multisite),positions_with_multiple_variant_ids=sum(v>1 for v in multisite.values()),
                 source_columns=COLUMNS,allele_fields_available=False,build="GRCh37/hg19, as stated in P242 Methods",
                 genomewide_threshold=5e-8,hits=len(hits),all_significant_rows_match_the_printed_trait_locus_sets=True,
                 files=records,scope="Exhaustive audit of original public aggregate estimates. Joins use ID, chromosome and position. The source CSV files contain no allele fields. These are distinct from the 10,000-person MAPIT comparator.")
    with a.out.open("x",encoding="utf8") as out:
        json.dump(receipt,out,indent=2,allow_nan=False);out.write("\n")

if __name__=="__main__":
    main()
