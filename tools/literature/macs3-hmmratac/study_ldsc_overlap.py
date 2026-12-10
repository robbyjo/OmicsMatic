"""Compare the paper's S2 annotation fractions with the public 1000G EUR SNP universe."""
import argparse
from collections import defaultdict
import hashlib
import io
from itertools import zip_longest
import json
from pathlib import Path
import re
import tarfile
import urllib.request
from xml.etree import ElementTree as ET
import zipfile
import numpy as np

WORKBOOK="https://pmc-oa-opendata.s3.amazonaws.com/PMC12893915.1/41586_2025_9866_MOESM4_ESM.xlsx"
def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def universe(folder, output):
    counts={}
    with tarfile.open(folder/"1000G_Phase3_frq.tgz",mode="r|gz") as tar:
        for member in tar:
            match=re.fullmatch(r"(?:.*/)?1000G\.EUR\.QC\.(\d+)\.frq",member.name)
            if match is None:continue
            chrom=int(match[1])
            if chrom in counts or not 1<=chrom<=22:raise ValueError(member.name)
            common=[];allpos=[];boundary=0
            with (folder/f"1000G.EUR.QC.{chrom}.bim").open() as bim, tar.extractfile(member) as binary:
                frq=(line.decode("ascii") for line in binary)
                assert next(frq).split()==["CHR","SNP","A1","A2","MAF","NCHROBS"]
                for a,b in zip_longest(bim,frq):
                    if not a or not b:raise ValueError(f"Chromosome {chrom}: different frequency/position row counts")
                    c,snp,_,pos,a1,a2=a.split();fc,fs,fa1,fa2,m,n=b.split()
                    if (fc,fs)!=(c,snp) or {a1,a2}!={fa1,fa2} or int(c)!=chrom:raise ValueError("Reference BIM and FRQ identifiers or alleles differ.")
                    p=int(pos);maf=float(m)
                    if not 0<=maf<=0.5:raise ValueError("Invalid MAF")
                    allpos.append(p);boundary+=int(maf==0.05)
                    if maf>0.05:common.append(p)
            if not allpos or any(a>b for a,b in zip(allpos,allpos[1:])):raise ValueError("Reference BIM rows are empty or unsorted.")
            # Repeated positions with distinct variants count separately in S-LDSC.
            np.savez_compressed(output/f"chr{chrom}.npz",all=np.sort(np.asarray(allpos,dtype=np.int32)),common=np.sort(np.asarray(common,dtype=np.int32)))
            counts[chrom]=dict(all=len(allpos),common=len(common),at_rounded_frequency_cutoff=boundary)
    assert set(counts)==set(range(1,23))
    (output/"counts.json").write_text(json.dumps(counts,sort_keys=True,indent=2)+"\n")

def source_values():
    raw=urllib.request.urlopen(WORKBOOK,timeout=45).read()
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        ss=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("{*}si")]
        cells=[]
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//{*}sheetData/{*}row"):
            data=[]
            for c in row.findall("{*}c"):
                value=c.findtext("{*}v")
                if value is not None:data.append(ss[int(value)] if c.get("t")=="s" else value)
            if data:cells.append(data)
        indices=[cells[0].index(key) for key in ["TRAIT_ID","Cell_type","Prop._SNPs"]]
        records=defaultdict(list)
        for row_num,row in enumerate(cells[1:],2):
            trait,cell,v=[row[i] for i in indices];records[cell].append(dict(row=row_num,trait=trait,prop_snps=float(v)))
        return hashlib.sha256(raw).hexdigest(),records

def count(universe,peaks,label):
    intervals=defaultdict(list)
    with peaks.open() as f:
        for line in f:
            if not line.strip() or line.startswith(("#","track","browser")):continue
            c=line.split()
            if not re.fullmatch(r"chr(?:[1-9]|1[0-9]|2[0-2])",c[0]):continue
            a,b=int(c[1]),int(c[2])
            if a<0 or b<=a:raise ValueError("Invalid interval.")
            if label=="K562" and (len(c)!=4 or float(c[3])!=1):raise ValueError("Unexpected source K562 annotation score.")
            intervals[int(c[0][3:])].append((a,b))
    total=defaultdict(int);per_chrom={}
    for chrom in range(1,23):
        # Original bedtools -loj uses zero-width SNP intervals at BIM BP: both interval boundaries overlap.
        merged=[]
        for a,b in sorted(intervals[chrom]):
            if merged and a<=merged[-1][1]:
                merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
            else:merged.append((a,b))
        starts=np.asarray([a for a,b in merged],dtype=int);ends=np.asarray([b for a,b in merged],dtype=int)
        per_chrom[chrom]={}
        with np.load(universe/f"chr{chrom}.npz") as arrays:
            for group in ("common","all"):
                pos=arrays[group]
                included=int((np.searchsorted(pos,ends,side="right")-np.searchsorted(pos,starts,side="left")).sum())
                # Conventional 1-based base positions map to [BP-1,BP) and exclude a zero-based BED start.
                ordinary=int((np.searchsorted(pos,ends,side="right")-np.searchsorted(pos,starts,side="right")).sum())
                per_chrom[chrom][group]=dict(variants=len(pos),included=included,one_base_sensitivity=ordinary)
                total[group]+=len(pos);total[group+"_in"]+=included;total[group+"_singlebase"]+=ordinary
    assert total["common"] and total["all"]
    return dict(file=peaks.name,sha256=sha(peaks),valid_autosomal_intervals=sum(map(len,intervals.values())),counts=dict(total),per_chromosome=per_chrom,
                common_snp_fraction=total["common_in"]/total["common"],all_snp_fraction_sensitivity=total["all_in"]/total["all"],
                common_one_base_fraction_sensitivity=total["common_singlebase"]/total["common"])

if __name__=="__main__":
    p=argparse.ArgumentParser();s=p.add_subparsers(dest='command',required=True)
    a=s.add_parser('prepare');a.add_argument('--refs',type=Path,required=True);a.add_argument('--universe',type=Path,required=True)
    b=s.add_parser('compare');b.add_argument('--universe',type=Path,required=True);b.add_argument('--annotation',action='append',required=True,help="Label=BED (K562, RPE1, Jurkat, optionally a hyphenated sensitivity label)");b.add_argument('--out',type=Path,required=True)
    x=p.parse_args()
    if x.command=='prepare':
        x.universe.mkdir(exist_ok=True);universe(x.refs,x.universe)
    else:
        wb,rec=source_values();reports={}
        for spec in x.annotation:
            label,path=spec.split('=',1);base=label.split('-')[0]
            if label in reports or base not in rec:raise ValueError(label)
            report=count(x.universe,Path(path),label);source=rec[base];printed={j["prop_snps"] for j in source}
            if len(printed)!=1:raise ValueError("Study fraction varies across traits.")
            v=printed.pop()
            report.update(s2_physical_rows=source,published_fraction=v,difference=report["common_snp_fraction"]-v,
                          agreement_at_published_precision=round(report["common_snp_fraction"],3)==round(v,3))
            reports[label]=report
        x.out.write_text(json.dumps(dict(status="PASS",workbook=WORKBOOK,workbook_sha256=wb,reference_counts=json.loads((x.universe/"counts.json").read_bytes()),results=reports,
              scope="Binary membership and reported reference SNP fraction only. S-LDSC enrichment and trait heritability require separate summary statistics and fitted LD scores."),indent=2)+"\n")
