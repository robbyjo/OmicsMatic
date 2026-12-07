"""Prepare a public-data sensitivity analysis of the Armenian paper's ancient-only Table S14."""
import argparse
import csv
import gzip
from collections import Counter, defaultdict
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from openpyxl import load_workbook


def rows(path, sheet):
    book=load_workbook(path,read_only=True,data_only=True)
    try:
        return list(book[sheet].values)
    finally:
        book.close()


def genotypes(refs, out, marker_set):
    popinfo=rows(refs/"P180-mmc3.xlsx","Ancient_data")
    calls=[r for r in rows(refs/"P180-mmc15.xlsx","Sheet1")[2:] if isinstance(r[4],(int,float))]
    declared={p for r in calls for p in r[:3]}
    lookup=defaultdict(list)
    aadr=refs/"aadr"
    for fam in sorted(aadr.glob("AADR_v62_1240K_*.fam")):
        for i,line in enumerate(fam.read_text().splitlines()):
            population,identifier,*_=line.split()
            lookup[identifier.split(".")[0]].append((fam.stem,i,identifier,population))
    panels=defaultdict(list)
    missing=defaultdict(list)
    seen=set()
    for row in popinfo[2:]:
        donor,group=row[:2]
        if group not in declared or row[10]!="Y":
            continue
        if donor in seen: raise ValueError("Repeated published sample")
        seen.add(donor)
        matches=lookup[str(donor)]
        if not matches and str(donor)=="I0231_published":
            matches=lookup["I0231"]
        if len(matches)>1:
            matches=[m for m in matches if m[2].endswith(".AG")]
        if len(matches)==1:
            panels[group].append(matches[0])
        else:
            missing[group].append(str(donor))
    three=["S_Mbuti-1","S_Mbuti-2","S_Mbuti-3"]
    panels["Mbuti"]=[m for k in three for m in lookup[k] if m[2].endswith(".DG")]
    if len(panels["Mbuti"])!=3:raise ValueError("Expected the three Mallick SGDP Mbuti comparators")
    complete={g for g in panels if panels[g] and not missing[g]}
    eligible=[r for r in calls if all(g in complete for g in r[:4])
              and all(isinstance(n,(int,float)) and len(panels[g])==n for g,n in zip(r[:3],r[9:12]))]
    if not eligible:raise ValueError("No fully named quartets with published sample sizes")
    use={g for r in eligible for g in r[:4]}
    # Preserve grouping by source file so the streamed BED extraction stays efficient.
    samples=sorted((prefix,i,ident,g) for g in use for prefix,i,ident,_ in panels[g])
    out.mkdir(parents=True,exist_ok=True)
    with (out/"input.ind").open("w") as f:
        for _,_,ident,g in samples:
            f.write(f"{ident} U {g}\n")
    (out/"quartets.txt").write_text("".join(" ".join(r[:4])+"\n" for r in eligible))
    source_map=aadr/"AADR_v62_1240K_Modern.bim"
    # Match the public WGS deposition by REF/ALT alleles and hg19 position, with the same transversion filter as S14.
    autosomes={str(k) for k in range(1,23)}
    site_set=set()
    with gzip.open(refs/"36_Armenian_1000_biallelic.vcf.gz","rt") as f:
        for line in f:
            if line.startswith("#"):continue
            chrom,pos,_,ref,alt=line.split("\t",5)[:5]
            if chrom not in autosomes or len(ref)!=1 or len(alt)!=1:continue
            pair="".join(sorted([ref,alt]))
            if pair in ("AC","AT","CG","GT"):site_set.add((chrom,int(pos),pair))
    by_file=defaultdict(list)
    for j,(prefix,i,_,_) in enumerate(samples):
        by_file[prefix].append((i,j))
    beds={}
    for prefix in by_file:
        if (aadr/(prefix+".bim")).read_bytes()!=source_map.read_bytes():raise ValueError("Different source SNP maps")
        count=len((aadr/(prefix+".fam")).read_text().splitlines())
        path=aadr/(prefix+".bed")
        with path.open("rb") as f:
            if f.read(3)!=b"\x6c\x1b\x01":raise ValueError("SNP-major PLINK BED required")
        beds[prefix]=np.memmap(path,dtype="uint8",offset=3,mode="r").reshape((-1,(count+3)//4))
    used=[]
    with source_map.open() as f,(out/"input.snp").open("w") as target:
        for i,line in enumerate(f):
            chrom,rs,cm,pos,a,b=line.split()
            pair="".join(sorted([a,b]))
            on_map=(chrom,int(pos),pair) in site_set if marker_set=="deposited-vcf" else chrom in autosomes and pair in ("AC","AT","CG","GT")
            if on_map:
                target.write(f"{rs} {chrom} {float(cm)/100:.10g} {pos} {a} {b}\n")
                used.append(i)
    if len(set(used))!=len(used):raise ValueError("Repeated marker row")
    # EIGENSTRAT ASCII encodes copies of the first allele. PLINK's little-endian 01 code is missing.
    codes=np.array([ord('2'),ord('9'),ord('1'),ord('0')],dtype="uint8")
    with (out/"input.geno").open("wb") as target:
        for i in range(0,len(used),2048):
            ix=np.array(used[i:i+2048])
            matrix=np.empty((len(ix),len(samples)+1),dtype="uint8")
            matrix[:,-1]=10
            for prefix,pairs in by_file.items():
                cols,j=map(np.array,zip(*pairs))
                bytes_=beds[prefix][ix[:,None],(cols//4)[None,:]]
                matrix[:,j]=codes[(bytes_>>(2*(cols%4)[None,:]))&3]
            target.write(matrix.tobytes())
    meta=dict(marker_set=marker_set,published_quartets=len(calls), named_quartets_with_all_published_group_sizes=len(eligible),
              genotyped_individuals=len(samples), fitted_populations=len(use), release="AADR v62.0 Poseidon archive",
              vcf_autosomal_transversion_keys=len(site_set), annotated_markers=len(used),
              missing_or_ambiguous_member_counts={g:len(k) for g,k in missing.items() if k},
              groups_without_matching_literal_name=sorted(declared-set(panels)),
              outgroup="Three Mallick et al. SGDP Mbuti genomes. The article reports three Mbuti genotypes on the wider panel but does not identify the individuals.",
              preparation="Ancient Table S2 IDs with Dstat_1053K=Y, exact public sample names plus the published I0231 suffix. Among alternative sequence treatments select capture-labelled AG. Retain a quartet only when membership and all three published group sizes match.")
    (out/"preparation.json").write_text(json.dumps(meta,indent=2)+"\n")
    print(json.dumps(meta))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--refs",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--marker-set",choices=("deposited-vcf","aadr-transversions"),default="deposited-vcf")
    a=p.parse_args();genotypes(a.refs,a.out,a.marker_set)
