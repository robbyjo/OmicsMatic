"""Prepare three private, source-verified Shimao 1240K PLINK cohorts for READv2."""
import argparse
import collections
import hashlib
import json
from pathlib import Path

import numpy as np
import openpyxl

OMIX = Path.home() / ".local/share/omicsmatic/studies/admixtools/P071-OMIX007494"
SOURCE = {"OMIX007494-01.geno":"81aa38c4a998b184a250c67c955c558ee401bb9a04723e26a7326778f8d0f200",
          "OMIX007494-03.snp":"1189e253b82058822fddabc4966c1448dea70373a96c40106e720bedd93b55bf",
          "OMIX007494-05.ind":"068cf71c36221b5726353310f594083312da37b5b3caebbe5044f67efb701a9a"}
COHORTS = ("middle-shaanxi", "late-shaanxi", "shanxi")
MIDDLE = {"Miaoliang", "Wuzhuangguoliangliang"}
LATE = {"Muzhuzhuliang","Shengedaliang","Xinhua","Zhaishan","Shimao_Dongmen","Shimao_Huangchengtai",
        "Shimao_Hanjiagedan","Shimao_Houyangwan","Shimao_Mahuangliang"}
def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
def classify(row):
    if row[19]=="Shanxi" and row[22] in {"Taosi","Zhoujiazhuang"}:return "shanxi"
    if row[19]=="Shaanxi" and row[22] in MIDDLE:return "middle-shaanxi"
    if row[19]=="Shaanxi" and row[22] in LATE:return "late-shaanxi"
    raise ValueError("Unrecognized study site and region")
def read_book(path):
    book=openpyxl.load_workbook(path,read_only=True,data_only=True)
    a=list(book["S1.Sample info."].values);b=list(book["S3.Kin_indiv_new"].values)
    assert a[1][0:3]==("Sample ID","Sex","label_kinship") and b[1][5:12]==("Pred kin_READ","Zup","Zdown","P0_mean","1st_Type","OverlapNSNPs","KinshipCoefficient")
    return a[2:],b[2:]
def prepare(root, omix, book):
    root.mkdir(mode=0o700)
    for name,h in SOURCE.items():
        assert sha(omix/name)==h
    sample_meta,source_pairs=read_book(book)
    names=[r.split()[0] for r in (omix/"OMIX007494-05.ind").read_text().splitlines()]
    by_id={r[2]:r for r in sample_meta if r[2] in names}
    assert len(names)==len(set(names))==len(by_id)==207
    cohorts={c:[i for i,n in enumerate(names) if classify(by_id[n])==c] for c in COHORTS}
    assert sum(map(len,cohorts.values()))==207
    calls=np.memmap(omix/"OMIX007494-01.geno",mode="r",dtype=np.uint8).reshape(-1,len(names)+1)
    assert calls.shape==(1233013,208)
    sites=(omix/"OMIX007494-03.snp").open()
    chrom_count=collections.Counter()
    call_counts=collections.Counter()
    # EIGENSTRAT dosage counts the first allele. PLINK BED 00, 10, 11, 01 = A1/A1, A1/A2, A2/A2, missing.
    lut=np.full(256,255,dtype=np.uint8)
    for input_value,byte in zip(b"0129",(3,2,0,1)):lut[input_value]=byte
    outputs={}
    for group,ix in cohorts.items():
        out=root/group;out.mkdir(mode=0o700)
        with (out/"panel.fam").open("x") as fam:
            for i in ix:fam.write(f"0 {names[i]} 0 0 0 -9\n")
        bed=(out/"panel.bed").open("xb");bed.write(bytes([108,27,1]))
        outputs[group]=(bed,(out/"panel.bim").open("x"))
    n=0
    try:
        for offset in range(0,len(calls),8192):
            data=calls[offset:offset+8192]
            assert np.all(data[:,-1]==10)
            use=[];bim=[]
            for i in range(len(data)):
                marker,chrom,pos,bp,a1,a2=next(sites).split()
                chrom_count[chrom]+=1
                if 1<=int(chrom)<=22:
                    use.append(i);bim.append(f"{chrom}\t{marker}\t{pos}\t{bp}\t{a1}\t{a2}\n")
                else:
                    assert chrom in {"23","24"}
            keep=data[use,:-1];n+=len(keep)
            unique,counts=np.unique(keep,return_counts=True)
            call_counts.update({chr(int(k)):int(v) for k,v in zip(unique,counts)})
            assert np.all(lut[keep]!=255)
            for group,ix in cohorts.items():
                selected=lut[keep[:,ix]]
                pack=np.zeros((len(selected),(len(ix)+3)//4),dtype=np.uint8)
                for shift in range(4):
                    part=selected[:,shift::4]
                    pack[:,:part.shape[1]] |= part << (2*shift)
                bed,bimfile=outputs[group]
                bed.write(pack.tobytes());bimfile.writelines(bim)
        assert next(sites,None) is None
    finally:
        sites.close()
        for bed,bim in outputs.values():bed.close();bim.close()
    stats={}
    for group,ix in cohorts.items():
        stats[group]=dict(samples=len(ix),candidate_pairs=len(ix)*(len(ix)-1)//2,
                          hashes={ext:sha(root/group/("panel."+ext)) for ext in ("bed","bim","fam")})
    source_names={r[0]:r[2] for r in sample_meta if r[2] in names}
    compound={i for r in source_pairs for i in r[:2] if i not in source_names}
    assert len(compound)==1 and all(x in source_names for x in next(iter(compound)).split("/"))
    report=dict(status="PASS",genome_build="GRCh37",genotypes=SOURCE,source_workbook_sha256=sha(book),
                original_samples=207,original_markers=len(calls),autosomal_markers=n,original_chromosome_counts=chrom_count,
                autosomal_genotype_counts=call_counts,cohorts=stats,source_table_rows=len(source_pairs),
                source_rows_with_compound_sample_name=sum(any(x in compound for x in r[:2]) for r in source_pairs))
    with (root/"STUDY-PANELS.json").open("x") as output:json.dump(report,output,indent=2);output.write("\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("out",type=Path);p.add_argument("workbook",type=Path)
    p.add_argument("--omix",type=Path,default=OMIX);a=p.parse_args();prepare(a.out,a.omix,a.workbook)
