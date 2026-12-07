"""Assemble source-labeled Armenian qpAdm and qpGraph controls from public hg19 PLINK and VCF inputs."""
from collections import Counter, defaultdict
import argparse
import gzip
import json
from pathlib import Path

import numpy as np
from openpyxl import load_workbook

NAMES = {"Eastern_ArmH_LBA":"Armenia_LBA", "Anatolia_N_Western":"Anatolia_N", "Israel_N":"Levant_N",
         "Jordan_N":"Levant_N", "Italy_North_Villabruna_HG":"Villabruna_HG"}
PAIRS = {"AC","AT","CG","GT"}

def worksheet(path, name):
    book=load_workbook(str(path), read_only=True, data_only=True)
    try: return list(book[name].values)
    finally: book.close()

def references(refs):
    panels={}
    lookup=defaultdict(list)
    for fam in sorted(refs.glob("*.fam")):
        rows=[s.split()[:2] for s in fam.read_text().splitlines()]
        panels[fam.stem]=rows
        if "_1240K_" in fam.name:
            for i,(pop,ident) in enumerate(rows):
                lookup[ident.split(".")[0]].append((fam.stem,i,ident,pop))
    return panels,lookup

def choose(refs, mode):
    panels,lookup=references(refs/"aadr")
    ancient=worksheet(refs/"mmc3.xlsx","Ancient_data")
    idx=ancient[1].index("qpAdm" if mode=="adm" else "qpGraph")
    selected=[]
    for row in ancient[2:]:
        if len(row)<=idx or (row[idx]!="Y" and not (mode=="graph" and row[1]=="CHG")):continue
        ident=str(row[0]); matches=lookup[ident.split(".")[0]]
        if len(matches)>1:
            if row[9]!="capture":raise ValueError("Unresolved ancient sequencing treatment")
            matches=[i for i in matches if i[2].endswith(".AG")]
        if len(matches)!=1:raise ValueError("Missing or ambiguous source donor")
        pack,k,_,_=matches[0]
        selected.append((pack,k,NAMES.get(row[1],row[1])))
    modern=next(k for k in panels if k.endswith("1240K_Modern"))
    ho=next(k for k in panels if k.endswith("HO_Modern_not_in_1240K"))
    for k,(pop,ident) in enumerate(panels[modern]):
        if mode=="adm" and pop=="Italian_North.DG":selected.append((modern,k,"Italian_North"))
        if ident in ("S_Mbuti-1.DG","S_Mbuti-2.DG","S_Mbuti-3.DG"):selected.append((modern,k,"Mbuti_SGDP"))
    for k,(pop,_) in enumerate(panels[ho]):
        if pop=="Mbuti.HO":selected.append((ho,k,"Mbuti"))
    return sorted(selected),panels

def marker_map(path):
    with path.open() as f:return [line.split() for line in f]

def width_map(a, b):
    return "".join(sorted([a,b]))

def targets(refs, vcf):
    typed=worksheet(refs/"mmc2.xlsx","WGS")
    target={}
    region=None
    for row in typed[2:]:
        if not row or row[0] is None:continue
        if row[0] in ("Western Armenians","Central Armenians","Eastern Armenians"):
            region=row[0].split()[0];continue
        if len(row)>2 and row[1] and region:
            target[row[0]]=(region,row[1]=="Sasun")
    with gzip.open(str(vcf),"rt") as f:
        for line in f:
            if line.startswith("#CHROM"):
                ids=line.rstrip().split("\t")[9:];break
    if len(ids)!=36 or set(ids)!=set(target):raise ValueError("VCF and Table S1 did not join exactly")
    return [target[s] for s in ids]

def load_target_markers(vcf, candidates):
    calls={}
    with gzip.open(str(vcf),"rt") as f:
        for row in f:
            if row.startswith("#"):continue
            chrom,pos,rs,ref,alt,tail=row.split("\t",5)
            if len(ref)!=1 or len(alt)!=1 or width_map(ref,alt) not in PAIRS:continue
            key=(chrom,pos,width_map(ref,alt))
            if key not in candidates:continue
            fmt=tail.rstrip().split("\t",3)[3].split("\t")
            if len(fmt)!=37 or fmt[0].split(":")[0]!="GT":raise ValueError("Unexpected FORMAT")
            if key in calls:raise ValueError("Duplicate matched VCF locus")
            def dosage(cell):
                g=cell.split(":",1)[0].replace("|","/").split("/")
                return 9 if "." in g else g.count("1")
            calls[key]=(alt,np.array([dosage(s) for s in fmt[1:]],dtype="uint8"))
    return calls

def main(refs,vcf,out):
    out.mkdir(parents=True,exist_ok=True)
    regions=targets(refs,vcf); base=refs/"aadr"
    primary=marker_map(base/"AADR_v62_1240K_Modern.bim")
    wanted={(c,pos,width_map(a,b)) for c,rs,cm,pos,a,b in primary if c in set(map(str,range(1,23))) and width_map(a,b) in PAIRS}
    target_calls=load_target_markers(vcf,wanted)
    kept=[];seen=set()
    for ix,(c,rs,cm,pos,a,b) in enumerate(primary):
        key=(c,pos,width_map(a,b))
        if key in target_calls:
            if key in seen:raise ValueError("Duplicate matched 1240K allele-position")
            seen.add(key);kept.append((key,ix))
    all_markers=sorted(kept,key=lambda v:(int(v[0][0]),int(v[0][1])))
    ho_map=marker_map(next(base.glob("*HO_Modern*.bim")))
    ho_lookup={}
    for i,(chrom,rs,cm,pos,a,b) in enumerate(ho_map):
        key=(chrom,pos,width_map(a,b))
        if key in seen:
            if key in ho_lookup:raise ValueError("Repeated HO allele-position")
            ho_lookup[key]=(i,a)
    selected_markers=[(key,i) for key,i in all_markers if key in ho_lookup]
    raw_target=np.vstack([n if alt==primary[i][4] else np.where(n==9,9,2-n) for key,i in all_markers for alt,n in [target_calls[key]]]).astype("uint8")
    if len(raw_target)!=len(all_markers):raise ValueError("Incorrect target dimensions")
    full_subset={k:j for j,(k,i) in enumerate(all_markers)}
    summary={}
    for mode in ("adm","graph"):
        selection,panels=choose(refs,mode)
        for source,rows in (("HO",selected_markers),("SGDP",all_markers)):
            relevant=[v for v in selection if v[2]!=("Mbuti_SGDP" if source=="HO" else "Mbuti")]
            labels=[v[2].replace("Mbuti_SGDP","Mbuti") for v in relevant]+["Armenian"]*len(regions)
            decoded=np.empty((len(rows),len(labels)),dtype="uint8");start=len(relevant)
            decoded[:,start:]=raw_target[[full_subset[k] for k,_ in rows]]
            for pack in sorted(set(g[0] for g in relevant)):
                indexes=[(j,n) for j,(g,n,_) in enumerate(relevant) if pack==g]
                col,person=map(np.array,zip(*indexes))
                bed=base/(pack+".bed");stride=(len(panels[pack])+3)//4
                with bed.open("rb") as inp:
                    if inp.read(3)!=b"\x6c\x1b\x01":raise ValueError("Expected SNP-major PLINK1 BED")
                fi=np.memmap(str(bed),dtype="uint8",offset=3,mode="r").reshape((-1,stride))
                is_ho="HO_Modern_not_in_1240K" in pack
                if not is_ho and (base/(pack+".bim")).read_bytes()!=(base/"AADR_v62_1240K_Modern.bim").read_bytes():raise ValueError("Unexpected 1240K map")
                ix=np.array([ho_lookup[k][0] if is_ho else i for k,i in rows])
                d=np.array([2,9,1,0],dtype="uint8")[(fi[ix[:,None],(person//4)[None,:]]>>(2*(person%4))[None,:])&3]
                if is_ho:
                    rev=np.array([ho_lookup[k][1]!=primary[i][4] for k,i in rows]);d[rev]=np.where(d[rev]==9,9,2-d[rev])
                decoded[:,col]=d
            groups=sorted(set(labels))
            annotations=[line for key,i in rows for line in [primary[i]]]
            # One physical BED serves multiple grouping sidecars. Keep every original genotype unmodified.
            bindir=out/(mode+"-"+source);bindir.mkdir(exist_ok=True)
            profiles={"pooled":np.ones(len(regions),dtype=bool)}
            if mode=="graph":
                profiles.update(Western=np.array([z[0]=="Western" for z in regions]),Eastern=np.array([z[0]=="Eastern" for z in regions]),
                                Central=np.array([z[0]=="Central" and not z[1] for z in regions]),Sasun=np.array([z[1] for z in regions]))
            for name,samp in profiles.items():
                dest=bindir/name;dest.mkdir(exist_ok=True)
                ix=np.array(list(range(start))+[start+j for j,yes in enumerate(samp) if yes])
                matrix=decoded[:,ix];labs=[labels[i] for i in ix]
                # Write an explicit complete-population intersection. F2 estimates use the native package's own allele-sampling corrections.
                has=np.stack([np.any(matrix[:,[i for i,l in enumerate(labs) if l==g]]!=9,axis=1) for g in groups]).all(axis=0)
                m=matrix[has];codes=np.array([3,2,0,1,1,1,1,1,1,1],dtype="uint8")[m]
                pad=(-len(ix))%4
                if pad:codes=np.pad(codes,((0,0),(0,pad)),mode="constant")
                packed=(codes[:,0::4]|codes[:,1::4]<<2|codes[:,2::4]<<4|codes[:,3::4]<<6)
                with (dest/"panel.bed").open("wb") as f:f.write(b"\x6c\x1b\x01");f.write(packed.tobytes())
                np_decode=np.array([2,9,1,0],dtype="uint8")
                if not np.array_equal(np_decode[(packed[:,(np.arange(len(ix))//4)] >> (2*(np.arange(len(ix))%4)))&3],m):raise ValueError("Packed genotypes did not roundtrip")
                (dest/"panel.fam").write_text("".join("{} sample{} 0 0 0 -9\n".format(g,j+1) for j,g in enumerate(labs)))
                with (dest/"panel.bim").open("w") as f:
                    for ann,include in zip(annotations,has):
                        if include:f.write("\t".join(ann)+"\n")
                summary[mode+"-"+source+"-"+name]=dict(groups=dict(Counter(labs)),source_marker_intersection=len(rows),complete_markers=int(has.sum()),genotypes_roundtrip=int(m.size))
    (out/"preparation.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary))

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--refs",required=True,type=Path);p.add_argument("--vcf",required=True,type=Path);p.add_argument("--out",required=True,type=Path);a=p.parse_args()
    main(a.refs,a.vcf,a.out)
