#!/usr/bin/env python3
"""Construct LDLR RareEffect inputs from the previously verified human GEUVADIS/1000 Genomes inputs."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import tarfile

def write(path, header, rows):
    with path.open("w",newline="") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n");out.writerow(header);out.writerows(rows)

def panel(archive, label, target):
    with tarfile.open(archive) as tar:
        def table(name):
            with tar.extractfile(label+"/"+name+".tsv") as f:
                return list(csv.reader(io.TextIOWrapper(f),delimiter="\t"))
        rows=table("genotypes"); sample=table("samples"); sets=table("sets")
    sample_id=rows[0][0];variants=rows[0][1:];ids=[r[0] for r in rows[1:]]
    assert sample_id=="sample_id" and len(ids)==len(set(ids)) and ids==[r[0] for r in sample[1:]]
    ann={r[2]:r[1] for r in sets[1:] if r[1] in ("missense","synonymous")}
    assert set(ann)==set(variants)
    target.mkdir(parents=True)
    write(target/"raw.tsv",rows[0],rows[1:])
    write(target/"samples.tsv",sample[0],sample[1:])
    write(target/"annotation.tsv",["variant","annotation"],[(v,ann[v])for v in variants])
    with (target/"LDLR.group").open("w") as g:
        g.write("LDLR var "+" ".join(variants)+"\nLDLR anno "+" ".join(ann[v] for v in variants)+"\n")
    with (target/"locus.fam").open("w") as f:
        for iid in ids:print(iid,iid,"0","0","0","-9",file=f)
    genotype=[[int(float(x)) for x in r[1:]] for r in rows[1:]]
    assert all(x in (0,1,2) for r in genotype for x in r)
    with (target/"locus.bim").open("w") as bim,(target/"locus.bed").open("wb") as bed:
        bed.write(bytes([0x6c,0x1b,1]))
        for j,variant in enumerate(variants):
            chrom,pos,ref,alt=variant.split(":")
            print(chrom,variant,0,pos,alt,ref,sep="\t",file=bim)
            # PLINK hard-call 00=two A1 (ALT); 10=heterozygote; 11=two A2.
            for k in range(0,len(ids),4):
                byte=0
                for b,row in enumerate(genotype[k:k+4]):byte|={2:0,1:2,0:3}[row[j]]<<(2*b)
                bed.write(bytes([byte]))
    digests={}
    for cutoff in (3,10):
        names=[];columns=[];classes=[]
        for cl,tag in [("lof","lof"),("missense","mis"),("synonymous","syn")]:
            rare=[];ultra=[]
            for j,v in enumerate(variants):
                if ann[v]!=cl:continue
                col=[row[j] for row in genotype];mac=sum(col)
                assert mac<=len(col),"Unexpected major ALT allele in independent human window"
                if mac>=cutoff and mac/(2*len(col))<.01:
                    rare.append((v,col))
                elif 0<mac<cutoff:
                    ultra.append(col)
            for v,col in rare:
                names.append(v);columns.append(col);classes.append(cl)
            if ultra:
                names.append(tag+"_UR");columns.append([min(1,sum(vals)) for vals in zip(*ultra)]);classes.append(cl)
        sub=target/("mac"+str(cutoff));sub.mkdir()
        write(sub/"genotypes.tsv",["sample_id",*names],([iid,*vals] for iid,vals in zip(ids,zip(*columns))))
        write(sub/"variants.tsv",["variant","annotation","flipped"],zip(names,classes,["false"]*len(names)))
        digests[str(cutoff)]={"samples":len(ids),"input_variants":len(variants),"modeled_columns":names,
                              "columns":len(names),"annotations":classes,"mac":list(map(sum,columns))}
    return digests

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    args=ap.parse_args()
    data={key:panel(args.archive,key,args.out/key)for key in ["expression","binary"]}
    (args.out/"INPUTS.json").write_text(json.dumps(data,indent=2)+"\n")
    print(json.dumps(data))
if __name__=="__main__":main()
