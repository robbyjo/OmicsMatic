"""Rebuild the ten Shimao graph populations in a private PLINK panel."""
import argparse
from collections import Counter
from contextlib import ExitStack
import hashlib
import json
from pathlib import Path

import numpy as np
import openpyxl

STUDY = {"Shimao_HJGD1":"Shimao_4k", "Xinhua_o":"Shimao_4k_o",
         "Wuzhuangguoliang":"preShimao_5k", "Wuzhuangguoliang_o1":"preShimao_5k_o"}
EXPECTED = {"Shimao_4k":24,"Shimao_4k_o":1,"preShimao_5k":9,"preShimao_5k_o":2,
            "Mbuti":14,"Ust-Ishim":1,"Tianyuan":1,"sEastAsia_EN":2,"YR_MN":7,"Yumin":1}
SAMPLES = {"UstIshim.DG":"Ust-Ishim","Tianyuan.AG.BY.AA":"Tianyuan",
           "Qihe2_d.AG":"sEastAsia_EN","LD2.AG":"sEastAsia_EN","Yumin.AG":"Yumin"}
LABELS = {"China_YR_MN.SG":"YR_MN","Mbuti.DG":"Mbuti"}
SNP_COUNT = 1233013
PDF_SHA = "6ccbae504a63eee17c5a305f40951484f04fcd2ea548abf801dc1a9d7d3c94bf"
XLS_SHA = "f5914343662b0ff7b17605b3c3deb64f26072c45f0cfe8cb7b0abeb423c0fc37"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def prepare(omix, workbook, aadr, dest):
    if sha(workbook)!=XLS_SHA:
        raise ValueError("Unexpected Shimao supplementary workbook")
    individuals = [r.split() for r in (omix/"OMIX007494-05.ind").read_text().splitlines() if r.strip()]
    w=openpyxl.load_workbook(workbook,read_only=True,data_only=True)
    meta={r[2]:r[3] for r in list(w["S1.Sample info."].values)[2:] if r[2] and r[3]}
    w.close()
    if len(individuals)!=207 or set(meta)!={r[0] for r in individuals}:
        raise ValueError("Unexpected Table S1 and original study sample correspondence")
    selected=[(i,(STUDY[meta[r[0]]],r[0],"0","0",{"M":"1","F":"2"}.get(r[1],"0"),"-9"))
              for i,r in enumerate(individuals) if meta[r[0]] in STUDY]
    study_idx=[i for i,_ in selected]
    fam=[r for _,r in selected]
    reference_arrays=[]
    maps=[]
    for name in ["BeyondAncient","Modern"]:
        prefix=aadr/("AADR_v62_1240K_"+name)
        all_ref=[r.split() for r in prefix.with_suffix(".fam").read_text().splitlines()]
        idx=[]
        for i,r in enumerate(all_ref):
            pop=SAMPLES.get(r[1],LABELS.get(r[0]))
            if pop:
                fam.append((pop,r[1],"0","0",r[4],"-9"))
                idx.append(i)
        bed=prefix.with_suffix(".bed")
        stride=(len(all_ref)+3)//4
        with bed.open("rb") as f:
            if f.read(3)!=bytes([108,27,1]) or bed.stat().st_size!=3+SNP_COUNT*stride:
                raise ValueError(f"Invalid variant-major PLINK panel {name}")
        reference_arrays.append((np.memmap(bed,mode="r",dtype=np.uint8,offset=3,shape=(SNP_COUNT,stride)),
                                 np.asarray(idx,dtype=int)))
        maps.append(prefix.with_suffix(".bim"))
    if Counter(r[0] for r in fam)!=EXPECTED or len({r[1] for r in fam})!=len(fam):
        raise ValueError("Unexpected graph population membership")
    rawfile=omix/"OMIX007494-01.geno"
    if rawfile.stat().st_size!=SNP_COUNT*(1+len(individuals)):
        raise ValueError("Unexpected Shimao genotype width")
    raw=np.memmap(rawfile,mode="r",dtype=np.uint8,shape=(SNP_COUNT,1+len(individuals)))
    dest.mkdir(parents=True,exist_ok=False)
    (dest/"graph.fam").write_text("".join(" ".join(r)+"\n" for r in fam))
    (dest/"populations.txt").write_text("\n".join(EXPECTED)+"\n")
    (dest/"deep-unadmixed.tsv").write_text("pop\tmin\tmax\n"+"".join(f"{p}\t0\t0\n" for p in ["Mbuti","Tianyuan","sEastAsia_EN","Ust-Ishim"]))
    with ExitStack() as stack:
        bims=[stack.enter_context(p.open("rb")) for p in maps]
        snps=stack.enter_context((omix/"OMIX007494-03.snp").open("rb"))
        target_map=stack.enter_context((dest/"graph.bim").open("xb"))
        target_calls=stack.enter_context((dest/"graph.bed").open("xb"))
        target_calls.write(bytes([108,27,1]))
        for offset in range(0,SNP_COUNT,8192):
            end=min(SNP_COUNT,offset+8192)
            for _ in range(end-offset):
                line=next(bims[0])
                if next(bims[1])!=line:
                    raise ValueError("The 1240K marker maps differ")
                s=next(snps).split()
                b=line.split()
                if (s[0],s[1],s[3],s[4],s[5])!=(b[1],b[0],b[3],b[4],b[5]):
                    raise ValueError(f"Study and AADR allele/coordinate difference at {s[0]}")
                target_map.write(line)
            study=raw[offset:end,study_idx]
            if not np.isin(study,[48,49,50,57]).all() or not (raw[offset:end,-1]==10).all():
                raise ValueError("Invalid study genotype or record boundary")
            # PLINK bits 0,1,2,3 = A1/A1, missing, heterozygous, A2/A2.
            study_bits=np.full(study.shape,1,np.uint8)
            for ascii_code,plink in [(48,3),(49,2),(50,0)]:
                study_bits[study==ascii_code]=plink
            aligned=[study_bits]+[(bed[offset:end,idx//4]>>(2*(idx%4)))&3 for bed,idx in reference_arrays]
            calls=np.concatenate(aligned,axis=1).astype(np.uint8)
            pad=(-calls.shape[1])%4
            packed=np.pad(calls,((0,0),(0,pad)),constant_values=0).reshape(len(calls),-1,4)
            output=np.bitwise_or.reduce(packed << np.array([0,2,4,6],np.uint8),axis=2)
            # Independently decode each emitted two-bit call back onto the ordered source columns.
            probe=np.arange(len(fam))
            if not np.array_equal((output[:,probe//4]>>(2*(probe%4)))&3,calls):
                raise ValueError("PLINK round trip failed")
            target_calls.write(output.tobytes())
        if any(f.readline() for f in bims+[snps]):
            raise ValueError("Unexpected extra marker rows")
    result={"eligible_groups":EXPECTED,"individuals":len(fam),"variants":SNP_COUNT,"roundtrip_all_calls":True,
            "sha256":{f.name:sha(f) for f in sorted(dest.iterdir())}}
    (dest/"panel.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["omix","workbook","aadr","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    prepare(a.omix,a.workbook,a.aadr,a.out)
