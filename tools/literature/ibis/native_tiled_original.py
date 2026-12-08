"""Run the original IBIS 1.20.9 executable on PLINK panel unions of at most 32 people."""
import argparse
from itertools import combinations_with_replacement
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

HEADER = ["chromosome","start_bp","end_bp","type","start_cm","end_cm","length_cm","markers","errors","error_density"]
FLAGS = {"min_cm":"-mL","min_markers":"-mt","error_rate":"-er","min_cm2":"-mL2","min_markers2":"-mt2","error_rate2":"-er2",
         "min_cm_hbd":"-mLH","min_markers_hbd":"-mtH","error_rate_hbd":"-erH","max_gap_cm":"-maxDist","chromosome":"-chr"}

def parser():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bfile",type=Path,required=True)
    p.add_argument("--ibis",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--tile-size",type=int,choices=range(1,17),default=16)
    for flag in ("ibd2","hbd","no-convert","family-ids"):p.add_argument("--"+flag,action="store_true")
    p.add_argument("--chromosome")
    for key in FLAGS:
        if key=="chromosome":continue
        p.add_argument("--"+key.replace("_","-"),type=int if "markers" in key else float)
    return p

def run(a,stage,warnings):
    import numpy as np
    pre=a.bfile.resolve()
    bed,bim,fam=[Path(str(pre)+ext) for ext in (".bed",".bim",".fam")]
    for path in (bed,bim,fam,a.ibis):
        if not path.is_file():raise FileNotFoundError(path.name)
    with fam.open() as f:people=[line.split() for line in f]
    if not people or any(len(row)!=6 for row in people):raise ValueError("FAM requires six fields for each sample")
    ids=[r[0]+":"+r[1] if a.family_ids else r[1] for r in people]
    if len(set(ids))!=len(ids):raise ValueError("FAM sample keys repeat. Use --family-ids for distinct family/sample keys")
    with bim.open() as f: markers=sum(1 for _ in f)
    width=(len(ids)+3)//4
    with bed.open("rb") as f:
        if f.read(3)!=bytes([108,27,1]) or bed.stat().st_size!=3+width*markers:raise ValueError("BED header or dimensions disagree with BIM/FAM")
    geno=np.memmap(bed,mode="r",dtype=np.uint8,offset=3,shape=(markers,width))
    indices={key:i for i,key in enumerate(ids)}
    groups=[list(range(i,min(len(ids),i+a.tile_size))) for i in range(0,len(ids),a.tile_size)]
    ntests=npairs=nseg=nhbd=0
    with (stage/"segments.tsv").open("w") as seg,(stage/"hbd.tsv").open("w") as single:
        seg.write("\t".join(["iid1","iid2"]+HEADER)+"\n");single.write("\t".join(["iid"]+HEADER)+"\n")
        for i,j in combinations_with_replacement(range(len(groups)),2):
            left,right=groups[i],groups[j];selected=left if i==j else left+right
            npairs+=len(left)*(len(left)-1)//2 if i==j else len(left)*len(right)
            with TemporaryDirectory(dir=stage) as tmp:
                tile=Path(tmp);inputbed=tile/"input.bed";inputfam=tile/"input.fam";output=tile/"result"
                # genotypes and their FAM keys use the same original ordering, including cohort members with no reported segments.
                inputfam.write_text("".join("0 "+ids[s]+" 0 0 "+people[s][4]+" "+people[s][5]+"\n" for s in selected))
                with inputbed.open("wb") as f:
                    f.write(bytes([108,27,1]))
                    for offset in range(0,markers,16384):
                        rows=geno[offset:offset+16384];packed=np.zeros((len(rows),(len(selected)+3)//4),dtype=np.uint8)
                        for k,s in enumerate(selected):packed[:,k//4]|=((rows[:,s//4]>>(2*(s%4)))&3)<<(2*(k%4))
                        f.write(packed.tobytes())
                args=[str(a.ibis.resolve()),str(inputbed),str(bim),str(inputfam),"-noFamID","-f",str(output)]
                for name,flag in FLAGS.items():
                    value=getattr(a,name)
                    if value is not None:args.extend([flag,str(value)])
                if a.ibd2:args.append("-2")
                if a.hbd:args.append("-hbd")
                if a.no_convert:args.append("-noConvert")
                command=subprocess.run(args,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
                if command.returncode or "v1.20.9" not in command.stdout or not output.with_suffix(".seg").is_file():
                    raise ValueError("Original IBIS 1.20.9 failed on tile "+str((i,j))+". "+command.stdout[-1500:])
                for message in command.stdout.splitlines():
                    if "warning" in message.lower() or "Morgan input detected" in message:
                        warnings.add(message.strip())
                with output.with_suffix(".seg").open() as calls:
                    for line in calls:
                        r=line.rstrip("\n").split("\t")
                        if len(r)!=12:raise ValueError("Unexpected original segment columns")
                        first,second=indices[r[0]],indices[r[1]]
                        if (i==j and first in left and second in left) or (i!=j and first in left and second in right):
                            seg.write(line);nseg+=1
                if a.hbd and i==j:
                    with output.with_suffix(".hbd").open() as calls:
                        for line in calls:
                            if len(line.rstrip("\n").split("\t"))!=11:raise ValueError("Unexpected original HBD columns")
                            single.write(line);nhbd+=1
            ntests+=1
    if not a.hbd:(stage/"hbd.tsv").unlink()
    if npairs!=len(ids)*(len(ids)-1)//2:raise RuntimeError("Incomplete pair assignment")
    return dict(samples=len(ids),markers=markers,source_calls=ntests,assigned_pairs=npairs,ibd_segments=nseg,hbd_segments=nhbd)

def main():
    a=parser().parse_args();out=a.out.resolve()
    try:out.mkdir(parents=True)
    except FileExistsError:
        print("FAIL2. Choose a fresh --out; existing results were preserved.",file=sys.stderr);return 2
    warnings=set();info={};code=0
    try:
        with TemporaryDirectory(dir=out) as temp:
            stage=Path(temp);info=run(a,stage,warnings)
            for f in stage.iterdir():f.replace(out/f.name)
    except (FileNotFoundError,ModuleNotFoundError) as err:
        code=3;warnings.add("SKIP3. "+str(err)+". Supply the matching PLINK BED/BIM/FAM, an executable IBIS 1.20.9, and Python with NumPy.")
    except (ValueError,OSError,RuntimeError) as err:
        code=2;warnings.add("FAIL2. "+str(err)+". Check input dimensions, identities and map settings, and retry in a new directory.")
    if code:
        for n in ("segments.tsv","hbd.tsv"):(out/n).unlink(missing_ok=True)
    for w in sorted(warnings):print(w,file=sys.stderr)
    (out/"WARNINGS.txt").write_text("".join(w+"\n" for w in sorted(warnings)))
    (out/"summary.json").write_text(json.dumps(dict(info,exit_code=code,tile_size=a.tile_size),indent=2)+"\n")
    return code

if __name__=="__main__":
    sys.exit(main())
