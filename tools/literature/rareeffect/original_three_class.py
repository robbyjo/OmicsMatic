"""Prepare a controlled three-class branch test from original bundled simulated genotype calls."""
import argparse,collections,subprocess,os
from pathlib import Path

def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--flip-retained",action="store_true",help="Reorient a known retained allele rs21 for an independent full-model check");args=a.parse_args();r=args.root.resolve();s=r/"source/SAIGE-main/extdata";fix=r/"fixtures"
    b=s/"input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly"
    n=len(b.with_suffix(".fam").read_text().splitlines());width=(n+3)//4;real=[];chosen=set()
    content=b.with_suffix(".bed").read_bytes();assert content[:3]==b"\x6c\x1b\x01"
    bim=b.with_suffix(".bim").read_text().splitlines()
    for j,line in enumerate(bim):
        row=line.split();packed=content[3+j*width:3+(j+1)*width]
        calls=[(packed[i//4]>>(2*(i%4)))&3 for i in range(n)]
        if row[0]!="1" or 1 in calls:continue
        ac=sum({0:2,2:1,3:0}[v] for v in calls);mac=min(ac,2*n-ac)
        if 2<=mac<=40 and mac not in chosen:
            real.append((row[1],j,mac));chosen.add(mac)
        if len(real)>=24:break
    assert len(real)>=9
    # Preserve dosage and allele identities while reorienting the first complete BED column.
    bed=bytearray(content);idx=next(x[1] for x in real if x[0]=="rs21") if args.flip_retained else real[0][1];pos=3+idx*width;lut={0:3,1:1,2:2,3:0}
    for j in range(width):
        x=bed[pos+j];bed[pos+j]=sum(lut[(x>>(2*k))&3]<<(2*k) for k in range(4))
    cols=bim[idx].split();cols[4],cols[5]=cols[5],cols[4];bim[idx]="\t".join(cols)
    o=fix/("orientation-flip" if args.flip_retained else "orientation");o.with_suffix(".bed").write_bytes(bed);o.with_suffix(".bim").write_text("\n".join(bim)+"\n");o.with_suffix(".fam").write_bytes(b.with_suffix(".fam").read_bytes())
    path=fix/"THREE.group";path.write_text("THREE var "+" ".join(x[0] for x in real)+"\nTHREE anno "+" ".join(("lof","missense","synonymous")[i%3] for i in range(len(real)))+"\n")
    (fix/"exclude.txt").write_text(real[-1][0]+"\n")
    rs=Path.home()/".local/opt/omicsmatic/rareeffect/1.5.2/bin/Rscript"
    for t in ("binary","quantitative"):
        dest=r/"exports"/(("threeflip-" if args.flip_retained else "three-")+t);dest.mkdir(exist_ok=True)
        with (dest/"trace.log").open("w") as log:
            subprocess.run([rs,"--vanilla",r/"original_export.R",dest,s/"output"/("example_"+t+".rda"),"1",t,"THREE",path,o,"1","FALSE","FALSE"],env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1"),stdout=log,stderr=subprocess.STDOUT,check=True)
if __name__=="__main__":main()
