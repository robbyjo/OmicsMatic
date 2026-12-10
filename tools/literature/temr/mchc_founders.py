"""Inspect selected BED genotypes and verify original PLINK 1.9 and 2 lead sets."""
import argparse
import csv
import hashlib
import json
import subprocess
from collections import Counter
from pathlib import Path

def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path)
    p.add_argument("plink19",type=Path)
    p.add_argument("out",type=Path)
    args=p.parse_args()
    root=args.stage
    args.out.mkdir()
    result={"plink19_sha256":sha(args.plink19),"controls":[]}
    for target in ("EAS","AFR","AMR"):
        panel=root/"ld"/target
        fam=panel.with_suffix(".fam").read_text().splitlines()
        founders=[i for i,v in enumerate(fam) if v.split()[2:4]==["0","0"]]
        ids=[r.split()[1] for r in panel.with_suffix(".bim").read_text().splitlines()]
        calls={}
        with panel.with_suffix(".bed").open("rb") as f:
            assert f.read(3)==bytes([108,27,1])
            for key in ids:
                b=f.read((len(fam)+3)//4)
                counts=Counter((b[i//4]>>(2*(i%4)))&3 for i in founders)
                called=len(founders)-counts[1]
                a1=2*counts[0]+counts[2]
                calls[key]=(called,counts[1],a1,2*called-a1)
            assert not f.read(1)
        for w in (10000,250):
            parent=root/f"sel-{target}-{w}"
            ref=root/f"v19-{target}"/f"p{w}"
            if not ref.with_suffix(".clumped").exists():
                ref.parent.mkdir(exist_ok=True)
                subprocess.run([str(args.plink19),"--bfile",str(panel),"--threads","2","--clump",str(root/"oracle.tsv"),
                  "--clump-snp-field","ID","--clump-field","P","--clump-p1","1","--clump-p2","1","--clump-kb",str(w),
                  "--clump-r2","0.009999999999999998","--out",str(ref)],check=True)
            fields=[s.split() for s in ref.with_suffix(".clumped").read_text().splitlines() if s.strip()]
            idx=fields[0].index("SNP");original={r[idx] for r in fields[1:]}
            leads=read(parent/"java/instruments.tsv");keys={r["snp"] for r in leads}
            stats=json.loads((parent/"comparison.json").read_bytes())
            if not keys==original:raise ValueError("PLINK 1.9 disagreement on "+str(parent))
            output=args.out/f"{target}-{w}.tsv"
            qc=args.out/f"{target}-{w}-founders.tsv"
            with output.open("x") as f,qc.open("x") as audit:
                print("snp","called","missing","a1_chromosomes","a2_chromosomes",sep="\t",file=audit)
                writer=csv.DictWriter(f,list(leads[0]),delimiter="\t",lineterminator="\n");writer.writeheader()
                for row in leads:
                    key=row["snp"];cc=calls[key]
                    print(key,*cc,sep="\t",file=audit)
                    if min(cc[2:])>0:writer.writerow(row)
            m=sum(min(calls[k][2:])==0 for k in keys)
            stats.update(plink19_leads=len(original),plink19_exact_set=True,monomorphic_or_uncalled=m,
                         no_calls=sum(calls[k][0]==0 for k in keys),reference_polymorphic=len(keys)-m,
                         independent_founder_qc_sha256=sha(qc),polymorphic_selection_sha256=sha(output))
            result["controls"].append(stats)
    (args.out/"comparison.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":main()
