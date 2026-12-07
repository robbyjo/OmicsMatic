"""Run the release test's chromosome 21/22 workflow directly or through OmicsMatic."""
import argparse
from collections import defaultdict
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess

RUNTIME = Path.home() / ".local/opt/omicsmatic/gsa-mixer/2.1.1"
MAGMA = Path.home() / ".local/opt/omicsmatic/magma-celltyping/2.0.15/bin/magma"
RANGES = ["chr21:20-21MB", "chr22:19100-19900KB"]


def invoke(argv, work, label):
    command = list(map(str, argv))
    with (work/"commands.jsonl").open("a") as f:
        f.write(json.dumps(dict(stage=label, argv=command))+"\n")
    env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1",
             PYTHONDONTWRITEBYTECODE="1")
    with (work/(label+".console.log")).open("w") as f:
        subprocess.run(command, stdout=f, stderr=subprocess.STDOUT, env=env, check=True)


def magma_inputs(toy, work):
    # MAGMA's gene-loc and set-annot formats differ from GSA-MiXeR's tabular GO boundaries.
    with (toy/"go-file-baseline.csv").open() as f, (work/"genes.loc").open("w") as out:
        for row in csv.DictReader(f,delimiter="\t"):
            print(*(row[k] for k in ("GENE","CHR","FROM","TO")),sep="\t",file=out)
    members=defaultdict(list)
    with (toy/"go-file-geneset.csv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):
            if row["GO"].startswith(("GOBP_","GOCC_","GOMF_")):
                members[row["GO"]].append(row["GENE"])
    with (work/"sets.annot").open("w") as out:
        for term, genes in members.items():
            print(term,*genes,sep="\t",file=out)
    with gzip.open(toy/"trait1.sumstats.gz","rb") as inp, (work/"trait1.sumstats").open("wb") as out:
        shutil.copyfileobj(inp,out)


def run(toy, work, original, runtime, magma, jar):
    work.mkdir(parents=True,exist_ok=False)
    direct=jar is None
    py=[runtime/"bin/python",runtime/"precimed/mixer.py"]
    lib=["--lib",runtime/"lib/libbgmg.so"]
    ch=["--chr2use","21-22"]
    native=["java","-jar",jar,"gsa-mixer"] if not direct else []
    def step(cmd,name):
        invoke(cmd,work,name)
    geno=toy/"g1000_eur_hm3_chr@"
    ld=original/"toy.chr@.ld"
    bim=str(geno)+".bim"
    ann=str(geno)+".annot.gz"
    extract=original/"toy.chr@.snps"
    if direct:
        for chrom in (21,22):
            step(py+["ld","--bfile",str(geno).replace("@",str(chrom)),"--r2min","0.05","--ldscore-r2min","0.01",
                     "--ld-window-kb","10000","--out",str(ld).replace("@",str(chrom))]+lib,"ld"+str(chrom))
        step(py+["snps","--bim-file",bim,"--ld-file",ld,"--subset","20000","--seed","123","--out",extract]+ch+lib,"prune")
        pre=py+["plsa","--use-complete-tag-indices"]+lib
        bins=work/"reference.chr@.bin"
        step(pre+ch+["--bim-file",bim,"--ld-file",ld,"--savelib-file",bins,"--exclude-ranges","[]",
                     "--threads","1","--seed","123","--out",work/"reference"],"prepare")
    else:
        pre=native
        bins=work/"prepare/original/reference.chr@.bin"
        step(pre+["prepare-ld","--runtime-dir",runtime,"--bim-file",bim,"--ld-file",ld,"--exclude-ranges","[]",
                  "--threads","1","--seed","123","--out",work/"prepare"]+ch,"prepare")
    for trait in ("trait1","trait2"):
        split=work/(trait+".chr@.sumstats.gz") if direct else work/(trait+"split")/"original/trait.chr@.sumstats.gz"
        command=py+["split_sumstats"] if direct else native+["split","--runtime-dir",runtime]
        step(command+ch+["--trait1-file",toy/(trait+".sumstats.gz"),"--out",split if direct else work/(trait+"split")],trait+"split")
        common=ch+["--trait1-file",split,"--bim-file",bim,"--loadlib-file",bins,"--annot-file",ann,"--extract",extract,
                   "--threads","1","--seed","123","--hardprune-r2","1"]
        common+=(["--adam-epoch","3","3","--adam-step","0.064","0.032","--exclude-ranges",*RANGES] if direct else
                 ["--adam-epoch","3,3","--adam-step","0.064,0.032","--exclude-ranges",",".join(RANGES)])
        label=trait+"base"
        output=work/label
        command=pre+["--gsa-base"] if direct else pre+["baseline","--runtime-dir",runtime]
        step(command+common+["--go-file",toy/"go-file-baseline.csv","--out",output],label)
        if trait!="trait1":
            continue
        model=str(output)+".json" if direct else output/"original/model.json"
        for label, extras in [("full",[]),("no-se",["--se-samples","0"]),
                               ("annot",["--annot-file-test",ann])]:
            command=pre+["--gsa-full"] if direct else pre+["full","--runtime-dir",runtime]
            step(command+common+["--go-file",toy/"go-file-gene.csv","--go-file-test",toy/"go-file-geneset.csv",
                                 "--load-params-file",model,"--out",work/label]+extras,label)
    if direct:
        magma_inputs(toy,work)
        pre=work/"magma"
        step([magma,"--snp-loc",toy/"g1000_eur_hm3_chr21to22.bim","--gene-loc",work/"genes.loc",
              "--out",str(pre)+".step1","--annotate","window=10"],"magma1")
        step([magma,"--pval",work/"trait1.sumstats","snp-id=SNP","pval=P","ncol=N","--bfile",toy/"g1000_eur_hm3_chr21to22",
              "--gene-annot",str(pre)+".step1.genes.annot","--out",str(pre)+".step2"],"magma2")
        step([magma,"--gene-results",str(pre)+".step2.genes.raw","--set-annot",work/"sets.annot","--out",pre],"magma3")
    else:
        step(native+["magma","--magma",magma,"--bfile",toy/"g1000_eur_hm3_chr21to22","--gene-loc",original/"genes.loc",
                     "--set-annot",original/"sets.annot","--trait1-file",toy/"trait1.sumstats.gz","--snp-column","SNP",
                     "--out",work/"magma"],"magma")
    (work/"COMPLETE").touch()


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--toy",required=True,type=Path)
    ap.add_argument("--out",required=True,type=Path)
    ap.add_argument("--original",type=Path,help="Direct output directory for shared LD and marker controls")
    ap.add_argument("--jar",type=Path)
    ap.add_argument("--runtime",type=Path,default=RUNTIME)
    ap.add_argument("--magma",type=Path,default=MAGMA)
    a=ap.parse_args()
    run(a.toy.resolve(strict=True),a.out.absolute(),(a.original or a.out).absolute(),a.runtime.resolve(strict=True),
        a.magma.resolve(strict=True),a.jar.resolve(strict=True) if a.jar else None)
