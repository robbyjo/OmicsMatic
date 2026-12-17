"""Compare packaged inferCNV heat maps with original R calls on synthetic fitted values."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import zipfile

PINS={
    "inferCNV.R":"2b25f5fdf9665f382073255e44729ff38cca32f3862c158f91ebf58d43e475a2",
    "NextGenHeatMap.R":"61da8fbd3735aece19495858d074a918b20d4a2e17769de03bcf087b4ccc8c62",
    "inferCNV_to_NGCHM.R":"454f8bb1d0afecfb2f1477ad80064612b887007b5b8fb3011708e2884621446d",
    "ShaidyMapGen.jar":"37478f0b66ae39c3bde6c1622e3aea1aa84c4b1a9f83b714caa3b5acae5a03d8",
}
REFERENCE=r"""
library(NGCHM)
library(futile.logger)
library(RColorBrewer)
eval(parse(file="inferCNV.R")[[2]])
source("NextGenHeatMap.R")
source("inferCNV_to_NGCHM.R")
large <- commandArgs(TRUE)[1]=="large"
n <- if (large) 640L else 128L
m <- if (large) 568L else 40L
x <- outer(seq_len(n),seq_len(m),function(i,j) 1+((i*j)%%21-10)*.01)
rownames(x) <- sprintf("G%03d",seq_len(n))
colnames(x) <- sprintf("C%03d",seq_len(m))
genes <- data.frame(chr=rep(c("chr1","chr2"),each=n/2),start=seq_len(n),
                    stop=seq_len(n)+1L,row.names=rownames(x))
groups <- data.frame(D=rep(1:4,each=(m-8)/4),Dc=rep(letters[1:4],each=(m-8)/4),
                     A=rep(1:2,each=(m-8)/2),Ac=rep(letters[1:2],each=(m-8)/2),
                     row.names=colnames(x)[9:m])
write.table(groups,file="infercnv.observation_groupings.txt")
obj <- methods::new("infercnv",expr.data=x,gene_order=genes,
       reference_grouped_cell_indices=list(R1=1:4,R2=5:8),
       observation_grouped_cell_indices=list(A=9:(m/2+4),B=(m/2+5):m))
serialized <- obj
attr(attr(serialized,"class"),"package") <- "infercnv"
saveRDS(serialized,"prepared.rds")
ngchm(obj,out_dir=".",title="P225",path_to_shaidyMapGen="ShaidyMapGen.jar",
      x.range=if(large) c(.7,1.3) else NA)
"""

def sha(p):
    with p.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def map_parts(p):
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        metadata=json.loads(z.read("P225/mapConfig.json"))
        del metadata["data_configuration"]["map_information"]["attributes"]["chm.info.build.time"]
        tiles={n:hashlib.sha256(z.read(n)).hexdigest() for n in z.namelist() if n.endswith(".tile")}
        return metadata,json.loads(z.read("P225/mapData.json")),tiles

def run(args,root):
    lib=args.source/"Rlib"
    environment=dict(os.environ,R_LIBS_USER=str(lib),SHAIDYMAPGENJAVA=str(args.java),
                     SHAIDYMAPGENARGS="-Djava.awt.headless=true")
    for name,digest in PINS.items():
        assert sha(args.source/name)==digest,name
        shutil.copyfile(args.source/name,root/name)
    (root/"direct.R").write_text(REFERENCE,encoding="utf8")
    groups=root/"infercnv.observation_groupings.txt"
    def invoke(dest,obj,group_file,extra,exit_code):
        cmd=[args.java,"-jar",args.jar,"ngchm","infercnv","--object",obj,
             "--groups",group_file,"--source",args.source,"--r-library",lib,
             "--rscript",args.rscript,"--title","P225","--out",dest,*extra,
             "--no-config","--no-log"]
        proc=subprocess.run(cmd,env=environment,cwd=root,capture_output=True,timeout=600)
        message=(proc.stdout+proc.stderr).decode(errors="replace")
        assert proc.returncode==exit_code,(proc.returncode,message[-2000:])
        if exit_code:
            assert not (dest/"infercnv.ngchm").exists()
            assert ("SKIP3" if exit_code==3 else "FAIL2") in message
    invoke(root/"skip",root/"absent",groups,[],3)
    results={}
    for case,m,n in [("small",40,128),("large",568,640)]:
        subprocess.run([args.rscript,"--vanilla","direct.R",case],env=environment,
                       cwd=root,timeout=600,check=True)
        output=root/case
        invoke(output,root/"prepared.rds",groups,
               ["--low","0.7","--high","1.3"] if case=="large" else [],0)
        expected=map_parts(root/"infercnv.ngchm")
        actual=map_parts(output/"infercnv.ngchm")
        for name,a,b in zip(("configuration","labels","tiles"),actual,expected):
            assert a==b,(case,name)
        assert len(actual[2])>=(2 if case=="large" else 1)
        def records(name):
            with (output/name).open(encoding="utf8") as f:
                return list(csv.DictReader(f,delimiter="\t"))
        cells=records("display-order.tsv")
        assert [r["cell"] for r in cells]==["C%03d"%i for i in [*range(1,9),*range(m,8,-1)]]
        assert [r["annotation"] for r in cells]==["R1"]*4+["R2"]*4+["B"]*((m-8)//2)+["A"]*((m-8)//2)
        genes=records("gene-order.tsv")
        assert [r["gene"] for r in genes]==["G%03d"%i for i in range(1,n+1)]
        assert [r["chromosome"] for r in genes]==["chr1"]*(n//2)+["chr2"]*(n//2)
        results[case]=dict(cells=m,genes=n,fitted_values=m*n,matching_tiles=len(actual[2]),
                           matched_configuration=True,matched_annotations=True)
        if case=="small":
            invalid=root/"mislabeled.txt"
            invalid.write_bytes(groups.read_bytes().replace(b"C009",b"C007"))
            invoke(root/"failed",root/"prepared.rds",invalid,[],2)
    return results

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["java","jar","rscript","source","out"]:
        p.add_argument("--"+key,type=Path,required=True)
    args=p.parse_args()
    if not __debug__ or args.out.exists():
        raise ValueError("Use Python with assertions and select a new output file")
    for key,value in vars(args).items():
        setattr(args,key,value.absolute())
    with tempfile.TemporaryDirectory() as folder:
        results=run(args,Path(folder))
    with args.out.open("x",encoding="utf8") as f:
        json.dump(dict(jar_sha256=sha(args.jar),input_sha256=PINS,results=results,
                       missing_input_exit=3,misassigned_cell_exit=2),f,indent=2)
        f.write("\n")

if __name__=="__main__":
    main()
