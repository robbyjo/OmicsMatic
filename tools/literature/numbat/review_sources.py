"""Restore hash-pinned figure/molecular inputs in a private analysis directory."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import urllib.request

PIN = "https://raw.githubusercontent.com/kharchenkolab/NumbatAnalysis/bf181ad60fd6e7e10e1b0cf9041ac43be9864c41/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
FILES = [
 ("method.xml",PMC+"PMC10289836.1/PMC10289836.1.xml","136a67558a63a4d0a8e29885f33bc35030b68ae527f6a088652e001259e01250"),
 ("WASHU-original.xml",PMC+"PMC8105337.1/PMC8105337.1.xml","ba0c6dcb0aadea04c9a6f3006931cdb8c4cdece86db5535acb347caaa5a050ae"),
 ("41467_2021_22804_MOESM4_ESM.xlsx",PMC+"PMC8105337.1/41467_2021_22804_MOESM4_ESM.xlsx","a19a6e65f5c0034916e490ddc388c442636c78924d98932c4d4062bcecd7d91f"),
 ("README.md",PIN+"README.md","3b12af69836edb51d9cebb81a1b431af8e19a4167becb50e174234b16f7e7968"),
 ("run_purple.sh",PIN+"scripts/run_purple.sh","b2df8730a886753dd6f0713f77c85fd35d8450159e132fcb86b383685778b703"),
 ("benchmark_bulk.ipynb",PIN+"notebooks/benchmark_bulk.ipynb","d11e67ecc0efb9cffc231c473f33fa3d54ea368ad7c53c99cf0e26f6cd9bf967"),
 ("benchmark_sc.ipynb",PIN+"notebooks/benchmark_sc.ipynb","4940c18655e4fba80217bf81fa06fa0fa11abbc7a9336cb9d87d158172855d1b"),
 ("NCI-N87.ipynb",PIN+"notebooks/NCI-N87.ipynb","b1869ed984f787cae0d2b1691ca7a4285014df0de0acf4df3db6b4eee9c01a12"),
 ("NCIN87_wgs_results_formated.csv","https://zenodo.org/records/20260649/files/NCIN87_wgs_results_formated.csv","c023cd36198a0ac406713ee28486b867382a0946bb7060e72cddc84faa572da8")]
R = '''
suppressPackageStartupMessages(library(numbat))
stopifnot(as.character(packageVersion("numbat"))=="1.4.2")
tsv <- function(x,n) write.table(x,file=file.path("work",n),sep="\\t",quote=FALSE,row.names=FALSE)
tsv(numbat::chrom_sizes_hg38,"chroms.tsv")
tsv(numbat::gaps_hg38,"gaps-release.tsv")
genes <- c("CKS1B","MYC","CCND1","CDKN2C","CD27","RB1","CAP1","CYLD","TP53","CBX7")
tsv(numbat::gtf_hg38[numbat::gtf_hg38$gene %in% genes,],"genes.tsv")
'''

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--stage",type=Path,required=True);p.add_argument("--rscript",type=Path,required=True)
    args=p.parse_args();stage=args.stage.resolve()
    for name in ("refs","work"):(stage/name).mkdir(parents=True,exist_ok=True)
    for name,url,expected in FILES:
        out=stage/"refs"/name
        if out.exists():
            assert hashlib.sha256(out.read_bytes()).hexdigest()==expected,name
        else:
            with urllib.request.urlopen(url,timeout=120) as response:b=response.read()
            assert hashlib.sha256(b).hexdigest()==expected,name
            out.write_bytes(b)
    subprocess.run([str(args.rscript),"--vanilla","-e",R],cwd=stage,check=True)
