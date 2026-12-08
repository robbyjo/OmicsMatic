"""Run full measured, corrected-label SIRV alignments against annotation with 26 withheld isoforms."""
import argparse
import concurrent.futures
import os
from pathlib import Path
import subprocess


def run(root,executable):
    original=root/"direct";original.mkdir(exist_ok=True)
    def one(job):
        chemistry,annot=job
        label=chemistry+"-"+annot
        suffix={"R9":"R9.4.Q12","R10":"R10.4"}[chemistry]
        bam=root/"refs"/("Lexogen.SIRVs.Set4.ONT_cDNA."+suffix+".sorted.bam")
        target=original/label
        if target.exists():raise FileExistsError(target)
        study=root/"data/primary"
        home=root/"runtime-home"/label;home.mkdir(parents=True,exist_ok=True)
        args=[str(executable),"--reference",str(study/"SIRV_isoforms_multi-fasta_200709a.fasta"),
              "--genedb",str(study/("SIRV_isoforms_multi-fasta-annotation."+annot+".gtf")),
              "--bam",str(bam),"--data_type","nanopore","--prefix","SIRV","--threads","2","--output",str(target)]
        with (original/(label+".log")).open("wb") as log:
            subprocess.run(args,env=dict(os.environ,HOME=str(home)),stdout=log,stderr=subprocess.STDOUT,check=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        list(pool.map(one,[(c,a) for c in ["R10","R9"] for a in ["reduced","expressed"]]))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("stage",type=Path);ap.add_argument("executable",type=Path)
    args=ap.parse_args();run(args.stage.resolve(),args.executable.resolve())
