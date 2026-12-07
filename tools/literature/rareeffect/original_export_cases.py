"""Export exact original matrices and unrounded PEVs for auxiliary numerical comparisons."""
import argparse,subprocess
from pathlib import Path
from original_direct import RUNTIME,specifications,ENV
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);r=a.parse_args().root.resolve()
    for name,gene,chrom,trait,bfile,group,model,mac,lof,mis,syn,ridge in specifications(r):
        if not name.startswith(("official-","three-","threeflip-","human-")) or name=="three-ridge":continue
        dest=r/"exports"/name.removeprefix("official-");dest.mkdir(parents=True,exist_ok=True)
        with (dest/"trace.log").open("wb") as log:
            subprocess.run([RUNTIME/"bin/Rscript","--vanilla",Path(__file__).resolve().with_name("original_export.R"),dest,model,chrom,trait,gene,group,bfile,str(mac),str(lof).upper(),str(ridge).upper()],env=ENV,stdout=log,stderr=subprocess.STDOUT,check=True)
if __name__=="__main__":main()
