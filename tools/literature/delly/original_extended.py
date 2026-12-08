"""Run a 5 Mb contiguous chr21 control on the same published tumor/normal cohort."""
import argparse
import concurrent.futures
import json
from pathlib import Path
import subprocess
import original_inputs as inputs

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("root",type=Path)
    r=parser.parse_args().root.resolve()
    extended=r/"extended"
    human=extended/"human"
    human.mkdir(parents=True,exist_ok=True)
    for s in inputs.SAMPLES:
        name=s+"_phased_possorted_bam.bam.bai"
        target=human/name
        if not target.exists():target.symlink_to(r/"human"/name)
    (human/"windows.bed").write_text("chr21\t42000000\t47000000\n")
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        measures=list(pool.map(lambda s:inputs.sampler(s,extended),inputs.SAMPLES))
    bam=[human/(s+".chr21.bam") for s in inputs.SAMPLES]
    (human/"bams.tsv").write_text("sample_id\tbam\n"+"".join(m["sample"]+"\t"+p.name+"\n" for m,p in zip(measures,bam)))
    exe=Path.home()/".local/opt/omicsmatic/delly/0.7.6/bin/delly"
    for typ in ["DEL","DUP","INV"]:
        dest=extended/(typ+".bcf")
        with (extended/(typ+".log")).open("w") as log:
            subprocess.run([exe,"call","-n","-t",typ,"-q","15","-g",r/"references/chr21.fa","-o",dest,*bam],check=True,stdout=log,stderr=subprocess.STDOUT)
    (extended/"input-summary.json").write_text(json.dumps({"window":"chr21:42000001-47000000","samples":measures},indent=2)+"\n")
if __name__=="__main__":main()
