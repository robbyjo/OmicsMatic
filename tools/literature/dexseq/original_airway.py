"""Prepare the authors' flattened annotation and HTSeq bins for the independent eight-library airway experiment."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
import re
from pathlib import Path
import subprocess

def main(root,python,threads):
    data=root/"src/airway_1.32.0/airway/inst/extdata"
    tools=root/"src/DEXSeq_1.58.0/DEXSeq/inst/python_scripts"
    work=root/"airway-counting";work.mkdir(exist_ok=True)
    dest=root/"inputs/airway";dest.mkdir(parents=True,exist_ok=True)
    gff=work/"airway.GRCh37.75.gff"
    subprocess.run([str(python),str(tools/"dexseq_prepare_annotation.py"),str(data/"Homo_sapiens.GRCh37.75_subset.gtf"),str(gff)],check=True)
    with (data/"sample_table.csv").open() as f: samples=list(csv.DictReader(f))
    if len(samples)!=8 or len({s["cell"] for s in samples})!=4:raise ValueError("Unexpected measured airway sample design")
    def count(s):
        sample=s["Run"];bam=data/(sample+"_subset.bam");sorted_bam=work/(sample+".namesorted.bam")
        subprocess.run(["samtools","sort","-n","-o",str(sorted_bam),str(bam)],check=True)
        out=work/(sample+".counts")
        subprocess.run([str(python),str(tools/"dexseq_count.py"),"-p","yes","-s","no","-r","name","-f","bam",str(gff),str(sorted_bam),str(out)],check=True)
        # The release Python scripts emit separately quoted GFF3 attributes with HTSeq 2.0.9.
        # Preserve the raw output. Expose the same feature IDs and counts as a canonical two-column TSV to R.
        canonical=work/(sample+".tsv");quoted=0
        with out.open() as src,canonical.open("w") as dst:
            for ln in src:
                token,count=ln.rstrip("\n").split("\t")
                if not count.isdigit():raise ValueError("Noninteger DEXSeq count")
                if not token.startswith("_"):
                    m=re.fullmatch(r'"([^"\t:]+)":"(\d+)"',token)
                    if not m:raise ValueError("Unexpected DEXSeq identifier: "+token)
                    token=":".join(m.groups());quoted+=1
                dst.write(token+"\t"+count+"\n")
        return dict(sample=sample,quoted_features=quoted,observed_alignments=int(subprocess.check_output(["samtools","view","-c",str(bam)])))
    with ThreadPoolExecutor(max_workers=threads) as e:records=list(e.map(count,samples))
    (work/"reads.json").write_text(json.dumps(records,indent=2)+"\n")
    with (dest/"samples.tsv").open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["sample_id","condition","cell"])
        for s in samples:w.writerow([s["Run"],s["dex"],s["cell"]])
    with (dest/"count-files.tsv").open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["sample_id","path"])
        for s in samples:w.writerow([s["Run"],str(work/(s["Run"]+".tsv"))])
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--python",type=Path,required=True);p.add_argument("--threads",type=int,default=3)
    a=p.parse_args();main(a.root.resolve(),a.python.absolute(),a.threads)
