#!/usr/bin/env python3
"""Run native SUPPA2 on real chr19 annotations; compare to the original paper release and check split-locus PSI."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
from events_compare import PROFILES

def run(cmd, path):
    with path.open("wb") as log:
        subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True, env={**os.environ,"PYTHONHASHSEED":"13"})

def split_locus(java, original, root):
    root.mkdir()
    gtf, tpm = root/"unsorted.gtf", root/"expression.tsv"
    # Reusing one gene ID at distant loci stresses the psiPerGene path absent from generateEvents IOI.
    rows=[("g","far","19","+",700,710),("g","late","19","+",110,160),("g","early","19","+",100,150),
          ("independent","tx","20","+",93,120),("antisense","anti","19","-",75,100),("overlap","other","19","+",102,120)]
    gtf.write_text("".join(f'{chrom}\tref\texon\t{s}\t{e}\t.\t{strand}\t.\tgene_id "{g}"; transcript_id "{tx}";\n'
                           for g,tx,chrom,strand,s,e in rows))
    tpm.write_text("sample1\tsample2\nfar\t2\t4\nlate\t7\t0\nearly\t3\t6\ntx\t5\t9\nanti\t10\t9\nother\t11\t8\n")
    run([*original,"psiPerIsoform","-g",gtf,"-e",tpm,"-o",root/"direct"],root/"original.log")
    run([*java,"isoform-psi","--gtf",gtf,"--expression",tpm,"--out",root/"packaged"],root/"native.log")
    observed=[]
    for file in (root/"direct_isoform.psi",root/"packaged"/"isoforms.psi"):
        with file.open() as f:
            lines=list(csv.reader(f,delimiter="\t"))
            observed.append((lines[0],[(r[0],list(map(float,r[1:]))) for r in lines[1:]]))
    assert observed[0]==observed[1]
    ids=[r[0] for r in observed[0][1]]
    assert ids==["overlap;other","g_locus1;early","g_locus1;late","g_locus2;far","antisense;anti","independent;tx"]
    return dict(status="PASS",source="SUPPA 2.3 psiPerIsoform",case="Unsorted exons; disconnected transcript spans sharing a gene ID; overlapping gene and antisense; interleaved chromosome.",
                ordered_ids=ids,exact_numeric_values=12,
                source_sha256=hashlib.sha256((root/"direct_isoform.psi").read_bytes()).hexdigest(),
                native_sha256=hashlib.sha256((root/"packaged"/"isoforms.psi").read_bytes()).hexdigest())

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("gtf","original","packaged","upstream","python","jar","evidence"):
        ap.add_argument("--"+key,required=True,type=Path)
    ap.add_argument("--run-original",action="store_true",help="Generate new original reference products in --original.")
    args=ap.parse_args()
    original=[str(args.python.absolute()),str(args.upstream.absolute())]
    java=["java","-Xmx3g","-jar",str(args.jar.resolve()),"suppa2"]
    gtf=args.gtf.resolve()
    args.packaged.mkdir(parents=True)
    args.evidence.mkdir(parents=True,exist_ok=True)
    for name in PROFILES:
        fmt="ioi" if name.endswith("ioi") else "ioe"
        user=["--pool-genes","true"] if name.startswith("pool") else []
        ref=["-p"] if name.startswith("pool") else []
        if name=="variable":
            user.extend(["--boundary","variable","--threshold","10"]);ref.extend(["-b","V","-t","10"])
        if args.run_original:
            dest=args.original/name;dest.mkdir(parents=True)
            if fmt=="ioe": ref.extend(["-e","SE","SS","MX","RI","FL"])
            run([*original,"generateEvents","-i",gtf,"-o",dest/"events","-f",fmt,*ref],dest/"process.log")
        run([*java,"generate-events","--gtf",gtf,"--out",args.packaged/name,"--format",fmt,*user],args.packaged/(name+".log"))
    c=Path(__file__).with_name("events_compare.py")
    subprocess.run(["python3",c,"--original",args.original,"--java",args.packaged,"--gtf",gtf,"--jar",args.jar,
                    "--out",args.evidence/"NATIVE-EVENTS.json"],check=True)
    receipt=split_locus(java,original,args.packaged/"split-locus-psi")
    receipt["jar_sha256"]=hashlib.sha256(args.jar.read_bytes()).hexdigest()
    (args.evidence/"ISOFORM-SPLIT.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(receipt))

if __name__=="__main__":
    main()
