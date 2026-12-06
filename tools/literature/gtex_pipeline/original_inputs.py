"""Select every v8 Kidney Cortex historical participant across all released input genes, retaining original GCT values."""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import pandas as pd

def select(source, destinations, participants, samples):
    with gzip.open(source,"rb") as f:
        version=f.readline()
        dims=[int(v) for v in f.readline().split()]
        cols=[v.decode() for v in f.readline().rstrip(b"\r\n").split(b"\t")]
        if len(cols)!=dims[1]+2 or cols[:2]!=["Name","Description"]:raise ValueError("Unexpected original matrix header")
        selected=[(i,v,samples[v]) for i,v in enumerate(cols) if v in samples and samples[v] in participants]
        if Counter(d for _,_,d in selected)!=Counter(participants):raise ValueError("Historical participant to original quantified tissue sample is not one-to-one")
        idx=[0,1]+[i for i,_,_ in selected]
        with gzip.open(destinations,"wb",compresslevel=3) as out:
            out.write(version+f"{dims[0]}\t{len(selected)}\n".encode()+("\t".join(cols[i] for i in idx)+"\n").encode())
            n=0
            for line in f:
                row=line.rstrip(b"\r\n").split(b"\t")
                if len(row)!=len(cols):raise ValueError("Input matrix row length mismatch")
                out.write(b"\t".join(row[i] for i in idx)+b"\n")
                n+=1
            if n!=dims[0]:raise ValueError("Truncated full GTEx matrix")
    return dims,[(s,d) for _,s,d in selected]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(exist_ok=False,parents=True)
    with gzip.open(next(a.refs.glob("Kidney_Cortex*.bed.gz")),"rt") as f:
        hd=f.readline().rstrip().split("\t")
    participants=hd[4:]
    if len(participants)!=len(set(participants)) or not all(d.startswith("GTEX-") for d in participants):raise ValueError("Unknown historical sample columns")
    with (a.refs/"GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt").open() as f:
        samples={r["SAMPID"]:"-".join(r["SAMPID"].split("-")[:2]) for r in csv.DictReader(f,delimiter="\t") if r["SMTSD"]=="Kidney - Cortex"}
    def one(kind):
        dest=a.out/(kind+".gct.gz")
        ret=select(next(a.refs.glob("*gene_"+kind+".gct.gz")),dest,participants,samples)
        df=pd.read_csv(dest,sep="\t",skiprows=2,index_col=0)
        df.to_parquet(a.out/(kind+".parquet"))
        return ret
    with ThreadPoolExecutor(max_workers=2) as ex:
        results=list(ex.map(one,["reads","tpm"]))
    if results[0]!=results[1]:raise ValueError("Count and TPM matrices disagree")
    dim,mapping=results[0]
    (a.out/"mapping.tsv").write_text("".join(s+"\t"+d+"\n" for s,d in mapping))
    (a.out/"sample-ids.txt").write_text("\n".join(s for s,d in reversed(mapping[:12]))+"\n")
    (a.out/"chromosomes.txt").write_text("chr2\nchrX\n")
    for tier in ["genes","isoforms"]:
        (a.out/(tier+".list")).write_text("".join(str(p.resolve())+"\n" for p in sorted(a.refs.glob("*.rsem."+tier+".results"))))
    report=dict(status="PASS",tissue="Kidney - Cortex",matrix_genes=dim[0],source_matrix_samples=dim[1],historical_participants=len(participants),matched_quantified_tissue_samples=len(mapping),reversed_subset_samples=12)
    (a.out/"selection.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report))

if __name__=="__main__":main()
