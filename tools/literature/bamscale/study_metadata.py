"""Verify the selected public END-seq run and its membership in the study BioProject."""
import argparse
import csv
import io
import json
from pathlib import Path
import requests
from xml.etree import ElementTree as ET


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    a=parser.parse_args()
    accession="SRR39990697"
    project="PRJNA1507177"
    url="https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo"
    r=requests.get(url,params={"acc":project},timeout=45);r.raise_for_status()
    rows=list(csv.DictReader(io.StringIO(r.text)))
    fields=("Run","Sample","Experiment","BioSample","SampleName","LibraryName","ScientificName","LibraryLayout","spots","bases")
    matching=[{k:q[k] for k in fields} for q in rows if q["Run"]==accession]
    if len(rows)!=28 or len(matching)!=1 or len({q["Run"] for q in rows})!=len(rows):
        raise ValueError("Review changed study accession list")
    run=matching[0]
    if (run["LibraryName"],run["BioSample"],run["LibraryLayout"],int(run["spots"]))!=("ENDseq_COLO320DM_vehicle_rep2","SAMN62156719","SINGLE",47856302):
        raise ValueError("Public cell-line control record differs")
    base="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    search=requests.get(base+"esearch.fcgi",params={"db":"sra","term":accession,"retmode":"json"},timeout=30)
    search.raise_for_status();ids=search.json()["esearchresult"]["idlist"]
    if len(ids)!=1:raise ValueError("Ambiguous NCBI experiment")
    r=requests.get(base+"efetch.fcgi",params={"db":"sra","id":ids[0],"rettype":"full","retmode":"xml"},timeout=30)
    r.raise_for_status();titles=[t.text for t in ET.fromstring(r.content).findall(".//TITLE")]
    if "COLO320DM vehicle control, replicate 2" not in titles:raise ValueError("Sample title differs")
    out=dict(status="PASS",source=url+"?acc="+project,experiment_url=r.url,project=project,project_runs=len(rows),
             run_accessions=sorted(q["Run"] for q in rows),selected_run=run,titles=titles)
    with a.out.open("x") as f:json.dump(out,f,indent=2);f.write("\n")


if __name__=="__main__":
    main()
