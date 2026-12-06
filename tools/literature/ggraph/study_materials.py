"""Restore the existing graph source files and pin the two original public figure PDFs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from urllib.request import Request, urlopen

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PAPERS={"P032":"PMC11754113","P100":"PMC12695644"}
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/ggraph/published-figures-v1/"


def restore(row,folder):
    file=folder/row["uri"].split("/")[-1]
    if not file.exists():
        subprocess.run(["gcloud","storage","cp",row["uri"]+"#"+row["generation"],file],check=True)
    assert file.stat().st_size==row["bytes"] and sha256(file.read_bytes()).hexdigest()==row["sha256"]
    return row


def main(args):
    args.out.mkdir(parents=True,exist_ok=True)
    p032=json.loads((args.igraph/"P032-PUBLIC-REFERENCES.json").read_bytes())["objects"]
    p100=[r for r in json.loads((args.igraph/"P055-P100-REFERENCES.json").read_bytes())["objects"] if r["purpose"].startswith("P100")]
    sources=p032+p100
    with ThreadPoolExecutor(3) as t: list(t.map(lambda r:restore(r,args.out),sources))
    def pdf(entry):
        paper,pmcid=entry
        name=pmcid+".1.pdf"
        url="https://pmc-oa-opendata.s3.amazonaws.com/"+pmcid+".1/"+name
        path=args.out/name
        if not path.exists():
            with urlopen(Request(url,headers={"User-Agent":"OmicsMatic public figure audit"}),timeout=120) as resp:
                data=resp.read()
                assert len(data)==int(resp.headers["Content-Length"]) and data.startswith(b"%PDF")
            path.write_bytes(data)
        row=dict(paper=paper,source=url,bytes=path.stat().st_size,sha256=sha256(path.read_bytes()).hexdigest(),
                 license="CC BY 4.0" if paper=="P032" else "CC BY-NC-ND 4.0",content="Complete unmodified original article including its figure panels.")
        return mirror_original(path,name,row,PREFIX)
    with ThreadPoolExecutor(2) as t:pdfs=list(t.map(pdf,PAPERS.items()))
    assert len(sources)==6 and all(r["full_generation_readback_verified"] for r in sources+pdfs)
    with args.receipt.open("x") as f:
        json.dump(dict(status="PASS",original_graph_sources=sources,original_paper_pdfs=pdfs,
            original_source_count=len(sources)+len(pdfs),derived_results_uploaded=False),f,indent=2);f.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("out","igraph","receipt"):p.add_argument("--"+n,type=Path,required=True)
    main(p.parse_args())
