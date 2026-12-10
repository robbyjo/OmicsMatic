"""Archive public P011 cell-line and preprocessing references and verify every pinned generation."""
import argparse
import json
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from biobambam2.capture_references import digest, pin


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs",type=Path)
    p.add_argument("--prefix",required=True)
    p.add_argument("--out",required=True,type=Path)
    args=p.parse_args()
    metadata=json.loads((args.inputs/"sources.json").read_bytes())
    if metadata["status"]!="PASS" or not args.prefix.startswith("gs://"):
        raise ValueError("Verified public inputs and a GCS reference prefix are required")
    objects=[]
    for source in metadata["files"]:
        path=args.inputs/source["file"]
        if path.stat().st_size!=source["bytes"] or digest(path)!=source["sha256"]:
            raise ValueError("Source changed: "+path.name)
        record=pin(path,args.prefix.rstrip("/")+"/"+path.name)
        record["source"]=source["source"]
        objects.append(record)
    result=dict(status="PASS",accession=metadata["accession"],references=objects,
                bytes=sum(r["bytes"] for r in objects),complete_particular_generations=True)
    with args.out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
