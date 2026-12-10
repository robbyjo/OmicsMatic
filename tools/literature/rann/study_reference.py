"""Freeze the study's published coordinate-only reference and re-read every byte at its exact GCS generation."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import sys
import zipfile

def sha(x):return hashlib.sha256(x).hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for i in ("sources","panels","reference-tools","out"):p.add_argument("--"+i,required=True,type=Path)
    p.add_argument("--prefix",default="gs://fhs-data/joehanes/omicsmatic/references/rann/p051-spatial-v1")
    args=p.parse_args();sys.path.insert(0,str(args.reference_tools.resolve()))
    from capture_references import pin
    acquisition=json.loads((args.sources/"acquisition.json").read_bytes())
    src={r["role"]:r for r in acquisition}
    folder=args.sources.parent
    payload={"human-all.tsv":(args.panels/"human-all.tsv").read_bytes()}
    attribution={"human-all.tsv":"All source obsm/spatial (x,y) values (binary64 round-trip) in public GSM9021740 H5AD row order, with generic row IDs. No expression values or patient labels."}
    for role in ("mouse_positions","mouse_scale","human_scale"):
        r=src[role];payload[r["file"]]=(args.sources/r["file"]).read_bytes()
        if sha(payload[r["file"]])!=r["sha256"]:raise ValueError("Changed coordinate reference")
        attribution[r["file"]]=r["url"]
    for i in (13,21):
        name=f"41586_2025_9807_MOESM{i}_ESM.xlsx"
        payload[name]=(folder/name).read_bytes()
        attribution[name]="https://pmc-oa-opendata.s3.amazonaws.com/PMC12823425.1/"+name
    archive=args.out.parent/"p051-public-coordinate-reference.zip"
    with zipfile.ZipFile(archive,"x",zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for name,data in sorted(payload.items()):
            info=zipfile.ZipInfo(name,(1980,1,1,0,0,0))
            info.compress_type=zipfile.ZIP_DEFLATED;info.external_attr=0o100644<<16
            z.writestr(info,data,compresslevel=6)
    canonical=pin(archive,args.prefix.rstrip("/")+"/"+archive.name)
    inputs=[dict(file=name,bytes=len(b),sha256=sha(b),origin=attribution[name]) for name,b in sorted(payload.items())]
    result=dict(status="PASS",reference=canonical,members=inputs,original_sources=acquisition,
                recovery="Restore the exact ZIP generation, verify its digest and unzip. study_fetch.py and study_prepare.py re-create the tissue mask sensitivities from the linked official GEO objects.")
    with args.out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")
if __name__=="__main__":main()
