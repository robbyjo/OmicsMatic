"""Verify and reuse P242 references, and archive the five original public HS mouse QTL members."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import urllib.request
import zipfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"biobambam2"))
from capture_references import pin, readback

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inherited",type=Path,required=True)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--mouse-panel",type=Path,required=True)
    p.add_argument("--prefix",required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    raw=a.inherited.read_bytes()
    if hashlib.sha256(raw).hexdigest()!="3c821d85dd60eb5f4f48125783cac78529994e6d3d4fcef220ffb2935d54c73d":
        raise ValueError("Unrecognized inherited P242 reference receipt")
    inherited=json.loads(raw)
    for record in inherited["references"]:
        if readback(record["uri"]+"#"+record["generation"])!=(record["bytes"],record["sha256"]):
            raise ValueError("Inherited reference failed readback")
    panel=json.loads(a.mouse_panel.read_bytes())
    with zipfile.ZipFile(a.bundle) as z:
        if len(z.infolist())!=5 or z.testzip():raise ValueError("Incomplete source archive")
        for rec in panel["source_files"]:
            name=Path(rec["member"]).name
            content=z.read(name)
            if len(content)!=rec["bytes"] or hashlib.sha256(content).hexdigest()!=rec["sha256"]:
                raise ValueError("Public source member mismatch: "+name)
    endpoint="https://api.figshare.com/v2/articles/24114471/versions/1"
    with urllib.request.urlopen(endpoint) as response:meta=json.load(response)
    f,=meta["files"]
    if (f["id"],f["size"],f["computed_md5"])!=(42304248,229084524,"e107e7dcdffe1b3784ab3f30102728d0"):
        raise ValueError("Versioned source metadata differs")
    fresh=pin(a.bundle,a.prefix.rstrip("/")+"/"+a.bundle.name)
    fresh.update(source_url="https://ndownloader.figshare.com/files/42304248",metadata_url=endpoint,
                 source_doi=meta["doi"],source_title=meta["title"],source_contributors=[x["full_name"] for x in meta["authors"]],
                 source_license=meta["license"],original_tar_gzip_sha256=panel["archive_sha256"],
                 original_tar_gzip_md5=f["computed_md5"],original_tar_gzip_bytes=f["size"],members=panel["source_files"],
                 restore_contents="Unzip the five original HSmice.* files, or pass the intact ZIP to study_mouse.py --bundle FILE --out NEW.")
    receipt=dict(status="PASS",references=inherited["references"]+[fresh],inherited_receipt_sha256=hashlib.sha256(raw).hexdigest(),
                 reused_objects=3,new_objects=1,scope="Original public sources only. The five mouse members are unchanged from the attributed release.")
    with a.out.open("x",encoding="utf8") as out:json.dump(receipt,out,indent=2,ensure_ascii=False);out.write("\n")

if __name__=="__main__":
    main()
