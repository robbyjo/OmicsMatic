"""Archive the original CRAN release containing the documented, reusable example datasets."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

SOURCE="https://cran.r-project.org/src/contrib/Archive/ggraph/ggraph_2.1.0.tar.gz"
SHA="686fdb22dc4f613273fb755ec42399a208b4d10348eecd1a217afd4612245c1f"
PREFIX="gs://fhs-data/joehanes/omicsmatic/references/ggraph/2.1.0/"


def archive(path, out):
    with path.open("rb") as stream:
        if hashlib.file_digest(stream,"sha256").hexdigest()!=SHA:
            raise ValueError("Original CRAN tarball differs")
    name="ggraph_2.1.0.tar.gz"
    if path.name != name:
        raise ValueError("This publisher admits only the original CRAN ggraph archive")
    uri=PREFIX+name
    describe=["gcloud","storage","objects","describe",uri,"--format=json"]
    meta=subprocess.run(describe,capture_output=True)
    if meta.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,uri],check=True)
        meta=subprocess.run(describe,capture_output=True,check=True)
    obj=json.loads(meta.stdout)
    generation=str(obj["generation"])
    if not generation.isdecimal() or int(obj["size"])!=path.stat().st_size:
        raise ValueError("Unexpected GCS object metadata")
    pinned=uri+"#"+generation
    readback=subprocess.check_output(["gcloud","storage","cat",pinned])
    if len(readback)!=path.stat().st_size or hashlib.sha256(readback).hexdigest()!=SHA:
        raise ValueError("Generation-specific full ggraph archive readback failed")
    f={"name":name,"source":SOURCE,"bytes":len(readback),"sha256":SHA,"uri":uri,
       "generation":generation,"gcs_crc32c":obj.get("crc32c_hash"),"full_generation_readback_verified":True,
       "restore":["gcloud","storage","cp",pinned,name]}
    with out.open("x") as handle:
        json.dump({"status":"PASS","objects":[f],"control_member":"ggraph/data/highschool.rda",
                   "control_member_sha256":"fe52ee4f2263a7266a38e3817cca82e9b89c0407c5285bae4b9129e3f257dd42"},handle,indent=2)
        handle.write("\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("path","out"):p.add_argument(name,type=Path)
    archive(**vars(p.parse_args()))
