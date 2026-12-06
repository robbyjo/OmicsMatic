"""Verify and archive the original application code, licenses and public primate posterior trees."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


def contents(stream):
    h=hashlib.sha256()
    n=0
    for b in iter(lambda:stream.read(1024*1024),b""):
        n+=len(b)
        h.update(b)
    return n,h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    pins=json.loads(Path(__file__).with_name("original_sources.json").read_text())
    def archive(item):
        name,record=item
        path=a.refs/name
        with path.open("rb") as f:
            expected=contents(f)
        if expected!=(record["bytes"],record["sha256"]):
            raise ValueError("Local source differs: "+name)
        uri="gs://fhs-data/joehanes/omicsmatic/references/treeannotator/"+name
        describe=["gcloud","storage","objects","describe",uri,"--format=json"]
        proc=subprocess.run(describe,capture_output=True)
        if proc.returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True)
            proc=subprocess.run(describe,check=True,capture_output=True)
        meta=json.loads(proc.stdout)
        g=str(meta["generation"])
        if not g.isdigit() or int(meta["size"])!=expected[0]:
            raise ValueError("Wrong original storage object: "+name)
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+g],stdout=subprocess.PIPE) as reader:
            actual=contents(reader.stdout)
            if reader.wait() or actual!=expected:
                raise ValueError("Full generation readback failed: "+name)
        return dict(record,name=name,uri=uri,generation=g,full_generation_readback_verified=True,
                    restore=["gcloud","storage","cp",uri+"#"+g,name])
    with ThreadPoolExecutor(5) as pool:
        rows=list(pool.map(archive,pins.items()))
    a.out.write_text(json.dumps({"status":"PASS","objects":rows},indent=2)+"\n")


if __name__=="__main__":
    main()
