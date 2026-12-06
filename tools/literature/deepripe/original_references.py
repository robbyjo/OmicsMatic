"""Retain only pinned, GPL-released upstream source and HDF5 model originals at fully checked generations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess


def contents(stream):
    size=0
    h=hashlib.sha256()
    for buf in iter(lambda:stream.read(1024*1024),b""):
        size+=len(buf);h.update(buf)
    return size,h.hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();s=json.loads(Path(__file__).with_name("original_sources.json").read_text())
    prefix="gs://fhs-data/joehanes/omicsmatic/references/deepripe/"+s["version"]+"/"
    def archive(item):
        name,expected=item
        obj=a.refs/name
        with obj.open("rb") as f:
            size,sha=contents(f)
        if size!=expected["bytes"] or sha!=expected["sha256"]:raise ValueError("Local original does not match its source: "+name)
        uri=prefix+name
        describe=["gcloud","storage","objects","describe",uri,"--format=json"]
        status=subprocess.run(describe,capture_output=True)
        if status.returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(obj),uri],check=True)
            status=subprocess.run(describe,capture_output=True,check=True)
        meta=json.loads(status.stdout);g=str(meta["generation"])
        if not g.isdigit() or int(meta["size"])!=size:raise ValueError("Wrong original reference generation")
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+g],stdout=subprocess.PIPE) as cmd:
            readback=contents(cmd.stdout)
            if cmd.wait()!=0 or readback!=(size,sha):raise ValueError("Full readback differs for "+name)
        return {"name":name,"sha256":sha,"bytes":size,"uri":uri,"generation":g,"source":s["source_root"]+name,
                "git_blob":expected["git_blob"],"full_generation_readback_verified":True,
                "restore":["gcloud","storage","cp",uri+"#"+g,name]}
    with ThreadPoolExecutor(5) as pool:
        objects=list(pool.map(archive,s["files"].items()))
    a.out.write_text(json.dumps({"status":"PASS","commit":s["commit"],"objects":objects},indent=2)+"\n")


if __name__=="__main__":
    main()
