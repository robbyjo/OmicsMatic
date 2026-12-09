"""Stage the unchanged executable modules from the MIT pyVIPER tag 1.0.10."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import urllib.request

REPO = "alevax/pyviper"
COMMIT = "f86bb900489daf18b749588f897ce70f2acc595b"


def fetch(url):
    req = urllib.request.Request(url,headers={"User-Agent":"OmicsMatic-reference-validator"})
    with urllib.request.urlopen(req,timeout=60) as stream:
        return stream.read()


def stage(root):
    root.mkdir()
    tree = json.loads(fetch(f"https://api.github.com/repos/{REPO}/git/trees/{COMMIT}?recursive=1"))
    if tree["sha"] != COMMIT or tree.get("truncated"):
        raise ValueError("Incomplete repository inventory")
    records = [r for r in tree["tree"] if r["type"]=="blob" and
               (r["path"] in {"LICENSE","setup.py","README.md"} or
                (r["path"].startswith("pyviper/") and r["path"].endswith(".py")))]
    def item(rec):
        name = rec["path"]
        data = fetch(f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/{name}")
        blob = hashlib.sha1(b"blob "+str(len(data)).encode()+b"\0"+data).hexdigest()
        if blob!=rec["sha"] or len(data)!=rec["size"]:
            raise ValueError("Unexpected Git blob for "+name)
        if name=="LICENSE" and not data.startswith(b"MIT License"):
            raise ValueError("Expected MIT release")
        path = root/name
        path.parent.mkdir(parents=True,exist_ok=True)
        with path.open("xb") as out:
            out.write(data)
        return name,hashlib.sha256(data).hexdigest()
    with ThreadPoolExecutor(max_workers=4) as pool:
        digests = dict(pool.map(item, records))
    (root/"pinned-sources.json").write_text(json.dumps(dict(tag="1.0.10",commit=COMMIT,sha256=digests),indent=2)+"\n")
    print(len(digests),"source files pinned")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    stage(p.parse_args().output)
