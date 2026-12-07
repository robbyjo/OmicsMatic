"""Freeze the original historic P153 eQTL benchmark tables with their Git blob checksums."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
from pathlib import Path
import tarfile
from urllib.parse import quote
from urllib.request import urlopen

COMMIT="8096f6548b112f97f0f2eb739f25c6c9dbdba8b4"
REPO="anderssonlab/scE2G_analysis"
BASE="3.Benchmarking/eQTL/"
ROOT=f"https://raw.githubusercontent.com/{REPO}/{COMMIT}/"


def wanted(entry):
    s=entry["path"]
    if not s.startswith(BASE) or entry["type"]!="blob":return False
    if ("fine_grained_analysis/" in s or "coarse_grained_analysis/" in s) and s.endswith(".tsv"):return True
    return "eQTL_Catalogue_v7/" in s and (s.endswith((".tsv.gz",".tsv",".R",".yml")) or s.endswith("Snakefile"))


def read(entry,root):
    path=entry["path"];target=root/path[len(BASE):]
    target.parent.mkdir(parents=True,exist_ok=True)
    if not target.exists():
        with urlopen(ROOT+quote(path),timeout=60) as stream:target.write_bytes(stream.read())
    raw=target.read_bytes()
    if len(raw)!=entry["size"] or hashlib.sha1(b"blob "+str(len(raw)).encode()+b"\x00"+raw).hexdigest()!=entry["sha"]:
        raise ValueError("Source object changed: "+path)
    return target,dict(path=path,git_blob_sha1=entry["sha"],bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest())


def main(a):
    with urlopen(f"https://api.github.com/repos/{REPO}/git/trees/{COMMIT}?recursive=1",timeout=30) as stream:tree=json.load(stream)
    if tree["sha"]!=COMMIT or tree["truncated"]:raise ValueError("Incomplete source tree")
    entries=[x for x in tree["tree"] if wanted(x)]
    with ThreadPoolExecutor(max_workers=6) as ex:records=list(ex.map(lambda e:read(e,a.directory),entries))
    manifest=dict(repo=REPO,commit=COMMIT,files=[r for _,r in records])
    (a.directory/"sources.json").write_text(json.dumps(manifest,indent=2)+"\n")
    with a.bundle.open("wb") as file,gzip.GzipFile(filename="",fileobj=file,mode="wb",mtime=0) as gz,tarfile.open(fileobj=gz,mode="w") as tar:
        for path in sorted([p for p,_ in records]+[a.directory/"sources.json"]):
            raw=path.read_bytes();info=tarfile.TarInfo(path.relative_to(a.directory).as_posix());info.size=len(raw);info.mode=0o644;info.mtime=0
            tar.addfile(info,io.BytesIO(raw))
    print(len(entries),"original Git blobs",sum(x["size"] for x in entries),"bytes")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["directory","bundle"]:p.add_argument("--"+key,type=Path,required=True)
    main(p.parse_args())
