"""Restore the exact original Gviz and interaction package sources and human package fixtures."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

ASSETS = json.loads(Path(__file__).with_name("sources.json").read_text())
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/gviz/bioc-releases-v1/"


def verify(path, pin):
    if not path.is_file() or path.is_symlink() or path.stat().st_size != pin["bytes"]:
        raise ValueError("Missing or incorrect file size for "+str(path))
    with path.open("rb") as f:
        if hashlib.file_digest(f,"sha256").hexdigest() != pin["sha256"]:
            raise ValueError("Unexpected SHA-256 for "+str(path))


def recover(work, receipt=None):
    work.mkdir(parents=True,exist_ok=True)
    def one(item):
        name,pin=item
        dst=work/name
        if not dst.exists():
            with TemporaryDirectory(dir=work) as tmp:
                part=Path(tmp)/name
                req=Request(pin["source"],headers={"User-Agent":"OmicsMatic-public-release-restore"})
                with urlopen(req,timeout=120) as source,part.open("xb") as writer:
                    shutil.copyfileobj(source,writer)
                verify(part,pin)
                part.replace(dst)
        verify(dst,pin)
        return name, mirror_original(dst,name,pin,PREFIX) if receipt else pin
    with ThreadPoolExecutor(max_workers=4) as pool:
        originals=dict(pool.map(one,ASSETS.items()))
    if receipt:
        receipt.write_text(json.dumps({"original_public_files":originals},indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    p.add_argument("--receipt",type=Path)
    a=p.parse_args()
    recover(a.directory,a.receipt)
