"""Rebuild the released 2023 Nextflow graph and original combination package from pinned source."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import io
import json
from pathlib import Path
import urllib.request
import zipfile

ROOT = Path(__file__).resolve().parents[3]
REV = "ac28bb1326985aa49103914ef3c6b8474e063d89"
RAW = f"https://raw.githubusercontent.com/bbglab/intogen-plus/{REV}/"
API = f"https://api.github.com/repos/bbglab/intogen-plus/git/trees/{REV}?recursive=1"
META = ROOT / "docs/literature/intogen/SOURCES.json"
DEST = ROOT / "src/main/resources/org/jlinalg/omics/intogen/v2023.zip"
GRAPH = ["LICENSE", "intogen.nf", "nextflow.config", "config/annotations.txt", "config/bbglab.conf", "config/local.conf",
         "build/containers/dndscv/dndscv.R", "core/intogen_core/formatters/dndscv.py"]


def build(source):
    if source:
        names = GRAPH + [p.relative_to(source).as_posix() for p in (source / "combination").rglob("*") if p.is_file()]
    else:
        with urllib.request.urlopen(API,timeout=30) as f:
            tree = json.load(f)["tree"]
        names = GRAPH + [e["path"] for e in tree if e["type"]=="blob" and e["path"].startswith("combination/")]
    def read(name):
        if source:
            return (source / name).read_bytes()
        with urllib.request.urlopen(RAW + name, timeout=30) as f:
            return f.read()
    names = sorted(names)
    with ThreadPoolExecutor(max_workers=5) as pool:
        files = dict(zip(names, pool.map(read,names)))
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as z:
        for name, data in files.items():
            info = zipfile.ZipInfo(name,date_time=(1980,1,1,0,0,0))
            info.external_attr = 0o100644 << 16
            z.writestr(info,data,compress_type=zipfile.ZIP_DEFLATED,compresslevel=9)
    blob = buffer.getvalue()
    meta = dict(release="v2023", commit=REV, source="https://github.com/bbglab/intogen-plus",
                pipeline_license="GPL-3.0-or-later", combination_license="Apache-2.0",
                archive_sha256=hashlib.sha256(blob).hexdigest(),
                files={name:hashlib.sha256(d).hexdigest() for name,d in files.items()})
    return blob,(json.dumps(meta,indent=2)+"\n").encode()


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source-dir",type=Path,help="Unmodified checkout of the pinned upstream release")
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    blob,meta=build(args.source_dir)
    for path,data in [(DEST,blob),(META,meta)]:
        if args.write:
            path.parent.mkdir(parents=True,exist_ok=True)
            path.write_bytes(data)
        elif path.read_bytes()!=data:
            raise ValueError(f"Source bundle or manifest mismatch: {path}")
    print(len(blob),hashlib.sha256(blob).hexdigest())
