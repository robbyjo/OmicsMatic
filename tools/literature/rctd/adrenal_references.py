"""Collect P117 public adrenal reference counts and coordinate files from the authors and GEO."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime, timezone
import hashlib
import io
import json
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile
from urllib.request import Request, urlopen

SERIES = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE253nnn/GSE253852/suppl/filelist.txt"
ATLAS = "https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/2026_NatGen_Kastriti_Maksimov/"
AUTHOR = {"HumanLowResVisiumAllSamples.h5ad": 255567942, "HumanStereoSeqAllSamples.h5ad": 783480125,
          "Human_adult_adrenal_all_cell_types.h5ad": 776563554}


def request(url, method="GET"):
    return urlopen(Request(url, method=method, headers={"User-Agent": "OmicsMatic-public-study-reference"}), timeout=180)


def sources(kind):
    if kind == "author":
        return [(name, ATLAS + name, size) for name, size in AUTHOR.items()]
    with request(SERIES) as response:
        rows = csv.reader(io.StringIO(response.read().decode("utf8")), delimiter="\t")
        items = []
        for typ, name, _, size, _ in rows:
            if typ != "File" or "_Human_adult_adrenal_" not in name:
                continue
            if not (name.endswith("_raw_feature_bc_matrix.h5") or
                    ("_Vis" in name and name.endswith("_tissue_positions.csv.gz"))):
                continue
            gsm = name.split("_",1)[0]
            if not re.fullmatch(r"GSM\d+", gsm):
                raise ValueError(name)
            url = f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}"
            items.append((name,url,int(size)))
    if not items:
        raise ValueError("The original GEO file list contains no matching count files.")
    return items


def file_digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(4 * 1024**2), b""):
            sha.update(chunk)
    return sha.hexdigest()


def download(directory, item):
    name, url, expected = item
    dest = directory / name
    if dest.exists():
        raise FileExistsError(f"Existing original {dest}. Use a fresh directory or verify the retained receipt.")
    with request(url) as response, NamedTemporaryFile(dir=directory, prefix=name+".", suffix=".part", delete=False) as f:
        part = Path(f.name)
        try:
            advertised = response.headers.get("Content-Length")
            if advertised and int(advertised) != expected:
                raise ValueError("Public metadata size differs: " + name)
            written = 0
            sha = hashlib.sha256()
            for chunk in iter(lambda: response.read(1024**2), b""):
                f.write(chunk)
                sha.update(chunk)
                written += len(chunk)
            if written != expected:
                raise ValueError("Incomplete download: " + name)
            f.flush()
            os.fsync(f.fileno())
            modified = response.headers.get("Last-Modified")
        except BaseException:
            part.unlink(missing_ok=True)
            raise
    try:
        os.link(part, dest)
    finally:
        part.unlink(missing_ok=True)
    if file_digest(dest) != sha.hexdigest():
        raise IOError("Local readback differs: " + name)
    print(name, written, flush=True)
    return dict(file=name,source=url,last_modified=modified,bytes=written,sha256=sha.hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--kind", choices=["author", "geo"], required=True)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--receipt", type=Path, required=True)
    args = p.parse_args()
    if args.receipt.exists(): p.error("Select a new receipt file.")
    args.directory.mkdir(parents=True, exist_ok=True)
    items = sources(args.kind)
    with ThreadPoolExecutor(3) as pool:
        result = list(pool.map(lambda item: download(args.directory, item), items))
    with args.receipt.open("x") as f:
        json.dump({"study":"P117","geo":"GSE253852","source_manifest":SERIES if args.kind=="geo" else ATLAS,
                   "checked_utc":datetime.now(timezone.utc).isoformat(),"files":result}, f, indent=2)
        f.write("\n")
