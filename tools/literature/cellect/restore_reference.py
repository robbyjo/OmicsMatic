"""Restore the original CELLECT-LDSC prioritization reference set pinned by Git LFS."""
import argparse
import concurrent.futures
import hashlib
import json
from pathlib import Path
import re
import tarfile
import tempfile
import time
import urllib.request

COMMIT = "01fbc33df0be0ea2d2a7ca04f5ce470a6de33931"
ARCHIVE_SHA = "9fedd581397f1c4ddb1c5a19c5469cbe06dc1ec22dc7a0e64ccb843e229cd7ab"
MEDIA = "https://media.githubusercontent.com/media/perslab/CELLECT/" + COMMIT + "/"
BASIC = {"data/shared/gene_coordinates.GRCh37.ensembl_v91.txt", "data/ldsc/GRCh37-chr-sizes.txt",
         "data/ldsc/print_snps.txt", "data/ldsc/w_hm3.snplist"}


def required(name):
    return name in BASIC or bool(re.fullmatch(
        r"data/ldsc/(1000G_EUR_Phase3_plink/1000G\.EUR\.QC\.(?:[1-9]|1[0-9]|2[0-2])\.(?:bed|bim|fam)"
        r"|baseline_v1\.1_thin_annot/baseline\.\d+\.l2\.(?:ldscore\.gz|M(?:_5_50)?)"
        r"|1000G_Phase3_weights_hm3_no_MHC/weights\.hm3_noMHC\.\d+\.l2\.ldscore\.gz)", name))


def sha(path):
    d = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            d.update(block)
    return d.hexdigest()


def manifest(source):
    if sha(source) != ARCHIVE_SHA:
        raise ValueError("Restore the hash-pinned 1.3.0 source archive.")
    result = []
    with tarfile.open(source) as archive:
        for member in archive:
            if not member.isfile():
                continue
            name = member.name.partition("/")[2]
            if not required(name):
                continue
            blob = archive.extractfile(member).read()
            if blob.startswith(b"version https://git-lfs.github.com/spec/v1"):
                oid, size = blob.decode().splitlines()[1:3]
                result.append((name, oid.split(":")[-1], int(size.split()[-1]), None))
            else:
                result.append((name, hashlib.sha256(blob).hexdigest(), len(blob), blob))
    if len(result) != 158:
        raise ValueError("Unexpected reference inventory size: " + str(len(result)))
    return sorted(result, key=lambda row: (row[0] not in BASIC, not bool(re.search(r"\.22\.", row[0])), row[0]))


def restore(row, dest):
    name, digest, size, inline = row
    path = dest/name
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        if path.stat().st_size != size or sha(path) != digest:
            raise ValueError("Existing reference differs: " + str(path))
    else:
        for attempt in range(4):
            with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
                temporary = Path(f.name)
            try:
                if inline is not None:
                    temporary.write_bytes(inline)
                else:
                    with urllib.request.urlopen(MEDIA+name, timeout=120) as resp, temporary.open("wb") as f:
                        for block in iter(lambda: resp.read(2**20), b""):
                            f.write(block)
                if temporary.stat().st_size != size or sha(temporary) != digest:
                    raise ValueError("Retrieved bytes differ from Git LFS pointer: " + name)
                temporary.replace(path)
                break
            except (OSError, ValueError):
                if attempt == 3:
                    raise
                time.sleep(2**attempt)
            finally:
                temporary.unlink(missing_ok=True)
    return {"path":name, "bytes":size, "sha256":digest, "release_commit":COMMIT}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--destination", required=True, type=Path)
    parser.add_argument("--workers", default=4, type=int)
    args = parser.parse_args()
    rows = manifest(args.archive)
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        results = list(pool.map(lambda row: restore(row,args.destination), rows))
    (args.destination/"REFERENCE-MANIFEST.json").write_text(json.dumps(results, indent=2)+"\n")


if __name__ == "__main__":
    main()
