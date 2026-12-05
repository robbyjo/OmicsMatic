"""Create and read back the two public P228 source objects, or restore pinned copies."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
from urllib.parse import urlsplit

BASE = "gs://fhs-data/joehanes/omicsmatic/references/hicpro/P228-contacts-v1/"
DOI = "10.1016/j.ajhg.2025.07.020"
SOURCES = {
    "GSM9011325.pairs.gz": (
        "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9011nnn/GSM9011325/suppl/GSM9011325_hOrg_CTL_4_contacts.pairs.gz",
        3025824232, "de3513ba49cb8fff0a8e384acfb84edcb2b7f3b1f0e767d3a335c44b18a62278"),
    "mmc2.xlsx": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC12696504.1/mmc2.xlsx",
                  19535, "8169c01f23f69caa7b45f73442e186bb803c8ba8efa48f49dbe11c8f4b285bd0"),
}


def digest(stream, dest=None):
    sha = hashlib.sha256()
    size = 0
    for block in iter(lambda: stream.read(8 * 1024**2), b""):
        sha.update(block)
        size += len(block)
        if dest is not None:
            dest.write(block)
    return size, sha.hexdigest()


def readback(uri, expected, dest=None):
    with subprocess.Popen(["gcloud", "storage", "cat", uri], stdout=subprocess.PIPE) as child:
        with child.stdout as source:
            actual = digest(source, dest)
        if child.wait() != 0 or actual != expected:
            raise ValueError("Pinned generation readback failed: " + uri)


def archive(work):
    rows = []
    for local, (url, size, sha) in SOURCES.items():
        path = work / local
        with path.open("rb") as source:
            if digest(source) != (size, sha):
                raise ValueError("Local public reference differs: " + local)
        uri = BASE + Path(urlsplit(url).path).name
        describe = ["gcloud", "storage", "objects", "describe", uri, "--format=json"]
        if subprocess.run(describe, capture_output=True).returncode:
            env = dict(os.environ, CLOUDSDK_STORAGE_PARALLEL_COMPOSITE_UPLOAD_ENABLED="False")
            upload = subprocess.run(["gcloud", "storage", "cp", "--if-generation-match=0", str(path), uri],
                                    env=env, capture_output=True, text=True)
            if upload.returncode and "412" not in upload.stderr:
                raise RuntimeError(upload.stderr)
        meta = json.loads(subprocess.check_output(describe))
        generation = str(meta["generation"])
        if not generation.isdecimal() or int(meta["size"]) != size:
            raise ValueError("Object metadata differs: " + uri)
        pinned = uri + "#" + generation
        readback(pinned, (size, sha))
        rows.append(dict(local=local, source=url, uri=uri, generation=generation, bytes=size, sha256=sha,
                         restore=["gcloud", "storage", "cp", pinned, local]))
    return dict(doi=DOI, geo_series="GSE298284", geo_sample="GSM9011325", objects=rows,
                verification="SHA-256 and size checked over the entire pinned generation of each original public file.")


def restore(work, receipt):
    rows = receipt["objects"]
    if sorted(r["local"] for r in rows) != sorted(SOURCES):
        raise ValueError("Unexpected membership in receipt")
    work.mkdir(parents=True, exist_ok=True)
    for row in rows:
        name = row["local"]
        url, size, sha = SOURCES[name]
        uri = BASE + Path(urlsplit(url).path).name
        gen = row["generation"]
        if (row["source"], row["uri"], row["bytes"], row["sha256"]) != (url, uri, size, sha) or not gen.isdecimal():
            raise ValueError("Unexpected pinned source: " + name)
        path = work / name
        if path.exists():
            with path.open("rb") as stream:
                if digest(stream) != (size, sha):
                    raise ValueError("Existing destination differs: " + name)
            readback(uri + "#" + gen, (size, sha))
        else:
            temp = path.with_name(name + ".restoring")
            with temp.open("xb") as target:
                try:
                    readback(uri + "#" + gen, (size, sha), target)
                except BaseException:
                    temp.unlink()
                    raise
            try:
                os.link(temp, path)
            finally:
                temp.unlink()


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--work", type=Path, required=True)
    action = cli.add_mutually_exclusive_group(required=True)
    action.add_argument("--out", type=Path)
    action.add_argument("--restore", type=Path)
    args = cli.parse_args()
    if args.restore:
        restore(args.work, json.loads(args.restore.read_text()))
    else:
        result = archive(args.work)
        with args.out.open("x", encoding="utf-8", newline="\n") as stream:
            json.dump(result, stream, indent=2)
            stream.write("\n")
