"""Archive and verify the tagged upstream source containing the original mouse control."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

SOURCE = "https://codeload.github.com/perslab/CELLEX/tar.gz/5b41b0505c734da42dc1b694b4f8aa46712ac9a8"
SHA = "6a504f394119cc295b351e6f199b758938c58223e9d2b62b3a418ffb79f7e012"
URI = "gs://fhs-data/joehanes/omicsmatic/references/cellex/upstream-mouse-1.2.2/cellex-v1.2.2.tar.gz"


def archive(path, receipt):
    if receipt.exists():
        raise ValueError("Choose a new receipt file")
    size = path.stat().st_size
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        raise ValueError("Archive differs from the original CELLEX 1.2.2 tag")
    # A simultaneous create or pre-existing object is accepted only after complete pinned readback.
    subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,URI],capture_output=True,text=True)
    check = subprocess.run(["gcloud","storage","objects","describe",URI,"--format=json"],check=True,
                           capture_output=True,text=True)
    meta = json.loads(check.stdout)
    gen = str(meta["generation"])
    if not gen.isdigit() or int(meta["size"]) != size:
        raise ValueError("Unexpected size or generation")
    pinned = URI + "#" + gen
    total = 0
    full = hashlib.sha256()
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as readback:
        for chunk in iter(lambda:readback.stdout.read(1024*1024),b""):
            total += len(chunk)
            full.update(chunk)
        if readback.wait() or total != size or full.hexdigest() != SHA:
            raise ValueError("Full pinned readback differs from original")
    record = {"release":"1.2.2","source_url":SOURCE,"license":"GPL-3.0",
              "role":"Public upstream source archive, released mouse expression and annotation inputs, and 18 reference tables",
              "uri":URI,"generation":gen,"sha256":SHA,"bytes":size,"full_generation_readback_verified":True,
              "gcs_crc32c":meta.get("crc32c_hash",meta.get("crc32c")),"restore":"gcloud storage cp '"+pinned+"' cellex-v1.2.2.tar.gz"}
    receipt.write_text(json.dumps(record,indent=2)+"\n")
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original_archive", type=Path)
    parser.add_argument("new_receipt", type=Path)
    a=parser.parse_args()
    print(json.dumps(archive(a.original_archive,a.new_receipt)))
