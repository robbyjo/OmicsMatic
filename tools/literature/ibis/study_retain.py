"""Privately retain and read back the original supplement and study products.

Choose an empty, access-controlled destination on the authorized analysis host. Only the
aggregate receipt is suitable for publication. The detailed manifest stays in the archive.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def retain(root,store):
    root=root.resolve();store=store.resolve()
    assert root!=store and root not in store.parents
    store.mkdir(parents=True,exist_ok=False,mode=0o700)
    base=["supp.pdf","negative-ids.txt","selected-aadr-meta.json","ancibd-measured.tsv","ancibd-measured.cm.tsv",
          "source-hazelton.ch3.h5","source-hazelton.ch3.vcf","prepared-hazelton.json","prepared-aadr.json","prepared-references.json"]
    for name in ["hazelton-gt","hazelton-gp99","negative-diploid"]:
        base += [name+ext for ext in [".bed",".bim",".fam"]]
    base+=["hazelton-gt.ancibd.tsv","negative-diploid.ancibd.tsv"]
    paths=[root/f for f in base]
    final=root/"verified-fam-aware"
    assert (root/"public/STUDY-NATIVE.json").is_file()
    for f in final.rglob("*"):
        if f.is_file() and (f.suffix in {".seg",".tsv"} or "warning" in f.name.lower()):
            paths.append(f)
    seen={};records=[]
    for f in sorted(set(paths)):
        assert f.is_file() and not f.is_symlink()
        rel=f.relative_to(root);dst=store/rel;dst.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
        before=sha(f)
        if before in seen:
            os.link(seen[before],dst)
        else:
            shutil.copyfile(f,dst);dst.chmod(0o600);seen[before]=dst
        assert sha(dst)==before and f.stat().st_size==dst.stat().st_size
        records.append(dict(path=str(rel),bytes=f.stat().st_size,sha256=before))
    manifest=store/"PRIVATE-MANIFEST.json";manifest.write_text(json.dumps(dict(objects=records,root=str(store)),indent=2)+"\n");manifest.chmod(0o600)
    second=json.loads(manifest.read_text());assert len(second["objects"])==len(records)
    for item in second["objects"]:assert sha(store/item["path"])==item["sha256"]
    receipt=dict(status="PASS",private_files_read_back=len(records),logical_bytes=sum(x["bytes"] for x in records),
                 unique_payloads=len(seen),unique_payload_bytes=sum(x.stat().st_size for x in seen.values()),full_second_readback=True,
                 scopes=["Source supplement and privately recovered cohort metadata","Three derived study PLINK panels",
                         "Source ancIBD VCF/HDF5 conversion and measured pair-level calls","Complete final direct, native, original-adapter and interval scoring scientific outputs"],
                 restoration="Use the restricted full manifest on the authorized host, which records all exact relative paths, checksums and sizes. Restore external references using STUDY-REFERENCES.json.")
    (root/"public/STUDY-PRIVATE-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("private_destination",type=Path)
    a=p.parse_args();retain(a.root,a.private_destination)
