"""Compare Java standalone merges with the separate original extract --mergeContext path on matched alignments."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile

def verify(root,products):
    native=json.loads((root/"NATIVE-COMPARISON.json").read_bytes())
    orig=json.loads((root/"ORIGINAL-RETENTION.json").read_bytes())
    assert native["jar_sha256"]==orig["jar_sha256"]
    archive=Path(os.path.expandvars(orig["private_archive"]))
    with archive.open("rb") as f:
        assert hashlib.file_digest(f,"sha256").hexdigest()==orig["sha256"]
    records={}
    with tarfile.open(archive) as tf:
        for chrom in ("chr1","chr21"):
            for ctx in ("CpG","CHG","CHH"):
                key=chrom+"-"+ctx
                member="direct/"+chrom+"-integrated-merge/calls_"+ctx+".bedGraph"
                integrated=tf.extractfile(member).read()
                merged=(root/products/key/"merged.bedGraph").read_bytes()
                assert hashlib.sha256(merged).hexdigest()==native["merge_profiles"][key]["sha256"]
                assert integrated.startswith(b"track ") and merged.startswith(b"track ")
                expected=integrated.split(b"\n",1)[1]
                assert expected==merged.split(b"\n",1)[1]
                records[key]={"identical_rows":expected.count(b"\n"),"data_bytes":len(expected),"data_sha256":hashlib.sha256(expected).hexdigest()}
    result={"status":"PASS","jar_sha256":native["jar_sha256"],"profiles":records,
            "scope":"All data rows in original extract --mergeContext and native standalone merge; track description headers are operation-specific."}
    (root/"NATIVE-INTEGRATED.json").write_text(json.dumps(result,indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("products");a=p.parse_args();verify(a.root,a.products)
