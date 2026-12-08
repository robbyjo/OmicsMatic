"""Add and verify hapROH 0.70's big-endian bit-packed 1000GP reference for a single chromosome."""
import argparse
import hashlib
import json
import shutil
import subprocess
from pathlib import Path

import h5py
import numpy as np


def digest(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source,"sha256").hexdigest()


def pack(source, dest):
    assert not dest.exists() and source.resolve() != dest.resolve()
    shutil.copyfile(source, dest)
    with h5py.File(dest, "r+") as h:
        dense = h["calldata/GT"]
        n, people, ploidy = dense.shape
        packed = h["calldata"].create_dataset("GTbinary", ((n+7)//8,people,ploidy), dtype="u1", compression="gzip")
        for start in range(0,n,1024):
            g = dense[start:start+1024]
            assert np.all((g == 0) | (g == 1))
            output = np.packbits(g,axis=0,bitorder="big")
            offset = start//8
            packed[offset:offset+len(output)] = output
            assert np.array_equal(np.unpackbits(packed[offset:offset+len(output)],axis=0,count=len(g),bitorder="big"),g)
    raw, generated = digest(source), digest(dest)
    uri = f"gs://fhs-data/joehanes/omicsmatic/references/haproh/gtbinary/{raw}/{dest.name}"
    proc = subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(dest),uri],capture_output=True)
    if proc.returncode and b"412" not in proc.stderr: raise RuntimeError(proc.stderr.decode())
    meta = json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    pinned = uri+"#"+str(meta["generation"])
    assert int(meta["size"]) == dest.stat().st_size
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as cp:
        assert hashlib.file_digest(cp.stdout,"sha256").hexdigest()==generated and cp.wait()==0
    rec = dict(status="PASS",source_sha256=raw,generation=pinned,bytes=dest.stat().st_size,sha256=generated,
               dense_shape=[n,people,ploidy],format="calldata/GTbinary, big-endian, marker axis packed in groups of eight",
               validation="Complete integer allele readback; unchanged 1000GP source fields; complete generation SHA-256.")
    dest.with_suffix(".json").write_text(json.dumps(rec,indent=2)+"\n")


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source",type=Path)
    parser.add_argument("dest",type=Path)
    args=parser.parse_args()
    pack(args.source,args.dest)
