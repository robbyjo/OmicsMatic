"""Verify immutable sources and a separate local scientific archive on the results host."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile


def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def archive(path,items):
    expected={k:sha(v) for k,v in sorted(items.items())}
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=path.parent,delete=False) as f:temp=Path(f.name)
        try:
            with tarfile.open(temp,"w:gz",compresslevel=3) as tar:
                for k,v in sorted(items.items()):tar.add(v,arcname=k,recursive=False)
            os.link(temp,path)
        finally:temp.unlink(missing_ok=True)
    with tarfile.open(path,"r|gz") as tar:
        observed={m.name:hashlib.file_digest(tar.extractfile(m),"sha256").hexdigest() for m in tar}
    if expected!=observed:raise ValueError("Archive differs from measured sources")
    return expected


def pin(task):
    path,entries=task
    url="gs://fhs-data/joehanes/omicsmatic/references/star-fusion/method-benchmark/"+path.name
    digest=sha(path)
    ready=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),url],capture_output=True,text=True)
    if ready.returncode and not any(t in ready.stderr.lower() for t in ["412","precondition","conditionnotmet"]):raise RuntimeError(ready.stderr)
    generation=subprocess.check_output(["gcloud","storage","objects","describe",url,"--format=value(generation)"],text=True).strip()
    assert generation.isdigit()
    full=url+"#"+generation
    with subprocess.Popen(["gcloud","storage","cat",full],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==digest and proc.wait()==0
    return dict(uri=url,generation=generation,bytes=path.stat().st_size,sha256=digest,original_sources=entries,full_readback=True,
                restore=["gcloud","storage","cp",full,path.name])


def references(root):
    src=json.loads((root/"source-files.json").read_text());tasks=[];meta={}
    for entry in src:
        p=root/"refs"/entry["name"]
        assert sha(p)==entry["sha256"]
        if p.name.endswith((".zip",".tsv",".xlsx")):tasks.append((p,[entry]))
        else:meta[p.name]=p
    assert len(tasks)==3
    packed=root/"star-fusion-benchmark-source-documents.tar.gz";archive(packed,meta)
    tasks.append((packed,[e for e in src if e["name"] in meta]))
    with ThreadPoolExecutor(max_workers=4) as pool:objects=list(pool.map(pin,tasks))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=objects,
        public_library_observations="Read sequences were streamed only for counting. REVIEW-ORIGINAL.json records immutable Zenodo sources, source MD5, observed full-stream SHA256 and complete record counts."),indent=2)+"\n")

def retain(root,dest):
    os.umask(0o077);dest.mkdir(parents=True,exist_ok=True)
    items=[v for v in (root/"data").glob("*") if v.is_file()]
    items+=list((root/"direct").glob("*/ffpm.tsv"))+list((root/"checks").glob("*.json"))
    items+=list(root.glob("review_*.py"))+list(root.glob("REVIEW-*.json"))+[root/"source-files.json",root/"fragment-counts.json"]
    files={p.relative_to(root).as_posix():p for p in items if p.is_file() and p.name!="REVIEW-RETENTION.json"}
    assert {"REVIEW-PUBLISHED.json","REVIEW-REFERENCES.json","REVIEW-ORIGINAL.json","REVIEW-COMPARISON.json","REVIEW-FINAL.json"}.issubset(files)
    packed=dest/"published-cell-line-analyses.tar.gz";members=archive(packed,files);digest=sha(packed)
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=digest,members=members),indent=2)+"\n")
    receipt=dict(status="PASS",full_member_readback=True,archived_files=len(members),archive_sha256=digest,
                 archive_bytes=packed.stat().st_size,logical_bytes=sum(v.stat().st_size for v in files.values()),
                 restoration="Private study-results/star-fusion/method-publication-20261208 with published-cell-line-analyses.tar.gz and inventory.json plus the public reference generations in REVIEW-REFERENCES.json.")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=["references","archive"]);p.add_argument("root",type=Path);p.add_argument("--destination",type=Path);a=p.parse_args()
    if a.operation=="references":references(a.root.resolve())
    elif a.destination:retain(a.root.resolve(),a.destination.expanduser())
    else:p.error("archive requires --destination")
