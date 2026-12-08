"""Pin reusable public references and verify the separate measured-profile archive."""
import argparse
import concurrent.futures
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def archive_once(path,items):
    files={name:sha(p) for name,p in items.items()}
    if not path.exists():
        with tempfile.NamedTemporaryFile(delete=False,dir=path.parent) as stream:
            tmp=Path(stream.name)
        try:
            with tarfile.open(tmp,"w:gz",compresslevel=2) as tar:
                for name,p in sorted(items.items()):
                    tar.add(p,arcname=name,recursive=False)
            os.link(tmp,path)
        finally:
            tmp.unlink(missing_ok=True)
    with tarfile.open(path,"r|gz") as tar:
        check={m.name:hashlib.file_digest(tar.extractfile(m),"sha256").hexdigest() for m in tar}
    assert files==check
    return files


def pin(task):
    path,source,scope=task
    dest="gs://fhs-data/joehanes/omicsmatic/references/isoquant/method-paper/"+path.name
    digest=sha(path)
    res=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),dest],capture_output=True,text=True)
    if res.returncode and not any(x in res.stderr.lower() for x in ["412","precondition","conditionnotmet"]):
        raise RuntimeError(res.stderr)
    gen=subprocess.check_output(["gcloud","storage","objects","describe",dest,"--format=value(generation)"],text=True).strip()
    assert gen.isdigit()
    url=dest+"#"+gen
    with subprocess.Popen(["gcloud","storage","cat",url],stdout=subprocess.PIPE) as p:
        assert hashlib.file_digest(p.stdout,"sha256").hexdigest()==digest and p.wait()==0
    return dict(uri=dest,generation=gen,sha256=digest,bytes=path.stat().st_size,scope=scope,
                original_sources=source,full_readback=True,restore=["gcloud","storage","cp",url,path.name])


def refs(root):
    sources=json.loads((root/"source-files.json").read_text())
    tasks=[]
    for entry in sources["objects"]:
        path=root/"refs"/entry["name"]
        assert sha(path)==entry["sha256"]
        tasks.append((path,[entry],"Unmodified measured data deposited under CC BY 4.0"))
    assert len(tasks)==8
    name="gffcompare-0.12.6.Linux_x86_64.tar.gz"
    entry=next(x for x in sources["documentary_sources"] if x["name"]==name)
    tasks.append((root/"refs"/name,[entry],"Original GffCompare v0.12.6 executable"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        objects=list(pool.map(pin,tasks))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=objects,
        published_methods=["10.1038/s41587-022-01565-y","10.1038/s41467-024-51584-3"],
        related_documentary_sources=sources["documentary_sources"],early_record_label_conflict=sources["misnamed_early_release"]),indent=2)+"\n")


def retain(root,dest):
    os.umask(0o077)
    dest.mkdir(parents=True,exist_ok=True)
    files=[]
    for pattern in ["direct/*/SIRV/*","truth/*/*","packaged/*/*","data/sirv/*.tsv","data/pacbio/author-transcript-universe.txt",
                    "refs/record-*.json","review_*.py","review_*.R","REVIEW-*.json","source-files.json"]:
        files += [x for x in root.glob(pattern) if x.is_file() and x.suffix!=".log" and x.name!="REVIEW-RETENTION.json"]
    source=json.loads((root/"source-files.json").read_text())
    files.extend(root/"refs"/x["name"] for x in source["documentary_sources"] if not x["name"].startswith("gffcompare-"))
    items={p.relative_to(root).as_posix():p for p in files}
    assert {"REVIEW-REFERENCES.json","REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-EXTERNAL.json"}.issubset(items)
    assert len(list((root/"direct").glob("*/SIRV/SIRV.transcript_models.gtf")))==4
    bundle=dest/"isoquant-physical-rna-and-endogenous-benchmark.tar.gz"
    members=archive_once(bundle,items)
    digest=sha(bundle)
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=digest,members=members),indent=2)+"\n")
    receipt=dict(status="PASS",full_member_readback=True,archive_sha256=digest,archived_files=len(members),archive_bytes=bundle.stat().st_size,
            logical_bytes=sum(p.stat().st_size for p in items.values()),restoration="Archive and inventory.json in the private isoquant/method-publication-20261208 study-results directory, complemented by REVIEW-REFERENCES.json.")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=["references","archive"])
    p.add_argument("stage",type=Path);p.add_argument("--destination",type=Path)
    args=p.parse_args()
    if args.operation=="references":refs(args.stage.resolve())
    elif args.destination:retain(args.stage.resolve(),args.destination.expanduser())
    else:p.error("--destination required for archive")
