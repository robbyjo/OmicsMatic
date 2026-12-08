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
    dest="gs://fhs-data/joehanes/omicsmatic/references/ribowaltz/method-paper/"+path.name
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
    inputs=json.loads((root/"input-sources.json").read_text());tasks=[]
    for entry in inputs:
        assert sha(root/"refs"/entry["name"])==entry["sha256"]
        if entry["reference"]=="GENCODE/Ensembl reference":
            tasks.append((root/"refs"/entry["name"],[entry],entry["reference"]))
    metadata=[x for x in inputs if x["reference"] not in ("GENCODE/Ensembl reference","ENA public raw library byte range")]
    assert len(tasks)==4 and len(metadata)==26
    group=root/"riboWaltz-method-publication-metadata-and-source.tar.gz"
    archive_once(group,{x["name"]:root/"refs"/x["name"] for x in metadata})
    tasks.append((group,metadata,"PLOS article and supplements, original figure, historical package source files and GEO/ENA public metadata"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=5) as pool:
        refs=list(pool.map(pin,tasks))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",objects=refs,
        measured_library_accessions=["SRR5905825","SRR5905826","SRR6838651"],
        raw_library_ranges="32 MiB compressed prefixes retained separately in the verified scientific archive; 500,000 records per library used."),indent=2)+"\n")


def retain(root,dest):
    os.umask(0o077)
    dest.mkdir(parents=True,exist_ok=True)
    files=[p for d in ["original","packaged"] for p in (root/d).rglob("*") if p.is_file()]
    for pattern in ["mapping/*/annotation.tsv","mapping/*/measurement.json","mapping/*/fragments.tsv.gz",
                    "refs/*.prefix","refs/SRX*.tsv","review_*.py","review_*.R","REVIEW-*.json","published-offsets.json","input-sources.json"]:
        files+=list(root.glob(pattern))
    files=[p for p in files if p.name!="REVIEW-RETENTION.json" and p.suffix not in (".log",)]
    items={p.relative_to(root).as_posix():p for p in files}
    assert {"REVIEW-REFERENCES.json","REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json"}.issubset(items)
    assert len(list((root/"packaged").glob("*/sites.tsv")))==6
    bundle=dest/"method-paper-reanalysis.tar.gz"
    members=archive_once(bundle,items)
    digest=sha(bundle)
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=digest,members=members),indent=2)+"\n")
    receipt=dict(status="PASS",full_member_readback=True,archive_sha256=digest,
            archived_files=len(members),archive_bytes=bundle.stat().st_size,logical_bytes=sum(p.stat().st_size for p in items.values()),
            restoration="method-paper-reanalysis.tar.gz plus inventory.json in the private ribowaltz/method-publication-20261208 study-results directory")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=["references","archive"])
    p.add_argument("stage",type=Path);p.add_argument("--destination",type=Path)
    args=p.parse_args()
    if args.operation=="references":refs(args.stage.resolve())
    elif args.destination:retain(args.stage.resolve(),args.destination.expanduser())
    else:p.error("--destination required for archive")
