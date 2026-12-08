"""Pin the mouse input objects and fully reread scientific outputs before retiring a benchmark stage."""
import argparse
import concurrent.futures
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def ref(root,p,source,member):
    uri="gs://fhs-data/joehanes/omicsmatic/references/tissue/method-fig2/"+member
    h=digest(p)
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
    if cp.returncode and not any(s in cp.stderr.lower() for s in ("412","precondition","conditionnotmet")):
        raise RuntimeError(cp.stderr)
    g=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
    assert g.isdigit()
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+g],stdout=subprocess.PIPE) as job:
        assert hashlib.file_digest(job.stdout,"sha256").hexdigest()==h and job.wait()==0
    return dict(uri=uri,generation=g,bytes=p.stat().st_size,sha256=h,full_readback=True,original_source=source,
                restore=["gcloud","storage","cp",uri+"#"+g,member])


def references(root):
    inventory=json.loads((root/"restored/input-sources.json").read_bytes())
    todo=[]
    for name,member in inventory["sources"].items():
        p=root/"restored"/(name+".gz")
        assert digest(p)==digest(root/"measurements"/(name+".gz"))
        with gzip.open(p,"rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==member["sha256"]
        todo.append((p,"Zenodo 10.5281/zenodo.8259942, DataUploadFinal.tar.gz, "+member["tar_member"],name+".gz"))
    todo.extend([(root/"method-paper.pdf","https://web.stanford.edu/group/brunet/Sun%20et%20al%202024.pdf","method-paper.pdf"),
                 (root/"figure2.ipynb","https://github.com/sunericd/tissue-figures-and-analyses/blob/d3cdb4daf8c430bfb667c68174b08f1e63a3acc1/notebooks/02_TISSUE_prediction_intervals.ipynb","figure2.ipynb")])
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        entries=list(pool.map(lambda it:ref(root,*it),todo))
    record=dict(status="PASS",scope="Two mouse assays, the original plot-producing notebook and the publisher-formatted article",
                data_archive_validation=inventory,objects=entries)
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(record,indent=2)+"\n")


def retain(root,dest):
    os.umask(0o077);dest.mkdir(parents=True,exist_ok=True)
    inputs=[p for p in (root/"direct").rglob("*") if p.is_file()]
    for name in ["tested-initial","qualified"]:
        inputs.extend((root/name).rglob("*.tsv"));inputs.extend((root/name).rglob("WARNINGS.md"))
    inputs.extend(root/n for n in ["REVIEW-INITIAL.json","REVIEW-COMPARISON.json","REVIEW-REFERENCES.json","REVIEW-PUBLISHED.json"])
    expected={p.relative_to(root).as_posix():digest(p) for p in inputs}
    assert len(expected)>=16 and len(expected)==len(inputs)
    archive=dest/"mouse-heldout-intervals.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as f:tmp=Path(f.name)
        try:
            with tarfile.open(tmp,"w:gz",compresslevel=2) as t:
                for name in sorted(expected):t.add(root/name,arcname=name,recursive=False)
            os.link(tmp,archive)
        finally:tmp.unlink(missing_ok=True)
    with tarfile.open(archive,"r|gz") as t:
        recovered={m.name:hashlib.file_digest(t.extractfile(m),"sha256").hexdigest() for m in t}
    assert expected==recovered
    h=digest(archive)
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=h,members=expected),indent=2)+"\n")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(dict(status="PASS",archive_sha256=h,full_member_readback=True,
        archive_bytes=archive.stat().st_size,logical_bytes=sum(p.stat().st_size for p in inputs),archived_files=len(expected),
        scope="Two mouse method-paper cohorts, direct held-out intervals, original profiles, qualified numerical tables and public validation receipts."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("operation",choices=["references","archive"]);p.add_argument("root",type=Path);p.add_argument("--destination",type=Path)
    args=p.parse_args()
    if args.operation=="references":references(args.root.resolve())
    elif args.destination:retain(args.root.resolve(),args.destination.expanduser())
    else:p.error("--destination is required for archive")
