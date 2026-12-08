"""Retain the public methods reference and private scientific results."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile
import urllib.request


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def references(root):
    source="https://raw.githubusercontent.com/MangiolaLaboratory/sccomp/84d9689d30927c151c00892b7c42816c9c60a0f9/"
    entries=[]
    for name,rel in [("method.R","dev/data_integration/estimate_datasets_and_save.R"),("figure1.R","dev/article_figures/figure1.R"),("figure3.R","dev/article_figures/figure3.R")]:
        p=root/"refs"/name
        data=urllib.request.urlopen(source+rel,timeout=30).read()
        if not p.exists():p.write_bytes(data)
        assert data==p.read_bytes()
        entries.append((name,source+rel,hashlib.sha256(data).hexdigest()))
    objects=[]
    for name,origin,expected in entries:
        p=root/"refs"/name
        uri="gs://fhs-data/joehanes/omicsmatic/references/sccomp/method-benchmark/"+name
        assert digest(p)==expected
        cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],text=True,capture_output=True)
        if cp.returncode and not any(x in cp.stderr.lower() for x in ("412","precondition","conditionnotmet")):
            raise ValueError(cp.stderr)
        gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
        assert gen.isdigit()
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as proc:
            assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==expected and proc.wait()==0
        objects.append(dict(uri=uri,generation=gen,bytes=p.stat().st_size,sha256=expected,complete_readback=True,
                            source_uri=origin,restore=["gcloud","storage","cp",uri+"#"+gen,name]))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",references=objects),indent=2)+"\n")


def archive(root,dest):
    os.umask(0o077)
    dest.mkdir(parents=True,exist_ok=True)
    files=[p for p in (root/"refs").iterdir() if p.is_file()]
    files.extend(p for p in (root/"derived").rglob("*") if p.is_file())
    for name in ("primary","all-cells"):
        files.extend((root/"work"/name/"stan").glob("*.csv"))
        files.append(root/"work"/name/"fit.rds")
    # Retain real fitted output once, preserving scientific versions with different contents.
    files.extend((root/"qualified").glob("*/*.tsv"))
    if (root/"packaged/pbmc-full-single-chain").exists():
        files.extend((root/"packaged/pbmc-full-single-chain").glob("*.tsv"))
    files.extend(root/n for n in ("REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-INITIAL.json","REVIEW-REFERENCES.json"))
    hashes={p.relative_to(root).as_posix():digest(p) for p in files}
    assert len(hashes)==len(files) and len(files)>55
    out=dest/"melanoma-PBMC-counts-Stan-predictions.tar.gz"
    if not out.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as f: tmp=Path(f.name)
        try:
            with tarfile.open(tmp,"w:gz",compresslevel=3) as t:
                for p in sorted(files): t.add(p,arcname=p.relative_to(root),recursive=False)
            os.link(tmp,out)
        finally:tmp.unlink(missing_ok=True)
    actual={}
    with tarfile.open(out,"r|gz") as t:
        for member in t:
            assert member.isfile() and member.name not in actual
            with t.extractfile(member) as f:actual[member.name]=hashlib.file_digest(f,"sha256").hexdigest()
    assert actual==hashes
    (dest/"inventory.json").write_text(json.dumps(dict(archive_sha256=digest(out),members=hashes),indent=2)+"\n")
    receipt=dict(status="PASS",scientific_files=len(hashes),logical_bytes=sum(p.stat().st_size for p in files),archive_bytes=out.stat().st_size,
                 archive_sha256=digest(out),all_members_fully_reread=True,
                 scope="Original melanoma cell-to-biopsy and cluster assignment tables, source and re-estimated human composition data, real chain-specific fits, posterior coefficients and predictions, and independent PBMC generated-quantities predictions.")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(receipt,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["reference","private"])
    p.add_argument("root",type=Path)
    p.add_argument("--destination",type=Path)
    a=p.parse_args()
    if a.action=="reference":references(a.root.resolve())
    elif a.destination:archive(a.root.resolve(),a.destination.expanduser())
    else:p.error("private requires --destination")
