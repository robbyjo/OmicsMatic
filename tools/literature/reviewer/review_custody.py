"""Retain the public methods reference and private scientific results."""
import argparse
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


def references(root):
    name="PMC9367089.1.xml"
    p=root/"refs"/name
    uri="gs://fhs-data/joehanes/omicsmatic/references/reviewer/method-publications/"+name
    assert digest(p)=="cb738bda2751f5b3ee9b395328bc20fc04d6e8afe7355ad888a7689adfbb921b"
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],text=True,capture_output=True)
    if cp.returncode and not any(x in cp.stderr.lower() for x in ("412","precondition","conditionnotmet")):
        raise ValueError(cp.stderr)
    gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
    assert gen.isdigit()
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as g:
        assert hashlib.file_digest(g.stdout,"sha256").hexdigest()==digest(p) and g.wait()==0
    obj=dict(uri=uri,generation=gen,bytes=p.stat().st_size,sha256=digest(p),complete_readback=True,
             source_uri="https://pmc-oa-opendata.s3.amazonaws.com/PMC9367089.1/PMC9367089.1.xml",
             citation="Dolzhenko et al. 2022, 10.1186/s13073-022-01085-z",license="CC BY 4.0",
             restore=["gcloud","storage","cp",uri+"#"+gen,name])
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",references=[obj]),indent=2)+"\n")


def archive(root,dest):
    os.umask(0o077)
    dest.mkdir(parents=True,exist_ok=True)
    files = [p for name in ("refs","published","hg002") for p in (root/name).rglob("*") if p.is_file()]
    files.extend((root/"qualified").glob("*/*.tsv"))
    files.extend([root/"REVIEW-PACKAGE.json",root/"REVIEW-DIRECT.json",root/"REVIEW-REFERENCES.json"])
    hashes={p.relative_to(root).as_posix():digest(p) for p in files}
    assert len(hashes)==len(files) and len(files)>800
    out=dest/"publication-figures-and-HG002-assembly.tar.gz"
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
                 scope="Original method supplements, table and plot archive, HG002 figure and assembly inputs, complete checked native allele, position and verdict tables.")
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
