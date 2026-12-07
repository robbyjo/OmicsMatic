"""Restore the frozen public conservation track and retain both independent fits and packaged human results."""
import argparse
from pathlib import Path
import hashlib
import json
import os
import subprocess
import tarfile
import tempfile

p=argparse.ArgumentParser();p.add_argument("--work",type=Path,required=True)
p.add_argument("--reference",action="store_true");p.add_argument("--retain",action="store_true")
p.add_argument("--private-dir",type=Path);o=p.parse_args();w=o.work.resolve()
def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def emit(name,x):(w/name).write_text(json.dumps(x,indent=2)+"\n")
inputs=json.loads((w/"inputs.json").read_bytes())
if o.reference:
    ref=inputs["phyloP"];f=w/"refs"/ref["file"]
    assert f.stat().st_size==ref["bytes"] and digest(f)==ref["sha256"]
    uri="gs://fhs-data/joehanes/omicsmatic/references/staar/ldlr-hg19/"+f.name
    cli=["gcloud","--quiet","storage"];describe=cli+["objects","describe",uri,"--format=json"]
    meta=subprocess.run(describe,capture_output=True)
    if meta.returncode:
        subprocess.run(cli+["cp","--if-generation-match=0",str(f),uri],check=True)
        meta=subprocess.run(describe,capture_output=True,check=True)
    generation=str(json.loads(meta.stdout)["generation"]);full=uri+"#"+generation
    with tempfile.TemporaryDirectory(dir=w) as tmp:
        back=Path(tmp)/f.name;subprocess.run(cli+["cp",full,str(back)],check=True)
        assert back.stat().st_size==ref["bytes"] and digest(back)==ref["sha256"]
    emit("ADAPTER-REFERENCES.json",dict(status="PASS",new_reference=ref|dict(uri=uri,generation=generation,readback=True,
        restore=["gcloud","storage","cp",full,f.name]),reused_references=inputs["prior_references"],reused_generation_readbacks=3))
if o.retain:
    assert o.private_dir and json.loads((w/"ADAPTER-HUMAN.json").read_bytes())["status"]=="PASS"
    assert json.loads((w/"ADAPTER-REFERENCES.json").read_bytes())["new_reference"]["readback"]
    os.umask(0o077)
    dest=o.private_dir.resolve();dest.mkdir(parents=True,exist_ok=True)
    files=[w/"inputs.json"]
    for cohort in ["expression","binary"]:
        files+=sorted((w/cohort).glob("*.tsv"))
        for release in ["0.9.6","0.9.8.2"]:
            key=f"{release}-{cohort}"
            files+=sorted((w/("direct-"+key)).glob("*.rds"))
            directory=w/("package-"+key)
            files+=sorted(directory.glob("*.tsv"))+sorted((directory/"original").glob("*.rds"))+[directory/"model.txt"]
    members={str(f.relative_to(w)):(f.stat().st_size,digest(f)) for f in files}
    def verify(path):
        with tarfile.open(path,"r:gz") as tar:
            assert len(tar.getnames())==len(members) and set(tar.getnames())==set(members)
            for m in tar.getmembers():
                assert m.isfile()
                with tar.extractfile(m) as f:
                    assert (m.size,hashlib.file_digest(f,"sha256").hexdigest())==members[m.name]
    archive=dest/"ldlr-staar-models.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as tmp:staged=Path(tmp.name)
        try:
            with tarfile.open(staged,"w:gz",dereference=True) as tar:
                for f in files:tar.add(f,arcname=str(f.relative_to(w)),recursive=False)
            verify(staged);os.link(staged,archive)
        finally:staged.unlink(missing_ok=True)
    verify(archive)
    (dest/"inventory.json").write_text(json.dumps(members,indent=2)+"\n")
    emit("ADAPTER-PRIVATE-RETENTION.json",dict(status="PASS",scope="Measured public LDLR genotype/samples/annotation inputs, four direct human cohort fits and original saved models and complete corresponding packaged results.",
        files=len(files),uncompressed_bytes=sum(n for n,h in members.values()),archive_bytes=archive.stat().st_size,archive_sha256=digest(archive),full_private_readback=True))
