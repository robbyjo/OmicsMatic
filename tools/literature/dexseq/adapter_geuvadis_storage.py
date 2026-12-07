"""Keep the source transcript map in GCS and all individual-level scientific inputs and outputs in private storage."""
import argparse
from pathlib import Path
import hashlib
import json
import os
import subprocess
import tarfile
import tempfile

p=argparse.ArgumentParser(description=__doc__)
p.add_argument("--work",required=True,type=Path)
p.add_argument("--private-dir",type=Path)
p.add_argument("--reference",action="store_true")
p.add_argument("--retain",action="store_true")
o=p.parse_args()
work=o.work.resolve()
def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()
def save(name,data): (work/name).write_text(json.dumps(data,indent=2)+"\n")
if o.reference:
    rec=json.loads((work/"input-record.json").read_text())
    row=next(x for x in rec["sources"] if x["file"]=="tx2gene.csv")
    target="gs://fhs-data/joehanes/omicsmatic/references/dexseq/geuvadis/"+rec["source_revision"]+"/tx2gene.csv"
    cli=["gcloud","--quiet","storage"]
    cmd=cli+["objects","describe",target,"--format=json"]
    info=subprocess.run(cmd,capture_output=True)
    if info.returncode:
        subprocess.run(cli+["cp","--if-generation-match=0",str(work/"refs"/row["file"]),target],check=True)
        info=subprocess.run(cmd,check=True,capture_output=True)
    gen=str(json.loads(info.stdout)["generation"])
    full=target+"#"+gen
    with tempfile.TemporaryDirectory(dir=work) as tmp:
        back=Path(tmp)/row["file"]
        subprocess.run(cli+["cp",full,str(back)],check=True)
        assert back.stat().st_size==row["bytes"] and digest(back)==row["sha256"]
    save("ADAPTER-REFERENCES.json",dict(status="PASS",source=row["url"],bytes=row["bytes"],sha256=row["sha256"],
        generation=gen,uri=target,full_readback=True,restore=["gcloud","storage","cp",full,row["file"]]))
if o.retain:
    assert o.private_dir and json.loads((work/"ADAPTER-GEUVADIS.json").read_text())["status"]=="PASS"
    assert json.loads((work/"ADAPTER-REFERENCES.json").read_text())["status"]=="PASS"
    os.umask(0o077)
    dest=o.private_dir.resolve()
    dest.mkdir(parents=True,exist_ok=True)
    files=[work/"input-record.json"]
    files += [f for folder in ["input","refs","direct-standard","direct-p201"] for f in sorted((work/folder).iterdir())
              if f.is_file() and f.name not in ("tx2gene.csv","direct.log")]
    for case in ["package-standard","package-p201"]:
        files += [f for f in sorted((work/case).rglob("*")) if f.is_file()
            and (f.suffix in (".tsv",".rds") or f.name in ("model.txt","upstream-warnings.txt"))]
    members={str(f.relative_to(work)):(f.stat().st_size,digest(f)) for f in files}
    def verify(path):
        with tarfile.open(path,"r:gz") as tar:
            assert len(tar.getnames())==len(members) and set(tar.getnames())==set(members)
            for m in tar.getmembers():
                with tar.extractfile(m) as stream:
                    assert members[m.name]==(m.size,hashlib.file_digest(stream,"sha256").hexdigest())
    archive=dest/"geuvadis-transcript-analysis.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as tmp: temp=Path(tmp.name)
        try:
            with tarfile.open(temp,"w:gz",dereference=True) as tar:
                for f in files: tar.add(f,arcname=str(f.relative_to(work)),recursive=False)
            verify(temp)
            os.link(temp,archive)
        finally: temp.unlink(missing_ok=True)
    verify(archive)
    (dest/"inventory.json").write_text(json.dumps(members,indent=2)+"\n")
    save("ADAPTER-PRIVATE-RETENTION.json",dict(status="PASS",scope="Public source-distributed GEUVADIS transcript quantifications and sample metadata; genotype reference response; joined transcript inputs and both independent/direct and packaged statistical results.",
        retained_files=len(files),uncompressed_bytes=sum(s for s,h in members.values()),archive_bytes=archive.stat().st_size,
        archive_sha256=digest(archive),full_private_readback=True))
