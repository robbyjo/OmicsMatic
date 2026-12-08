"""Preserve and fully reread the two public breakpoint panels and privately retained review outputs."""
import argparse
import contextlib
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile

PUBLIC="gs://fhs-data/joehanes/omicsmatic/references/manta/HCC1395-SEQC2-v1/"
ORIGINAL="gs://fhs-data/joehanes/omicsmatic/references/delly/HCC1395-SEQC2-v1/13059_2022_2816_MOESM4_ESM.xlsx"
GEN="1796712799356194"

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def refs(root):
    rows=[]
    for filename in ("SEQC2-S4.xlsx","truth-w0.bed","truth-w500.bed"):
        path=root/"refs"/filename
        if filename.endswith(".xlsx"):
            uri,gen=ORIGINAL,GEN
        else:
            uri=PUBLIC+filename
            x=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],capture_output=True,text=True)
            if x.returncode and not any(s in x.stderr.lower() for s in ("412","precondition","conditionnotmet")):
                raise RuntimeError(x.stderr)
            gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
        assert gen.isdigit()
        digest=sha(path)
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as p:
            assert hashlib.file_digest(p.stdout,"sha256").hexdigest()==digest and p.wait()==0
        rows.append(dict(name=filename,uri=uri,generation=gen,sha256=digest,bytes=path.stat().st_size,complete_readback=True,
            restore=["gcloud","storage","cp",uri+"#"+gen,filename]))
    (root/"REVIEW-REFERENCES.json").write_text(json.dumps(dict(status="PASS",reference_objects=rows,
        source_doi="10.1186/s13059-022-02816-6",derivation="One BED4 interval per published S4 breakpoint, exact point and a 500-base flank on both sides."),indent=2)+"\n")

def private(root,destination):
    os.umask(0o077);destination.mkdir(mode=0o700,parents=True,exist_ok=True)
    files=sorted([p for p in (root/"VCF").iterdir() if p.is_file()]+
        [p for p in (root/"package").glob("*/*/*") if p.is_file() and p.name in ("evidence.tsv","matches.tsv","candidates.vcf","support.tsv","summary.tsv")]+
        [p for p in (root/"independent").glob("*/*") if p.is_file() and p.name not in ("point-regions.bed","confidence-regions.bed")])
    files+=sorted(p for p in root.glob("REVIEW-*.json") if p.name!="REVIEW-RETENTION.json")
    assert len(list((root/"package").glob("*/*/candidates.vcf")))==176 and len(list((root/"VCF").glob("*.vcf.gz")))==11
    hashes={p.relative_to(root).as_posix():sha(p) for p in files}
    archive=destination/"Manta-SEQC2-site-reviews.tar.gz"
    if not archive.exists():
        with tempfile.NamedTemporaryFile(dir=destination,prefix="private.",delete=False) as tmp:
            name=Path(tmp.name)
        try:
            with tarfile.open(name,"w:gz",compresslevel=4) as t:
                for p in files:t.add(p,arcname=p.relative_to(root),recursive=False)
            os.link(name,archive)
        finally:name.unlink(missing_ok=True)
    recovered={}
    with tarfile.open(archive,"r|gz") as t:
        for entry in t:
            assert entry.isfile() and entry.name not in recovered
            with contextlib.closing(t.extractfile(entry)) as f:recovered[entry.name]=hashlib.file_digest(f,"sha256").hexdigest()
    assert recovered==hashes
    (destination/"inventory.json").write_text(json.dumps(dict(archive_sha256=sha(archive),members=hashes),indent=2)+"\n")
    (root/"REVIEW-RETENTION.json").write_text(json.dumps(dict(status="PASS",complete_readback=True,scientific_files=len(files),
        uncompressed_bytes=sum(p.stat().st_size for p in files),archive_bytes=archive.stat().st_size,archive_sha256=sha(archive),
        source_vcfs=11,site_projections=11,packaged_profiles=176,
        scope="Original VCFs and site-only projections, independent per-event and target results, packaged scientific tables and retained candidates. The private inventory binds each member hash."),indent=2)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("action",choices=["refs","private"]);p.add_argument("root",type=Path)
    p.add_argument("--destination",type=Path);a=p.parse_args()
    if a.action=="refs":refs(a.root)
    else:
        if not a.destination:p.error("private custody requires --destination")
        private(a.root.resolve(),a.destination.expanduser())
