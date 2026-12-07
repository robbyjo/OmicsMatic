"""Preserve P204 public nonclinical references and existing scientific products separately."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/allelicseries/P204/"
REFERENCES={
    "refs/main.pdf":"PMC12808971.1.pdf","refs/mmc1.pdf":"PMC12808971.1-mmc1.pdf",
    "refs/wgEncodeGencodeCompV35.txt.gz":"wgEncodeGencodeCompV35.txt.gz",
    "annotations/gnomad-annotations.tsv":"gnomad-v3.1.2-64gene-coding-annotation.tsv",
    "refs/MVP.readme.docx":"MVP-20240719-public-release-documentation.docx",
    **{"refs/"+n+".metadata.txt":n+"-EUR-GIA-mean-release-metadata.txt" for n in ("TotChol","HDLC","LDLC","Trig")}}


def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def run(*cmd):
    return subprocess.check_output(cmd,stderr=subprocess.PIPE)


def reference(path,basename):
    uri=PREFIX+basename
    p=subprocess.run(["gcloud","storage","objects","describe",uri,"--format=json"],capture_output=True)
    if p.returncode:
        if not any(x in p.stderr.lower() for x in [b"not found",b"matched",b"does not exist",b"404"]):
            raise RuntimeError(p.stderr.decode())
        run("gcloud","storage","cp","--if-generation-match=0",str(path),uri)
        metadata=json.loads(run("gcloud","storage","objects","describe",uri,"--format=json"))
    else:metadata=json.loads(p.stdout)
    generation=str(metadata["generation"])
    assert generation.isdigit() and int(metadata["size"])==path.stat().st_size
    version=uri+"#"+generation
    digest=sha(path)
    if hashlib.sha256(run("gcloud","storage","cat",version)).hexdigest()!=digest:
        raise ValueError("Generation readback mismatch "+basename)
    return dict(uri=uri,generation=generation,bytes=path.stat().st_size,sha256=digest,restore=["gcloud","storage","cp",version,basename])


def protect_originals(scratch,archive):
    """Keep sole complete source inputs on the same host at their existing paths."""
    source_dir=scratch/"mvp"
    if source_dir.is_symlink() or not source_dir.is_dir():raise ValueError("Missing private original input directory")
    source_dir.chmod(0o700)
    traits={"Cholesterol":"TotChol","HDL":"HDLC","LDL":"LDLC","Triglycerides":"Trig"}
    records=[]
    for r in json.loads((scratch/"STUDY-MVP-SOURCES.json").read_text())["sources"]:
        original=source_dir/(traits[r["trait"]]+".tsv.gz")
        if original.is_symlink() or not original.is_file():raise ValueError("Missing complete local original")
        before=original.stat()
        digest=sha(original)
        if digest!=r["complete_source_sha256"] or before.st_size!=r["complete_source_bytes"] or original.stat().st_mtime_ns!=before.st_mtime_ns:
            raise ValueError("Changed complete local original")
        original.chmod(0o600)
        records.append({"path":str(original.resolve()),"bytes":before.st_size,"sha256":digest,"origin":r["upstream_summary"]})
    if {Path(x["path"]) for x in records}!=set(source_dir.resolve().iterdir()):raise ValueError("Unexpected original input files")
    private=archive/"complete-originals-preserved-in-place.json"
    private.write_text(json.dumps({"originals":records,"recovery":"Read the preserved in-place originals and verify SHA-256 before use. This directory is protected study storage."},indent=2)+"\n")
    private.chmod(0o600)
    assert json.loads(private.read_bytes())["originals"]==records
    return {"complete_original_files_protected_in_place":len(records),"complete_original_bytes_protected_in_place":sum(r["bytes"] for r in records),"complete_original_SHA256_readback":True}


def main(a):
    os.umask(0o077)
    a.archive.mkdir(parents=True,exist_ok=True,mode=0o700)
    protected=protect_originals(a.scratch,a.archive)
    refs=[reference(a.scratch/path,name) for path,name in REFERENCES.items()]
    inputs=list(p for p in (a.scratch/"study-data").rglob("*") if p.is_file())
    inputs+=list(p for p in (a.scratch/"direct-112").rglob("*") if p.name in {"fit.rds","warnings.txt","betas.tsv","pvalues.tsv"})
    inputs+=list(p for p in (a.scratch/"final"/"summary").rglob("*") if p.name in {"betas.tsv","pvalues.tsv","skat-rho.tsv","WARNINGS.md"})
    inputs+=list(p for p in (a.scratch/"final"/"original-summary").rglob("*") if p.name in {"upstream-warnings.txt"})
    inputs += [a.scratch/"final"/"statuses.json", a.scratch/"STUDY-MVP-SOURCES.json", a.scratch/"STUDY-MVP-VALIDATION.json", a.scratch/"STUDY-FIGURES.json"]
    results=[]
    for src in sorted(inputs):
        rel=src.relative_to(a.scratch)
        dst=a.archive/rel
        dst.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
        if not dst.exists():
            with src.open("rb") as source,dst.open("xb") as dest:shutil.copyfileobj(source,dest)
        digest=sha(src)
        if sha(dst)!=digest or dst.stat().st_size!=src.stat().st_size:raise ValueError("Private readback failure")
        results.append(dict(file=rel.as_posix(),sha256=digest,bytes=dst.stat().st_size))
    inventory={"verified_references":refs,"private_scientific_files":results,"private_restore":"Copy the relative inventory members preserving directory names, verifying the recorded SHA256 after each copy."}
    (a.archive/"scientific-inventory.json").write_text(json.dumps(inventory,indent=2)+"\n")
    assert json.loads((a.archive/"scientific-inventory.json").read_bytes())==inventory
    a.out.write_text(json.dumps(dict(status="PASS",reusable_public_reference_objects=len(refs),reusable_public_reference_bytes=sum(r["bytes"] for r in refs),
        full_GCS_generation_readback=True,private_scientific_files=len(results),private_scientific_bytes=sum(r["bytes"] for r in results),
        full_private_readback=True,**protected,scope="Published article and supplement, coding annotations, GENCODE coordinates and public release metadata in GCS. Regional MVP scientific inputs, original R models, numerical outputs, per-rho results and warnings retained privately."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["scratch","archive","out"]:p.add_argument("--"+k,type=Path,required=True)
    main(p.parse_args())
