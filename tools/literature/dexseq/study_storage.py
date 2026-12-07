"""Pin the published P201 input generations and retain study-derived products on the private results host."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/dexseq/P201/"
ENSEMBL = "https://ftp.ensembl.org/pub/release-110/gtf/homo_sapiens/"
GTF = "Homo_sapiens.GRCh38.110.chr_patch_hapl_scaff.gtf.gz"
SOURCES = {"mmc2.zip":"https://pmc-oa-opendata.s3.amazonaws.com/PMC11568790.1/mmc2.zip", GTF:ENSEMBL+GTF,"CHECKSUMS":ENSEMBL+"CHECKSUMS"}


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def freeze_reference(root, name):
    path = root/name
    uri = PREFIX+name
    describe = ["gcloud","storage","objects","describe",uri,"--format=json"]
    query = subprocess.run(describe,capture_output=True)
    if query.returncode:
        if not any(s in query.stderr.lower() for s in [b"not found",b"does not exist",b"404",b"matched"]):
            raise RuntimeError(query.stderr.decode())
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],capture_output=True,check=True)
        query = subprocess.run(describe,capture_output=True,check=True)
    meta = json.loads(query.stdout)
    generation = str(meta["generation"])
    if not generation.isdigit() or int(meta["size"])!=path.stat().st_size:
        raise ValueError("Unexpected object generation metadata")
    version = uri+"#"+generation
    with tempfile.TemporaryFile() as log:
        with subprocess.Popen(["gcloud","storage","cat",version],stdout=subprocess.PIPE,stderr=log) as reader:
            actual = hashlib.file_digest(reader.stdout,"sha256").hexdigest()
            if reader.wait():
                raise RuntimeError("Generation readback failed")
    if sha(path)!=actual:
        raise ValueError("Object checksum mismatch")
    return dict(name=name,source=SOURCES[name],uri=uri,generation=generation,bytes=path.stat().st_size,sha256=actual,
                restore=["gcloud","storage","cp",version,name])


def references(args):
    checksum = next(line for line in (args.work/"CHECKSUMS").read_text().splitlines() if line.split()[-1]==GTF)
    result = subprocess.check_output(["sum","-r",str(args.work/GTF)],text=True)
    if [int(i) for i in result.split()[:2]] != [int(i) for i in checksum.split()[:2]]:
        raise ValueError("Ensembl distribution checksum mismatch")
    with ThreadPoolExecutor(max_workers=3) as pool:
        receipts = list(pool.map(lambda n: freeze_reference(args.work,n),SOURCES))
    receipt = dict(status="PASS",all_bytes_read_back=True,references=receipts)
    args.out.write_text(json.dumps(receipt,indent=2)+"\n")


def private(args):
    if not args.archive:
        raise ValueError("Provide the private result archive")
    os.umask(0o077)
    args.archive.mkdir(parents=True,exist_ok=True,mode=0o700)
    names = ["IsoformSwitchingAnalysis.R","study/STUDY-TABLES.json","study/published-switches.tsv","study/source-transcript-map.tsv","STUDY-NATIVE.json"]
    names.extend(str(p.relative_to(args.work)) for p in sorted((args.work/"native").rglob("*.tsv")))
    checked = []
    for name in names:
        source=args.work/name
        target=args.archive/name
        target.parent.mkdir(parents=True,exist_ok=True,mode=0o700)
        if not target.exists():
            with source.open("rb") as reader,target.open("xb") as writer:
                shutil.copyfileobj(reader,writer)
        if sha(source)!=sha(target):
            raise ValueError("Private result readback mismatch")
        checked.append(dict(name=name,bytes=target.stat().st_size,sha256=sha(target)))
    original = next(r for r in checked if r["name"]=="IsoformSwitchingAnalysis.R")
    if original["sha256"]!="3941afe2792b23b19b91c619fcf053dcfd0fb716ee2da2a370cc3db3a1bca1a0":
        raise ValueError("Pinned study source changed")
    refs = json.loads((args.work/"STUDY-REFERENCES.json").read_bytes())
    manifest = dict(archive=str(args.archive),source_references=refs["references"],private_study_files=checked,
                    study_source="https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/ISA/IsoformSwitchingAnalysis.R")
    path = args.archive/"scientific-inventory.json"
    path.write_text(json.dumps(manifest,indent=2)+"\n")
    assert json.loads(path.read_bytes())==manifest
    public = dict(status="PASS",public_reference_generations=len(refs["references"]),public_reference_bytes=sum(r["bytes"] for r in refs["references"]),
                  complete_reference_readback=True,private_scientific_files=len(checked),private_scientific_bytes=sum(r["bytes"] for r in checked),
                  complete_private_readback=True,scope="Pinned public supplements and Ensembl references, published aggregate P201 contrasts, source and checked package comparisons.")
    args.out.write_text(json.dumps(public,indent=2)+"\n")


def confirm(args):
    """Bind a subsequent executable to the complete preserved scientific outputs."""
    if not args.archive or not args.final_output or not args.final_receipt:
        raise ValueError("Supply the private archive, final output directory and final scientific receipt")
    os.umask(0o077)
    inventory=args.archive/"scientific-inventory.json"
    manifest=json.loads(inventory.read_bytes())
    rows={row["name"]:row for row in manifest["private_study_files"]}
    for name,row in rows.items():
        stored=args.archive/name
        if stored.stat().st_size!=row["bytes"] or sha(stored)!=row["sha256"]:
            raise ValueError("Private result changed")
    old={Path(p).relative_to("native") for p in rows if p.startswith("native/")}
    new={p.relative_to(args.final_output) for p in args.final_output.rglob("*.tsv")}
    if new!=old or len(new)!=3:
        raise ValueError("Study output files changed")
    for p in new:
        if sha(args.final_output/p)!=sha(args.archive/"native"/p):
            raise ValueError("Final scientific TSV changed: "+str(p))
    final=json.loads(args.final_receipt.read_bytes())
    previous=json.loads((args.archive/"STUDY-NATIVE.json").read_bytes())
    if final["profiles"]!=previous["profiles"] or final["status"]!="PASS":
        raise ValueError("Final candidate scientific verification changed")
    target=args.archive/args.final_receipt.name
    if not target.exists():
        with args.final_receipt.open("rb") as r,target.open("xb") as w:shutil.copyfileobj(r,w)
    if sha(target)!=sha(args.final_receipt):
        raise ValueError("Updated study receipt readback mismatch")
    rows[target.name]=dict(name=target.name,bytes=target.stat().st_size,sha256=sha(target))
    manifest["private_study_files"]=list(rows.values())
    manifest["final_output_restore"]={str(Path(args.final_output.name)/p):str(Path("native")/p) for p in sorted(new)}
    manifest["final_jar_sha256"]=final["jar_sha256"]
    pending=inventory.with_suffix(".pending")
    pending.write_text(json.dumps(manifest,indent=2)+"\n")
    pending.replace(inventory)
    assert json.loads(inventory.read_bytes())==manifest
    public=json.loads(args.out.read_bytes())
    public.update(private_scientific_files=len(rows),private_scientific_bytes=sum(r["bytes"] for r in rows.values()),
                  final_study_TSVs_byte_identical_to_private_results=len(new),final_jar_sha256=final["jar_sha256"])
    args.out.write_text(json.dumps(public,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["references","private","confirm"])
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--archive",type=Path)
    p.add_argument("--final-output",type=Path)
    p.add_argument("--final-receipt",type=Path)
    args=p.parse_args()
    {"references":references,"private":private,"confirm":confirm}[args.operation](args)
