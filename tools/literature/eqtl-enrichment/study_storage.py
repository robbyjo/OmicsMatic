"""Store paper-released eQTL references in versioned GCS and preserve scientific outputs on the results host."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tarfile

PREFIX="gs://fhs-data/joehanes/omicsmatic/references/eqtl-enrichment/P153/"
SOURCES={
 "p153-eqtl-release.tar.gz":"https://github.com/anderssonlab/scE2G_analysis/tree/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/3.Benchmarking/eQTL",
 "MOESM3.xlsx":"https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/41588_2026_2695_MOESM3_ESM.xlsx",
 "K562-score-projection.tar.gz":"https://data.broadinstitute.org/scE2Gpredictions/K562_Xu/scE2G/pairs.E2G.scE2G_multiome.res.tsv.gz"}


def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def archive_projection(src,target):
    names=["prediction-projection.json","predictions-fixed-and-all-peaks.bed","predictions.bed"]
    with target.open("wb") as raw,gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as gz,tarfile.open(fileobj=gz,mode="w") as out:
        for n in names:
            p=src/n;info=tarfile.TarInfo(n);info.size=p.stat().st_size;info.mode=0o644;info.mtime=0
            with p.open("rb") as f:out.addfile(info,f)
    with tarfile.open(target,"r:gz") as archive:
        for n in names:
            with archive.extractfile(n) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==sha(src/n)


def reference(path,source):
    uri=PREFIX+path.name
    def get():return subprocess.run(["gcloud","storage","objects","describe",uri,"--format=json"],capture_output=True)
    meta=get()
    if meta.returncode:
        if not any(x in meta.stderr.lower() for x in [b"not found",b"does not exist",b"404",b"matched"]):raise RuntimeError(meta.stderr.decode())
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True,capture_output=True)
        meta=get()
    meta.check_returncode();d=json.loads(meta.stdout);generation=str(d["generation"])
    assert generation.isdigit() and int(d["size"])==path.stat().st_size
    version=uri+"#"+generation
    data=subprocess.check_output(["gcloud","storage","cat",version],stderr=subprocess.PIPE)
    if hashlib.sha256(data).hexdigest()!=sha(path):raise ValueError("GCS generation readback mismatch")
    return dict(source=source,uri=uri,generation=generation,local_name=path.name,bytes=path.stat().st_size,sha256=sha(path),restore=["gcloud","storage","cp",version,path.name])


def main(a):
    os.umask(0o077);a.archive.mkdir(parents=True,exist_ok=True,mode=0o700)
    source=a.scratch/"refs"
    archive_projection(a.scratch/"k562-complete",source/"K562-score-projection.tar.gz")
    refs=[reference(source/n,u) for n,u in SOURCES.items()]
    files=[a.scratch/n for n in ["STUDY-FIGURES.json","STUDY-K562.json","STUDY-NATIVE.json","counts.tsv","expected.tsv"]]
    files.extend(p for d in ["final-metrics","final-k562"] for p in (a.scratch/d).glob("*.tsv"))
    files.extend(a.scratch/"k562-complete"/n for n in ["map.tsv","variants.bed","variant-projection.json"])
    private=[]
    for f in sorted(files):
        rel=f.relative_to(a.scratch);dst=a.archive/rel
        dst.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
        if not dst.exists():
            with f.open("rb") as r,dst.open("xb") as w:shutil.copyfileobj(r,w)
        if sha(dst)!=sha(f):raise ValueError("Private readback mismatch")
        private.append(dict(path=str(rel),bytes=dst.stat().st_size,sha256=sha(dst)))
    manifest={"reference_generations":refs,"private_scientific_files":private,
              "background_restore":"Restore the original-runtime reference receipt's Ensembl 115 1000G public autosomal BED (SHA256 04e1524db602164962e9b2965c61c4f1597ef008ff5c33d12a8a04553cf36eb2). Apply the source PartitionCombined ABC,AllPeaks,Other,OtherIntron keep classes with BEDTools intersect -wa."}
    file=a.archive/"scientific-inventory.json";file.write_text(json.dumps(manifest,indent=2)+"\n")
    assert json.loads(file.read_bytes())==manifest
    public={"status":"PASS","versioned_reusable_reference_objects":len(refs),"versioned_reusable_reference_bytes":sum(r["bytes"] for r in refs),"full_GCS_generation_readback":True,
        "private_scientific_files":len(private),"private_scientific_bytes":sum(r["bytes"] for r in private),"full_private_readback":True,
        "scope":"Original paper statistical tables, fine/coarse v7 reference sets, original supplementary workbook and reproducible fixed-score K562 projection in GCS. Verified numerical, count-table and historical K562 outputs retained privately; individual participant records were not used."}
    a.out.write_text(json.dumps(public,indent=2)+"\n")


def seal_final(scratch, archive, benchmark, metrics, validation, public, public_refs):
    """Bind a final serialized replay to previously archived, byte-identical scientific tables."""
    manifest_path = archive / "scientific-inventory.json"
    manifest = json.loads(manifest_path.read_text())
    retained = {r["path"]: r for r in manifest["private_scientific_files"]}
    for name,record in retained.items():
        payload = archive / name
        if payload.stat().st_size != record["bytes"] or sha(payload) != record["sha256"]:
            raise ValueError("Private archived result changed")
    replayed = {}
    for final_dir, archived_dir in ((benchmark,"final-k562"),(metrics,"final-metrics")):
        earlier = {Path(name).name for name in retained if Path(name).parent == Path(archived_dir)}
        latest = {p.name for p in final_dir.glob("*.tsv")}
        if earlier != latest:
            raise ValueError("Final study products differ in coverage")
        for name in sorted(latest):
            record = retained[str(Path(archived_dir)/name)]
            if sha(final_dir/name) != record["sha256"]:
                raise ValueError("Final study output differs from archived scientific table")
            replayed[str((final_dir/name).relative_to(scratch))] = record["path"]
    latest = json.loads(validation.read_text())
    previous = json.loads((archive/"STUDY-NATIVE.json").read_text())
    if {k:v for k,v in latest.items() if k!="jar_sha256"} != {k:v for k,v in previous.items() if k!="jar_sha256"}:
        raise ValueError("Scientific validation results changed")
    final_receipt = archive / "STUDY-NATIVE-FINAL.json"
    if not final_receipt.exists():
        with validation.open("rb") as src, final_receipt.open("xb") as dst:shutil.copyfileobj(src,dst)
    if sha(final_receipt) != sha(validation):
        raise ValueError("Final study validation receipt mismatch")
    retained[final_receipt.name] = dict(path=final_receipt.name,sha256=sha(final_receipt),bytes=final_receipt.stat().st_size)
    manifest["private_scientific_files"] = list(retained.values())
    manifest["final_study_output_restore"] = replayed
    manifest["final_jar_sha256"] = latest["jar_sha256"]
    tmp = archive/"scientific-inventory.pending"
    tmp.write_text(json.dumps(manifest,indent=2)+"\n")
    tmp.replace(manifest_path)
    assert json.loads(manifest_path.read_text()) == manifest
    receipt = json.loads(public.read_text())
    receipt.update(private_scientific_files=len(retained),private_scientific_bytes=sum(r["bytes"] for r in retained.values()),final_study_TSVs_byte_identical_to_retained_results=len(replayed),final_JAR_validated=True)
    public.write_text(json.dumps(receipt,indent=2)+"\n")
    public_refs.write_text(json.dumps({"status":"PASS","full_generation_SHA256_readback":True,"references":manifest["reference_generations"]},indent=2)+"\n")



if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["scratch","archive","out"]:p.add_argument("--"+k,type=Path,required=True)
    for k in ["final-benchmark","final-metrics","final-validation","public-references"]:
        p.add_argument("--"+k,type=Path)
    args = p.parse_args()
    optional = (args.final_benchmark,args.final_metrics,args.final_validation,args.public_references)
    if any(optional):
        if not all(optional):p.error("Supply all four final replay arguments")
        os.umask(0o077)
        seal_final(args.scratch,args.archive,args.final_benchmark,args.final_metrics,args.final_validation,args.out,args.public_references)
    else:
        main(args)
