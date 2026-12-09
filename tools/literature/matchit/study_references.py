"""Freeze or restore the public human exon reference panel for P216 matching."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/matchit/MosCoverY-v1"
REV = "9244f6760b0a3200ad45389a65798217a05a49dc"
RAW = "https://raw.githubusercontent.com/ValeraKus/mLOY_Exomes/"+REV+"/"
NEW = {
    "source/.RData": RAW+".RData",
    "source/matching.R": RAW+"scripts/2_match_autosomal_exons.R",
    "source/xgen_plus_spikein.GRCh38.mcas.count.bed": RAW+"resources/xgen_plus_spikein.GRCh38.mcas.count.bed",
    "source/xgen_plus_spikein_chrY_singleCopyGenes.GRCh38.bed": RAW+"resources/xgen_plus_spikein_chrY_singleCopyGenes.GRCh38.bed",
    **{"empirical/inputs/"+n: "Exon-only projection of the pinned MosCoverY public R workspace using study_inputs.R"
       for n in ("exons.tsv","historical-pairs.tsv","historical-units.tsv","historical-settings.tsv")},
    **{"empirical/final-y/"+n: "Published Y coordinates with the released script's control pool, study_final_inputs.py"
       for n in ("exons.tsv","preparation.json")},
    **{"empirical/missing-counts/"+n: "Sensitivity retaining missing gain/loss observations, study_missing_counts.py"
       for n in ("exons.tsv","preparation.json")},
    "empirical/gc-reference/gc-counts.tsv": "GRCh38 source-coordinate and BED-coordinate counts from study_gc.py",
}


def fetch(row):
    uri = row["uri"]+"#"+row["generation"]
    data = subprocess.check_output(["gcloud","storage","cat",uri])
    if len(data)!=row["bytes"] or hashlib.sha256(data).hexdigest()!=row["sha256"]:
        raise ValueError("Reference checksum changed: "+uri)
    return data


def write_verified(file, data):
    file.parent.mkdir(parents=True,exist_ok=True)
    if file.is_file():
        if file.read_bytes()!=data:
            raise ValueError("Existing input differs: "+str(file))
    else:
        with file.open("xb") as stream:
            stream.write(data)


def old_records(manifest):
    old=json.loads(manifest.read_bytes())
    return {"source/"+n: old["files"][n] for n in
            ("exome_capture_matched_intervals.bed","exome_capture_matched_intervals.groups.bed")} | {
            "source/"+n:r for n,r in old["journal_reference_tables"].items()}


def archive(root, old, out):
    def one(name):
        uri=PREFIX+"/"+name.removeprefix("source/").removeprefix("empirical/")
        p=root/name
        data=p.read_bytes()
        create=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),uri],capture_output=True,text=True)
        if create.returncode and not any(v in create.stderr.lower() for v in ("412","precondition")):
            raise RuntimeError(create.stderr)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        r=dict(source=NEW[name],uri=uri,generation=str(meta["generation"]),bytes=len(data),
               sha256=hashlib.sha256(data).hexdigest(),crc32c=meta.get("crc32c_hash") or meta.get("crc32c"),
               full_generation_readback_verified=True)
        if fetch(r)!=data:
            raise ValueError("Data changed during upload")
        return name,r
    with ThreadPoolExecutor(max_workers=3) as pool:
        objs=dict(pool.map(one,NEW))
    for local,row in old_records(old).items():
        write_verified(root/local,fetch(row))
        objs[local]={k:row[k] for k in ("source","uri","generation","bytes","sha256","crc32c","full_generation_readback_verified")}
    with out.open("x") as stream:
        json.dump(dict(release=REV, release_doi="10.5281/zenodo.14205915",objects=objs),stream,indent=2)
        stream.write("\n")


def restore(root, manifest, old=False):
    obj=old_records(manifest) if old else json.loads(manifest.read_bytes())["objects"]
    for local,r in obj.items():
        p=(root/local).resolve()
        if not p.is_relative_to(root.resolve()):
            raise ValueError("Invalid recovery path")
        write_verified(p,fetch(r))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    for name in ("archive","restore","restore-kits"):
        subp=sub.add_parser(name)
        subp.add_argument("root",type=Path)
        subp.add_argument("manifest",type=Path)
        if name=="archive":
            subp.add_argument("out",type=Path)
    args=p.parse_args()
    if args.mode=="archive":
        archive(args.root,args.manifest,args.out)
    else:
        restore(args.root,args.manifest,args.mode=="restore-kits")
