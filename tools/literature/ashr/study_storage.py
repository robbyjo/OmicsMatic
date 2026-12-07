"""Retain reusable P244 references in GCS and observed model outputs privately.

The public receipt contains only aggregate counts and verified sizes. The
private restoration manifest includes versioned origins, GCS generations, file
inventories, checksums and explicit restoration commands.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import sys
from urllib.parse import quote, urlencode

sys.path.insert(0,str(Path(__file__).resolve().parents[1] / "cellect"))
from archive_references import Storage


PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12461026.2/"
REUSABLE = {
    "PMC12461026.2.xml": PMC + "PMC12461026.2.xml",
    "NIHMS2111310-supplement-Supplemental_material.pdf": PMC + "NIHMS2111310-supplement-Supplemental_material.pdf",
    "NIHMS2111310-supplement-Data_tables.xlsx": PMC + "NIHMS2111310-supplement-Data_tables.xlsx",
    "PanglaoDB_markers_27_Mar_2020.tsv.gz": "https://panglaodb.se/markers/PanglaoDB_markers_27_Mar_2020.tsv.gz",
    "PanglaoDB_Augmented_2021.gmt": "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=PanglaoDB_Augmented_2021",
}


def sha(path):
    with path.open("rb") as raw:
        return hashlib.file_digest(raw,"sha256").hexdigest()


def references(refs,archive):
    result=[]
    storage=Storage()
    for n,source in REUSABLE.items():
        p=refs/n
        key="joehanes/omicsmatic/references/ashr/P244/"+n
        uri="gs://fhs-data/"+key
        url="https://storage.googleapis.com/storage/v1/b/fhs-data/o/"+quote(key,safe="")
        obj=storage.request(url,allowed=(404,))
        if obj is None:
            args=urlencode({"name":key,"uploadType":"media","ifGenerationMatch":0})
            obj=storage.request("https://storage.googleapis.com/upload/storage/v1/b/fhs-data/o?"+args,p.read_bytes(),allowed=(412,))
        if obj is None: obj=storage.request(url)
        with obj: meta=json.load(obj)
        if not meta["generation"].isdigit() or int(meta["size"])!=p.stat().st_size or not meta["crc32c"]:
            raise ValueError(n)
        with storage.request(url+"?"+urlencode({"generation":meta["generation"],"alt":"media"})) as raw:
            h=hashlib.file_digest(raw,"sha256").hexdigest()
        if h!=sha(p): raise ValueError("Generation readback mismatch: "+n)
        result.append(dict(name=n,source=source,uri=uri,generation=meta["generation"],bytes=p.stat().st_size,
                           crc32c=meta["crc32c"],sha256=h,restore=["gcloud","storage","cp",uri+"#"+meta["generation"],n]))
    (archive/"reference-generations.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


def main(args):
    os.umask(0o077)
    args.archive.mkdir(mode=0o700,parents=True,exist_ok=True)
    ref=references(args.scratch/"refs",args.archive)
    inputs = [p for p in (args.scratch/"refs").iterdir() if p.name not in REUSABLE and p.name!="PMC12461026.1.xml"]
    for sub in ("prepared-final","fits-final"):
        inputs.extend(p for p in (args.scratch/sub).iterdir() if p.is_file())
    inputs.extend(args.scratch/n for n in ("tree.json","zen.json"))
    for run in args.packaged or []:
        inputs.extend(p for p in run.rglob("*") if p.name in {
            "results.tsv", "fitted-prior.tsv", "prior.tsv", "effects.tsv", "fisher.tsv", "fit.rds",
            "responsibilities.tsv", "posterior-weights.tsv", "likelihood.tsv", "fit-summary.tsv",
            "direct-r-weights.tsv", "direct-r-likelihood.tsv"})
    items=[]
    for src in sorted(inputs):
        rel=src.relative_to(args.scratch)
        dest=args.archive/rel
        dest.parent.mkdir(mode=0o700,parents=True,exist_ok=True)
        if not dest.exists():
            with src.open("rb") as fi,dest.open("xb") as fo:
                shutil.copyfileobj(fi,fo,4<<20)
            dest.chmod(0o600)
        src_sha=sha(src)
        if sha(dest)!=src_sha or src.stat().st_size!=dest.stat().st_size:
            raise ValueError("Private copy mismatch: "+str(rel))
        items.append(dict(path=rel.as_posix(),bytes=src.stat().st_size,sha256=src_sha,restore="copy"))
    full={"source_records":items,"reference_generations":ref}
    (args.archive/"scientific-inventory.json").write_text(json.dumps(full,indent=2)+"\n")
    if json.loads((args.archive/"scientific-inventory.json").read_bytes())!=full:raise ValueError("Manifest readback failed")
    pub={"status":"PASS","reusable_reference_count":len(ref),"reusable_reference_bytes":sum(x["bytes"] for x in ref),
         "full_generation_readback":True,"private_scientific_files":len(items),
         "private_scientific_bytes":sum(x["bytes"] for x in items),"full_private_file_readback":True,
         "scope":"Published reference snapshots, the observed GLEANR factorization, full-precision reconstructed Fisher and ashr results, two primary study families and the separate Enrichr comparison."}
    args.out.write_text(json.dumps(pub,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("scratch","archive","out"): p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--packaged",type=Path,nargs="+")
    main(p.parse_args())
