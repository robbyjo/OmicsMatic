"""Retain the P035 MiXeR research outputs in a private analysis directory with complete readback."""
import argparse
import gzip
import hashlib
import json
import os
import shutil
from pathlib import Path


def digest(stream):
    return hashlib.file_digest(stream, "sha256").hexdigest()


def retain(src, dst, base):
    dst.parent.mkdir(parents=True, mode=0o700, exist_ok=True)
    source_size = src.stat().st_size
    with src.open("rb") as source, dst.open("xb") as raw:
        with gzip.GzipFile(fileobj=raw,filename="",mode="wb",mtime=0) as compressed:
            shutil.copyfileobj(source, compressed)
    dst.chmod(0o600)
    with src.open("rb") as source, gzip.open(dst,"rb") as restored, dst.open("rb") as compressed:
        raw_sha=digest(source)
        if digest(restored)!=raw_sha:
            raise ValueError("Compressed scientific file differs after readback: "+str(dst))
        return dict(name=str(dst.relative_to(base)),bytes=dst.stat().st_size,sha256=digest(compressed),
                    source_bytes=source_size,source_sha256=raw_sha)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("scratch","archive","audit","receipt"):
        parser.add_argument("--"+name,required=True,type=Path)
    parser.add_argument("--packaged-only",action="store_true",help="Retain original model and diagnostic status outputs from the four direct adapter comparisons.")
    parser.add_argument("--serial",type=Path)
    parser.add_argument("--precision",type=Path)
    args=parser.parse_args()
    os.umask(0o077)
    args.archive.mkdir(mode=0o700,parents=True,exist_ok=False)
    records=[]
    def save(source, name):
        records.append(retain(source,args.archive/(name+".gz"),args.archive))
    if args.packaged_only:
        if not (args.audit/"comparison.json").is_file():
            raise ValueError("All four packaged stages must finish before retention.")
        for name in ("ADHD.fit1","AN.test1","ADHD_AN.fit2","ADHD_AN.test2"):
            stage = args.audit/name
            for key in ("original/model.json","analysis-status.json","WARNINGS.md"):
                source = stage/key
                if not source.is_file() and key=="WARNINGS.md":
                    continue
                save(source,name+"/"+key)
        save(args.audit/"comparison.json","comparison.json")
        if args.serial and args.precision:
            for name in ("direct/model.json","packaged/original/model.json","comparison.json"):
                save(args.serial/name,"one-thread-control/"+name)
            save(args.precision,"precision.json")
    else:
        for source, name in (("fits-qc","paper-filters"),("fits","frequency-pilot")):
            for rep in ("rep1","rep2"):
                for stage in ("ADHD.fit1","AN.fit1","ADHD_AN.fit2","ADHD.test1","AN.test1","ADHD_AN.test2"):
                    for ext in (".json",".receipt"):
                        path=rep+"/"+stage+ext
                        save(args.scratch/source/path,name+"/"+path)
        for folder in ("ADHD-qc","AN-qc","ADHD"):
            for file in ("trait.sumstats","receipt.json"):
                save(args.scratch/folder/file,"prepared-inputs/"+folder+"/"+file)
        # Pilot AN and primary AN have identical harmonized data.
        with (args.scratch/"AN/trait.sumstats").open("rb") as pilot,(args.scratch/"AN-qc/trait.sumstats").open("rb") as primary:
            if digest(pilot)!=digest(primary):
                raise ValueError("Expected exactly equivalent AN source transformations")
        for file in ("architecture.json","fits.tsv","gwas.json"):
            save(args.audit/file,"comparison/"+file)
    report=dict(directory=str(args.archive.resolve()),verified_files=len(records),verified_compressed_bytes=sum(r["bytes"] for r in records),
        source_bytes=sum(r["source_bytes"] for r in records),files=records,
        preservation="Original study models and diagnostics. Restricted summary variants are retained only on the private host. Decompress the named gzip and verify source_sha256.")
    manifest=json.dumps(report,indent=2)+"\n"
    (args.archive/"PROVENANCE.json").write_text(manifest,encoding="utf-8")
    args.receipt.write_text(manifest,encoding="utf-8")


if __name__=="__main__":
    main()
