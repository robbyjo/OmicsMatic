"""Restore the P046 public-contact references into a fresh study directory."""
import argparse
import hashlib
import json
import shutil
import tempfile
import zipfile
from pathlib import Path

def check_value(observed, expected, name):
    if observed != expected:
        raise ValueError("Reference mismatch for " + name)

def hash_file(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()

def copy_checked(source, dest, expected):
    digest = hashlib.sha256()
    written = 0
    if dest is not None:
        dest.parent.mkdir(parents=True, exist_ok=True)
    from contextlib import nullcontext
    with (dest.open("xb") if dest is not None else nullcontext()) as output:
        while block := source.read(4 * 1024**2):
            digest.update(block)
            written += len(block)
            if output is not None:
                output.write(block)
    check_value((written, digest.hexdigest()), (expected["bytes"], expected["sha256"]), "archived member")

def restore(args, stage):
    target = lambda relative: None if stage is None else stage / relative
    def write_json(relative, value):
        if stage is not None:
            dest = stage / relative
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(json.dumps(value, indent=2) + "\n")
    refs = {r["name"]:r for r in json.loads(args.references.read_bytes())["references"]}
    inputs = [args.bounded, args.additional, args.anchors, args.features]
    for src in inputs:
        rec = refs[src.name]
        check_value((src.stat().st_size, hash_file(src)), (rec["bytes"], rec["sha256"]), src.name)
    with zipfile.ZipFile(args.bounded) as z:
        members = json.loads(z.read("members.json"))
        check_value(set(z.namelist()), set(members) | {"members.json"}, "bounded archive member names")
        samples = json.loads(z.read("samples.json"))
        accessions = {row["pairs"] for row in samples}
        sets = {row["set"] for row in samples}
        if len(samples)!=12 or len(accessions)!=12 or len(sets)!=12:
            raise ValueError("Expected 12 distinct study files and sets")
        expected = {"samples.json", "ranges.json"}
        for acc in accessions:
            expected.update({acc+"/"+f for f in [acc+".px2","chr1.bgzf","chr21.bgzf","ranges.json"]})
        expected.update("metadata/"+acc+".json" for acc in accessions | sets)
        check_value(set(members), expected, "released donor roster")
        for name, meta in members.items():
            if name.startswith("metadata/"):
                relative = name.split("/",1)[1]
            elif "/" in name:
                relative = "ranges/" + name
            else:
                relative = name
            with z.open(name) as source:
                copy_checked(source, target(relative), meta)
    with zipfile.ZipFile(args.additional) as z:
        ranges = json.loads(z.read("all-additional-ranges.json"))
        chroms = {"chr"+str(i) for i in range(1,23)} - {"chr1","chr21"}
        expected = {acc+"/"+chrom+".bgzf" for acc in accessions for chrom in chroms}
        check_value(set(z.namelist()), expected | {"all-additional-ranges.json"}, "additional archive member names")
        check_value({r["accession"]+"/"+r["filename"] for r in ranges},expected,"additional range records")
        for region in ranges:
            name=region["accession"]+"/"+region["filename"]
            check_value(region["filename"],region["chromosome"]+".bgzf","indexed chromosome")
            with z.open(name) as source:
                copy_checked(source,target("autosome-ranges/"+name),region)
            write_json("autosome-ranges/"+name.removesuffix(".bgzf")+".json",region)
        write_json("all-additional-ranges.json",ranges)
    if stage is not None:
        dest=stage/"reference-inputs";dest.mkdir(exist_ok=True)
        for src in [args.anchors,args.features]:
            with src.open("rb") as source:
                copy_checked(source,dest/src.name,refs[src.name])
        feature=refs[args.features.name]
        write_json("reference-inputs/features.json",dict(name=args.features.name,bytes=feature["bytes"],sha256=feature["sha256"],source_url=feature["source"]))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ["references","bounded","additional","anchors","features"]:
        parser.add_argument("--"+name,required=True,type=Path)
    action=parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--out",type=Path)
    action.add_argument("--verify-only",action="store_true")
    args=parser.parse_args()
    if args.verify_only:
        restore(args,None)
        print("Verified all four references and archived chromosome ranges")
        return
    dest=args.out.resolve()
    if dest.exists():
        raise ValueError("Select a new output path")
    dest.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dest.parent) as temporary:
        stage=Path(temporary)/"restored"
        stage.mkdir()
        restore(args,stage)
        stage.rename(dest)
    print("Restored the verified study reference inputs to",dest)

if __name__=="__main__":main()
