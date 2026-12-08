"""Retain and completely reread real human inputs and numerical results on the authorized analysis host."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import tarfile
from original_direct import PROFILES,sha

def main():
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar_sha256")
    p.add_argument("--reuse-existing",type=str,help="Name of an earlier fully equivalent private archive in the same directory")
    args=p.parse_args();root=args.root.resolve();os.umask(0o077)
    comp=json.loads((root/"ORIGINAL-COMPARISON.json").read_text())
    assert comp["status"]=="PASS" and comp["jar_sha256"]==args.jar_sha256
    for case in PROFILES:
        raw=root/"direct"/(case+".tsv")
        assert sha(raw)==comp["source_profiles"][case]["source_sha256"]
    paths=sorted([*root.joinpath("human").rglob("*"),root/"references/create_BS.cancer.R",
                  *(root/"direct"/(c+".tsv") for c in PROFILES),*(root/"bioconda").glob("*.tsv")])
    legacy=root/"invalid-coordinate-control"
    if legacy.exists():
        paths += [legacy/"complete.bed",legacy/"missing.bed",legacy/"direct/regions-default.tsv",legacy/"direct/missing-regions.tsv",legacy/"bioconda/regions-default.tsv",root/"ORIGINAL-INPUT-CONTROLS.json"]
    paths=[p for p in paths if p.is_file()]
    dest=Path.home()/".local/share/omicsmatic/metilene/colon-wgbs";dest.mkdir(parents=True,exist_ok=True)
    name=args.reuse_existing or ("observed-"+args.jar_sha256[:16]+".tar.gz")
    if Path(name).name!=name:raise ValueError("Supply only the existing archive name")
    target=dest/name
    if args.reuse_existing and not target.exists():raise FileNotFoundError(target)
    inventory={f.relative_to(root).as_posix():sha(f) for f in paths}
    if not target.exists():
        with tarfile.open(target,"x:gz",compresslevel=6) as t:
            for f in paths:t.add(f,arcname=f.relative_to(root).as_posix(),recursive=False)
    with tarfile.open(target) as t:
        assert sorted(t.getnames())==sorted(inventory)
        for item in t:
            with t.extractfile(item) as f:assert hashlib.file_digest(f,"sha256").hexdigest()==inventory[item.name]
    (dest/(target.name+".members.json")).write_text(json.dumps(inventory,indent=2)+"\n")
    report={"status":"PASS","private_path":"$HOME/.local/share/omicsmatic/metilene/colon-wgbs/"+target.name,
            "sha256":sha(target),"bytes":target.stat().st_size,"all_members_verified":len(inventory),
            "scientific_scope":"Measured public human WGBS, per-sample fractions, bin boundaries, numerical calls from both upstream distributions.",
            "confirmed_packaged_result_profiles":len(PROFILES),"release_jar_sha256":args.jar_sha256}
    (root/"ORIGINAL-RETENTION.json").write_text(json.dumps(report,indent=2)+"\n")
    print("Private human scientific retention fully reread",len(inventory),target.stat().st_size)
if __name__=="__main__":main()
