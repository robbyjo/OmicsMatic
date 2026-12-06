"""Verify a locally built original website and publish its application asset manifest."""
from pathlib import Path
import argparse
import hashlib
import json
import shutil

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(4 << 20):
            h.update(chunk)
    return h.hexdigest()

def install(source, prefix, release):
    for rel, expected in release["source_files"].items():
        if digest(source / rel) != expected:
            raise ValueError("Unexpected source file " + rel)
    built = source / "build"
    assets = json.loads((built / "asset-manifest.json").read_text())
    if not assets.get("entrypoints") or not (built / "index.html").is_file():
        raise ValueError("Webpack did not produce the original application")
    if not any(built.rglob("*.worker.js")):
        raise ValueError("Original binary-track workers are missing")
    target = prefix / "site"
    shutil.copytree(built,target)
    for rel in release["source_files"]:
        dest = prefix / "source-identity" / rel
        dest.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(source / rel, dest)
    items={str(p.relative_to(prefix)):digest(p) for b in (target,prefix/"source-identity") for p in sorted(b.rglob("*")) if p.is_file()}
    record={key:release[key] for key in ("version","source_commit","source_archive_sha256")}
    record["required_files"]=items
    record["asset_identity_sha256"]=hashlib.sha256(json.dumps(items,sort_keys=True,separators=(",",":")).encode()).hexdigest()
    expected=release.get("tested_asset_manifest_sha256")
    if expected and record["asset_identity_sha256"]!=expected:
        raise ValueError("Rebuilt application assets differ from the tested release: "+record["asset_identity_sha256"])
    (prefix/"runtime.json").write_text(json.dumps(record,indent=2)+"\n")
    print(record["asset_identity_sha256"],len(items),sum(p.stat().st_size for p in target.rglob("*") if p.is_file()))

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for field in ("source","prefix","release"):
        cli.add_argument("--"+field,required=True,type=Path)
    o=cli.parse_args()
    install(o.source,o.prefix,json.loads(o.release.read_text()))
