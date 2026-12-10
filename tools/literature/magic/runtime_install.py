#!/usr/bin/env python3
"""Install study-version MAGIC from an authenticated CPython 3.10/Linux wheel lock."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
import tempfile
import urllib.request
import zipfile

BUNDLE = "0a35daf45b152e933643c999bf4f5212c3d7a6419d82f74d7cd54b0a773af039"
INTERPRETER = "eada875c9b39cc4bf4a055dd8f5188e99c0c90dd5deb05b6c213f49482fe20a6"
REFERENCES = "13b5cd97dba13aefdd10acf1d7133f65cd0e83e2c17c264b64088c7e50428f94"


def sha(file):
    h=hashlib.sha256()
    with file.open("rb") as f:
        for block in iter(lambda:f.read(2**20),b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix",required=True,type=Path,help="new installation directory")
    ap.add_argument("--references",type=Path,help="published ORIGINAL-REFERENCES.json (autodetected within the repository)")
    source=ap.add_mutually_exclusive_group(required=True)
    source.add_argument("--wheel-bundle",type=Path)
    source.add_argument("--download",action="store_true",help="download the exact wheel files from PyPI")
    runtime=ap.add_mutually_exclusive_group()
    runtime.add_argument("--python",type=Path,help="existing compatible CPython 3.10 (Linux x86_64)")
    runtime.add_argument("--interpreter-archive",type=Path,help="exact study CPython 3.10.0 install-only archive")
    args=ap.parse_args()
    if args.references is None:
        refs=Path("docs/literature/magic/ORIGINAL-REFERENCES.json")
        args.references=next((d/refs for d in Path(__file__).resolve().parents if (d/refs).is_file()),None)
        if args.references is None:
            ap.error("Supply --references with the published ORIGINAL-REFERENCES.json when running outside the repository")
    prefix=args.prefix.resolve()
    if prefix.exists():
        ap.error("--prefix must be a new directory")
    if sha(args.references)!=REFERENCES:
        raise ValueError("Unexpected ORIGINAL-REFERENCES.json digest. Restore the published reference manifest.")
    reference=json.loads(args.references.read_text())
    if args.wheel_bundle and sha(args.wheel_bundle)!=BUNDLE:
        raise ValueError("Unexpected wheel bundle SHA-256")
    if args.interpreter_archive and sha(args.interpreter_archive)!=INTERPRETER:
        raise ValueError("Unexpected CPython 3.10.0 archive SHA-256")
    python=(args.python or Path(sys.executable)).resolve()
    prefix.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".magic-wheels-",dir=prefix.parent) as tmp:
        wheelhouse=Path(tmp)
        bundle=zipfile.ZipFile(args.wheel_bundle) if args.wheel_bundle else None
        try:
            for item in reference["wheels"]:
                name=item["file"]
                if Path(name).name!=name or not name.endswith(".whl"):
                    raise ValueError("Invalid wheel filename")
                target=wheelhouse/name
                src=bundle.open(name) if bundle else urllib.request.urlopen(item["url"],timeout=120)
                with src, target.open("xb") as f:
                    shutil.copyfileobj(src,f)
                if sha(target)!=item["sha256"] or target.stat().st_size!=item["bytes"]:
                    raise ValueError("Wheel digest mismatch for "+name)
        finally:
            if bundle: bundle.close()
        prefix.mkdir()
        try:
            if args.interpreter_archive:
                with tarfile.open(args.interpreter_archive) as archive:
                    archive.extractall(prefix,filter="data")
                python=prefix/"python/bin/python3"
            guard="import platform,sys;sys.exit(0 if sys.version_info[:2]==(3,10) and platform.system()=='Linux' and platform.machine()=='x86_64' else 'Use Linux x86_64 CPython 3.10 for the qualified wheel set')"
            subprocess.run([python,"-I","-c",guard],check=True)
            subprocess.run([python,"-m","venv",prefix/"env"],check=True)
            exe=prefix/"env/bin/python"
            subprocess.run([exe,"-m","pip","install","--disable-pip-version-check","--no-cache-dir","--no-index",
                            "--find-links",wheelhouse,*sorted(wheelhouse.glob("*.whl"))],check=True)
            subprocess.run([exe,"-m","pip","check"],check=True)
            check="""import sys,json,magic,graphtools,scanpy
from importlib.metadata import version
assert version("magic-impute")=="3.0.0"
print(json.dumps(dict(python=sys.version.split()[0],versions={p:version(p) for p in
["magic-impute","graphtools","scprep","scanpy","numpy","pandas","scipy","matplotlib","scikit-learn"]}),indent=2))"""
            result=subprocess.check_output([exe,"-I","-c",check],text=True)
            (prefix/"versions.json").write_text(result)
        except BaseException:
            shutil.rmtree(prefix)
            raise
        print("Validated original MAGIC. Use --python",exe)


if __name__=="__main__":
    main()
