#!/usr/bin/env python3
"""Install SHA-verified original UCSC Linux x86-64 controls in a new private directory."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import urllib.request
import zipfile

BUNDLE_SHA = "1e35c846db33c68751ee1570c59b8917829152f362d2f94042b5012727cefef4"
OBJECT = "gs://fhs-data/joehanes/omicsmatic/references/ucsc-bigwigmerge/v479-20261123-v1/kent-controls.zip#1796904188173932"
PINS = {
    "v479": {"bigWigMerge":"668cf4df8e99373e643c966086ef75953fa7b79bc079396a5cd738c61c67570c",
             "bedGraphToBigWig":"22baf42aa4f01fa66a74a4d77afc6bbf5bc8354978aa2b7251a18ef9a1cc3c89"},
    "current": {"bigWigMerge":"1b478d949b989b87e6d23196544722ca7ca23ba8d2ece78fb8b4ecab4191a4f4",
                "bedGraphToBigWig":"94e09d9a5148077d362d87cc79495ee1a7bac63fcb3ea4260a931b747fd1e5de"}}
SOURCE = {"v479":"864846249d1323e9d51366ea37d6b3684b0abc9b",
          "current":"f8a904056be3c8753a7c8d38563fe728a662c1e4"}
def fetch(url):
    with urllib.request.urlopen(url,timeout=90) as response:
        return response.read()
def setup(args):
    if (platform.system(),platform.machine())!=("Linux","x86_64"):
        raise ValueError("These original controls require Linux x86-64. The native Java command runs independently.")
    dest=args.prefix.absolute()
    if dest.exists():raise ValueError("Use a new --prefix.")
    dest.parent.mkdir(parents=True,exist_ok=True)
    archive=None
    if args.archive:
        content=args.archive.read_bytes()
        if hashlib.sha256(content).hexdigest()!=BUNDLE_SHA:raise ValueError("Archive digest mismatch: "+OBJECT)
        archive=zipfile.ZipFile(io.BytesIO(content))
    with tempfile.TemporaryDirectory(dir=dest.parent) as temp:
        target=Path(temp)/"tools";target.mkdir()
        for rel,tools in PINS.items():
            sub=target/rel;sub.mkdir()
            server="https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64"+(".v479" if rel=="v479" else "")
            for name,pin in tools.items():
                data=archive.read(rel+"/"+name) if archive else fetch(server+"/"+name)
                if hashlib.sha256(data).hexdigest()!=pin:
                    raise ValueError("UCSC download differs from the benchmark. Restore the pinned bundle with gcloud storage cp '"+OBJECT+"' kent-controls.zip and use --archive.")
                out=sub/name;out.write_bytes(data);out.chmod(0o755)
                banner=subprocess.run([str(out)],capture_output=True)
                if name=="bigWigMerge" and b"bigWigMerge v2" not in banner.stderr:
                    raise ValueError("Expected bigWigMerge v2; inspect the binary and Linux runtime.")
            license_data=(archive.read("src-"+SOURCE[rel][:8]+"/LICENSE") if archive else
                          fetch("https://raw.githubusercontent.com/ucscGenomeBrowser/kent/"+SOURCE[rel]+"/LICENSE"))
            (sub/"LICENSE").write_bytes(license_data)
        (target/"pins.json").write_text(json.dumps(PINS,indent=2)+"\n")
        target.rename(dest)
    if archive:archive.close()
    print(dest)
if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prefix",required=True,type=Path)
    parser.add_argument("--archive",type=Path,help="Exact reference ZIP. Otherwise download the pinned originals from UCSC.")
    try:setup(parser.parse_args())
    except (OSError,ValueError,subprocess.SubprocessError,zipfile.BadZipFile) as error:
        print("SKIP3. Original benchmark unavailable. "+str(error),file=sys.stderr)
        raise SystemExit(3)
