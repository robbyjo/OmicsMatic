"""Restore the five named IMC plugins used by the deposited P040 CellProfiler projects."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tarfile
from original_setup import fetch, sha

COMMIT="a53bb7e1dea60b859d57677ea9a15281fa84d493"
URL="https://codeload.github.com/BodenmillerGroup/ImcPluginsCP/tar.gz/"+COMMIT
ARCHIVE="ImcPluginsCP-a53bb7e1.tar.gz"
DIGEST="f96be4554e293fd48ddf8c83fb9ddfd29d9fede13af97bf0e012041f140ab96a"
FILES={
    "LICENSE":"9d37f933e11459d8836fb913e35e1c8a0be36a53c6849edd1fa3914452ab2962",
    "plugins/cropimage.py":"dfee30363539e9ab55361c5a81d36a60d0a0e5cd36262ec2cc25e4b82912f1d0",
    "plugins/exportvarcsv.py":"f12f10fe3fbfc8b8a7af0e7bd1baacde1824e8dc5b441cdf5685de911dc6938c",
    "plugins/measureimageintensitymultichannel.py":"78ef0cadd83509a01e9dd6693ed83718a2ed6116143e16e42eae93596b56ad1b",
    "plugins/measureobjectintensitymultichannel.py":"964b159cdcb8701e1db669f97d35cfb19507a7a3ea03fed82129f855f2c0308f",
    "plugins/stackimages.py":"205d5bbf4894de249942273b66a4743a41d871eb2c1a6dc0dc6b5fb0a2626a9d",
}


def setup(prefix,cache):
    cache.mkdir(parents=True,exist_ok=True)
    archive=cache/ARCHIVE
    fetch(URL,archive,DIGEST,size=108886)
    prefix.mkdir(parents=True,exist_ok=True)
    with tarfile.open(archive) as t:
        for name,digest in FILES.items():
            member=t.getmember("ImcPluginsCP-"+COMMIT+"/"+name)
            if not member.isfile():raise ValueError("Unexpected archive member "+name)
            payload=t.extractfile(member).read()
            if hashlib.sha256(payload).hexdigest()!=digest:raise ValueError("Unexpected plugin bytes "+name)
            dest=prefix/name
            dest.parent.mkdir(parents=True,exist_ok=True)
            if dest.exists():
                if sha(dest)!=digest:raise ValueError("Plugin changed at "+str(dest))
            else:dest.write_bytes(payload)
    print(json.dumps({"version":"v4.2.1","upstream_commit":COMMIT,"source":URL,"source_bytes":108886,
                      "source_sha256":DIGEST,"file_sha256":FILES},indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prefix",required=True,type=Path)
    p.add_argument("--cache",required=True,type=Path)
    a=p.parse_args()
    try:setup(a.prefix.expanduser().resolve(),a.cache.expanduser().resolve())
    except (ValueError,KeyError) as e:print("FAIL2. IMC source validation failed.",e,file=sys.stderr);sys.exit(2)
    except OSError as e:print("SKIP3. IMC plugins unavailable. Restore pinned archive and retry.",e,file=sys.stderr);sys.exit(3)
