"""Install the checksum-pinned Apache-licensed Browning Java programs in a private prefix."""
import argparse
import hashlib
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory
import urllib.request

PINS={"hap-ibd":"846ddf08db5590339c58072fa9944fff8466f9c2825f9c02612cb9d38492752c",
      "ibd-ends":"b491ffe34768f844175a158f70a5efbd8720d29d9c29de4386a66283c18709fc"}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def install(prefix):
    prefix.mkdir(parents=True,exist_ok=True)
    for name,h in PINS.items():
        target=prefix/(name+".jar")
        if not target.exists():
            with TemporaryDirectory(dir=prefix) as scratch:
                temp=Path(scratch)/target.name
                with urllib.request.urlopen("https://faculty.washington.edu/browning/"+target.name,timeout=60) as remote, temp.open("xb") as dest:
                    shutil.copyfileobj(remote,dest)
                if digest(temp)!=h:
                    raise ValueError("Upstream "+name+" content changed. Obtain the qualified edition or have the new edition validated.")
                try:
                    os.link(temp,target)
                except FileExistsError:
                    pass
        if digest(target)!=h:
            raise ValueError("Existing "+str(target)+" differs. Select another private prefix or supply the qualified edition.")
        print(name,h)
    print("Use --home",prefix.resolve())


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--home",type=Path,required=True)
    try:
        install(p.parse_args().home)
    except (OSError,ValueError) as exc:
        print("INSTALLATION UNAVAILABLE.",exc,"Check the private installation path and network access. Skip external analysis until both required files for your workflow are available.",file=sys.stderr)
        sys.exit(3)
