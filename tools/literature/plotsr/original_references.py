"""Verify all released plotsr sample assets and mirror their unchanged public source archive to versioned storage."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tarfile

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

COMMIT="ce7641710f2f76ee6c09e1502a796a17b583f06f"
SIZE=75478217
SHA="c702f979157a2f5e15eb36764b936fcbd3a936c7f1d7e527466f603a4af4ca0d"
BASE="https://codeload.github.com/schneebergerlab/plotsr/tar.gz/"+COMMIT


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive",type=Path);cli.add_argument("out",type=Path)
    args=cli.parse_args()
    if args.archive.stat().st_size!=SIZE or hashlib.sha256(args.archive.read_bytes()).hexdigest()!=SHA:
        raise ValueError("The complete source archive differs from the release")
    members=[]
    with tarfile.open(args.archive,"r:gz") as archive:
        prefix="plotsr-"+COMMIT+"/example/"
        for info in archive:
            if info.isfile() and info.name.startswith(prefix):
                data=archive.extractfile(info).read()
                members.append(dict(name=info.name[len(prefix):],bytes=len(data),sha256=hashlib.sha256(data).hexdigest()))
    if len(members)!=17:raise ValueError("Unexpected number of example files")
    row=mirror_original(args.archive,"plotsr-"+COMMIT+".tar.gz",dict(source=BASE,bytes=SIZE,sha256=SHA),
                        "gs://fhs-data/joehanes/omicsmatic/references/plotsr/v1.0.0/")
    with args.out.open("x",encoding="utf-8") as stream:
        json.dump(dict(status="PASS",release="v1.0.0",commit=COMMIT,original_example_members=members,objects=[row]),stream,indent=2)
        stream.write("\n")


if __name__=="__main__":
    main()
