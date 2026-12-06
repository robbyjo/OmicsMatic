"""Mirror only the two public, non-participant GRCh37 reference objects used in the direct dNdScv control."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pinned_reference import mirror_original

COMMIT = "ac28bb1326985aa49103914ef3c6b8474e063d89"
URL = ("https://media.githubusercontent.com/media/bbglab/intogen-plus/" + COMMIT
       + "/build/containers/dndscv/dndscv.tar.gz")
ARCHIVE_SHA = "c00bfd80ace2a1d5e38afa4031131ea44eecce9bb83f5502f0085dd2fe560db1"
MEMBERS = {
    "refcds_hg19.rda": (33877456, "d742fbb847e2317eb0f5a17977633c3b9c5da0425777d75092ad48b6f2eb4116"),
    "covariates_hg19.rda": (3152420, "c7248c3dc3da267a1d87091aef1d453fb3c6abb1ad07ebb142657919b5e6ea01"),
}
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/intogen/dndscv/0.0.1.0/hg19/"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("archive", "work", "out"):
        p.add_argument("--" + name, type=Path, required=True)
    args = p.parse_args()
    with args.archive.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != ARCHIVE_SHA:
            raise ValueError("dNdScv distribution differs from the pinned Git LFS object")
    args.work.mkdir(parents=True, exist_ok=True)
    records = []
    with tarfile.open(args.archive) as source:
        for name, (size, expected) in MEMBERS.items():
            member = "dndscv/data/" + name
            data = source.extractfile(member).read()
            if len(data) != size or hashlib.sha256(data).hexdigest() != expected:
                raise ValueError("Unexpected original reference content for " + name)
            path = args.work / name
            if path.exists() and path.read_bytes() != data:
                raise ValueError("Existing reference differs: " + name)
            if not path.exists():
                path.write_bytes(data)
            meta = dict(name=name, source=URL, archive_sha256=ARCHIVE_SHA, member=member, sha256=expected, bytes=size)
            records.append(mirror_original(path, name, meta, PREFIX))
    with args.out.open("x") as out:
        json.dump(dict(status="PASS", objects=records, scope="Original GRCh37 coding and covariate references"), out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
