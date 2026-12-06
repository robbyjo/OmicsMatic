"""Mirror only the upstream author's simulated reference inputs, posterior and original notices."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import sys
import tarfile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pinned_reference import mirror_original

REV = "c78989b537a3b1c677a10df6c23725dca10bdac5"
ARCHIVE = "539264b011ab30be1364faac904051d3b30a31fff1397b59719f86cb5d3a2b63"
MEMBERS = ("LICENSE", "data-raw/example_data_hdp.R", "data/example_known_priors.rda",
           "data/example_data_hdp.rda", "data/example_data_hdp_prior.rda", "data/hdp_p.rda")
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/hdp/" + REV + "/"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--source", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    if hashlib.sha256(args.archive.read_bytes()).hexdigest() != ARCHIVE:
        raise ValueError("Unexpected HDP source archive")
    records = []
    with tarfile.open(args.archive) as bundle:
        for member in MEMBERS:
            p = args.source / member
            src = bundle.extractfile("hdp-" + REV + "/" + member).read()
            if p.read_bytes() != src:
                raise ValueError("Extracted reference differs: " + member)
            meta = dict(name=member, source="https://raw.githubusercontent.com/nicolaroberts/hdp/"+REV+"/"+member,
                        bytes=len(src), sha256=hashlib.sha256(src).hexdigest())
            records.append((p, member, meta, PREFIX))
    with ThreadPoolExecutor(max_workers=3) as ex:
        objects = list(ex.map(lambda args: mirror_original(*args), records))
    with args.out.open("x") as out:
        json.dump(dict(status="PASS", upstream_revision=REV, objects=objects,
                  scope="Author-generated simulated examples, their original code and notices. Human mutation catalogs and derived profiles are retained privately."),out,indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
