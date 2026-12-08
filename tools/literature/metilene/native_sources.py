"""Verify the actual source helper distributions and secondary build interpreter-only change."""
import argparse
import hashlib
import json
from pathlib import Path
import tarfile


def sha(b): return hashlib.sha256(b).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("source","bioconda","out"):
        p.add_argument("--"+k,required=True,type=Path)
    args=p.parse_args()
    archive=args.bioconda.read_bytes()
    expected="ac34ca360f1cb9690aae06b59e740f577a39707701263b4ff49e25a83606e34a"
    assert sha(archive)==expected
    checks={}
    with tarfile.open(args.bioconda,"r:bz2") as tar:
        for script in ("metilene_input.pl","metilene_output.pl"):
            one=(args.source/script).read_bytes()
            names=[m.name for m in tar.getmembers() if m.isfile() and Path(m.name).name==script]
            assert len(names)==1,names
            two=tar.extractfile(names[0]).read()
            a,b=one.split(b"\n",1);c,d=two.split(b"\n",1)
            assert a==b"#!/usr/bin/perl" and c==b"#!/usr/bin/env perl" and b==d
            checks[script]=dict(upstream_sha256=sha(one),bioconda_sha256=sha(two),identical_script_body_sha256=sha(b),
                                only_difference="The packaged script locates Perl through env.")
    args.out.write_text(json.dumps(dict(status="PASS",version="0.2-8",bioconda_build="hec16e2b_2",
        source="https://conda.anaconda.org/bioconda/linux-64/metilene-0.2.8-hec16e2b_2.tar.bz2",
        download_bytes=len(archive),download_sha256=expected,scripts=checks,
        full_release_recovery="The exact unmodified upstream source for all numerical comparisons is retained in ORIGINAL-REFERENCES.json."),indent=2)+"\n")


if __name__=="__main__":
    main()
