"""Prepare the verified public freshwater WGS paired-read benchmark and its reference assemblies."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def fastq(handle):
    while header := handle.readline():
        seq, plus, quality = handle.readline(), handle.readline(), handle.readline()
        assert header.startswith(b"@") and plus.startswith(b"+") and len(seq.rstrip()) == len(quality.rstrip())
        yield header, seq, plus, quality


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", required=True, type=Path)
    p.add_argument("--references", required=True, type=Path, help="MetaBAT2 ORIGINAL-REFERENCES.json")
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    a.out = a.out.resolve()
    a.out.mkdir(mode=0o700)
    refs = json.loads(a.references.read_bytes())
    meta = {}
    with (a.out / "mixed.1.fq").open("xb") as out1, (a.out / "mixed.2.fq").open("xb") as out2:
        for run in ("SRR21512102", "SRR9843033"):
            mates = [a.inputs / f"{run}_{n}.fastq.gz" for n in (1,2)]
            for mate in mates:
                assert digest(mate) == refs["files"][mate.name]["sha256"]
            pairs = bases = 0
            with gzip.open(mates[0],"rb") as fd1, gzip.open(mates[1],"rb") as fd2:
                first, second = fastq(fd1), fastq(fd2)
                for _ in range(250000):
                    read1, read2 = next(first, None), next(second, None)
                    if read1 is None:
                        assert read2 is None
                        break
                    assert read2 is not None
                    n1, n2 = read1[0].split()[0], read2[0].split()[0]
                    assert n1.removesuffix(b"/1") == n2.removesuffix(b"/2")
                    out1.writelines(read1)
                    out2.writelines(read2)
                    pairs += 1
                    bases += len(read1[1].rstrip()) + len(read2[1].rstrip())
            meta[run] = dict(pairs=pairs, bases=bases)
    with (a.out / "reference.fa").open("xb") as fd:
        for label in ("PCC7942","PCC6803"):
            row = refs["reused_original_freshwater_FASTAs"][label]
            path = a.inputs / row["filename"]
            assert digest(path) == row["sha256"]
            with gzip.open(path,"rb") as stream:
                for line in stream:
                    if line.startswith(b">"):
                        line = b">" + label.encode() + b"|" + line[1:].split()[0] + b"\n"
                    fd.write(line)
    outputs = {p.name:digest(p) for p in a.out.iterdir()}
    result = dict(runs=meta, maximum_pairs_per_run=250000, outputs=outputs)
    (a.out / "inputs.json").write_text(json.dumps(result, indent=2)+"\n")


if __name__ == "__main__":
    main()
