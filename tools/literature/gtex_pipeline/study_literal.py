"""Construct a sensitivity run using every literal published P157 feature label, including duplicates."""
import argparse
import gzip
import re
import shutil
from pathlib import Path


def prepare(source, out, model):
    out.mkdir(parents=True, exist_ok=False)
    aliases = {}
    for name in ("count", "tpm"):
        with gzip.open(source / (name + ".gct.gz"), "rb") as fin, gzip.open(out / (name + ".gct.gz"), "wb", compresslevel=1) as fout:
            for _ in range(3):
                fout.write(fin.readline())
            for line in fin:
                version, description, values = line.split(b"\t", 2)
                label = version.split(b".", 1)[0] + b"_" + description
                assert aliases.setdefault(version, label) == label
                fout.write(label + b"\t" + description + b"\t" + values)
    opener = gzip.open if model.suffix == ".gz" else open
    with opener(model, "rb") as fin, gzip.open(out / "model.gtf.gz", "wb") as fout:
        for line in fin:
            if line.startswith(b"#") or line.split(b"\t", 3)[2] != b"transcript":
                continue
            m = re.search(br'gene_id "([^"]+)"', line)
            if m.group(1) not in aliases:
                continue
            fout.write(line[:m.start(1)] + aliases[m.group(1)] + line[m.end(1):])
    shutil.copyfile(source / "sample-to-participant.tsv", out / "sample-to-participant.tsv")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--model", type=Path, required=True)
    a = parser.parse_args()
    prepare(a.source, a.out, a.model)
