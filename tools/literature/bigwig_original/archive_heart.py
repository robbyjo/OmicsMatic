"""Mirror the unmodified public right atrial GRCh38 miRNA signal and verify the exact generation."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "arriba"))
from mirror_references import mirror

NAME = "ENCFF648CMZ.bigWig"
SOURCE = "https://encode-public.s3.amazonaws.com/2017/01/31/b705b064-f42f-42ad-85fb-bf9bc2250784/" + NAME
SHA = "8940e6200953010dd5fda4d96af8ec3dbf9e931afdbf4c21954f6d7bab60e464"
MD5 = "bf5c14e01c91332f968e0d9c80baab45"


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    data = (a.references / NAME).read_bytes()
    if len(data) != 3474030 or hashlib.md5(data).hexdigest() != MD5 or hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("ENCODE tissue reference checksum mismatch")
    record = mirror(a.references, (NAME, {"source_url":SOURCE, "encode_md5":MD5}),
                    destination="joehanes/omicsmatic/references/bigwigtowig/ENCSR543MWW-GRCh38-v1/")
    receipt = {"source":"https://www.encodeproject.org/files/ENCFF648CMZ/", "GEO":"GSM2827470",
               "experiment":"ENCSR543MWW", "assembly":"GRCh38", "biological_replicate":2,
               "input":"Human right atrium auricular region microRNA-seq, plus strand signal of unique reads",
               "objects":[record]}
    with a.out.open("x") as out:
        json.dump(receipt, out, indent=2)
        out.write("\n")
