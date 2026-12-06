"""Mirror the unmodified public human chromosome reference and verify its complete generation."""
import argparse
import hashlib
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original
from original_vindija import FASTA, CONTIG_MD5


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("refs", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    name = FASTA.rsplit("/", 1)[-1]
    path = args.refs / name
    expected = "860d59590a8741ed6438e6aa009946c56f0b9b19b947dff6d210c666fd720b18"
    with path.open("rb") as handle:
        if hashlib.file_digest(handle, "sha256").hexdigest() != expected:
            raise ValueError("Ensembl chromosome 21 archive checksum differs")
    prefix = "gs://fhs-data/joehanes/omicsmatic/references/snpad/GRCh37-ensembl75/"
    record = mirror_original(path, name, {"name": name, "source": FASTA,
                            "bytes": path.stat().st_size, "sha256": expected}, prefix)
    with args.out.open("x") as out:
        json.dump({"status": "PASS", "reference_sequence_md5": CONTIG_MD5, "objects": [record],
                   "scope": "Original Ensembl GRCh37 human chromosome 21 reference only."}, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
