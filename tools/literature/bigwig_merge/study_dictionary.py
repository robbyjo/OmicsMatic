"""Preserve the exact UCSC mm10 reference used to check deposited P113 track lengths."""
import argparse
import json
from pathlib import Path
import sys

from study_inputs import download

SOURCE = "https://hgdownload.soe.ucsc.edu/goldenPath/mm10/bigZips/mm10.chrom.sizes"
SHA256 = "55463d59f400b2c8260d100f4b521800ee773fa9711fe3f6dad9c7887db2574f"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", type=Path)
    p.add_argument("--prefix", required=True)
    args = p.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from biobambam2.capture_references import pin
    path = args.stage / "mm10.chrom.sizes"
    source = download(SOURCE, path)
    if source["sha256"] != SHA256:
        raise ValueError("Inspect updated mm10 reference")
    ref = pin(path, args.prefix.rstrip("/") + "/" + path.name)
    with (args.stage / "dictionary.json").open("x") as f:
        json.dump(dict(status="PASS",source=source,reference=ref), f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
