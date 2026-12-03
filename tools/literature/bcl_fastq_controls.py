"""Prepare untrimmed comparison sheets and Picard inputs from the three restored instrument runs."""
import csv
import os
from pathlib import Path
import shutil
import struct
import sys


def write_sheet(path, rows):
    with path.open("x", newline="") as f:
        f.write("[Data]\n")
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(["Lane", "Sample_ID", "index", "index2"])
        writer.writerows((1, *row) for row in rows)


def multiplex(root, name, folder, rows, dual):
    target = root / folder
    target.mkdir()
    with (root / name).open("x", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["OUTPUT_PREFIX", "BARCODE_1", *(["BARCODE_2"] if dual else [])])
        for sample, first, second in [*rows, ("Undetermined", "N", "N")]:
            raw_second = second.translate(str.maketrans("ACGT", "TGCA"))[::-1]
            writer.writerow([folder + "/" + sample, first, *([raw_second] if dual else [])])


def prepare(root):
    groups = {
        "E3": ("AGGTATTG", "CTCCTAGT", "TCAAGGCC", "GATGCCAA"),
        "F3": ("TTCAGGTG", "ACGGACAT", "GATCTTGA", "CGATCACC"),
        "G3": ("CCTCATTC", "AGCATCCG", "GTGGCAAT", "TAATGGGA"),
        "H3": ("CCAAGATG", "AGGCCCGA", "TACGTGAC", "GTTTATCT"),
    }
    hi = [(f"{group}_{i}", idx, "") for group, indexes in groups.items()
          for i, idx in enumerate(indexes, 1)]
    control = [
        ("Pair1", "ATATCTGCTT", "AGATTGTCTA"), ("Pair2", "ATGTAACGTT", "CAGCAATCGT"),
        ("Pair3", "CTCCACTAAT", "AACAAGTACA"), ("Pair4", "CCTGCGGAAC", "AGCCTATGAT"),
    ]
    with (root / "nova-sheet.csv").open(encoding="utf-8-sig") as f:
        for line in f:
            if line.split(",")[0].strip().lower() == "[data]":
                break
        nova = []
        for raw in csv.DictReader(f):
            row = {k.lower(): v for k, v in raw.items() if k}
            if row.get("sample_id"):
                nova.append((row["sample_id"], row["index"], row["index2"]))
    if len(nova) != 4:
        raise ValueError("Unexpected source sheet")
    for name, rows in [("hiseq-groups.csv", hi), ("nova-control.csv", control), ("nova-untrimmed.csv", nova)]:
        write_sheet(root / name, rows)
    multiplex(root, "hiseq-raw-multiplex.tsv", "picard-hiseq-groups-raw", hi, False)
    multiplex(root, "nova-control-multiplex.tsv", "picard-nova-control", control, True)
    multiplex(root, "nova-multiplex.tsv", "picard-nova-out", nova, True)
    (root / "picard-hiseq-stream-raw").mkdir()
    original = root / "indexed-run/cellranger-tiny-bcl-1.2.0"
    copied = root / "picard-index-input"
    shutil.copytree(original, copied, copy_function=os.link)
    lane = copied / "Data/Intensities/BaseCalls/L001"
    # The donor data lack a PF filter. Picard requires one, so add a new file to the copy.
    with (lane / "s_1_1101.filter").open("xb") as f:
        f.write(struct.pack("<III", 0, 3, 2136539))
        f.write(b"\x01" * 2136539)


if __name__ == "__main__":
    prepare(Path(sys.argv[1]))
