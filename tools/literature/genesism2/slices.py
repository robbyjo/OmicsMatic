# SPDX-License-Identifier: GPL-3.0-or-later
"""Rebuild both Fu et al. R051 UKB height input slices with local files only.

Run python -B slices.py --raw DIR --panel PANEL --out NEW. DIR contains the
original UKB_{female,male}.height.bgen.stats.gz files from the CC BY 4.0
Zenodo records 15125257 and 15148429. PANEL contains autosome.tsv and X.tsv
exported by reference.R from the authors' LDwindow1MB_cutoff0.1.RData.
Keep all matching records, including repeated SNPs, in each source's order.
"""
import argparse
import gzip
from hashlib import md5, sha256
from io import BytesIO
from pathlib import Path
from typing import NamedTuple


class Pin(NamedTuple):
    size: int
    md5: str
    sha256: str
    plain_sha256: str


PINS = {
    "female": Pin(811601936, "1c4f8aadba77ac62a9a9dfa1ec25b829",
                  "913a5139ac63e16c7b24d90b715e0745edbfe6b185c6b5cf12654f6047244e31",
                  "871a0722ba85ef56c9ee018ad468265bf8a47eef621ea05c345b46164698f9cd"),
    "male": Pin(810881901, "daa476c6d2eb417cf83e2d4d40c509be",
                "c92947a94bb8a1d5d0faddc2ba609c86440afd6f17be046b98561f7c388f4339",
                "49c2a416914c09663e7ba30c2bcc1cec942576bd7d5ff546f9579e2b99dd3df2"),
}
# Digest the exported SNP column, one ID per line with LF, independent of
# differences in R's numeric formatting and platform-specific line endings.
PANELS = {
    "autosome": (1070777, "0e21b51d96ef1dceda4a6e593b5a838d3fc44033a1aaa13a889667953902a9f6"),
    "X": (38231, "59ced677d79d86e4e07d688151f9f3e4aae40fe953b0d9a4eb1f15ca69714b60"),
}
SOURCE_ROWS, SELECTED_ROWS, UNIQUE_IDS = 18116736, 1109075, 1108130
HEADER = b"SNP\tCHR\tBP\tBETA\tSE\n"


def check(ok, message):
    if not ok:
        raise ValueError(message)


def panel_ids(panel):
    ids = set()
    for region, (count, digest) in PANELS.items():
        path = panel / (region + ".tsv")
        h = sha256()
        n = 0
        with path.open("rb") as src:
            check(src.readline().startswith(b"SNP\t"), f"Check SNP column in {path}")
            for n, line in enumerate(src, 1):
                key = line.split(b"\t", 1)[0]
                h.update(key + b"\n")
                ids.add(key)
        check(n == count and h.hexdigest() == digest, f"Re-export the original {region} panel with reference.R")
    check(len(ids) == sum(n for n, _ in PANELS.values()), "Duplicate panel SNP")
    return ids


def verify_source(src, pin, name):
    # The Zenodo deposit supplies MD5. Check the project's SHA-256 as well.
    legacy, strong = md5(usedforsecurity=False), sha256()
    while chunk := src.read(1024 * 1024):
        legacy.update(chunk)
        strong.update(chunk)
    check(src.tell() == pin.size and legacy.hexdigest() == pin.md5 and strong.hexdigest() == pin.sha256,
          f"Restore the original compressed {name} from Zenodo")
    src.seek(0)


def project(src, ids):
    cols = src.readline().rstrip(b"\r\n").split(b"\t")
    check(b"\t".join(cols[:3] + cols[10:12]) + b"\n" == HEADER, "Check the original BOLT columns")
    buf = BytesIO()
    seen = set()
    total = selected = 0
    with gzip.GzipFile(fileobj=buf, mode="wb", compresslevel=5, mtime=0, filename="") as dest:
        dest.write(HEADER)
        for total, line in enumerate(src, 1):
            snp = line.split(b"\t", 1)[0]
            if snp in ids:
                fields = line.split(b"\t")
                dest.write(b"\t".join(fields[:3] + fields[10:12]) + b"\n")
                seen.add(snp)
                selected += 1
    check((total, selected, len(seen)) == (SOURCE_ROWS, SELECTED_ROWS, UNIQUE_IDS),
          f"Unexpected source, selected or unique counts ({total}, {selected}, {len(seen)})")
    return buf.getvalue()


def rebuild(raw, panel, out):
    check(not out.exists(), "Choose a new output directory")
    ids = panel_ids(panel)
    results = {}
    for sex, pin in PINS.items():
        path = raw / f"UKB_{sex}.height.bgen.stats.gz"
        with path.open("rb") as original:
            verify_source(original, pin, path.name)
            with gzip.GzipFile(fileobj=original, mode="rb") as src:
                data = project(src, ids)
        # zlib versions can differ in compression. Require the exact raw TSV.
        check(sha256(gzip.decompress(data)).hexdigest() == pin.plain_sha256,
              f"Incorrect decompressed {sex} slice. Check the panel and source")
        results[sex] = data
    out.mkdir()
    for sex, data in results.items():
        path = out / f"{sex}.height.genesis.tsv.gz"
        with path.open("xb") as dest:
            dest.write(data)
        print(f"{path}  {SELECTED_ROWS} rows, {UNIQUE_IDS} distinct IDs, TSV SHA-256 {PINS[sex].plain_sha256}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("raw", "panel", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    try:
        rebuild(args.raw, args.panel, args.out)
    except FileNotFoundError as ex:
        parser.exit(3, f"SKIP3. {ex}\nSupply both original files, exported panels and an existing output parent.\n")
    except (ValueError, OSError, EOFError) as ex:
        parser.exit(2, f"FAIL2. {ex}\nVerify the R051 inputs and retry with a fresh output directory.\n")
