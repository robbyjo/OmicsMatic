# SPDX-License-Identifier: GPL-3.0-or-later
"""Inspect source formats in memory. No coordinates are converted and no weights are exported."""
import csv
import hashlib
import json
import math
import urllib.request
from pathlib import Path
from fixture import TRAITS

REVISION = "1bb585bee233dff0382d1ff33475937db20285a6"
ROOT = f"https://raw.githubusercontent.com/broadinstitute/eMERGE-implemented-PRS-models-Lennon-et-al/{REVISION}/prs_files/"


def inspect(trait):
    url = ROOT + trait + "_PRS_weights.txt"
    seen = set()
    duplicate = unaligned = symbolic = malformed = non_snv = count = 0
    digest = hashlib.sha256()
    total = 0
    with urllib.request.urlopen(url, timeout=120) as stream:
        def lines():
            nonlocal total
            for line in stream:
                digest.update(line)
                total += len(line)
                yield line.decode("utf-8-sig")
        rows = csv.reader(lines(), delimiter="\t")
        header = next(rows)
        assert len(header) == 7
        for row in rows:
            count += 1
            if len(row) != 7:
                malformed += 1
                continue
            ident, effect, weight, chrom, pos, second, other = row
            if not pos.isdigit() or int(pos)<1 or not math.isfinite(float(weight)):
                malformed += 1
                continue
            unaligned += effect != second
            non_snv += len(effect) != 1 or len(other) != 1
            symbolic += bool(set(effect + other) - set("ACGT"))
            coord = (chrom, int(pos))
            duplicate += coord in seen
            seen.add(coord)
    return dict(source=url, header=header, rows=count, malformed_rows=malformed, repeated_positions=duplicate,
                effect_column_disagreements=unaligned, non_single_base_pairs=non_snv, non_acgt_pairs=symbolic,
                bytes=total, sha256=digest.hexdigest())


if __name__ == "__main__":
    import sys
    with Path(sys.argv[1]).open("x", encoding="utf8") as dst:
        json.dump({trait: inspect(trait) for trait in TRAITS}, dst, indent=2)
        dst.write("\n")
