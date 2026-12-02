"""Compare both axes and every Java LD value against two LDstore2-generated AGES loci."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import struct
import subprocess

ROOT = Path(__file__).resolve().parents[3]
REFERENCE = ROOT / "docs/literature/ldstore/REFERENCE-GCS.json"


def compare(java, jar, inputs, output, locus, refs):
    bcor = inputs / (locus + ".bcor")
    z = inputs / (locus + ".z")
    for path in (bcor, z):
        if hashlib.sha256(path.read_bytes()).hexdigest() != refs[path.name]["sha256"]:
            raise ValueError("Changed AGES input: " + path.name)
    data = bcor.read_bytes()
    magic, length, samples, n, level, start = struct.unpack_from("<7sQIIBQ", data)
    assert magic == b"bcor1.1" and length == len(data) and samples == 5656 and level == 3
    with z.open() as stream:
        header, *entries = (line.split() for line in stream)
    assert header[:5] == ["rsid", "chromosome", "position", "allele1", "allele2"] and len(entries) == n
    command = [java, "-jar", str(jar), "ldstore-tools", "--bcor", str(bcor)]
    metrics = []
    for label, order in [("full", list(range(n))), ("selected", [n - 1, 2, n // 2, 0])]:
        dst = output / (locus + "-" + label)
        args = command.copy()
        if label == "selected":
            selected = output / (locus + ".ids")
            selected.write_text("".join(entries[i][0]+"\n" for i in order), encoding="utf-8")
            args.extend(["--rsids", str(selected)])
        subprocess.run(args + ["--out", str(dst)], check=True)
        with (dst / "variants.tsv").open() as stream:
            fields, *axes = csv.reader(stream, delimiter="\t")
        assert fields == header[:5] + ["z_index"]
        assert axes == [entries[i][:5] + [str(i)] for i in order]
        # Each initial payload byte is one upper-triangle cell in this published precision.
        # Reconstruct by sequential iteration (independent of the reader's seek formula).
        lookup = {v:i for i,v in enumerate(order)}
        m = len(order)
        expected = [[1.0] * m for _ in order]
        at = start
        missing = negative = 0
        for i in range(n):
            for j in range(i + 1, n):
                raw = data[at]
                at += 1
                if i in lookup and j in lookup:
                    assert raw <= 128 or raw == 208
                    r = float("nan") if raw == 208 else (raw - 64) / 64
                    x, y = lookup[i], lookup[j]
                    expected[x][y] = expected[y][x] = r
                    negative += r < 0
                    missing += math.isnan(r)
        assert at == len(data)
        with (dst / "matrix.ld").open() as stream:
            for row, line in zip(expected, stream, strict=True):
                for a,b in zip(row, map(float,line.split()), strict=True):
                    assert a == b or math.isnan(a) and math.isnan(b)
        metrics.append(dict(mode=label, variants=m, compared_cells=m*m, unique_off_diagonal=m*(m-1)//2,
                            negative_pairs=negative, missing_pairs=missing, both_axes_match_z=True,
                            all_values_equal=True, samples=samples))
    return metrics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("java","jar","inputs","output"):
        parser.add_argument("--"+arg, type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir()
    refs = json.loads(REFERENCE.read_bytes())["files"]
    result = {l:compare(str(args.java), args.jar, args.inputs, args.output, l, refs) for l in ("loc_1_96","loc_1_1")}
    (args.output/"comparisons.json").write_text(json.dumps(result, indent=2)+"\n", encoding="utf-8")
