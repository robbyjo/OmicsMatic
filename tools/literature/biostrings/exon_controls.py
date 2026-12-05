"""Run the packaged exon-gc command against original Biostrings on edge cases and randomized ranges."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import random
import subprocess


def check(args):
    jar = args.jar.resolve(strict=True)
    root = args.work.resolve()
    root.mkdir(parents=True, exist_ok=False)
    rng = random.Random(12052026)
    # Prefix totals k / n exercise R's binary rounding, including exact decimal half cases.
    seq = {"rational": "c"*200 + "t"*200,
           "iupac": "".join(rng.choice("acgtRYSWKMBDHVN-+.") for _ in range(140003))}
    coords = [("rational", 201-k, 200+n-k) for n in range(1, 201) for k in range(n+1)]
    for _ in range(800):
        start = rng.randint(1, len(seq["iupac"])+1)
        end = min(len(seq["iupac"]), start+rng.randint(-1, 500))
        coords.append(("iupac", start, end))
    coords.extend([("iupac", 1, 65538), ("iupac", 1, 0), ("iupac", 140004, 140003),
                   ("iupac", 1, 65538), ("iupac", 1, 140003)])
    # Include each ambiguity character on its own, ensuring zero denominators are exercised.
    seq["letters"] = "ACGTRYSWKMBDHVN-+."
    coords.extend(("letters", i, i) for i in range(1, len(seq["letters"])+1))
    fasta, locations, output = (root/k for k in ("sequence.fa", "ranges.tsv", "observed.tsv"))
    entries = []
    position = 0
    with fasta.open("wb") as f:
        for name, bases in seq.items():
            header = (">"+name+"  AC:generated edge control\n").encode()
            f.write(header)
            position += len(header)
            width = min(len(bases), 80)
            entries.append(f"{name}\t{len(bases)}\t{position}\t{width}\t{width+1}\n")
            for i in range(0, len(bases), width):
                row = (bases[i:i+width]+"\n").encode()
                f.write(row)
                position += len(row)
    Path(str(fasta)+".fai").write_bytes("".join(entries).encode())
    with locations.open("w", encoding="ascii", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(("chrom","start","end"))
        writer.writerows(coords)
    subprocess.run([args.java, "-jar", str(jar), "biostrings", "exon-gc", "--fasta", str(fasta),
                    "--ranges", str(locations), "--out", str(output)], check=True)
    rscript = Path(__file__).with_name("exon_controls.R").resolve()
    raw = subprocess.check_output([args.rscript, "--vanilla", str(rscript), str(fasta), str(locations), str(output)],
                                  text=True).strip().split("\t")
    edition, rows, nan, empty, ambiguities = raw
    assert int(rows) == len(coords) and int(nan) >= 14 and int(empty) >= 2
    digest = hashlib.sha256()
    with jar.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            digest.update(chunk)
    return dict(jar_sha256=digest.hexdigest(),
                original_biostrings=edition, seed=12052026, ordered_ranges=int(rows),
                no_canonical_base=int(nan), zero_width=int(empty), ranges_with_noncanonical_letters=int(ambiguities),
                checked=["order and coordinates","paper length", "sequence width", "A", "T", "G", "C",
                         "GC", "ATGC", "unrounded fraction and NaN", "R two-decimal rounding"],
                exact_comparison=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    result = check(args)
    with args.report.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
