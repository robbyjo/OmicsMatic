"""Rebuild the TCF7L2 original-tool control from the pinned, unpacked public references."""
import argparse
import csv
import gzip
import json
import math
from pathlib import Path
import subprocess
import sys


def haplotypes(vcf, alleles):
    result = {}
    with gzip.open(vcf, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            chrom, pos = fields[0], int(fields[1])
            if chrom != "10" or set(fields[3:5]) != alleles.get(pos):
                continue
            codes = [a for sample in fields[9:] for a in sample.split(":")[0].split("|")]
            if len(codes) != 5008 or set(codes) - {"0", "1"}:
                raise ValueError("Expected complete, phased biallelic calls for the 2,504 public donors")
            result[pos] = list(map(int, codes))
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--references", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path, help="New output directory")
    args = p.parse_args()
    args.out.mkdir()
    prefix = "10_114550452-115067678.json"
    data = json.loads((args.references / ("assoc_" + prefix)).read_text())["data"]
    positions = data["position"]
    lead = 114756041
    alleles = {pos: set(v.split("_")[-1].split("/")) for pos, v in zip(positions, data["variant"], strict=True)}
    with (args.out / "markers.tsv").open("w") as markers, (args.out / "association.tsv").open("w") as raw, \
            (args.out / "pretransformed.tsv").open("w") as transformed:
        markers.write("marker\tchromosome\tposition\trsid\n")
        raw.write("MarkerName\tP-value\n")
        transformed.write("MarkerName\tP-value\n")
        for pos, pv in zip(positions, data["pvalue"], strict=True):
            marker = f"chr10:{pos}"
            markers.write(f"{marker}\t10\t{pos}\t\n")
            raw.write(f"{marker}\t{pv}\n")
            transformed.write(f"{marker}\t{-math.log10(float(pv)):.16g}\n")
    panel = haplotypes(args.references / "haplotypes.vcf.gz", alleles)
    with (args.out / "pairs.tsv").open("w") as pairs:
        pairs.write("snp1\tsnp2\tdprime\trsquare\n")
        b = panel[lead]
        for pos, a in sorted(panel.items()):
            x, y = sum(a) / len(a), sum(b) / len(b)
            if not 0 < x < 1 or not 0 < y < 1:
                continue
            d = sum(i*j for i, j in zip(a, b, strict=True)) / len(a) - x*y
            bound = min(x*(1-y), (1-x)*y) if d >= 0 else min(x*y, (1-x)*(1-y))
            dp = min(1, abs(d) / bound)
            r2 = min(1, d*d / (x*(1-x)*y*(1-y)))
            pairs.write(f"chr10:{lead}\tchr10:{pos}\t{dp:.16g}\t{r2:.16g}\n")
    subprocess.run([sys.executable, str(Path(__file__).with_name("locuszoom_original_database.py")),
                    "--markers", str(args.out / "markers.tsv"), "--refflat", str(args.references / "hg19-refFlat.txt.gz"),
                    "--recomb", str(args.references / ("recomb_" + prefix)),
                    "--region", "10:114550452-115067678", "--out", str(args.out / "region.db")], check=True)


if __name__ == "__main__":
    main()
