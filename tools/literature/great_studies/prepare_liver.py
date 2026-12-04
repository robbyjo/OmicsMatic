"""Extract the aggregate peak/count inputs used to check the liver study's GREAT table."""
import argparse
import csv
from collections import Counter
import gzip
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile


def rows(book, index, strings):
    with book.open(f"xl/worksheets/sheet{index}.xml") as stream:
        for _, element in ET.iterparse(stream):
            if element.tag.endswith("}row"):
                if int(element.get("r")) >= 4:
                    values = {}
                    for cell in element:
                        value = cell.findtext("{*}v")
                        if value is not None:
                            key = cell.get("r").rstrip("0123456789")
                            values[key] = strings[int(value)] if cell.get("t") == "s" else value
                    if values:
                        yield values
                element.clear()


def prepare(directory):
    with zipfile.ZipFile(directory / "mmc2.xlsx") as book:
        strings = ["".join(s.itertext()) for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        markers = list(rows(book, 2, strings))
        published = list(rows(book, 3, strings))
    counts = Counter(r["B"] for r in markers)
    assert len(markers) == 17147 and len(published) == 100
    with (directory / "study-counts.tsv").open("w",newline="") as c, (directory / "published.tsv").open("w",newline="") as p:
        w = csv.writer(c, delimiter="\t", lineterminator="\n")
        pub = csv.writer(p, delimiter="\t", lineterminator="\n")
        w.writerow(["group","term","background","foreground","background_hits","foreground_hits"])
        pub.writerow(["p","fold","coverage"])
        for r in published:
            hits, total = int(r["G"]), int(r["H"])
            n = counts[r["B"]]
            assert round(hits/float(r["I"])) == n
            inferred = round(float(r["F"]) * n * total / hits)
            assert inferred == 254979
            w.writerow([r["B"],r["A"],inferred,n,total,hits])
            pub.writerow([r["D"],r["F"],r["I"]])
    target = set()
    for r in markers:
        if r["B"] == "NK-T":
            chrom, start, end = r["C"].split("-")
            target.add((chrom,int(start)-1,int(end)))
    assert len(target) == 516
    matches = 0
    with gzip.open(directory / "liver-peaks.bed.gz","rt") as inp, (directory / "nk-matched.bed").open("w") as fo:
        for line in inp:
            chrom,a,b,*_ = line.split()
            if (chrom,int(a),int(b)) in target:
                fo.write(line)
                matches += 1
    assert 0 < matches <= len(target)
    print("Exact full-depth coordinate matches among 516 NK-T markers:", matches)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory",type=Path)
    prepare(p.parse_args().directory)
