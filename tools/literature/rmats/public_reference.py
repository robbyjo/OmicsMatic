"""Acquire the four public nf-core RNA-seq BAMs and the ten P027 author result tables."""
import csv
import hashlib
import json
from pathlib import Path
import sys
import urllib.request

REVISION = "8b5212b3f70754386a83c36ed6ed53295042cda2"
UPSTREAM = "https://raw.githubusercontent.com/nf-core/test-datasets/" + REVISION + "/"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM8778nnn/"


def main(root):
    root.mkdir()
    sources = {}
    def fetch(source, name):
        with urllib.request.urlopen(source, timeout=120) as response:
            data = response.read()
            expected = response.headers.get("Content-Length")
            if expected and len(data) != int(expected):
                raise OSError("Incomplete public file " + name)
        (root / name).write_bytes(data)
        sources[name] = {"url": source, "sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}

    fetch(UPSTREAM + "samplesheet/samplesheet_bam.csv", "upstream-samples.csv")
    fetch(UPSTREAM + "reference/genes_chrX.gtf", "genes_chrX.gtf")
    with (root / "upstream-samples.csv").open() as sheet, (root / "samples.tsv").open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample","group","bam"])
        for row in csv.DictReader(sheet):
            name = row["sample"] + ".Aligned.out.bam"
            fetch(UPSTREAM + "testdata/" + name, name)
            writer.writerow([row["sample"],row["condition"],name])
    for number, event in enumerate(("A3SS","A5SS","MXE","RI","SE"), start=8778042):
        sample = "GSM" + str(number)
        for mode in ("JC","JCEC"):
            name = f"{sample}_{event}.MATS.{mode}.txt.gz"
            fetch(f"{GEO}{sample}/suppl/{name}",name)
    fetch(GEO + "GSM8778047/suppl/GSM8778047_summary.txt.gz","GSM8778047_summary.txt.gz")
    (root / "sources.json").write_text(json.dumps(sources, indent=2)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
