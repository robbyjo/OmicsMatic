"""Aggregate the original GSE96583 donor/condition cell metadata; no individual fields leave the host."""
import collections
import csv
import gzip
import hashlib
import itertools
import json
from pathlib import Path
import sys
import urllib.request

def main(folder):
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "GSE96583_batch2.total.tsne.df.tsv.gz"
    url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE96nnn/GSE96583/suppl/" + path.name
    if not path.exists():
        urllib.request.urlretrieve(url, path)
    count = collections.Counter()
    with gzip.open(path, "rt") as stream:
        header = next(stream).strip().split("\t")
        for row in csv.DictReader(stream, fieldnames=["barcode"] + header, delimiter="\t"):
            if row["multiplets"] == "singlet" and row["cell"] != "NA":
                count["D" + row["ind"], row["stim"], row["cell"]] += 1
    donors, conditions, groups = [sorted({key[i] for key in count}) for i in range(3)]
    assert len(donors) == 8 and conditions == ["ctrl", "stim"] and len(groups) == 8
    with (folder / "kang.tsv").open("w") as file:
        write = csv.writer(file, delimiter="\t", lineterminator="\n").writerow
        write(["sample", "cell_group", "count", "condition", "donor"])
        for donor, condition, group in itertools.product(donors, conditions, groups):
            write([donor + "." + condition, group, count[donor, condition, group], condition, donor])
    print(json.dumps(dict(url=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest(), cells=count.total(),
                          donors=len(donors), samples=16, groups=len(groups))))
if __name__ == "__main__":
    main(Path(sys.argv[1]))
