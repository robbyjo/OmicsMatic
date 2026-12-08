"""Restore public aggregate height/BMI GWAS and EUR LD scores; build allele-matched inputs."""
import argparse
import concurrent.futures
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import tarfile
import urllib.request

SOURCES = {
    "height.sumstats.gz": ("https://www.dropbox.com/s/clygq1yvw3v6c96/50_irnt.ldsc.imputed_v3.both_sexes.tsv.bgz?dl=1", "7e78b3ca717be62fdf8b68654ee8a2e30907f535da2a6e5eb5fb7d7f79c9913a"),
    "bmi.sumstats.gz": ("https://www.dropbox.com/s/iosq5liwda3gvca/21001_irnt.ldsc.imputed_v3.both_sexes.tsv.bgz?dl=1", "8d88d8cee6599e0555c8d9ae995eea6bba0e1f591dc08c42de382c27407fbee3"),
    "eur_w_ld_chr.tar.gz": ("https://zenodo.org/records/8182036/files/eur_w_ld_chr.tar.gz?download=1", "e2f16343c4cfaa76caa7d0c03d26b489"),
}

def restore(item, refs):
    name, (url, expected) = item
    file = refs/name
    if not file.exists():
        with urllib.request.urlopen(url, timeout=120) as response:
            data = response.read()
        digest = hashlib.md5(data).hexdigest() if len(expected) == 32 else hashlib.sha256(data).hexdigest()
        assert digest == expected
        file.write_bytes(data)
    tag = "md5" if len(expected) == 32 else "sha256"
    with file.open("rb") as stream:
        assert hashlib.file_digest(stream, tag).hexdigest() == expected

def load_signs(file):
    with gzip.open(file, "rt") as stream:
        rows = {}
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["SNP"] in rows:
                raise ValueError("Duplicate source rsID")
            rows[row["SNP"]] = (row["A1"].strip(), row["A2"].strip(), float(row["Z"]))
        return rows

def main(root):
    refs = root/"refs"
    refs.mkdir(parents=True, exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda item: restore(item, refs), SOURCES.items()))
    panel = refs/"eur_w_ld_chr"
    panel.mkdir(exist_ok=True)
    with tarfile.open(refs/"eur_w_ld_chr.tar.gz") as archive:
        for c in range(1,23):
            name = str(c)+".l2.ldscore.gz"
            (panel/name).write_bytes(archive.extractfile("eur_w_ld_chr/"+name).read())
    x = load_signs(refs/"height.sumstats.gz")
    y = load_signs(refs/"bmi.sumstats.gz")
    counts = dict(height=len(x), bmi=len(y), ld=0, missing=0, maf=0, mhc=0, mismatched=0, reversed=0, used=0)
    target = root/"input"
    target.mkdir(exist_ok=True)
    out = (target/"height-bmi.tsv").open("w")
    weighted = (target/"weighted.tsv").open("w")
    swap = (target/"bmi-height.tsv").open("w")
    negate = (target/"height-negated-bmi.tsv").open("w")
    for f in (out,swap,negate,weighted):
        print("CHR\tBP\tSNP\tL2\tZ1\tZ2"+("\tWEIGHT" if f is weighted else ""),file=f)
    for c in range(1,23):
        with gzip.open(panel/(str(c)+".l2.ldscore.gz"),"rt") as f:
            for row in csv.DictReader(f,delimiter="\t"):
                counts["ld"] += 1
                pos, snp = int(row["BP"]), row["SNP"]
                if not (float(row["MAF"]) > .05):
                    counts["maf"] += 1; continue
                if c == 6 and 25_000_000 <= pos <= 34_000_000:
                    counts["mhc"] += 1;continue
                if snp not in x or snp not in y:
                    counts["missing"] += 1;continue
                a,b,z1 = x[snp]; a2,b2,z2 = y[snp]
                if (a,b)==(b2,a2): z2 = -z2; counts["reversed"] += 1
                elif (a,b)!=(a2,b2): counts["mismatched"] += 1;continue
                common = [str(c),str(pos),snp,row["L2"]]
                for f,v,w in [(out,z1,z2),(swap,z2,z1),(negate,z1,-z2),(weighted,z1,z2)]:
                    suffix = [str(1/(1+max(0,float(row["L2"]))))] if f is weighted else []
                    print(*common, str(v), str(w), *suffix, sep="\t", file=f)
                counts["used"] += 1
    for f in (out,swap,negate,weighted): f.close()
    (root/"inputs.json").write_text(json.dumps(counts, indent=2)+"\n")

if __name__ == "__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);main(p.parse_args().root.resolve())
