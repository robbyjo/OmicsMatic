"""Reconstruct P180's 36-person Armenian panel from the published biallelic VCF."""
import argparse
import collections
import hashlib
import json
from pathlib import Path
import subprocess

def checksum(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def build(vcf, plink, directory):
    directory.mkdir(parents=True, exist_ok=False)
    absolute_plink = str(plink.resolve(strict=True))
    def run(*args):
        subprocess.run([absolute_plink, *map(str,args), "--threads", "2", "--memory", "1200"],
                       cwd=directory, check=True)
    run("--vcf", vcf.resolve(), "--double-id", "--autosome", "--keep-allele-order", "--make-bed", "--out", "unpruned")
    bim = directory / "unpruned.bim"
    original = directory / "deposited-identifiers.bim"
    bim.rename(original)
    names, keys = collections.Counter(), set()
    with original.open() as source, bim.open("x") as dest:
        for line in source:
            cols = line.split()
            names[cols[1]] += 1
            key = ":".join([cols[0], cols[3], *sorted(cols[4:6])])
            if key in keys:
                raise ValueError("Duplicate biallelic coordinate in the deposited panel")
            keys.add(key)
            cols[1] = key
            dest.write("\t".join(cols) + "\n")
    run("--bfile", "unpruned", "--indep-pairwise", "200", "25", "0.4", "--out", "prune")
    run("--bfile", "unpruned", "--extract", "prune.prune.in", "--make-bed", "--out", "panel")
    kept = (directory / "prune.prune.in").read_text().splitlines()
    extracted = [row.split()[1] for row in (directory / "panel.bim").open()]
    if len(kept) != len(set(kept)) or len(extracted) != len(set(extracted)) or set(kept) != set(extracted):
        raise ValueError("The extracted genotypes and the retained LD-pruned positions disagree")
    return dict(input_participants=len((directory / "panel.fam").read_text().splitlines()),
                biallelic_autosomal_sites=len(keys), duplicate_id_occurrences=sum(n-1 for n in names.values()),
                pruned_variants=len(kept), plink_sha256=checksum(plink), input_vcf_sha256=checksum(vcf),
                panel_sha256={ext: checksum(directory / ("panel."+ext)) for ext in ("bed","bim","fam")})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, type=Path)
    parser.add_argument("--plink", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    summary=build(args.vcf, args.plink,args.out)
    (args.out/"preparation.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
