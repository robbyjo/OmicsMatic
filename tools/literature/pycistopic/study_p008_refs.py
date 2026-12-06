"""Apply the P008 notebooks' chromosome naming to UCSC hg38 sizes and check every observed donor contig."""
import argparse
import hashlib
import json
from pathlib import Path


def normalize(chrom):
    renamed = chrom.replace("v", ".")
    return renamed.split("_")[1] if "_" in renamed else renamed


def main(reference, contigs):
    raw = reference / "hg38.chrom.sizes"
    aliases = reference / "hg38.chromAlias.txt"
    canonical = {}
    for line in aliases.read_text().splitlines():
        if line.startswith("#"): continue
        names=line.split("\t")
        for name in names: canonical[name] = names[0]
    output = []
    inverse = {}
    for line in raw.read_text().splitlines():
        source, size = line.split("\t")
        label = normalize(source)
        if label in inverse:
            raise ValueError(f"The study's chromosome rewrite produces duplicate {label}")
        inverse[label] = source
        output.append(f"{label}\t{size}\n")
    observed = contigs.read_text().splitlines()
    if len(set(observed)) != len(observed) or not observed or any(inverse.get(n) != canonical.get(n) or n not in inverse for n in observed):
        raise ValueError("The independent UCSC alias record differs for a donor chromosome")
    target=reference/"p008.hg38.chrom.sizes"
    value="".join(output).encode("ascii")
    if target.exists():
        if target.read_bytes()!=value: raise ValueError("Existing derived chromosome sizes differ")
    else:
        with target.open("xb") as f: f.write(value)
    print(json.dumps(dict(original_contigs=len(inverse), observed_donor_contigs=len(observed),
                          renamed_donor_contigs=sum(inverse[n]!=n for n in observed),
                          all_indexed_contigs_unique=True, all_aliases_verified=True,
                          original_sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),
                          alias_reference_sha256=hashlib.sha256(aliases.read_bytes()).hexdigest(),
                          derived_bytes=len(value), derived_sha256=hashlib.sha256(value).hexdigest())))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference",type=Path,required=True);p.add_argument("--donor-contigs",type=Path,required=True)
    a=p.parse_args();main(a.reference,a.donor_contigs)
