"""Create phased PLINK PED/MAP files from the four published P078 data projections."""
import argparse
from bisect import bisect_left
import hashlib
import json
from pathlib import Path


def sha(path):
    checksum = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1 << 20), b""):
            checksum.update(chunk)
    return checksum.hexdigest()


def coordinates(path):
    pos, cm = [], []
    for row in path.read_text().splitlines()[1:]:
        bp, _, distance = row.split()
        pos.append(int(bp))
        cm.append(float(distance))
    if any(b <= a for a, b in zip(pos, pos[1:])) or any(b < a for a, b in zip(cm, cm[1:])):
        raise ValueError("Marker position or genetic distance out of order")

    def interpolate(bp):
        i = bisect_left(pos, bp)
        if i == len(pos):
            return cm[-1]
        if pos[i] == bp or i == 0:
            return cm[i]
        ratio = (bp - pos[i - 1]) / (pos[i] - pos[i - 1])
        return cm[i - 1] + ratio * (cm[i] - cm[i - 1])
    return interpolate


def project(in_dir, dest, frozen):
    profile = in_dir.name
    for name, digest in frozen["sha256"].items():
        if sha(in_dir / name) != digest:
            raise ValueError("The author panel projection differs for " + profile + "/" + name)
    people = [line.split()[1] for line in (in_dir / "input.sample").read_text().splitlines()[2:]]
    projected = [[] for _ in people]
    cm = coordinates(in_dir / "input.map")
    dest.mkdir()
    first, last, markers = None, None, 0
    with (in_dir / "input.haps").open() as source, (dest / "input.map").open("x") as map_out:
        for line in source:
            ch, rsid, bp, ref, alt, *alleles = line.split()
            if len(alleles) != 2 * len(people) or set(alleles) - {"0", "1"}:
                raise ValueError("Unexpected phase calls")
            bases = (ref, alt)
            if set(bases) - set("ACGT") or ref == alt:
                raise ValueError("Unexpected biallelic SNP")
            position = int(bp)
            if last is not None and position <= last:
                raise ValueError("Nonunique or unsorted marker")
            if first is None:
                first = position
            last = position
            markers += 1
            map_out.write(f"{ch}\t{rsid}\t{cm(position):.12f}\t{bp}\n")
            for i, row in enumerate(projected):
                row.extend(bases[int(a)] for a in alleles[2 * i:2 * i + 2])
    if markers != frozen["markers"]:
        raise ValueError("Projected marker count differs")
    with (dest / "input.ped").open("x") as ped_out:
        for name, alleles in zip(people, projected):
            ped_out.write(" ".join([name, name, "0", "0", "0", "-9", *alleles]) + "\n")
    return dict(people=people, markers=markers, minimum_bp=first, maximum_bp=last,
                first_cm=cm(first), last_cm=cm(last), input_sha256=frozen["sha256"],
                ped_sha256=sha(dest / "input.ped"), map_sha256=sha(dest / "input.map"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("oxford", "prior_manifest", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    args.output.mkdir()
    prior = json.loads(args.prior_manifest.read_bytes())
    profiles = {k: project(args.oxford / k, args.output / k, v) for k, v in prior["profiles"].items()}
    result = dict(profiles=profiles, prior_manifest_sha256=sha(args.prior_manifest),
                  people=prior["samples"], filter_scope={
                      "high-info": "Imputation INFO >0.8 and reference allele frequency strictly between 0.01 and 0.99.",
                      "target": "Sensitivity on all eligible chromosome 3 target or chromosome 20 HDF5 records."},
                  projection="Each two phased 0/1 alleles became their corresponding two PED allele letters in the same order. The MAP stores one cumulative cM per marker, interpolated against the published map.")
    with (args.output / "STUDY-INPUTS.json").open("x") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
