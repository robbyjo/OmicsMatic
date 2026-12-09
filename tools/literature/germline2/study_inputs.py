"""Project author-distributed phased Hazleton genotypes into GERMLINE2's Oxford format.

Panels use all six samples in original order. The HDF5 marker map is in Morgans;
Oxford genetic-map values are centimorgans. The dense VCF panel uses the public
reference-allele frequency and imputation INFO as a separate sensitivity.
"""

import argparse
from collections import Counter
import csv
import gzip
import hashlib
from itertools import groupby
import json
from pathlib import Path
from contextlib import ExitStack


def digest(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sample_file(p, samples):
    if len(set(samples)) != len(samples) or len(samples) != 6:
        raise ValueError("Unexpected study sample panel")
    with p.open("x") as out:
        out.write("ID_1 ID_2 missing\n0 0 0\n")
        for s in samples:
            out.write(s + " " + s + " 0\n")


def haps_line(c, pos, ref, alt, gt):
    return "{} {}:{} {} {} {} {}\n".format(
        c, c, pos, pos, ref, alt, " ".join(str(a) for a in gt)
    )


def map3(refs):
    m = {}
    with (refs / "v51.1_1240k.snp").open() as src:
        for l in src:
            name, c, morgan, pos, _, _ = l.split()
            if c == "3":
                pos = int(pos)
                cm = 100 * float(morgan)
                if pos in m and m[pos] != cm:
                    raise ValueError("Conflicting genetic-map coordinates")
                m[pos] = cm
    return m


def prepare(refs, dest):
    import h5py
    import numpy as np

    dest.mkdir()
    m = map3(refs)
    if any(
        v1 > v2
        for v1, v2 in zip((m[k] for k in sorted(m)), [m[k] for k in sorted(m)][1:])
    ):
        raise ValueError("Genetic map decreases on chromosome 3")
    targets = {
        int(s.split()[1])
        for s in (refs / "snps_bcftools_ch3.csv").read_text().splitlines()
    }
    report = {
        "genetic_map_chr3_positions": len(m),
        "target_chr3_positions": len(targets),
        "profiles": {},
    }
    profiles = ["chr3-target", "chr3-high-info", "chr20-target", "chr20-high-info"]
    for kind in profiles:
        (dest / kind).mkdir()
    with ExitStack() as stack:
        outputs = {
            k: stack.enter_context((dest / k / "input.haps").open("x"))
            for k in profiles
        }
        totals = {k: 0 for k in profiles}
        previous = {k: 0 for k in profiles}
        counters = Counter()
        src = refs / "example_hazelton_chr3.vcf.gz"
        with gzip.open(src, "rt") as f:
            samples = (
                next(line for line in f if line.startswith("#CHROM"))
                .rstrip()
                .split("\t")[9:]
            )

            def at_position(line):
                fields = line.split("\t", 2)
                return fields[0], int(fields[1])

            for (chrom, pos), group in groupby(f, key=at_position):
                records = list(group)
                counters["vcf_records"] += len(records)
                if len(records) > 1:
                    counters["duplicate_positions_excluded"] += 1
                    counters["records_at_duplicate_positions"] += len(records)
                    continue
                fields = records[0].rstrip().split("\t")
                _, _, _, ref, alt, _, _, info, fmt = fields[:9]
                if (
                    chrom != "3"
                    or len(ref) != 1
                    or len(alt) != 1
                    or alt not in "ACGT"
                    or ref not in "ACGT"
                ):
                    continue
                counters["biallelic_snv"] += 1
                kv = dict(x.split("=", 1) for x in info.split(";") if "=" in x)
                fref = float(kv.get("RAF", "nan"))
                quality = float(kv.get("INFO", "nan"))
                keep = []
                if pos in targets and pos in m:
                    keep.append("chr3-target")
                if 0.01 < fref < 0.99 and quality > 0.8:
                    keep.append("chr3-high-info")
                if not keep:
                    continue
                idx = fmt.split(":").index("GT")
                geno = [v.split(":")[idx] for v in fields[9:]]
                if any(g not in ("0|0", "0|1", "1|0", "1|1") for g in geno):
                    counters["incomplete_or_unphased_selected"] += 1
                    continue
                txt = haps_line(
                    chrom, pos, ref, alt, [a for g in geno for a in (g[0], g[2])]
                )
                for k in keep:
                    if pos <= previous[k]:
                        raise ValueError(
                            "Non-increasing selected marker position " + str(pos)
                        )
                    previous[k] = pos
                    outputs[k].write(txt)
                    totals[k] += 1
        for kind in profiles[:2]:
            with (dest / kind / "input.map").open("x") as out:
                out.write("position rate cM\n")
                for pos in sorted(m):
                    out.write(f"{pos} 0 {m[pos]:.8f}\n")
            sample_file(dest / kind / "input.sample", samples)
        src = refs / "release.ch20.h5"
        with h5py.File(str(src), "r") as f:

            def text(value):
                return value.decode() if isinstance(value, bytes) else str(value)

            names = [text(v) for v in f["samples"][:]]
            if names != samples:
                raise ValueError("Study sample labels differ by chromosome")
            gd = f["calldata/GT"][:]
            positions = f["variants/POS"][:]
            genmap = f["variants/MAP"][:]
            refs20 = f["variants/REF"][:]
            alts = f["variants/ALT"][:]
            raf = f["variants/RAF"][:, 0]
            info = f["variants/INFO"][:, 0]
            if np.any(np.diff(positions) < 0) or np.any(np.diff(genmap) < 0):
                raise ValueError("Unsorted chromosome 20 coordinates")
            hist = Counter(int(v) for v in positions)
            report["hdf5_duplicate_positions_excluded"] = sum(
                n > 1 for n in hist.values()
            )
            report["hdf5_records_at_duplicate_positions"] = sum(
                n for n in hist.values() if n > 1
            )
            for i, (pos, cm) in enumerate(zip(positions, genmap)):
                if hist[int(pos)] > 1:
                    continue
                ref, alt = text(refs20[i]), text(alts[i][0])
                if (
                    len(ref) != 1
                    or len(alt) != 1
                    or text(alts[i][1]) != ""
                    or not np.all((gd[i] == 0) | (gd[i] == 1))
                ):
                    continue
                txt = haps_line("20", int(pos), ref, alt, gd[i].ravel())
                for kind in ["chr20-target"] + (
                    ["chr20-high-info"]
                    if 0.01 < raf[i] < 0.99 and info[i] > 0.8
                    else []
                ):
                    outputs[kind].write(txt)
                    totals[kind] += 1
            for kind in profiles[2:]:
                with (dest / kind / "input.map").open("x") as out:
                    out.write("position rate cM\n")
                    for pos, cm in zip(positions, genmap):
                        if hist[int(pos)] == 1:
                            out.write(f"{pos} 0 {float(cm) * 100:.12f}\n")
                sample_file(dest / kind / "input.sample", samples)
            report["hdf5_records"] = len(positions)
        report["vcf_statistics"] = dict(counters)
    for k in profiles:
        report["profiles"][k] = dict(
            markers=totals[k],
            full_words=totals[k] // 64,
            unprocessed_final_markers=totals[k] % 64,
            sha256={f.name: digest(f) for f in sorted((dest / k).iterdir())},
        )
    report["samples"] = samples
    report["scope"] = (
        "Author example haplotypes in input order. Reference RAF and INFO filters are analytical sensitivities. P078 did not report GERMLINE2-specific filter flags or per-replicate files."
    )
    with (dest / "STUDY-INPUTS.json").open("x") as out:
        json.dump(report, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("refs", type=Path)
    p.add_argument("destination", type=Path)
    args = p.parse_args()
    prepare(args.refs, args.destination)
