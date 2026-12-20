#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent regional sensitivity control for R004 Supplementary Note 6.

Run prepare DIR on the two pinned GRCh38 files, use sites.tsv for the packaged
analysis, then run verify DIR RESULTDIR REPORT.json. The chosen effect variance
and distance scale are sensitivity settings. The historical priors are unknown.
"""

import argparse
import csv
import gzip
import hashlib
import json
import math
import platform
import re
from collections import Counter
from pathlib import Path
from typing import NamedTuple


GTF = "gencode.v32.annotation.gtf.gz"
GWAS = "GCST90205183.h.tsv.gz"
SOURCES = {
    GTF: dict(url="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_32/" + GTF,
              sha256="da9dc827e9a111c9bde60c55f55b7d37ffebc4649fc01f0745a670240e939ed4"),
    GWAS: dict(url="https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
                   "GCST90205001-GCST90206000/GCST90205183/harmonised/" + GWAS,
               sha256="83aae9a1ac888fdbbddd12bdbf9caec01962fbbf95327309d0e56da28583e8ce"),
}
WINDOW, SCALE, VARIANCE = 500000, 50000, 0.04
TOLERANCE = 1e-9


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            digest.update(block)
    return digest.hexdigest()


class Site(NamedTuple):
    feature: str
    chrom: int
    tss: int
    strand: str
    symbol: str


def select_sites(directory):
    for name, source in SOURCES.items():
        require(sha(directory / name) == source["sha256"], "Source checksum mismatch for " + name)
    autosomes = {"chr" + str(i): i for i in range(1, 23)}
    candidates = {i: [] for i in autosomes.values()}
    esr1 = []
    with gzip.open(directory / GTF, "rt", encoding="utf-8") as records:
        for line in records:
            if line.startswith("#") or "\tgene\t" not in line:
                continue
            chrom, _, kind, start, end, _, strand, _, attrs = line.split("\t")
            if kind != "gene" or chrom not in autosomes:
                continue
            fields = dict(re.findall(r'(\w+) "([^"]+)";', attrs))
            if fields["gene_type"] != "protein_coding":
                continue
            require(strand in ("+", "-"), "Unexpected strand")
            tss = int(start if strand == "+" else end)
            site = Site(fields["gene_id"], autosomes[chrom], tss, strand, fields["gene_name"])
            if tss >= 1000000:
                candidates[site.chrom].append(site)
            if site.symbol == "ESR1":
                esr1.append(site)
    require(len(esr1) == 1, "Expected one ESR1 coding gene")
    selected = []
    for chrom, genes in candidates.items():
        require(len(genes) >= 2, f"Missing coding genes for chromosome {chrom}")
        selected.extend(sorted(genes, key=lambda site: site.tss)[:2])
    if esr1[0] not in selected:
        selected.append(esr1[0])
    require(len({s.feature for s in selected}) == 45, "Expected 45 distinct GENCODE v32 gene IDs")
    # Python stable sorting preserves annotation order for equal coordinates.
    return sorted(selected, key=lambda site: (site.chrom, site.tss))


def site_table(sites):
    rows = [f"{s.feature}\t{s.chrom}\t{s.tss}\n" for s in sites]
    return ("feature\tchrom\ttss\n" + "".join(rows)).encode("utf-8")


def reference(directory, sites, report):
    """Scan the original release once. Store only variants within selected windows."""
    windows = {i: [] for i in range(1, 23)}
    entries = {s.feature: [] for s in sites}
    for site in sites:
        windows[site.chrom].append(site)
    total = inside = shared = 0
    with gzip.open(directory / GWAS, "rb") as stream:
        header = stream.readline().split(b"\t")
        require(header[:6] == [b"chromosome", b"base_pair_location", b"effect_allele",
                               b"other_allele", b"beta", b"standard_error"], "Unexpected GWAS columns")
        for line in stream:
            chrom, pos, _, _, beta, se, _ = line.split(b"\t", 6)
            pos = int(pos)
            total += 1
            matches = 0
            for site in windows[int(chrom)]:
                distance = pos - site.tss
                if abs(distance) > WINDOW:
                    continue
                if matches == 0:
                    sd = float(se)
                    require(sd > 0, "Expected a positive standard error")
                    variance = sd * sd
                    shrink = VARIANCE / (variance + VARIANCE)
                    log_bf = (math.log(variance / (variance + VARIANCE)) + shrink * (float(beta) / sd)**2) / 2
                entries[site.feature].append((pos, log_bf, -abs(distance) / SCALE))
                matches += 1
            inside += matches > 0
            shared += matches > 1
    report.update(gwas_rows=total, covered_gwas_rows=inside, rows_in_multiple_windows=shared,
                  associations=sum(map(len, entries.values())))
    require(total == 8312193 and shared > 0, "Expected the full release and overlapping cis windows")
    return entries


def log_weighted_mean(rows):
    if not rows:
        return None
    peak = max(bf + prior for _, bf, prior in rows)
    numerator = math.fsum(math.exp(bf + prior - peak) for _, bf, prior in rows)
    denominator = math.fsum(math.exp(prior) for _, _, prior in rows)
    return peak + math.log(numerator) - math.log(denominator)


def compare_number(errors, field, token, expected):
    observed = float(token)
    require(math.isfinite(observed) and math.isfinite(expected), "Nonfinite " + field)
    errors[field] = max(errors[field], abs(observed - expected))


def check_associations(path, sites, entries, errors):
    lookup = {s.feature: s for s in sites}
    offsets = Counter()
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t", strict=True)
        require(next(reader) == ["feature", "variant", "chrom", "pos", "distance_bp", "log_bf", "log_prior"],
                "Unexpected association columns")
        for feature, variant, chrom, pos, distance, bf, prior in reader:
            site = lookup[feature]
            index = offsets[feature]
            require(index < len(entries[feature]), "Additional association for " + feature)
            coordinate, want_bf, want_prior = entries[feature][index]
            require(variant and int(chrom) == site.chrom and int(pos) == coordinate
                    and int(distance) == coordinate - site.tss,
                    f"Association identity, order or signed distance mismatch for {feature} at {coordinate}")
            compare_number(errors, "log_bf", bf, want_bf)
            compare_number(errors, "log_prior", prior, want_prior)
            offsets[feature] += 1
    require(all(offsets[key] == len(rows) for key, rows in entries.items()), "Missing associations")


def check_regions(path, sites, entries, errors, report):
    summary = report["regions"] = []
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.reader(f, delimiter="\t", strict=True)
        require(next(reader) == ["feature", "chrom", "tss", "variants", "log_regional_bf"],
                "Unexpected regional columns")
        for site in sites:
            row = next(reader, None)
            require(row is not None, "Missing region for " + site.feature)
            feature, chrom, tss, count, log_bf = row
            matches = entries[site.feature]
            require((feature, int(chrom), int(tss)) == site[:3] and int(count) == len(matches),
                    "Wrong regional order, TSS or variant count for " + site.feature)
            target = log_weighted_mean(matches)
            if target is None:
                require(log_bf == "NA", "An empty region must have NA evidence")
            else:
                compare_number(errors, "log_regional_bf", log_bf, target)
            summary.append(dict(**site._asdict(), variants=len(matches), reference_log_regional_bf=target))
        require(next(reader, None) is None, "Additional regional rows")
    report["region_count"] = len(summary)


def verify(args, report):
    sites = select_sites(args.directory)
    original = args.directory / "sites.tsv"
    require(original.read_bytes() == site_table(sites), "Changed site selection or order")
    associations, regions = args.result / "associations.tsv", args.result / "regions.tsv"
    report["sha256"] = {p.name: sha(p) for p in (original, associations, regions)}
    entries = reference(args.directory, sites, report)
    errors = report["max_abs_errors"] = dict(log_bf=0.0, log_prior=0.0, log_regional_bf=0.0)
    check_associations(associations, sites, entries, errors)
    check_regions(regions, sites, entries, errors, report)
    require(max(errors.values()) <= TOLERANCE, "Log evidence or log prior beyond tolerance")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    stages = parser.add_subparsers(dest="stage", required=True)
    stages.add_parser("prepare").add_argument("directory", type=Path)
    check = stages.add_parser("verify")
    for arg in ("directory", "result", "report"):
        check.add_argument(arg, type=Path)
    args = parser.parse_args()
    if args.stage == "prepare":
        sites = select_sites(args.directory)
        with (args.directory / "sites.tsv").open("xb") as f:
            f.write(site_table(sites))
        print(json.dumps(dict(regions=len(sites), strands=Counter(s.strand for s in sites))))
        return
    require(not args.report.exists(), "Refusing to replace report")
    report = dict(status="FAIL", sources=SOURCES, verifier_sha256=sha(Path(__file__)),
                  python=platform.python_version(), absolute_tolerance=TOLERANCE,
                  scope="Independent sensitivity analysis. Historical priors and HECA enrichment were not tested.",
                  selection="First two protein-coding TSS at or beyond 1 Mb per autosome plus ESR1",
                  settings=dict(inclusive_window_bp=WINDOW, prior_variance=VARIANCE,
                                exponential_distance_scale_bp=SCALE, ld_correction=False))
    try:
        verify(args, report)
        report["status"] = "PASS"
    except Exception as exc:
        report["error"] = str(exc)
        raise
    finally:
        with args.report.open("x", encoding="utf-8") as f:
            json.dump(report, f, indent=2, sort_keys=True, allow_nan=False)
            f.write("\n")
    print(json.dumps(report["max_abs_errors"]))


if __name__ == "__main__":
    main()
