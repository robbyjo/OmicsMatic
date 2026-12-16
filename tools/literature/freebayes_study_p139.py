"""Audit released phased GM12878 counts and prepare build-matched public SNPs for comparison."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

from emmax_study_tables import Workbook

BASES = {"A", "C", "G", "T"}
RC = str.maketrans("ACGT", "TGCA")
FIELDS = {
    "lead": ("B", "BD", "BB", "BC", "BQ", "BR", "BE", "BS", "BT", "BA"),
    "dependent": ("Y", "BL", "BJ", "BK", "BU", "BV", "BM", "BW", "BX", "BI")}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read_counts(book):
    by_site = defaultdict(lambda: defaultdict(set))
    keys = defaultdict(set)
    checks = Counter()
    for n, row in Workbook(book).rows("Master_table_Peak_pairs_no_effe"):
        if n == 1:
            continue
        checks["peak_pair_rows"] += 1
        for role, cols in FIELDS.items():
            chrom, pos, ref, alt, ro, ao, phase, active, passive, identifier = [row.get(c, "") for c in cols]
            if not (ro.isdigit() and ao.isdigit() and pos.isdigit()):
                continue
            checks[role + "_rows"] += 1
            locus = (chrom, int(pos), ref, alt)
            keys[role].add(locus)
            checks[role + "_phased_het"] += phase in ("0|1", "1|0")
            if active.isdigit() and passive.isdigit():
                checks[role + "_comparable_active_passive"] += 1
                checks[role + "_same_unordered_active_passive_counts"] += sorted((int(ro), int(ao))) == sorted((int(active), int(passive)))
            if role == "dependent" and row.get("BO", "").isdigit() and row.get("BP", "").isdigit():
                checks["dependent_comparable_second_copy"] += 1
                checks["dependent_same_second_copy"] += (ro, ao) == (row["BO"], row["BP"])
            data = by_site[locus]
            data["counts"].add((int(ro), int(ao)))
            data["phase"].add(phase)
            data["ids"].add(identifier)
    return by_site, {"rows": dict(checks), "unique_loci_by_role": {k: len(v) for k, v in keys.items()},
                     "unique_loci_union": len(by_site), "inconsistent_repeated_count_pairs": sum(
                         len(v["counts"]) != 1 for v in by_site.values())}


def translate(chain, positions):
    """Retain all chain-block hits; a single base must have a unique destination."""
    positions = sorted(set(positions))
    result = defaultdict(set)
    with gzip.open(chain, "rt") as f:
        for line in f:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                chrom, strand, t = fields[2], fields[4], int(fields[5])
                dest, qsize, direction, q = fields[7], int(fields[8]), fields[9], int(fields[10])
                if strand != "+":
                    raise ValueError("Unexpected UCSC reference strand")
                continue
            length = int(fields[0])
            if chrom == "chr1":
                for pos in positions[bisect_left(positions, t+1):bisect_left(positions, t+length+1)]:
                    offset = q + pos - 1 - t
                    new = offset + 1 if direction == "+" else qsize - offset
                    result[pos].add((dest, new, direction))
            if len(fields) == 3:
                t += length + int(fields[1])
                q += length + int(fields[2])
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for k in ("workbook", "chain", "fasta", "giab", "out"):
        p.add_argument("--" + k, type=Path, required=True)
    p.add_argument("--stop", type=int, default=25000000)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    counts, summary = read_counts(args.workbook)
    positions = [k[1] for k in counts if k[0] == "chr1"]
    hits = translate(args.chain, positions)
    region = "chr1:1-" + str(args.stop)
    query = subprocess.check_output(["bcftools", "query", "-r", region, "-i", 'N_ALT=1 && TYPE="snp"',
                                     "-f", "%POS\\t%REF\\t%ALT\\t%FILTER\\t[%GT]\\n", str(args.giab)], text=True)
    truth = {tuple(row[:3]) for row in csv.reader(query.splitlines(), delimiter="\t")
             if row[3] == "PASS" and row[4] in ("0/1", "1/0", "0|1", "1|0")}
    sequence = "".join(subprocess.check_output(["samtools", "faidx", str(args.fasta), region],
                                               text=True).splitlines()[1:]).upper()
    if len(sequence) != args.stop:
        raise ValueError("Incomplete chromosome reference")
    chosen = []
    audit = Counter()
    for site, value in counts.items():
        chrom, old, ref, alt = site
        if chrom != "chr1":
            continue
        audit["all_chr1_loci_with_counts"] += 1
        if len(hits[old]) != 1:
            audit["no_unique_genomewide_chain_destination"] += 1
            continue
        dest, pos, strand = next(iter(hits[old]))
        if dest != "chr1" or not 1 <= pos <= args.stop:
            continue
        audit["unique_mapping_inside_regional_panel"] += 1
        if ref not in BASES or alt not in BASES or ref == alt:
            audit["outside_biallelic_snv_scope"] += 1
            continue
        if strand == "-":
            ref, alt = ref.translate(RC), alt.translate(RC)
        if sequence[pos-1] != ref:
            audit["target_reference_disagrees"] += 1
            continue
        if len(value["counts"]) != 1 or len(value["phase"]) != 1 or not value["phase"] <= {"1|0","0|1"}:
            audit["ambiguous_published_phase_or_count"] += 1
            continue
        if (str(pos), ref, alt) not in truth:
            audit["absent_from_independent_heterozygous_benchmark"] += 1
            continue
        ro, ao = next(iter(value["counts"]))
        chosen.append((pos, ref, alt, old, strand, next(iter(value["phase"])), ro, ao))
    chosen.sort()
    if len({p for p, *_ in chosen}) != len(chosen):
        raise ValueError("Multiple retained variants share a destination position")
    faidx = Path(str(args.fasta) + ".fai")
    chr_length = next(int(l.split()[1]) for l in faidx.read_text().splitlines() if l.startswith("chr1\t"))
    with (args.out / "phased.vcf").open("w") as v, (args.out / "sites.bed").open("w") as bed, (args.out / "study.tsv").open("w") as published:
        v.write("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=" + str(chr_length) + ">\n")
        v.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Published GM12878 phased genotype">\n')
        v.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG001\n")
        out = csv.writer(published, delimiter="\t", lineterminator="\n")
        out.writerow(["chrom","hg38_pos","ref","alt","hg19_pos","chain_strand","published_phase","published_ro","published_ao"])
        for pos, ref, alt, old, strand, gt, ro, ao in chosen:
            v.write(f"chr1\t{pos}\t.\t{ref}\t{alt}\t.\tPASS\t.\tGT\t{gt}\n")
            bed.write(f"chr1\t{pos-1}\t{pos}\n")
            out.writerow(("chr1",pos,ref,alt,old,strand,gt,ro,ao))
    audit["retained"] = len(chosen)
    summary.update({"paper": "P139", "study_workbook_sha256": sha(args.workbook), "cohort": "GM12878",
                    "window": region, "selection": dict(audit), "public_benchmark_het_SNPs_in_region": len(truth),
                    "target_vcf_sha256": sha(args.out / "phased.vcf"), "target_bed_sha256": sha(args.out / "sites.bed")})
    (args.out / "P139-PANEL.json").write_text(json.dumps(summary, indent=2, sort_keys=True) + "\n")


if __name__ == "__main__":
    main()
