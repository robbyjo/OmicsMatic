"""Build a directly typed, build-matched Omni 2.5 control panel for a public human exome."""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

CANDIDATES = ("NA06984", "NA06985", "NA06986", "NA12878")
CHROMS = tuple("chr" + str(i) for i in range(1, 23))


def digest(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def covered_intervals(bam):
    """Return 1-based closed spans having positive samtools depth at every base."""
    spans = defaultdict(list)
    with subprocess.Popen(["samtools", "depth", str(bam)], stdout=subprocess.PIPE, text=True) as process:
        for line in process.stdout:
            chrom, pos, depth = line.split()
            if chrom not in CHROMS or int(depth) == 0:
                continue
            pos = int(pos)
            ranges = spans[chrom]
            if ranges and ranges[-1][1] + 1 == pos:
                ranges[-1][1] = pos
            else:
                ranges.append([pos, pos])
        if process.wait():
            raise RuntimeError("samtools depth failed")
    return spans


def broad_sites(path, spans, counts):
    starts = {c: [x[0] for x in pairs] for c, pairs in spans.items()}
    sites = defaultdict(dict)
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, pos, marker, ref, alt, _, filt, info = line.split("\t", 7)
            if chrom not in spans or filt != "PASS":
                continue
            pos = int(pos)
            idx = bisect_right(starts[chrom], pos) - 1
            if idx < 0 or pos > spans[chrom][idx][1]:
                continue
            counts["broad_records_on_covered_bases"] += 1
            if len(ref) != 1 or len(alt) != 1 or ref not in "ACGT" or alt not in "ACGT" or ref == alt:
                continue
            if {ref, alt} in ({"A", "T"}, {"C", "G"}):
                continue
            sites[chrom][pos] = None if pos in sites[chrom] else (marker, ref, alt)
    return {c: {p: v for p, v in vals.items() if v} for c, vals in sites.items()}


def grch37_sites(chain, sites):
    """Reverse the hg19-to-hg38 chain at selected bases and retain unique, forward mappings."""
    positions = {c: sorted(vals) for c, vals in sites.items()}
    hits = defaultdict(list)
    with gzip.open(chain, "rt") as handle:
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            if fields[0] == "chain":
                _, _, target, _, tstrand, tpos, _, query, qsize, strand, qpos, _, _ = fields
                if tstrand != "+":
                    raise ValueError("Unexpected chain target strand")
                tpos, qpos, qsize = int(tpos), int(qpos), int(qsize)
                continue
            size = int(fields[0])
            lo = qpos if strand == "+" else qsize - qpos - size
            coords = positions.get(query, ())
            for pos in coords[bisect_right(coords, lo):bisect_right(coords, lo + size)]:
                old = tpos + (pos - lo if strand == "+" else lo + size - pos + 1)
                hits[query, pos].append((target, old, strand))
            if len(fields) == 3:
                tpos += size + int(fields[1])
                qpos += size + int(fields[2])
    old_to_new = defaultdict(list)
    for (chrom, pos), choices in hits.items():
        if len(choices) == 1:
            target, old, strand = choices[0]
            if target == chrom and strand == "+":
                old_to_new[chrom.removeprefix("chr"), old].append((chrom, pos, *sites[chrom][pos]))
    return {k: v[0] for k, v in old_to_new.items() if len(v) == 1}


def measured_panel(stage, mapped, counts):
    samples = (stage / "omni-samples.panel").read_text().splitlines()[1:]
    panel = {s: pop for s, pop, phase in (line.split("\t") for line in samples) if phase == "1"}
    if any(panel.get(s) != "CEU" for s in CANDIDATES):
        raise ValueError("Candidate metadata mismatch")
    reference = sorted(s for s, pop in panel.items() if pop == "GBR")
    if len(reference) < 80:
        raise ValueError("Incomplete independent frequency panel")
    regions = stage / "mapped-regions.tsv"
    regions.write_text("".join(f"{c}\t{pos}\t{pos}\n" for c, pos in sorted(mapped, key=lambda k: (int(k[0]), k[1]))))
    order = list(CANDIDATES) + reference
    query = ["bcftools", "query", "-R", str(regions), "-s", ",".join(order),
             "-f", "%CHROM\t%POS\t%ID\t%REF\t%ALT\t%FILTER[\t%SAMPLE=%GT]\n", str(stage / "omni37.vcf.gz")]
    calls = defaultdict(list)
    allowed = {"0/0": 0, "0/1": 1, "1/0": 1, "1/1": 2}
    with subprocess.Popen(query, stdout=subprocess.PIPE, text=True) as process:
        for line in process.stdout:
            chrom, pos, marker, ref, alt, filt, *gts = line.rstrip("\n").split("\t")
            loc = (chrom, int(pos))
            if loc not in mapped:
                continue
            current, newpos, name, r38, a38 = mapped[loc]
            counts["grch37_chip_rows_at_mapped_sites"] += 1
            if [marker, ref, alt, filt] != [name, r38, a38, "PASS"] or marker == ".":
                continue
            named = [field.split("=", 1) for field in gts]
            if [sample for sample, gt in named] != order:
                raise ValueError("Unexpected donor columns in the measured genotype stream")
            gts = [gt.replace("|", "/") for sample, gt in named]
            if not all(g in allowed for g in gts[:len(CANDIDATES)]):
                continue
            ref_calls = [allowed[g] for g in gts[len(CANDIDATES):] if g in allowed]
            ac, an = sum(ref_calls), 2 * len(ref_calls)
            if an < 1.8 * len(reference) or not 0.05 <= ac / an <= 0.95:
                continue
            calls[current, newpos].append((marker, ref, alt, ac, an, gts[:len(CANDIDATES)]))
        if process.wait():
            raise RuntimeError("bcftools query failed")
    return reference, {key: vals[0] for key, vals in calls.items() if len(vals) == 1}


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--stage", required=True, type=Path)
    args.add_argument("--bam", required=True, type=Path)
    opt = args.parse_args()
    counts = Counter()
    spans = covered_intervals(opt.bam)
    counts["covered_autosomal_bases"] = sum(b-a+1 for pairs in spans.values() for a,b in pairs)
    sites = broad_sites(opt.stage / "hg38-omni-sites.vcf.gz", spans, counts)
    counts["unique_nonpalindromic_candidate_sites"] = sum(map(len, sites.values()))
    mapped = grch37_sites(opt.stage / "hg19ToHg38.over.chain.gz", sites)
    counts["unique_same_chromosome_forward_chain_matches"] = len(mapped)
    reference, calls = measured_panel(opt.stage, mapped, counts)
    if len(calls) < 100 or {c for c, _ in calls} != set(spans):
        raise ValueError("Fewer than 100 calls or a covered autosome lacks matched chip observations")
    output = opt.stage / "NA12878-omni-exome.vcf"
    with output.open("w") as handle:
        handle.write('##fileformat=VCFv4.2\n##reference=GRCh38\n')
        for name, desc in [("GBR_AC", "ALT count in called independent GBR array genotypes"), ("GBR_AN", "Total called GBR alleles")]:
            handle.write(f'##INFO=<ID={name},Number=1,Type=Integer,Description="{desc}">\n')
        handle.write('##INFO=<ID=AF,Number=A,Type=Float,Description="ALT frequency in independent phase 3 GBR array calls">\n')
        handle.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Observed Omni 2.5 array genotype">\n')
        handle.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(CANDIDATES) + "\n")
        for (chrom, pos), (marker, ref, alt, ac, an, gts) in sorted(calls.items(), key=lambda item: (CHROMS.index(item[0][0]), item[0][1])):
            handle.write(f"{chrom}\t{pos}\t{marker}\t{ref}\t{alt}\t.\tPASS\tAF={ac/an:.12g};GBR_AC={ac};GBR_AN={an}\tGT\t" + "\t".join(gts) + "\n")
    counts["panel_sites"] = len(calls)
    receipt = dict(counts=counts, autosomes_without_input_coverage=[c for c in CHROMS if c not in spans], reference_panel="IGSR phase 3 GBR directly typed Omni samples", reference_donors=len(reference),
                   candidate_donors=len(CANDIDATES), chromosome_counts=dict(sorted(Counter(c for c,p in calls).items())),
                   source_bam_sha256=digest(opt.bam), control_vcf_sha256=digest(output),
                   chip_sources=json.loads((opt.stage / "sources.json").read_text()))
    (opt.stage / "panel-receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print(json.dumps(counts))


if __name__ == "__main__":
    main()
