"""Check split-read endpoints independently in the full public cell-line STAR alignment."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

from open_cell_lines import RUNS, require
from run_human_validation import ASSEMBLY, ANNOTATION

CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")


def regions(gtf, partner):
    symbols = {partner, "ZCCHC7"}
    genes = {}
    with gtf.open(encoding="utf-8") as annotation:
        for line in annotation:
            if line.startswith("#"):
                continue
            fields = line.split("\t")
            if fields[2] != "gene":
                continue
            match = re.search(r'(?:^|; )gene_name "([^"]+)";', fields[8])
            if match and match[1] in symbols:
                require(match[1] not in genes, "Multiple gene loci: " + match[1])
                genes[match[1]] = dict(chrom=fields[0], first=int(fields[3]), last=int(fields[4]),
                                       strand=fields[6])
    require(genes.keys() == symbols, "Reference lacks one of the paper's gene symbols")
    return genes


def downstream(gene, position):
    return position - gene["last"] if gene["strand"] == "+" else gene["first"] - position


def inside(chrom, position, symbol, genes, partner):
    gene = genes[symbol]
    if chrom.removeprefix("chr") != gene["chrom"].removeprefix("chr"):
        return False
    return (gene["first"] <= position <= gene["last"] or
            (partner == "CD274" and symbol == "ZCCHC7" and 0 < downstream(gene, position) <= 50000))


def endpoints(chrom, start, cigar):
    ops = CIGAR.findall(cigar)
    if not ops:
        return []
    out = []
    if ops[0][1] in "SH":
        out.append((chrom, start))
    if ops[-1][1] in "SH":
        length = sum(int(n) for n, op in ops if op in "MDN=X")
        out.append((chrom, start + length - 1))
    return out


def regional_pairs(first, second, genes, partner):
    for group1, group2 in ((first, second), (second, first)):
        for a in group1:
            if inside(*a, partner, genes, partner):
                for b in group2:
                    if inside(*b, "ZCCHC7", genes, partner):
                        yield a[1], b[1]


def split_reads(bam, genes, partner):
    support = defaultdict(set)
    sa_alignments = 0
    chromosomes = {g["chrom"] for g in genes.values()}
    record = ["samtools", "view", "-@", "4", "-d", "SA", str(bam)]
    with subprocess.Popen(record, stdout=subprocess.PIPE) as p:
        for raw in p.stdout:
            fields = raw.rstrip(b"\n").split(b"\t")
            sa_alignments += 1
            chrom = fields[2].decode()
            if chrom not in chromosomes:
                continue
            first = endpoints(chrom, int(fields[3]), fields[5].decode())
            if not any(inside(*bp, sym, genes, partner) for bp in first for sym in genes):
                continue
            sa = next(x[5:] for x in fields[11:] if x.startswith(b"SA:Z:"))
            for group in sa.rstrip(b";").decode().split(";"):
                ch, pos, strand, cigar, mq, nm = group.split(",")
                for pair in regional_pairs(first, endpoints(ch, int(pos), cigar), genes, partner):
                    support[pair].add(fields[0])
        require(p.wait() == 0, "samtools failed during the complete BAM scan")
    return sa_alignments, support


def genome_context(fasta, chrom, position):
    output = subprocess.check_output(["samtools", "faidx", str(fasta), f"{chrom}:{position-10}-{position+10}"])
    bases = b"".join(output.splitlines()[1:]).decode().upper()
    require(len(bases) == 21, "Unexpected reference window")
    return dict(reference_base=bases[10], reference_window_21bp_plus=bases)


def transcript_features(gtf, wanted):
    transcripts = {}
    with gtf.open(encoding="utf-8") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            row = line.split("\t")
            if row[2] not in ("exon", "CDS"):
                continue
            gene = re.search(r'gene_name "([^"]+)";', row[8])
            if not gene or gene[1] not in wanted:
                continue
            tid = re.search(r'transcript_id "([^"]+)";', row[8])[1]
            obj = transcripts.setdefault(tid, dict(gene=gene[1], strand=row[6], exons=[], cds=[]))
            span = (int(row[3]), int(row[4]))
            if row[2] == "CDS":
                obj["cds"].append(span)
            else:
                n = int(re.search(r'exon_number "?([0-9]+)"?;', row[8])[1])
                obj["exons"].append((n, *span))
    return transcripts


def locate(transcript, bp):
    exons = sorted(transcript["exons"])
    for n, first, last in exons:
        if first <= bp <= last:
            out = dict(feature="exon", number=n, reference_exon_edge=bp in (first, last))
            cds = transcript["cds"]
            if cds:
                low, high = min(a for a, b in cds), max(b for a, b in cds)
                if bp < low or bp > high:
                    out["utr"] = "3prime" if (bp > high) == (transcript["strand"] == "+") else "5prime"
            return out
    for (n, a1, a2), (_, b1, b2) in zip(exons, exons[1:]):
        if (a2 < bp < b1) or (b2 < bp < a1):
            return dict(feature="intron", number=n)
    return dict(feature="outside_transcript")


def check(args):
    work = args.work.resolve() / args.cell
    partner = RUNS[args.cell]["partner"]
    ref = args.references.resolve()
    genes = regions(ref / ANNOTATION, partner)
    transcripts = transcript_features(ref / ANNOTATION, genes.keys())
    fasta = ref / ASSEMBLY
    require(Path(str(fasta) + ".fai").is_file(), "Index the reference FASTA using samtools faidx before checking alleles")
    count, support = split_reads(work / "aligned/Aligned.out.bam", genes, partner)
    candidates = []
    csv.field_size_limit(1 << 30)
    for name in ("fusions.tsv", "fusions.discarded.tsv"):
        with (work / "upstream" / name).open(encoding="utf-8", newline="") as stream:
            for i, row in enumerate(csv.DictReader(stream, delimiter="\t"), 1):
                a, b = (term.rsplit(":", 1) for term in (row["breakpoint1"], row["breakpoint2"]))
                for positions in regional_pairs([(a[0], int(a[1]))], [(b[0], int(b[1]))], genes, partner):
                    nearby = set()
                    for (p1, p2), reads in support.items():
                        if abs(positions[0] - p1) <= 2 and abs(positions[1] - p2) <= 2:
                            nearby.update(reads)
                    fields = ("#gene1", "gene2", "breakpoint1", "breakpoint2", "strand1(gene/fusion)",
                              "strand2(gene/fusion)", "site1", "site2", "type", "confidence", "split_reads1",
                              "split_reads2", "discordant_mates", "reading_frame", "retained_protein_domains", "filters")
                    details = {k: row[k] for k in fields if k in row}
                    by_transcript = []
                    for k, breakpoint in enumerate((a, b), 1):
                        named = row.get("transcript_id" + str(k), ".").split(",")
                        by_transcript.append({tid: locate(transcripts[tid.split(".")[0]], int(breakpoint[1]))
                                              for tid in named if tid.split(".")[0] in transcripts})
                    exact_names = support.get(positions, set())
                    candidates.append(dict(table=name, row=i, caller=details, ordered_partner_then_ZCCHC7_positions=positions,
                                           exact_split_template_names=len(exact_names),
                                           exact_split_template_name_sha256=hashlib.sha256(
                                               b"".join(v + b"\n" for v in sorted(exact_names))).hexdigest(),
                                           within_two_bases_split_template_names=len(nearby),
                                           ZCCHC7_bp_beyond_gene_end=max(0, downstream(genes["ZCCHC7"], positions[1])),
                                           annotated_caller_transcripts_at_each_breakpoint=by_transcript,
                                           reference_alleles=[genome_context(fasta, genes[key]["chrom"], pos)
                                                              for key, pos in zip((partner, "ZCCHC7"), positions)]))
    ranked = sorted(support.items(), key=lambda x: (-len(x[1]), x[0]))
    report = dict(cell_line=args.cell, genes=genes, genome="GRCh37", version=subprocess.check_output(
                  ["samtools", "--version-only"], text=True).strip(), SA_tagged_alignment_records_scanned=count,
                  regional_endpoint_pairs=len(support), unique_regional_split_templates=len(set().union(*support.values())),
                  scope="Scanned each SA-tagged main/supplementary BAM record. Uniquely counted template names per pair of soft- or hard-clipped genomic boundaries. Included gene bodies and up to 50 kb downstream of ZCCHC7 in the RCK8 case. The caller additionally considers other evidence and filters.",
                  top_regional_split_endpoints=[dict(positions=k, unique_templates=len(v)) for k, v in ranked[:20]],
                  regional_arriba_candidates=candidates)
    with args.out.open("x", encoding="utf-8") as out:
        json.dump(report, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--cell", choices=RUNS, required=True)
    parser.add_argument("--references", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    check(parser.parse_args())
