"""Replay the CK397 human AML RNA junction (P082 supplementary figure 3c).

The study specifies two-pass STAR 2.5.3a, GRCh38, separate chimeric SAM
and Arriba 1.2.0. Model unspecified filters with the Arriba v1.2.0 example
and the human GRCh38 Ensembl 93 reference pair offered by that release.
Input FASTQs are the complete split-files export from ERR13632337.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

ACCESSION = "ERR13632337"
EXPECTED = ("3:128618384", "3:169477794")
REPORTS = ("fusions.tsv", "fusions.discarded.tsv")
SOURCE = "https://doi.org/10.1038/s41588-024-01999-x"


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def execute(cmd, log):
    args = list(map(str, cmd))
    with log.open("x", encoding="utf-8") as stream:
        subprocess.run(args, stdout=stream, stderr=subprocess.STDOUT, check=True)
    return args


def inspect_table(path, expected_arms):
    selected = []
    nearby = []
    count = 0
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"#gene1", "gene2", "breakpoint1", "breakpoint2", "site1", "site2", "confidence",
                    "direction1", "direction2", "split_reads1", "split_reads2", "discordant_mates", "filters"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError("Unexpected original Arriba 1.2.0 schema")
        for row in reader:
            count += 1
            coords = tuple(row[k].removeprefix("chr") for k in ("breakpoint1", "breakpoint2"))
            # Coordinates are one-based in the study figure and in Arriba's output.
            same_order = coords == EXPECTED
            if same_order or coords[::-1] == EXPECTED:
                detail = {k: row[k] for k in sorted(required)}
                detail["same_partner_order_as_figure"] = same_order
                parts = row["fusion_transcript"].upper().split("|")
                # Arriba uses underscores to display splice junctions. Preserve
                # mismatches, unknown bases and all non-templated insertions.
                left = parts[0].replace("_", "")
                right = parts[-1].replace("_", "")
                detail["caller_5prime_figure_arm_matches"] = len(parts) >= 2 and left.endswith(expected_arms[0])
                detail["caller_3prime_figure_arm_matches"] = len(parts) >= 2 and right.startswith(expected_arms[1])
                detail["inserted_sequence_length"] = sum(map(len, parts[1:-1]))
                selected.append(detail)
            else:
                for order in (coords, coords[::-1]):
                    if not all(p.startswith("3:") for p in order):
                        continue
                    offsets = [int(p.split(":")[1])-int(e.split(":")[1]) for p,e in zip(order,EXPECTED)]
                    if max(map(abs,offsets)) <= 100:
                        nearby.append(dict(breakpoints=list(coords), offsets_from_plotted_positions=offsets,
                                           confidence=row["confidence"]))
    return {"rows": count, "sha256": sha(path), "exact_coordinate_pair_matches": selected,
            "other_calls_within_100bp_of_both_ends": nearby}


def run(args):
    if args.out.exists():
        raise ValueError("Choose a fresh output directory for the complete paired analysis")
    args.out.mkdir(parents=True)
    aligned = args.out / "aligned"
    direct = args.out / "original"
    package = args.out / "packaged"
    for dest in (aligned, direct):
        dest.mkdir()
    if subprocess.check_output([args.star, "--version"], text=True).strip() != "STAR_2.5.3a":
        raise ValueError("Expected STAR_2.5.3a")
    version = subprocess.run([args.arriba, "-h"], capture_output=True, text=True, check=True)
    if not re.search(r"(?m)^Version:\s*1\.2\.0\s*$", version.stdout + version.stderr):
        raise ValueError("Expected original Arriba 1.2.0")
    fasta, gtf = args.reference / "GRCh38.fa", args.reference / "Ensembl93.gtf"
    blacklist = args.reference / "blacklist_hg38_GRCh38_2018-11-04.tsv.gz"
    index = args.reference / "star-2.5.3a"
    mates = [args.reads / (ACCESSION + "_" + str(m) + ".fastq") for m in (1, 2)]
    commands = {}
    commands["star"] = execute([args.star, "--runThreadN", args.threads, "--genomeDir", index,
        "--readFilesIn", *mates, "--twopassMode", "Basic", "--outFileNamePrefix", str(aligned) + "/",
        "--outSAMtype", "BAM", "Unsorted", "--outSAMunmapped", "Within", "--outBAMcompression", "2",
        "--outFilterMultimapNmax", "1", "--outFilterMismatchNmax", "3",
        "--chimSegmentMin", "10", "--chimOutType", "SeparateSAMold", "--chimJunctionOverhangMin", "10",
        "--chimScoreMin", "1", "--chimScoreDropMax", "30", "--chimScoreJunctionNonGTAG", "0",
        "--chimScoreSeparation", "1", "--alignSJstitchMismatchNmax", "5", "-1", "5", "5",
        "--chimSegmentReadGapMax", "3"], args.out / "STAR.log")
    bam, chimeric = aligned / "Aligned.out.bam", aligned / "Chimeric.out.sam"
    stats = {k.strip():v.strip() for line in (aligned / "Log.final.out").read_text().splitlines()
             if "|" in line for k,v in [line.split("|", 1)]}
    if int(stats["Number of input reads"]) != 54739358:
        raise ValueError("STAR input pairs differ from the deposited CK397 read count")
    commands["original"] = execute([args.arriba, "-x", bam, "-c", chimeric, "-a", fasta, "-g", gtf,
        "-b", blacklist, "-T", "-P", "-o", direct / REPORTS[0], "-O", direct / REPORTS[1]], args.out / "original.log")
    commands["packaged"] = execute([args.java, "-jar", args.jar, "arriba-call", "--version", "1.2.0",
        "--executable", args.arriba, "--bam", bam, "--chimeric", chimeric, "--assembly", fasta,
        "--gtf", gtf, "--blacklist", blacklist, "--fusion-transcript", "--peptide-sequence", "--out", package], args.out / "packaged.log")
    figure_path = args.figure
    figure = json.loads(figure_path.read_bytes())
    source_arms = figure["P082"]["junction_5to3"]
    expected_arms = [arm["plotted_arm"] for arm in source_arms]
    if any(hashlib.sha256(s.encode("ascii")).hexdigest() != arm["oriented_arm_sha256"]
           for s,arm in zip(expected_arms,source_arms)):
        raise ValueError("Study figure evidence changed")
    results = {}
    for name in REPORTS:
        a = inspect_table(direct / name, expected_arms)
        b = inspect_table(package / "results" / name, expected_arms)
        if a != b:
            raise ValueError("Direct and packaged reports differ for " + name)
        results[name] = a
    passed, discarded = (bool(results[n]["exact_coordinate_pair_matches"]) for n in REPORTS)
    comparison = ("same coordinate pair among passing calls" if passed else "same coordinate pair only among discarded calls"
                  if discarded else "coordinate pair absent from both reports under the selected settings")
    receipt = dict(paper="P082", sample="CK397", accession=ACCESSION, publication=SOURCE,
        comparison_scope="One sample and the two GRCh38 positions drawn in Supplementary Fig. 3c",
        study_reference="GRCh38", selected_annotation="Ensembl 93; exact author annotation unspecified",
        parameters="Study-reported versions, two-pass and SeparateSAMold with sensitivity filters from the 1.2.0 example",
        expected_junction=list(EXPECTED), figure_receipt_sha256=sha(figure_path),
        comparison=comparison, alignment_statistics=stats,
        sra_sha256=sha(args.reads / (ACCESSION + ".sra")), input_sha256={p.name:sha(p) for p in mates},
        reference_sha256={p.name:sha(p) for p in (fasta,gtf,blacklist,index/"genomeParameters.txt")},
        binaries_sha256={str(p.name):sha(p) for p in (args.jar,args.arriba,args.star)},
        original_and_packaged_byte_equal=True, results=results, commands=commands)
    (args.out / "CK397.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("reference", "reads", "jar", "star", "arriba", "out"):
        p.add_argument("--" + name, type=lambda s:Path(s).resolve(), required=True)
    p.add_argument("--figure", type=Path, default=Path("PUBLISHED-FIGURES.json"))
    p.add_argument("--java", default="java")
    p.add_argument("--threads", type=int, default=8)
    run(p.parse_args())
