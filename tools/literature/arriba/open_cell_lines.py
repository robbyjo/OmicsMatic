"""Replay Arriba on the two public DLBCL cell-line libraries shown in P089 Extended Data Fig. 7b."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

from run_human_validation import ANNOTATION, ASSEMBLY, PROFILES, sha


RUNS = {
    "SUDHL6": dict(run="SRR19938568", geo="GSM6285350", pairs=66359172, partner="PVT1",
                   source_md5="6c070c728a8854d732fcd957079a1f0a",
                   source_sha256="7614a03cab8b15b22c48a0b6bbdc786024eda6829f1ab7dd8577704bd47eeba8"),
    "RCK8": dict(run="SRR19938574", geo="GSM6285344", pairs=62974140, partner="CD274",
                 source_md5="33aa3e1684de5c488ba0b708ecff7fda",
                 source_sha256="1fdbcf7c3dbf9d4f1a4a7183c20f3412ef8317f3231320eb299d7e663c917d24")
}
STAR_OPTIONS = [
    "--genomeLoad", "NoSharedMemory", "--outSAMtype", "BAM", "Unsorted",
    "--outSAMunmapped", "Within", "--outBAMcompression", "1", "--outFilterMultimapNmax", "50",
    "--peOverlapNbasesMin", "10", "--alignSplicedMateMapLminOverLmate", "0.5",
    "--alignSJstitchMismatchNmax", "5", "-1", "5", "5", "--chimSegmentMin", "10",
    "--chimOutType", "WithinBAM", "HardClip", "--chimJunctionOverhangMin", "10",
    "--chimScoreDropMax", "30", "--chimScoreJunctionNonGTAG", "0", "--chimScoreSeparation", "1",
    # STAR 2.7.3a allows nonzero chimeric multimap counts only for junction-table output.
    # Its original within-BAM detector supplies the hard-clipped alignments required by Arriba.
    "--chimSegmentReadGapMax", "3", "--chimMultimapNmax", "0"
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def execute(command, log, cwd):
    argv = list(map(str, command))
    print(json.dumps(argv), flush=True)
    with log.open("xb") as f:
        subprocess.run(argv, stdout=f, stderr=subprocess.STDOUT, cwd=cwd, check=True)
    return argv


def read_calls(path, partner):
    candidates = []
    classes = {}
    csv.field_size_limit(1 << 30)
    pattern = re.compile(r"(?<![A-Za-z0-9_])(?:" + partner + r"|ZCCHC7)(?![A-Za-z0-9_])")
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        require(reader.fieldnames and reader.fieldnames[0] == "#gene1", "Unexpected Arriba table")
        for index, row in enumerate(reader, 1):
            confidence = row["confidence"]
            classes[confidence] = classes.get(confidence, 0) + 1
            genes = (row["#gene1"], row["gene2"])
            named = [set(pattern.findall(gene)) for gene in genes]
            if (partner in named[0] and "ZCCHC7" in named[1]) or ("ZCCHC7" in named[0] and partner in named[1]):
                keys = ("#gene1", "gene2", "strand1(gene/fusion)", "strand2(gene/fusion)",
                        "breakpoint1", "breakpoint2", "site1", "site2", "type", "split_reads1",
                        "split_reads2", "discordant_mates", "coverage1", "coverage2", "confidence",
                        "reading_frame", "tags", "retained_protein_domains", "filters", "transcript_id1", "transcript_id2")
                entry = {k: row[k] for k in keys if k in row}
                entry["row_1based_excluding_header"] = index
                for name in ("fusion_transcript", "peptide_sequence"):
                    val = row.get(name)
                    if val and val != ".":
                        entry[name + "_sha256"] = hashlib.sha256(val.encode()).hexdigest()
                        entry[name + "_characters"] = len(val)
                candidates.append(entry)
    return dict(rows=sum(classes.values()), confidence=classes, reported_partner_pair_rows=candidates)


def run(args):
    root = args.work.resolve()
    ref = args.references.resolve()
    cell = RUNS[args.cell]
    run_id = cell["run"]
    prefix = args.runtime_prefix.expanduser().resolve()
    star_version, star_sha, caller_sha = PROFILES["2.3.0"]
    star = prefix / "star" / star_version / "bin/STAR"
    caller = prefix / "arriba/2.3.0/bin/arriba"
    require(sha(star) == star_sha and sha(caller) == caller_sha, "Unexpected STAR or Arriba executable")
    fasta, gtf = ref / ASSEMBLY, ref / ANNOTATION
    db = ref / "2.3.0"
    known = db / "known_fusions_hg19_hs37d5_GRCh37_v2.3.0.tsv.gz"
    blacklist = db / "blacklist_hg19_hs37d5_GRCh37_v2.3.0.tsv.gz"
    domains = db / "protein_domains_hg19_hs37d5_GRCh37_v2.3.0.gff3"
    cell_dir = root / args.cell
    cell_dir.mkdir(exist_ok=True)
    aligned = cell_dir / "aligned"
    bam = aligned / "Aligned.out.bam"
    direct = cell_dir / "upstream"
    packaged = cell_dir / "packaged"
    if args.phase == "align":
        left, right = [root / (run_id + "-fastq") / (run_id + "_" + str(i) + ".fastq") for i in (1, 2)]
        require(all(p.is_file() for p in (left, right)), "Restore the SRA and export both mates using fasterq-dump 3.2.1 --split-files")
        index = ref / "index-STAR-2.7.3a"
        require((index / "SAindex").is_file(), "Build or restore the complete STAR 2.7.3a GRCh37 index")
        aligned.mkdir()
        execute([star, "--runThreadN", str(args.threads), "--genomeDir", index, "--readFilesIn", left, right,
                 "--outFileNamePrefix", str(aligned) + "/", *STAR_OPTIONS], cell_dir / "align.log", cell_dir)
        stats = (aligned / "Log.final.out").read_text(encoding="utf-8")
        match = re.search(r"Number of input reads\s*\|\s*(\d+)", stats)
        require(match and int(match[1]) == cell["pairs"], "STAR did not consume the complete library")
    elif args.phase == "call":
        direct.mkdir()
        original_command = [caller, "-x", bam, "-a", fasta, "-g", gtf, "-b", blacklist, "-k", known, "-t", known,
                            "-p", domains, "-o", direct / "fusions.tsv", "-O", direct / "fusions.discarded.tsv"]
        packaged_command = ["java", "-XX:ActiveProcessorCount=4", "-jar", args.jar.resolve(), "arriba-call",
                            "--version", "2.3.0", "--executable", caller, "--bam", bam, "--assembly", fasta,
                            "--gtf", gtf, "--blacklist", blacklist, "--known-fusions", known, "--tags", known,
                            "--protein-domains", domains, "--out", packaged]
        with ThreadPoolExecutor(max_workers=2) as pool:
            original_run = pool.submit(execute, original_command, cell_dir / "direct.log", cell_dir)
            packaged_run = pool.submit(execute, packaged_command, cell_dir / "packaged.log", cell_dir)
            original_run.result()
            packaged_run.result()
    else:
        dest = cell_dir / "comparison.json"
        require(not dest.exists(), "Choose a fresh study comparison output")
        manifest = (packaged / "manifest.yaml").read_text(encoding="utf-8")
        tables = {}
        for name in ("fusions.tsv", "fusions.discarded.tsv"):
            original = direct / name
            cli = packaged / "results" / name
            h = sha(original)
            require(original.stat().st_size == cli.stat().st_size and h == sha(cli) and h in manifest,
                    "Direct, packaged or recorded file differs: " + name)
            tables[name] = dict(bytes=original.stat().st_size, sha256=h, **read_calls(original, cell["partner"]))
        bam_sha = sha(bam)
        require(bam_sha in manifest, "Alignment digest differs from the recorded input")
        report = dict(cell_line=args.cell, source=cell, paper_version="2.3.0", star_version=star_version,
                      index_annotation="Ensembl GRCh37.87", star_options=STAR_OPTIONS, processed_pairs=cell["pairs"],
                      qualified_runtime_sha256=dict(star=star_sha, arriba=caller_sha), package_sha256=sha(args.jar),
                      bam_bytes=bam.stat().st_size, bam_sha256=bam_sha, manifest_sha256=sha(packaged / "manifest.yaml"),
                      tables=tables, star_statistics=(aligned / "Log.final.out").read_text().splitlines())
        dest.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", choices=["align", "call", "compare"], required=True)
    parser.add_argument("--cell", choices=RUNS, required=True)
    parser.add_argument("--work", type=Path, required=True)
    parser.add_argument("--references", type=Path, required=True)
    parser.add_argument("--runtime-prefix", type=Path, default=Path("~/.local/opt/omicsmatic"))
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--threads", type=int, default=12)
    run(parser.parse_args())
