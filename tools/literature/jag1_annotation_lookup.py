"""Replay the JAG1 study's AlphaMissense lookup and its Figure 5B group comparison."""
import argparse
import csv
import hashlib
import json
import os
import shutil
import statistics
import subprocess
import sys
import urllib.parse
import urllib.request
import zipfile
from collections import Counter
from io import BytesIO, StringIO
from pathlib import Path

import openpyxl

from missense_predictors_lookup import KEY, download, require, run_lookup, write_tsv


WORKBOOK = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11339624.1/mmc2.xlsx"
WORKBOOK_SHA = "e50bd5b08533b6004344e371bc3182eab72e8d2d4a7946d1e00a440ec28f2977"
EXPORT = "https://alphamissense.hegelab.org/download_api"
EXPORT_SHA = "4587ad60c2cc6a75746ea3940433d46ee6aa91c9faed97925cdfc6d92f1ee842"
SCORE_SHA = "4330fc332722821a7a556a65ae2f03a1859a5a177a2303ee3a3c2c7407a3cd01"
EXPORT_PARAMETERS = dict(uniprot_id="P78504", hi_cutoff="None", lo_cutoff="None", pathocheckb="None")
REGION = ("https://rest.ensembl.org/sequence/region/human/20:10651694..10673527:1"
          "?content-type=text/plain;coord_system_version=GRCh38")
REGION_SHA = "cba335d54b443792a07158d739872ab2b101b0be68bea072a43a661df7be56e6"
FIELDS = ("protein", "substitution", "alphamissense", "prediction_class", "expression_category")
LICENSE = ("JAG1 study DOI 10.1016/j.ajhg.2024.06.011, CC BY-NC-ND 4.0; "
           "AlphaMissense predictions, Cheng et al. DOI 10.1126/science.adg7492, CC BY 4.0, via Hege Lab")
R_TEST = """
d <- read.delim(commandArgs(trailingOnly=TRUE)[1], stringsAsFactors=FALSE)
x <- d$annotation.alphamissense[d$status == "annotated"]
y <- d$annotation.alphamissense[d$status == "annotated" & d$annotation.expression_category %in% c(-2, -1)]
for (pool in c(TRUE,FALSE)) {
    res <- t.test(y, x, alternative="two.sided", var.equal=pool)
    cat(if (pool) "pooled" else "welch", sprintf("%.17g", c(res$statistic, res$parameter, res$p.value)), "\\n")
}
"""


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def fetch_score_projection(path):
    request = urllib.request.Request(EXPORT, data=urllib.parse.urlencode(EXPORT_PARAMETERS).encode(),
                                     headers={"User-Agent": "OmicsMatic-public-study-validation"})
    with urllib.request.urlopen(request, timeout=60) as response:
        with zipfile.ZipFile(BytesIO(response.read())) as archive:
            data = archive.read("AlphaMissense-Search-P78504.tsv")
    require(sha(data) == EXPORT_SHA, "Hege Lab export changed. Check the archived reference before comparing versions.")
    scores = {}
    for row in csv.DictReader(StringIO(data.decode()), delimiter="\t"):
        key = (row["a.a.1"], int(row["position"]), row["a.a.2"])
        require(key not in scores and row["# Uniprot ACC"] == "P78504" and row["Gene name"] == "JAG1",
                "Duplicate substitution or unexpected protein in the source.")
        scores[key] = (row["pathogenicity score"], row["pathogenicity class"])
    require(len(scores) == 23123, "Unexpected number of JAG1 substitutions.")
    write_tsv(path, ("ref_aa", "position", "alt_aa", "pathogenicity_score", "pathogenicity_class"),
              ((*key, *value) for key, value in sorted(scores.items())))


def input_sources(directory, restore):
    if not restore:
        directory.mkdir()
        (directory / "JAG1-Table-S2.xlsx").write_bytes(download(WORKBOOK))
        fetch_score_projection(directory / "P78504-AlphaMissense.tsv")
        (directory / "JAG1-GRCh38-sequence.txt").write_bytes(download(REGION).strip())
    sources = {}
    for name, digest in (("JAG1-Table-S2.xlsx", WORKBOOK_SHA), ("P78504-AlphaMissense.tsv", SCORE_SHA),
                         ("JAG1-GRCh38-sequence.txt", REGION_SHA)):
        data = (directory / name).read_bytes()
        require(sha(data) == digest, f"Source checksum changed for {name}. Verify the archived generation.")
        sources[name] = data
    return sources


def read_study(blob):
    book = openpyxl.load_workbook(BytesIO(blob), read_only=True, data_only=True)
    try:
        cells = iter(book["Membrane Expression Scores"].values)
        next(cells)
        header = next(cells)
        require(len(header) == len(set(header)), "Duplicate workbook fields.")
        return [dict(zip(header, r)) for r in cells]
    finally:
        book.close()


def check(args):
    work = args.work.resolve()
    work.mkdir(exist_ok=False)
    sources = input_sources(args.restore_dir or work / "sources", args.restore_dir is not None)
    rows = read_study(sources["JAG1-Table-S2.xlsx"])
    score_reader = csv.DictReader(StringIO(sources["P78504-AlphaMissense.tsv"].decode()), delimiter="\t")
    scores = {(r["ref_aa"], int(r["position"]), r["alt_aa"]): (r["pathogenicity_score"], r["pathogenicity_class"])
              for r in score_reader}
    reference = sources["JAG1-GRCh38-sequence.txt"].decode()
    require(sha(reference.encode()) == REGION_SHA and len(reference) == 21834, "GRCh38 sequence changed.")
    counts = Counter()
    seen = set()
    protein_groups = {k: set() for k in ("all", "abnormal")}
    score_groups = {k: [] for k in protein_groups}
    records = []
    absent = None
    for row in rows:
        chrom, pos, ref, alt = (row[k] for k in ("Chr", "pos", "Ref_Allele", "Alt_Allele"))
        key = ("GRCh38", "20", str(pos), ref, alt)
        require(chrom == "chr20" and 10651694 <= pos <= 10673527 and reference[pos-10651694] == ref and
                row["variant"] == f"{chrom}_{pos}_{ref}_{alt}" and key not in seen, "Genomic allele identity differs.")
        seen.add(key)
        if row["Consequence"] == "synonymous":
            if absent is None:
                absent = key
            continue
        require(row["Consequence"] == "missense", "Unrecognized study consequence.")
        aa_ref, aa_alt = row["Amino_acids"].split("/")
        protein_key = (aa_ref, row["AA_Position"], aa_alt)
        score, prediction = scores[protein_key]
        function = row["Function Consequence"]
        require(function in (-2, -1, 0), "Unknown expression category.")
        counts[function] += 1
        records.append((*key, "P78504", f"{aa_ref}{protein_key[1]}{aa_alt}", score, prediction, str(function)))
        groups = ["all", "abnormal"] if function in (-2, -1) else ["all"]
        for group in groups:
            score_groups[group].append(float(score))
            protein_groups[group].add(protein_key)
    require(len(rows) == 2832 and len(records) == 2194 and absent is not None, "Unexpected workbook population.")
    require(counts == {-2: 261, -1: 178, 0: 1755}, "Expression group counts changed.")
    jar = args.jar.resolve(strict=True)
    lookup = run_lookup(work, args.java, jar, "P232-JAG1", sorted(records), FIELDS, absent, Counter(records),
                        release="P232-Table-S2-HegeLab-P78504", license_note=LICENSE)
    output = work / "P232-JAG1-lookup" / "annotations.tsv"
    tests = subprocess.check_output([args.rscript, "--vanilla", "-", str(output)], input=R_TEST,
                                    text=True, env=dict(os.environ, LC_ALL="C"))
    stats = {}
    for line in tests.splitlines():
        name, t, df, p = line.split()
        stats[name] = dict(t=float(t), df=float(df), p=float(p))
    require(set(stats) == {"pooled", "welch"}, "Missing t-test results.")
    annotated = work / "P232-JAG1-rows.tsv"
    result = dict(study="P232", doi="10.1016/j.ajhg.2024.06.011", figure="5B", workbook=WORKBOOK,
                  workbook_sha256=WORKBOOK_SHA, hegelab_export=EXPORT, hegelab_parameters=EXPORT_PARAMETERS,
                  uncompressed_hegelab_tsv_sha256=EXPORT_SHA, archived_alphamissense_tsv_sha256=SCORE_SHA,
                  protein="P78504", source_substitutions=len(scores),
                  assembly="GRCh38", reference_sequence=REGION, reference_sequence_sha256=REGION_SHA,
                  reference_alleles_checked=len(seen), annotated_tsv=annotated.name,
                  annotated_tsv_sha256=sha(annotated.read_bytes()), packaged_jar_sha256=sha(jar.read_bytes()),
                  lookup=lookup, synonymous_alleles=len(seen)-len(records),
                  study_reported=dict(all_missense=2194, abnormal_or_likely_abnormal=435),
                  published_worksheet_expression_categories={"abnormal": counts[-2], "likely_abnormal": counts[-1],
                                                             "normal": counts[0]},
                  groups={k: dict(n=len(vals), unique_protein_substitutions=len(protein_groups[k]),
                                  mean=statistics.mean(vals), median=statistics.median(vals))
                          for k, vals in score_groups.items()},
                  comparison="Abnormal or likely abnormal (Table S2) versus all missense alleles including those same variants, as described for Figure 5B.",
                  two_sided_unpaired_t_tests=stats,
                  limitation="Table S2 yields 439 abnormal or likely abnormal alleles, four more than the reported 435. The plotted four-allele difference is unresolved. The groups overlap. The paper does not specify a variance assumption.")
    (work / "JAG1-LOOKUP.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--java", default="java")
    cli.add_argument("--rscript", default="Rscript")
    cli.add_argument("--jar", required=True, type=Path)
    cli.add_argument("--work", required=True, type=Path)
    cli.add_argument("--restore-dir", type=Path, help="Use the three generation-verified input files offline.")
    args = cli.parse_args()
    for program, option in ((args.java, "--java"), (args.rscript, "--rscript")):
        if not shutil.which(program):
            print(f"SKIPPED: Cannot run {program}. Install it where permitted or set {option} to its executable.",
                  file=sys.stderr)
            sys.exit(3)
    try:
        check(args)
    except (OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f"ERROR: {error}. Check the input files and use a fresh --work directory.", file=sys.stderr)
        sys.exit(2)
