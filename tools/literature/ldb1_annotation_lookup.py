"""Verify the P196 LDB1 Table S4 single-nucleotide score lookup with the packaged Java CLI."""
import argparse
import hashlib
import json
import re
import subprocess
import time
import zipfile
from collections import Counter
from io import BytesIO
from pathlib import Path
from urllib.parse import urlencode

import openpyxl

from missense_predictors_lookup import RETAINED_JAR, RETAINED_SOURCE, download, require, run_lookup


SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13504347.1/mmc2.xlsx"
WORKBOOK_SHA = "06b6e4cb1b32d3db5d3ab4746144790c78099eb788f8036de2a7084b8eda707b"
LICENSE = "CC BY 4.0 (original study publication, doi:10.1016/j.ajhg.2026.05.012)"
ACCESSIONS = {"NC_000010.10": ("GRCh37", "GRCh37.p13"), "NC_000010.11": ("GRCh38", "GRCh38.p14")}
FIELDS = ("refseq_accession", "revel", "alphamissense")
# Transcribed separately from the original score cells. Retain the source's trailing zeros.
SCORED = {
    "NC_000010.10:g.103870450G>A": ("0.68", "0.999"),
    "NC_000010.10:g.103869784C>T": ("0.53", "0.590"),
    "NC_000010.10:g.103869749G>A": ("0.74", "0.996"),
    "NC_000010.11:g.102108254T>G": ("0.77", "0.990"),
}
ABSENT = {"GRCh37": ("GRCh37", "10", "103870450", "G", "C"),
          "GRCh38": ("GRCh38", "10", "102108254", "T", "A")}
HGVS_SNV = re.compile(r"(NC_000010\.\d+):g\.(\d+)([ACGT])>([ACGT])")


def digest(blob):
    return hashlib.sha256(blob).hexdigest()


def extract():
    blob = download(SOURCE)
    require(digest(blob) == WORKBOOK_SHA, "Original supplement checksum differs")
    with BytesIO(blob) as contents:
        book = openpyxl.load_workbook(contents, read_only=True, data_only=True)
        sheet = book["S4_Predictions"]
        # Only retain the genomic position and two prediction rows from the worksheet.
        source = {n: row for n, row in enumerate(sheet.values, 1) if n in (4, 18, 21)}
        book.close()
    require([source[n][0] for n in (4, 18, 21)] ==
            ["genomic position (GRCh37)", "REVEL", "AlphaMissense"], "Table S4 headers differ")
    require(len({len(row) for row in source.values()}) == 1, "Source row lengths differ")
    rows = []
    score_pairs = {}
    counts = Counter()
    for coordinate, revel, alphamissense in zip(source[4][1:], source[18][1:], source[21][1:]):
        if coordinate is None:
            require(revel is None and alphamissense is None, "Scores present without a genomic position")
            continue
        counts["variant_columns"] += 1
        both_blank = revel is None and alphamissense is None
        counts["both_scores_blank"] += int(both_blank)
        compact = coordinate.replace(",", "").strip()
        match = HGVS_SNV.fullmatch(compact)
        if not match:
            require(both_blank, "A score-bearing variant was excluded from the SNV comparison")
            counts["non_snv_unscored_columns"] += 1
            continue
        accession, pos, ref, alt = match.groups()
        build, _ = ACCESSIONS[accession]
        if not both_blank:
            require(isinstance(revel, str) and isinstance(alphamissense, str), "Unexpected source score type")
            score_pairs[compact] = (revel, alphamissense)
        else:
            counts["unscored_snv_columns"] += 1
        rows.append((build, "10", pos, ref, alt, accession, revel, alphamissense))
    require(score_pairs == SCORED, "Source score coordinates or cell text differ")
    require(counts == dict(variant_columns=18, both_scores_blank=14, non_snv_unscored_columns=9,
                           unscored_snv_columns=5) and len(rows) == 9, "S4 allele accounting differs")
    require(len({row[:5] for row in rows}) == len(rows), "Simple SNV coordinates repeat")
    return rows, counts, len(blob)


def check_reference(work, accession, rows):
    build, assembly = ACCESSIONS[accession]
    positions = [int(row[2]) for row in rows]
    first, last = min(positions), max(positions)
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?" + urlencode(
        dict(db="nuccore", id=accession, rettype="fasta", retmode="text", seq_start=first,
             seq_stop=last, strand=1))
    raw = download(url)
    header, *lines = raw.decode("ascii").splitlines()
    require(header == f">{accession}:{first}-{last} Homo sapiens chromosome 10, {assembly} Primary Assembly",
            "RefSeq assembly, accession or sequence extent differs")
    sequence = "".join(lines)
    require(len(sequence) == last - first + 1 and set(sequence) <= set("ACGT"), "Reference length or bases differ")
    require(all(row[3] == sequence[int(row[2]) - first] for row in rows), "A workbook REF allele differs")
    name = f"{accession}_{first}-{last}.fasta"
    (work / name).write_bytes(raw)
    return dict(build=build, accession=accession, url=url, fasta_header=header, bases=len(sequence),
                verified_ref_alleles=len(rows), file=name, bytes=len(raw), sha256=digest(raw))


def reject_cross_build(work, java, jar):
    check = subprocess.run([java, "-jar", str(jar), "variant-annotate", "--input",
                            str(work / "P196-GRCh38-queries.tsv"), "--database", str(work / "P196-GRCh37-database"),
                            "--genome-build", "GRCh38", "--out", str(work / "wrong-build")],
                           cwd=work, capture_output=True, text=True)
    reason = "Database genome build mismatch"
    require(check.returncode != 0 and reason in check.stdout + check.stderr and
            not (work / "wrong-build" / "annotations.tsv").exists(), "Mismatched database was not rejected as expected")
    return dict(query_build="GRCh38", database_build="GRCh37", exit_code=check.returncode, reason=reason)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path, help="Fresh scratch directory")
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    work = args.work.resolve()
    work.mkdir(exist_ok=False)
    rows, counts, byte_count = extract()
    with zipfile.ZipFile(jar) as package:
        class_sha = digest(package.read("org/jlinalg/cli/VariantFollowupCli.class"))
    runtime = dict(jar_sha256=digest(jar.read_bytes()), lookup_class_sha256=class_sha)
    if runtime["jar_sha256"] == RETAINED_JAR:
        runtime.update(version="0.4.1", recorded_source_commit=RETAINED_SOURCE,
                       build_record="docs/literature/glimpse-workflow-validation/QUALIFICATION.json")
    result = dict(study="P196", doi="10.1016/j.ajhg.2026.05.012", source=SOURCE, source_bytes=byte_count,
                  source_sha256=WORKBOOK_SHA, sheet="S4_Predictions", source_rows=dict(coordinates=4, REVEL=18,
                  AlphaMissense=21), genome_build_row_label="genomic position (GRCh37)", counts=dict(counts),
                  assembly_note="The fourth score-bearing SNV (p.Thr359Pro) uses NC_000010.11, identified as GRCh38.p14 by RefSeq. Use the individual genomic HGVS accessions.",
                  scope="Lookup of the two published scores. Both empty source cells are retained as missing for five other simple SNVs. The nine remaining variant columns have no scores and do not contain simple single-base substitutions.",
                  missing_encoding="JSON null in source observations and NA in canonical TSV annotation fields; the query status distinguishes annotated missing scores from an absent alternate allele.",
                  license=LICENSE, runtime=runtime, refseq_checks=[], lookups={})
    result["source_snv_observations"] = [
        dict(hgvs=f"{acc}:g.{pos}{ref}>{alt}", genome_build=build, revel=rv, alphamissense=am)
        for build, chrom, pos, ref, alt, acc, rv, am in rows]
    for accession, (build, _) in ACCESSIONS.items():
        selected = [r for r in rows if r[5] == accession]
        result["refseq_checks"].append(check_reference(work, accession, selected))
        time.sleep(.4)
        encoded = [tuple("NA" if v is None else v for v in r) for r in selected]
        study = "P196-" + build
        summary = run_lookup(work, args.java, jar, study, encoded, FIELDS, ABSENT[build], Counter(encoded),
                             build=build, release="P196-LDB1-published-Table-S4", license_note=LICENSE)
        table = work / (study + "-rows.tsv")
        summary.update(reference=table.name, reference_bytes=table.stat().st_size,
                       reference_sha256=digest(table.read_bytes()))
        result["lookups"][build] = summary
    result["cross_build_control"] = reject_cross_build(work, args.java, jar)
    (work / "LDB1-LOOKUP.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")
    print("Verified all four published score pairs, five unscored SNVs, two absent alleles and a cross-build refusal.")


if __name__ == "__main__":
    main()
