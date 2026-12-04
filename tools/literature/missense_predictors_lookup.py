"""Check published PRKCI and MEFV missense scores through the existing Java lookup CLI."""
import argparse
import csv
import hashlib
import json
import subprocess
import time
import urllib.request
import zipfile
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
from pathlib import Path

import openpyxl


KEY = ("genome_build", "chrom", "pos", "ref", "alt")
SOURCE = {
    "P222": ("10.1016/j.ajhg.2025.08.008", "PMC12510259.2/mmc2.xlsx",
             "efeab51a8bc95d8391ed9d94ead52320ce7640ebe6f66da735c180e595d0add1"),
    "P180": ("10.1016/j.ajhg.2024.10.022", "PMC11739871.1/mmc4.xlsx",
             "e9efdac4dbd547d80d9faa3b8eb1257a1400562611935af7d57c2e3ecfd677c9"),
}
RETAINED_JAR = "779c429e313e195c11445ecae01be8c2a04c094d5d28e277b0ef089705634471"
RETAINED_SOURCE = "ba8c337e3e5ed01be87d47da86f6f0f8d565fde6"
LICENSE = "CC BY-NC-ND 4.0 (original study publication)"
P222_FIELDS = ("transcript", "sift", "polyphen", "alphamissense_score", "alphamissense_class")
P180_FIELDS = ("dbsnp", "sift", "polyphen")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def download(url):
    for attempt in range(3):
        try:
            request = urllib.request.Request(url, headers={"User-Agent": "OmicsMatic-public-study-validation"})
            with urllib.request.urlopen(request, timeout=40) as response:
                return response.read()
        except OSError:
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def load_source(study):
    doi, name, checksum = SOURCE[study]
    url = "https://pmc-oa-opendata.s3.amazonaws.com/" + name
    blob = download(url)
    require(hashlib.sha256(blob).hexdigest() == checksum, "Source workbook checksum changed: " + study)
    book = openpyxl.load_workbook(BytesIO(blob), read_only=True, data_only=True)
    try:
        require(book.sheetnames == ["Sheet1"], "Source sheets changed")
        values = iter(book.active.values)
        next(values)  # Worksheet title
        header = next(values)
        require(len(header) == len(set(header)), "Duplicate source field names")
        rows = list(values)
    finally:
        book.close()
    return header, rows, dict(doi=doi, source=url, sha256=checksum, bytes=len(blob), source_rows=len(rows))


def write_tsv(path, fields, rows):
    with path.open("x", newline="", encoding="utf8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def run_lookup(work, java, jar, study, annotations, fields, absent, expected, *,
               build="GRCh38", release=None, license_note=LICENSE):
    columns = KEY + fields
    table = work / (study + "-rows.tsv")
    write_tsv(table, columns, annotations)
    queries = sorted({row[:len(KEY)] for row in annotations})
    require(absent not in queries, "Unmatched control present among the score-bearing alleles")
    query = work / (study + "-queries.tsv")
    write_tsv(query, KEY, [*queries, absent])
    database, output = work / (study + "-database"), work / (study + "-lookup")
    common = ["--genome-build", build]
    for command in (["variant-db", "--source-file", str(table), "--release", release or study + "-published-Table-S3",
                     "--license", license_note, "--out", str(database)],
                    ["variant-annotate", "--input", str(query), "--database", str(database), "--out", str(output)]):
        subprocess.run([java, "-jar", str(jar), *command, *common], cwd=work, check=True)
    found = Counter()
    unmatched = []
    with (output / "annotations.tsv").open(encoding="utf8", newline="") as reader:
        records = csv.DictReader(reader, delimiter="\t")
        require(records.fieldnames == ["variant_id", "status", *["annotation." + f for f in columns]],
                "Java lookup result columns differ")
        for record in records:
            cells = tuple(record["annotation." + field] for field in columns)
            if record["status"] == "not_found":
                require(all(x == "NA" for x in cells), "Unmatched result unexpectedly has annotations")
                unmatched.append(record["variant_id"])
            else:
                require(record["status"] == "annotated", "Unexpected status")
                require(record["variant_id"] == ":".join(cells[:5]), "Annotation joined to the wrong allele")
                found[cells] += 1
    require(found == expected, "Java output differs from original worksheet fields or row multiplicities")
    require(unmatched == [":".join(absent)], "Absent-allele control differs")
    return dict(queried_present_alleles=len(queries), annotated_rows=sum(found.values()),
                differing_annotation_rows=0, absent_control=unmatched[0], absent_control_status="not_found")


def ensembl_anchor(request):
    assembly, rsid = request
    host = "grch37.rest.ensembl.org" if assembly == "GRCh37" else "rest.ensembl.org"
    url = f"https://{host}/variation/human/{rsid}?content-type=application/json"
    mappings = [r for r in json.loads(download(url))["mappings"]
                if r["assembly_name"] == assembly and r["seq_region_name"] == "16" and r["strand"] == 1]
    require(len(mappings) == 1 and mappings[0]["start"] == mappings[0]["end"], "Ambiguous MEFV rsID mapping")
    m = mappings[0]
    return assembly, rsid, dict(position=m["start"], alleles=m["allele_string"], source=url)


def verify_p180_build(records):
    known = {r["dbSNP"]:r for r in records if str(r["dbSNP"]).startswith("rs")}
    require(len(known) == 8, "Expected eight named MEFV variants with scores")
    requests = [("GRCh38", rsid) for rsid in sorted(known)]
    requests.extend([("GRCh37", "rs61752717"), ("GRCh37", "rs3743930")])
    checks = {"GRCh37": {}, "GRCh38": {}}
    with ThreadPoolExecutor(max_workers=3) as pool:
        for assembly, rsid, mapping in pool.map(ensembl_anchor, requests):
            r = known[rsid]
            alleles = mapping["alleles"].split("/")
            if assembly == "GRCh38":
                require(mapping["position"] == r["Start"] == r["End"] and alleles[0] == r["Ref"] and
                        r["Alt"] in alleles[1:], "MEFV allele disagrees with GRCh38: " + rsid)
            else:
                require(mapping["position"] != r["Start"], "Control does not distinguish assemblies")
            checks[assembly][rsid] = mapping
    return checks


def study_p222(work, java, jar):
    header, raw, provenance = load_source("P222")
    columns = ("CHR", "POS (hg38)", "REF", "ALT", "Feature", "SIFT", "PolyPhen", "am_pathogenicity", "am_class")
    indices = [header.index(c) for c in columns]
    projected = [("GRCh38", str(row[indices[0]]).removeprefix("chr"),
                  *(str(row[j]) for j in indices[1:])) for row in raw]
    # Build the oracle directly from the published worksheet's fixed column positions.
    expected = Counter(("GRCh38", str(r[0])[3:], str(r[1]), str(r[2]), str(r[3]), str(r[10]),
                        str(r[20]), str(r[21]), str(r[22]), str(r[23])) for r in raw)
    require(len(raw) == 73 and len(set(projected)) == 49 and all(r[10] == "NM_002740.6" for r in raw),
            "PRKCI worksheet population changed")
    reference = work / "P222-PRKCI-GRCh38.tsv"
    write_tsv(reference, KEY + P222_FIELDS, sorted(set(projected)))
    result = run_lookup(work, java, jar, "P222", projected, P222_FIELDS,
                        ("GRCh38", "3", "170235295", "A", "T"), expected)
    result.update(provenance, transcript="NM_002740.6", reference=reference.name,
                  rows_missing_sift=sum(r[20] == "-" for r in raw), rows_missing_polyphen=sum(r[21] == "-" for r in raw),
                  rows_missing_alphamissense=sum(r[22] == "-" for r in raw), raw_missing_marker="-",
                  reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest())
    return result


def study_p180(work, java, jar):
    header, raw, provenance = load_source("P180")
    fields = ("Chromosome", "Start", "End", "Ref", "Alt", "dbSNP", "SIFT", "PolyPhen")
    records = [dict(zip(fields, (r[header.index(c)] for c in fields))) for r in raw]
    selected = [r for r in records if r["SIFT"] is not None or r["PolyPhen"] is not None]
    require(len(raw) == 1878 and len(selected) == 31, "MEFV worksheet population changed")
    checks = verify_p180_build(selected)
    reference = work / "P180-MEFV-reported.tsv"
    unique_rows = {tuple("" if r[c] is None else str(r[c]) for c in fields) for r in records}
    write_tsv(reference, fields, sorted(unique_rows))
    require(len(unique_rows) == 171, "MEFV unique source projections changed")
    projected = [("GRCh38", r["Chromosome"].removeprefix("chr"), str(r["Start"]), r["Ref"], r["Alt"],
                  r["dbSNP"], r["SIFT"], r["PolyPhen"]) for r in selected]
    expected = Counter(("GRCh38", r[1][3:], str(r[4]), r[2], r[3], r[9], r[11], r[12])
                       for r in raw if r[11] is not None or r[12] is not None)
    require(all(len(r[2]) == len(r[3]) == 1 and r[4] == r[5] for r in raw
                if r[11] is not None or r[12] is not None), "Scored MEFV source rows include an interval or indel")
    require(not any((r["Start"], r["Ref"], r["Alt"]) == (3256389, "C", "T") for r in records),
            "MEFV absent control occurs in source")
    novel = ("GRCh38", "16", "3256389", "C", "G", "novel", "deleterious(0)", "probably_damaging(0.998)")
    require(expected[novel] == 1, "MEFV published novel variant differed")
    result = run_lookup(work, java, jar, "P180", projected, P180_FIELDS, ("GRCh38", "16", "3256389", "C", "T"), expected)
    result.update(provenance, source_unique_interval_alleles=len(unique_rows), rows_without_either_score=len(raw)-len(selected),
                  publicly_reported_novel_score_record=list(novel), assembly_evidence=checks,
                  assembly_basis="The medical-genomics methods specify GRCh38. All eight named scored alleles match GRCh38. Two GRCh37 controls differ. Table S3 does not label its coordinate assembly.",
                  scope="Lookup covers all score-bearing SNV rows. The full interval projection retains the worksheet's unpadded indels. Rows without either score are excluded from this Java comparison. Genome-wide damaging counts are outside the MEFV table.",
                  reference=reference.name, reference_sha256=hashlib.sha256(reference.read_bytes()).hexdigest())
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--jar", type=Path, required=True)
    cli.add_argument("--java", default="java")
    cli.add_argument("--work", type=Path, required=True, help="Fresh working directory")
    args = cli.parse_args()
    args.work = args.work.resolve()
    args.work.mkdir(exist_ok=False)
    jar = args.jar.resolve(strict=True)
    jar_hash = hashlib.sha256(jar.read_bytes()).hexdigest()
    entry = "org/jlinalg/cli/VariantFollowupCli.class"
    with zipfile.ZipFile(jar) as package:
        class_hash = hashlib.sha256(package.read(entry)).hexdigest()
    runtime = dict(jar_sha256=jar_hash, lookup_class_sha256=class_hash)
    if jar_hash == RETAINED_JAR:
        runtime.update(version="0.4.1", recorded_source_commit=RETAINED_SOURCE,
                       build_record="docs/literature/glimpse-workflow-validation/QUALIFICATION.json")
    result = dict(runtime=runtime, P222=study_p222(args.work, args.java, jar), P180=study_p180(args.work, args.java, jar))
    (args.work / "LOOKUP.json").write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
