"""Compare all licensed source observations to original PHP exports and the packaged LOVD read-only join."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
import subprocess

from original_references import DATA, INPUTS, hash_stream


def rows_in_section(path):
    result = {}
    counts = {}
    section = None
    columns = None
    lines = path.read_bytes().decode("utf-8").splitlines()
    if lines[0] != "### LOVD-version 3000-300 ### Full data download ### To import, do not remove or alter this header ###":
        raise ValueError("Expected unmodified 3.0 build 30 header")
    for i, line in enumerate(lines, 1):
        m = re.fullmatch(r"## (\w+) ## Do not remove or alter this header ##", line)
        if m:
            section = m[1]
            if section in result:
                raise ValueError("Duplicate section")
            result[section] = []
            columns = None
        elif line.startswith("## Count = "):
            counts[section] = int(line.split(" = ")[1])
        elif line.startswith('"{{'):
            cells = next(csv.reader([line], delimiter="\t"))
            columns = [c.removeprefix("{{").removesuffix("}}") for c in cells]
            if len(columns) != len(set(columns)):
                raise ValueError("Duplicate column")
        elif line.startswith('"'):
            cells = next(csv.reader([line], delimiter="\t"))
            if not columns or len(cells) != len(columns):
                raise ValueError("Invalid original row")
            result[section].append((dict(zip(columns,cells)),i))
    if counts != {k:len(v) for k,v in result.items()}:
        raise ValueError("Declared and observed section counts disagree")
    return result, counts


def check_gene(gene, source, exports, jar, work):
    export = exports / (gene+".txt")
    sections, counts = rows_in_section(export)
    expected = {i+1:s for i,(g,s) in enumerate(source) if g == gene}
    if counts["Individuals"] or counts["Screenings"] or counts["Phenotypes"]:
        raise ValueError("Fixture contained case-level observations")
    genomes = {int(r["id"]):(r,i) for r,i in sections["Variants_On_Genome"]}
    transcripts = {int(r["id"]):(r,i) for r,i in sections["Variants_On_Transcripts"]}
    if set(genomes) != set(expected) or set(transcripts) != set(expected):
        raise ValueError("Source export changed the published observation IDs")
    transcript_gene = {r["id"]:r["geneid"] for r,_ in sections["Transcripts"]}
    out = work / gene
    proc = subprocess.run(["java","-jar",str(jar),"lovd","variants","--export",str(export),"--gene",gene,"--out",str(out)],capture_output=True,text=True)
    if proc.returncode:
        raise ValueError(proc.stderr)
    with (out/"variants.tsv").open(newline="") as stream:
        native = list(csv.DictReader(stream, delimiter="\t"))
    if len(native)!=len(expected):
        raise ValueError("Lost or duplicated original observations")
    seen=set()
    for row in native:
        rid = int(row["record_id"])
        if rid in seen:
            raise ValueError("Repeated local observation ID")
        seen.add(rid)
        vg, genome_line = genomes[rid]
        vt, transcript_line = transcripts[rid]
        if not (vg["id"]==vt["id"]==row["record_id"]==row["vot_record_id"]
                and row["join_status"]=="joined" and row["gene"]==gene==transcript_gene[vt["transcriptid"]]
                and row["transcript_id"]==vt["transcriptid"] and row["hgvs_p"]==vt["VariantOnTranscript/Protein"]==expected[rid]
                and int(row["genome_source_line"])==genome_line and int(row["transcript_variant_source_line"])==transcript_line):
            raise ValueError("Source anchors, literal protein, or identities differ")
        for key in ("position_g_start","position_g_end","genome_assertion","transcript_assertion","hgvs_g","hgvs_c","hgvs_r","dbid","genome_effectid","transcript_effectid"):
            if row[key]!="":
                raise ValueError("Missing source information was replaced in "+key)
    with export.open("rb") as stream:
        export_sha = hash_stream(stream)[1]
    return {"source_observations":len(expected),"distinct_source_protein_tokens":len(set(expected.values())),
            "original_genomic_rows":len(genomes),"original_transcript_rows":len(transcripts),"packaged_joined_rows":len(native),
            "literal_source_protein_matches":len(seen),"exact_padded_identifiers_and_line_pairs":len(seen),
            "empty_sensitive_sections":all(counts[k]==0 for k in ("Individuals","Screenings","Phenotypes")),
            "clinical_assertions_available":0,"original_export_sha256":export_sha,"original_section_counts":counts,
            "packaged_exit":proc.returncode}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("observations","exports","jar","work","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    with a.observations.open("rb") as stream:
        if hash_stream(stream)[1]!=INPUTS[DATA][0]:
            raise ValueError("Wrong CC BY 4.0 paper dataset")
    source = [line.split("\t") for line in a.observations.read_text().splitlines()]
    a.work.mkdir()
    cases={g:check_gene(g,source,a.exports,a.jar,a.work) for g in ("BRCA1","BRCA2")}
    if "not public and you don't have permission" not in (a.exports/"permission-denied.txt").read_text():
        raise ValueError("Original per-gene permission check missing")
    if "at least Manager clearance" not in (a.exports/"manager-required.txt").read_text():
        raise ValueError("Original authenticated complete-export boundary missing")
    with a.jar.open("rb") as s:
        jarsha=hash_stream(s)[1]
    data={"status":"PASS","jar_sha256":jarsha,"source_commit":"759f5cdcd962325149f2ce7274f4a59897693e2a",
          "original_release":"3.0-30","export_version_signature":"3000-300","public_dataset_doi":"10.5281/zenodo.7661195",
          "software":json.loads((a.exports/"software.json").read_text()),"cases":cases,
          "observations":len(source),"distinct_gene_protein_pairs":len({tuple(r) for r in source}),
          "public_dataset_rows_preserved":sum(v["literal_source_protein_matches"] for v in cases.values()),
          "genome_transcript_join_anchors_checked":sum(v["exact_padded_identifiers_and_line_pairs"] for v in cases.values()),
          "permission_controls":{"gene_download_disabled_denied":True,"unauthenticated_full_download_denied":True,
                                 "nonpublic_fixture_row_excluded":True},
          "scope":"Original 2017 gene and protein-change observations from a licensed research deposit, staged in a separate private qualification instance. Numeric identifiers and unspecified transcript containers belong to that local installation. The source provides no genomic allele, transcript accession, genome coordinates or clinical assertions."}
    a.out.write_text(json.dumps(data,indent=2)+"\n")

if __name__=="__main__":
    main()
