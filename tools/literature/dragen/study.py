"""Audit public DRAGEN paper attributions and the post-selection AJHG supplementary tables."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
from pathlib import Path
import tarfile
from urllib.request import urlopen
import xml.etree.ElementTree as ET

import openpyxl


ROOT = Path(__file__).resolve().parents[3]
DOC = ROOT / "docs/literature/dragen"
CONFIGS = {"p208-primary": ("P208", 0.001), "p208-strict": ("P208", 0.0001), "p222-primary": ("P222", 0.005)}
QC_FIELDS = {"GT", "GQ", "DP", "AD", "DQ", "DN", "AB", "FT", "QUAL"}
STAT_FIELDS = ["observations", "distinct_sites", "distinct_genes", "missing_af", "zero_af", "below_cutoff",
               "at_cutoff", "above_cutoff", "below_distinct_sites", "below_distinct_genes"]


def read_json(path):
    return json.loads(path.read_bytes())


def verify_inputs(directory, fetch):
    records = read_json(DOC / "STUDY-INPUTS.json")
    if fetch:
        directory.mkdir(parents=True, exist_ok=True)
    for r in records:
        p = directory / r["name"]
        if not p.exists() and fetch:
            with urlopen(r["source"], timeout=120) as source:
                data = source.read()
            if (len(data), hashlib.sha256(data).hexdigest()) != (r["bytes"], r["sha256"]):
                raise ValueError("Source bytes changed: " + r["name"])
            with p.open("xb") as output:
                output.write(data)
        payload = p.read_bytes()
        if (len(payload), hashlib.sha256(payload).hexdigest()) != (r["bytes"], r["sha256"]):
            raise ValueError("Source differs from manifest: " + r["name"])
    return records


def roles(directory):
    papers = read_json(ROOT / "docs/literature/omics-2023-2026/papers.json")
    output = {}
    for paper in papers:
        uses = [u for u in paper["tools"] if u["tool_id"] == "dragen"]
        if not uses:
            continue
        tree = ET.parse(directory / (paper["paper_id"] + ".xml"))
        hits = []
        for section in tree.iter("sec"):
            for p in section.findall("p"):
                text = " ".join("".join(p.itertext()).split())
                if "dragen" in text.lower():
                    hits.append(dict(section=section.findtext("title"),
                                     sha256=hashlib.sha256(text.encode("utf-8")).hexdigest()))
        use, = uses
        if use["evidence_paragraph_sha256"] not in {h["sha256"] for h in hits}:
            raise ValueError("Original paper evidence changed: " + paper["paper_id"])
        output[paper["paper_id"]] = dict(doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                                         reviewed_version=use["version_reported_near_name"],
                                         named_paragraphs=hits, reviewed_role=use["analysis_role"])
    return output


def sheet(book, name, first_column):
    values = book[name].values
    for n, row in enumerate(values, 1):
        if first_column in row:
            break
    else:
        raise ValueError("Worksheet header absent: " + name)
    header = list(row)
    records = []
    for i, cells in enumerate(values, n + 1):
        if not any(x is not None and str(x).strip() for x in cells):
            continue
        records.append(dict(zip(header, cells), source_row=i))
    return records, [h for h in header if h]


def site(r):
    return (r.get("CHROM", r.get("CHR")), int(r["POS (hg38)"]), r["REF"], r["ALT"])


def source_row(study, r):
    is_cp = study == "P208"
    c, pos, ref, alt = site(r)
    return dict(source_row=r["source_row"], chrom=c, pos_hg38=pos, ref=ref, alt=alt,
                gene=r["Gene" if is_cp else "SYMBOL"], cohort=r.get("Cohort", "") or "",
                variant_class=r.get("variant.class.denovolyzeR", "") or "", inheritance=r.get("Inheritance", "") or "",
                protein_change=r.get("AminoAcid", "") or "", reported_af=r["max_AF" if is_cp else "gnomAD_max"])


def summarize(data, cutoff):
    passed = [r for r in data if r["reported_af"] is not None and r["reported_af"] < cutoff]
    def sites(rows):
        return {(r["chrom"], r["pos_hg38"], r["ref"], r["alt"]) for r in rows}
    return dict(zip(STAT_FIELDS, [len(data), len(sites(data)), len({r["gene"] for r in data}),
                                  sum(r["reported_af"] is None for r in data), sum(r["reported_af"] == 0 for r in data),
                                  len(passed), sum(r["reported_af"] == cutoff for r in data),
                                  sum(r["reported_af"] is not None and r["reported_af"] > cutoff for r in data),
                                  len(sites(passed)), len({r["gene"] for r in passed})]))


def summary_groups(study, rows, cutoff):
    grouped = defaultdict(list)
    for r in rows:
        grouped["all", "all"].append(r)
        for field in (("cohort", "variant_class") if study == "P208" else ("inheritance",)):
            grouped[field, r[field]].append(r)
    return {k: summarize(values, cutoff) for k, values in grouped.items()}


def compare_products(out, source, groups, cutoff):
    with (out / "summary.tsv").open(encoding="utf-8", newline="") as f:
        entries = list(csv.DictReader(f, delimiter="\t"))
    observed = {(r["group_type"], r["group"]): {field: int(r[field]) for field in STAT_FIELDS} for r in entries}
    if len(entries) != len(observed) or observed != groups:
        raise ValueError("Aggregate values differ: " + str(out))
    with (out / "rows.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    if len(rows) != len(source):
        raise ValueError("Observation count differs: " + str(out))
    for expected, actual in zip(source, rows):
        for key, value in expected.items():
            if key == "reported_af":
                if float(actual[key]) != float(value):
                    raise ValueError("Frequency differs at source row " + str(expected["source_row"]))
            elif actual[key] != str(value):
                raise ValueError("Source field differs at row " + str(expected["source_row"]) + ": " + key)
        if actual["below_cutoff"] != str(expected["reported_af"] < cutoff).lower():
            raise ValueError("Frequency decision differs at source row " + str(expected["source_row"]))
    return dict(source_rows=len(rows), matched_summary_rows=len(entries), numeric_summary_values=len(entries)*len(STAT_FIELDS))


def independently_reported_gene_counts(p208_rows, gene_sheet):
    tab = [r for r in gene_sheet if r["group"] == "all"]
    if len(tab) != len({r["gene"] for r in tab}):
        raise ValueError("Duplicate Table S9 all-gene entry")
    protein = Counter(r["Gene"] for r in p208_rows if r["variant.class.denovolyzeR"] in {"lof", "mis"})
    lof = Counter(r["Gene"] for r in p208_rows if r["variant.class.denovolyzeR"] == "lof")
    disagree = [r["gene"] for r in tab if (r["prot_observed"], r["lof_observed"]) != (protein[r["gene"]], lof[r["gene"]])]
    return {"s4_distinct_released_protein_altering_gene_labels": len(protein),
            "s9_gene_rows": len(tab), "s4_protein_altering_observations": sum(protein.values()),
            "s9_protein_altering_observations": sum(r["prot_observed"] for r in tab),
            "s4_lof_observations": sum(lof.values()), "s9_lof_observations": sum(r["lof_observed"] for r in tab),
            "s9_rows_disagreeing_on_exact_unmodified_gene_labels": len(disagree),
            "s4_protein_altering_gene_labels_absent_from_s9": len(protein.keys() - {r["gene"] for r in tab})}


def other_studies(directory):
    with gzip.open(directory / "P029-counts.txt.gz", "rt", encoding="utf-8", newline="") as stream:
        data = csv.reader(stream, delimiter="\t")
        header = next(data)
        if header[0] != "Gene" or len(set(header)) != len(header):
            raise ValueError("Unexpected GEO count columns")
        genes, rows, sums = set(), 0, [0] * (len(header) - 1)
        for gene, *counts in data:
            if len(counts) != len(sums) or not gene:
                raise ValueError("Malformed RNA count row")
            values = list(map(int, counts))
            if min(values) < 0:
                raise ValueError("Negative published feature count")
            rows += 1
            genes.add(gene)
            sums = [a+b for a, b in zip(sums, values)]
    soft = (directory / "P029-series.soft").read_text(encoding="utf-8")
    scans = Counter()
    text_files = 0
    with tarfile.open(directory / "P073-code.tar.gz") as archive:
        for member in archive.getmembers():
            if not member.isfile():
                continue
            raw = archive.extractfile(member).read()
            try:
                t = raw.decode("utf-8").lower()
            except UnicodeError:
                continue
            text_files += 1
            for name in ["dragen", "cellranger", "freemuxlet"]:
                scans[name] += (name in t)
    return {"P029": {"public_accession": "GSE303345", "feature_rows": rows, "distinct_feature_names": len(genes),
                     "samples": len(sums), "series_sample_records": sum(s.startswith("!Series_sample_id") for s in soft.splitlines()),
                     "published_count_sum": sum(sums), "feature_counts_by_sample": dict(zip(header[1:], sums))},
            "P073": {"public_source_commit": "81c54ad947c843d78255ba8ac623f79a6863df43", "utf8_files_searched": text_files,
                     "files_containing_literal_name_case_insensitive": dict(scans),
                     "donor_level_inputs_accessed": False}}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("sources", type=Path)
    ap.add_argument("result", type=Path, help="New output JSON")
    ap.add_argument("--fetch", action="store_true", help="Recover missing original sources by URL and verify the pinned checksums")
    ap.add_argument("--compare", type=Path, help="Parent of three packaged runs: p208-primary, p208-strict, p222-primary")
    args = ap.parse_args()
    manifest = verify_inputs(args.sources, args.fetch)
    books, headers = {}, {}
    s9 = []
    for study, tab, first in (("P208", "Table S4", "CHROM"), ("P222", "Sheet1", "CHR")):
        w = openpyxl.load_workbook(args.sources / (study + ".xlsx"), read_only=True, data_only=True)
        try:
            books[study], headers[study] = sheet(w, tab, first)
            if study == "P208":
                s9, _ = sheet(w, "Table S9", "gene")
        finally:
            w.close()
    runs, comparisons = {}, {}
    for profile, (study, cutoff) in CONFIGS.items():
        rows = [source_row(study, r) for r in books[study]]
        groups = summary_groups(study, rows, cutoff)
        runs[profile] = {"strict_threshold": cutoff,
                         "summaries": [dict(group_type=kind, group=label, **v) for (kind,label),v in sorted(groups.items())]}
        if args.compare:
            comparisons[profile] = compare_products(args.compare / profile, rows, groups, cutoff)
    study_rows = books["P208"], books["P222"]
    a_sites, b_sites = ({site(r) for r in d} for d in study_rows)
    shared = []
    for key in sorted(a_sites & b_sites):
        matches = [[r for r in d if site(r) == key] for d in study_rows]
        shared.append({"hg38_allele": list(key), "P208_cohorts": dict(Counter(r["Cohort"] for r in matches[0])),
                       "P222_inheritance": dict(Counter(r["Inheritance"] for r in matches[1])),
                       "reported_protein_changes": sorted({r["AminoAcid"] for r in matches[1]})})
    primary = summary_groups("P208", [source_row("P208", r) for r in books["P208"]], .001)["all", "all"]
    study_roles = roles(args.sources)
    if set(study_roles) != {"P029","P073","P208","P222"}:
        raise ValueError("Unexpected paper role population")
    result = {"source_bytes_verified": sum(r["bytes"] for r in manifest), "roles": study_roles,
              **other_studies(args.sources), "source_summaries": runs,
              "released_trio_qc_fields": {k: sorted(QC_FIELDS & set(h)) for k,h in headers.items()},
              "P208": {"paper_trios": 818, "coding_rows_per_published_trio": primary["observations"]/818,
                       "fraction_max_af_zero": primary["zero_af"]/primary["observations"],
                       "s4_vs_s9": independently_reported_gene_counts(books["P208"], s9)},
              "shared_public_alleles": shared,
              "P222_N383S_inheritance": dict(Counter(r["Inheritance"] for r in books["P222"] if r["AminoAcid"] == "p.N383S"))}
    if args.compare:
        result = {"status": "PASS", "three_run_comparisons": comparisons,
                  "source_observations_across_runs": sum(r["source_rows"] for r in comparisons.values()),
                  "numeric_summary_values_across_runs": sum(r["numeric_summary_values"] for r in comparisons.values()),
                  "source_sha256": {r["name"]: r["sha256"] for r in manifest if r["name"].endswith(".xlsx")}}
    with args.result.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(result, f, indent=2, ensure_ascii=False)
        f.write("\n")


if __name__ == "__main__":
    main()
