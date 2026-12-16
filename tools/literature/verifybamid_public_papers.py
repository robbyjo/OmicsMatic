"""Audit the public supplemental workbooks and their data-access records for three human QC studies."""
import argparse
import hashlib
import json
from pathlib import Path
import re
from xml.etree import ElementTree as ET
from zipfile import ZipFile


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def worksheet(book, number):
    """Iterate the populated Excel cells, retaining their column letters."""
    with ZipFile(book) as archive:
        shared = []
        if "xl/sharedStrings.xml" in archive.namelist():
            for item in ET.fromstring(archive.read("xl/sharedStrings.xml")).findall("{*}si"):
                shared.append("".join(t.text or "" for t in item.iterfind(".//{*}t")))
        with archive.open(f"xl/worksheets/sheet{number}.xml") as handle:
            for _, row in ET.iterparse(handle, events=("end",)):
                if row.tag.rsplit("}", 1)[-1] != "row":
                    continue
                values = {}
                for cell in row.findall("{*}c"):
                    value = cell.findtext("{*}v", "")
                    if cell.get("t") == "s" and value:
                        value = shared[int(value)]
                    elif cell.get("t") == "inlineStr":
                        value = "".join(t.text or "" for t in cell.iterfind(".//{*}t"))
                    if value:
                        values[re.match("[A-Z]+", cell.get("r")).group()] = value
                if values:
                    yield values
                row.clear()


def p111_data(book, ega):
    metadata = [r["A"] for r in worksheet(book, 3) if re.fullmatch("PD[0-9]+", r.get("A", ""))]
    observed = [r for r in worksheet(book, 4) if re.fullmatch("PD[0-9]+", r.get("A", ""))]
    assert len(metadata) == len(set(metadata))
    assert len(observed) == len({r["A"] for r in observed})
    assert {r["A"] for r in observed} <= set(metadata)
    # A patient row may be retained in Table 3 even if the numeric burden cells are blank.
    numeric = {r["A"] for r in observed if r.get("H", "").strip() and r.get("I", "").strip()
               and all(re.fullmatch(r"-?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?", r[k]) for k in ["H", "I"])}
    return dict(cutoff={"statistic": "FREEMIX", "operator": "<", "value": 0.005, "edition_reported": None},
                table2_patient_ids=len(metadata), table3_patient_rows=len(observed), table3_with_both_numeric_burden_measures=len(numeric),
                library_preparation_failure_named_in_methods="PD59796", named_failure_has_numeric_burdens="PD59796" in numeric,
                public_burden_rows_are_not_individual_freemix_values=True,
                archive={k: ega[k] for k in ["accession_id", "access_type", "policy_accession_id"]})


def p212_data(book, release):
    rows = {r["A"].strip(): r for r in worksheet(book, 2) if "A" in r}
    col = next(k for k, v in rows["Study"].items() if v.strip() == "FUSION")
    values = {k: rows[k][col].strip() for k in ["Total sample size", "Female sample size", "Male sample size", "Genome build",
              "Genotyping platform", "Variants analyzed (MAF ≥ 0.01)", "Genes analyzed (all biotypes)", "dbGaP accession"]}
    assert int(values["Total sample size"]) == int(values["Female sample size"]) + int(values["Male sample size"])
    files = [
        {"name": f["key"], "bytes": f["size"], "checksum": f["checksum"]} for f in sorted(release["files"], key=lambda item: item["key"])]
    return dict(edition="1.1.1", paper_role="FUSION WGS identity check against participant 2.5M exome-chip genotypes",
                table_s1=values, zenodo_record=release["id"], public_files=files,
                public_release_scope="Lead-variant tables and eQTL summary statistics", chip_identity_calls_published_in_release=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, type=Path)
    args = parser.parse_args()
    s = args.stage
    sources = json.loads((s / "papers-sources.json").read_text())
    for row in sources:
        assert sha(s / row["file"]) == row["sha256"]
    old = json.loads((s / "P146-DATA-RESULTS.json").read_text())["study_qc"]
    exclusions = old["table_s2_exclusions"]
    assert sum(exclusions.values()) == old["ed1f_records"] == old["table_s2_records"] == old["shared_sample_ids"]
    report = dict(P111=p111_data(s / "P111.xlsx", json.loads((s / "ega-dataset.json").read_text())),
                  P146=dict(edition="1.1.3", source_workbooks=old["source_sha256"], verified_records=old["shared_sample_ids"],
                            exclusion_categories=exclusions, numeric_freemix_for_individual_samples_available=False),
                  P212=p212_data(s / "P212.xlsx", json.loads((s / "zenodo.json").read_text())), sources=sources)
    (s / "paper-results.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n")


if __name__ == "__main__":
    main()
