"""Read P032's deposited sample metadata and the 12 published Extended Data Fig. 10a scores."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET
import zipfile

SHEET = "Extended_fig10a_CAR-T_scores"
WORKBOOK_SHA = "2f8aedb0245a1d5ee3f25da63420862dfa323155e765f43a83eb5040ee57746c"
COUNTS_SHA = "92e6c10d5003b998e6458b7c5e4c7701d52dec324156f7e74bb8d716948c2833"
SCRIPTS_MD5 = "0ca75ecbfa843292417ac911cdd5b7db"
METADATA_MD5 = "0e0157ad72784f151b922f5712a9f070"
FIGURE_SCRIPT = "Main_figure_scripts/Extended_Fig6a_MED12_CAR-T_activation_score.R"
COUNT_FILE = "GSE174279_raw_counts_GRCh38.p13_NCBI.tsv.gz"


def digest(path, algorithm="sha256"):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, algorithm).hexdigest()


def read_workbook(path):
    with zipfile.ZipFile(path) as book:
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        if sheets[0].get("name") != SHEET:
            raise ValueError("Unexpected published score sheet")
        strings = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        rows = []
        for row in ET.fromstring(book.read("xl/worksheets/sheet1.xml")).findall(".//{*}row"):
            fields = []
            for cell in row.findall("{*}c"):
                val = cell.findtext("{*}v")
                if val is None:
                    raise ValueError("Missing published worksheet value")
                fields.append(strings[int(val)] if cell.get("t") == "s" else val)
            rows.append(fields)
        header, *body = rows
        if len(body) != 12 or any(len(row) != len(header) for row in body):
            raise ValueError("Incomplete source data")
        return [dict(zip(header, row)) for row in body]


def recover(source, out):
    workbook = source / "P032-ED10.xlsx"
    counts = source / COUNT_FILE
    scripts = source / "Main_figure_scripts.zip"
    metadata_zip = source / "Required_public_data.zip"
    if (digest(workbook), digest(counts), digest(scripts, "md5"), digest(metadata_zip, "md5")) != (
            WORKBOOK_SHA, COUNTS_SHA, SCRIPTS_MD5, METADATA_MD5):
        raise ValueError("An original source checksum differs")
    published = read_workbook(workbook)
    with zipfile.ZipFile(scripts) as archive:
        script = archive.read(FIGURE_SCRIPT)
    with zipfile.ZipFile(metadata_zip) as archive:
        members = [n for n in archive.namelist() if n.endswith("/GSE174279_Meta_data_KF.csv") and
                   "__MACOSX/" not in n and "/._" not in n]
        if len(members) != 1:
            raise ValueError("Missing or ambiguous original sample metadata")
        metadata = archive.read(members[0])
    import io
    rows = list(csv.DictReader(io.StringIO(metadata.decode("utf-8-sig"))))
    key = "Sample_geo_accession"
    by_id = {r[key]: r for r in published}
    selected = [r for r in rows if r[key] in by_id and r["Type"] == "CAR"]
    if len(by_id) != 12 or len(selected) != 12 or len({r["Donor"] for r in selected}) != 3:
        raise ValueError("Unexpected cohort size or donors")
    for row in selected:
        if any(row[k] != by_id[row[key]][k] for k in ("Donor", "Genotype", "Treatment", "Type")):
            raise ValueError("The original sample metadata and score workbook disagree")
    out.mkdir(parents=True, exist_ok=False)
    (out / "original-metadata.csv").write_bytes(metadata)
    (out / "original-analysis.R").write_bytes(script)
    with (out / "published-scores.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample_id", "published_score"])
        for row in selected:
            writer.writerow([row[key], by_id[row[key]]["GSVA_activation_score"]])
    result = dict(paper="P032", study_doi="10.1038/s41586-024-08314-y", published_figure="Extended Data Fig. 10a",
                  code_archive="https://doi.org/10.5281/zenodo.13924126", code_member=FIGURE_SCRIPT,
                  metadata_member=members[0], published_sheet=SHEET, sample_count=len(selected), donors=3,
                  historical_versions={"GSVA": "1.40.1", "DESeq2": "1.32.0", "SummarizedExperiment": "1.22.0"},
                  source_sha256={p.name: digest(p) for p in (counts, workbook, scripts, metadata_zip)},
                  selected_sha256={p.name: digest(p) for p in sorted(out.iterdir())})
    (out / "source-summary.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    recover(args.source, args.out)
