"""Check historical gwasrapidd and three public GWAS Catalog v2 queries."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile
import tempfile


HERE = Path(__file__).resolve().parent
ARCHIVE = "1d56d83910db8281b734a84198730b2620e334f88c2dd644677ccf47c80f271e"
HISTORICAL = ("rs3798440", "rs7329174", "rs7904579")
CURRENT = ("rs12916", "rs191631370", "rs73726535")
CUTOFF = Decimal("5e-8")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check(value, message):
    if not value:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare_v1(source, rscript, work, execute):
    check(sha(source) == ARCHIVE, "Supply the pinned gwasrapidd_0.99.14.tar.gz")
    legacy = work / "v1"
    with tarfile.open(source) as package:
        for rs in HISTORICAL:
            filename = f"{rs}/associations.json"
            dest = legacy / filename
            dest.parent.mkdir(parents=True)
            entry = package.extractfile("gwasrapidd/tests/testthat/mocks/gc/v/" + filename)
            dest.write_bytes(entry.read())
    reference = work / "original.tsv"
    subprocess.run([rscript, "--vanilla", HERE / "original.R", legacy, reference], cwd=work, check=True)
    result = execute("replay-v1", HISTORICAL, legacy)
    actual = rows(result / "associations.tsv")
    expected = rows(reference)
    check(len(actual) == len(expected) == 6, "Unexpected historical row count")
    numbers = {"pvalue", "standard_error", "or_per_copy_number", "beta_number"}
    for x, y in zip(actual, expected):
        for key, value in y.items():
            if key in numbers and value != "NA":
                check(Decimal(x[key]) == Decimal(value), key)
            else:
                check(x[key] == value, f"Mismatch in {key} for {x['association_id']}")
    hits = [x["association_id"] for x in expected if Decimal(x["pvalue"]) < CUTOFF]
    check([x["association_id"] for x in rows(result / "hits.tsv")] == hits, "Historical hits differ")
    return dict(archive_sha256=ARCHIVE, rows=len(expected), hits=len(hits),
                original_columns=list(expected[0])[1:], lead_keys=len(HISTORICAL))


def compare_v2(pages, execute):
    result = execute("replay-v2", CURRENT, pages) if pages else execute("live-v2", CURRENT)
    if not pages:
        pages = result / "pages"
    actual = rows(result / "associations.tsv")
    hits, expected = [], []
    downloads = {}
    leads = []
    recovered = 0
    for rs in CURRENT:
        start = len(expected)
        start_hits = len(hits)
        index = 0
        while True:
            name = f"{rs}.{index}.json"
            file = pages / name
            content = json.loads(file.read_bytes(), parse_float=Decimal)
            data = content.get("_embedded", {}).get("associations", [])
            meta = content["page"]
            url = f"https://www.ebi.ac.uk/gwas/rest/api/v2/associations?rs_id={rs}&page={index}&size=100"
            check(content["_links"]["self"]["href"] == url, "Unexpected association URL")
            check(sha(file) == sha(result / "pages" / name), "Unexpected archived data")
            downloads[name] = dict(sha256=sha(file), url=url, bytes=file.stat().st_size)
            for row in data:
                p = Decimal(row["pvalue_mantissa"]).scaleb(row["pvalue_exponent"])
                if row["p_value"] == 0:
                    recovered += 1
                key = (rs, str(row["association_id"]))
                expected.append((key, p, row))
                if p < CUTOFF:
                    hits.append(key)
            index += 1
            if index >= meta["totalPages"]:
                break
        count = len(expected) - start
        check(count == meta["totalElements"], "Missing records for " + rs)
        leads.append((rs, count, len(hits) - start_hits, index))
    check(len(actual) == len(expected), "Current association count differs")
    for x, (key, p, row) in zip(actual, expected):
        check(key == (x["variant_id"], x["association_id"]), "Unexpected result order")
        check(Decimal(x["pvalue"]) == row["p_value"], "Reported P changed")
        check(Decimal(x["screen_pvalue"]) == p, "Reconstructed P changed")
        check(x["passes"] == str(p < CUTOFF).upper(), "Unexpected cutoff decision")
        for field in ("accession_id", "pubmed_id"):
            check(x[field] == str(row[field]), field)
        for field in ("efo_traits", "reported_trait", "snp_effect_allele"):
            check(json.loads(x[field + "_json"]) == row[field], field)
    actual_leads = [(r["variant_id"], int(r["associations"]), int(r["hits"]), int(r["pages"]))
                    for r in rows(result / "leads.tsv")]
    check(actual_leads == leads, "Unexpected lead summary")
    check([(r["variant_id"], r["association_id"]) for r in rows(result / "hits.tsv")] == hits,
          "GWAS Catalog v2 hits differ")
    return dict(pages=downloads, rows=len(actual), hits=len(hits), zero_p_recovered=recovered,
                by_variant={rs: dict(associations=n, hits=h, pages=k) for rs, n, h, k in leads})


SUPPLEMENT = "https://pmc-oa-opendata.s3.amazonaws.com/PMC10990933.1/41586_2024_7148_MOESM6_ESM.xlsx"
TABLE_SHA = "c33fae880d0ccdf7fea20154cf8168b3e3b0d029e8d39dec621260198736e862"


def compare_table5(raw, results):
    """Check the published rs12916 screen at the study-accession level."""
    import io
    import re
    import xml.etree.ElementTree as ET
    import zipfile

    check(hashlib.sha256(raw).hexdigest() == TABLE_SHA, "Unexpected study supplement")
    ns = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    study_rows = []
    leads = set()
    with zipfile.ZipFile(io.BytesIO(raw)) as workbook:
        shared = ET.fromstring(workbook.read("xl/sharedStrings.xml"))
        strings = ["".join(s.itertext()) for s in shared.iter(ns + "si")]
        with workbook.open("xl/worksheets/sheet5.xml") as stream:
            for _, row in ET.iterparse(stream):
                if row.tag != ns + "row":
                    continue
                cells = {}
                for cell in row.iter(ns + "c"):
                    column = re.sub("[0-9]", "", cell.get("r"))
                    if column in ("H", "AH"):
                        text = cell.findtext(ns + "v", "")
                        cells[column] = strings[int(text)] if cell.get("t") == "s" else text
                index = int(row.get("r"))
                if index == 2:
                    check(cells["H"] == "Rsid" and "GWAS catalog p<5E-08" in cells["AH"],
                          "Study column definition changed")
                if index > 2 and cells.get("H"):
                    leads.add(cells["H"])
                    if cells["H"] == "rs12916" and cells["AH"] != "See above":
                        study_rows.append((index, cells["AH"]))
                row.clear()
    check(len(study_rows) == 1, "Ambiguous rs12916 entry")
    index, entry = study_rows[0]
    historical = set(re.findall(r"\((GCST[0-9]+)\)", entry))
    check(historical, "Missing Table 5 study accessions")
    current = {r["accession_id"] for r in rows(results / "hits.tsv") if r["variant_id"] == "rs12916"}
    return dict(source=SUPPLEMENT, sha256=TABLE_SHA, cell=f"AH{index}", variant="rs12916",
                ids_in_table5=sorted(leads.intersection(CURRENT)), distinct_leads=len(leads),
                historical_accessions=len(historical), current_accessions=len(current),
                common=len(historical.intersection(current)), historical_only=sorted(historical-current),
                current_only=len(current-historical))


def run(command, source, rscript, work, pages=None):
    def execute(mode, variants, folder=None):
        dest = work / mode
        query = work / (mode + ".tsv")
        query.write_text("variant_id\n" + "\n".join(variants) + "\n", encoding="utf-8")
        args = [*command, "lookup", "--input", query, "--source", mode, "--out", dest]
        if folder:
            args.extend(["--archive", folder])
        subprocess.run(args, cwd=work, check=True)
        return dest

    return dict(legacy=compare_v1(source, rscript, work, execute),
                catalog_v2=compare_v2(pages, execute))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("archive", type=Path, help="gwasrapidd_0.99.14.tar.gz from CRAN")
    parser.add_argument("rscript", type=Path)
    sources = parser.add_mutually_exclusive_group(required=True)
    sources.add_argument("--pages", type=Path, help="Directory containing the v2 response pages")
    sources.add_argument("--live", action="store_true", help="Query EBI for the three published rsIDs")
    parser.add_argument("--supplement", type=Path, help="Optional R034 Supplementary Tables XLSX")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as scratch:
        cmd = ["java", "-jar", args.jar.resolve(), "gwasrapidd", "--no-config", "--no-log"]
        report = run(cmd, args.archive.resolve(), args.rscript.resolve(), Path(scratch),
                     args.pages.resolve() if args.pages else None)
        if args.supplement:
            mode = "live-v2" if args.live else "replay-v2"
            report["study"] = compare_table5(args.supplement.read_bytes(), Path(scratch) / mode)
    print(json.dumps(report, indent=2))
