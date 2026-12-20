"""Audit P077 Supplementary Table 4 as published summaries. No participant-level inputs."""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import re
import xml.etree.ElementTree as ET
import zipfile

SOURCE = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12807864.1/41588_2025_2397_MOESM4_ESM.xlsx"
SHA256 = "39e20abc93cea66a99cf2eab548179f02d5dddb81aa68fda3cf8111b03785a3e"


def check(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("Expected the unchanged P077 supplementary workbook at " + SOURCE)
    with zipfile.ZipFile(io.BytesIO(raw)) as book:
        names = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        if names[4].get("name") != "ST 4 - GWAS Loci":
            raise ValueError("Unexpected Table 4 position")
        strings = ["".join(t.itertext()) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        doc = ET.fromstring(book.read("xl/worksheets/sheet5.xml"))
    results = []
    for row in doc.findall(".//{*}sheetData/{*}row"):
        data = {}
        for cell in row.findall("{*}c"):
            value = cell.findtext("{*}v", "")
            if value:
                data[re.sub("[0-9]+", "", cell.get("r"))] = strings[int(value)] if cell.get("t") == "s" else value
        if row.get("r") == "1":
            if [data[k] for k in "ADEHJKLN"] != ["SNP", "ALLELE1", "ALLELE0", "BETA", "CHISQ", "P",
                                                  "GWASTrait", "GlobalLocusID"] or data["I"] != "SE":
                raise ValueError("Unexpected summary-statistic header")
        if data.get("L") != "as_metal":
            continue
        beta, se, chisq, p = (float(data[k]) for k in "HIJK")
        if not all(math.isfinite(x) for x in (beta, se, chisq, p)) or se <= 0 or not 0 < p <= 1:
            raise ValueError("Invalid statistic in workbook row " + row.get("r"))
        z = beta / se
        calculated = math.erfc(abs(z) / math.sqrt(2))
        results.append(dict(row=int(row.get("r")), marker=data["A"], locus=data["N"],
                            alleles=[data["D"], data["E"]], beta=beta, se=se,
                            reported_chisq=chisq, calculated_chisq=z*z,
                            reported_p=p, calculated_p=calculated,
                            delta_log10_p=math.log10(calculated)-math.log10(p)))
    if len(results) != 92 or any(len({r[key] for r in results}) != 92 for key in ("marker", "locus")):
        raise ValueError("Incomplete or duplicated P077 locus list")
    changes = [r["marker"] for r in results if (r["reported_p"] < 5e-8) != (r["calculated_p"] < 5e-8)]
    return dict(source=SOURCE, sha256=SHA256, scope="Published aggregate arithmetic only",
                rows=len(results), indels=[r["marker"] for r in results if any(len(a)>1 for a in r["alleles"])],
                reported_significant=sum(r["reported_p"] < 5e-8 for r in results),
                recalculated_significant=sum(r["calculated_p"] < 5e-8 for r in results),
                threshold_changes=changes,
                largest_abs_delta_log10_p=max(results, key=lambda r: abs(r["delta_log10_p"]))["marker"],
                results=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    try:
        report = check(args.workbook)
        with args.report.open("x", encoding="utf-8") as target:
            json.dump(report, target, allow_nan=False, indent=2)
            target.write("\n")
    except FileNotFoundError as error:
        parser.exit(3, f"SKIP3. {error}. Restore the original workbook and check the output directory.\n")
    except (OSError, ValueError) as error:
        parser.exit(2, f"FAIL2. {error}. Check the input and choose a new report file.\n")
    print("P077 published rows", report["rows"], "threshold changes", report["threshold_changes"])
    print("WARNING. Retain the published P values. This audit cannot recover the original cohort fits.")
