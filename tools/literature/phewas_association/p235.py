"""Check public P235 summary statistics. No genotype or individual records are used."""
import argparse
import hashlib
import io
import json
import math
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11344006.1/mmc2.xlsx"
SHA = "e3a9d79048b01e3f5bc252115cec1c1d27d29323e602338891529dcc61ce5aee"
CUTOFF = 2.7e-5


def rows(book, index, strings):
    with book.open(f"xl/worksheets/sheet{index}.xml") as src:
        for _, row in ET.iterparse(src, events=["end"]):
            if not row.tag.endswith("}row"):
                continue
            line = {}
            for cell in row.findall("{*}c"):
                value = cell.findtext("{*}v")
                if value is not None:
                    key = re.sub("[0-9]", "", cell.get("r"))
                    line[key] = strings[int(value)] if cell.get("t") == "s" else value
            row.clear()
            if line:
                yield line


def wald(beta, se):
    return math.erfc(abs(beta) / se / math.sqrt(2))


def check(book, index, strings):
    source = rows(book, index, strings)
    assert "PheWAS" in next(source)["A"]
    header = next(source)
    assert [header[k] for k in "ABCDEFGHIJK"] == [
        "phenotype", "snp", "covariates", "beta", "SE", "OR", "p", "type", "n_total", "n_cases", "n_controls"]
    seen = set()
    sig = changed = outside = 0
    sensitivity_exceptions = []
    negative = negative_seven_places = 0
    max_p = max_or = 0.0
    # S20 and S21 display reduced precision. Check the interval implied by rounding
    # each of beta, SE, odds ratio and p to eight places after the decimal point.
    half = 5e-9 if index in (20, 21) else 0
    for row in source:
        assert row["H"] == "logistic" and row["A"] not in seen
        seen.add(row["A"])
        n, cases, controls = (int(row[k]) for k in "IJK")
        assert cases + controls == n and min(cases, controls) > 0
        beta, se, odds, p = (float(row[k]) for k in "DEFG")
        assert all(map(math.isfinite, [beta, se, odds, p])) and se > half and odds > 0 and 0 <= p <= 1
        got = wald(beta, se)
        max_p = max(max_p, abs(got - p))
        max_or = max(max_or, abs(math.exp(beta) - odds))
        sig += p < CUTOFF
        changed += (got < CUTOFF) != (p < CUTOFF)
        tol = half + 1e-12
        p_lo = wald(abs(beta) + half, se - half)
        p_hi = wald(max(0., abs(beta) - half), se + half)
        if not (p_lo - tol <= p <= p_hi + tol and math.exp(beta - half) - tol <= odds <= math.exp(beta + half) + tol):
            outside += 1
        if beta < 0:
            negative += 1
            negative_seven_places += abs(beta - round(beta, 7)) <= 1e-14
        # A sensitivity analysis only. The original formatting procedure is unknown.
        radius = 10 * half if beta < 0 else half
        lo = wald(abs(beta) + radius, se - half)
        hi = wald(max(0., abs(beta) - radius), se + half)
        if not (lo - tol <= p <= hi + tol and math.exp(beta - radius) - tol <= odds <= math.exp(beta + radius) + tol):
            sensitivity_exceptions.append(dict(phenotype=row["A"], beta=beta, se=se, odds=odds, p=p))
    assert seen
    return dict(rows=len(seen), below_reported_cutoff=sig, changed_decisions=changed, max_abs_p_error=max_p,
                max_abs_or_error=max_or, outside_rounding_bounds=outside, negative=negative,
                negative_at_seven_places=negative_seven_places, sensitivity_exceptions=sensitivity_exceptions)


def audit(data):
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Wrong P235 workbook")
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        names = [s.get("name") for s in ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")]
        assert names == ["S" + str(i) for i in range(1, 22)]
        strings = ["".join(t.text or "" for t in x.findall(".//{*}t"))
                   for x in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        reports = {names[i-1]: check(book, i, strings) for i in range(7, 22)}
    totals = {key: sum(d[key] for d in reports.values())
              for key in ("rows", "below_reported_cutoff", "changed_decisions", "outside_rounding_bounds")}
    return dict(url=URL, sha256=SHA, doi="10.1016/j.ajhg.2024.06.007", cutoff=CUTOFF,
                scope="Arithmetic from published coefficients and standard errors only. Rows can overlap across sheets.",
                totals=totals, sheets=reports)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workbook", type=Path)
    args = parser.parse_args()
    if args.workbook:
        payload = args.workbook.read_bytes()
    else:
        with urllib.request.urlopen(URL, timeout=90) as response:
            payload = response.read()
    print(json.dumps(audit(payload), indent=2))
