# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit R051's reported mixture estimates and UKB chrX height prior comparison."""
import csv
from decimal import Decimal
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import re
import xml.etree.ElementTree as ET
from zipfile import ZipFile

import pypdf


_SHA = {
    "PMC12256796.1.xml": "5968498f6482b60002fcaa7fd65a4b2ccca894eb091afde15841ad88cd0529b0",
    "mmc1.pdf": "b8a2d006888ef1cf889f852b10dd1f0b68397d85998063f2058126cf2188d9f5",
    "mmc2.xlsx": "75e71a8148cad8f4c12a68a9a07af6ccc420a0afe1dff92c67dee75baf2f0ad5",
}
_NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
_LABELS = {"p[0]": "null", "p[1]": "female-biased", "p[2]": "equal",
           "p[3]": "male-biased", "sigmasq": "non-zero effect variance"}
_PRIORS = ("unif(0,1)", "inv_gamma(0.001,0.001)", "inv_gamma(1,1)")
_STATS = ("mean", "q025", "q50", "q975", "n_eff", "rhat")


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _read(refs, name):
    raw = (refs / name).read_bytes()
    _check(sha256(raw).hexdigest() == _SHA[name], f"Restore the pinned R051 source {name}")
    return raw


def _text(node):
    return " ".join("".join(node.itertext()).split())


def _methods(article, doc):
    ids = {n.get("pub-id-type"): _text(n) for n in article.iter("article-id")}
    _check(ids.get("doi") == "10.1016/j.ajhg.2025.04.004" and ids.get("pmid") == "40359939"
           and ids.get("pmcid-ver") == "PMC12256796.1", "Check R051 identifiers")
    body = _text(article.find("body"))
    for phrase in ("null effect (M0), female-biased effect (M1), equal effect (M2), and male-biased effect (M3)",
                   "STAN (version 2.21.0)", "Dirichlet(1/4, 1/4, 1/4, 1/4)", "Uniform(0,1)"):
        _check(phrase in body, f"Check R051 methods for {phrase}")
    # Plain itertext() drops MathML radicals. M92 sets alpha to sqrt(2).
    _check(article.findtext(".//{*}math[@id='M92']/{*}mrow/{*}msqrt/{*}mn") == "2",
           "Check R051 model alpha = sqrt(2)")
    _check(len(doc.pages) == 54, "Check R051 supplement pagination")
    methods = "".join(doc.pages[8].extract_text().split())
    for phrase in ("Inverse-Gamma(1,1),Inverse-Gamma(0.001,0.001)andUniform(0,1).",
                   "heightforchrXvariants.", "ELPD-LOO)foreachpriorwith“loo”Rpackage",
                   "ELPD-LOOwasthehighestforUniform(0,1)"):
        _check(phrase in methods, f"Check R051 supplement p. 9 for {phrase}")
    caption = " ".join(doc.pages[37].extract_text().split())
    _check(all(s in caption for s in ("Figure S20.", "unif(0,1) prior has the highest ELPD-LOO",
                                     "Numeric values are reported in Tables S11 and S12.")),
           "Check the Figure S20 caption on p. 38")


def _table10(raw):
    # Preserve the worksheet's numeric strings, including exponent notation and precision.
    with ZipFile(BytesIO(raw)) as book:
        workbook = ET.fromstring(book.read("xl/workbook.xml"))
        sheet = workbook.find(f".//{_NS}sheet[@name='Table S10']")
        _check(sheet is not None and sheet.get("sheetId") == "18", "Check Table S10 worksheet")
        shared = ["".join(n.text or "" for n in s.iter(_NS + "t"))
                  for s in ET.fromstring(book.read("xl/sharedStrings.xml"))]
        tab = ET.fromstring(book.read("xl/worksheets/sheet6.xml"))
    rows, fits = [], {}
    for row in tab.find(_NS + "sheetData"):
        i = int(row.get("r"))
        if i < 3:
            continue
        cells = {}
        for cell in row.findall(_NS + "c"):
            v = cell.findtext(_NS + "v")
            if v is not None:
                cells[cell.get("r")] = shared[int(v)] if cell.get("t") == "s" else v
        _check(list(cells) == [f"{col}{i}" for col in "ABCDEFGHIJKL"], f"Check Table S10 row {i}")
        if i == 3:
            _check(list(cells.values()) == "trait parameter chr.type mean se_mean sd 2.5% 50% 97.5% n_eff Rhat Data".split(),
                   "Check Table S10 header")
            continue
        trait, param, region, mean, mcse, sd, low, mid, high, ess, rhat, cohort = cells.values()
        fit = fits.setdefault((cohort, region, trait), {})
        _check(param in _LABELS and param not in fit, f"Unexpected Table S10 parameter at row {i}")
        _check(0 <= Decimal(low) <= Decimal(mid) <= Decimal(high) <= 1 and 0 <= Decimal(mean) <= 1
               and min(map(Decimal, (mcse, sd, ess, rhat))) > 0, f"Check Table S10 estimates at row {i}")
        record = dict(source_row=i, trait=trait, cohort=cohort, region=region, parameter=param,
                      component=_LABELS[param], mean=mean, se_mean=mcse, sd=sd, q025=low, q50=mid,
                      q975=high, n_eff=ess, rhat=rhat)
        rows.append(record)
        fit[param] = record
    _check(len(rows) == 510 and len(fits) == 102, "Check Table S10 coverage")
    for cohort, size in (("UKB", 48), ("FinnGen", 3)):
        x, auto = [{t for c, r, t in fits if (c, r) == (cohort, region)} for region in ("chrX", "autosomes")]
        _check(x == auto and len(x) == size, f"Check Table S10 {cohort} traits")
    for key, fit in fits.items():
        _check(fit.keys() == _LABELS.keys(), f"Incomplete Table S10 fit {key}")
        total = sum(Decimal(v["mean"]) for k, v in fit.items() if k != "sigmasq")
        _check(abs(total - 1) < Decimal("1e-12"), f"Check Table S10 mixture proportions {key}")
    return rows, fits


def _pdf_rows(doc, page, header, width):
    text = " ".join(doc.pages[page - 1].extract_text().split())
    _check(text.count(header) == 1, f"Check R051 supplement header on p. {page}")
    body = text.split(header)[1].split(" Table S13.")[0]
    values = body.replace("unif (", "unif(").replace("inv_gamma (", "inv_gamma(").split()
    _check(len(values) % width == 0, f"Check R051 supplement columns on p. {page}")
    return [values[i:i + width] for i in range(0, len(values), width)]


def _table11(doc, height):
    raw = _pdf_rows(doc, 49, "prior_param parameter mean 2.5% 50% 97.5% N_eff Rhat ", 8)
    params = ("p[0]", "p[1]", "p[2]", "p[3]", "sigmasq[1]")
    _check([r[:2] for r in raw] == [[p, name] for p in _PRIORS for name in params], "Check Table S11 keys")
    rows = []
    for prior, param, *stats in raw:
        record = dict(prior=prior, parameter=param, **dict(zip(_STATS, stats)))
        _check(all(Decimal(v).is_finite() for v in stats), "Check Table S11 values")
        # Compare all 30 statistics at S11's printed precision, including variance in scientific notation.
        if prior == _PRIORS[0]:
            source = height["sigmasq" if param == "sigmasq[1]" else param]
            for key in _STATS:
                printed = Decimal(record[key])
                _check(Decimal(source[key]).quantize(printed) == printed, f"S10/S11 mismatch {param} {key}")
        rows.append(record)
    return rows


def _table12(doc):
    raw = _pdf_rows(doc, 50, "prior_param elpd_diff (SE) elpd_loo (SE) p_loo (SE) looic (SE) ", 9)
    _check(tuple(r[0] for r in raw) == _PRIORS, "Check Table S12 priors")
    rows = []
    for prior, *stats in raw:
        record = dict(prior=prior)
        for i, key in enumerate(("elpd_diff", "elpd_loo", "p_loo", "looic")):
            value, se = stats[2*i:2*i + 2]
            _check(Decimal(value).is_finite() and re.fullmatch(r"\(\d+(?:\.\d+)?\)", se), "Check Table S12")
            record[key], record["se_" + key] = value, se[1:-1]
        rows.append(record)
    best = max(Decimal(row["elpd_loo"]) for row in rows)
    _check(best == Decimal(rows[0]["elpd_loo"]), "Unexpected best prior in Table S12")
    for row in rows:
        # The three independently rounded terms each contribute at most 0.05.
        elpd = Decimal(row["elpd_loo"])
        _check(abs(elpd - best - Decimal(row["elpd_diff"])) <= Decimal("0.15")
               and abs(2*elpd + Decimal(row["looic"])) <= Decimal("0.15")
               and abs(2*Decimal(row["se_elpd_loo"]) - Decimal(row["se_looic"])) <= Decimal("0.15"),
               f"Check Table S12 rounding for {row['prior']}")
    return rows


def prepare(refs: Path, dest: Path) -> dict:
    """Export Table S10 and return the published comparisons, without refitting or digitizing plots."""
    _check(pypdf.__version__ == "6.12.0", "Use pypdf 6.12.0 for the pinned supplement extraction")
    article = ET.fromstring(_read(refs, "PMC12256796.1.xml"))
    doc = pypdf.PdfReader(BytesIO(_read(refs, "mmc1.pdf")))
    _methods(article, doc)
    rows, fits = _table10(_read(refs, "mmc2.xlsx"))
    height = fits["UKB", "chrX", "height"]
    summary = dict(
        table10=dict(rows=len(rows), fits=len(fits), traits_per_region=dict(UKB=48, FinnGen=3),
                     height_ukb_chrx_rows=[v["source_row"] for v in height.values()],
                     rows_rhat_ge_1_01=sum(Decimal(r["rhat"]) >= Decimal("1.01") for r in rows),
                     rows_n_eff_lt_400=sum(Decimal(r["n_eff"]) < 400 for r in rows)),
        comparison="UKB chrX height, prior on non-zero effect variance, Figure S20 and Tables S11-S12",
        weight_prior="Dirichlet(1/4, 1/4, 1/4, 1/4)", preferred_prior=_PRIORS[0],
        table11=_table11(doc, height), table12=_table12(doc),
        limitations=[
            "Table S10 diagnostics count parameter rows, with no exclusions. se_mean is Monte Carlo SE.",
            "Table S11 reports posterior quantiles. Table S12 reports SEs including paired ELPD difference SEs.",
            "The inverse-gamma(1,1) ELPD difference is printed as -547.5. Rounded totals give -547.6.",
            "These summaries lack pointwise log likelihood draws and cannot independently reproduce the loo run.",
        ])
    with (dest / "published.tsv").open("x", encoding="utf-8", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return summary
