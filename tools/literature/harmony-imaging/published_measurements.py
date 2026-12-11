"""Read published P113 per-nucleus intensities and compare P220 lipid-assay source summaries."""
import argparse
from collections import defaultdict
import csv
from decimal import Decimal
import hashlib
import json
import math
from pathlib import Path
import re
from statistics import median
import xml.etree.ElementTree as ET


PANELS = {
    "ED1a": (7, ["Treatment", "Timepoint"], "Intensity", 6000),
    "ED4a": (8, ["Treatment", "Timepoint"], "Intensity", 6000),
    "ED7b": (10, ["Cell", "Tx"], "Alexa.568.Mean", 19055),
    "ED9b-GFP": (11, ["Treatment", "Replicates"], "Intensity.A488_bg.Mean..GFP", 12000),
    "ED9b-ALFA": (11, ["Treatment", "Replicates"], "Intensity.A647_bg.Mean..ALFA", 12000),
}


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def summarize_nuclei(raw):
    profiles = {}
    for panel, (number, group_by, metric, expected) in PANELS.items():
        path = raw / f"P113-MOESM{number}.txt"
        groups = defaultdict(list)
        with path.open(encoding="utf-8", newline="") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                group = tuple(row[k] for k in group_by)
                value = float(row[metric])
                if not all(group) or not math.isfinite(value):
                    raise ValueError("Missing group or nonfinite source measurement")
                groups[group].append(value)
        total = sum(map(len, groups.values()))
        if total != expected:
            raise ValueError(f"{panel}: unexpected number of rows")
        summaries = []
        for group, values in sorted(groups.items()):
            summed = math.fsum(values)
            summaries.append(dict(group=dict(zip(group_by, group)), n=len(values), missing=0, sum=summed,
                                  mean=summed/len(values), median=median(values), min=min(values), max=max(values)))
        profiles[panel] = dict(source=path.name, group_by=group_by, metric=metric, observations=total, groups=summaries)
    return profiles


def two_sided_t(t, dof):
    # A Student t integral transformed by t = sqrt(dof) * tan(theta).
    def integral(power, upper):
        if power == 0:
            return upper
        if power == 1:
            return math.sin(upper)
        return (math.sin(upper) * math.cos(upper)**(power - 1)
                + (power - 1) * integral(power - 2, upper)) / power
    power = dof - 1
    return 1 - integral(power, math.atan(abs(t)/math.sqrt(dof))) / integral(power, math.pi/2)


def read_journal_table(path):
    import pymupdf
    with pymupdf.open(path) as pdf:
        page = pdf[17]
        words = page.get_text("words")
        if "Table S13:" not in page.get_text():
            raise ValueError("Wrong supplement page")
    lines = defaultdict(list)
    # The paper places each column in a separate text object. Group by physical baseline.
    for x, y, _, _, word, *_ in words:
        if 352 < y < 580:
            lines[round(y)].append((x, word))
    ordered = [[word for _, word in sorted(line)] for _, line in sorted(lines.items())]
    if ordered[0] != ["Cas9", "empty", "1", "-", "-"] or len(ordered) != 14:
        raise ValueError("Unexpected control or row count in printed Table S13")
    return ordered[1:]


def read_adipocyte(raw):
    ipynb = json.loads((raw / "P220-hwat.ipynb").read_bytes())
    compare_cell = ipynb["cells"][47]
    if "".join(compare_cell["source"]).strip() != "linreg_results":
        raise ValueError("Unexpected regression notebook cell")
    html = "".join(compare_cell["outputs"][0]["data"]["text/html"])
    table = ET.fromstring(html[html.index("<table"):html.index("</table>") + len("</table>")])
    header = [e.text for e in table.find("thead/tr").findall("th")][1:]
    notebook = {}
    for tr in table.find("tbody").findall("tr"):
        row = dict(zip(header, [e.text for e in tr.findall("td")], strict=True))
        gene = row["ko_gene"]
        if gene in notebook:
            raise ValueError("Repeated notebook condition")
        notebook[gene] = row
    printed = read_journal_table(raw / "P220-mmc1.pdf")
    comparisons = []
    for label, fold, n, p_string in printed:
        r = notebook[{"hWAT": "HWAT", "PPARG": "PPAR"}.get(label, label)]
        total = int(Decimal(r["n"]))
        fc = Decimal(r["beta_intercept"]) + Decimal(r["beta_is_ko"])
        p = Decimal(r["pval_is_ko"])
        rounded = lambda x, template: x.quantize(Decimal(1).scaleb(Decimal(template).as_tuple().exponent))
        if (total != int(n) or rounded(fc, fold) != Decimal(fold) or rounded(p, p_string) != Decimal(p_string)):
            raise ValueError(f"Published measurements differ from the archived regression: {label}")
        p_independent = two_sided_t(float(r["beta_is_ko"])/float(r["se_is_ko"]), total - 2)
        if not math.isclose(p_independent, float(p), rel_tol=1e-4):
            raise ValueError(f"Two-sided t cross-check from the rounded coefficient/SE differs: {label}")
        comparisons.append(dict(condition=label, paper_fc=fold, paper_n=total, paper_p=p_string,
                                author_fc=str(fc), author_p=str(p), independent_p_from_printed_beta_se=p_independent))
    text = "".join(ipynb["cells"][45]["outputs"][0]["text"])
    outlier = re.search(r"(?m)^\s*1\s+diff\s+SLTM\s+(\w+)\s+([.\d]+)\s+([.\d]+)\s*$", text)
    if not outlier or sum(r["paper_n"] == 11 for r in comparisons) != 1:
        raise ValueError("SLTM outlier record or post-exclusion sample size missing")
    return dict(source="journal PDF Table S13 on page 18, author notebook outputs in zero-based cells 45 and 47",
                baseline={"condition": "Cas9 empty", "fold_change": 1}, comparisons=comparisons,
                author_output_outlier=dict(condition="SLTM", well=outlier[1], fold_change=float(outlier[2]),
                                           cooks_distance=float(outlier[3])), raw_wells_refit=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("raw", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--inputs", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    for r in json.loads(args.inputs.read_bytes()):
        data = (args.raw / r["name"]).read_bytes()
        if (len(data), sha256(data)) != (r["bytes"], r["sha256"]):
            raise ValueError("Original reference bytes differ: " + r["name"])
    nuclei = summarize_nuclei(args.raw)
    result = dict(status="PASS", inputs_sha256=sha256(args.inputs.read_bytes()), P113=dict(
        source_rows=sum({v["source"]: v["observations"] for v in nuclei.values()}.values()), numeric_observations=sum(v["observations"] for v in nuclei.values()),
        group_metric_summaries=sum(len(v["groups"]) for v in nuclei.values()), panels=nuclei),
        P220=read_adipocyte(args.raw), P046="SKIPPED: underlying cell, nucleus and punctum data unavailable")
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
