#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""R047 table-driven model checks using public source bytes and synthetic samples only."""
import argparse
from collections import Counter
import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
import urllib.error
import urllib.request
from xml.etree import ElementTree as ET
import zipfile


# The adjacent verifier supplies the study URL, S14 pin and shared digest routine.
STUDY = runpy.run_path(str(Path(__file__).resolve().parents[1] / "ukb-collapse-meta" / "verify_study.py"))
BASE = STUDY["BASE"]
S = STUDY["NS"]
W = "{http://schemas.openxmlformats.org/wordprocessingml/2006/main}"
PINS = {
    1: (1559385, "6321a014eb442239930e6ccc830256e4cf351950671a9c5f0c484a9b286d4b13"),
    3: (78187, "205b8f7a28489445d731c4217f1ffb0f839c4f52200a35dda40840605dd23416"),
    4: (11545637, "4f4378c1839bcde87b58fa3d1ebd95f60bdcfa36d8cb8de14fc58a33ae4892ad"),
    5: (39022, "ae0ca37b96daa11f56d7baaeeaaf4614212f360bfe38f878e9db65071eddf7fa"),
    6: (14091, "56f6da9674628e305bf505a48ff12bb19bd31d8840bb19b581b7729c41ac5219"),
    7: STUDY["SOURCES"][12][1:],
    8: STUDY["SOURCES"][14][1:],
    9: (727542, "9d83a9eac9b79ef414c06f092a009bb1e29024cf97803b70ecedaacfd6a4a862"),
    10: (181714, "8256c32088f4c4ccc69ae590f3dc497922e463b005ddbca731dc564f58897f0c"),
    11: (85204, "93690f68ca120abe3353f0fe86ece9a81e49d04bf0d50458676e566fc8c4b197"),
}
NS = "http://www.w3.org/1999/xlink"
D = Decimal
EPS = D(".00000001")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def download(report, url, length, digest):
    name = url.rsplit("/", 1)[1]
    if report.get("_refs") is None:
        with urllib.request.urlopen(url, timeout=90) as response:
            data = response.read(length + 1)
    else:
        with (report["_refs"] / name).open("rb") as stream:
            data = stream.read(length + 1)
    require(len(data) == length and hashlib.sha256(data).hexdigest() == digest, f"Source changed: {name}")
    report["sources"][name] = dict(url=url, bytes=length, sha256=digest)
    return data


def book(index, report):
    suffix = ".docx" if index == 1 else ".xlsx"
    raw = download(report, BASE + str(index) + "_ESM" + suffix, *PINS[index])
    return zipfile.ZipFile(io.BytesIO(raw))


def text(element):
    return " ".join("".join(t.text or "" for t in element.iter(W + "t")).split())


def methods(report):
    with book(1, report) as z:
        doc = ET.fromstring(z.read("word/document.xml"))
    paragraphs = [text(p) for p in doc.iter(W + "p")]
    require("61 genes" in paragraphs[238] and "S22" in paragraphs[238]
            and paragraphs[1809].startswith("Table S22") and "separate Excel" in paragraphs[1809],
            "Recheck S22 and the list of caution genes")
    table, = [t for t in doc.iter(W + "tbl") if text(t).startswith("Collapsing model")]
    rows = [[text(c) for c in row.findall(W + "tc")] for row in table.findall(W + "tr")]
    require(len(rows) == 23 and paragraphs[1493].startswith("Table S13"), "Check S13 layout")
    definitions = {}
    for line in (1497, 1499, 1500, 1501, 1502):
        label, terms = paragraphs[line - 1].split(": ")
        definitions[label] = terms.split(", ")
    require([len(v) for v in definitions.values()] == [1, 11, 2, 18, 3], "Check consequence lists")
    report["S13"] = dict(consequence_counts={k: len(v) for k, v in definitions.items()}, model_rows=19)
    return rows, definitions


def worksheet(z, shared, index):
    rows = ET.fromstring(z.read(f"xl/worksheets/sheet{index}.xml")).iter(S + "row")
    for row in rows:
        values = {}
        for cell in row.iter(S + "c"):
            val = cell.findtext(S + "v")
            if val is not None:
                key = re.match("[A-Z]+", cell.attrib["r"])[0]
                values[key] = shared[int(val)] if cell.get("t") == "s" else val
        yield values


def evidence(report, models):
    url = BASE.rsplit("/", 1)[0] + "/PMC12443626.1.xml"
    article = ET.fromstring(download(report, url, 199596,
                                     "172605c82458a985adda4641543cef493468794378f9c8d41a395a856b1ab175"))
    listed = {el.attrib.get("{" + NS + "}href", "") for el in article.iter("media")}
    require({name for name in listed if name.endswith(".xlsx")} ==
            {BASE.rsplit("/", 1)[1] + str(i) + "_ESM.xlsx" for i in range(3, 12)}, "Recheck workbook list")
    inventory, found = {}, set()
    for i in range(3, 12):
        with book(i, report) as z:
            sheet_names = [s.attrib["name"] for s in ET.fromstring(z.read("xl/workbook.xml")).iter(S + "sheet")]
            inventory[str(i)] = sheet_names
            if i not in (8, 10):
                continue
            shared = ["".join(c.itertext()) for c in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(S + "si")]
            for sheet in ("Binary", "Quantitative"):
                rows = worksheet(z, shared, sheet_names.index(sheet) + 1)
                if i == 10:
                    next(rows)
                header = next(rows)
                counts = {k: Counter() for k, field in header.items() if field.startswith("model.")}
                n = 0
                for row in rows:
                    n += 1
                    for k, cnt in counts.items():
                        raw = row[k]
                        cnt[raw] += 1
                        if raw == "NA":
                            continue
                        field = header[k][6:]
                        prefix = {"5UTR": "UTR5", "3UTR": "UTR3", "UTR_combined": "UTR",
                                  "CDS_UTR_combined": "CDS_UTR"}.get(field, "CDS")
                        label = {"ptv5pcnt": "ptv5pct", "URmtr": "Urmtr", "URcadd5": "Urcadd5",
                                 "flex": "Flex", "flexindel": "Flexindel"}.get(raw, raw)
                        found.add(prefix + "." + ("ptv_" if prefix == "CDS_UTR" else "") + label)
                expect = (222, 1137) if i == 8 else (135, 327)
                require(n == expect[sheet == "Quantitative"] and len(counts) == (2 if i == 8 else 6),
                        "Unexpected model columns or row count")
                report["S14" if i == 8 else "S16"][sheet] = {
                    "rows": n, "reported_labels": {header[k]: cnt for k, cnt in counts.items()}}
    require(found == models, f"Check model names against S14 and S16: {found ^ models}")
    require(not any(re.search(r"caution|S22|table ?22", s, re.I) for lst in inventory.values() for s in lst),
            "Recheck the workbook inventory for S22")
    report["S22"] = dict(genes_reported=61, workbook_sheets_by_attachment=inventory,
                         status="No separate S22 workbook or named caution sheet found in the PMC edition. "
                                "No study caution list was applied. Supply an independently confirmed list.")
    report["distinct_mapped_labels"] = len(found)

def rates(field):
    return [D(value) / 100 for value in re.findall(r"([\d.]+)%", field)]


def rules(table, labels):
    # Each branch of a union has its own consequence and threshold list.
    utr = labels["UTR"]
    groups = {"Synonymous": labels["Synonymous"], "Non-synonymous": labels["Nonsynonymous"],
              "Missense": labels["Missense"], "PTV": labels["PTV"]}
    for i, row in enumerate(table):
        if i < 2 or len(row) == 1:
            continue
        name, gnomad, cohort, quality, consequence, scores = row
        name = name.split("(")[0].strip()
        g = rates(gnomad)
        m = rates(cohort)
        qc = rates(quality)
        active = {}
        if "REVEL" in scores:
            active["revel"] = D(re.search(r"REVEL ≥ ([\d.]+)", scores)[1])
        if "MTR" in scores:
            active["mtr"], active["gene_mtr"] = map(D, re.findall(r"≤ (\d+)th", scores))
        if "CADD" in scores:
            active["cadd"] = D(re.search(r"CADD > (\d+)", scores)[1])
        if "homozygous" in gnomad:
            active["hom"] = int(re.search(r"(\d+) homozygous", gnomad)[1])
        if i == 11:
            yield "CDS." + name, groups["PTV"], dict(active, pop=g[0], maf=m[0], qc=qc[0])
            yield "CDS." + name, groups["Missense"], dict(active, glob=g[1], pop=g[2], maf=m[1], qc=qc[0])
        elif i >= 21:
            label = "CDS_UTR.ptv_" + ("UR" if "URUTR" in name else "Flex")
            yield label, groups["PTV"], dict(pop=g[0], maf=m[0], qc=qc[0])
            limits = dict(glob=g[1], maf=m[1], qc=qc[1])
            if len(g) == 3:
                limits["pop"] = g[2]
            yield label, utr, dict(limits, utr=True)
        else:
            active.update(maf=m[0], qc=qc[0])
            if "popmax" in gnomad:
                active["pop"] = g[-1]
            if "popmax" not in gnomad or len(g) == 2:
                active["glob"] = g[0]
            if i < 13:
                yield "CDS." + name, groups[consequence], active
            else:
                for prefix, allowed in (("UTR5", utr[:2]), ("UTR3", utr[2:]), ("UTR", utr)):
                    yield prefix + "." + name, allowed, dict(active, utr=True, indel="indel" in name)


def eligible(value, limits):
    if limits.get("utr") and value["overlap"] or limits.get("indel") and value["kind"] != "INDEL":
        return False
    for field in ("glob", "pop", "hom", "maf", "qc"):
        if field in limits and value[field] > limits[field]:
            return False
    if "revel" in limits and value["revel"] < limits["revel"]:
        return False
    if "cadd" in limits and value["cadd"] <= limits["cadd"]:
        return False
    if "mtr" in limits and min(value[key] - limits[key] for key in ("mtr", "gene_mtr")) > 0:
        return False
    return True


def boundaries(allowed, limits):
    # All caps are inclusive, REVEL is a lower bound, CADD is a strict lower bound.
    point = dict(glob=D(0), pop=D(0), hom=0, maf=D(0), qc=D(0), revel=D(1), mtr=D(0),
                 gene_mtr=D(0), cadd=D(10), overlap=0, kind="INDEL" if limits.get("indel") else "SNV")
    point.update((k, cap) for k, cap in limits.items() if k in point)
    if "cadd" in limits:
        point["cadd"] += EPS
    if "glob" not in limits:
        point["glob"] = point["pop"] / 2
    if "pop" not in limits:
        point["pop"] = point["glob"]
    for consequence in allowed:
        yield consequence, point, True
    for key, cap in limits.items():
        sample = point.copy()
        if key == "hom":
            sample[key] += 1
        elif key == "revel":
            sample[key] -= EPS
        elif key == "cadd":
            sample[key] = cap
        elif key in ("mtr", "gene_mtr"):
            sample[key] += EPS
            yield allowed[0], sample.copy(), True  # The other percentile still passes.
            sample.update(mtr=limits["mtr"] + EPS, gene_mtr=limits["gene_mtr"] + EPS)
        elif key == "utr":
            sample["overlap"] = 1
        elif key == "indel":
            if not cap:
                continue
            sample["kind"] = "SNV"
        elif key == "glob" and point["glob"] == point["pop"] and "pop" in limits:
            continue  # Both global and popmax have the same cap.
        else:
            sample[key] += EPS
            sample["pop"] = max(sample["pop"], sample["glob"])
        yield allowed[0], sample, False
    if "glob" in limits and "pop" in limits and limits["glob"] == limits["pop"]:
        yield allowed[0], dict(point, glob=point["glob"] + EPS, pop=point["pop"] + EPS), False


SAMPLES = "sample ancestry wes wgs freemix ccds10 sex_match phenotype"
VARIANTS = ("gene variant chrom consequence kind gnomad_global gnomad_popmax gnomad_hom ukb_maf "
            "qc_fail revel mtr_percentile gene_mtr_percentile cadd cds_overlap")
GENOTYPES = "gene variant sample genotype"
ANCESTRIES = ("AFR", "NFE")


def plain(value):
    return format(value, "f") if isinstance(value, D) else str(value)


def save(folder, data):
    folder.mkdir()
    for name, (columns, rows) in data.items():
        with (folder / (name + ".tsv")).open("x", encoding="utf-8", newline="") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(columns.split())
            writer.writerows(map(plain, row) for row in rows)


def fixtures(specs):
    samples = [(a + str(i), a, 1, 1, "0.01", "0.95", 1, int(i < 6))
               for a in ANCESTRIES for i in range(12)]
    variants, genotypes = [], []
    passing, counts = {}, Counter()
    checks = {}
    for target, allowed, limits in specs:
        for term, v, expected in boundaries(allowed, limits):
            key = f"V{len(variants):04d}"
            variants.append(["TEST", key, "1", term] + [v[col] for col in
                             ("kind", "glob", "pop", "hom", "maf", "qc", "revel", "mtr",
                              "gene_mtr", "cadd", "overlap")])
            masks = {name for name, terms, bounds in specs if term in terms and eligible(v, bounds)}
            require((target in masks) == expected, f"Source boundary conflict at {key} for {target}")
            counts["positive" if expected else "negative"] += 1
            checks[key] = masks
            # Two shared carriers ensure informative case-control tables. Other carriers vary by model.
            for a in ANCESTRIES:
                extra = (1 if a == "NFE" else 7) + len(variants) % 4
                for sample in sorted(a + str(i) for i in (0, 6, extra)):
                    genotypes.append(("TEST", key, sample, 2))
                    for mask in masks:
                        passing.setdefault((mask, a), set()).add(sample)
    tables = {}
    for (mask, ancestry), carriers in passing.items():
        cases = sum(int(s[len(ancestry):]) < 6 for s in carriers)
        controls = len(carriers) - cases
        tables["WGS." + mask, ancestry] = (cases, 6 - cases, controls, 6 - controls)
    require(len(tables) == 62, "At least one model or ancestry lacks passing annotations")
    data = {"samples": (SAMPLES, samples), "variants": (VARIANTS, variants), "genotypes": (GENOTYPES, genotypes)}
    return data, checks, tables, counts

def rows(path, header):
    require(path.is_file(), f"Missing result {path.name}")
    with path.open(encoding="utf-8", newline="") as stream:
        table = csv.reader(stream, delimiter="\t")
        require(next(table, []) == header.split(), f"Check {path.name} header")
        for n, row in enumerate(table, 2):
            require(len(row) == len(header.split()) and all(row), f"Invalid {path.name} row {n}")
            yield row


def compare(dest, masks, checks, tables):
    status = json.loads((dest / "analysis-status.json").read_bytes())
    require(status["exit_code"] == 0 and (dest / "WARNINGS.md").is_file(), "Check carrier status")
    seen = set()
    passed = Counter()
    for gene, variant, model, decision in rows(dest / "models.tsv", "gene variant model status"):
        require(gene == "TEST" and variant in checks and model in masks
                and (variant, model) not in seen, f"Unexpected or repeated model row {variant} {model}")
        seen.add((variant, model))
        target = model in checks[variant]
        require((decision == "PASS") == target, f"Model mismatch at {variant} {model}: {decision}, expected pass={target}")
        if target:
            passed[model] += 1
    require(len(seen) == len(masks) * len(checks), "Incomplete model assignments")
    output = {}
    header = "trait gene mask ancestry case_carriers case_noncarriers control_carriers control_noncarriers"
    for trait, gene, mask, ancestry, *values in rows(dest / "binary.tsv", header):
        key = mask, ancestry
        require(trait == "T" and gene == "TEST" and key not in output and key in tables,
                f"Unexpected or repeated binary group {key}")
        output[key] = tuple(map(int, values))
        require(output[key] == tables[key], f"Carrier counts differ for {key}: {output[key]} vs {tables[key]}")
    require(output == tables, "Missing carrier tables")
    return dict(model_decisions=len(seen), passing=sum(passed.values()), passed_per_mask=passed,
                ancestry_tables=len(output), count_cells=4 * len(output))


def run(args):
    require(not args.out.exists() and not args.out.is_symlink(), "Choose a new --out JSON path")
    if args.examples is not None:
        require(not args.examples.exists() and not args.examples.is_symlink(), "Choose a new --examples directory")
    java = args.java.resolve(strict=True)
    jar = args.jar.resolve(strict=True)
    digest = STUDY["digest"]
    report = dict(_refs=args.refs, sources={}, S14={}, S16={}, study="R047", jar_sha256=digest(jar),
                  scope="Published model definitions and label inventories with synthetic genotypes. "
                        "The aggregate workbooks cannot validate individual UK Biobank carriers.")
    specs = list(rules(*methods(report)))
    masks = {name for name, _, _ in specs}
    require(len(masks) == 31 and len(specs) == 34, "Check S13 model and branch counts")
    evidence(report, masks)
    del report["_refs"]
    data, checks, tables, counts = fixtures(specs)
    with TemporaryDirectory(prefix="ukb-carrier-check-") as tmp:
        work = Path(tmp)
        inputs = work / "inputs"
        save(inputs, data)
        out = work / "out"
        command = [java, "-jar", jar, "ukb-collapse-meta", "carriers"]
        for name in data:
            command.extend(["--" + name, inputs / (name + ".tsv")])
        command.extend(["--trait", "T", "--type", "binary", "--panel", "WGS", "--ptv-revel", "require",
                        "--rec-single", "exclude", "--unlisted", "reference", "--out", out, "--no-config", "--no-log"])
        result = subprocess.run(command, cwd=work, capture_output=True, timeout=180)
        if result.returncode == 3:
            raise FileNotFoundError("Carrier command reported a missing prerequisite")
        require(result.returncode == 0, f"Carrier command failed: {result.stderr[-500:].decode(errors='replace')}")
        report["comparison"] = compare(out, masks, checks, tables)
        report["synthetic"] = dict(annotations=len(checks), samples=len(data["samples"][1]),
                                   genotypes=len(data["genotypes"][1]), target_checks=counts,
                                   branches=len(specs), sha256={p.name: digest(p) for p in inputs.iterdir()})
    require(report["jar_sha256"] == digest(jar), "JAR changed during verification")
    if args.examples is not None:
        save(args.examples, data)
    report["status"] = "PASS"
    encoded = json.dumps(report, sort_keys=True, indent=2, allow_nan=False) + "\n"
    with args.out.open("x", encoding="utf-8", newline="\n") as f:
        f.write(encoded)
    print(json.dumps({"status": "PASS", "jar_sha256": report["jar_sha256"], **report["comparison"]}, sort_keys=True))
    print("WARNING. " + report["S22"]["status"], file=sys.stderr)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--refs", type=Path, help="Local directory of pinned PMC files for offline verification")
    parser.add_argument("--examples", type=Path, help="New directory for the three synthetic input files")
    try:
        run(parser.parse_args())
    except (FileNotFoundError, urllib.error.URLError, TimeoutError) as exc:
        print("SKIP3. Check the Java and JAR paths and access to the pinned PMC files.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, ArithmeticError, KeyError, IndexError, csv.Error, zipfile.BadZipFile,
            ET.ParseError, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the source edition, carrier discrepancy and new output paths.", exc, file=sys.stderr)
        sys.exit(2)
