# SPDX-License-Identifier: GPL-3.0-or-later
"""Audit public P186 results and test coding using explicitly synthetic calls.

The paper gives allele frequencies, not the individual-level genotypes, offsets,
covariates or exact homozygote counts needed to re-fit its models. The synthetic
test uses the two allele tokens in SNPID order, independently of the study's
unresolved strand/effect conventions. No study statistics are fitted here.
"""

import csv
import hashlib
import io
import math
from pathlib import Path
import re
import struct
import subprocess
import xml.etree.ElementTree as ET
import zlib


def require(condition, message):
    if not condition:
        raise ValueError(f"P186: {message}")


def pinned(inputs, name, digest):
    data = (inputs / name).read_bytes()
    require(hashlib.sha256(data).hexdigest() == digest, f"unexpected {name} SHA-256")
    return data


def text(node):
    return " ".join("".join(node.itertext()).split())


def write_table(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def article(inputs):
    xml = pinned(inputs, "P186.xml", "b2bcf356957db1d575ca509294a90c18d5602f47d011deeb58ae2c371709f651")
    root = ET.fromstring(xml)
    body = text(root.find("body"))
    for fragment in ("FinnGen Data Freeze 12", "REGENIE v.2.2.4", "age at the end of follow-up or death",
                     "birth year, genotyping batch, and first ten principal components",
                     "imputed genotypes (n variants = 21,296,962)",
                     "at least 2 individuals having two copies of the minor allele (n variants = 15,421,131)",
                     "p value threshold of 5 × 10−8", "rs14413315 (TBPL2 stop-gained variant)"):
        require(fragment in body, f"article text missing {fragment}")
    case_counts = re.findall(r"n = ([\d,]+)\) (?:and “late-onset”|cases \(Figure S3\))", body)
    early, late = (int(s.replace(",", "")) for s in case_counts)
    cohort = {text(row[0]): [int(text(cell).split()[0].replace(",", "")) for cell in row[1:]]
              for row in root.find(".//table-wrap[@id='tbl1']").iter("tr")
              if text(row[0]) in ("n, %", "PCOS, n (%)")}
    n, cases, controls = cohort["n, %"]
    require((n, cases, controls, early, late) == (221838, 22849, 198989, 9185, 13664)
            and n == cases + controls and early + late == cases, "cohort counts")
    table = root.find(".//table-wrap[@id='tbl2']")
    lead = re.search(r"lead variant (chr8_\d+_[ACGT]+_[ACGT]+) \((rs\d+)\), r2 = 1\.", text(table))
    require(lead and lead.groups() == ("chr8_109515401_CAAT_C", "rs58870933"), "PKHD1L1 lead")
    rows, model = [], None
    for tr in table.iter("tr"):
        cells = [text(cell) for cell in tr]
        if cells[0] in ("Additive", "Recessive"):
            model = {"Additive": "ADD", "Recessive": "REC"}[cells[0]]
        if not cells[0].startswith("chr"):
            continue
        snpid, chrom, pos, first, second, rsid = re.match(
            r"(chr(\d+)_(\d+)_([ACGT])_([ACGT])) \((rs\d+)\)", cells[0]).groups()
        odds, lower, upper = map(float, re.fullmatch(r"([\d.]+) \(([\d.]+)–([\d.]+)\)", cells[5]).groups())
        p = float(cells[6].replace(" × 10−", "e-"))
        af_cases, af_controls = map(float, cells[3:5])
        require(0 < p < 5e-8 and 0 < lower < odds < upper and (upper < 1 or lower > 1)
                and 0 < af_cases < 1 and 0 < af_controls < 1
                and (af_cases - af_controls) * (odds - 1) > 0, f"Table 2 consistency {rsid}")
        proxy = rsid == "rs17368310" and model == "REC"  # superscript c only on this row
        rows.append(dict(paper="P186", source="Table 2", test=model, locus=cells[2], snpid=snpid,
                         rsid=rsid, chrom=int(chrom), position=int(pos), first=first, second=second,
                         footnote_lead_snpid=lead[1] if proxy else "", footnote_lead_rsid=lead[2] if proxy else "",
                         af_cases=cells[3], af_controls=cells[4], reported_or=odds, ci_low=lower,
                         ci_high=upper, reported_p=p, study_homozygotes="unknown", study_refit=False))
    expected = [
        ("REC", "rs17368310", 2.34, 1.47e-22), ("REC", "rs144313315", 650.1, 4.11e-25),
        ("ADD", "rs61768001", 1.1, 4.4e-12), ("ADD", "rs13138435", 0.93, 4.57e-10),
        ("ADD", "rs58415480", 1.08, 2.69e-11), ("ADD", "rs35977392", 0.93, 3.97e-11),
        ("ADD", "rs17368310", 1.19, 3.79e-18),
    ]
    require([(r["test"], r["rsid"], r["reported_or"], r["reported_p"]) for r in rows] == expected,
            "Table 2 models, identifiers, ORs or p-values")
    return rows, dict(cases=cases, controls=controls, early=early, late=late, n=n,
                      controls_without_pcos=controls - cohort["PCOS, n (%)"][2],
                      imputed_variants=21296962, recessive_variants=15421131)


def supplement(inputs, counts):
    from pypdf import PdfReader

    pdf = PdfReader(io.BytesIO(pinned(
        inputs, "P186.pdf", "a348189ad25617ff0d3f96516a3af2014158f24641721b9fd906a1bad9f2d4b1")))

    def page(number):
        return " ".join(pdf.pages[number - 1].extract_text().split()).replace("×10-", "e-").replace("´10-", "e-")

    require("Figure S7: Percentages" in page(11) and "allele A of variant rs144315" in page(12),
            "recessive figure captions")
    s1, s3 = page(18), page(19)
    require("Table S1:" in s1 and "rs144313315" in s1 and "0.05/2469" in s1
            and "Table S3:" in s3 and "additive analysis model" in s3 and "rs555607708" in s3,
            "supplementary tables or models")
    effect = r"(\d+\.\d+) \[([\d.]+)-([\d.]+)\] (\d+\.\d+(?:e-\d+)?)"
    s1_labels = ("female_infertility", "infertility_treatment", "single_spontaneous_delivery",
                 "other_infertility", "abortive_outcome")
    s3_labels = ("all_infertility", "early_infertility", "early_without_pcos", "pcos", "breast_cancer")
    rows = []

    def append(source, label, model, values, cases="", controls=""):
        odds, lower, upper, p = map(float, values)
        require(0 < lower < odds < upper and 0 < p < 1, f"{source} effect {label} {model}")
        rows.append(dict(paper="P186", source=source, phenotype=label, test=model,
                         rsid="rs144313315" if source == "S1" else "rs555607708",
                         cases=cases, controls=controls, reported_or=odds, ci_low=lower, ci_high=upper,
                         reported_p=p, study_refit=False))

    pairs = re.findall(effect + " " + effect, s1)
    require(len(pairs) == 5, "S1 rows")
    for label, pair in zip(s1_labels, pairs):
        append("S1", label, "REC", pair[:4])
        append("S1", label, "ADD", pair[4:])
        require(float(pair[3]) < .05 / 2469 <= float(pair[7]), f"S1 threshold {label}")
    require(rows[0]["reported_or"] == 11.408 and rows[0]["reported_p"] == 2.35e-11,
            "S1 PheWAS female infertility result")
    effects = re.findall(r"([\d,]+) ([\d,]+) " + effect, s3)
    require(len(effects) == 5, "S3 rows")
    for label, values in zip(s3_labels, effects):
        cases, controls = (int(v.replace(",", "")) for v in values[:2])
        append("S3", label, "ADD", values[2:], cases, controls)
    require([(r["cases"], r["controls"]) for r in rows[10:13]] ==
            [(counts["cases"], counts["controls"]), (counts["early"], counts["controls"]),
             (8449, counts["controls_without_pcos"])], "S3 cohort counts")
    require(sum(r["reported_p"] < 5e-8 for r in rows[10:]) == 3, "S3 genome-wide threshold")
    return rows


def synthetic_panel(path, rows):
    """Two matching file formats. No allele counts estimated from the study."""
    n = 24
    markers = {r["rsid"]: (r["chrom"], r["position"], r["first"], r["second"]) for r in rows}
    require(len(markers) == 6, "expected six distinct Table 2 representatives")
    markers.update(synthetic_zero=(20, 100, "C", "A"), synthetic_one=(22, 200, "G", "T"))
    path.mkdir()
    samples = [f"F s{i}" for i in range(n)]

    def lines(name, contents):
        (path / name).write_bytes(("\n".join(contents) + "\n").encode("ascii"))

    lines("panel.fam", [f"{s} 0 0 2 -9" for s in samples])
    lines("panel.sample", ["ID_1 ID_2 missing sex", "0 0 0 D"] + [f"{s} 0 2" for s in samples])
    lines("trait.txt", ["FID IID B"] + [f"{s} {i % 2}" for i, s in enumerate(samples)])
    lines("offset.loco", ["FID_IID " + " ".join(s.replace(" ", "_") for s in samples)]
          + [str(chrom) + " 0" * n for chrom in range(1, 24)])

    def string(value, fmt="<H"):
        return struct.pack(fmt, len(value)) + value.encode("ascii")

    calls, bim = {}, []
    bed = bytearray(b"\x6c\x1b\x01")
    bgen = bytearray(struct.pack("<IIII4sI", 20, 20, len(markers), n, b"bgen", 9))
    for j, (key, (chrom, pos, first, second)) in enumerate(sorted(markers.items(), key=lambda item: item[1])):
        homs = {"synthetic_zero": 0, "synthetic_one": 1}.get(key, 2 + j % 2)
        # Equal numbers of cases and controls, rotated patterns with four heterozygotes.
        genotypes = [2 if i in (1, 3, 4)[:homs] else int(i in (10, 11, 13, 15)) for i in range(n)]
        g = genotypes[j:] + genotypes[:j]
        calls[key] = (chrom, pos, first, second, g)
        bim.append(f"{chrom} {key} 0 {pos} {first} {second}")
        for i in range(0, n, 4):
            bed.append(sum((0, 2, 3)[g[i + k]] << (2 * k) for k in range(4)))

        # Layout 2, unphased, diploid. Posterior mass is entirely on one genotype.
        bgen += string(key) + string(key) + string(str(chrom)) + struct.pack("<IH", pos, 2)
        bgen += string(first, "<I") + string(second, "<I")
        raw = struct.pack("<IHBB", n, 2, 2, 2) + bytes([2] * n + [0, 8])
        raw += b"".join((b"\xff\x00", b"\x00\xff", b"\x00\x00")[value] for value in g)
        packed = zlib.compress(raw)
        bgen += struct.pack("<II", len(packed) + 4, len(raw)) + packed
    lines("panel.bim", bim)
    (path / "panel.bed").write_bytes(bed)
    (path / "panel.bgen").write_bytes(bgen)
    return calls


def keyed(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    result = {row["ID"]: row for row in rows}
    require(len(rows) == len(result), f"duplicate marker in {path}")
    return result


def close(row, column, expected):
    require(math.isclose(float(row[column]), expected, abs_tol=1e-9, rel_tol=1e-9),
            f"synthetic {row['ID']} {column} expected {expected} found {row[column]}")


def check_panel(path, calls, fmt, model, java, jar):
    out = path / f"{fmt}-{model}"
    command = [java, "-jar", jar, "regenie-tools", "--method", "bt-java", "--format", fmt,
               "--genotypes", path / ("panel.bgen" if fmt == "bgen" else "panel"),
               "--phenotypes", path / "trait.txt", "--phenotype-columns", "B",
               "--loco", path / "offset.loco", "--genome-build", "b38",
               "--allele-order", "first", "--min-mac", "1", "--out", out, "--no-config", "--no-log"]
    if fmt == "bgen":
        command.extend(["--sample", path / "panel.sample"])
    if model == "REC":
        command.extend(["--test", "recessive", "--min-homs", "2", "--require-minor", "true"])
    else:
        command.extend(["--test", "additive"])
    subprocess.run(command, check=True, timeout=120)
    tested = keyed(out / "results.tsv")
    excluded = keyed(out / "excluded.tsv")
    low = {"synthetic_zero", "synthetic_one"} if model == "REC" else set()
    require(set(tested) == set(calls) - low and set(excluded) == low, f"synthetic admission {fmt} {model}")
    if model == "REC":
        audit = keyed(out / "inheritance.tsv")
        require(set(audit) == set(calls), f"synthetic inheritance rows {fmt}")
    for key, (chrom, pos, first, second, g) in calls.items():
        n, homs = len(g), g.count(2)
        if model == "REC":
            a = audit[key]
            require((a["CHROM"], a["GENPOS"], a["ALLELE1"], a["TEST"], a["ALLELE1_IS_MINOR"]) ==
                    (str(chrom), str(pos), second, "REC", "YES"), f"synthetic coding {key}")
            close(a, "N_OBSERVED", n)
            close(a, "MODEL_SUM", homs)
            close(a, "MODEL_MEAN", homs / n)
            close(a, "HOM_ALLELE1", homs)
        if key in low:
            require(excluded[key]["REASON"] == "LOW_HOMS", f"synthetic exclusion {key}")
            continue
        row = tested[key]
        require((row["CHROM"], row["GENPOS"], row["ALLELE0"], row["ALLELE1"], row["TEST"]) ==
                (str(chrom), str(pos), first, second, model), f"synthetic alleles {key}")
        close(row, "N", n)
        close(row, "A1FREQ", sum(g) / (2 * n))
        # Intercept only, zero offsets, fitted null probability 1/2.
        x = [int(v == 2) for v in g] if model == "REC" else g
        score = sum(v * (i % 2 - .5) for i, v in enumerate(x))
        info = .25 * (sum(v * v for v in x) - sum(x) ** 2 / n)
        chisq = score ** 2 / info
        close(row, "BETA", score / info)
        close(row, "SE", 1 / math.sqrt(info))
        close(row, "CHISQ", chisq)
        close(row, "LOG10P", -math.log10(math.erfc(math.sqrt(chisq / 2))))
    return len(tested), len(excluded)


def check_studies(inputs: Path, check: Path, java, jar) -> dict:
    rows, cohort = article(inputs)
    effects = supplement(inputs, cohort)
    path = check / "synthetic"
    calls = synthetic_panel(path, rows)
    admitted = skipped = 0
    for fmt in ("bed", "bgen"):
        for model in ("ADD", "REC"):
            tested, excluded = check_panel(path, calls, fmt, model, java, jar)
            admitted += tested
            skipped += excluded
    for row in rows:
        _, _, _, allele, g = calls[row["rsid"]]
        row.update(synthetic_counted_allele=allele, synthetic_n=len(g), synthetic_homozygotes=g.count(2),
                   synthetic_score_checks="BED+BGEN")
    write_table(check / "study-audit.tsv", rows)
    write_table(check / "study-supplement.tsv", effects)
    return dict(paper="P186", rows=len(rows), cohort=cohort, supplementary_effects=len(effects),
                synthetic_admitted=admitted, synthetic_low_homs=skipped,
                study_regressions_reproduced=False, study_carrier_counts_reconstructed=False,
                warnings=[
                    "No FinnGen individual data. Synthetic controls use certain calls and arbitrary counts. "
                    "The study's posterior threshold and exact homozygote counts were not inferred.",
                    "PKHD1L1 Table 2 representative rs17368310 differs from footnote lead rs58870933. "
                    "Figure S7 plots C/C, C/G, G/G for rs17368310. Synthetic SNPID order G,C "
                    "does not establish the study effect allele or resolve strand.",
                    "TBPL2 Table 2 and S1 use rs144313315. Figure 2 prints rs14413315 and S8 prints "
                    "rs144315. These captions are not used to identify variants.",
                    "S1 PheWAS effects are separate from Table 2 GWAS effects."
                ])
