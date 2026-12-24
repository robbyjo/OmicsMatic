#!/usr/bin/env python3
"""Offline aggregate audit of the four unmodified, version-pinned P127 and P152 sources."""
import argparse
import csv
import hashlib
import io
import json
import re
import sys
import xml.etree.ElementTree as ET
import zlib
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

CSV = "41588_2025_2390_MOESM3_ESM.csv"
PDF = "41588_2024_1930_MOESM1_ESM.pdf"
PINS = {
    "P127.xml": ("PMC12695653.1", "356c9e8fabf76b52fa32659f8d59647c1ded6ba5acd2aebaa15192c735424fdc"),
    CSV: ("PMC12695653.1", "671ce3888cf4d620c53918b6cb23be51c0cf508cac5e8725b302bc34f7b41376"),
    "P152.xml": ("PMC11549045.1", "bc965eaa9a8c4d6ba8de635070df632a6a1ce9b16a64513884cb8f926518427a"),
    PDF: ("PMC11549045.1", "1b323b33e8cfb3085044e149f749a2c6d02c6f8b5b3048d7807d16a855a8273b"),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def text(element):
    return " ".join("".join(element.itertext()).split())


def evidence(section, *markers):
    for marker in markers:
        require(marker in section, "Missing text in pinned source: " + marker)


def bins(section):
    thresholds = [op + value + "%" for op, value in re.findall(r"([<≤])\s*(\d+(?:\.\d+)?)%", section)]
    evidence(section, "singletons")
    require(len(thresholds) in (3, 4), "Unexpected AAF bin count")
    return {"aaf_percent": thresholds, "singletons": True, "bins": len(thresholds) + 1,
            "max_mask_combinations": (len(thresholds) + 1) * 7}


def table1(data, results, caption):
    evidence(caption, "P < 0.05/20,000")
    evidence(results, "117 significant", "98 significant", r"\frac{0.05}{20,000\times 5}",
             "20 gene–trait pairs", "13 gene–trait pairs", "eight pairs", "one pair")
    rows = csv.DictReader(io.StringIO(data.decode("utf-8-sig")))
    require(rows.fieldnames == ["Name", "Trait", "Model", "Pval.remeta", "Pval.standard"], "CSV schema")
    models = ("SKATO-ACAT", "ACATV-ACAT", "BURDEN-ACAT", "GENE_P")
    pairs = defaultdict(dict)
    for row in rows:
        key = (row["Name"], row["Trait"])
        model = row["Model"]
        require(all(key) and model in models and model not in pairs[key], "Invalid pair/model")
        values = tuple(Decimal(row[k]) for k in ("Pval.remeta", "Pval.standard"))
        require(all(v.is_finite() and 0 < v <= 1 for v in values), "Invalid P value")
        pairs[key][model] = values
    require(len(pairs) == 147 and all(len(v) == 4 for v in pairs.values()), "Incomplete Table 1")
    out = {"rows": sum(map(len, pairs.values())), "pairs": len(pairs),
           "pairs_by_trait": Counter(t for _, t in pairs)}
    for label, threshold in (("caption", "2.5e-6"), ("results", "5e-7")):
        significant = set()
        stats = out[label] = {"p_lt": threshold}
        for model in models:
            a, b = [{k for k, v in pairs.items() if v[model][i] < Decimal(threshold)} for i in (0, 1)]
            significant.update(a | b)
            stats[model] = {"remeta": len(a), "standard": len(b), "shared": len(a & b),
                            "remeta_only": len(a - b), "standard_only": len(b - a)}
            if model == "GENE_P":
                best = Counter()
                for key in a - b:
                    scores = {m: pairs[key][m][0] for m in models[:-1]}
                    winners = [m for m, v in scores.items() if v == min(scores.values())]
                    require(len(winners) == 1, "Tie in component P values")
                    best[winners[0]] += 1
                stats["remeta_only_gene_p_best_component"] = best
        stats["any_model_pairs"] = len(significant)
    require(out["caption"]["any_model_pairs"] == len(pairs), "CSV caption criterion failed")
    require(out["results"]["GENE_P"] == dict(remeta=117, standard=98, shared=97,
                                          remeta_only=20, standard_only=1), "GENE_P Results mismatch")
    out["results_prose_best_component"] = dict(zip(models[:-1], [13, 8, 1]))
    out["discrepancy"] = ("The Results component counts sum to 22 and match the caption threshold. "
                          "The 20 REMETA-only pairs at the Results threshold split 13/6/1 in SKATO/ACATV/BURDEN order.")
    return out


def pdf_pages(pdf):
    """Read only the pinned PDF's two table streams, using its one-byte ToUnicode maps."""
    def stream(number):
        marker = b"\r%d 0 obj\r<</Filter/FlateDecode/Length " % number
        start = pdf.index(marker) + len(marker)
        end = pdf.index(b">>stream\r\n", start)
        size = int(pdf[start:end])
        return zlib.decompress(pdf[end + 10:end + 10 + size])

    maps = {}
    for font, number in [(14, 216), (16, 228), (20, 232), (12, 220), (24, 237), (43, 257)]:
        cmap = maps[font] = {}
        for row in re.findall(rb"<(\w\w)><(\w\w)><(\w{4})>", stream(number)):
            first, last, base = (int(x, 16) for x in row)
            cmap.update({k: chr(base + k - first) for k in range(first, last + 1)})

    for page in (184, 193):
        parts = []
        for block in re.findall(rb"\bBT\b(.*?)\bET\b", stream(page), re.S):
            font = int(re.search(rb"/TT(\d+)\s+1\s+Tf", block)[1])
            token = b"".join(re.findall(rb"\(((?:\\.|[^\\)])*)\)", block, re.S))
            token = re.sub(rb"\\([()\\])", rb"\1", token)
            parts.append("".join(maps[font].get(k, "?") for k in token))
        yield " ".join(parts)


def supplementary(pdf, results):
    page17, page20 = pdf_pages(pdf)
    page17 = re.sub(r"\s*,\s*", "", " ".join(page17.split()))
    missense, other = page17.split("Missense ", 1)[1].split("Stop gained ", 1)
    counts = {}
    for label, values in re.findall(r"(.+?) ((?:\d+ ){6})", missense):
        wgs, wes, union, both, wgs_only, wes_only = map(int, values.split())
        require((wgs, wes, union) == (both + wgs_only, both + wes_only, both + wgs_only + wes_only),
                "Table 3 set arithmetic")
        counts[label] = dict(WGS=wgs, WES_IMP=wes, union=union, intersection=both,
                             WGS_only=wgs_only, WES_IMP_only=wes_only)
    require(len(counts) == 4, "Table 3 missense rows")
    duplicates = other.split("Synonymous")[0].count("AAC>1 & AAF<=0.0001 53823 55045 56312 52556 1267 2489")
    require(duplicates == 2, "Table 3 stop gained repetition")
    table3 = {"missense_by_printed_frequency": counts, "stop_gained_repeated_row_occurrences": duplicates,
              "warning": "The printed missense rows omit 0.0001 < AAF <= 0.001. No total inferred."}

    table = "".join(page20.split()).split("Variantconsequencesincluded")[1].split("SupplementaryTable7")[0]
    chunks = re.split(r"(pLoF_missense_[510]|missense_[510]|pLoF)", table)
    masks = {k: v.split(",") for k, v in zip(chunks[1::2], chunks[2::2])}
    require(len(masks) == 7 and [len(v) for v in masks.values()] == [5, 8, 15, 16, 3, 4, 5],
            "Table 6 mask membership")
    table6 = {"mask_count": len(masks), "masks": masks,
              "differences_from_methods": [
                  "The pLoF-only mask lists stop_gain and stop_gained but omits start_lost and stop_lost.",
                  "All other masks include start_lost and stop_lost, including missense-only masks.",
                  "pLoF_missense_1 and pLoF_missense_0 also include six UTR splice labels."]}

    block = page20.split("Shared   ")[1].split("Supplementary Table")[0].strip()
    table7 = {}
    for name, numbers in re.findall(r"(Shared|WGS only|WES\+IMP only)\s+([\d, ]+)",
                                    "Shared   " + block):
        fields = re.split(r"\s{3,}", numbers.strip())
        require(len(fields) == 4, "Table 7 columns")
        main, relaxed = (int(v.replace(",", "").replace(" ", "")) for v in fields[-2:])
        table7[name] = dict(main=main, relaxed=relaxed)
    shared = table7["Shared"]["main"]
    wgs = shared + table7["WGS only"]["main"]
    wes = shared + table7["WES+IMP only"]["main"]
    total = wgs + wes - shared
    evidence(results, f"({wes})", f"({wgs},", f"{shared} out of {total}")
    table7["results_confirmed"] = dict(WGS=wgs, WES_IMP=wes, union=total, intersection=shared)
    return {"table3_page17": table3, "table6_page20": table6, "table7_gene_signals_page20": table7}


def audit(source):
    originals, pins = {}, {}
    for name, (pmc, expected) in PINS.items():
        url = f"https://pmc-oa-opendata.s3.amazonaws.com/{pmc}/" + (
            pmc + ".xml" if name.endswith(".xml") else name)
        path = source / name
        if not path.exists():
            raise FileNotFoundError(f"Save {url} as {path} and retry.")
        content = originals[name] = path.read_bytes()
        digest = hashlib.sha256(content).hexdigest()
        require(digest == expected, f"Wrong SHA256 for {name}. Restore the original from {url}")
        pins[name] = dict(url=url, sha256=digest, bytes=len(content))

    remeta = ET.fromstring(originals["P127.xml"])
    comparison = ET.fromstring(originals["P152.xml"])
    a, b = [[text(p) for p in root.findall(".//body//p")] for root in (remeta, comparison)]
    for paragraph in (a[75], b[39]):
        evidence(paragraph, "SIFT", "PolyPhen2 HDIV", "HVAR", "LRT", "MutationTaster",
                 "canonical", "VEP", "frameshift", "start lost", "stop lost", "stop gained", "splice donor")
    evidence(a[75], "seven annotation categories", "all five algorithms", "at least one algorithm",
             "not predicted deleterious by any algorithm", "pLoFs combined with each missense category")
    evidence(a[76], "all groups at all AAF bins", "SKATO-ACAT and ACATV-ACAT", "single AAF cutoff of 1%")
    evidence(b[39], "MANE", "APPRIS", "five out of five", "at least one out of five", "zero out of five")
    evidence(b[42], "seven consequence-based masks", "up to 35 mask combinations", "pLoF + all missense")
    _, regen, standard = a[75].split("For comparisons between ")
    caption = next(text(p) for p in remeta.findall(".//body//supplementary-material")
                   if "Supplementary Table 1" in text(p))
    p127 = {
        "doi": "10.1038/s41588-025-02390-0", "body_paragraphs": [36, 76, 77],
        "transcript": "VEP canonical", "methods_masks": 7,
        "missense_votes": {"deleterious": "5", "possibly_deleterious": ">=1",
                           "all_missense_literal_wording": "0"},
        "warning": "The all-missense wording describes zero positive calls. Cumulative membership is unclear.",
        "regenie_vs_remeta": bins(regen), "standard_vs_remeta": bins(standard),
        "test_scope": "BURDEN-ACAT uses all bins. SKATO-ACAT and ACATV-ACAT use one 1% cutoff.",
        "table1": table1(originals[CSV], a[35], caption)
    }
    p152 = {
        "doi": "10.1038/s41588-024-01930-4", "body_paragraphs": [15, 16, 40, 43],
        "transcript": "Ensembl 100, VEP coding canonical, MANE then APPRIS or Ensembl",
        "methods_masks": 7,
        "missense_votes": {"likely_deleterious": "5", "possibly_deleterious": ">=1", "likely_benign": "0"},
        "methods": bins(b[42]),
        "results": bins(b[14]), "warning": "Methods and Results disagree on AAF cutoffs and inclusivity.",
        **supplementary(originals[PDF], b[15])
    }
    return {
        "sources": pins, "P127": p127, "P152": p152,
        "predictors": ["SIFT", "PolyPhen2 HDIV", "PolyPhen2 HVAR", "LRT", "MutationTaster"],
        "methods_plof": ["stop_gained", "start_lost", "splice_donor", "splice_acceptor", "stop_lost", "frameshift"],
        "methods_grouping": "pLoF, three missense groups and pLoF combined with each missense group.",
        "limitations": "No numeric predictor thresholds or missing-call policy in the cited Methods. "
                       "The audited public tables do not establish per-variant five-vote concordance."
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    try:
        result = audit(args.source)
    except FileNotFoundError as error:
        print("SKIP3 Missing source.", error, file=sys.stderr)
        return 3
    except (ValueError, IndexError, KeyError, OSError, zlib.error, ET.ParseError) as error:
        print("FAIL2 Source audit failed.", error, file=sys.stderr)
        return 2
    try:
        payload = json.dumps(result, ensure_ascii=False, indent=2, sort_keys=True) + "\n"
        handle = args.out.open("x", encoding="utf-8", newline="\n")
        try:
            with handle:
                handle.write(payload)
        except OSError:
            args.out.unlink()
            raise
    except OSError as error:
        print("FAIL2 Supply an unused, writable output path.", error, file=sys.stderr)
        return 2
    print("Audited four pinned sources. Review P127 and P152 discrepancies in", args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
