# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare P027 Supplementary Table 3 with the reported formula and all-gene scores."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import math
import re
import sys
from pathlib import Path


def check(success, message):
    if not success:
        raise ValueError(message)


def study(inputs, scores):
    import openpyxl
    assets = json.loads(Path(__file__).with_name("supplement.json").read_text())
    xlsx, info, gtf = [inputs / row["name"] for row in assets]
    for row in assets:
        with (inputs / row["name"]).open("rb") as f:
            check(hashlib.file_digest(f, "sha256").hexdigest() == row["sha256"], row["name"])
    with scores.open(encoding="utf-8") as f:
        values = {r["gene"]: r for r in csv.DictReader(f, delimiter="\t")}
    check(len(values) == 46905, "Supply enrichment.tsv from all eight original tables")
    names = collections.defaultdict(set)
    with gzip.open(gtf, "rt") as f:
        for line in f:
            if "\tgene\t" in line:
                attrs = dict(re.findall(r'(\w+) "([^"]+)"', line))
                if "gene_name" in attrs:
                    names[attrs["gene_name"]].add(attrs["gene_id"])
    aliases = collections.defaultdict(set)
    with gzip.open(info, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r["#tax_id"] != "6239":
                continue
            ids = re.findall(r"WormBase:(WBGene\d+)", r["dbXrefs"])
            for symbol in [r["Symbol"], r["LocusTag"].removeprefix("CELE_"), *r["Synonyms"].split("|")]:
                if symbol not in {"", "-"}:
                    aliases[symbol].update(ids)
    book = openpyxl.load_workbook(xlsx, read_only=True, data_only=True)
    rows = [r for r in book.worksheets[0].iter_rows(min_row=3, values_only=True) if any(x is not None for x in r)]
    book.close()
    check(len(rows) == len({r[0] for r in rows}) == 87, "Supplement shape")
    results = []
    for symbol, n1, n2, f1, f2, rep, fc, _ in rows:
        exact = {symbol} if symbol in values else set()
        candidates = exact or names[symbol] | aliases[symbol]
        gene = next(iter(candidates)) if len(candidates) == 1 else None
        row = values.get(gene)
        label = "identifier" if exact else "Ensembl" if names[symbol] else "NCBI"
        if row is None:
            label = "ambiguous" if len(candidates) > 1 else "unresolved"
        formula_fc = math.log2((f1 + f2) / (n1 + n2))
        formula_r = max(0, 1 - abs(math.log2(n1 / n2))) * max(0, 1 - abs(math.log2(f1 / f2)))
        out = dict(symbol=symbol, gene=gene, mapping=label, formula_fc_error=abs(fc - formula_fc),
                   formula_repro_error=abs(rep - formula_r), published_pass=fc > 1 and rep > 0.55)
        if row:
            expected = [float(row[k + "_enrich"]) for k in ("nt1", "nt2", "F1", "F2")]
            out.update(log2fc_difference=math.log2(float(row["ratio_F_nt"])) - fc,
                       reproducibility_difference=float(row["reproducibility"]) - rep,
                       all_gene_pass=row["passes"] == "true",
                       max_enrichment_error=max(abs(x-y) for x, y in zip(expected, (n1, n2, f1, f2))))
        results.append(out)
    matched = [r for r in results if "all_gene_pass" in r]
    check(matched and len(matched) == len({r["gene"] for r in matched}), "Ambiguous mapping in comparison")
    return dict(rows=len(results), mapping=dict(collections.Counter(r["mapping"] for r in results)),
                mapped=len(matched), published_pass=sum(r["published_pass"] for r in results),
                matched_pass_agreement=sum(r["published_pass"] == r["all_gene_pass"] for r in matched),
                max_formula_fc_error=max(r["formula_fc_error"] for r in results),
                max_formula_repro_error=max(r["formula_repro_error"] for r in results),
                max_abs_log2fc_difference=max(abs(r["log2fc_difference"]) for r in matched),
                matching_all_enrichments_1e_6=sum(r["max_enrichment_error"] <= 1e-6 for r in matched),
                differences=results)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True)
    parser.add_argument("--scores", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    try:
        report = study(args.inputs, args.scores)
        body = json.dumps(report, indent=2, allow_nan=False)
        with args.out.open("x", encoding="utf-8") as f:
            f.write(body + "\n")
        print("WARNING. Review differences and unmapped rows. The paper's exact gene filter is unavailable.")
    except (ModuleNotFoundError, PermissionError, FileNotFoundError) as exc:
        print("SKIP3. Supply study inputs and openpyxl.", exc, file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print("FAIL2. Review input identity, output path and scores.", exc, file=sys.stderr)
        sys.exit(2)
