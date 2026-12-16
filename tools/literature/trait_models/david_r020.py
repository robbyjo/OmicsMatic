"""Rescore only the five R020 DAVID rows visible with complete margins in the HNOCA notebook."""
import argparse
import csv
import hashlib
import html
import json
from pathlib import Path
import re
import subprocess
from urllib.request import urlopen

from david_integer import chart
from david_replay import digest as digest_jar

REVISION = "2d4d16c7cfd0c900d64f5a3f56496d2e2c25c5f8"
SOURCE = ("https://raw.githubusercontent.com/theislab/neural_organoid_atlas/" + REVISION +
          "/Fig3_DE_to_primary/single_cell_cortical_DE_to_primary.ipynb")
SHA256 = "aea8d558ce96aa3631d9a6ac13164f819da6e4777fd3c568e29767ad2ae75a69"


def rows(blob):
    if hashlib.sha256(blob).hexdigest() != SHA256:
        raise ValueError("Restore the pinned author notebook. Its bytes changed.")
    cell = json.loads(blob)["cells"][271]
    if "".join(cell["source"]).strip() != "david_pos_cov.head()":
        raise ValueError("The saved output must show the upregulated, covariate-adjusted preview.")
    table = "".join(cell["outputs"][0]["data"]["text/html"])
    matrix = [[html.unescape(x.strip()) for x in re.findall(r"<t[hd]>(.*?)</t[hd]>", row, flags=re.S)]
              for row in re.findall(r"<tr[^>]*>(.*?)</tr>", table, flags=re.S)]
    header = ["Term", *matrix[0][1:]]
    if len(matrix) != 7 or len(header) != 13 or any(len(row) != len(header) for row in matrix[2:]):
        raise ValueError("The R020 preview changed.")
    result = {}
    for values in matrix[2:]:
        row = dict(zip(header, values))
        term = row["Term"].split(":")[0]
        if not re.fullmatch(r"hsa[0-9]{5}", term) or row["Category"] != "KEGG_PATHWAY" or term in result:
            raise ValueError("Unexpected category or term in the saved preview.")
        # The notebook abbreviates the gene list. Deliberately exclude it from this check.
        result[term] = {k: row[k] for k in ("Count", "List Total", "Pop Hits", "Pop Total",
                                            "%", "PValue", "Fold Enrichment")}
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--notebook", type=Path)
    source.add_argument("--fetch", action="store_true", help="Read the public notebook once into memory.")
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--expected-sha256", required=True)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    if digest_jar(args.jar) != args.expected_sha256:
        p.error("The package digest does not match.")
    if args.fetch:
        with urlopen(SOURCE, timeout=120) as stream:
            data = rows(stream.read(26799874))
    else:
        data = rows(args.notebook.read_bytes())

    totals = {round(100 * int(row["Count"]) / float(row["%"])) for row in data.values()}
    if totals != {121}:
        raise ValueError("The inferred mapped total changed.")
    args.out.mkdir(parents=True)
    margins = args.out / "margins.tsv"
    with margins.open("x", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["category", "term", "count", "list_total", "pop_hits", "pop_total"])
        for term, row in data.items():
            writer.writerow(["KEGG_PATHWAY", term, row["Count"], row["List Total"], row["Pop Hits"], row["Pop Total"]])
    result = args.out / "rescore"
    subprocess.run(["java", "-jar", args.jar, "david", "rescore", "--input", margins, "--mapped-total", "121",
                    "--out", result, "--no-config", "--no-log"], check=True)
    checked = chart(result / "chart.tsv")
    with (result / "chart.tsv").open(encoding="utf8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            source = data.pop(row["term"])
            for target, original, precision in [("ease_p", "PValue", ".6e"), ("fold_enrichment", "Fold Enrichment", ".6f"),
                                                ("percent", "%", ".6f")]:
                if float(format(float(row[target]), precision)) != float(source[original]):
                    raise ValueError(f"Disagreement at displayed precision in {target}")
            if row["benjamini"] != "NA" or row["bonferroni_sidak"] != "NA":
                raise ValueError("A partial family cannot establish global adjustments.")
    if data:
        raise ValueError("Incomplete rescore of displayed rows.")
    summary = dict(source=SOURCE, notebook_sha256=SHA256, cell_index=271, jar_sha256=args.expected_sha256,
                   inferred_mapped_total=121, integer_probabilities=checked, displayed_statistics_verified=15,
                   complete_gene_lists=False, full_enrichment_rerun=False)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
