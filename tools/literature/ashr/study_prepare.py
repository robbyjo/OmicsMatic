"""Extract the P244 SNP map and the published hereditary and PanglaoDB marker families."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import re

import fitz
from openpyxl import load_workbook


STAGES = ["Early megakaryopoiesis", "Late megakaryopoiesis", "Protoplatelet formation", "Platelet function"]
CELLS = ["Hematopoietic Stem Cells", "Megakaryocytes", "Platelets"]


def main(args):
    args.out.mkdir(exist_ok=True, parents=True)
    workbook = load_workbook(args.workbook, data_only=True, read_only=True)
    sheet = iter(workbook["Table S6"].values)
    next(sheet)
    headers = list(next(sheet))
    snps = {}
    for record in sheet:
        data = dict(zip(headers, record))
        snp, gene = data["rsid"], data["gene_id"]
        if not snp:
            continue
        if snp in snps:
            raise ValueError("Repeated published SNP: " + snp)
        snps[snp] = gene
    with (args.out / "snp-map.tsv").open("w") as out:
        out.write("rsid\tgene\n")
        for key, val in snps.items():
            out.write(f"{key}\t{val if val is not None else 'NA'}\n")
    table = iter(workbook["Table S11"].values)
    next(table)
    col = list(next(table))
    all_s11 = [dict(zip(col, line)) for line in table if line[0] is not None]
    workbook.close()
    paper_pdf = fitz.open(args.supplement)
    page = paper_pdf[33]
    if "Table S10: Genes related to inherited platelet disorders" not in page.get_text():
        raise ValueError("Source layout changed")
    # Only the Genes column for the four reported stages in Table S10 is included.
    boundaries = [172, 206, 299, 392, 452]
    groups = {}
    for i, label in enumerate(STAGES):
        words = [w[4] for w in page.get_text("words") if w[0] > 425 and boundaries[i] <= w[1] < boundaries[i + 1]]
        groups[label] = [s.strip() for s in " ".join(words).split(",")]
        if not all(re.fullmatch(r"[A-Z0-9]+", s) for s in groups[label]):
            raise ValueError((label, groups[label]))
    external = {}
    for line in args.panglao.read_text().splitlines():
        term, _, *members = line.split("\t")
        if term in CELLS:
            external[term] = [g for g in members if g]
    if set(external) != set(CELLS):
        raise ValueError("Missing source cell type")
    primary = {k: [] for k in CELLS}
    label = {k.lower(): k for k in CELLS}
    with gzip.open(args.primary_markers, "rt") as raw:
        for marker in csv.DictReader(raw, delimiter="\t"):
            key = label.get(marker["cell type"].lower())
            if key is not None:
                primary[key].append(marker["official gene symbol"])
    if not all(primary.values()):
        raise ValueError("Could not match the three original marker cell types")
    for name, collection in [("platelet", groups), ("panglao", primary), ("enrichr", external)]:
        with (args.out / (name + "-members.tsv")).open("w") as out:
            out.write("set\tgene\n")
            for label, genes in collection.items():
                for gene in dict.fromkeys(genes):
                    out.write(label + "\t" + gene + "\n")
    with (args.out / "s11.tsv").open("w") as out:
        fields = [k for k in col if k]
        dest = csv.DictWriter(out, fields, delimiter="\t", extrasaction="ignore", lineterminator="\n")
        dest.writeheader()
        dest.writerows(all_s11)
    (args.out / "prepared.json").write_text(json.dumps({"unique_snps": len(snps), "mapped_genes": len(set(snps.values())),
          "empty_gene_assignments": sum(v is None for v in snps.values()), "reported_s11_rows": len(all_s11),
          "primary_gene_counts": {k:len(set(v)) for k,v in (groups | primary).items()},
          "augmented_enrichr_counts": {k:len(set(v)) for k,v in external.items()}}, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("workbook", "supplement", "panglao", "primary-markers", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    main(parser.parse_args())
