"""Prepare private controls from Bristol's archived MendelVar results and human study loci.

The reconstructed reference only covers gene/disease records observed in the
published baldness output. The archive's complete disease annotations stay local.
"""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import zipfile


def write_rows(path, fields, rows, header=True):
    with path.open("x", encoding="utf-8", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        if header:
            writer.writerow(fields)
        writer.writerows(rows)


def prepare(archive, output, thyroid):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != "df3164472e0f2913489770f612767d943ddbe6097a77a5c44abda304e6202a1d":
        raise ValueError("Use the original checksum-matched public Yap archive")
    output.mkdir()
    for subdir in ("genome", "disease", "ontology"):
        (output / subdir).mkdir()
    with zipfile.ZipFile(archive) as source:
        gene_file = source.read("inrich_results/disease_overlap.txt")
        original = list(csv.DictReader(io.StringIO(gene_file.decode()), delimiter="\t"))
        index = [row for row in csv.reader(io.StringIO(source.read("inrich_results/input_file.bed").decode()), delimiter="\t") if any(row)]
    root = output.parent
    (root / "yap-expected.tsv").write_bytes(gene_file)
    fields = list(original[0])
    disease_cols = ["hgnc_id", *fields[11:]]
    unique_genes = {}
    disease_records = {}
    for row in original:
        key = row["hgnc_id"]
        gene_fields = ("chrom", "gene_start", "gene_end", "strand", "Ensembl_gene_id", "gene_name", "alias_symbol")
        info = tuple(row[f] for f in gene_fields)
        if unique_genes.setdefault(key, info) != info:
            raise ValueError("One HGNC ID has conflicting archived gene definitions")
        disease_records[tuple(row[f] for f in disease_cols)] = row["gene_name"]
    genes = [(chrom.removeprefix("chr"), start, end, strand, ".", ".", ensg, name, key)
             for key, (chrom, start, end, strand, ensg, name, alias) in unique_genes.items()]
    write_rows(output / "genome/gencode.v31.annotation_filtered_transcript_appris_final.txt", [], genes, False)
    write_rows(output / "disease/g_d_integrated_basic_desc_added2_hpo_removed.txt",
               ["hgnc_gene_name", "ensg_gene_name", *disease_cols],
               [(name, name, *record) for record, name in disease_records.items()])
    write_rows(output / "ontology/hgnc_complete_set.txt", ["hgnc_id", "alias_symbol"],
               [("HGNC:" + key, info[-1]) for key, info in unique_genes.items()])
    def windows(records, flank):
        return [("chr" + chrom.removeprefix("chr"), max(1, int(pos) - flank), int(pos) + flank, label)
                for chrom, pos, label in records]
    write_rows(root / "yap-intervals.bed", [], windows(index, 500000), False)
    gene = next(g for g in genes if g[7] == "CAMTA1")
    begin, end = int(gene[1]), int(gene[2])
    boundaries = [("before", begin - 2, begin - 1), ("left-touch", begin - 1, begin),
                  ("left-point", begin, begin), ("left-base", begin, begin + 1),
                  ("inside", begin + 1, begin + 1), ("right-base", end - 1, end),
                  ("right-point", end, end), ("right-touch", end, end + 1),
                  ("after", end + 1, end + 2)]
    write_rows(root / "boundary-intervals.bed", [], [("chr" + gene[0], a, b, tag) for tag, a, b in boundaries], False)
    if thyroid:
        with thyroid.open(encoding="utf-8") as input_file:
            variants = list(csv.DictReader(input_file, delimiter="\t"))
        if len(variants) != 350 or any(v["build"] != "GRCh38" for v in variants):
            raise ValueError("Expected 350 GRCh38 study index positions")
        write_rows(root / "thyroid-intervals.bed", [],
                   windows([(v["chrom"], v["position"], v["ID"]) for v in variants], 1000000), False)
    print(len(index), "Yap variants,", len(unique_genes), "projected genes,", len(disease_records),
          "projected disease annotations,", len(original), "expected rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--thyroid", type=Path)
    args = parser.parse_args()
    prepare(args.archive, args.output, args.thyroid)
