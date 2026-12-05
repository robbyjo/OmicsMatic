"""Qualify native 1 Mb row sums against independent binning and the authors' published counts."""
import argparse
import csv
import json
import os
from pathlib import Path

from compare import CHROMS, NATIVE_HEADER, counts, fingerprint, integer, private_copy, summarize, table_s3
from compare_diagonals import audit


def compare_matrix(work, private):
    result = audit(work, private)
    raw = counts(work / "independent.tsv", False)
    published, _ = table_s3(work / "mmc2.xlsx")
    diag = {}
    with (work / "diagonals.tsv").open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["bin_bp"] == "1000000" and row["coordinate_origin"] == "1":
                chrom = row["chrom"]
                diagonal = integer(row["diagonal_cis"])
                diag[chrom] = dict(diagonal=diagonal, symmetric=2 * raw[chrom]["cis"] - diagonal)
    native = {}
    input_path = work / "native-matrix.tsv"
    keys = ["cis", "trans", "trans_first", "trans_second", "diagonal", "symmetric"]
    with input_path.open(encoding="utf-8", newline="") as stream:
        reader = csv.reader(stream, delimiter="\t")
        if next(reader, None) != NATIVE_HEADER + ["cis_diagonal_contacts", "cis_matrix_row_sum"]:
            raise ValueError("Unexpected matrix CLI header")
        for row in reader:
            if len(row) != len(keys) + 1 or not row[0] or row[0] in native:
                raise ValueError("Incomplete or duplicate matrix CLI contig")
            n = dict(zip(keys, map(integer, row[1:])))
            if n["trans"] != n["trans_first"] + n["trans_second"] or n["diagonal"] > n["cis"] or n["symmetric"] != 2 * n["cis"] - n["diagonal"]:
                raise ValueError("Unexpected count identity on an observed contig")
            native[row[0]] = n
    if set(native) != set(raw) or set(diag) != set(CHROMS):
        raise ValueError("Different chromosome/contig membership")
    unchanged = {k: summarize(native, raw, raw, k) for k in ("cis", "trans", "trans_first", "trans_second")}
    added = {k: summarize(native, diag, CHROMS, k) for k in ("diagonal", "symmetric")}
    for entry in list(unchanged.values()) + list(added.values()):
        if entry["different"]:
            raise ValueError("Independent and native counters disagree")
    result["native_1Mb"] = dict(bin_bp=1000000, jar=fingerprint(work / "matrix.jar"),
                                all_contigs_java_minus_independent=unchanged,
                                autosomes_java_minus_independent=added,
                                autosomes_java_minus_authors=dict(
                                    cis_matrix_row_sum=summarize(native, published, CHROMS, "symmetric", "cis"),
                                    trans=summarize(native, published, CHROMS, "trans")))
    result["private_results"]["files"][input_path.name] = private_copy(private, input_path.name, input_path.read_bytes())
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("work", "private", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    args = parser.parse_args()
    os.umask(0o077)
    result = compare_matrix(args.work, args.private)
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
