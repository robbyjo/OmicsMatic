"""Construct a chromosome-22 K562 test using both released multiome clusters and author-defined candidate coordinates."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd
from scipy import io, sparse


def chr22(path):
    with gzip.open(path, "rt") as stream:
        reader = csv.reader(stream, delimiter="\t")
        header = next(reader)
        for values in reader:
            if values[0] == "chr22":
                yield dict(zip(header, values))


def location(row):
    return "chr22:" + row["start"] + "-" + row["end"]


def write_lines(path, header, rows):
    with path.open("w") as stream:
        w = csv.writer(stream, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def prepare(refs, out):
    out.mkdir(parents=True, exist_ok=False)
    uniform = list(chr22(refs/"P153-Xu-scores.tsv.gz"))
    default = list(chr22(refs/"P153-Xu-default.tsv.gz"))
    peaks = {location(r): (int(r["start"]), int(r["end"])) for r in uniform + default}
    ids = sorted(peaks, key=peaks.get)
    positions = {name: i for i, name in enumerate(ids)}
    # Annotated peaks are the 1-based closed GRanges printed by the authors. BED is 0-based half-open.
    bed = out/"reference-peaks.bed"
    with bed.open("w") as s:
        for name in ids:
            a, b = peaks[name]
            s.write(f"chr22\t{a-1}\t{b}\t{name}\n")
    rna = []
    for c in (1, 2):
        path = refs/f"P153-cluster{c}-rna_count_matrix.csv.gz"
        x = pd.read_csv(path, index_col=0)
        if not x.index.is_unique or not x.columns.is_unique:
            raise ValueError("Expected distinct released RNA gene names and cell barcodes within the cluster.")
        total = x.sum(axis=0)
        assert (total > 0).all()
        rna.append(np.log1p(x.astype(float).div(total, axis="columns") * 10000))
    rna = pd.concat(rna, axis=1, sort=False).fillna(0)
    assert rna.columns.is_unique
    cell_ids = list(rna.columns)
    cells = {cell: i for i, cell in enumerate(cell_ids)}
    binary = np.zeros((len(ids), len(cells)), dtype=np.uint8)
    for c in (1, 2):
        fragment = refs/f"P153-cluster{c}-atac_fragments.tsv.gz"
        args = ["bedtools", "intersect", "-a", str(bed), "-b", str(fragment), "-wa", "-wb"]
        with subprocess.Popen(args, stdout=subprocess.PIPE) as proc:
            for raw in proc.stdout:
                line = raw.decode().rstrip().split("\t")
                assert line[0] == line[4] == "chr22"
                binary[positions[line[3]], cells[line[7]]] = 1
            if proc.wait():
                raise ValueError("BEDTools fragment/peak intersection failed")
    write_lines(out/"features.tsv", ("feature","chromosome","start","end","strand"),
                ((n,"chr22",*peaks[n],"*") for n in ids))
    write_lines(out/"cells.tsv", ("cell",), ((n,) for n in cell_ids))
    io.mmwrite(str(out/"matrix.mtx"), sparse.coo_matrix(binary), field="integer", symmetry="general")
    expressed = set(rna.index[(rna.max(axis=1) > rna.min(axis=1))])
    # Preserve all published uniform pairs, including repeated keys and all-zero ATAC responses.
    uniform_pairs = [(r["TargetGene"],location(r)) for r in uniform if r["TargetGene"] in expressed]
    write_lines(out/"pairs.tsv", ("gene","feature"), uniform_pairs)
    windows, skipped = [], {"zero_accessible_peaks": 0, "single_nominal_peak": 0}
    default_names = {r["TargetGene"] for r in default}
    seen = set()
    with (refs/"P153-GenesTSS500.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            name = row["name"]
            if row["#chr"] != "chr22" or name not in expressed & default_names:
                continue
            if name in seen:
                raise ValueError("Chromosome-22 gene occurs twice in released TSS annotation: " + name)
            seen.add(name)
            a, b = int(row["start"]), int(row["end"])
            start = a + (b-a+1-500000)//2
            stop = start+499999
            all_hits = [i for i, n in enumerate(ids) if peaks[n][0] <= stop and peaks[n][1] >= start]
            if not any(binary[i].any() for i in all_hits):
                skipped["zero_accessible_peaks"] += 1
                continue
            if len(all_hits) == 1:
                skipped["single_nominal_peak"] += 1
                continue
            windows.append((name,"chr22",start,stop,"*"))
    write_lines(out/"windows.tsv", ("gene","chromosome","start","end","strand"), windows)
    gene_order = sorted({p[0] for p in uniform_pairs} | {p[0] for p in windows})
    expr = rna.loc[gene_order].T
    expr.index.name = "cell"
    expr.to_csv(out/"expression.tsv", sep="\t", float_format="%.17g")
    result = {"chromosome":"chr22","released_clusters":2,"cells":len(cells),"peak_ranges":len(ids),
              "positive_cell_peak_entries":int(binary.sum()),"public_uniform_chr22_rows":len(uniform),
              "public_default_chr22_rows":len(default),"submitted_uniform_pairs":len(uniform_pairs),
              "uniform_pairs_without_varying_query_expression":len(uniform)-len(uniform_pairs),
              "tested_default_windows":len(windows),"default_windows_excluded":skipped,
              "unique_input_genes":len(gene_order),"whole_reference_study_cells":7821}
    (out/"preparation.json").write_text(json.dumps(result,indent=2)+"\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("references", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    print(json.dumps(prepare(args.references,args.out)))
