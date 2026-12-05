"""Compare native SnapATAC2 QC and sparse tiles to independent original-release products.

Keep the input recordings, barcode-level tables and H5AD matrices in the analysis
directory. The JSON report contains aggregate software checks only.
"""
import argparse
from collections import Counter
import csv
import gzip
from importlib.metadata import version as installed_version
import json
from pathlib import Path


def opener(path):
    return gzip.open(path, "rt", encoding="utf8") if str(path).endswith(".gz") else path.open(encoding="utf8")


def read_rows(path):
    with opener(path) as f:
        yield from csv.DictReader(f, delimiter="\t")


def edge_input(folder, edition):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "chrom.sizes").write_text("chrY\t82\nchrUn3\t59\nchrM\t51\nchr1\t2505\n")
    (folder / "genes.gff3").write_text(
        "chr1\ts\ttranscript\t1\t6\t.\t+\t.\tID=t\n"
        "chr1\ts\ttranscript\t1\t6\t.\t+\t.\tID=t_duplicate\n"
        "chr1\ts\ttranscript\t1\t1\t.\t-\t.\tID=r\n"
        "chr1\ts\texon\t35\t36\t.\t+\t.\tID=ignored\n")
    records = ["chr1\t35\t36\tmany\t1"] * 128 + ["chr1\t35\t36\tover\t1"] * 129
    records += ["chrY\t0\t82\tmito-and-Y\t3", "chrM\t0\t51\tmito-and-Y\t1",
                "chr1\t0\t1\torigin\t2", "chr1\t2499\t2505\tedge\t1",
                "chrUn3\t0\t59\torigin\t2", "chr1\t2500\t2505\tedge\t2"]
    if edition == "2.4.0":
        records += ["chr1\t499\t501\tsingle\t.\t+", "chr1\t499\t501\tsingle\t2\t-",
                    "chr1\t10\t11\tsingle", "chr1\t10\t11\tsingle\t1\t."]
    (folder / "fragments.tsv").write_text("\n".join(records) + "\n")


def edge_source(folder, edition):
    import snapatac2 as snap
    import numpy as np
    assert installed_version("snapatac2") == edition
    folder.mkdir(parents=True, exist_ok=True)
    edge_input(folder, edition)
    fragments, annotation = str(folder / "fragments.tsv"), str(folder / "genes.gff3")
    sizes = {k: int(v) for k, v in (x.split() for x in (folder/"chrom.sizes").read_text().splitlines())}
    if edition == "1.99.99.3":
        obj = snap.pp.import_data(fragments, annotation, sizes, output=str(folder/"tiles.h5ad"),
                                  min_num_fragments=0, min_tsse=0, sorted_by_barcode=False, n_jobs=1)
        frame = obj.obs
        snap.pp.make_tile_matrix(obj, bin_size=500, n_jobs=1)
    else:
        obj = snap.pp.import_data(fragments, file=folder/"tiles.h5ad", gene_anno=annotation, chrom_size=sizes,
                                  min_num_fragments=0, min_tsse=0, sorted_by_barcode=False, n_jobs=1)
        frame = obj.obs[:].to_pandas()
        snap.pp.add_tile_matrix(obj, bin_size=500, n_jobs=1)
    field_names = ["n_fragment", "tsse", "frac_dup", "frac_mito"]
    with (folder/"qc-original.tsv").open("w", encoding="utf8") as f:
        print("barcode", *field_names, "keep", file=f, sep="\t")
        ids = list(obj.obs_names)
        for i in sorted(range(len(ids)), key=ids.__getitem__):
            print(ids[i], *(float(np.asarray(frame[k])[i]) for k in field_names), "true", file=f, sep="\t")
    if hasattr(obj, "close"):
        obj.close()
    else:
        obj.file.close()


def compare(native, original, fragments, edition):
    import h5py
    from scipy.sparse import csr_matrix
    import numpy as np
    import scipy.io

    expected = list(read_rows(original/"qc-original.tsv"))
    observed = list(read_rows(native/"qc.tsv"))
    ids = [r["barcode"] for r in expected]
    assert ids == sorted(ids) == [r["barcode"] for r in observed]
    numeric = {}
    for key in ("n_fragment", "tsse", "frac_dup", "frac_mito"):
        a = np.array([float(r[key]) for r in expected])
        b = np.array([float(r[key]) for r in observed])
        assert np.array_equal(a, b, equal_nan=True), key
        numeric[key] = {"compared": int(a.size), "max_absolute_difference": float(np.max(abs(a-b)))}
    keep = [r["keep"].lower() for r in observed]
    assert keep == [r["keep"].lower() for r in expected]

    sizes = Counter()
    with opener(fragments) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            row = line.rstrip().split("\t")
            if edition != "2.4.0" or len(row) < 6 or row[5] == ".":
                sizes[(row[3], int(row[2]) - int(row[1]))] += 1
    observed_sizes = {(x["barcode"], int(x["length_bp"])): int(x["fragment_rows"])
                      for x in read_rows(native / "fragment-sizes.tsv.gz")}
    assert observed_sizes == sizes

    matrix = scipy.io.mmread(native/"tiles.mtx.gz").tocsr()
    barcodes = [r["barcode"] for r in read_rows(native/"tile-barcodes.tsv")]
    assert barcodes == [key for key, flag in zip(ids,keep) if flag == "true"]
    # Read only independently emitted CSR data and axes. Legacy has a custom,
    # unrelated obsm/base_count encoding incompatible with later AnnData.
    with h5py.File(original/"tiles.h5ad") as source:
        obs_names = list(source["obs"][source["obs"].attrs["_index"]].asstr()[:])
        feature_names = list(source["var"][source["var"].attrs["_index"]].asstr()[:])
        x = source["X"]
        assert x.attrs["encoding-type"] == "csr_matrix"
        original_matrix = csr_matrix((x["data"][:], x["indices"][:], x["indptr"][:]),
                                     shape=tuple(x.attrs["shape"]))
    assert set(barcodes) == set(obs_names) and len(barcodes) == len(obs_names)
    lookup = {k:i for i,k in enumerate(obs_names)}
    original_matrix = original_matrix[[lookup[key] for key in barcodes], :].tocsr()
    original_matrix.eliminate_zeros()
    assert matrix.shape == original_matrix.shape
    next_col = 0
    for chrom in read_rows(native/"tile-chromosomes.tsv"):
        assert int(chrom["first_column"]) == next_col+1
        length, step = int(chrom["length_bp"]), int(chrom["bin_size"])
        assert int(chrom["n_tiles"]) == (length+step-1)//step
        for left in range(0,length,step):
            assert feature_names[next_col] == f'{chrom["chromosome"]}:{left}-{min(left+step,length)}'
            next_col += 1
    assert next_col == matrix.shape[1]
    mismatch = (original_matrix != matrix).nnz
    assert not mismatch, f"{mismatch} unequal cell × genomic tile counts"
    return {"edition":edition, "input_barcodes":len(ids), "retained_barcodes":len(barcodes),
            "qc_numeric":numeric, "keep_or_order_differences":0,
            "fragment_rows_in_paired_length_diagnostic":sum(sizes.values()),
            "barcode_length_groups":len(sizes), "barcode_length_count_differences":0,
            "tile_columns":matrix.shape[1], "tile_shape_entries":matrix.shape[0]*matrix.shape[1],
            "tile_nonzero_entries":matrix.nnz, "tile_axis_differences":0, "tile_value_differences":mismatch}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_subparsers(dest="op", required=True)
    edge = mode.add_parser("source-edge")
    edge.add_argument("folder", type=Path)
    edge.add_argument("edition")
    test = mode.add_parser("compare")
    for key in ("native", "original", "fragments"):
        test.add_argument(key, type=Path)
    test.add_argument("edition")
    test.add_argument("report", type=Path)
    a = p.parse_args()
    if a.op == "source-edge":
        edge_source(a.folder, a.edition)
    else:
        result = compare(a.native, a.original, a.fragments, a.edition)
        a.report.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
