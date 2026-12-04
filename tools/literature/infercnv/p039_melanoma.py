"""Reconstruct the two public Slide-tags melanoma count inputs for inferCNV 1.3.3."""
import argparse
import collections
import gzip
import hashlib
import json
import pathlib
import re
import subprocess


COHORTS = {
    "SCP2171": {"modality": "snRNA-seq", "published_cells": 4804, "published_median_umis": 2110},
    "SCP2176": {"modality": "multiome RNA", "published_cells": 2529, "published_median_umis": 5228},
}
CHROMOSOMES = ["chr" + str(i) for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
SEED = 3241


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return {"bytes": path.stat().st_size, "sha256": h.hexdigest()}


def texts(values):
    return [x.decode() if isinstance(x, bytes) else str(x) for x in values]


def gencode(path):
    locations = collections.defaultdict(set)
    with gzip.open(path, "rt") as stream:
        for line in stream:
            if line.startswith("#"):
                continue
            chrom, _, feature, start, end, _, _, _, meta = line.rstrip("\n").split("\t")
            if feature == "gene" and chrom in CHROMOSOMES:
                key = re.search(r'\bgene_id "([^"]+)"', meta).group(1).split(".")[0]
                locations[key].add((chrom, int(start), int(end)))
    return locations


def write_lines(path, lines):
    with path.open("w", encoding="utf-8", newline="\n") as stream:
        for line in lines:
            stream.write(str(line) + "\n")


def prepare(source, gtf, cohort, out):
    import h5py
    import numpy as np
    from scipy import io, sparse

    out.mkdir(parents=True)
    locations = gencode(gtf)
    with h5py.File(source, "r") as obj:
        cells = texts(obj["obs/_index"][:])
        genes = texts(obj["var/gene_ids"][:])
        names = texts(obj["var/_index"][:])
        field = obj["obs/cell_type"]
        cats = texts(field["categories"][:])
        label_codes = field["codes"][:]
        if min(label_codes) < 0:
            raise ValueError("Missing cell type")
        labels = [cats[i] for i in label_codes]
        layer = obj["layers/raw"]
        shape = tuple(layer.attrs["shape"])
        if (len(cells), len(genes)) != shape or len(set(cells)) != len(cells):
            raise ValueError("Count axes are inconsistent or duplicate cell identifiers exist")
        if len(genes) != len(set(genes)) or not {"tumour-1", "tumour-2"}.issubset(cats):
            raise ValueError("Input changed: check gene IDs and tumour/reference labels")
        if layer.attrs["encoding-type"] != "csc_matrix":
            raise ValueError("Expected published CSC count layer")
        data = layer["data"][:]
        if not np.all(np.isfinite(data) & (data >= 0) & (data == np.floor(data))):
            raise ValueError("Published layer contains noninteger, negative or nonfinite values")
        matrix = sparse.csc_matrix((data.astype(np.int32), layer["indices"][:], layer["indptr"][:]), shape=shape)
        umis = np.asarray(matrix.sum(axis=1)).ravel()
        coordinates = obj["obsm/spatial"][:].astype(float)
        if not np.isfinite(coordinates).all() or coordinates.shape != (len(cells), 2):
            raise ValueError("Missing spatial coordinates")
    # Use stable Ensembl IDs directly, retaining the identifier on each matched interval.
    # Exact duplicate symbols therefore never merge two genes.
    mapped, missing, ambiguous = [], [], []
    for gene in genes:
        coords = locations.get(gene, set())
        if len(coords) == 1:
            mapped.append((gene, *next(iter(coords))))
        elif coords:
            ambiguous.append(gene)
        else:
            missing.append(gene)
    mapped.sort(key=lambda x: (CHROMOSOMES.index(x[1]), x[2], x[3], x[0]))
    io.mmwrite(str(out / "counts.mtx"), matrix.T.tocoo(), field="integer", symmetry="general")
    write_lines(out / "features.txt", genes)
    write_lines(out / "cells.txt", cells)
    write_lines(out / "annotations.tsv", (c + "\t" + l for c, l in zip(cells, labels)))
    write_lines(out / "reference-groups.txt", (l for l in cats if l not in ("tumour-1", "tumour-2")))
    write_lines(out / "gene-order.tsv", ("\t".join(map(str, row)) for row in mapped))
    study = COHORTS[cohort]
    checks = {p.name: digest(p) for p in sorted(out.iterdir())}
    report = dict(study, cohort=cohort, figshare_member="slidetags/" + source.name,
                  original_h5ad=digest(source), coordinate_reference=digest(gtf),
                  layer="layers/raw", layer_encoding="csc_matrix", stored_dtype=str(data.dtype),
                  gene_identifier="var/gene_ids, unversioned Ensembl", genes=len(genes),
                  distinct_gene_symbols=len(set(names)), cells=len(cells), nonzeros=matrix.nnz,
                  molecules=int(umis.sum()), median_umis=float(np.median(umis)), cell_counts=dict(collections.Counter(labels)),
                  reference_cells=sum(l not in ("tumour-1","tumour-2") for l in labels),
                  spatial_rows=int(coordinates.shape[0]), uniquely_coordinate_mapped=len(mapped),
                  missing_coordinates=len(missing), ambiguous_coordinates=ambiguous,
                  gene_order_chromosomes=dict(collections.Counter(x[1] for x in mapped)), inputs=checks)
    (out / "input-summary.json").write_text(json.dumps(report, indent=2) + "\n")
    return report


def run_fit(args):
    paths = args.directory.resolve()
    out = args.out.resolve()
    if out.exists():
        raise ValueError("Output directory must be new")
    if args.mode == "direct":
        command = [str(args.rscript), "--vanilla", str(pathlib.Path(__file__).with_name("p039_infercnv.R")),
                   "direct", str(paths), str(out), str(args.threads), str(SEED)]
    else:
        command = ["java", "-Xmx2g", "-jar", str(args.jar), "infercnv", "--edition", "1.3.3",
                   "--format", "mtx", "--counts", str(paths / "counts.mtx"),
                   "--features", str(paths / "features.txt"), "--cells", str(paths / "cells.txt"),
                   "--annotations", str(paths / "annotations.tsv"), "--gene-order", str(paths / "gene-order.tsv"),
                   "--reference-groups", str(paths / "reference-groups.txt"), "--cutoff", "0.1",
                   "--cluster-by-groups", "true", "--denoise", "true", "--hmm", "true",
                   "--no-plot", "true", "--threads", str(args.threads), "--seed", str(SEED),
                   "--rscript", str(args.rscript), "--out", str(out)]
    subprocess.run(command, check=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="action", required=True)
    prep = sub.add_parser("prepare")
    prep.add_argument("--cohort", choices=COHORTS, required=True)
    prep.add_argument("--source", type=pathlib.Path, required=True)
    prep.add_argument("--gtf", type=pathlib.Path, required=True)
    prep.add_argument("--out", type=pathlib.Path, required=True)
    fit = sub.add_parser("fit")
    fit.add_argument("--mode", choices=("direct", "packaged"), required=True)
    fit.add_argument("--directory", type=pathlib.Path, required=True)
    fit.add_argument("--out", type=pathlib.Path, required=True)
    fit.add_argument("--jar", type=pathlib.Path)
    fit.add_argument("--threads", type=int, default=4)
    fit.add_argument("--rscript", type=pathlib.Path, required=True)
    args = p.parse_args()
    if args.action == "prepare":
        print(json.dumps(prepare(args.source, args.gtf, args.cohort, args.out), indent=2))
    else:
        run_fit(args)


if __name__ == "__main__":
    main()
