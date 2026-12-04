"""Replay tissue and segmented-cell Stereopy controls for the three cited package releases."""
import argparse
import collections
import csv
import gzip
import hashlib
import json
import subprocess
import sys
from pathlib import Path


def cases(version):
    if version == "1.1.0":
        return [("gem40-seurat", "gem", 40, "seurat", True, True),
                ("bgef40-seurat", "gef", 40, "seurat", True, True),
                ("cgef-seurat", "cell", None, "seurat", True, True),
                ("gem30", "gem", 30, "scanpy", False, False),
                ("gem50", "gem", 50, "scanpy", False, False)]
    return [("bgef30", "gef", 30, "scanpy", True, False),
            ("bgef50", "gef", 50, "scanpy", True, False),
            ("gem50", "gem", 50, "scanpy", True, False)]


def paths(args, kind):
    return args.fixtures / {"gef": "qualification.gef", "gem": "qualification.gem.gz",
                            "cell": "qualification.cellbin.gef"}[kind]


def source_and_packaged(args):
    from run_stereopy import run
    for name, kind, units, flavor, raw, qc in cases(args.version):
        if (args.only == "cell" and kind != "cell" or args.only == "tissue" and kind == "cell" or
                args.only == "gef" and kind == "gem" or args.only == "gem" and kind != "gem"):
            continue
        source = paths(args, kind)
        fmt = "gem" if kind == "gem" else "gef"
        bin_type = "cell_bins" if kind == "cell" else "bins"
        output = args.workdir / (args.version + "-" + name)
        if args.phase == "direct":
            run(argparse.Namespace(version=args.version, input=source, format=fmt,
                                   bin_type=bin_type, bin_size=units, flavor=flavor,
                                   qc=qc, raw_checkpoint=raw, out=output))
        else:
            cmd = ["java", "-jar", str(args.jar), "stereopy-convert", "--version", args.version,
                   "--input", str(source), "--format", fmt, "--bin-type", bin_type, "--flavor", flavor,
                   "--python", sys.executable, "--out", str(output)]
            if units is not None:
                cmd.extend(["--bin-size", str(units)])
            if qc:
                cmd.append("--cal-qc")
            if raw:
                cmd.append("--raw-checkpoint")
            subprocess.run(cmd, check=True)


def checked_equal(x, y):
    import numpy as np
    import pandas as pd
    from scipy import sparse
    if sparse.issparse(x):
        assert sparse.issparse(y) and x.shape == y.shape and x.dtype == y.dtype
        assert (x.tocsr() != y.tocsr()).nnz == 0
    elif isinstance(x, pd.DataFrame):
        pd.testing.assert_frame_equal(x, y)
    elif isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            checked_equal(x[k], y[k])
    else:
        np.testing.assert_array_equal(x, y)


def count_reference(path, kind, units, version):
    import h5py
    expected = collections.Counter()
    if kind == "gem":
        with gzip.open(path, "rt") as stream:
            rows = list(csv.DictReader((l for l in stream if not l.startswith("#")), delimiter="\t"))
        minx = min(int(r["x"]) for r in rows)
        miny = min(int(r["y"]) for r in rows)
        for r in rows:
            x, y = int(r["x"]), int(r["y"])
            if version == "0.12.1":
                x = (x-minx)//units*units + minx + units//2
                y = (y-miny)//units*units + miny + units//2
            else:
                x, y = x//units*units, y//units*units
            expected[x, y, r["geneID"]] += int(r["MIDCount"])
    else:
        with h5py.File(path) as f:
            if kind == "gef":
                tab = f["geneExp/bin" + str(units)]
                records = tab["expression"][:]
                for gene in tab["gene"][:]:
                    start, n = int(gene["offset"]), int(gene["count"])
                    for r in records[start:start+n]:
                        expected[int(r["x"]), int(r["y"]), gene["gene"].decode()] += int(r["count"])
            else:
                tab = f["cellBin"]
                genes = tab["gene"][:]["geneName"]
                records = tab["cellExp"][:]
                for c in tab["cell"][:]:
                    start, n = int(c["offset"]), int(c["geneCount"])
                    for r in records[start:start+n]:
                        expected[int(c["x"]), int(c["y"]), genes[r["geneID"]].decode()] += int(r["count"])
    return expected


def compare(args):
    import anndata
    import numpy as np
    out = {"generated_fixture": json.loads((args.fixtures / "source.json").read_text()), "cases": []}
    out["source_cell_reader_override"] = "Stereopy 1.1.0 with GEFpy 1.1.20 for the validated tissue/segmented GEF conversions. Legacy GEFpy 1.1.1 failed independent primary gene-axis and cell-count checks."
    out["jar_sha256"] = hashlib.sha256(args.jar.read_bytes()).hexdigest()
    for version in ("0.12.1", "1.1.0", "1.5.1"):
        for name, kind, units, flavor, raw, qc in cases(version):
            if args.only == "tissue" and kind == "cell" or args.only == "cell" and kind != "cell":
                continue
            label = version + "-" + name
            fixed_gef = version == "1.1.0" and kind != "gem" and args.fixed_direct
            direct_folder = args.fixed_direct if fixed_gef else args.direct
            original = anndata.read_h5ad(direct_folder / label / "section.h5ad")
            packaged = anndata.read_h5ad(args.workdir / label / "results" / "section.h5ad")
            for attr in ["X", "obs", "var", "uns"]:
                checked_equal(getattr(original, attr), getattr(packaged, attr))
            for key in ["obsm", "varm", "obsp", "varp", "layers"]:
                checked_equal(dict(getattr(original, key)), dict(getattr(packaged, key)))
            assert (original.raw is None) == (packaged.raw is None)
            if original.raw is not None:
                checked_equal(original.raw.X, packaged.raw.X)
                checked_equal(original.raw.var, packaged.raw.var)
                checked_equal(original.raw.obs_names, packaged.raw.obs_names)
            ref = count_reference(paths(args, kind), kind, units, version)
            expr = original.X.tocoo()
            pos = np.asarray(original.obsm["spatial"])
            got = collections.Counter()
            for i,j,value in zip(expr.row, expr.col, expr.data):
                if value:
                    got[int(pos[i,0]), int(pos[i,1]), original.var_names[j]] += int(value)
            if got != ref:
                raise ValueError("Original matrix vs independent count map mismatch: " + label +
                                 " example " + str(list((got-ref).items())[:2]) +
                                 " expected " + str(list((ref-got).items())[:2]))
            out["cases"].append({"case": label, "source": kind, "bin_size": units,
                                 "flavor": flavor, "cal_qc": qc, "raw_checkpoint": raw,
                                 "shape": list(original.shape), "unique_coordinate_gene_entries": len(ref),
                                 "count_sum": sum(ref.values()), "identical_matrix_and_annotations": True,
                                 "raw_present": original.raw is not None, "uns_keys": sorted(original.uns.keys()),
                                 "obs_columns": original.obs.columns.tolist(), "var_columns": original.var.columns.tolist()})
    out["interpretation"] = "The same original GEFpy-generated tissue and segmented-cell controls were used for the named release profiles. Every nonzero expression count was independently decoded from the format, indexed by coordinates and gene, and checked against the source result. The public study tissue GEMs have separate provenance."
    args.report.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


def native(args):
    import anndata
    import numpy as np
    from scipy.io import mmread
    from scipy.sparse import csr_matrix
    cases_out = []
    for size in [30, 40, 50]:
        name = "1.1.0-gem" + str(size) + ("-seurat" if size == 40 else "")
        adata = anndata.read_h5ad(args.direct / name / "section.h5ad")
        target = args.workdir / ("native-" + str(size))
        cmd = ["java", "-jar", str(args.jar), "stereopy-bin-gem", "--input",
               str(args.fixtures / "qualification.gem.gz"), "--bin-size", str(size), "--out", str(target)]
        subprocess.run(cmd, check=True)
        results = target / "results"
        with gzip.open(results / "matrix.mtx.gz", "rb") as f:
            x = csr_matrix(mmread(f))
        with (results / "spots.tsv").open() as f:
            obs = list(csv.DictReader(f, delimiter="\t"))
        with (results / "genes.tsv").open() as f:
            genes = [r["gene_id"] for r in csv.DictReader(f, delimiter="\t")]
        np.testing.assert_array_equal(adata.obs_names, [r["spot"] for r in obs])
        np.testing.assert_array_equal(adata.var_names, genes)
        np.testing.assert_array_equal(adata.obsm["spatial"], [(int(r["x"]),int(r["y"])) for r in obs])
        assert x.shape == adata.shape and (x != adata.X).nnz == 0
        cases_out.append({"bin_size": size, "shape": list(x.shape), "nonzero": int(x.count_nonzero()),
                          "count_sum": int(x.sum()), "identical_axes_coordinates_and_counts": True})
    args.report.write_text(json.dumps({"jar_sha256": hashlib.sha256(args.jar.read_bytes()).hexdigest(),
                                       "stereopy_reference": "1.1.0", "cases": cases_out}, indent=2) + "\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("phase", choices=["direct", "packaged", "compare", "native"])
    p.add_argument("--fixtures", type=Path, required=True)
    p.add_argument("--workdir", type=Path, required=True)
    p.add_argument("--fixed-direct", type=Path, help="Override the v1.1.0 direct segmented-cell result root with the fixed GEFpy profile")
    p.add_argument("--only", choices=["all", "cell", "tissue", "gef", "gem"], default="all")
    p.add_argument("--version", choices=["0.12.1", "1.1.0", "1.5.1"])
    p.add_argument("--jar", type=Path)
    p.add_argument("--direct", type=Path, help="Directory with results of original invocations")
    p.add_argument("--report", type=Path)
    a = p.parse_args()
    if a.phase == "compare":
        compare(a)
    elif a.phase == "native":
        native(a)
    else:
        source_and_packaged(a)
