"""Independently verify packaged COMMOT outputs against 0.0.3 and its documented example."""
import argparse
import hashlib
try:
    from importlib import metadata
except ImportError:  # Python 3.7 used by the original study environment
    import importlib_metadata as metadata
import json
from pathlib import Path

import anndata
import commot
import numpy as np
import pandas as pd
from scipy import sparse


def require(condition, message):
    if not condition:
        raise ValueError(message)


def fixture(out):
    out.mkdir(exist_ok=False)
    genes = ["LigA", "RecA", "RecB", "RecC"]
    expr = sparse.csr_matrix([[1, 0, 0, 0], [2, 0, 0, 0], [0, 1, 1, 4], [0, 3, 4, 1]], dtype=float)
    data = anndata.AnnData(X=expr, var=pd.DataFrame(index=genes),
                           obs=pd.DataFrame(index=["0", "1", "2", "3"]))
    data.obsm["spatial"] = np.array([[0, 0], [1, 0], [0, 1], [1, 2]], dtype=float)
    data.write_h5ad(out / "four-spots.h5ad")
    pairs = pd.DataFrame([["LigA", "RecA_RecB", "PathwayA"], ["LigA", "RecC", "PathwayA"]],
                         columns=["ligand", "receptor", "pathway"])
    pairs.to_csv(out / "pairs.tsv", sep="\t", index=False)


def canonical(matrix):
    mat = sparse.csr_matrix(matrix, copy=False)
    if mat.has_canonical_format and np.count_nonzero(mat.data) == mat.nnz:
        return mat
    mat = mat.copy()
    mat.sum_duplicates()
    mat.eliminate_zeros()
    mat.sort_indices()
    return mat


def difference(a, b):
    require(a.shape == b.shape, "Shape mismatch")
    maximum = 0.0
    # Keep verification bounded for cell-by-cell transport and expression arrays.
    aa, bb = a.ravel(), b.ravel()
    for offset in range(0, aa.size, 1000000):
        x, y = aa[offset:offset+1000000], bb[offset:offset+1000000]
        require(np.isfinite(x).all() and np.isfinite(y).all(), "Nonfinite value")
        np.testing.assert_allclose(x, y, rtol=1e-7, atol=1e-9)
        maximum = max(maximum, float(np.max(np.abs(x-y))))
    return maximum


def compare_sparse(a, b):
    require(a.shape == b.shape and a.nnz == b.nnz, "Sparse matrix shape or size mismatch")
    np.testing.assert_array_equal(a.indptr, b.indptr)
    for offset in range(0, a.nnz, 1000000):
        np.testing.assert_array_equal(a.indices[offset:offset+1000000], b.indices[offset:offset+1000000])
    return difference(a.data, b.data)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as source:
        for block in iter(lambda: source.read(4*1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def reference(args, actual):
    data = anndata.read_h5ad(args.input)
    data.X = sparse.csr_matrix(data.X)
    coords = np.asarray(data.obsm[args.spatial_key])
    require(actual.obs_names.equals(data.obs_names) and actual.var_names.equals(data.var_names),
            "Packaged spot or gene identity differs from the original input")
    coordinate_diff = difference(np.asarray(actual.obsm[args.spatial_key]), coords)
    if "spatial" in data.obsm:
        coordinate_diff = max(coordinate_diff, difference(np.asarray(actual.obsm["spatial"]), np.asarray(data.obsm["spatial"])))
    data.obsm["spatial"] = coords
    if args.lr_table:
        pairs = pd.read_csv(args.lr_table, sep="\t", dtype=str, keep_default_na=False)
    else:
        pairs = commot.pp.ligand_receptor_database(database="CellChat", species="human",
                                                   signaling_type="Secreted Signaling")
    passing = commot.pp.filter_lr_database(pairs, data, min_cell_pct=args.min_cell_pct)
    if args.upstream_pairs:
        saved = pd.read_csv(args.upstream_pairs, sep="\t", dtype=str, keep_default_na=False)
        np.testing.assert_array_equal(saved.values, passing.values)
    expected_pairs = passing.iloc[:, :3].drop_duplicates().reset_index(drop=True)
    expected_pairs.columns = ["ligand", "receptor", "pathway"]
    if args.upstream_result:
        direct = anndata.read_h5ad(args.upstream_result)
        require(data.obs_names.equals(direct.obs_names) and data.var_names.equals(direct.var_names),
                "External upstream result has different spot or gene identifiers")
        coordinate_diff = max(coordinate_diff, difference(np.asarray(direct.obsm["spatial"]), coords))
        source_diff = compare_sparse(canonical(direct.X), canonical(data.X))
    else:
        # Invoke the authors' original solver directly. No packaged bridge code is imported.
        commot.tl.spatial_communication(data, database_name=args.database_name, df_ligrec=passing,
                                        dis_thr=args.distance, heteromeric=True, pathway_sum=True)
        direct = data
        source_diff = 0.0
    return direct, expected_pairs, coordinate_diff, source_diff


def verify(args):
    require(not args.report.exists(), "Choose a fresh report path")
    prefix = "commot-" + args.database_name + "-"
    actual = anndata.read_h5ad(args.results / "augmented.h5ad")
    direct, expected_pairs, coordinate_difference, input_difference = reference(args, actual)
    expression_difference = max(input_difference, compare_sparse(canonical(actual.X), canonical(direct.X)))
    info = direct.uns[prefix + "info"]
    ref_pairs = info["df_ligrec"].reset_index(drop=True)
    packaged_info = actual.uns[prefix + "info"]
    pair_file = pd.read_csv(args.results / "ligand-receptors.tsv", sep="\t", dtype=str, keep_default_na=False)
    for candidate in [ref_pairs, packaged_info["df_ligrec"], pair_file]:
        require(list(candidate.columns) == list(expected_pairs.columns), "Effective ligand-pair schema differs")
        np.testing.assert_array_equal(candidate.values, expected_pairs.values)
    settings = json.loads((args.results / "runtime.json").read_text(encoding="utf8"))
    require(settings["commot_version"] == "0.0.3" and settings["database_name"] == args.database_name
            and settings["spatial_key"] == args.spatial_key and settings["distance"] == args.distance
            and settings["min_cell_pct"] == args.min_cell_pct and settings["heteromeric"] and settings["pathway_sum"],
            "Packaged runtime parameters differ")
    require(packaged_info["distance_threshold"] == info["distance_threshold"] == args.distance,
            "Stored radius disagrees")
    keys = {k for k in direct.obsp if k.startswith(prefix)}
    require(keys == {k for k in actual.obsp if k.startswith(prefix)}, "Transport matrix names differ")
    summary = pd.read_csv(args.results / "matrices.tsv", sep="\t", keep_default_na=False).set_index("matrix")
    require(summary.index.is_unique and set(summary.index) == keys, "Matrix summary coverage differs")
    tables = {}
    max_marginal = 0.0
    for role in ["sender", "receiver"]:
        key = prefix + "sum-" + role
        frame = pd.read_csv(args.results / (role + ".tsv"), sep="\t", dtype={"spot":str},
                            keep_default_na=False, float_precision="round_trip").set_index("spot")
        expected_frame = direct.obsm[key]
        require(frame.index.tolist() == direct.obs_names.tolist() and set(frame.columns) == set(expected_frame.columns),
                role + " file identifiers differ from source")
        packaged_frame = actual.obsm[key]
        require(packaged_frame.index.tolist() == direct.obs_names.tolist() and set(packaged_frame.columns) ==
                set(expected_frame.columns), role + " AnnData identifiers differ")
        for candidate in (frame, packaged_frame):
            for column in expected_frame.columns:
                max_marginal = max(max_marginal, difference(candidate[column].to_numpy(), expected_frame[column].to_numpy()))
        tables[role] = frame
    pair_names = {lig + "-" + rec for lig, rec in ref_pairs.iloc[:, :2].itertuples(index=False, name=None)}
    pathways = set(ref_pairs.pathway)
    max_transport = 0.0
    entries = 0
    pathway_totals = {}
    golden = {"LigA-RecA_RecB":0.600000000000005, "LigA-RecC":0.9000000000039632,
              "PathwayA":1.5000000000039682, "total-total":1.5000000000039682}
    if args.release_example:
        require({prefix + k for k in golden} == keys, "Fixture matrix set differs from the COMMOT docstring")
    for key in sorted(keys):
        a = canonical(actual.obsp[key])
        b = canonical(direct.obsp[key])
        max_transport = max(max_transport, compare_sparse(a, b))
        entries += int(b.nnz)
        label = key[len(prefix):]
        if label == "total-total":
            kind = "total"
        elif label in pathways:
            kind = "pathway"
            pathway_totals[label] = dict(nonzero_edges=int(b.nnz), total_score=float(b.sum()))
        else:
            require(label in pair_names, "Unrecognized signaling matrix " + label)
            kind = "pair"
        require(summary.loc[key, "kind"] == kind and int(summary.loc[key, "nonzero_edges"]) == b.nnz,
                "TSV matrix count or type disagrees: " + label)
        difference(np.asarray([summary.loc[key, "total_score"]]), np.asarray([float(b.sum())]))
        across_receivers = np.asarray(b.sum(axis=1)).ravel()
        across_senders = np.asarray(b.sum(axis=0)).ravel()
        max_marginal = max(max_marginal, difference(tables["sender"]["s-"+label].to_numpy(), across_receivers),
                           difference(tables["receiver"]["r-"+label].to_numpy(), across_senders))
        if args.release_example:
            require(b.shape == (4, 4) and b.nnz == 1 and b[0, 2] > 0, "Unexpected fixture support")
            np.testing.assert_allclose(b[0, 2], golden[label], rtol=1e-7, atol=1e-9)
    report = dict(commot_version=metadata.version("commot"), spots=direct.n_obs, genes=direct.n_vars,
                  distance=args.distance, min_cell_pct=args.min_cell_pct, modeled_interactions=len(ref_pairs),
                  compared_matrices=len(keys), nonzero_entries_compared=entries, coordinates_agreed=True,
                  max_absolute_coordinate_difference=coordinate_difference,
                  max_absolute_expression_difference=expression_difference, max_absolute_transport_difference=max_transport,
                  max_absolute_marginal_difference=max_marginal, pathway_totals=pathway_totals,
                  documented_release_example_checked=args.release_example)
    paths = {"verifier":Path(__file__), "input_h5ad":args.input, "packaged_h5ad":args.results/"augmented.h5ad",
             "solver_source":Path(commot.__file__).parent/"tools"/"_spatial_communication.py",
             "transport_source":Path(commot.__file__).parent/"_optimal_transport"/"_cot.py"}
    for name, path in [("direct_h5ad",args.upstream_result), ("direct_filtered_pairs",args.upstream_pairs),
                       ("declared_lr_table",args.lr_table)]:
        if path:
            paths[name] = path
    report["sha256"] = {key:sha(path) for key,path in paths.items()}
    report["reference_mode"] = "existing independent upstream result" if args.upstream_result else "fresh direct upstream run"
    args.report.write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    commands = p.add_subparsers(dest="command", required=True)
    create = commands.add_parser("fixture")
    create.add_argument("--out", type=Path, required=True)
    check = commands.add_parser("verify")
    check.add_argument("--input", required=True, type=Path)
    check.add_argument("--results", required=True, type=Path, help="Packaged CLI results directory")
    check.add_argument("--report", type=Path, required=True)
    check.add_argument("--database-name", default="cellchat")
    check.add_argument("--lr-table", type=Path)
    check.add_argument("--spatial-key", default="spatial")
    check.add_argument("--distance", type=float, required=True)
    check.add_argument("--min-cell-pct", type=float, default=0.05)
    check.add_argument("--upstream-result", type=Path, help="Completed original independent solver's H5AD")
    check.add_argument("--upstream-pairs", type=Path, help="Original upstream filtered pairs TSV, in source order")
    check.add_argument("--release-example", action="store_true")
    args = p.parse_args()
    require(metadata.version("commot") == "0.0.3", "Use the original COMMOT 0.0.3 package")
    if args.command == "fixture":
        fixture(args.out)
    else:
        verify(args)


if __name__ == "__main__":
    main()
