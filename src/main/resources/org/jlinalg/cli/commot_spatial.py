"""Run the original COMMOT 0.0.3 spatial communication operation on prepared AnnData."""
import argparse
import json
import math
import platform
import re
import sys
from pathlib import Path


class MissingRuntime(Exception):
    pass


def runtime():
    try:
        try:
            from importlib import metadata
        except ImportError:  # Python 3.7 study environment
            import importlib_metadata as metadata
        version = metadata.version("commot")
        if version != "0.0.3":
            raise MissingRuntime(f"Found COMMOT {version}. Select a Python environment with COMMOT 0.0.3.")
        import anndata
        import commot
        import numpy
        import pandas
        import scipy.sparse
    except MissingRuntime:
        raise
    except Exception as e:
        raise MissingRuntime(f"COMMOT 0.0.3 dependencies could not load: {e}. "
                             "Select a compatible COMMOT Python environment and retry.") from e
    return anndata, commot, numpy, pandas, scipy.sparse, metadata


def check_ids(index, kind):
    if not index.is_unique or any(not isinstance(x, str) or not x.strip() or
                                  any(c in x for c in "\t\r\n") for x in index):
        raise ValueError(f"Use unique, nonempty {kind} identifiers without tab or newline characters.")


def read_expression(args, anndata, np, sparse):
    data = anndata.read_h5ad(args.input)
    if not data.n_obs or not data.n_vars or data.X is None:
        raise ValueError("Supply nonempty spot-by-gene expression in AnnData.X.")
    check_ids(data.obs_names, "spot")
    check_ids(data.var_names, "gene")
    values = data.X.data if sparse.issparse(data.X) else np.asarray(data.X)
    if values.dtype.kind not in "fiu" or not np.isfinite(values).all() or (values < 0).any():
        raise ValueError("AnnData.X must contain finite, nonnegative normalized expression.")
    # The release's heteromeric solver calls .toarray() on gene slices.
    data.X = sparse.csr_matrix(data.X)
    if args.spatial_key not in data.obsm:
        raise ValueError(f"Missing obsm[{args.spatial_key!r}]. Specify the coordinate matrix in this section.")
    coords = np.asarray(data.obsm[args.spatial_key])
    if coords.ndim != 2 or coords.shape[0] != data.n_obs or not coords.shape[1] or (
            coords.dtype.kind not in "fiu" or not np.isfinite(coords).all()):
        raise ValueError("Coordinates must be a finite numeric matrix with a row for every spot.")
    if "spatial_distance" in data.obsp:
        # COMMOT gives this slot precedence. Verify it honors the supplied coordinates.
        from scipy.spatial.distance import cdist
        distances = data.obsp["spatial_distance"]
        if sparse.issparse(distances):
            raise ValueError("COMMOT expects dense precomputed distances. Supply the coordinates "
                             "in an input without the sparse spatial_distance cache.")
        for start in range(0, data.n_obs, 128):
            stop = min(start + 128, data.n_obs)
            if not np.allclose(distances[start:stop], cdist(coords[start:stop], coords), rtol=1e-7, atol=1e-9):
                raise ValueError("obsp['spatial_distance'] disagrees with the selected coordinates. "
                                 "Remove the stale distance cache from the input or select matching coordinates.")
    prefix = "commot-" + args.database_name + "-"
    if any(k.startswith(prefix) for slots in (data.obsm, data.obsp, data.uns) for k in slots):
        raise ValueError("This database name already has COMMOT results in the input. Use a fresh name or input.")
    return data, coords


def ligand_table(args, ct, pd):
    if args.lr_table is None:
        original = ct.pp.ligand_receptor_database(database="CellChat", species="human",
                                                  signaling_type="Secreted Signaling")
    else:
        original = pd.read_csv(args.lr_table, sep="\t", dtype=str, keep_default_na=False)
        columns = ["ligand", "receptor", "pathway"]
        if list(original.columns) not in (columns, columns + ["signaling_type"]):
            raise ValueError("Supply TSV columns ligand, receptor, pathway and optionally signaling_type, in order.")
    if original.empty or any(not isinstance(v, str) or not v.strip() or v != v.strip()
                             or any(c in v for c in "\t\r\n/") for row in
                             original.iloc[:, :3].itertuples(index=False, name=None) for v in row):
        raise ValueError("Supply nonempty ligand, receptor and pathway identifiers without slash or delimiters.")
    return original


def check_output_names(filtered):
    pairs = filtered.iloc[:, :2].drop_duplicates()
    labels = [ligand + "-" + receptor for ligand, receptor in pairs.itertuples(index=False, name=None)]
    labels.extend(filtered.iloc[:, 2].unique())
    labels.append("total-total")
    if len(labels) != len(set(labels)):
        raise ValueError("Distinct ligands, receptors or pathways collide in COMMOT's output names.")


def run(args):
    if not args.out.is_dir() or any(args.out.iterdir()):
        raise ValueError("Supply an existing empty output directory.")
    if not (math.isfinite(args.distance) and args.distance > 0 and 0 <= args.min_cell_pct <= 1):
        raise ValueError("Supply a positive finite distance and an expression fraction in [0, 1].")
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", args.database_name):
        raise ValueError("Use a database name beginning with a letter or digit and containing only letters, digits, _, . or -.")
    anndata, ct, np, pd, sparse, metadata = runtime()
    data, coords = read_expression(args, anndata, np, sparse)
    original_spatial = data.obsm.get("spatial") if args.spatial_key != "spatial" else None
    data.obsm["spatial"] = coords
    original = ligand_table(args, ct, pd)
    filtered = ct.pp.filter_lr_database(original, data, min_cell_pct=args.min_cell_pct)
    if filtered.empty:
        raise ValueError("No ligand–receptor pairs passed COMMOT's filter. Check the species, gene symbols, "
                         "complex subunits and minimum expression fraction.")
    check_output_names(filtered)
    ct.tl.spatial_communication(data, database_name=args.database_name, df_ligrec=filtered,
                                dis_thr=args.distance, heteromeric=True, pathway_sum=True)
    if original_spatial is not None:
        data.obsm["spatial"] = original_spatial
    prefix = "commot-" + args.database_name + "-"
    info = data.uns[prefix + "info"]
    info["df_ligrec"].to_csv(args.out / "ligand-receptors.tsv", sep="\t", index=False)
    for role in ("sender", "receiver"):
        table = data.obsm[prefix + "sum-" + role]
        if not table.index.equals(data.obs_names) or not np.isfinite(table.values).all():
            raise ValueError(f"Original {role} table contains invalid values or reordered spot identifiers.")
        table.to_csv(args.out / (role + ".tsv"), sep="\t", index_label="spot", float_format="%.17g")
    matrices = []
    pathways = set(info["df_ligrec"]["pathway"])
    for name in sorted(data.obsp):
        if not name.startswith(prefix):
            continue
        matrix = data.obsp[name]
        if not sparse.issparse(matrix) or not np.isfinite(matrix.data).all() or (matrix.data < 0).any():
            raise ValueError(f"Original upstream matrix {name} has invalid transport values.")
        label = name[len(prefix):]
        kind = "total" if label == "total-total" else "pathway" if label in pathways else "pair"
        matrices.append(dict(matrix=name, kind=kind, nonzero_edges=int(matrix.count_nonzero()),
                             total_score=float(matrix.sum())))
    summary = pd.DataFrame(matrices)
    total = summary.loc[summary["kind"] == "total", "total_score"].item()
    if not np.isfinite(summary["total_score"]).all():
        raise ValueError("Original upstream transport totals overflowed.")
    summary.to_csv(args.out / "matrices.tsv", sep="\t", index=False, float_format="%.17g")
    data.write_h5ad(args.out / "augmented.h5ad")
    versions = {p:metadata.version(p) for p in ("commot", "anndata", "numpy", "scipy", "pandas", "scanpy")}
    report = dict(commot_version=versions["commot"], python_version=platform.python_version(), packages=versions,
                  spots=data.n_obs, genes=data.n_vars, spatial_key=args.spatial_key, distance=args.distance,
                  precomputed_spatial_distance="spatial_distance" in data.obsp, min_cell_pct=args.min_cell_pct,
                  database_name=args.database_name, database_source="explicit TSV" if args.lr_table else "human CellChat Secreted Signaling",
                  candidate_rows=len(original), passing_rows=len(filtered), modeled_interactions=len(info["df_ligrec"]),
                  heteromeric=True, pathway_sum=True, complex_expression_rule="min")
    (args.out / "runtime.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    warnings = []
    if total == 0:
        warnings.append("The original solver returned zero total signaling. Check coordinate units, the distance threshold and spatial overlap of expressed partners.")
    if filtered.iloc[:, :3].drop_duplicates().iloc[:, :2].duplicated().any():
        warnings.append("Some pairs belong to several pathways. COMMOT 0.0.3 assigns that pair's transport to its first listed pathway.")
    if warnings:
        (args.out / "WARNINGS.md").write_text("# COMMOT warnings\n\n" + "\n\n".join(warnings) + "\n", encoding="utf8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    p.add_argument("--spatial-key", default="spatial")
    p.add_argument("--distance", required=True, type=float)
    p.add_argument("--min-cell-pct", default=0.05, type=float)
    p.add_argument("--database-name", default="cellchat")
    p.add_argument("--lr-table", type=Path)
    args = p.parse_args()
    try:
        run(args)
    except MissingRuntime as error:
        print(f"SKIPPED: {error}", file=sys.stderr)
        return 3
    except Exception as error:
        print(f"ERROR: {type(error).__name__}: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
