"""Export spot-level vector fields calculated by the original COMMOT 0.0.3 direction routine."""
import argparse
import json
import platform
import sys
from pathlib import Path


class MissingRuntime(Exception):
    pass


def runtime():
    try:
        try:
            from importlib import metadata
        except ImportError:
            import importlib_metadata as metadata
        version = metadata.version("commot")
        if version != "0.0.3":
            raise MissingRuntime(f"Found COMMOT {version}. Select an environment with COMMOT 0.0.3.")
        import anndata
        import commot
        import numpy
        import pandas
        from scipy import sparse
    except MissingRuntime:
        raise
    except Exception as error:
        raise MissingRuntime(f"Cannot load the COMMOT 0.0.3 runtime: {error}. Select a compatible Python environment.") from error
    return anndata, commot, numpy, pandas, sparse, metadata


def selections(args):
    if bool(args.ligand) != bool(args.receptor):
        raise ValueError("A ligand–receptor selection requires both --ligand and --receptor.")
    if sum([bool(args.pathway), bool(args.ligand), args.total]) != 1:
        raise ValueError("Select named pathways, one ligand–receptor pair, or the total.")
    if args.pathway:
        if len(args.pathway) != len(set(args.pathway)):
            raise ValueError("Supply each pathway once.")
        return [("pathway", "", "", p, p) for p in args.pathway]
    if args.ligand:
        return [("pair", args.ligand, args.receptor, "", args.ligand + "-" + args.receptor)]
    return [("total", "", "", "", "total-total")]


def run(args):
    if not args.out.is_dir() or any(args.out.iterdir()):
        raise ValueError("Supply an existing empty output directory.")
    if args.k < 1:
        raise ValueError("Supply a positive number of strongest neighbors with --k.")
    layers = selections(args)
    if not args.database_name.strip() or any(c in args.database_name for c in "\r\n\t/"):
        raise ValueError("Supply a valid COMMOT database name.")
    anndata, ct, np, pd, sparse, metadata = runtime()
    data = anndata.read_h5ad(args.input)
    if args.spatial_key not in data.obsm or data.n_obs == 0:
        raise ValueError("Specify coordinates in obsm for a nonempty augmented AnnData object.")
    if not data.obs_names.is_unique or any(not isinstance(x, str) or not x.strip()
                                           or any(c in x for c in "\r\n\t") for x in data.obs_names):
        raise ValueError("Every spot must have a unique, nonempty identifier without tab or newline characters.")
    coords = np.asarray(data.obsm[args.spatial_key])
    if coords.ndim != 2 or coords.shape[0] != data.n_obs or not coords.shape[1] or (
            coords.dtype.kind not in "fiu" or not np.isfinite(coords).all()):
        raise ValueError("Coordinates must be a finite numeric matrix with a row for every spot.")
    data.obsm["spatial"] = coords
    prefix = "commot-" + args.database_name + "-"
    info = data.uns.get(prefix + "info", {}).get("df_ligrec")
    for kind, ligand, receptor, pathway, label in layers:
        if any(c in label for c in "\r\n\t/") or not label.strip():
            raise ValueError("Supply nonempty names without slash, tab or newline characters.")
        name = prefix + label
        if name not in data.obsp:
            raise ValueError(f"Missing obsp[{name!r}]. Supply an augmented object containing that signaling matrix.")
        if info is not None and kind != "total":
            if kind == "pathway":
                known = pathway in set(info["pathway"])
            else:
                known = ((info["ligand"] == ligand) & (info["receptor"] == receptor)).any()
            if not known:
                raise ValueError(f"The selected {kind} is absent from the stored ligand–receptor metadata: {label}")
        matrix = data.obsp[name]
        if not sparse.issparse(matrix) or matrix.shape != (data.n_obs, data.n_obs) or (
                matrix.dtype.kind not in "fiu" or not np.isfinite(matrix.data).all() or (matrix.data < 0).any()):
            raise ValueError(f"Supply a finite nonnegative sparse spot-by-spot transport matrix for {name}.")
    reports = []
    warning_layers = []
    with (args.out / "directions.tsv").open("x", encoding="utf8", newline="") as target:
        for kind, ligand, receptor, pathway, label in layers:
            ct.tl.communication_direction(data, database_name=args.database_name, pathway_name=pathway or None,
                                          lr_pair=(ligand, receptor) if kind == "pair" else None, k=args.k)
            frame = pd.DataFrame({"kind":kind, "ligand":ligand, "receptor":receptor, "pathway":pathway,
                                  "spot":data.obs_names}, index=data.obs_names)
            result = dict(kind=kind, ligand=ligand, receptor=receptor, pathway=pathway, matrix=prefix + label)
            for role in ("sender", "receiver"):
                vf = data.obsm["commot_" + role + "_vf-" + args.database_name + "-" + label]
                if vf.shape != coords.shape or not np.isfinite(vf).all():
                    raise ValueError(f"Original {role} vectors for {label} have invalid shape or nonfinite components.")
                result["nonzero_" + role + "_vectors"] = int(np.count_nonzero(np.any(vf != 0, axis=1)))
                for axis in range(coords.shape[1]):
                    frame[role + "_" + str(axis+1)] = vf[:, axis]
            frame.to_csv(target, sep="\t", index=False, header=not reports, float_format="%.17g")
            if result["nonzero_sender_vectors"] == result["nonzero_receiver_vectors"] == 0:
                warning_layers.append(label)
            reports.append(result)
    report = dict(commot_version=metadata.version("commot"), python_version=platform.python_version(),
                  numpy_version=metadata.version("numpy"), sklearn_version=metadata.version("scikit-learn"),
                  database_name=args.database_name, spatial_key=args.spatial_key, k=args.k, spots=data.n_obs,
                  dimensions=coords.shape[1], layers=reports)
    (args.out / "runtime.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf8")
    if warning_layers:
        (args.out / "WARNINGS.md").write_text("# COMMOT direction warnings\n\n"
            "All sender and receiver vectors are zero for " + ", ".join(warning_layers) +
            ". Check transport support, self-edges, coincident coordinates and cancellation between neighbors.\n", encoding="utf8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--input", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--spatial-key", default="spatial")
    p.add_argument("--database-name", default="cellchat")
    p.add_argument("--k", type=int, default=5)
    p.add_argument("--pathway", action="append", default=[])
    p.add_argument("--ligand")
    p.add_argument("--receptor")
    p.add_argument("--total", action="store_true")
    try:
        run(p.parse_args())
    except MissingRuntime as error:
        print(f"SKIPPED: {error}", file=sys.stderr)
        return 3
    except Exception as error:
        print(f"ERROR: {type(error).__name__}: {error}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
