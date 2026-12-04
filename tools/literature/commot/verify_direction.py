"""Compare exported COMMOT directions with original 0.0.3 and a sparse vector calculation."""
import argparse
import hashlib
import json
from pathlib import Path

import anndata
import commot
import numpy as np
import pandas as pd
from scipy import sparse


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def fixture(path):
    require(not path.exists(), "Use a fresh fixture path")
    n = 23
    angles = np.linspace(0, 2*np.pi, n, endpoint=False)
    coords = np.column_stack((np.cos(angles), np.sin(angles)))
    coords[0] = [0, 0]
    coords[1] = coords[0]
    coords[3:6] = [[3, 3], [2, 3], [4, 3]]
    # A tied cutoff with >16 partners exercises NumPy's default quicksort.
    # The final spot has no edges, and row 3 has exactly cancelling displacements.
    ij = [(0, j, 1.) for j in range(1, 20)]
    ij.extend((j, 20, 1.) for j in range(6, 20))
    ij.extend([(1, 1, 3.), (2, 1, 4.), (3, 4, 2.), (3, 5, 2.), (20, 20, 1.)])
    row, col, value = zip(*ij)
    matrix = sparse.csr_matrix((value, (row, col)), shape=(n, n))
    empty = sparse.csr_matrix((n, n), dtype=float)
    ad = anndata.AnnData(X=sparse.csr_matrix((n, 1)), obs=pd.DataFrame(index=["spot" + str(j) for j in range(n)]),
                         var=pd.DataFrame(index=["Gene"]))
    ad.obsm["spatial"] = coords
    for label, m in [("L-R",matrix),("TIED",matrix),("X-Y",empty),("ZERO",empty),("total-total",matrix)]:
        ad.obsp["commot-toyDB-" + label] = m
    ad.uns["commot-toyDB-info"] = dict(df_ligrec=pd.DataFrame([["L","R","TIED"],["X","Y","ZERO"]],
                                                        columns=["ligand","receptor","pathway"]))
    ad.write_h5ad(path)


def unit_rows(v):
    norms = np.sqrt(np.einsum("ij,ij->i", v, v))
    # sklearn 1.0.2 normalize uses this finite near-zero scale convention.
    norms[norms < 10 * np.finfo(v.dtype).eps] = 1.
    return v / norms[:, None]


def vectors(matrix, coords, k, incoming):
    m = (matrix.T if incoming else matrix).tocsr(copy=True)
    m.sort_indices()  # SciPy's original tolil() presents column-index order to NumPy.
    sums = np.asarray(matrix.sum(axis=0 if incoming else 1)).ravel()
    out = np.zeros_like(coords, dtype=float)
    cut_ties = 0
    for row in range(m.shape[0]):
        start, end = m.indptr[row:row+2]
        if start == end:
            continue
        partners, weights = m.indices[start:end], m.data[start:end].astype(float)
        if len(partners) > k:
            order = np.argsort(-weights)
            if weights[order[k-1]] == weights[order[k]]:
                cut_ties += 1
            partners, weights = partners[order[:k]], weights[order[:k]]
        delta = coords[partners] - coords[row]
        if incoming:
            delta = -delta
        average = delta[0] if len(partners) == 1 else (unit_rows(delta) * weights[:, None]).sum(axis=0)
        out[row] = unit_rows(average.reshape(1, -1))[0] * sums[row]
    return out, cut_ties


def verify(args):
    require(not args.report.exists(), "Use a fresh report path")
    runtime = json.loads((args.results/"runtime.json").read_text(encoding="utf8"))
    require(runtime["commot_version"] == "0.0.3" and runtime["k"] == args.k, "Original version or k differs")
    data = anndata.read_h5ad(args.input)
    coords = np.asarray(data.obsm[args.spatial_key], dtype=float)
    data.obsm["spatial"] = coords
    require(runtime["spatial_key"] == args.spatial_key and runtime["database_name"] == args.database_name
            and runtime["spots"] == len(coords) and runtime["dimensions"] == coords.shape[1], "Input description differs")
    out = pd.read_csv(args.results/"directions.tsv", sep="\t", keep_default_na=False, float_precision="round_trip",
                      dtype={x:str for x in ["kind","ligand","receptor","pathway","spot"]})
    vector_columns = {role:[role+"_"+str(j+1) for j in range(coords.shape[1])] for role in ("sender","receiver")}
    require(out.columns.tolist() == ["kind","ligand","receptor","pathway","spot"] +
            vector_columns["sender"] + vector_columns["receiver"], "Vector TSV schema differs")
    selections = [("pathway","","",p) for p in args.pathway]
    if args.total:
        selections.append(("total","","",""))
    if args.ligand and args.receptor:
        selections.append(("pair",args.ligand,args.receptor,""))
    require(len(selections) == len(runtime["layers"]) and len(out) == len(selections) * data.n_obs,
            "Selection or spot count differs")
    layers = []
    for i, (kind, ligand, receptor, pathway) in enumerate(selections):
        label = pathway or (ligand + "-" + receptor if ligand else "total-total")
        key = args.database_name + "-" + label
        ref = data.obsp["commot-"+key]
        frame = out.iloc[i*data.n_obs:(i+1)*data.n_obs]
        require(frame.spot.tolist() == data.obs_names.tolist() and set(zip(frame.kind, frame.ligand, frame.receptor,
                frame.pathway)) == {(kind,ligand,receptor,pathway)}, "Spot identifiers or exported selection differ")
        require(runtime["layers"][i]["matrix"] == "commot-"+key, "Layer provenance differs")
        commot.tl.communication_direction(data, database_name=args.database_name, pathway_name=pathway or None,
                                          lr_pair=(ligand,receptor) if ligand else None, k=args.k)
        stats = dict(selection=label)
        for role in ("sender","receiver"):
            packaged = frame[vector_columns[role]].to_numpy()
            expected = np.asarray(data.obsm["commot_"+role+"_vf-"+key])
            independent, ties = vectors(ref, coords, args.k, role == "receiver")
            require(np.isfinite(packaged).all() and np.isfinite(independent).all(), "Nonfinite vectors")
            np.testing.assert_allclose(packaged, expected, rtol=1e-9, atol=1e-10)
            np.testing.assert_allclose(packaged, independent, rtol=1e-9, atol=1e-10)
            nonzero = int(np.any(packaged != 0, axis=1).sum())
            require(nonzero == runtime["layers"][i]["nonzero_"+role+"_vectors"], "Nonzero vector count differs")
            stats[role] = dict(nonzero=nonzero, tied_at_k=ties,
                               max_abs_upstream=float(np.max(np.abs(packaged-expected))),
                               max_abs_independent=float(np.max(np.abs(packaged-independent))))
            if args.release_example:
                amounts = {"total-total":1.5000000000039682,"PathwayA":1.5000000000039682,
                           "LigA-RecA_RecB":0.600000000000005,"LigA-RecC":0.9000000000039632}
                golden = np.zeros((4,2))
                golden[0 if role == "sender" else 2,1] = amounts[label]
                np.testing.assert_allclose(packaged, golden, rtol=1e-9, atol=1e-10)
        layers.append(stats)
    result = dict(spots=data.n_obs, dimensions=coords.shape[1], k=args.k, layers=layers,
                  vector_components_compared=len(out)*coords.shape[1]*2, analytic_release_example=args.release_example,
                  input_sha256=digest(args.input), directions_sha256=digest(args.results/"directions.tsv"),
                  verifier_sha256=digest(Path(__file__)))
    args.report.write_text(json.dumps(result, indent=2) + "\n", encoding="utf8")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    choices = p.add_subparsers(dest="command", required=True)
    create = choices.add_parser("fixture")
    create.add_argument("--out", type=Path, required=True)
    check = choices.add_parser("verify")
    check.add_argument("--input", type=Path, required=True)
    check.add_argument("--results", type=Path, required=True)
    check.add_argument("--report", type=Path, required=True)
    check.add_argument("--k", type=int, required=True)
    check.add_argument("--spatial-key", default="spatial")
    check.add_argument("--database-name", default="cellchat")
    check.add_argument("--pathway", action="append", default=[])
    check.add_argument("--ligand")
    check.add_argument("--receptor")
    check.add_argument("--total", action="store_true")
    check.add_argument("--release-example", action="store_true")
    args = p.parse_args()
    if args.command == "fixture":
        fixture(args.out)
    else:
        verify(args)


if __name__ == "__main__":
    main()
