"""Join the P117 authors' published reference cells and Visium spots to GEO integer counts.

Run with Python, NumPy, SciPy, pandas and h5py. Export compressed CSC arrays for
adrenal_objects.R, preserving original identities. Only aggregate checks go to Git.
"""
import argparse
import json
from pathlib import Path
import re

import h5py
import numpy as np
import pandas as pd
from scipy import sparse


def check(condition, message):
    if not condition:
        raise ValueError(message)


def strings(dataset):
    return [value.decode("utf8") for value in dataset[:]]


def categories(obs, key):
    group = obs[key]
    levels = np.array(strings(group["categories"]))
    codes = group["codes"][:]
    check(np.all(codes >= 0), "Missing labels in " + key)
    return levels[codes]


def counts(path, requested, expected_raw_names):
    check(len(requested) == len(set(requested)), "Duplicate requested barcode in " + path.name)
    with h5py.File(path) as src:
        group = src["matrix"]
        names = strings(group["features/name"])
        check(names == expected_raw_names, "GEO gene order differs in " + path.name)
        check(set(strings(group["features/feature_type"])) == {"Gene Expression"}, "Non-RNA feature")
        barcodes = group["barcodes"]
        wanted = {s.encode(): i for i, s in enumerate(requested)}
        indexes = np.full(len(requested), -1, dtype=np.int64)
        for start in range(0, len(barcodes), 100000):
            for offset, value in enumerate(barcodes[start:start + 100000]):
                index = wanted.get(value)
                if index is not None:
                    check(indexes[index] == -1, "Duplicate matching GEO barcode")
                    indexes[index] = start + offset
        check(np.all(indexes >= 0), f"{path.name}: {sum(indexes < 0)} unmatched barcodes")
        matrix = sparse.csc_matrix((group["data"][:], group["indices"][:], group["indptr"][:]),
                                   shape=tuple(group["shape"][:]))[:, indexes]
        check(matrix.dtype.kind in "iu" and np.all(matrix.data > 0), "Invalid raw count")
        return matrix


def audit_counts(mat, umi, features):
    actual_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.int64)
    diff = actual_umi - np.asarray(umi, dtype=np.int64)
    feature_diff = mat.getnnz(axis=0) - np.asarray(features, dtype=np.int64)
    return dict(cells=mat.shape[1], genes=mat.shape[0], total_raw_umi=int(actual_umi.sum()),
                exact_umi=int(np.sum(diff == 0)), exact_features=int(np.sum(feature_diff == 0)),
                raw_minus_atlas_umi_min=int(diff.min()), raw_minus_atlas_umi_max=int(diff.max()),
                raw_minus_atlas_features_min=int(feature_diff.min()),
                raw_minus_atlas_features_max=int(feature_diff.max()))


def export(folder, matrix, metadata, genes):
    folder.mkdir()
    check(matrix.shape == (len(genes), len(metadata)), "Count and metadata dimensions differ")
    for name, array in (("indices", matrix.indices), ("pointers", matrix.indptr), ("counts", matrix.data)):
        check(np.max(array) < 2**31, "32-bit count representation overflow")
        np.asarray(array, dtype="<i4").tofile(str(folder / (name + ".i32")))
    (folder / "genes.txt").write_text("\n".join(genes) + "\n")
    metadata.to_csv(folder / "metadata.tsv", sep="\t", index=False)


def collect(root, output):
    geo = root / "geo"
    output.mkdir()
    with h5py.File(root / "original/Human_adult_adrenal_all_cell_types.h5ad") as ref:
        obs = ref["obs"]
        ids = np.array(strings(obs["_index"]))
        samples = categories(obs, "Sample")
        cell_types = categories(obs, "CellTypes")
        genes = strings(ref["var/_index"])
        umi, features = obs["nCounts"][:], obs["nFeatures"][:]
    paths = sorted(geo.glob("GSM*_Human_adult_adrenal_*_raw_feature_bc_matrix.h5"))
    with h5py.File(paths[0]) as exemplar:
        raw_genes = strings(exemplar["matrix/features/name"])
    check(len(set(genes)) == len(genes) == len(raw_genes), "Reference gene dimension or uniqueness differs")
    check(all(a == b or (raw_genes.count(a) > 1 and re.fullmatch(re.escape(a) + r"\.\d+", b))
              for a, b in zip(raw_genes, genes)), "Unexpected symbol difference between atlas and GEO")
    parts, frames, census = [], [], {}
    for path in [p for p in paths if "_Vis" not in p.name]:
        label = re.search(r"_adrenal_(.*)_raw_feature", path.name).group(1).replace("_", " ")
        label = re.sub(r" years ([12])$", r" years (\1)", label)
        idx = np.flatnonzero(samples == label)
        check(len(idx) > 0, "Unrecognized donor: " + label)
        bars = [s.rsplit("_", 1)[1] + "-1" for s in ids[idx]]
        mat = counts(path, bars, raw_genes)
        census[label] = audit_counts(mat, umi[idx], features[idx])
        parts.append(mat)
        frames.append(pd.DataFrame(dict(id=ids[idx], cell_type=cell_types[idx], author_index=idx)))
    metadata = pd.concat(frames, ignore_index=True)
    check(sorted(metadata.author_index) == list(range(len(ids))), "Incomplete or duplicated reference population")
    order = np.argsort(np.asarray(metadata.author_index))
    matrix = sparse.hstack(parts, format="csc")[:, order]
    export(output / "reference", matrix, metadata.iloc[order], genes)
    del matrix, parts
    weights = {"Adrenocortical": "Adrenocortical cells", "Endothelium": "Endothelium",
               "Immune_B": "B cells", "Immune_Macrophages": "Macrophages", "Immune_Neutraphils": "Neutrophils",
               "Immune_T_NK": "T-NK cells", "Medulla_Chromaffin": "Chromaffin cells", "Medulla_SCPs": "SCPs",
               "Mesenchyme_Pericytes": "Pericytes", "Mesenchyme_VSMCs": "VSMCs"}
    spots = {}
    with h5py.File(root / "original/HumanLowResVisiumAllSamples.h5ad") as vis:
        obs = vis["obs"]
        ids = np.array(strings(obs["_index"]))
        for path in [p for p in paths if "_Vis" in p.name]:
            section = re.search(r"_Vis([A-D]1)_", path.name).group(1)
            idx = np.flatnonzero([s.startswith(section + "_") for s in ids])
            bars = [s.split("_", 1)[1] for s in ids[idx]]
            positions = pd.read_csv(str(path).replace("raw_feature_bc_matrix.h5", "tissue_positions.csv.gz")).set_index("barcode")
            check(positions.index.is_unique and np.all(positions.loc[bars].in_tissue == 1), "Off-tissue or duplicate spot")
            mat = counts(path, bars, raw_genes)
            spots[section] = audit_counts(mat, obs["nCount_Spatial"][:][idx], obs["nFeature_Spatial"][:][idx])
            spots[section]["geo_in_tissue_spots"] = int((positions.in_tissue == 1).sum())
            meta = pd.DataFrame(dict(id=bars, x=positions.loc[bars].pxl_col_in_fullres.to_numpy(),
                                     y=positions.loc[bars].pxl_row_in_fullres.to_numpy()))
            export(output / section, mat, meta, genes)
            w = pd.DataFrame({name: obs[key][:][idx] for key, name in weights.items()}, index=bars)
            w.to_csv(output / section / "published-weights.tsv", sep="\t", index_label="spot_id")
        check(sum(v["cells"] for v in spots.values()) == len(ids), "Incomplete spatial population")
    report = dict(paper="P117", series="GSE253852", reference=census, visium=spots,
                  atlas_expression_used=False, source="Integer counts from the 15 original GEO feature-barcode matrices",
                  unique_gene_labels="Published reference gene labels in original GEO feature order",
                  weight_columns=weights)
    with (output / "count-audit.json").open("x") as f:
        json.dump(report, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    collect(args.root, args.output)
