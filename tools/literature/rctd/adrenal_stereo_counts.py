"""Check whether all published adrenal Stereo-seq counts can be recovered from the displayed values.

Use the separate original GEO cell-bin counts to compare the public 40-year donor
at every shared symbol, retaining discrepancies in the report. No normed values
are fed directly to RCTD.
"""
import argparse
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np
from scipy import sparse

from adrenal_counts import categories, check, strings


def block(group, start, stop):
    ptr = group["indptr"][start:stop + 1]
    first, last = ptr[0], ptr[-1]
    return sparse.csr_matrix((group["data"][first:last], group["indices"][first:last], ptr - first),
                             shape=(stop - start, group.attrs["shape"][1]))


def compare(atlas, original):
    with h5py.File(atlas) as f, h5py.File(original) as g:
        x, y = f["X"], g["X"]
        check(x.attrs["encoding-type"] == y.attrs["encoding-type"] == "csr_matrix", "Expected CSR objects")
        obs = f["obs"]
        donors = categories(obs, "Samples")
        genes, original_genes = strings(f["var/_index"]), strings(g["var/_index"])
        check(len(set(genes)) == len(genes) and len(set(original_genes)) == len(original_genes), "Duplicate symbol")
        original_index = {name: i for i, name in enumerate(original_genes)}
        common = [(i, original_index[k]) for i, k in enumerate(genes) if k in original_index]
        common_a, common_g = zip(*common)
        raw = block(y, 0, y.attrs["shape"][0])
        raw.eliminate_zeros()
        check(np.all(raw.data >= 0) and np.all(raw.data == np.rint(raw.data)), "Noninteger GEO count")
        raw = raw.astype(np.int32)
        raw_xy = np.column_stack([g["obs/x"][:], g["obs/y"][:]])
        public_ids = strings(obs["_index"])
        ids = {k: i for i, k in enumerate(strings(g["obs/_index"]))}
        check(len(public_ids) == len(set(public_ids)) and len(ids) == raw.shape[0], "Duplicate cell ID")
        n_rows, n_genes = tuple(x.attrs["shape"])
        totals = obs["nCount_RNA"][:]
        features = obs["nFeature_RNA"][:]
        stats = {s: dict(cells=0, nonzero_counts=0, total_umi=0, max_integer_residual=0.0,
                         max_log_forward_residual=0.0, scale_min=None, scale_max=None) for s in sorted(set(donors))}
        original_stats = dict(donor="Male 40 years", common_symbols=len(common), cells=0, nonzero_atlas=0,
                              nonzero_geo=0, differing_entries=0, largest_abs_difference=0,
                              equal_full_gene_umi_totals=0, equal_full_gene_detection_totals=0)
        for start in range(0, n_rows, 256):
            stop = min(start + 256, n_rows)
            displayed = block(x, start, stop)
            displayed.eliminate_zeros()
            check(np.all(np.isfinite(displayed.data)) and np.all(displayed.data > 0), "Invalid displayed value")
            widths = np.diff(displayed.indptr)
            check(np.array_equal(widths, features[start:stop]) and np.all(widths > 0), "Detected gene count mismatch")
            abundance = np.expm1(displayed.data)
            scales = np.add.reduceat(abundance, displayed.indptr[:-1])
            multiplier = totals[start:stop] / scales
            candidate = abundance * np.repeat(multiplier, widths)
            integer = np.rint(candidate)
            errors = np.abs(integer - candidate)
            forward = np.abs(np.log1p(integer / np.repeat(multiplier, widths)) - displayed.data)
            check(np.all(errors < 1e-8) and np.all(forward < 1e-8) and np.all(integer >= 1),
                  "A displayed value does not uniquely round-trip to an integer count")
            recovered = sparse.csr_matrix((integer.astype(np.int32), displayed.indices, displayed.indptr),
                                          shape=displayed.shape)
            check(np.array_equal(np.asarray(recovered.sum(axis=1)).ravel(), totals[start:stop]), "UMI total mismatch")
            rowerr = np.maximum.reduceat(errors, displayed.indptr[:-1])
            rowforward = np.maximum.reduceat(forward, displayed.indptr[:-1])
            for donor in np.unique(donors[start:stop]):
                ix = np.flatnonzero(donors[start:stop] == donor)
                coords = f["obsm"]["X_" + donor.replace(" ", "_")][start:stop, :][ix]
                suffix = [p.split("_", 1)[1] for p in np.array(public_ids[start:stop])[ix]]
                numbers = np.array([int(k) for k in suffix], dtype=np.uint64)
                decoded = np.column_stack([numbers >> 32, numbers & 0xffffffff])
                # The two male tissue views use distinct atlas display rotations and offsets.
                offset = {"Female 20 years": None, "Male 13 years": 20000, "Male 40 years": 25000}[donor]
                view = (decoded if offset is None else np.column_stack([decoded[:, 1], offset - decoded[:, 0].astype(np.int64)]))
                check(np.array_equal(view, coords), "Displayed coordinate transform differs in " + donor)
                row = stats[donor]
                row["cells"] += len(ix)
                row["nonzero_counts"] += int(widths[ix].sum())
                row["total_umi"] += int(totals[start:stop][ix].sum())
                row["max_integer_residual"] = max(row["max_integer_residual"], float(rowerr[ix].max()))
                row["max_log_forward_residual"] = max(row["max_log_forward_residual"], float(rowforward[ix].max()))
                low, high = float(scales[ix].min()), float(scales[ix].max())
                row["scale_min"] = low if row["scale_min"] is None else min(row["scale_min"], low)
                row["scale_max"] = high if row["scale_max"] is None else max(row["scale_max"], high)
                if donor != original_stats["donor"]:
                    continue
                geo_indexes = [ids[k] for k in suffix]
                check(np.array_equal(raw_xy[geo_indexes], decoded), "Packed coordinates disagree with original GEO coordinates")
                orig = raw[geo_indexes, :]
                cmp_a, cmp_g = recovered[ix, :][:, common_a], orig[:, common_g]
                delta = cmp_a - cmp_g
                delta.eliminate_zeros()
                original_stats["cells"] += len(ix)
                original_stats["nonzero_atlas"] += cmp_a.nnz
                original_stats["nonzero_geo"] += cmp_g.nnz
                original_stats["differing_entries"] += delta.nnz
                if delta.nnz:
                    original_stats["largest_abs_difference"] = max(original_stats["largest_abs_difference"],
                                                                   int(np.abs(delta.data).max()))
                original_stats["equal_full_gene_umi_totals"] += int(np.sum(np.asarray(orig.sum(axis=1)).ravel() == totals[start:stop][ix]))
                original_stats["equal_full_gene_detection_totals"] += int(np.sum(orig.getnnz(axis=1) == features[start:stop][ix]))
        original_stats["compared_entries_including_zeros"] = original_stats["cells"] * len(common)
        return dict(study="P117", normalized_matrix="HumanStereoSeqAllSamples.h5ad", observed_genes=int(n_genes),
                    recovery="Multiply expm1(display) by published cell UMI / sum(expm1(display)), require proximity to integers and the forward transformation within 1e-8; verify all UMI totals, numbers of detected genes and decoded spatial coordinates.",
                    donors=stats, independent_geo_comparison=original_stats,
                    checked_display_coordinates={"Female 20 years":"(x, y)", "Male 13 years":"(y, 20000-x)", "Male 40 years":"(y, 25000-x)"},
                    independent_source="GSM8874478.adjusted.cellbin.h5ad", independent_generation="1796409579041469",
                    scope="Count recovery from the published atlas and original GEO input comparison; no cell labels or RCTD fit are inferred here.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("atlas", type=Path)
    parser.add_argument("geo_cellbin", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if args.output.exists():
        parser.error("Choose a fresh report path.")
    expected = [(args.atlas, "1859f51a44c5cdbd78781e3841aa4f02b8f668ec68ef6e6c1c4002ec3775a4de"),
                (args.geo_cellbin, "6118897be92bc0078f7aa8f96bf087d6f4842595ae732040de4e980012e74c60")]
    for path, digest in expected:
        sha = hashlib.sha256()
        with path.open("rb") as f:
            for data in iter(lambda: f.read(4 * 1024**2), b""):
                sha.update(data)
        check(sha.hexdigest() == digest, "Public reference checksum mismatch: " + path.name)
    result = compare(args.atlas, args.geo_cellbin)
    with args.output.open("x") as f:
        json.dump(result, f, indent=2)
        f.write("\n")
