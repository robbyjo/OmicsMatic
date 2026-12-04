"""Check integer counts retained in the published facial bin-50 atlas and write a same-grid GEM excerpt."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import h5py
import numpy as np

SOURCE_SHA = "021c2497955e7ce706e90f4c5c5e04f351c1a7ba987b528160a48b9ea768328f"
SOURCE_URL = ("https://adameykolab.hifo.meduniwien.ac.at/cellxgene/download/"
              "2026_Erickson_Gerstein_Galimullina/StereoSeq/C01939A4.h5ad")
SAMPLE_ROWS = 512


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def sha(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for chunk in iter(lambda: stream.read(2**20), b""):
            digest.update(chunk)
        return digest.hexdigest()


def recover(source, output):
    require(sha(source) == SOURCE_SHA, "Input differs from the authors' deposited C01939A4 H5AD")
    output.mkdir(parents=True, exist_ok=False)
    gem = output / "retained-bin50-excerpt.gem.gz"
    stats = dict(retained_entries=0, retained_molecules=0, qc_molecules_removed=0, qc_genes_removed=0,
                 complete_rows=0, max_removed_molecules_in_spot=0, max_integer_residual=0.0,
                 max_forward_log_error=0.0, excerpt_spots=SAMPLE_ROWS, excerpt_entries=0, excerpt_molecules=0)
    with h5py.File(source) as h, gem.open("xb") as raw, gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as out:
        out.write(b"geneID\tx\ty\tMIDCount\n")
        x = h["X"]
        ptr = x["indptr"][:]
        spots = h["obs/_index"][:].astype("uint64")
        genes = h["var/_index"].asstr()[:]
        totals = h["obs/total_counts"][:]
        detected = h["obs/n_genes_by_counts"][:]
        mt = np.array([name.startswith("MT-") for name in genes])
        mt_totals = h["obs/total_counts_mt"][:]
        shape = tuple(int(y) for y in x.attrs["shape"])
        require(shape == (41442, 25417) and len(set(genes)) == shape[1], "Unexpected atlas shape or duplicate gene IDs")
        require(len(np.unique(spots)) == shape[0] and np.all(spots >> np.uint64(32) < 2**31),
                "Unexpected packed spot coordinates")
        excerpt = set(np.linspace(0, shape[0]-1, SAMPLE_ROWS, dtype=int).tolist())
        for a in range(0, shape[0], 256):
            b = min(a + 256, shape[0])
            p = ptr[a:b+1] - ptr[a]
            widths = np.diff(p)
            require(np.all(widths > 0), "Empty atlas spot")
            ids = x["indices"][ptr[a]:ptr[b]]
            values = x["data"][ptr[a]:ptr[b]]
            rel = np.expm1(values)
            smallest = np.minimum.reduceat(rel, p[:-1])
            require(np.all(smallest > 0), "Invalid normalized expression")
            ratio = rel / np.repeat(smallest, widths)
            counts = np.rint(ratio).astype(np.int64)
            error = float(np.max(np.abs(ratio-counts)))
            require(error < 1e-9, "Expression does not lie on an integer lattice")
            inferred = np.add.reduceat(counts, p[:-1])
            total = totals[a:b]
            # At least one entry is one. Any other integer scaling of this same
            # normalized profile would multiply its entire library by at least two.
            require(np.all(total == np.rint(total)) and np.all((inferred <= total) & (2*inferred > total)),
                    "The deposited pre-filter library count does not uniquely bound the integer solution")
            dropped = total.astype(np.int64) - inferred
            lost_genes = detected[a:b] - widths
            require(np.all(lost_genes == np.rint(lost_genes)) and np.all((lost_genes >= 0) & (lost_genes <= dropped))
                    and np.all((dropped == 0) == (lost_genes == 0)), "Disagreement with detected-gene QC")
            require(np.array_equal(np.add.reduceat(counts * mt[ids], p[:-1]), mt_totals[a:b]), "Mitochondrial counts differ")
            forward_error = float(np.max(np.abs(np.log1p(counts * (10000. / np.repeat(inferred, widths))) - values)))
            require(forward_error < 1e-10, "Forward normalization does not match the deposit")
            stats["retained_entries"] += len(counts)
            stats["retained_molecules"] += int(inferred.sum())
            stats["qc_molecules_removed"] += int(dropped.sum())
            stats["qc_genes_removed"] += int(lost_genes.sum())
            stats["complete_rows"] += int(np.count_nonzero(dropped == 0))
            stats["max_removed_molecules_in_spot"] = max(stats["max_removed_molecules_in_spot"], int(dropped.max()))
            stats["max_integer_residual"] = max(stats["max_integer_residual"], error)
            stats["max_forward_log_error"] = max(stats["max_forward_log_error"], forward_error)
            for row in range(a, b):
                if row not in excerpt:
                    continue
                start, end = p[row-a:row-a+2]
                spot = int(spots[row])
                pos_x, pos_y = spot >> 32, spot & 0xffffffff
                require(pos_x % 50 == pos_y % 50 == 0, "Unexpected bin-50 coordinate")
                require(len(set(ids[start:end])) == end-start, "Repeated spot–gene pair")
                for j in range(start, end):
                    out.write(f"{genes[ids[j]]}\t{pos_x}\t{pos_y}\t{counts[j]}\n".encode())
                stats["excerpt_entries"] += int(end-start)
                stats["excerpt_molecules"] += int(inferred[row-a])
    stats.update(source_url=SOURCE_URL, source_sha256=SOURCE_SHA, spots=shape[0], genes=shape[1],
                 all_mitochondrial_totals_match=True, integer_scale_uniquely_bounded_in_every_spot=True,
                 library_target=10000, excerpt_sha256=sha(gem), excerpt_file=gem.name, bin_size=50,
                 excerpt_selection="512 evenly spaced source rows including both endpoints",
                 original_gef_available=False, scope="Retained counts and existing bin-50 coordinates only. "
                 "Filtered features and within-bin molecular positions are unavailable.")
    (output / "FACE-COUNTS.json").write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    recover(args.source, args.out)
