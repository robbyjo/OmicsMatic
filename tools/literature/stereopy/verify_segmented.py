"""Check decoded CGEF cell×gene counts, an upstream dependency failure, and the adapter guard."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import anndata
import h5py
import numpy as np

from verify_profiles import checked_equal


def decode(path):
    with h5py.File(path) as f:
        tab = f["cellBin"]
        genes = tab["gene"][:]
        field = "geneID" if "geneID" in genes.dtype.names else "geneName"
        ids = [x.decode() for x in genes[field]]
        symbols = [x.decode() for x in genes["geneName"]]
        cells, entries = tab["cell"][:], tab["cellExp"][:]
        counts = np.zeros((len(cells), len(genes)), dtype="uint64")
        for i, cell in enumerate(cells):
            start, length = int(cell["offset"]), int(cell["geneCount"])
            for rec in entries[start:start+length]:
                counts[i, int(rec["geneID"])] += int(rec["count"])
        np.testing.assert_array_equal(counts.sum(axis=1), cells["expCount"])
        np.testing.assert_array_equal(counts.sum(axis=0), genes["expCount"])
        return ids, symbols, np.column_stack([cells["x"], cells["y"]]), counts


def aligned_counts(adata, ids, centers):
    packed = [str((int(x) << 32) | int(y)) for x, y in centers]
    rows = adata.obs_names.get_indexer(packed)
    cols = adata.var_names.get_indexer(ids)
    if (rows < 0).any() or (cols < 0).any() or adata.shape != (len(packed),len(ids)):
        raise AssertionError("Unresolved gene IDs or cell coordinates")
    np.testing.assert_array_equal(np.asarray(adata.obsm["spatial"])[rows], centers)
    return adata.X[rows][:, cols].toarray()


def compare(args):
    legacy = args.fixtures / "qualification.cellbin.gef"
    dual = args.dual / "dual.cellbin.gef"
    out = {"legacy_input_sha256": hashlib.sha256(legacy.read_bytes()).hexdigest(),
           "dual_input_sha256": hashlib.sha256(dual.read_bytes()).hexdigest(),
           "dual_source": json.loads((args.dual / "source.json").read_text()),
           "jar_sha256": hashlib.sha256(args.jar.read_bytes()).hexdigest(), "cases": []}
    cases = [("bad-legacy", legacy, "1.1.0", args.py_111, args.direct / "1.1.0-cgef-seurat", False),
             ("fixed-legacy", legacy, "1.1.0", args.py_fixed, args.fixed / "1.1.0-cgef-seurat", True),
             ("v4-fixed-110", dual, "1.1.0", args.py_fixed, args.fixed / "1.1.0-dual-cell", True),
             ("v4-151", dual, "1.5.1", args.py_151, args.fixed / "1.5.1-dual-cell", True)]
    for name, path, version, python, stored, expected in cases:
        ids, symbols, centers, counts = decode(path)
        original = anndata.read_h5ad(stored / "section.h5ad")
        numeric = aligned_counts(original, ids, centers)
        differences = int(np.count_nonzero(numeric != counts))
        # The old compiled reader can fill the upper bits of counts with process-dependent values.
        # Report aggregate discrepancies only and never use the failed data downstream.
        r = {"case": name, "stereopy": version, "gefpy": json.loads((stored / "source.json").read_text())["gefpy"],
             "stored_cell_gene_total": int(counts.sum()), "stored_cell_gene_records": int(np.count_nonzero(counts)),
             "direct_original_total_this_run": int(numeric.sum(dtype=np.uint64)),
             "direct_original_mismatched_cell_gene_entries": differences, "expected_success": expected}
        if expected != (differences == 0):
            raise ValueError("The current original count outcome differs from the recorded profile: " + name)
        output = args.out / name
        cmd = ["java", "-jar", str(args.jar), "stereopy-convert", "--format", "gef", "--bin-type", "cell_bins",
               "--input", str(path), "--version", version, "--python", str(python), "--cal-qc",
               "--raw-checkpoint", "--flavor", "seurat", "--out", str(output)]
        p = subprocess.run(cmd, capture_output=True, text=True)
        (args.out / (name + ".log")).write_text(p.stdout + p.stderr)
        final = output / "results" / "section.h5ad"
        r.update({"exit": p.returncode, "h5ad_admitted": final.exists()})
        if expected:
            if p.returncode or not final.is_file():
                raise RuntimeError("Expected a valid, admitted result for " + name)
            pack = anndata.read_h5ad(final)
            np.testing.assert_array_equal(aligned_counts(pack, ids, centers), counts)
            for attr in ("X","obs","var","uns"):
                checked_equal(getattr(original,attr),getattr(pack,attr))
            for attr in ("obsm","varm","obsp","varp","layers"):
                checked_equal(dict(getattr(original,attr)),dict(getattr(pack,attr)))
            if ids != symbols:
                assert pack.var.loc[ids,"real_gene_name"].tolist() == symbols
            r["matched_original_and_independent_counts"] = True
        elif final.exists() and p.returncode == 0:
            # A process can receive correct uninitialized padding by chance; admission
            # is valid only when the independent source counts are all exact in that run.
            replayed = anndata.read_h5ad(final)
            np.testing.assert_array_equal(aligned_counts(replayed, ids, centers), counts)
            r["this_invocation_produced_verified_counts"] = True
        elif p.returncode != 2 or final.exists():
            raise RuntimeError("An unverified CGEF count matrix must not be admitted")
        out["cases"].append(r)
    out["scope"] = "Valid segmented GEFs were generated by original GEFpy and independently decoded at the cell and gene level. The older dependency's observed discrepancy is a failed numerical control. The repeatable comparison records its observed aggregate, which can change between processes. This exercise does not identify the GEFpy version used in the original paper."
    args.report.write_text(json.dumps(out, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ["fixtures","dual","jar","py-111","py-fixed","py-151","direct","fixed","out","report"]:
        parser.add_argument("--"+flag, required=True, type=Path)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()) or args.report.exists():
        raise ValueError("Use an empty work directory and new report")
    compare(args)
