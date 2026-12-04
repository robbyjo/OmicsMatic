"""Check physical tissue-GEF identifiers against original and packaged AnnData axes."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import anndata
import h5py
import numpy as np
from verify_profiles import checked_equal


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for flag in ["fixtures","dual","jar","py-111","py-fixed","py-151","py-old","direct","fixed","out","report"]:
        p.add_argument("--"+flag, type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()) or args.report.exists():
        raise ValueError("Use a new work and report path")
    data = []
    plans = [
        ("bad-old-required-ids", "1.1.0", args.py_111, args.fixtures/"qualification.gef", args.direct/"1.1.0-bgef40-seurat", True),
        ("fixed-legacy", "1.1.0", args.py_fixed, args.fixtures/"qualification.gef", args.fixed/"1.1.0-bgef40-seurat", True),
        ("v4-fixed-110", "1.1.0", args.py_fixed, args.dual/"dual.gef", args.fixed/"1.1.0-dual-bgef", False),
        ("v4-151", "1.5.1", args.py_151, args.dual/"dual.gef", args.fixed/"1.5.1-dual-bgef", False),
        ("v4-old-0121", "0.12.1", args.py_old, args.dual/"dual.gef", args.fixed/"0.12.1-dual-bgef", False),
    ]
    for name, v, py, src, dr, seurat in plans:
        with h5py.File(src) as f:
            raw = f["geneExp/bin40/gene"][:]
            col = "geneID" if "geneID" in raw.dtype.names else "gene"
            ids = [b.decode() for b in raw[col]]
            symbols = [b.decode() for b in raw["geneName"]] if "geneName" in raw.dtype.names else ids
        h5file = dr/"section.h5ad"
        if h5file.is_file():
            adr = anndata.read_h5ad(h5file)
            ref_matches = sum(g in set(ids) for g in adr.var_names)
        else:
            adr = None
            ref_matches = 0
        target = args.out / name
        cmd = ["java", "-jar", str(args.jar), "stereopy-convert", "--input", str(src), "--format", "gef",
               "--bin-size", "40", "--version", v, "--python", str(py), "--raw-checkpoint", "--out", str(target)]
        if seurat:
            cmd += ["--cal-qc", "--flavor", "seurat"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        (args.out/(name+".log")).write_text(proc.stdout + proc.stderr)
        output = target/"results"/"section.h5ad"
        if output.exists():
            if proc.returncode:
                raise ValueError("A failed run left an admitted H5AD: " + name)
            a = anndata.read_h5ad(output)
            assert len(a.var_names) == len(set(ids)) and set(a.var_names) == set(ids)
            if ids != symbols:
                np.testing.assert_array_equal(a.var.loc[ids,"real_gene_name"], symbols)
            if adr is not None and set(adr.var_names) == set(ids):
                checked_equal(adr.X, a.X)
                checked_equal(adr.var, a.var)
        elif proc.returncode != 2:
            raise ValueError("Missing result without an explicit failure: " + name)
        elif name in ("fixed-legacy","v4-fixed-110","v4-151"):
            raise ValueError("Expected corrected GEF profile to succeed: " + name)
        data.append({"case": name, "stereopy": v, "input_sha256": hashlib.sha256(src.read_bytes()).hexdigest(),
                     "source_id_field": col, "physical_genes": len(ids), "direct_h5ad_available": adr is not None,
                     "original_primary_ids_matching_input": ref_matches, "packaged_exit":proc.returncode,
                     "h5ad_admitted": output.exists()})
    r = {"jar_sha256": hashlib.sha256(args.jar.read_bytes()).hexdigest(), "cases": data,
         "interpretation": "On the v2 legacy tissue fixture Stereopy 1.1.0 with GEFpy 1.1.1 could produce invalid primary gene identifiers, even though the symbols existed in a separate column. The original 0.12.1/0.6.24 invocation on v4 input failed while reading gene strings. The corrected profiles and source-HDF checks preserve genuine identifiers. Counts and formats are from software fixtures."}
    args.report.write_text(json.dumps(r, indent=2) + "\n")


if __name__ == "__main__":
    main()
