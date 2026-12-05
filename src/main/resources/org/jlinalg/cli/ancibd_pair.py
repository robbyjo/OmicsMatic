"""Bridge to the ancIBD 0.5 diplotype HMM for one autosome and one ordered pair."""
import argparse
import hashlib
import importlib.metadata
import os
from pathlib import Path
import sys

ORIGINAL = {
    "run": "0e3ed5ab8f152d9cb4463e6e2fd1e54e6f326043301d0917447e74ebabba8235",
    "main": "24cec20470bd8031f56fb03be4df30f2507ab6a0a8b70bffb92c40fe1c783e75",
    "loaddata": "09bc990efeb2f0cfad32798b948496dc0906bbe648fc6a6dcb15fe4fcb8b3082",
    "emission": "821c819d8e3d90c496186640a98a71a6d86bdebe6c017329a9107cb5f191fc6f",
    "transition": "10a5b7e5ed46008fd6149eec2e5634fbed582d98ce31cacb028e38c2c78cbd6d",
    "postprocessing": "623ea20842abccf2eef43751d938e689276a2069986bfe391070fa998491bfe0",
}
HEADER = ["Start", "End", "StartM", "EndM", "length", "lengthM", "ch", "iid1", "iid2"]


def require(test, error):
    if not test:
        raise ValueError(error)


def run(args):
    try:
        import h5py
        import numpy as np
        import ancIBD.run as engine
        require(importlib.metadata.version("ancIBD") == "0.5", "Install the exact ancIBD 0.5 release")
        for module, expected in ORIGINAL.items():
            raw = (Path(engine.__file__).parent / (module + ".py")).read_bytes()
            require(hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest() == expected,
                    "Original 0.5 source differs in " + module)
    except (ImportError, OSError, ValueError, importlib.metadata.PackageNotFoundError) as error:
        print("SKIP3. Original ancIBD 0.5 runtime unavailable. Install the source release with compatible compiled dependencies:", error)
        return 3
    notes = []
    pair = [args.iid1, args.iid2]
    af = "" if args.af == "in-sample" else args.af
    with h5py.File(args.hdf5, "r") as f:
        map_ds, samples = f["variants/MAP"], f["samples"]
        require(map_ds.ndim == samples.ndim == 1, "MAP and samples must be one-dimensional")
        n = len(map_ds)
        require(2 <= n <= args.max_sites, "Marker count outside --max-sites or fewer than two sites")
        require(2 <= len(samples) <= 10_000_000, "Invalid sample axis")
        ordered = samples.asstr()[:]
        indices = []
        for sample in pair:
            where = np.flatnonzero(ordered == sample)
            require(len(where) == 1, "Each requested IID must appear exactly once in samples")
            indices.append(int(where[0]))
        indices.sort()
        gt, gp = f["calldata/GT"], f["calldata/GP"]
        require(gt.shape == (n, len(samples), 2), "Expected phased diploid GT [markers,samples,2]")
        require(gp.shape == (n, len(samples), 3), "Expected biallelic GP [markers,samples,3]")
        m = map_ds[:]
        require(np.isfinite(m).all() and (np.diff(m) >= 0).all(), "Require a finite nondecreasing genetic map in Morgans")
        if af not in ("", "default"):
            freq = f[af]
            require(freq.ndim in (1, 2) and len(freq) == n and (freq.ndim == 1 or freq.shape[1] > 0),
                    "AF field axis differs from the genetic map")
            values = freq[:] if freq.ndim == 1 else freq[:, 0]
            require((np.isfinite(values) & (values >= 0) & (values <= 1)).all(), "AF must be finite and in [0,1]")
        if "variants/CHROM" not in f:
            notes.append("The input has no variants/CHROM field. Confirm the supplied chromosome against the original file.")
        else:
            chrom = f["variants/CHROM"]
            require(chrom.ndim == 1 and len(chrom) == n, "Invalid variants/CHROM axis")
        kept = 0
        for lo in range(0, n, 16384):
            sl = slice(lo, min(n, lo + 16384))
            a, p = gt[sl, indices, :], gp[sl, indices, :]
            require((np.isnan(p) | (np.isfinite(p) & (p >= 0) & (p <= 1))).all(), "Invalid GP probability")
            # These two GP entries enter the release's haplotype emission calculation.
            usable = np.isfinite(p[:, :, :2]).all(axis=2)
            require(np.isin(a[usable], [0, 1]).all(), "Require phased biallelic 0/1 calls at markers with usable GP")
            kept += int(usable.all(axis=1).sum())
            if "variants/CHROM" in f:
                require(set(chrom[sl].astype(str)) <= {str(args.chrom), "chr" + str(args.chrom)}, "HDF5 chromosome differs from --chrom")
        require(kept >= 2 and kept / n >= 0.8, "Fewer than two markers or below the release's 80% valid GP minimum")
        if kept != n:
            notes.append("Original filtering omits sites with missing GP for the requested pair. Marker indices address the filtered vector.")
    if af == "":
        notes.append("Pair-estimated AF uses only the two selected individuals. Use a named study/reference AF column for a cohort-based estimate.")
    suffix = str(args.chrom) + ".h5"
    path = str(Path(args.hdf5).resolve())
    if not path.endswith(suffix):
        alias = Path.cwd() / ("input-ch" + suffix)
        try:
            alias.symlink_to(path)
        except OSError:
            try:
                os.link(path, alias)
            except OSError as failure:
                print("SKIP3. Cannot create an HDF5 alias for the original loader. Provide a path ending in " + suffix + ": " + str(failure))
                return 3
        path = str(alias)
    df = engine.hapBLOCK_chroms(folder_in=path[:-len(suffix)], iids=pair, run_iids=[tuple(pair)], ch=args.chrom,
        folder_out="", output=False, l_model="h5", e_model="haploid_gl", h_model="FiveStateScaled", t_model="standard",
        p_model="hapROH", p_col=af, ibd_in=args.ibd_in, ibd_out=args.ibd_out, ibd_jump=args.ibd_jump,
        min_cm=args.min_cm, cutoff_post=args.cutoff_post, max_gap=args.max_gap)
    require(list(df.columns) == HEADER, "Unexpected original segment columns")
    if len(df):
        require((df.iid1 == pair[0]).all() and (df.iid2 == pair[1]).all() and (df.ch == args.chrom).all(), "Changed pair or chromosome axis")
        require(np.isfinite(df[HEADER[:6]].to_numpy(dtype=float)).all(), "Nonfinite original segment data")
        require(((df.Start >= 0) & (df.End <= kept) & (df.End > df.Start) & (df.length == df.End - df.Start)).all(),
                "Unexpected original retained-marker indices")
    else:
        notes.append("No segments cleared this run's thresholds. The completed original result is a header-only table.")
    df.to_csv(args.products / "segments.tsv", sep="\t", index=False)
    (args.products / "run.tsv").write_text("release\tinput_markers\tretained_markers\tsegments\n"
        + f"0.5\t{n}\t{kept}\t{len(df)}\n", encoding="utf-8")
    (args.products / "warnings.txt").write_text("".join(s + "\n" for s in notes), encoding="utf-8")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for parameter in ("hdf5", "iid1", "iid2", "af"):
        parser.add_argument("--" + parameter, required=True)
    for parameter in ("chrom", "max-sites"):
        parser.add_argument("--" + parameter, type=int, required=True)
    for parameter in ("min-cm", "cutoff-post", "max-gap", "ibd-in", "ibd-out", "ibd-jump"):
        parser.add_argument("--" + parameter, type=float, required=True)
    parser.add_argument("--products", type=Path, required=True)
    try:
        sys.exit(run(parser.parse_args()))
    except (OSError, ValueError, TypeError, KeyError, RuntimeError, RuntimeWarning, AssertionError) as problem:
        print("FAIL2. Check the phased diploid HDF5, AF field, map units and ordered pair:", problem)
        sys.exit(2)
