"""Run bounded fragment QC or the original mouse atlas tile/Scrublet workflow."""
import argparse
import csv
import gzip
import hashlib
from importlib import metadata
import json
import math
import os
from pathlib import Path
import shutil
import sys
import tempfile


PINS = {
    "1.99.99.3": ("54563b8d20d46a4e64b1f8f86be9fe061c5583f91a62df33d87a2d32ab1c73ee",
                  "d4e7b72d7aa789f84048ce60457e57ea444dd0e660ad6f012620b967afde72d9",
                  "40205a2fda2eff1546c906af90ba84a2d8f7691720b09412490033e65ea3ab5d"),
    "2.4.0": ("d3322d9c4346fb63f561c0d3f98e2348ee48d2ea21ce6edc6edfe9944d047008",
              "1b721842f97702cdcd3abef0d925d541a06745a47288a4799824463dc3f876ae",
              "764518bfafc742a40aa0679a62c2719085125fd4ac7abc62ff8f8e834470cd1b")
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def runtime(version):
    try:
        import snapatac2 as snap
        from snapatac2 import _snapatac2
        root = Path(snap.__file__).parent
        hashes = tuple(digest(path) for path in (Path(_snapatac2.__file__),
                       root / "preprocessing/_basic.py", root / "preprocessing/_scrublet.py"))
        if metadata.version("snapatac2") != version or hashes != PINS[version]:
            raise RuntimeError("The requested release and installed module fingerprints disagree.")
        return snap
    except (ImportError, OSError, RuntimeError, metadata.PackageNotFoundError) as exc:
        raise ImportError("Install the pinned Linux x86_64 SnapATAC2 " + version +
                          " CPU environment and select its interpreter with --python. " + str(exc)) from exc


def open_text(path):
    with path.open("rb") as f:
        gz = f.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="utf-8") if gz else path.open(encoding="utf-8")


def read_sizes(path):
    sizes = {}
    with open_text(path) as f:
        for n, line in enumerate(f, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2 or not fields[0] or fields[0] in sizes:
                raise ValueError(f"Invalid chromosome or duplicate size on line {n}.")
            size = int(fields[1])
            if size < 1:
                raise ValueError(f"Use positive chromosome lengths on line {n}.")
            sizes[fields[0]] = size
    if not sizes:
        raise ValueError("Supply at least one chromosome and length.")
    return sizes


def prepare_fragments(path, sizes, dest):
    rows = 0
    with open_text(path) as f, dest.open("w", encoding="utf-8", newline="") as out:
        for i, line in enumerate(f, 1):
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 5:
                raise ValueError(f"Fragment line {i} needs chromosome, start, end, barcode and positive read support.")
            chrom, start, end, barcode, support = fields
            if chrom not in sizes or not barcode or not (0 <= int(start) < int(end) <= sizes[chrom]) or int(support) <= 0:
                raise ValueError(f"Check chromosome, BED coordinates, barcode and positive support on fragment line {i}.")
            out.write("\t".join(fields) + "\n")
            rows += 1
    if not rows:
        raise ValueError("No fragment records were supplied. Provide aligned fragment coordinates.")
    return rows


def require(paths):
    for path in paths:
        if not path.is_file() or not os.access(path, os.R_OK):
            raise FileNotFoundError(f"Restore a readable input file at {path} and rerun.")


def table(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def number(value):
    return format(float(value), ".17g")


def obs_frame(data):
    frame = data.obs
    return frame.to_pandas() if hasattr(frame, "to_pandas") else frame


def empty_legacy_h5ad(raw, result):
    """Write zero rows using the 1.99.99.3 base-count CSR schema and original reference axis."""
    import h5py
    import numpy as np
    with h5py.File(raw, "r") as source, h5py.File(result, "x") as dest:
        obs = dest.create_group("obs")
        obs.attrs.update(source["obs"].attrs)
        for name, field in source["obs"].items():
            obs.create_dataset(name, shape=(0,), dtype=field.dtype).attrs.update(field.attrs)
        old = source["obsm/base_count"]
        csr = dest.create_group("obsm/base_count")
        csr.attrs.update(old.attrs)
        csr.attrs.modify("shape", [0, old.attrs["shape"][1]])
        for name in ("reference_seq_name", "reference_seq_length"):
            source.copy(old[name], csr, name=name)
        csr.create_dataset("indptr", data=np.zeros(1, dtype=old["indptr"].dtype))
        for name in ("data", "indices"):
            csr.create_dataset(name, shape=(0,), dtype=old[name].dtype)


def qc(args, snap, scratch):
    import numpy as np
    import anndata
    sizes = read_sizes(args.chrom_sizes)
    fragments = scratch / "fragments.tsv"
    n_rows = prepare_fragments(args.fragments, sizes, fragments)
    # The original Rust importer reads GFF records. Keep the annotation's records and attributes intact.
    if args.min_fragments < 0 or not math.isfinite(args.min_tsse) or args.min_tsse < 0:
        raise ValueError("Both QC thresholds must be finite and nonnegative.")
    raw = scratch / "unfiltered.h5ad"
    if args.version == "1.99.99.3":
        data = snap.pp.import_data(str(fragments), str(args.annotation), sizes, output=str(raw),
                                   min_num_fragments=0, min_tsse=0, sorted_by_barcode=False, backed=None, n_jobs=1)
    else:
        data = snap.pp.import_data(fragments, file=raw, gene_anno=args.annotation, chrom_size=sizes,
                                   min_num_fragments=0, min_tsse=0, sorted_by_barcode=False,
                                   shift_left=0, shift_right=0, tempdir=scratch, n_jobs=1)
    frame = obs_frame(data)
    barcodes = list(data.obs_names)
    if len(set(barcodes)) != len(barcodes):
        raise ValueError("Original importer returned duplicate barcode labels.")
    counts = np.asarray(frame["n_fragment"], dtype=np.int64)
    tsse = np.asarray(frame["tsse"], dtype=float)
    high_counts, high_tsse = counts >= args.min_fragments, tsse >= args.min_tsse
    keep = (high_counts & high_tsse) if args.qc_rule == "both-pass" else (high_counts | high_tsse)
    dup = np.asarray(frame["frac_dup"], dtype=float)
    mito = np.asarray(frame["frac_mito"], dtype=float)
    order = sorted(range(len(barcodes)), key=barcodes.__getitem__)
    table(args.out / "qc.tsv", ("barcode", "n_fragment", "tsse", "frac_dup", "frac_mito", "keep"),
          ((barcodes[i], int(counts[i]), number(tsse[i]), number(dup[i]), number(mito[i]),
            "true" if keep[i] else "false") for i in order))
    warnings = []
    if args.qc_rule == "either-pass":
        warnings.append("The selected either-pass rule retains cells meeting either threshold. The original filter_cells applies both minimum thresholds.")
    if not np.isfinite(tsse).all() or not np.isfinite(dup).all() or not np.isfinite(mito).all():
        warnings.append("Original QC metrics include nonfinite values. Inspect the affected barcodes in qc.tsv before using them.")
    if len(tsse) and not np.any(np.isfinite(tsse) & (tsse > 0)):
        warnings.append("No barcode has positive finite TSS enrichment. Check annotation transcript features, chromosome names and assembly before interpreting the filter.")
    reported = int(keep.sum())
    if reported == 0:
        warnings.insert(0, "UNREPORTABLE ANALYSIS: No barcode met the selected QC rule. Inspect the fragment reference, annotation and thresholds before downstream analysis.")
    result = args.out / "qc.h5ad"
    if args.version == "2.4.0":
        if not keep.all():
            data.subset(keep.tolist())
        data.close()
        shutil.move(str(raw), result)
        check = snap.read(result, backed="r")
        observed = list(check.obs_names)
        check.close()
    else:
        if reported == 0:
            empty_legacy_h5ad(raw, result)
        elif not keep.all():
            # This release registers a dedicated writer for a slice of its base-count matrix.
            data[keep, :].write_h5ad(str(result))
        else:
            shutil.move(str(raw), result)
        check = anndata.read_h5ad(str(result), backed="r")
        observed = list(check.obs_names)
        check.file.close()
    if observed != [b for b, passed in zip(barcodes, keep) if passed]:
        raise ValueError("Filtered H5AD barcode membership or axis order disagrees with the original QC table.")
    return dict(cell_count=len(barcodes), kept_cell_count=reported, fragment_rows=n_rows,
                min_fragments=args.min_fragments, min_tsse=args.min_tsse, qc_rule=args.qc_rule,
                import_min_fragments=0, import_min_tsse=0, warnings=warnings), reported == 0


def threshold_decisions(values, threshold):
    import numpy as np
    finite = np.isfinite(values)
    return finite & (values > threshold), finite & (values <= threshold)


def doublets(args, snap):
    import numpy as np
    if args.version != "2.4.0":
        raise ValueError("The P043 doublet workflow requires SnapATAC2 2.4.0. Use a QC H5AD from the same release.")
    if not 0 <= args.threshold <= 1 or args.seed < 0 or args.seed > 2**32 - 1:
        raise ValueError("Supply a finite threshold between 0 and 1 and a nonnegative 32-bit seed.")
    target = args.out / "doublets.h5ad"
    shutil.copyfile(args.input, target)
    data = snap.read(target, backed="r+")
    try:
        labels = list(data.obs_names)
        if len(labels) <= 15 or "insertion" not in data.obsm:
            raise ValueError("Supply a 2.4.0 QC H5AD with base-resolution insertions and enough cells for the original 15-component embedding.")
        snap.pp.add_tile_matrix(data, bin_size=500, exclude_chroms=["chrM", "M", "chrUn*"],
                                inplace=True, n_jobs=1)
        snap.pp.select_features(data, n_features=99_999_999, filter_lower_quantile=.005, filter_upper_quantile=.005,
                                blacklist=args.blacklist, max_iter=1, inplace=True, n_jobs=1)
        selected = int(np.asarray(data.var["selected"], dtype=bool).sum())
        if selected <= 15:
            raise ValueError("The original embedding needs more than 15 selected tile features. Check coverage and blacklist coordinates.")
        snap.pp.scrublet(data, features="selected", expected_doublet_rate=.08, random_state=args.seed, n_jobs=1)
        scores = np.asarray(data.obs["doublet_score"], dtype=float)
        probs = np.asarray(data.obs["doublet_probability"], dtype=float)
        column = probs if args.threshold_mode == "probability" else scores
        retained = snap.pp.filter_doublets(data, probability_threshold=args.threshold if args.threshold_mode=="probability" else None,
                                         score_threshold=args.threshold if args.threshold_mode=="score" else None,
                                         inplace=False, n_jobs=1)
        finite = np.isfinite(column)
        called, singlet = threshold_decisions(column, args.threshold)
        if not np.array_equal((~np.asarray(retained, dtype=bool))[finite], called[finite]):
            raise ValueError("Original filter_doublets mask and strict threshold comparison disagree.")
        order = sorted(range(len(labels)), key=labels.__getitem__)
        table(args.out / "doublets.tsv", ("barcode", "doublet_score", "doublet_probability", "called_doublet"),
              ((labels[i], number(scores[i]), number(probs[i]), "true" if called[i] else "false") for i in order))
        table(args.out / "singlets.tsv", ("barcode",),
              ((barcode,) for barcode, flag in zip(labels, singlet) if flag))
        warnings = []
        if not finite.all():
            warnings.append("Nonfinite threshold values have no doublet call and no singlet assignment. Inspect their scores and probabilities before using them downstream.")
        if not finite.any():
            warnings.insert(0, "UNREPORTABLE ANALYSIS: All thresholded values are nonfinite. Review coverage, selected features and the original Scrublet fit.")
        return dict(cell_count=len(labels), called_doublets=int(called.sum()), singlet_count=int(singlet.sum()),
                    unassigned_cell_count=int((~finite).sum()), selected_feature_count=selected,
                    tile_count=int(data.n_vars), expected_doublet_rate=.08, seed=args.seed, threshold=args.threshold,
                    threshold_mode=args.threshold_mode, threshold_column="doublet_"+args.threshold_mode,
                    call_operator=">", warnings=warnings), not finite.any()
    finally:
        data.close()


def main(args):
    for v in ("RAYON_NUM_THREADS", "POLARS_MAX_THREADS", "NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        os.environ[v] = "1"
    paths = (args.fragments, args.chrom_sizes, args.annotation) if args.operation=="qc" else (args.input, args.blacklist)
    require(paths)
    snap = runtime(args.version)
    args.out.mkdir(parents=True, exist_ok=False)
    with tempfile.TemporaryDirectory(prefix="snapatac2-", dir=args.out.parent) as tmp:
        result, failed = qc(args, snap, Path(tmp)) if args.operation=="qc" else doublets(args, snap)
    result.update(operation=args.operation, version=args.version,
                  status="unreportable" if failed else "completed-with-warnings" if result["warnings"] else "completed",
                  outputs_sha256={p.name:digest(p) for p in sorted(args.out.iterdir())})
    (args.out / "run.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    subs = parser.add_subparsers(dest="operation", required=True)
    for name in ("qc", "doublets"):
        p = subs.add_parser(name)
        p.add_argument("--version", choices=PINS, required=True)
        p.add_argument("--out", required=True, type=Path)
        if name == "qc":
            for arg in ("fragments", "annotation", "chrom-sizes"):
                p.add_argument("--"+arg, type=Path, required=True)
            p.add_argument("--min-fragments", type=int)
            p.add_argument("--min-tsse", type=float)
            p.add_argument("--qc-rule", choices=("both-pass","either-pass"), default="both-pass")
        else:
            for arg in ("input", "blacklist"):
                p.add_argument("--"+arg, type=Path, required=True)
            p.add_argument("--seed", type=int, default=0)
            p.add_argument("--threshold-mode", choices=("probability","score"), default="probability")
            p.add_argument("--threshold", type=float, default=.5)
    a = parser.parse_args()
    if a.operation == "qc":
        if a.min_fragments is None: a.min_fragments = 1500 if a.version=="1.99.99.3" else 1000
        if a.min_tsse is None: a.min_tsse = 2 if a.version=="1.99.99.3" else 10
    try:
        main(a)
    except (FileNotFoundError, PermissionError, ImportError) as exc:
        print("SKIP3:", exc, file=sys.stderr); sys.exit(3)
    except BaseException as exc:
        print("FAIL2:", type(exc).__name__, str(exc), "Inspect inputs, original release and log, then retry with a fresh output directory.", file=sys.stderr)
        sys.exit(2)
