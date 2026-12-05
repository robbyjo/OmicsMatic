"""Score source-format rare-variant data using the publication's original DeepRVAT CPU modules."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("genotypes", "variants", "annotations", "genes", "out"):
        parser.add_argument("--" + flag, required=True, type=Path)
    parser.add_argument("--batch-size", type=int, default=16)
    parser.add_argument("--chunks", type=int, default=5)
    parser.add_argument("--grouping", choices=("source", "individual"), default="source")
    parser.add_argument("--max-maf", type=float, default=0.001)
    parser.add_argument("--min-cadd", type=float, default=5.0)
    parser.add_argument("--export-native-inputs", action="store_true")
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    args.export_native_inputs |= args.prepare_only
    if min(args.batch_size, args.chunks) < 1 or not math.isfinite(args.max_maf) or not 0 < args.max_maf <= 1:
        parser.error("Use positive chunk and batch sizes and a finite MAF cutoff in (0, 1].")
    if not math.isfinite(args.min_cadd):
        parser.error("Use a finite CADD_PHRED cutoff.")
    return args


def identifiers(values, name):
    ids = [str(v) for v in values]
    if not ids or len(set(ids)) != len(ids) or any(not s.strip() or any(c in s for c in "\r\n\t") for s in ids):
        raise ValueError(name + " must contain unique nonempty identifiers without tabs or newlines.")
    return ids


def axis(out, file, header, values):
    with (out / file).open("w", encoding="utf8", newline="\n") as f:
        f.write(header + "\n")
        for value in values:
            f.write(value + "\n")


def source_batches(n, chunks, batch_size):
    chunk_size = (n + chunks - 1) // chunks
    for first in range(0, n, chunk_size):
        end = min(first + chunk_size, n)
        for start in range(first, end, batch_size):
            yield range(start, min(start + batch_size, end))


def score(args, config, models, deps):
    import numpy as np
    import pandas as pd
    import torch
    import h5py
    from deeprvat.deeprvat.associate import make_dataset_, get_burden
    from torch.utils.data import DataLoader

    for path in (args.genotypes, args.variants, args.annotations, args.genes):
        if not path.is_file():
            raise FileNotFoundError("Supply all four readable original-format data files. Missing " + str(path))
    with h5py.File(args.genotypes, "r") as h:
        ids = identifiers(h["samples"].asstr()[:], "HDF5 sample axis")
        shape = h["genotype_matrix"].shape
        if len(shape) != 2 or shape != h["variant_matrix"].shape or shape[0] != len(ids):
            raise ValueError("HDF5 samples, genotype_matrix and variant_matrix dimensions disagree.")
    names = config["rare_variant_annotations"]
    thresholds = {"MAF": "MAF < " + repr(args.max_maf), "CADD_PHRED": "CADD_PHRED > " + repr(args.min_cadd)}
    all_names = [names[0], "MAF", "CADD_PHRED"] + names[1:]
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError("Use a fresh output directory.")
    # Original DenseGTDataset requires a Parquet sample index even for phenotype-free inference.
    with tempfile.TemporaryDirectory(prefix="deeprvat-sample-index-", dir=out.parent) as directory:
        index_file = Path(directory) / "sample-index.parquet"
        pd.DataFrame(index=pd.Index(ids, name="sample_id")).to_parquet(index_file)
        options = dict(phenotype_file=str(index_file), use_common_variants=False, use_rare_variants=True,
                       min_common_af={"MAF": 0.01}, annotation_file=str(args.annotations),
                       gene_file=str(args.genes), annotations=all_names,
                       rare_embedding={"type": "PaddedAnnotations", "config": {
                           "annotations": names, "thresholds": thresholds, "gene_file": str(args.genes),
                           "verbose": False, "low_memory": True}})
        setup = {"association_testing_data": {"gt_file": str(args.genotypes), "variant_file": str(args.variants),
                                              "dataset_config": options}}
        ds = make_dataset_(setup)
        gene_ids = identifiers(ds.rare_embedding.genes, "Retained source gene_id axis")
        if list(ds.samples) != ids:
            raise ValueError("The source data loader changed the HDF5 sample axis; verify unique, aligned sample IDs.")
        repeats = ["repeat_%d" % i for i in range(30)]
        n, g, k = len(ids), len(gene_ids), len(repeats)
        if not args.prepare_only:
            axis(out, "samples.tsv", "sample_id", ids)
            axis(out, "genes.tsv", "gene_id", gene_ids)
            axis(out, "repeats.tsv", "repeat", repeats)
            burdens = np.lib.format.open_memmap(out / "burdens.npy", mode="w+", dtype="<f4", shape=(n, g, k))
            average = np.lib.format.open_memmap(out / "mean-burden.npy", mode="w+", dtype="<f4", shape=(n, g))
        native = out / "native-inputs"
        manifest = {"schema_version": 1, "annotation_names": names, "batches": []}
        native_sha = {}
        if args.export_native_inputs:
            native.mkdir()
            axis(native, "samples.tsv", "sample_id", ids)
            axis(native, "genes.tsv", "gene_id", gene_ids)
            native_sha.update({f: sha(native / f) for f in ("samples.tsv", "genes.tsv")})
            manifest.update(samples_sha256=native_sha["samples.tsv"], genes_sha256=native_sha["genes.tsv"])
        offset = 0
        invalid = 0
        no_variant_batches = 0
        for i, batch in enumerate(DataLoader(ds, batch_sampler=source_batches(n, args.chunks, args.batch_size), num_workers=0,
                                              collate_fn=ds.collate_fn)):
            tensor = batch["rare_variant_annotations"]
            this_n = len(batch["sample"])
            if tuple(tensor.shape[:3]) != (this_n, g, len(names)) or tensor.ndim != 4 or tensor.dtype != torch.float32:
                raise ValueError("Unexpected original padded annotation tensor dimensions or dtype.")
            if tensor.shape[-1] == 0:
                raise ValueError("The original max-pool model cannot score zero variant slots in this batch. "
                                 "Inspect the filtering and gene mapping or use a different source batch size.")
            if not torch.any(tensor != 0):
                no_variant_batches += 1
            if args.export_native_inputs:
                name = "batch-%05d.npy" % i
                np.save(native / name, np.asarray(tensor.numpy(), dtype="<f4", order="C"), allow_pickle=False)
                native_sha[name] = sha(native / name)
                manifest["batches"].append({"file": name, "sha256": native_sha[name], "sample_offset": offset,
                                            "sample_count": this_n, "shape": list(tensor.shape)})
            if list(batch["sample"]) != ids[offset:offset + this_n]:
                raise ValueError("Original collator returned unexpected sample order.")
            if not args.prepare_only:
                values, samples = get_burden(batch, models)
                if list(samples) != list(batch["sample"]) or values.shape != (this_n, g, k) or values.dtype != np.float32:
                    raise ValueError("Original returned unexpected score axes or dtype.")
                burdens[offset:offset + this_n] = values
                average[offset:offset + this_n] = np.mean(values, axis=2, dtype=np.float32)
                invalid += int(np.count_nonzero(~np.isfinite(values)))
            offset += this_n
        if offset != n:
            raise ValueError("Original scoring did not process every sample.")
        if not args.prepare_only:
            burdens.flush()
            average.flush()
            del burdens, average
        if args.export_native_inputs:
            (native / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf8")
            native_sha["manifest.json"] = sha(native / "manifest.json")
    warnings = []
    if not args.prepare_only and args.grouping == "source":
        warnings.append("DeepRVAT v1.0.0 matches repeat paths by substring. Returned repeats 1 and 2 "
                        "each average 11 oriented models; 28 other repeats use one model each. "
                        "The final mean uses these 30 upstream repeat scores.")
    elif not args.prepare_only:
        warnings.append("Individual grouping loads each released checkpoint separately before taking the mean. "
                        "This implements the equally weighted checkpoint interpretation.")
    if invalid:
        warnings.append("%d original repeat scores are nonfinite. Inspect missing/nonfinite source annotations "
                        "before interpreting affected gene scores." % invalid)
    if no_variant_batches:
        warnings.append("%d batches contain only zero-valued model inputs. Check eligible variants and input annotations." %
                        no_variant_batches)
    if args.max_maf > 0.01:
        warnings.append("The release's common-variant split also uses 0.01. A looser MAF threshold still operates "
                        "on upstream rare variants only.")
    filenames = () if args.prepare_only else ("burdens.npy", "mean-burden.npy", "samples.tsv", "genes.tsv", "repeats.tsv")
    meta = {"status": "completed-with-warnings" if warnings else "completed", "warnings": warnings,
            "sample_count": n, "gene_count": g, "repeat_count": k, "score_shape": [n, g, k],
            "score_dtype": "float32", "mean_dtype": "float32", "sample_order": "HDF5 samples",
            "release_tag": "v1.0.0", "model_doi": "10.5281/zenodo.12772611", "versions": deps,
            "batch_size": args.batch_size, "chunks": args.chunks, "thresholds": thresholds, "min_common_af": 0.01,
            "grouping": args.grouping if not args.prepare_only else None,
            "group_members": None if args.prepare_only else {
                "repeat_%d" % i: [j for j in range(30) if (j == i if args.grouping == "individual"
                                    else "repeat_%d" % i in "repeat_%d" % j)] for i in range(30)},
            "operation": "prepare" if args.prepare_only else "score",
            "nonfinite_repeat_scores": None if args.prepare_only else invalid, "native_input_sha256": native_sha,
            "outputs_sha256": {f: sha(out / f) for f in filenames}}
    (out / "run.json").write_text(json.dumps(meta, indent=2) + "\n", encoding="utf8")


def main():
    args = arguments()
    try:
        from omicsmatic_deeprvat_assets import verified_assets
        import torch
        import h5py
        import pyarrow
        import pandas
        import numpy
        from deeprvat.deeprvat.associate import load_models
        prefix = Path(sys.prefix).parent
        config, checkpoints = verified_assets(prefix / "assets", check_models=not args.prepare_only)
        runtime = json.loads((prefix / "RUNTIME.json").read_text())
        torch.set_num_threads(1)
        models = None
        if not args.prepare_only:
            device = torch.device("cpu")
            if args.grouping == "source":
                models = load_models(config, tuple(checkpoints), device=device)
            else:
                models = {}
                for checkpoint in checkpoints:
                    models.update(load_models(config, (checkpoint,), device=device))
            expected = {"repeat_%d" % i: (11 if args.grouping == "source" and i in (1, 2) else 1) for i in range(30)}
            if {name: len(group) for name, group in models.items()} != expected:
                raise RuntimeError("Unexpected original ensemble grouping. Check the private model path; "
                                   "its parent directories must not include extra repeat_N selectors.")
    except Exception as exc:
        print("SKIPPED: restore the verified DeepRVAT CPU installation and original academic model archive, "
              "then retry with --python pointing to its launcher. " + str(exc), file=sys.stderr)
        return 3
    try:
        score(args, config, models, runtime["versions"])
    except (FileNotFoundError, PermissionError) as exc:
        print("SKIPPED: provide readable inputs and a writable output location, then retry. " + str(exc), file=sys.stderr)
        return 3
    except Exception as exc:
        print("FAILED: check the four original-format input files, their sample/gene/variant IDs, threshold "
              "columns and output directory. " + type(exc).__name__ + ": " + str(exc), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
