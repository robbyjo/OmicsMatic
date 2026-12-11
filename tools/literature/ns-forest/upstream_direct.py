"""Independent direct invocation of the pinned study Script 15 or upstream 3.9.2.3."""
import argparse
import hashlib
import importlib.util
import os
from pathlib import Path

import anndata


HASHES = {"95671f7edd1ea6e5ac41f9bc2be039411ab6eb81820c1f345cf8412dcdac64fc",
          "6f52ef55f60fcf26d29e059bff9e50ae66b5856bfbcde7e19d5b43a7542c00fd"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--cluster-column", required=True)
    parser.add_argument("--targets", type=Path)
    parser.add_argument("--trees", type=int)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if hashlib.sha256(args.source.read_bytes()).hexdigest() not in HASHES:
        raise ValueError("Unexpected study or upstream source")
    spec = importlib.util.spec_from_file_location("reference_nsforest", args.source)
    src = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(src)
    args.out.mkdir()
    data = anndata.read_h5ad(args.input)
    kwargs = {"cluster_header": args.cluster_column, "n_jobs": args.jobs,
              "output_folder": str(args.out.resolve()) + os.sep}
    if args.targets:
        kwargs["cluster_list"] = args.targets.read_text(encoding="utf-8").splitlines()
    if args.trees is not None:
        kwargs["n_trees"] = args.trees
    result = src.NSForest(data, **kwargs)
    if not result.empty:
        result.to_csv(args.out / "NSForest_results.csv", index=False)


if __name__ == "__main__":
    main()
