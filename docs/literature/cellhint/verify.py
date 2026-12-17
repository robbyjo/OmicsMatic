"""Compare a packaged CellHint adapter with a direct 1.0.0 call on two synthetic studies."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys


def check(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("java", "jar", "work", "receipt"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    work = args.work.resolve()
    work.mkdir()
    os.environ.update(MPLBACKEND="Agg", MPLCONFIGDIR=str(work / "mpl"),
                      NUMBA_CACHE_DIR=str(work / "numba"), NUMBA_NUM_THREADS="1",
                      OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    from anndata import AnnData
    import cellhint
    import numpy as np
    import pandas as pd
    from PIL import Image

    check(cellhint.__version__ == "1.0.0", "Use the CellHint 1.0.0 environment")
    rng = np.random.default_rng(1842)
    info, rows = [], []
    # Two populations have one shared label in one source and separate labels in the other.
    for dataset, types in [
            ("Nuclei", ["NA", "Merged cells", "Merged cells", "Stromal"]),
            ("Limb", ["Early", "Late A", "Late B", "Connective"])]:
        for j, label in enumerate(types):
            for num in range(12):
                info.append([f"{dataset}:{j}:{num}", dataset, label])
                center = np.array([[0, 0, 0], [12, 0, 0], [14, 0, 0], [0, 10, 10]][j])
                rows.append(center + rng.normal(0, .16, 3))
    obs = pd.DataFrame(info, columns=["cell", "dataset", "label"]).set_index("cell")
    x = np.array(rows)
    data = AnnData(obs=obs, obsm={"embedding": x})
    ref = cellhint.harmonize(data, "dataset", "label", use_rep="embedding")
    image = work / "reference.png"
    cellhint.treeplot(ref, show=False, figsize=(10, max(5, len(ref.relation)/2)), save=str(image))
    src = work / "input.tsv"
    with src.open("w", encoding="utf8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t")
        writer.writerow(["cell", "dataset", "label", "x", "y", "z"])
        for metadata, values in zip(info, rows):
            writer.writerow([*metadata, *map(float, values)])

    def run(name, expected, path=src, python=sys.executable):
        dst = work / name
        proc = subprocess.run([args.java, "-jar", args.jar, "cellhint", "harmonize",
                               "--input", path, "--python", python, "--out", dst,
                               "--no-config", "--no-log"], capture_output=True, timeout=600)
        if proc.returncode != expected:
            raise RuntimeError(proc.stderr.decode("utf8", errors="replace")[-2000:])
        status = json.loads((dst / "analysis-status.json").read_text())
        check(status["exit_code"] == expected, name + " inconsistent status")
        notes = (dst / "WARNINGS.md").read_text(encoding="utf8")
        if expected:
            tag = "SKIP3" if expected == 3 else "FAIL2"
            check(tag in notes and tag.encode() in proc.stderr, name + " missing warning")
            check(not any(dst.glob("*.tsv")) and not any(dst.glob("*.png")), "Partial results")
        else:
            check("tree.png" in notes, "Review reminder missing")
        return dst

    output = run("fit", 0)
    duplicate = work / "duplicate.tsv"
    duplicate.write_bytes(src.read_bytes() + src.read_bytes().splitlines(keepends=True)[1])
    run("missing", 3, python=work / "unavailable-python")
    run("invalid", 2, path=duplicate)
    def read(name):
        return pd.read_csv(output / name, sep="\t", dtype=str, na_filter=False)

    observed = read("relation.tsv")
    check(observed["relation"].value_counts().to_dict() == {"=": 2, "∈": 2},
          "Expected both equivalence and a split label")
    pd.testing.assert_frame_equal(observed, ref.relation.reset_index(drop=True),
                                  check_dtype=False, check_names=False)
    annotations = read("reannotation.tsv").set_index("cell")
    pd.testing.assert_frame_equal(annotations, ref.reannotation, check_dtype=False, check_names=False)
    centers = read("centroids.tsv").set_index(["dataset", "label"]).sort_index()
    original = obs.join(pd.DataFrame(x, columns=["x", "y", "z"], index=obs.index))
    grouped = original.groupby(["dataset", "label"])
    pd.testing.assert_series_equal(centers["count"].astype(int), grouped.size(),
                                   check_dtype=False, check_names=False)
    difference = np.abs(centers[["x", "y", "z"]].astype(float) - grouped.mean())
    err = float(difference.to_numpy().max())
    check(err < 1e-12, "Label centroids differ")
    with Image.open(image) as a, Image.open(output / "tree.png") as b:
        check(np.array_equal(np.asarray(a), np.asarray(b)), "Tree plot pixels differ")
        check(np.asarray(a).std() > 0, "Empty tree")
    result = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  fixture="synthetic", cellhint=cellhint.__version__, cells=len(annotations),
                  centroids=len(centers), max_centroid_error=err, relationships=len(observed),
                  symbols=observed["relation"].value_counts().to_dict(),
                  tree_pixels_equal=True, exits={"fit": 0, "missing": 3, "invalid": 2})
    with args.receipt.open("x", encoding="utf8") as stream:
        json.dump(result, stream, indent=2)
        stream.write("\n")
    print(result)


if __name__ == "__main__":
    main()
