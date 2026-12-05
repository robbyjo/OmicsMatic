"""Replay P153's released model on the observed PBMC B-cell feature table; retain full scores privately."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.request import urlopen

COMMIT = "754ce2af985d201cf1a2e3e692aed09d233a16f1"
REPO = "https://raw.githubusercontent.com/EngreitzLab/scE2G/" + COMMIT + "/"
MODEL = REPO + "models/multiome_powerlaw_v3/"
PUBLIC = ("https://data.broadinstitute.org/scE2Gpredictions/PBMC_9_Cell_Types/scE2G/"
          "pairs.E2G.scE2G_multiome.res.17_B.tsv.gz")
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/sce2g/P153-PBMC-B-v1/"
SOURCES = {
    "PBMC_17_B.tsv.gz": (PUBLIC, 738172676, "7bc0912799211882bd8db85586c6ce8846c30cdd14543256eb53f4a562ea2d24"),
    "run_e2g_cv.py": (REPO + "workflow/scripts/model_application/run_e2g_cv.py", 5877,
                      "e5d4cf8cc60c089796cce19849b71d818e04d032d674467e69d8215f923afe4a"),
    "feature_table.tsv": (MODEL + "feature_table.tsv", 461, "5235a000cd7d647449e78902c796035ab32d4cdadb32c31bf9137fcef6774048"),
    "model.pkl": (MODEL + "model.pkl", 956, "2c6fa2f57c1cf9dc1747a528885a9ff4e4abcf627cdaccd9ee21f9186ace5b19"),
    "qnorm_reference.tsv.gz": (MODEL + "qnorm_reference.tsv.gz", 132269,
                               "c2277755e958c03e2d6ff2e26fbc96c9354ed2a523d9418053cbd9cd325cd0a0")}
SCORES = ["E2G.Score", "E2G.Score.qnorm.ignoreTPM", "E2G.Score.qnorm"]


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def restore(public, archive):
    public.mkdir(parents=True, exist_ok=True)
    result = {}
    if archive:
        sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
        from pinned_reference import mirror_original
    for name, (url, n, sha) in SOURCES.items():
        path = public / name
        if not path.exists():
            with TemporaryDirectory(dir=public) as tmp:
                part = Path(tmp) / name
                with urlopen(url, timeout=180) as reader, part.open("xb") as writer:
                    shutil.copyfileobj(reader, writer, length=2**20)
                if part.stat().st_size != n or digest(part) != sha:
                    raise ValueError("Unexpected public source bytes: " + name)
                part.replace(path)
        if path.stat().st_size != n or digest(path) != sha:
            raise ValueError("Source verification failed: " + name)
        spec = dict(source=url, bytes=n, sha256=sha)
        result[name] = mirror_original(path, name, spec, PREFIX) if archive else spec
    return result


def project_input(source, features, target):
    # Keep original field bytes throughout. This explicit projection excludes all published target scores.
    with gzip.open(source, "rb") as reader, gzip.GzipFile(filename=str(target), mode="xb", compresslevel=1, mtime=0) as writer:
        header = reader.readline().rstrip(b"\r\n").decode().split("\t")
        keep = features + ["RNA_pseudobulkTPM"]
        columns = [header.index(key) for key in keep]
        writer.write(("published_row\t" + "\t".join(keep) + "\n").encode())
        count = 0
        for count, line in enumerate(reader, start=1):
            fields = line.rstrip(b"\r\n").split(b"\t")
            if len(fields) != len(header):
                raise ValueError("Malformed input row " + str(count))
            writer.write(str(count).encode() + b"\t" + b"\t".join(fields[i] for i in columns) + b"\n")
    return count


def compare(public, result, total):
    import numpy as np
    import pandas as pd
    from itertools import zip_longest

    fields = {s: dict(finite=0, nonfinite_mismatches=0, exact_binary64=0, above_1e_12=0,
                      maximum_absolute_difference=0.0, sum_absolute_difference=0.0) for s in SCORES}
    cells = pd.read_csv(public, sep="\t", usecols=["CellType", *SCORES], chunksize=100000)
    scored = pd.read_csv(result, sep="\t", usecols=["published_row", *SCORES], chunksize=100000)
    n, disagree, original_calls, release_calls = 0, 0, 0, 0
    labels = set()
    for expected, observed in zip_longest(cells, scored):
        if expected is None or observed is None or len(expected) != len(observed):
            raise ValueError("Score and deposited row axes differ")
        if not np.array_equal(np.arange(n + 1, n + len(expected) + 1), observed["published_row"]):
            raise ValueError("Original software changed row order")
        n += len(expected)
        labels.update(expected["CellType"].drop_duplicates().tolist())
        for score, rec in fields.items():
            x, y = observed[score].to_numpy(), expected[score].to_numpy()
            mask = np.isfinite(x) & np.isfinite(y)
            rec["nonfinite_mismatches"] += int(np.count_nonzero(~mask & ~((np.isnan(x) & np.isnan(y)) | (x == y))))
            rec["finite"] += int(mask.sum())
            delta = np.abs(x[mask] - y[mask])
            rec["exact_binary64"] += int(np.count_nonzero(delta == 0))
            rec["above_1e_12"] += int(np.count_nonzero(delta > 1e-12))
            rec["maximum_absolute_difference"] = max(rec["maximum_absolute_difference"], float(delta.max(initial=0)))
            rec["sum_absolute_difference"] += float(delta.sum())
        a = observed["E2G.Score.qnorm"].to_numpy() >= .177
        b = expected["E2G.Score.qnorm"].to_numpy() >= .177
        original_calls += int(a.sum())
        release_calls += int(b.sum())
        disagree += int(np.count_nonzero(a != b))
    if n != total:
        raise ValueError("Missing rows in full-file comparison")
    for rec in fields.values():
        finite = rec["finite"]
        rec["mean_absolute_difference"] = rec.pop("sum_absolute_difference") / finite if finite else None
    return dict(rows=n, source_cell_types=sorted(labels), axes_preserved=True, scores=fields,
                threshold=0.177, original_above_or_equal_threshold=original_calls,
                deposited_above_or_equal_threshold=release_calls, threshold_decision_differences=disagree)


def run(args):
    refs = restore(args.public, args.archive)
    if args.archive_only:
        return dict(source_commit=COMMIT, references=refs)
    from importlib import metadata
    versions = {p: metadata.version(p) for p in ("scikit-learn", "numpy", "scipy", "pandas", "click")}
    if versions["scikit-learn"] != "1.2.1":
        raise RuntimeError("Use the original model's scikit-learn 1.2.1 environment.")
    with (args.public / "feature_table.tsv").open() as f:
        features = [r["feature"] for r in csv.DictReader(f, delimiter="\t")]
    args.work.mkdir(parents=True, exist_ok=False)
    input_file, output = args.work / "features.tsv.gz", args.work / "original-scores.tsv.gz"
    n = project_input(args.public / "PBMC_17_B.tsv.gz", features, input_file)
    command = [sys.executable, str(args.public / "run_e2g_cv.py"), "--predictions", str(input_file),
               "--feature_table_file", str(args.public / "feature_table.tsv"), "--trained_model", str(args.public / "model.pkl"),
               "--model_dir", str(args.public), "--epsilon", "0.01", "--tpm_threshold", "1",
               "--crispr_benchmarking", "False", "--output_file", str(output)]
    with (args.work / "original.log").open("x") as out:
        subprocess.run(command, stdout=out, stderr=subprocess.STDOUT, check=True)
    return dict(source_commit=COMMIT, release="scE2G 1.3", model="multiome_powerlaw_v3",
                feature_order=features, python=sys.version.split()[0], packages=versions, epsilon=0.01, tpm_threshold=1,
                scope="Original model application to previously quantified human PBMC B-cell candidate pairs.",
                comparison=compare(args.public / "PBMC_17_B.tsv.gz", output, n), references=refs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--public", type=Path, required=True)
    p.add_argument("--work", type=Path)
    p.add_argument("--archive", action="store_true")
    p.add_argument("--archive-only", action="store_true")
    args = p.parse_args()
    if args.archive_only and not args.archive or not args.archive_only and args.work is None:
        p.error("Use --archive-only with --archive, or supply a new --work directory for scoring.")
    print(json.dumps(run(args), indent=2))
