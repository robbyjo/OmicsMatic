"""Run upstream v1.3 observational scoring with the two released power-law models."""
import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
import math
import shutil
import sys
import tempfile
from pathlib import Path

COMMIT = "754ce2af985d201cf1a2e3e692aed09d233a16f1"
MODULE_SHA = "e5d4cf8cc60c089796cce19849b71d818e04d032d674467e69d8215f923afe4a"
FILES = ("feature_table.tsv", "model.pkl", "qnorm_reference.tsv.gz")
MODELS = {
    "multiome": ("multiome_powerlaw_v3", 1, (
        "5235a000cd7d647449e78902c796035ab32d4cdadb32c31bf9137fcef6774048",
        "2c6fa2f57c1cf9dc1747a528885a9ff4e4abcf627cdaccd9ee21f9186ace5b19",
        "c2277755e958c03e2d6ff2e26fbc96c9354ed2a523d9418053cbd9cd325cd0a0")),
    "atac": ("scATAC_powerlaw_v3", 0, (
        "b39a0998f6a11a6db4f2a9ca3bb37cea5985ce37b1029e188e6f2a2a77e2eeab",
        "c974d9f14bb73702098fc83d128cb6c848f0568b9f0b612d7e5d36a0092cf877",
        "71cd309dea388cd821ddc63fac213b0b1949eb8a82371a9b6620c084170d1268"))
}


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as source:
        for chunk in iter(lambda: source.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def trusted_assets(reference, model, work):
    folder, _, hashes = MODELS[model]
    assets = {"run_e2g_cv.py": MODULE_SHA}
    assets.update({folder + "/" + name: value for name, value in zip(FILES, hashes)})
    for name, expected in assets.items():
        destination = work / name
        destination.parent.mkdir(exist_ok=True)
        shutil.copyfile(reference / name, destination)
        if digest(destination) != expected:
            raise ValueError("Released source checksum mismatch: " + name + ". Restore the exact v1.3 reference before scoring.")
    return assets


def load_module(path):
    spec = importlib.util.spec_from_file_location("original_sce2g", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def read_header(path):
    with (gzip.open if path.suffix==".gz" else open)(path, "rt", encoding="utf-8-sig", newline="") as text:
        fields = next(csv.reader(text, delimiter="\t"), [])
    if not fields or len(fields) != len(set(fields)) or any(not field.strip() for field in fields):
        raise ValueError("Supply a nonempty UTF-8 feature TSV with unique, nonempty column names.")
    return fields


def score(args, original, model_dir, assets):
    import numpy as np
    import pandas as pd
    import scipy
    import sklearn
    keys = args.id_columns.split(",") if args.id_columns is not None else []
    if len(keys) != len(set(keys)) or any(not key.strip() for key in keys):
        raise ValueError("Specify nonempty unique --id-columns.")
    if args.cell_type_column:
        keys = [args.cell_type_column] + [key for key in keys if key != args.cell_type_column]
    raw = "E2G.Score"
    qnorm = raw + ".qnorm"
    unfiltered = qnorm + ".ignoreTPM"
    tpm = "RNA_pseudobulkTPM"
    if len(keys) != len(set(keys)) or set(keys) & {"", "input_row", raw, qnorm, unfiltered}:
        raise ValueError("Choose distinct nonempty grouping and ID fields that do not collide with score outputs.")
    fields = read_header(args.features)
    features = pd.read_csv(model_dir / FILES[0], sep="\t")["feature"].tolist()
    required = set(features + keys)
    if not required.issubset(fields):
        raise ValueError("Missing required columns: " + ", ".join(sorted(required.difference(fields))))
    cutoff = MODELS[args.model][1] if args.tpm_threshold is None else args.tpm_threshold
    if not math.isfinite(cutoff) or not math.isfinite(args.epsilon):
        raise ValueError("Supply finite --epsilon and --tpm-threshold values. The fitted model also requires a finite transformed feature matrix.")
    measured = list(dict.fromkeys(features + ([tpm] if tpm in fields and cutoff else [])))
    data = pd.read_csv(args.features, sep="\t", usecols=measured)
    if len(data) == 0:
        raise ValueError("Supply at least one feature row.")
    data = data.replace([np.inf, -np.inf], np.nan).fillna(0)
    ref = pd.read_csv(model_dir / FILES[2], sep="\t")
    warnings = []
    if cutoff and tpm not in fields:
        warnings.append("WARNING. RNA_pseudobulkTPM is absent. The original leaves normalized scores unfiltered. Supply the TPM column to apply the requested cutoff.")
    if args.cell_type_column:
        group_axis = pd.read_csv(args.features, sep="\t", usecols=[args.cell_type_column], dtype=str, keep_default_na=False).iloc[:, 0]
        from pandas._libs.parsers import STR_NA_VALUES
        if group_axis.str.strip().eq("").any() or group_axis.isin(STR_NA_VALUES).any():
            raise ValueError("Supply a cell type on every row when using --cell-type-column.")
        groups = group_axis.groupby(group_axis, sort=False).indices.values()
    else:
        groups = [slice(None)]
        if "CellType" in fields:
            labels = set()
            for batch in pd.read_csv(args.features, sep="\t", usecols=["CellType"], dtype=str, keep_default_na=False, chunksize=100000):
                labels.update(batch["CellType"].unique())
                if len(labels) > 1:
                    warnings.append("WARNING. Multiple CellType labels are ranked together. Supply --cell-type-column CellType to rank each complete cell type independently.")
                    break
    names = [raw, qnorm] + ([unfiltered] if tpm in fields and cutoff else [])
    scores = np.empty((len(data), len(names)), dtype=np.float64)
    for indices in groups:
        group = data if isinstance(indices, slice) else data.iloc[indices].copy()
        group = original.make_e2g_predictions(group, features, model_dir / FILES[1], args.epsilon)
        group = original.qnorm_scores(group, ref, False)
        group = original.filter_by_tpm(group, cutoff, False)
        scores[indices, :] = group[names].to_numpy()
    nonfinite = {name: int((~np.isfinite(scores[:, j])).sum()) for j, name in enumerate(names)}
    if any(nonfinite.values()):
        warnings.append("WARNING. Original scores include nonfinite values. Singleton ranking groups have an undefined normalized score. Supply each complete ranking population and inspect run.json.")
    args.out.mkdir()
    output = args.out / "scores.tsv.gz"
    n = len(scores)
    chunksize = 100000
    with output.open("wb") as binary, gzip.GzipFile(filename="", mode="wb", fileobj=binary, mtime=0) as compressed:
        import io
        with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as text:
            identifiers = (iter(pd.read_csv(args.features, sep="\t", usecols=keys, dtype=str, keep_default_na=False,
                                            chunksize=chunksize)) if keys else None)
            for start in range(0, n, chunksize):
                end = min(start + chunksize, n)
                chunk = next(identifiers).loc[:, keys].reset_index(drop=True) if keys else pd.DataFrame(index=range(end-start))
                chunk.insert(0, "input_row", np.arange(start+1, end+1))
                for j, name in enumerate(names):
                    chunk[name] = scores[start:end, j]
                chunk.to_csv(text, sep="\t", index=False, header=start==0, na_rep="")
    report = {"operation":"score-original", "version":"1.3", "commit":COMMIT, "model":args.model,
              "status":"completed-with-warnings" if warnings else "completed", "warnings":warnings,
              "features":features,"epsilon":args.epsilon,"tpm_threshold":cutoff,"group_column":args.cell_type_column,
              "groups":len(groups),"rows":n,"nonfinite":nonfinite,"sources_sha256":assets,
              "versions":{"python":sys.version.split()[0],"numpy":np.__version__,"pandas":pd.__version__,
                          "scipy":scipy.__version__,"scikit-learn":sklearn.__version__},
              "outputs_sha256":{"scores.tsv.gz":digest(output)}}
    (args.out / "run.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("features", "reference", "out"):
        parser.add_argument("--"+name, type=Path, required=True)
    parser.add_argument("--model", choices=MODELS, required=True)
    parser.add_argument("--cell-type-column")
    parser.add_argument("--id-columns")
    parser.add_argument("--epsilon", type=float, default=.01)
    parser.add_argument("--tpm-threshold", type=float)
    args = parser.parse_args()
    from importlib.metadata import version
    if version("scikit-learn") != "1.2.1":
        raise ModuleNotFoundError("The released pickles require scikit-learn 1.2.1; select the documented Python runtime.")
    with tempfile.TemporaryDirectory(dir=str(args.out.parent)) as temporary:
        work = Path(temporary)
        assets = trusted_assets(args.reference, args.model, work)
        original = load_module(work / "run_e2g_cv.py")
        score(args, original, work / MODELS[args.model][0], assets)


if __name__ == "__main__":
    try:
        main()
    except (ImportError, FileNotFoundError) as error:
        print("SKIP3.", error, file=sys.stderr)
        sys.exit(3)
    except (ValueError, TypeError, OSError, KeyError) as error:
        print("FAIL2.", error, file=sys.stderr)
        sys.exit(2)
