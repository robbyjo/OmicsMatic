"""Invoke the archived LTPI 1.0 command with its original imports and an explicit RNG seed."""
import argparse
import csv
import gzip
import hashlib
import importlib.metadata
from pathlib import Path
import random
import runpy
import shutil
import sys
import traceback
import warnings

FILES = {
    "LTPI.py": "eb958369c45631980e5ed0870f184a087deea36a101b1f1c3b4be861e9a26810",
    "framework/est_maxlikelihood.py": "36405efc5cf8f192d1df878d81a3b5c43686027c1c6783867055876fad7895ae",
    "framework/ghk_algorithm.py": "cab3629cf4c4f744acff0060d9efbd7081f4a87f27804a9943db6c35ae38a369",
    "framework/ltpi_utils.py": "cf06adf26245e96caed91d3053d07bef782ac68ee516753c3a5c3b0ab1e914eb",
    "framework/r2_selection.py": "d49dbe013180453617ab07e3f3105d3cab05804f83c145e39525fdae6b44e31e",
}


def setup(source):
    stage = Path.cwd() / "pinned"
    (stage / "framework").mkdir(parents=True)
    for name, digest in FILES.items():
        data = (source / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Release checksum mismatch for " + name)
        (stage / name).write_bytes(data)
    sys.path.insert(0, str(stage))
    return stage / "LTPI.py"


def header(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt", encoding="utf8", newline="") as f:
        names = next(csv.reader(f, delimiter="\t"), [])
    if not names or any(not n.strip() for n in names) or len(set(names)) != len(names):
        raise ValueError(f"Supply a nonempty TSV header with unique names in {path}")
    return names


def covariance(path, np, pd):
    columns = header(path)
    matrix = pd.read_csv(path, sep="\t")
    if matrix.shape != (len(columns), len(columns)) or not np.isfinite(matrix.to_numpy(float)).all():
        raise ValueError(f"Expected a finite square covariance with only a column header in {path}")
    return columns


def validate(args, np, pd):
    traits = covariance(args.gencov, np, pd)
    if args.envcov:
        covariance(args.envcov, np, pd)
    target = traits[0]
    if args.prevalence:
        prev = pd.read_csv(args.prevalence, sep=r"\s+", dtype={"TID": str})
        if not {"TID", "prev"}.issubset(prev.columns):
            raise ValueError("Prevalence requires TID and prev columns")
        prev = prev.dropna(subset=["prev"])
        if prev.empty or prev.TID.isna().any() or prev.TID.duplicated().any() or not prev.prev.between(0, 1, inclusive="neither").all():
            raise ValueError("Provide unique nonempty phenotype IDs and prevalences strictly between 0 and 1")
        target = prev.TID.iloc[0]
        if not set(prev.TID).issubset(traits):
            raise ValueError("A prevalence trait is missing from the genetic covariance")
    path = args.bin or args.con
    if path:
        names = header(path)
        if "IID" not in names or len(names) < 2:
            raise ValueError("Phenotype TSV needs IID and at least one trait")
        ids = pd.read_csv(path, sep="\t", usecols=["IID"], dtype=str)["IID"]
        if ids.empty or ids.isna().any() or ids.duplicated().any():
            raise ValueError("Phenotype IID values must be nonempty and unique")
        if args.con and target in names:
            raise ValueError("Quantitative input columns must contain auxiliary traits only; target is " + target)
        if args.pi is not None and target != args.pi:
            raise ValueError(f"Requested target {args.pi!r} differs from original input target {target!r}; reorder the prevalence or quantitative covariance")
    else:
        target = args.pi
        if target not in traits:
            raise ValueError(f"Requested target {target!r} is missing from genetic covariance")
    return target


def main():
    source, output, op, seed = sys.argv[1:5]
    flags = sys.argv[5:]
    dest = Path(output)
    parser = argparse.ArgumentParser(add_help=False)
    for key in ["bin", "con", "prevalence", "gencov", "envcov", "pi"]:
        parser.add_argument("--" + key)
    args, _ = parser.parse_known_args(flags)
    try:
        entry = setup(Path(source))
        import numpy as np
        import pandas as pd
        import scipy.stats
        import numba
        import sklearn.covariance
        if not hasattr(np, "Inf"):
            raise ValueError("This original release uses np.Inf; install NumPy 1.26.4")
    except (ImportError, OSError, ValueError) as exc:
        print(f"Unavailable original LTPI runtime: {exc}", file=sys.stderr)
        return 3
    target = validate(args, np, pd)
    np.random.seed(int(seed))
    random.seed(int(seed))
    prefix = str(dest / "result")
    sys.argv = [str(entry), *flags, "--out", prefix]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("once")
        result = runpy.run_path(str(entry), run_name="__main__")["args"]
    notices = [str(w.message) for w in caught if not issubclass(w.category, (FutureWarning, DeprecationWarning, ResourceWarning, SyntaxWarning))]
    if result.pick:
        selected = list(result.selected_traits)
        if not selected or selected[0] != target:
            raise ValueError("Original ATSA did not return the requested target")
        with (dest / "selected-traits.tsv").open("w", newline="", encoding="utf8") as f:
            writer = csv.writer(f, delimiter="\t", lineterminator="\n")
            writer.writerow(["rank", "trait", "role"])
            for rank, name in enumerate(selected, 1):
                writer.writerow([rank, name, "target" if rank == 1 else "auxiliary"])
        if len(selected) == 1:
            notices.append("ATSA selected the target alone; this original outcome produces no R2 or shrinkage files.")
    n = None
    if op != "select-original":
        with gzip.open(prefix + ".ltpi_scores.gz", "rb") as src, (dest / "ltpi_scores.tsv").open("wb") as out:
            shutil.copyfileobj(src, out)
        with (dest / "ltpi_scores.tsv").open(newline="", encoding="utf8") as f:
            rows = csv.DictReader(f, delimiter="\t")
            if not {"IID", "LTPI", "CONF"}.issubset(rows.fieldnames or []):
                raise ValueError("Missing original IID, LTPI or CONF output field")
            n = 0
            invalid = 0
            for row in rows:
                n += 1
                try:
                    invalid += int(not np.isfinite(float(row["LTPI"])))
                except ValueError:
                    invalid += 1
        if n == 0 or invalid == n:
            raise ValueError("Original LTPI supplied no finite liability estimates; check phenotype entries, GHK settings and covariance")
        if invalid:
            notices.append(f"Original LTPI returned {invalid} nonfinite scores among {n} rows; inspect the unchanged output.")
        if args.con:
            omitted = len(pd.read_csv(args.con, sep="\t", usecols=["IID"])) - n
            if omitted:
                notices.append(f"Original quantitative reader omitted {omitted} rows with all auxiliary traits missing.")
    settings = {"release": "1.0", "operation": op, "target": target, "seed": seed,
                "python": sys.version.split()[0], "rows": n, "nsample": result.nsample if args.bin else None,
                "pick": result.pick, "Q": result.Q if result.pick else None,
                "r2": result.r2 if result.pick else None, "rint": result.rint,
                "environmental_covariance": "supplied" if args.envcov else "diagonal(1-diagonal(G))" if args.bin or args.con else None}
    for pkg in ("numpy", "scipy", "pandas", "numba", "scikit-learn"):
        settings[pkg] = importlib.metadata.version(pkg)
    with (dest / "settings.tsv").open("w", encoding="utf8") as f:
        f.write("key\tvalue\n")
        for key, value in settings.items():
            if value is not None:
                f.write(f"{key}\t{value}\n")
    if notices:
        (dest / "source-warnings.txt").write_text("\n".join(dict.fromkeys(notices)) + "\n", encoding="utf8")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Exception as exc:
        traceback.print_exc()
        print(f"LTPI analysis failed: {type(exc).__name__}: {exc}", file=sys.stderr, flush=True)
        sys.exit(2)
