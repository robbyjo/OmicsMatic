"""Run the original Apache-2.0 SEAK 0.4.3 fixed- and mixed-effect score tests."""
import argparse
import csv
import hashlib
import json
import logging
import math
from pathlib import Path
import sys
import warnings

HEADER = ("set_id n_samples n_features n_condition trait kernel conditioning statistic "
          "p_value method beta variance status message").split()
PINS = {"scoretest.py": "a6f3bb370c530b220b562d0e65f384c1122bdf56bdcdc5537d81d45f93ed00b7",
        "mingrid.py": "ecd65454787b2919d412cdff67596c341c8f998eb02fec5a99690c5ae3a4604d",
        "cppextension/QFC.cpp": "276637108fdf13ea06129b0aa779f387ca84d5c7a25d1b2fac083d2f6dae05a1",
        "cppextension/wrap_qfc.cpp": "8d0239e085f1590c88eda6a509b9dff49519e79b181d92dde54026f94cb7e6f7"}


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def validate_runtime():
    from importlib import metadata
    from importlib.util import find_spec
    import numpy as np
    import scipy
    import statsmodels
    from seak import scoretest
    from seak.cppextension import wrap_qfc
    module = Path(find_spec("seak").origin).parent
    if metadata.version("seak") != "0.4.3" or any(sha(module / n) != h for n, h in PINS.items()):
        raise RuntimeError("Expected the original SEAK 0.4.3 scoretest, mingrid and Davies sources.")
    if not callable(wrap_qfc.qf):
        raise RuntimeError("The original compiled wrap_qfc.qf extension is unavailable.")
    return scoretest, {"seak": "0.4.3", "numpy": np.__version__, "scipy": scipy.__version__,
                       "statsmodels": statsmodels.__version__, "qfc_binary_sha256": sha(Path(wrap_qfc.__file__))}


def arguments():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--samples", required=True, type=Path)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--scores", type=Path)
    group.add_argument("--deeprvat", type=Path)
    for name in ("sets", "condition", "condition-sets", "kinship"):
        p.add_argument("--" + name, type=Path)
    p.add_argument("--phenotype", default="phenotype")
    p.add_argument("--covariates", default="")
    p.add_argument("--trait", choices=("binary", "quantitative"), default="quantitative")
    p.add_argument("--kernel", choices=("linear", "burden"), default="linear")
    p.add_argument("--condition-mode", choices=("covariate", "g2"), default="covariate")
    p.add_argument("--method", choices=("auto", "davies", "saddle"), default="auto")
    p.add_argument("--out", required=True, type=Path)
    return p.parse_args()


def unique(names, label):
    if not len(names) or len(set(names)) != len(names) or any(not v.strip() or any(c in v for c in "\r\n\t") for v in names):
        raise ValueError(label + " needs unique nonempty labels without line breaks or tabs.")


def table(path, first=None, ids=False):
    import pandas as pd
    with path.open(encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f, delimiter="\t")
        header = next(reader, [])
        unique(header, str(path) + " header")
        if first and header[0] != first:
            raise ValueError(path.name + " must start with " + first)
        data = []
        for line, row in enumerate(reader, 2):
            if len(row) != len(header):
                raise ValueError("%s line %d has the wrong number of fields" % (path.name, line))
            data.append(row)
    if not data:
        raise ValueError(path.name + " is empty.")
    frame = pd.DataFrame(data, columns=header)
    if ids:
        unique(frame.iloc[:, 0].tolist(), path.name + " sample axis")
        frame = frame.set_index(header[0])
    return frame


def numeric(frame, label):
    import numpy as np
    try:
        result = frame.to_numpy(dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise ValueError(label + " must contain numeric values on every included row.") from exc
    if not np.isfinite(result).all():
        raise ValueError(label + " contains a nonfinite value on an included row. Resolve missing data explicitly.")
    return result


def aligned(frame, ids, label):
    if set(frame.index) != set(ids):
        raise ValueError(label + " must contain exactly the sample IDs in the phenotype file.")
    return frame.loc[ids]


def read_maps(path, available, weighted):
    if path is None:
        return {n: [(n, 1.0)] for n in available}
    frame = table(path)
    cols = ["set_id", "feature_id"]
    if list(frame.columns) != cols and not (weighted and list(frame.columns) == cols + ["weight"]):
        raise ValueError(path.name + " requires set_id, feature_id" + (" and optional weight." if weighted else "."))
    known = set(available)
    groups = {}
    seen = set()
    for row in frame.itertuples(index=False, name=None):
        group, f = row[:2]
        if not group.strip() or any(c in group for c in "\t\r\n") or f not in known or (group, f) in seen:
            raise ValueError(path.name + ": empty set ID, unknown feature or repeated set–feature pair.")
        w = float(row[2]) if len(row) > 2 else 1.0
        if not math.isfinite(w):
            raise ValueError(path.name + ": weights must be finite.")
        seen.add((group, f))
        groups.setdefault(group, []).append((f, w))
    return groups


class ScoreMatrix:
    def __init__(self, labels, values, row_index=None):
        self.labels = labels
        self.columns = {f: i for i, f in enumerate(labels)}
        self.values = values
        self.row_index = row_index

    def get(self, columns):
        import numpy as np
        cols = [self.columns[c] for c in columns]
        out = self.values[:, cols] if self.row_index is None else self.values[np.ix_(self.row_index, cols)]
        result = np.asarray(out, dtype=np.float64, order="C")
        if not np.isfinite(result).all():
            raise ValueError("A selected input feature is nonfinite on an included sample. Resolve it explicitly.")
        return result


def scores(args, ids, keep_ids):
    import numpy as np
    if args.scores:
        frame = aligned(table(args.scores, "sample_id", True), ids, "Scores").loc[keep_ids]
        if frame.shape[1] == 0:
            raise ValueError("Supply at least one feature column.")
        return ScoreMatrix(list(frame.columns), numeric(frame, "Scores"))
    root = args.deeprvat
    sample_ids = table(root / "samples.tsv", "sample_id").iloc[:, 0].tolist()
    genes = table(root / "genes.tsv", "gene_id").iloc[:, 0].tolist()
    unique(sample_ids, "DeepRVAT sample IDs")
    unique(genes, "DeepRVAT gene IDs")
    if set(sample_ids) != set(ids):
        raise ValueError("DeepRVAT and phenotype sample axes must have exactly the same IDs.")
    matrix = np.load(root / "mean-burden.npy", mmap_mode="r", allow_pickle=False)
    if matrix.shape != (len(sample_ids), len(genes)) or matrix.dtype != np.dtype("<f4"):
        raise ValueError("DeepRVAT mean-burden.npy must be a float32 matrix matching its sample and gene axes.")
    source_index = {s: i for i, s in enumerate(sample_ids)}
    return ScoreMatrix(genes, matrix, np.array([source_index[s] for s in keep_ids]))


class Messages(logging.Handler):
    def __init__(self):
        super().__init__(logging.WARNING)
        self.notes = []

    def emit(self, record):
        self.notes.append(record.getMessage())


def tail_method(request, q, gpg, notes):
    if q == 0:
        return "zero-statistic"
    if gpg.shape[0] == 1:
        return "singleton-chi2"
    if any('Using "saddle" instead of "davies"' in n for n in notes):
        return "davies-to-saddle"
    return request


def clean(text):
    return " ".join(str(text).split())[:900]


def value(number):
    if number is None:
        return "NA"
    if math.isnan(number):
        return "NaN"
    if math.isinf(number):
        return "Inf" if number > 0 else "-Inf"
    return format(float(number), ".17g")


def fit_null(src, trait, y, x, k):
    import numpy as np
    if k is not None:
        return src.Scoretest2K(y, x, K0=k.copy())
    if trait == "binary":
        return src.ScoretestLogit(y, x)
    return src.ScoretestNoK(y, x)


def run(args, src, versions):
    import numpy as np
    if (args.condition_sets or args.condition_mode == "g2") and not args.condition:
        raise ValueError("Supply --condition with --condition-sets or --condition-mode g2.")
    if args.trait == "binary" and (args.kinship or args.condition_mode == "g2"):
        raise ValueError("SEAK 0.4.3 logistic tests support fixed null covariates. Use --condition-mode covariate "
                         "without --kinship for a binary phenotype.")
    samples = table(args.samples, "sample_id", True)
    ids = list(samples.index)
    covs = args.covariates.split(",") if args.covariates else []
    if covs:
        unique(covs, "Covariate list")
    if args.phenotype in covs or args.phenotype not in samples or set(covs) - set(samples.columns):
        raise ValueError("Choose a distinct, present phenotype column and existing named covariates.")
    missing = samples[args.phenotype].isin(["NA", "NaN"])
    keep = samples.loc[~missing]
    if keep.empty:
        raise ValueError("All phenotypes are missing. Supply observations before testing.")
    keep_ids = list(keep.index)
    y = numeric(keep[[args.phenotype]], "Phenotype")
    if args.trait == "binary" and set(y.ravel()) != {0., 1.}:
        raise ValueError("Binary phenotype must contain both 0 and 1 after explicitly missing outcomes are removed.")
    X = numeric(keep[covs], "Covariates") if covs else np.empty((len(y), 0))
    mat = scores(args, ids, keep_ids)
    sets = read_maps(args.sets, mat.labels, True)
    cmap = {}
    C = None
    if args.condition:
        frame = aligned(table(args.condition, "sample_id", True), ids, "Conditioning scores").loc[keep_ids]
        if not len(frame.columns):
            raise ValueError("Supply at least one conditioning feature.")
        C = ScoreMatrix(list(frame.columns), numeric(frame, "Conditioning scores"))
        if args.condition_sets:
            cmap = read_maps(args.condition_sets, C.labels, False)
            if set(cmap) - set(sets):
                raise ValueError("Conditioning map contains unknown tested set IDs.")
    K = None
    if args.kinship:
        frame = aligned(table(args.kinship, "sample_id", True), ids, "Kinship")
        if set(frame.columns) != set(ids):
            raise ValueError("Kinship columns must be the same uniquely named samples as its rows.")
        K = numeric(frame.loc[keep_ids, keep_ids], "Kinship matrix")
        if not np.allclose(K, K.T, atol=1e-10, rtol=1e-10):
            raise ValueError("Kinship must be symmetric on the named sample axes.")
        eigen = np.linalg.eigvalsh(K)
        if eigen[0] < -1e-8 * max(1., abs(eigen[-1])):
            raise ValueError("Kinship must be positive semidefinite. Supply a valid labeled GRM.")
    args.out.mkdir(parents=True, exist_ok=True)
    if any(args.out.iterdir()):
        raise ValueError("Use a new empty output directory.")
    report_warnings = []
    if missing.any():
        report_warnings.append("Excluded %d samples with an explicitly missing phenotype (NA/NaN)." % missing.sum())
    unreportable = 0
    warning_sets = 0
    uncovered = 0
    base = {}
    last_fixed_key, last_fixed = None, None

    def null(key, x):
        nonlocal last_fixed_key, last_fixed
        if not key and base:
            return base["entry"]
        if key and key == last_fixed_key:
            return last_fixed
        with warnings.catch_warnings(record=True) as problems:
            warnings.simplefilter("always")
            error = None
            fit = None
            try:
                fit = fit_null(src, args.trait, y, x if x.shape[1] else None, K)
            except (ArithmeticError, ValueError, np.linalg.LinAlgError, RuntimeError) as exc:
                error = clean(exc)
            except Exception as exc:
                from statsmodels.tools.sm_exceptions import PerfectSeparationError
                if not isinstance(exc, PerfectSeparationError):
                    raise
                error = clean(exc)
        notices = [clean(w.message) for w in problems if not issubclass(w.category, (DeprecationWarning, FutureWarning))]
        result = (fit, error, notices)
        if key:
            last_fixed_key, last_fixed = key, result
        else:
            base["entry"] = result
        return result

    with (args.out / "tests.tsv").open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        for name, members in sets.items():
            features = [v[0] for v in members]
            weights = np.asarray([v[1] for v in members])
            G = mat.get(features) * weights
            if args.kernel == "burden":
                G = G.sum(axis=1, keepdims=True)
            c = () if C is None else (tuple(v[0] for v in cmap.get(name, ())) if args.condition_sets else tuple(C.labels))
            conditioning = args.condition_mode if c else "none"
            if C is not None and not c:
                uncovered += 1
            cond = C.get(c) if c else None
            fixed = conditioning == "covariate"
            x = np.column_stack((X, cond)) if fixed else X
            model, null_err, null_notes = null(c if fixed else (), x)
            notes = list(null_notes)
            if np.all(G == G[0]):
                notes.append("All tested score columns are invariant in the included samples. "
                             "The original calculation is retained; the set provides no variation to test.")
            status = "reported"
            q = p = beta = variance = None
            method = "not-run"
            logs = Messages()
            logger = logging.getLogger()
            logger.addHandler(logs)
            try:
                with warnings.catch_warnings(record=True) as numerical:
                    warnings.simplefilter("always")
                    if null_err:
                        raise ValueError("Original null model failed: " + null_err)
                    if conditioning == "g2":
                        q, gpg = model._score_conditional(G, cond)
                    else:
                        q, gpg = model._score(G)
                    primary = "saddle" if args.method == "saddle" else "davies"
                    method = primary
                    p = (model._pv_saddle if primary == "saddle" else model._pv_davies)(q, gpg)
                    method = tail_method(primary, q, gpg, logs.notes)
                    if args.method == "auto" and p < 0:
                        notes.append("Original Davies returned %s; retried saddle as in the paper code." % value(p))
                        p = model._pv_saddle(q, gpg)
                        method = "auto-negative-to-saddle"
                    if isinstance(model, src.ScoretestNoK) and G.shape[1] == 1 and conditioning != "g2":
                        try:
                            coef = model.coef(G)
                            beta = float(coef["beta"][0, 0])
                            variance = float(coef["var_beta"][0, 0])
                        except (ValueError, ArithmeticError, np.linalg.LinAlgError) as exc:
                            notes.append("Original coefficient unavailable: " + clean(exc))
                    if not (math.isfinite(q) and math.isfinite(p) and 0 <= p <= 1):
                        status = "unreportable"
                        notes.append("Original statistic/p-value cannot support inference. Check score variation and null fit.")
                    if any("converge" in n.lower() for n in null_notes):
                        status = "unreportable"
                        notes.append("The original null fit did not converge. Check separation and covariates.")
                    if beta is not None and (not math.isfinite(beta) or not math.isfinite(variance)):
                        notes.append("Original effect or variance is nonfinite. Check score variation before using it.")
                    notes.extend(clean(w.message) for w in numerical if not issubclass(w.category, (FutureWarning, DeprecationWarning)))
            except (ValueError, ArithmeticError, np.linalg.LinAlgError, RuntimeError) as exc:
                status = "unreportable"
                notes.append("Original numeric test failed: " + clean(exc) + ". Check variation, conditioning and null fit.")
            finally:
                logger.removeHandler(logs)
            notes.extend(clean(t) for t in logs.notes)
            notes = list(dict.fromkeys(notes))
            if status == "unreportable":
                unreportable += 1
            if notes:
                warning_sets += 1
            writer.writerow([name, len(y), len(features), len(c), args.trait, args.kernel, conditioning,
                             value(q), value(p), method, value(beta), value(variance), status, " | ".join(notes)])
    if uncovered:
        report_warnings.append("%d sets had no mapped conditioning features and used the unconditioned null." % uncovered)
    if warning_sets:
        report_warnings.append("%d sets produced numerical diagnostics. Read the status and message columns in tests.tsv." % warning_sets)
    if unreportable:
        report_warnings.insert(0, ("UNREPORTABLE ANALYSIS: " if unreportable == len(sets) else "UNREPORTABLE SETS: ") +
                               "%d of %d tests cannot support inference. Inspect per-set diagnostics, "
                               "genotype variation, covariates and model convergence before rerunning." % (unreportable, len(sets)))
    status = "unreportable" if unreportable == len(sets) else ("completed-with-warnings" if report_warnings else "completed")
    summary = {"status": status, "warnings": report_warnings, "sample_count": len(y), "input_sample_count": len(ids),
               "dropped_missing_phenotype": int(missing.sum()), "test_count": len(sets),
               "reported_count": len(sets) - unreportable, "unreportable_count": unreportable,
               "unmapped_condition_sets": uncovered, "kernel": args.kernel, "trait": args.trait,
               "source_commit": "2d49c3977b22ed26587c864967726ab3bb6ba70e", "versions": versions,
               "outputs_sha256": {"tests.tsv": sha(args.out / "tests.tsv")}}
    (args.out / "run.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf8")


def main():
    args = arguments()
    try:
        src, versions = validate_runtime()
    except Exception as exc:
        print("SKIPPED: install the pinned SEAK 0.4.3 CPU runtime with its compiled Davies extension and "
              "supply --python pointing to it. " + clean(exc), file=sys.stderr)
        return 3
    try:
        run(args, src, versions)
    except (FileNotFoundError, PermissionError) as exc:
        print("SKIPPED: provide readable source files and an accessible output location. " + clean(exc), file=sys.stderr)
        return 3
    except Exception as exc:
        print("FAILED: verify the phenotype, score, condition and kinship axes and numeric inputs. " +
              type(exc).__name__ + ": " + clean(exc), file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
