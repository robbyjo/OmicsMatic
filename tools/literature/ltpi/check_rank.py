"""Compare the packaged rank transform with the original LTPI release utility."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import subprocess
import warnings
import numpy as np
import pandas as pd
import scipy

SOURCE_DIGEST = "01a0449a8d005ca3fc5731e0276dd9973f51c728d93d1c958e7438e2b67fa81e"


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        while block := stream.read(1 << 20):
            h.update(block)
    return h.hexdigest()


def controls(source):
    yield "upstream-test", pd.Series([2,1,1,np.nan,4,3], index=list("abcdef"), dtype=float), .375
    for name in ["binput", "qinput"]:
        frame = pd.read_csv(source / "example" / (name + ".txt"), sep="\t", index_col="IID", dtype=float)
        frame.index = frame.index.map(str)
        for col in frame:
            yield name + "-" + col, frame[col], .375
    levels = np.resize(np.array([np.nan, -np.inf, -1., -0., +0., 1., 1., 1., 2., np.inf]), 997)
    for i, c in enumerate([0., .375, .5, 1.]):
        yield "repeated-values-" + str(i), pd.Series(levels, index=[f"r{x}" for x in range(len(levels))]), c
    yield "all-missing", pd.Series([np.nan, np.nan], index=["x","y"]), .375
    yield "one-observed", pd.Series([np.nan, -4.], index=["x","y"]), .375


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ["source", "jar", "work", "receipt"]:
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    source = args.source / "utility/RINT.py"
    assert digest(source) == SOURCE_DIGEST
    spec = importlib.util.spec_from_file_location("published_ltpi_rank", source)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    args.work.mkdir()
    jar_hash = digest(args.jar)
    reports = {}
    for label, values, c in controls(args.source):
        path = args.work / (label + ".tsv")
        values.rename("trait").rename_axis("IID").to_csv(path, sep="\t", na_rep="NA")
        for mode in ("stochastic", "average"):
            case = label + "-" + mode
            out = args.work / case
            with warnings.catch_warnings(record=True) as source_warnings:
                expected = module.rank_INT(values.copy(), c=float(c), stochastic=mode == "stochastic")
            subprocess.run([args.java, "-jar", str(args.jar.resolve()), "ltpi", "rank-int", "--input", str(path),
                            "--column", "trait", "--ties", mode, "--constant", str(c), "--out", str(out)],
                           check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            observed = pd.read_csv(out / "scores.tsv", sep="\t", dtype={"IID":str}, float_precision="round_trip").set_index("IID")
            assert list(observed.index) == list(values.index.map(str))
            x, y = expected.to_numpy(float), observed["rank_INT"].to_numpy()
            for predicate in (np.isnan, np.isposinf, np.isneginf):
                assert np.array_equal(predicate(x), predicate(y)), case
            finite = np.isfinite(x)
            error = float(np.max(np.abs(x[finite]-y[finite]), initial=0.))
            assert error < 1e-12, (case, error)
            reports[case] = dict(rows=len(y), matched_sample_order=True, missing_input=int(values.isna().sum()),
                                 max_absolute_finite_difference=error, finite=int(finite.sum()),
                                 positive_infinity=int(np.isposinf(y).sum()), negative_infinity=int(np.isneginf(y).sum()),
                                 all_nonfinite_masks_match=True, source_warnings=len(source_warnings))
    assert len(reports) == 24 and jar_hash == digest(args.jar)
    result = dict(status="PASS", source_utility_sha256=SOURCE_DIGEST, jar_sha256=jar_hash, software_version="1.0",
                  python_packages=dict(scipy=scipy.__version__, numpy=np.__version__, pandas=pd.__version__),
                  comparisons=reports, rows_compared=sum(v["rows"] for v in reports.values()),
                  max_absolute_finite_difference=max(v["max_absolute_finite_difference"] for v in reports.values()),
                  note="The standalone utility takes a floating-point pandas Series. Model-internal RINT is a separate operation.")
    with args.receipt.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2, allow_nan=False)
        out.write("\n")


if __name__ == "__main__":
    main()
