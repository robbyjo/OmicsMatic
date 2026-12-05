"""Export both pinned v1.3 power-law models into non-executable Java resources."""
import argparse
import csv
import gzip
import hashlib
import json
import pickle
from pathlib import Path

COMMIT = "754ce2af985d201cf1a2e3e692aed09d233a16f1"
FILES = ("feature_table.tsv", "model.pkl", "qnorm_reference.tsv.gz")
INPUTS = {
    "multiome_powerlaw_v3": (
        "5235a000cd7d647449e78902c796035ab32d4cdadb32c31bf9137fcef6774048",
        "2c6fa2f57c1cf9dc1747a528885a9ff4e4abcf627cdaccd9ee21f9186ace5b19",
        "c2277755e958c03e2d6ff2e26fbc96c9354ed2a523d9418053cbd9cd325cd0a0"),
    "scATAC_powerlaw_v3": (
        "b39a0998f6a11a6db4f2a9ca3bb37cea5985ce37b1029e188e6f2a2a77e2eeab",
        "c974d9f14bb73702098fc83d128cb6c848f0568b9f0b612d7e5d36a0092cf877",
        "71cd309dea388cd821ddc63fac213b0b1949eb8a82371a9b6620c084170d1268"),
}


def export(original, destination):
    import numpy as np
    import pandas as pd
    import sklearn
    from sklearn.linear_model import LogisticRegression

    assert (sklearn.__version__, pd.__version__, np.__version__) == ("1.2.1", "1.5.3", "1.21.6")
    destination.mkdir(parents=True, exist_ok=False)
    for name, pins in INPUTS.items():
        source, output = original / name, destination / name
        output.mkdir()
        for filename, sha in zip(FILES, pins):
            if hashlib.sha256((source / filename).read_bytes()).hexdigest() != sha:
                raise ValueError("Released file integrity check failed: " + name + "/" + filename)
        # Only the fixed, byte-verified first-party release is deserialized.
        fitted = pickle.loads((source / "model.pkl").read_bytes())
        with (source / "feature_table.tsv").open() as f:
            features = [r["feature"] for r in csv.DictReader(f, delimiter="\t")]
        assert type(fitted) is LogisticRegression and fitted.classes_.tolist() == [0, 1]
        assert features == fitted.feature_names_in_.tolist() and fitted.coef_.shape == (1, 6)
        assert fitted.intercept_.shape == (1,) and np.isfinite(fitted.coef_).all() and np.isfinite(fitted.intercept_).all()
        coefficients = {"schema": 1, "release": "1.3", "model": name, "source_commit": COMMIT,
                        "intercept": float(fitted.intercept_[0]),
                        "features": [{"feature": f, "coefficient": float(c)} for f, c in zip(features, fitted.coef_[0])]}
        (output / "model.json").write_bytes((json.dumps(coefficients, indent=2, allow_nan=False) + "\n").encode("ascii"))
        # pandas' default decimal parser is also used by the upstream scorer.
        # Serialize those exact binary64 values instead of reparsing its TSV in Java.
        reference = pd.read_csv(source / "qnorm_reference.tsv.gz", sep="\t")
        assert reference.columns.tolist() == ["quantile", "reference_score"] and len(reference) == 10000
        coordinates = reference["quantile"].to_numpy()
        assert coordinates[0] == 0 and coordinates[-1] == 1 and (np.diff(coordinates) > 0).all()
        with (output / "quantiles.tsv.gz").open("xb") as target:
            with gzip.GzipFile(filename="", fileobj=target, mode="wb", mtime=0, compresslevel=9) as dest:
                dest.write(b"quantile\tscore\n")
                for q, s in reference.itertuples(index=False, name=None):
                    assert np.isfinite(s)
                    dest.write(("%.17g\t%.17g\n" % (q, s)).encode("ascii"))
        with gzip.open(output / "quantiles.tsv.gz", "rt") as f:
            rows = csv.DictReader(f, delimiter="\t")
            actual = np.array([[float(r["quantile"]), float(r["score"])] for r in rows])
        assert np.array_equal(actual, reference.to_numpy())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("original", type=Path)
    parser.add_argument("destination", type=Path)
    args = parser.parse_args()
    export(args.original, args.destination)
