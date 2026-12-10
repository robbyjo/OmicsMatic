"""Export a trusted binary sklearn RandomForestClassifier in the model's original Python environment."""
import argparse
import gzip
import hashlib
import io
import os
from pathlib import Path
import tempfile


def export(model_path, expected, destination):
    import joblib
    import numpy as np
    from sklearn.ensemble import RandomForestClassifier

    if destination.exists():
        raise ValueError("Select a new forest output path")
    data = model_path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != expected.lower():
        raise ValueError("Model SHA-256 differs. Verify the trusted source and the expected digest.")
    model = joblib.load(io.BytesIO(data))
    if type(model) is not RandomForestClassifier or model.n_outputs_ != 1 or list(model.classes_) != [0, 1]:
        raise ValueError("Expected a binary RandomForestClassifier with class order [0, 1]")
    features = getattr(model, "n_features_in_", None)
    if features is None:
        features = model.n_features_
    side = int(np.sqrt(features))
    if side < 3 or side % 2 == 0 or side ** 2 != features:
        raise ValueError("Model feature count must define an odd square Peakachu image")
    path = None
    try:
        with tempfile.NamedTemporaryFile(dir=destination.parent, delete=False) as raw:
            path = Path(raw.name)
            stream = gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) if destination.suffix == ".gz" else raw
            with io.TextIOWrapper(stream, encoding="utf-8", newline="\n") as out:
                out.write(f"peakachu-forest-v1\t{features}\t{len(model.estimators_)}\n")
                out.write("tree\tnode\tleft\tright\tfeature\tthreshold\tclass0\tclass1\n")
                for number, estimator in enumerate(model.estimators_):
                    t = estimator.tree_
                    if t.value.shape != (t.node_count, 1, 2):
                        raise ValueError(f"Unexpected tree class shape at tree {number}")
                    for n in range(t.node_count):
                        fields = [number, n, t.children_left[n], t.children_right[n], t.feature[n],
                                  float(t.threshold[n]), float(t.value[n, 0, 0]), float(t.value[n, 0, 1])]
                        out.write("\t".join(map(str, fields)) + "\n")
        os.link(path, destination)
    finally:
        if path is not None:
            path.unlink(missing_ok=True)
    print(f"Input model SHA-256 {digest}. Exported {len(model.estimators_)} trees and {features} features.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", required=True, type=Path)
    parser.add_argument("--trusted-model-sha256", required=True,
                        help="Verified checksum for an authorized, trusted model; loading pickle executes Python code.")
    parser.add_argument("--out", required=True, type=Path, help="New .tsv or .tsv.gz file")
    args = parser.parse_args()
    export(args.model, args.trusted_model_sha256, args.out)
