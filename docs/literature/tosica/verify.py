"""Compare the packaged TOSICA workflow against the upstream v1.0.0 training and prediction calls."""
import argparse
import csv
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def compare(a, work):
    os.chdir(work)
    for key in ("MKL_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS"):
        os.environ[key] = "1"
    for key in ("MPLCONFIGDIR", "NUMBA_CACHE_DIR", "TORCH_HOME", "XDG_CACHE_HOME"):
        os.environ[key] = str(work)
    os.environ["CUDA_VISIBLE_DEVICES"] = ""
    import numpy as np
    import pandas as pd
    import torch
    import TOSICA
    import scanpy as sc
    from scipy.sparse import csr_matrix
    from sklearn.metrics import f1_score

    torch.set_num_threads(1)
    assert TOSICA.__version__ == "1.0.0"
    rng = np.random.default_rng(3751)
    genes = ["feature_" + str(i) for i in range(30)]
    pathways = work / "markers.gmt"
    pathways.write_text("".join("token%d\tna\t%s\n" % (i, "\t".join(genes[10*i:10*i+10]))
                                for i in range(3)), encoding="utf-8")
    labels = np.array(["cell A", "cell B", "cell C"])

    def cells(n, prefix):
        types = np.arange(n) % 3
        mean = np.where(types[:, None] == np.arange(30)[None, :] // 10, 12.0, 1.0)
        x = np.log1p(rng.poisson(mean)).astype(np.float32)
        ids = [prefix + str(i) for i in range(n)]
        obs = pd.DataFrame({"Celltype": labels[types], "study": np.where(np.arange(n)%2,"right","left")}, index=ids)
        return sc.AnnData(x, obs=obs, var=pd.DataFrame(index=genes))

    reference = cells(96, "r")
    query = cells(51, "q")
    reference.write_h5ad("ref.h5ad")
    reverse = query[:, ::-1].copy()
    reverse.X = csr_matrix(reverse.X)
    reverse.write_h5ad("test.h5ad")
    TOSICA.train(reference, gmt_path=str(pathways), label_name="Celltype", epochs=3)
    weights, = work.glob("weights*/model-0.pth")
    direct = TOSICA.pre(sc.AnnData(query.X, var=query.var.copy()), model_weight_path=str(weights))

    def invoke(operation, name, options, expected):
        p = subprocess.run([a.java, "-jar", a.jar, "tosica", operation, *options, "--out", name,
                            "--no-config", "--no-log"], cwd=work, capture_output=True, timeout=600)
        if p.returncode != expected:
            raise RuntimeError((p.returncode, (p.stdout + p.stderr)[-1800:]))
        target = work / name
        assert json.loads((target / "analysis-status.json").read_text())["exit_code"] == expected
        if expected:
            assert ("SKIP3" if expected == 3 else "FAIL2") in (target / "WARNINGS.md").read_text()
            assert not list(target.glob("*.tsv"))
        return target

    flags = ["--reference", "ref.h5ad", "--query", "test.h5ad", "--study", "study", "--pathways", pathways]
    dest = invoke("benchmark", "benchmark", [*flags, "--python", sys.executable], 0)
    rows = table(dest / "predictions.tsv")
    assert len(rows) == query.n_obs
    assert [r["cell_id"] for r in rows] == query.obs_names.tolist()
    assert [r["truth"] for r in rows] == query.obs.Celltype.tolist()
    assert [r["study"] for r in rows] == query.obs.study.tolist()
    assert [r["prediction"] for r in rows] == direct.obs.Prediction.tolist()
    error = max(abs(float(row["probability"]) - float(v)) for row,v in zip(rows, direct.obs.Probability))
    assert math.isfinite(error) and error < 1e-6
    metrics = table(dest / "metrics.tsv")
    assert len(metrics) == 6
    for row in metrics:
        mask = query.obs.study.to_numpy() == row["study"]
        y = query.obs.Celltype.to_numpy()[mask]
        predicted = direct.obs.Prediction.to_numpy()[mask]
        value = f1_score(y, predicted, labels=[row["cell_type"]], average=None)[0]
        assert abs(value - float(row["f1"])) < 1e-12
    repeated = invoke("metrics", "scores", ["--input", dest/"predictions.tsv"], 0)
    for key in ("accuracy.tsv", "metrics.tsv", "confusion.tsv"):
        assert digest(dest/key) == digest(repeated/key)
    invoke("benchmark", "absent", [*flags, "--python", work/"missing"], 3)
    invoke("benchmark", "invalid", [*flags, "--python", sys.executable, "--checkpoint", "3"], 2)
    return {"jar_sha256": digest(a.jar), "source_commit": "6720058799889e7bbd5d253b2858d54d658cb4aa",
            "source_sha256": {f.name:digest(f) for f in sorted(Path(TOSICA.__file__).parent.glob("*.py"))},
            "versions": {"tosica":TOSICA.__version__, "torch":torch.__version__, "numpy":np.__version__},
            "synthetic":{"reference":96,"query":51,"genes":30,"pathways":3,"studies":2,"f1_rows":len(metrics),
                         "epochs":3,"checkpoint":0,"matched_labels":len(rows),"max_score_error":error},
            "exit_checks":{"completed":0,"missing":3,"invalid":2}}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without Python optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    opts = parser.parse_args()
    opts.jar = opts.jar.resolve()
    start = Path.cwd()
    with tempfile.TemporaryDirectory(prefix="tosica-") as temp:
        try:
            report = compare(opts, Path(temp))
        finally:
            os.chdir(start)
    with opts.out.open("x", encoding="utf-8") as f:
        json.dump(report, f, sort_keys=True, indent=2)
        f.write("\n")
    print(report["synthetic"])
