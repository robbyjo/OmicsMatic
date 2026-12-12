"""Compare real PyWGCNA failures and published JAR diagnostics. Run in a 2.2.1 environment."""
import argparse
import contextlib
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import numpy as np
import pandas as pd
from PyWGCNA import WGCNA


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def control(root):
    rng = np.random.default_rng(3767)
    latent = rng.normal(4, 1, 40)
    df = pd.DataFrame({f"Gene{i}": latent + rng.normal(0, .22, 40) for i in range(32)},
                      index=[f"S{i:03}" for i in range(40)])
    source = root / "one-group.tsv"
    df.to_csv(source, sep="\t", index_label="sample")
    return source


def direct(source, size, log):
    data = pd.read_csv(source, sep="\t", index_col=0, float_precision="round_trip")
    obj = WGCNA(geneExp=data, minModuleSize=size, powers=[1, 2, 3, 4, 5, 6])
    with log.open("w") as stream, contextlib.redirect_stderr(stream), contextlib.redirect_stdout(stream):
        try:
            obj.preprocess(show=False)
            obj.findModules()
        except (Exception, SystemExit) as issue:
            assert obj.sft is not None and len(obj.sft) == 6
            return f"{type(issue).__name__}: {issue}", obj.sft.astype(float)
    raise AssertionError("Expected the pinned source to report a model failure.")


def check(root, jar, java, name, source, python, options, code, diagnostic, env=None):
    out = root / name
    proc = subprocess.run([java, "-jar", str(jar), "pywgcna", "modules", "--expression",
                           str(source), "--python", str(python), "--out", str(out),
                           *options, "--no-log", "--no-config"], text=True, capture_output=True, env=env)
    assert proc.returncode == code, (name, proc.returncode, proc.stderr, proc.stdout)
    status = (out / "status.tsv").read_text()
    state = "skipped" if code == 3 else "failed"
    assert status.splitlines()[1] == f"modules\t{state}\t{code}"
    assert diagnostic in proc.stderr and diagnostic in (out / "WARNINGS.md").read_text()
    assert not (out / "modules.tsv").exists() and not (out / "eigengenes.tsv").exists()
    assert not (out / "original-work").exists()
    return {"status": state, "exit": code, "message_verified": diagnostic,
            "stderr_and_warning": True, "complete_scientific_outputs_present": False}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--java", default="java")
    parser.add_argument("--unconfigured-python", required=True)
    parser.add_argument("--work", required=True, type=Path)
    args = parser.parse_args()
    root = args.work.resolve()
    root.mkdir(parents=True, exist_ok=False)
    jar = args.jar.resolve()
    expression = control(root)
    rows = {}
    for size in (24, 32):
        name = f"source-minimum-{size}"
        reason, expected = direct(expression, size, root / (name + ".direct.log"))
        row = check(root, jar, args.java, name, expression, sys.executable,
                    ["--min-module-size", str(size), "--powers", "1,2,3,4,5,6"], 2, reason)
        actual = pd.read_csv(root / name / "partial-soft-threshold.tsv", sep="\t").astype(float)
        assert list(actual.columns) == list(expected.columns)
        difference = np.abs(actual.to_numpy() - expected.to_numpy())
        np.testing.assert_allclose(actual, expected, rtol=1e-13, atol=1e-13)
        row.update(partial_fit_rows=len(actual), compared_fit_values=actual.size,
                   maximum_absolute_error=float(difference.max()))
        rows[name] = row
    for name, data, reason in [
        ("duplicate-genes", "sample\tA\tA\nS\t2\t3\n", "Gene IDs must be nonempty and unique"),
        ("duplicate-samples", "sample\tA\tB\n01\t1\t2\n01\t3\t4\n", "Duplicate or empty sample ID"),
        ("infinite-expression", "sample\tA\tB\nS\t1\tinf\n", "Infinite expression")]:
        file = root / (name + ".tsv")
        file.write_text(data)
        rows[name] = check(root, jar, args.java, name, file, sys.executable, [], 2, reason)
    rows["invalid-powers"] = check(root, jar, args.java, "invalid-powers", expression, sys.executable,
                                   ["--powers", "1,1"], 2, "distinct positive integers")
    rows["absent-expression"] = check(root, jar, args.java, "absent-expression", root / "absent.tsv",
                                      sys.executable, [], 3, "Supply a readable --expression")
    rows["absent-executable"] = check(root, jar, args.java, "absent-executable", expression,
                                      root / "unavailable/python", [], 3, "Supply --python")
    rows["uninstalled-package"] = check(root, jar, args.java, "uninstalled-package", expression,
                                       args.unconfigured_python, [], 3, "PyWGCNA could not load")
    # Exercise the version guard without installing a second engine. The synthetic metadata
    # precedes the real distribution on sys.path; the worker checks its version before import.
    metadata = root / "guard" / "PyWGCNA-0.0.0.dist-info"
    metadata.mkdir(parents=True)
    (metadata / "METADATA").write_text("Metadata-Version: 2.1\nName: PyWGCNA\nVersion: 0.0.0\n")
    env = {**os.environ, "PYTHONPATH": str(metadata.parent)}
    rows["version-guard-metadata-fixture"] = check(root, jar, args.java, "version-guard-metadata-fixture",
                                                  expression, sys.executable, [], 3, "Found PyWGCNA 0.0.0", env)
    result = {"status": "passed", "jar_sha256": digest(jar), "one_group_input_sha256": digest(expression),
              "source_version": "2.2.1", "rows": rows}
    (root / "report.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
