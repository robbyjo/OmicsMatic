"""Exercise the released fit-quality classification on the genuinely rejected saved control."""
import argparse
import ast
import hashlib
import json
import zipfile
from pathlib import Path

import xarray as xr


def digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1024 * 1024), b""):
            sha.update(data)
    return sha.hexdigest()


def validate(jar, old_results):
    source_manifest = json.loads((old_results/"run.json").read_text())
    old_nc = old_results / "posterior.nc"
    sha = digest(old_nc)
    if sha != source_manifest["outputs_sha256"]["posterior.nc"]:
        raise ValueError("Original rejected trace digest changed")
    with xr.open_dataset(old_nc, group="sample_stats") as stats:
        n = int(stats.is_accepted.size)
        accepted = int(stats.is_accepted.values.sum())
        divergences = int(stats.diverging.values.sum())
    if (n, accepted, divergences) != (15000, 0, 15000):
        raise ValueError("Not the qualified cff3 source run with 15,000 rejected divergent draws")
    with zipfile.ZipFile(jar) as z:
        resource = z.read("org/jlinalg/omics/sccoda/workflow.py")
    tree = ast.parse(resource)
    function, = [node for node in tree.body if isinstance(node, ast.FunctionDef) and node.name == "inference_diagnostics"]
    namespace = {}
    exec(compile(ast.Module(body=[function], type_ignores=[]), "packaged-scCODA-diagnostic", "exec"), namespace)
    classify = namespace[function.name]
    status, warning = classify(accepted, divergences, n)
    if status != "unreportable" or "cannot support inference" not in warning or "independent chains" not in warning:
        raise ValueError("Packaged guard failed the actual source-trace control")
    for args, expected in [((0, 0, 10), "unreportable"), ((1, 10, 10), "unreportable"),
                           ((1, 9, 10), "requires-convergence-review")]:
        if classify(*args)[0] != expected:
            raise ValueError("Rejected/divergent guard changed")
    jar_digest = digest(jar)
    return {"qualified_jar_sha256": jar_digest, "source_trace_jar_sha256":
            "cff3ccf4e7dff21370e7b8efbe1dec38344e2870ff54a309b6f2b87988e703d5",
            "retained_draws": n, "accepted_draws": accepted, "divergent_draws": divergences,
            "inference_status": status, "warning": warning, "original_trace_hash_verified_privately": True,
            "additional_zero_accepted_and_all_divergent_boundaries": True,
            "scope": "The genuine sampled posterior and source outputs remained unchanged; the current packaged classifier was applied to its retained trace."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("final_jar", type=Path)
    p.add_argument("immutable_old_results", type=Path)
    a = p.parse_args()
    print(json.dumps(validate(a.final_jar, a.immutable_old_results), indent=2))
