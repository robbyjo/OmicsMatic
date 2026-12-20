# SPDX-License-Identifier: GPL-3.0-or-later
"""Direct original-function controls for the native SuSiE summary diagnostic. No downloads."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tarfile
import tempfile
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
SOURCE = ROOT / "src/main/resources/org/jlinalg/omics/susie-workflow"
DESIGN = ROOT / "src/benchmark/resources/susie/N3finemapping.bin.gz"
CASES = ("mle", "pseudo", "fullrank", "fixed", "above_one", "missing", "large_n",
         "singular", "singular_zero", "partial_gt_one", "indefinite", "insample",
         "historical_flip", "historical_corrected", "vignette_flip", "vignette_corrected",
         "regularize")


def require(ok, detail):
    if not ok:
        raise ValueError(detail)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t", quoting=csv.QUOTE_NONE))


def reference(args, tmp):
    latest = SOURCE / "0.14.2/R/susie_utils.R"
    require(sha(latest) == "19bd168a1d9bb194c31a9f17f58b06600ddfa1788b783becc664b3f669df40a2", "0.14.2 source")
    require(sha(SOURCE / "0.12.35/R/susie_utils.R") ==
            "af6cdaabb3d78c89157cab7aa698592446f80fe4dd0f91be16ef0a997b9091cc", "0.12.35 source")
    require(sha(DESIGN) == "0c00bec50cb8a9354e8e8fecdfedb42052afaf452d2afb2239b38b12694b2f42", "N3 design")
    require(sha(args.vignette) == "e0861489cc5f8bff8dd94dbe8247e82f3f1f9344f2f8066eb4dac3b94310b75e",
            "Check the pinned vignette simulation")
    require(sha(args.archive) == "af2577a6615ad529486e1b32cc843f978da9c4ed0e477722c6a7d08420c212f3",
            "Check CRAN susieR 0.12.27")
    with tarfile.open(args.archive) as pkg:
        for path, digest in (
            ("R/susie_utils.R", "768d6488bb5cdac9cb28943d24654e90cd447033924dae761f9eefb8f4aaeb30"),
            ("data/SummaryConsistency.RData", "d9aa72ca2cf00f209434d09a95e80942cc627bdcc8b5e67346c9c54b5aceb360")
        ):
            payload = pkg.extractfile("susieR/" + path).read()
            require(hashlib.sha256(payload).hexdigest() == digest, path)
            (tmp / Path(path).name).write_bytes(payload)
    env = dict(os.environ, LC_ALL="C", LANG="C", OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    subprocess.run([args.rscript, "--vanilla", HERE / "reference.R", latest, args.vignette, DESIGN, tmp, tmp],
                   check=True, timeout=600, env=env)


def check(args, case, d):
    cfg, = table(d / "settings.tsv")
    dest = d / "result"
    cmd = [args.java, "-Xmx2g", "-jar", args.jar, "susie-tools", "rss-diagnostic",
           "--variants", d / "variants.tsv", "--ld", d / "ld.tsv", "--sample-size", cfg["n"],
           "--out", dest, "--no-config", "--no-log"]
    if case == "regularize":
        cmd.extend(["--operation", "regularize"])
    elif cfg["method"] == "fixed":
        cmd.extend(["--s", cfg["s"]])
    else:
        cmd.extend(["--method", cfg["method"]])
    if case == "missing":
        cmd.extend(["--missing-z", "zero"])
    subprocess.run(cmd, check=True, timeout=240)
    info, = table(dest / "diagnostic.tsv")
    expected = table(d / "expected.tsv")
    require(int(info["variants"]) == len(expected), "Dimension mismatch")
    s = float(info["s"])
    s_error = abs(s - float(cfg["s"]))
    require(s_error <= 1e-7, (case, "s", s_error))
    report = dict(size=len(expected), s=s, original_s=float(cfg["s"]), s_error=s_error)
    if case == "regularize":
        after = float(info["s_after_one_pass"])
        require(abs(after - float(cfg["s_after_one_pass"])) <= 1e-7, "Post-regularization estimate")
        actual = table(dest / "regularized.tsv")
        maxerr = 0.0
        for a, b in zip(actual, expected, strict=True):
            require(a["variant_id"] == b["variant_id"] and list(a) == list(b), "LD axis")
            for k in list(b)[1:]:
                delta = abs(float(a[k])-float(b[k]))
                require(delta < 1e-7, (case, k, delta))
                maxerr = max(delta, maxerr)
        return dict(report, after=after, expected_after=float(cfg["s_after_one_pass"]),
                    matrix_cells=len(actual)**2, max_ld_difference=maxerr)
    require(float(info["s_used"]) == (0.8 if s > 1 else s), "s actually used")
    actual = table(dest / "variants.tsv")
    original = table(d / "variants.tsv")
    require(ET.parse(dest / "diagnostic.svg").getroot().tag == "{http://www.w3.org/2000/svg}svg", "Invalid SVG")
    mixture = table(dest / "mixture.tsv")
    weights = [float(w["weight"]) for w in mixture]
    require(min(weights) >= 0 and math.isclose(sum(weights), 1.0, abs_tol=1e-10), "Mixture simplex")
    switch, outlier = [], []
    errors = {}
    for i, (a, b, raw) in enumerate(zip(actual, expected, original, strict=True), 1):
        require(a["variant_id"] == b["variant_id"] == raw["variant_id"], "Variant order")
        require(a["input_z"] == raw["z"] == "NA" if raw["z"] == "NA"
                else float(a["input_z"]) == float(raw["z"]), "Raw score")
        for field in ("z", "condmean", "condvar", "z_std_diff", "logLR", "two_sided_p"):
            value, target = float(a[field]), float(b["p" if field == "two_sided_p" else field])
            error = abs(value-target)
            scaled = error / (1+abs(target))
            errors[field] = max(errors.get(field, 0), scaled)
            require(scaled <= (1e-5 if field == "logLR" else 1e-6), (case, i, field, value, target))
        for flag, column, collection in (("possible_switch", "flag", switch),
                                         ("bonferroni_outlier", "outlier", outlier)):
            require(a[flag] == b[column].lower(), (case, i, flag))
            if a[flag] == "true":
                collection.append(i)
    if case.endswith("_flip"):
        require(switch == [int(cfg["flip"])] and int(cfg["signal"]) not in switch, "Planted switch")
    if case.endswith("_corrected") or case == "insample":
        require(not switch, "Unexpected sign flag")
    return dict(report, max_scaled_error=errors, switches=switch, outliers=outlier,
                output_sha256=sha(dest / "variants.tsv"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "archive", "vignette", "report", "java", "rscript"):
        parser.add_argument("--" + option, required=True, type=Path)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a fresh report path")
    result = dict(jar_sha256=sha(args.jar), vignette_sha256=sha(args.vignette),
                  archive_sha256=sha(args.archive), reference_sha256=sha(HERE / "reference.R"))
    with tempfile.TemporaryDirectory(prefix="susie-rss-") as folder:
        tmp = Path(folder)
        reference(args, tmp)
        result["runtime"] = (tmp / "runtime.txt").read_text().splitlines()
        result["cases"] = {name: check(args, name, tmp / name) for name in CASES}
    require(sha(args.jar) == result["jar_sha256"], "JAR changed")
    result["status"] = "PASS"
    with args.report.open("x", encoding="utf8") as handle:
        json.dump(result, handle, indent=2, sort_keys=True)
        handle.write("\n")
    print("PASS", len(CASES), "source comparisons")


if __name__ == "__main__":
    main()
