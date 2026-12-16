# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck the public R002 and R034 data with packaged and direct HyPrColoc fits."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

HERE = Path(__file__).resolve().parent
TOOLS = HERE.parent
CONTROLS = TOOLS.parents[1] / "docs/literature/hyprcoloc"
sys.path.insert(0, str(TOOLS))
from hyprcoloc_matrix_verify import DIGESTS
from hyprcoloc_study_prepare import prepare
from hyprcoloc_sources import FINNGEN, WORKBOOK, PANEL_SHA256, digest


class Missing(Exception):
    """The comparison needs an unavailable input or runtime."""


def check(value, message):
    if not value:
        raise ValueError(message)


def run(*command, cwd, output=None):
    p = subprocess.run(command, cwd=cwd, capture_output=True, text=True, timeout=600)
    if p.returncode:
        detail = (p.stdout + p.stderr)[-1200:]
        error = Missing if p.returncode == 3 else ValueError
        raise error(f"{command[0]} exited {p.returncode}. {detail}")
    if output:
        output.write_text(p.stdout + p.stderr, encoding="utf-8")
    return p.stdout


def rows(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def require_file(path, expected=None):
    if not path.is_file():
        raise Missing(f"Restore {path}.")
    if expected:
        check(digest(path) == expected, f"Unexpected SHA-256 for {path}")


def controls(src, out, jar, library):
    # Pin the authors' scripts before executing the preparation expressions.
    study = out / "source"
    study.mkdir()
    for key, sha in DIGESTS.items():
        original = src / "study" / ("R002-snps.gz" if key.startswith("R002") else key)
        require_file(original, sha)
        shutil.copyfile(original, study / key)
    for name, sha in FINNGEN.items():
        path = src / "native" / name / "range.tsv"
        require_file(path, sha)
        shutil.copyfile(path, study / (name + ".tsv"))
    matrix = json.loads(run(sys.executable, "-B", TOOLS / "hyprcoloc_matrix_verify.py",
        "--source", study, "--inputs", study, "--jar", jar, "--work", out / "matrices", cwd=out))
    check(matrix["credible_sets"]["0.95"] == {"groups": 16247, "members": 59171,
          "insufficient_mass": 0}, "R002 released credible sets changed")
    bank = out / "bank"
    run(sys.executable, "-B", CONTROLS / "NATIVE-prepare.py", "--source", src / "native",
        "--work", bank, cwd=out)
    run("Rscript", "--vanilla", CONTROLS / "NATIVE-oracle.R", bank, cwd=out, output=out / "bank.log")
    native = json.loads(run(sys.executable, "-B", CONTROLS / "NATIVE-verify.py",
        "--work", bank, "--jar", jar, cwd=out))
    # Match the published gene script's default trait coding on the format control.
    align = out / "original/r002-align"
    align.mkdir(parents=True)
    for name in ("betas.tsv", "ses.tsv"):
        shutil.copyfile(out / "matrices/r002-gene" / name, align / name)
    result = out / "original.json"
    run(sys.executable, "-B", TOOLS / "hyprcoloc_original_verify.py", "--stage", out / "original",
        "--library", library, "--report", result, "--jar", jar, "--sha256", digest(jar),
        "--cases", "default,binary,no-signal,correlated,r002-align", cwd=out)
    gene_set = out / "gene-set"
    run("java", "-jar", jar, "hyprcoloc", "credible-set", "--scores", align / "normal/snp-scores.tsv",
        "--out", gene_set, "--no-config", "--no-log", cwd=out)
    cluster, = rows(gene_set / "clusters.tsv")
    check(cluster["selected"] == "5" and cluster["reached_threshold"] == "true" and
          math.isclose(float(cluster["selected_mass"]), 0.9762506794429346, abs_tol=1e-12, rel_tol=0),
          "Alignment-first control set changed")
    return {"matrix": matrix, "native": native, "align_set": cluster,
            "original": json.loads(result.read_text())}


def compare(path):
    direct, = rows(path / "direct.tsv")
    expected = rows(path / "direct-scores.tsv")
    published, = rows(path.parent.parent / "full" / path.name / "reported.tsv")
    tests = {}
    for engine in ("coloc", "fit-original"):
        run_dir = path / engine
        result, = rows(run_dir / "results.tsv")
        for key in ("iteration", "traits", "candidate_snp", "dropped_trait"):
            check(result[key] == direct[key], f"{path} changed {key} in {engine}")
        summary = 0.0
        for key in ("regional_prob", "posterior_prob", "posterior_explained_by_snp"):
            if direct[key] == "NA":
                check(result[key] == "NA", f"{path} missingness changed for {key}")
                continue
            diff = abs(float(result[key]) - float(direct[key]))
            check(diff <= (0.00005000001 if engine == "coloc" else 1e-12),
                  f"{path} disagrees with direct R for {key}")
            summary = max(summary, diff)
        scores = rows(run_dir / "snp-scores.tsv")
        check(len(scores) == len(expected), f"{path} score count changed")
        delta = 0.0
        for a, b in zip(scores, expected):
            check(a["variant"] == b["variant"] and a["iteration"] == "1", f"{path} score order changed")
            diff = abs(float(a["probability"]) - float(b["probability"]))
            check(diff < 1e-10, f"{path} disagrees with R on {a['variant']}")
            delta = max(delta, diff)
        status = json.loads((run_dir / "analysis-status.json").read_text())
        if engine == "coloc":
            check("independent" in (run_dir / "WARNINGS.md").read_text(), "Missing independence warning")
        tests[engine] = {"scores": len(expected), "max_score_error": delta,
                         "max_summary_error": summary, "status": status["status"]}
    markers = {r["variant"]: r["nmr_rsid"] for r in rows(path / "markers.tsv")}
    candidate = markers[direct["candidate_snp"]] if direct["traits"] != "None" else "NA"
    return {"variants": len(markers), "candidate": candidate, "published_candidate": published["candidate"],
            "posterior": direct["posterior_prob"], "published_posterior": published["posterior"],
            "same_cluster_decision": (direct["traits"] == "None") == (published["posterior"] == "NA"),
            "engines": tests}


def study(args, src, out):
    workbook = src / "R034-6.xlsx"
    require_file(workbook, WORKBOOK)
    prepare(src / "ranges", out / "full")
    meta = json.loads((out / "full/harmonization.json").read_text())
    hashes = {k: v["sha256"] for k, v in meta.items()}
    check(hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest() == PANEL_SHA256,
          "R034 variant IDs, harmonized effects or standard errors changed")
    run("Rscript", "--vanilla", HERE / "hyprcoloc_compare.R", workbook, out,
        cwd=out, output=out / "direct.log")
    for gene in meta:
        lead, = rows(out / "full" / gene / "reported.tsv")
        with gzip.open(src / "ranges" / (gene + "-icp.tsv.gz"), "rt") as f:
            original, = [r for r in csv.DictReader(f, delimiter="\t") if r["pos"] == lead["pos"]
                         and {r["ref"], r["alt"]} == {lead["effect"], lead["other"]}]
        sign = 1 if lead["effect"] == original["alt"] else -1
        for field, name, scale in (("beta", "beta", sign), ("sebeta", "se", 1), ("pval", "p", 1)):
            check(math.isclose(float(original[field]), scale * float(lead[name]), rel_tol=1e-12),
                  f"Table S12 lead disagrees at {gene} for {field}")

    def fit(path):
        for engine in ("coloc", "fit-original"):
            extra = [] if engine == "coloc" else ["--r-library", args.library, "--snp-scores", "true"]
            run("java", "-Xmx768m", "-jar", args.jar, "hyprcoloc", engine, "--betas", "betas.tsv",
                "--ses", "ses.tsv", "--binary-traits", "ICP", *extra, "--no-log", "--no-config",
                "--out", engine, cwd=path, output=path / (engine + ".log"))
        return compare(path)

    summary = {}
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        for window in ("full", "focused"):
            fits = pool.map(fit, [out / window / gene for gene in meta])
            summary[window] = dict(zip(meta, fits))
    return summary


def negative_controls(jar, out):
    terms = ["--betas", "betas.tsv", "--ses", "ses.tsv"]
    d = out / "focused" / "HNF4A"
    cases = (("no-runtime", "fit-original", terms + ["--rscript", str(d / "absent-Rscript")],
              3, "SKIP3"), ("missing-se", "coloc", ["--betas", "betas.tsv", "--ses", "missing.tsv"],
                             3, "SKIP3"), ("invalid-se", "coloc", ["--betas", "betas.tsv", "--ses", "betas.tsv"],
                             2, "FAIL2"))
    observed = {}
    for label, op, options, code, marker in cases:
        target = d / label
        proc = subprocess.run(["java", "-jar", jar, "hyprcoloc", op, *options, "--out", label,
                               "--no-config", "--no-log"], cwd=d, capture_output=True, text=True, timeout=60)
        check(proc.returncode == code and marker in proc.stderr and
              marker in (target / "WARNINGS.md").read_text() and not list(target.glob("*.tsv")),
              f"Unexpected {label} result. {proc.stderr[-600:]}")
        observed[label] = json.loads((target / "analysis-status.json").read_text())
    return observed


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("jar", "library", "sources", "out"):
        p.add_argument("--" + arg, type=lambda s: Path(s).resolve(), required=True)
    p.add_argument("--workers", type=int, choices=(1, 2, 3, 4), default=1)
    args = p.parse_args()
    try:
        check(__debug__ and sys.version_info >= (3, 11), "Use Python 3.11+ with assertions enabled")
        require_file(args.jar)
        if not shutil.which("Rscript") or not shutil.which("java"):
            raise Missing("Add Java 21 and Rscript to PATH.")
        os.environ["R_LIBS_USER"] = os.pathsep.join(filter(None, [
            str(args.library), os.environ.get("R_LIBS_USER")]))
        required = 'c("hyprcoloc","dplyr","readr","tidyr","stringr","tibble","data.table","readxl","vroom")'
        probe = subprocess.run(["Rscript", "--vanilla", "-e",
            f'if (!all(vapply({required}, requireNamespace, logical(1), quietly=FALSE)) || '
            'as.character(packageVersion("hyprcoloc")) != "1.0") quit(status=3)'], timeout=90)
        if probe.returncode:
            raise Missing("Install compatible R packages listed in HYPRCOLOC.md and check --library.")
        for f in ("R034-6.xlsx", "ranges/ranges.json"):
            require_file(args.sources / f)
        args.out.mkdir(parents=True, exist_ok=False)
        result = {"jar_sha256": digest(args.jar), "package_version": "1.0"}
        result["controls"] = controls(args.sources, args.out, args.jar, args.library)
        result["R034"] = study(args, args.sources, args.out)
        result["negative_controls"] = negative_controls(args.jar, args.out)
        path = args.out / "comparison.json"
        path.write_text(json.dumps(result, allow_nan=False, indent=2) + "\n", encoding="utf-8")
        print(f"PASS. See {path} for numerical checks and differences from the paper.")
        return 0
    except Missing as e:
        print(f"SKIP3. {e} Restore the prerequisite and retry with a new --out.", file=sys.stderr)
        return 3
    except Exception as e:
        print(f"FAIL2. {type(e).__name__} {e}. Review source versions and logs before retrying.",
              file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
