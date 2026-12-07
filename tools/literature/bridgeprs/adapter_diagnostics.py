"""Exercise the packaged BridgePRS adapter's Linux skip, failure and recovery behavior."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess


HEADER = "population\tsumstats\tqc_snplist\tbfile\tld_bfile\tld_ids\ttest_data\tvalid_data"
SOURCES = ["Bash/BridgePRS.sh", "Rscripts/est_beta_bychr.R", "Rscripts/est_beta_InformPrior_bychr.R",
           "Rscripts/predict_bychr.R", "Rscripts/pred_combine_en.R", "Rscripts/functions.R"]


def population(name, data, summary=None):
    lo = name.lower()
    return "\t".join(map(str, [name, summary or data / "sumstats" / (lo + ".chr"), data / "sumstats/qc_snplist3.txt",
                               data / "bfiles/chr", data / "bfiles/chr", data / (lo + "_ids.txt"),
                               data / (lo + "_test.dat"), data / "afr_valid.dat" if name == "AFR" else "NA"]))


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(jar, root, runtime, data, java):
    root.mkdir()
    data_alias = root / "original data"
    data_alias.symlink_to(data, target_is_directory=True)
    config = root / "population inputs.tsv"
    config.write_text("\n".join([HEADER, population("EUR", data_alias), population("AFR", data_alias)]) + "\n")
    wrong = root / "duplicate.tsv"
    wrong.write_text(config.read_text().replace("AFR\t", "EUR\t"))
    short = root / "missing-summary.tsv"
    short.write_text("\n".join([HEADER, population("EUR", data_alias, root / "missing/chr"), population("AFR", data_alias)]) + "\n")
    changed = root / "modified source"
    for suffix in SOURCES:
        src, dest = runtime / "src" / suffix, changed / "src" / suffix
        dest.parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(src, dest)
    with (changed / "src/Bash/BridgePRS.sh").open("a", encoding="utf8") as stream:
        stream.write("\n# Diagnostic copy only.\n")
    empty = root / "empty-R-library"
    empty.mkdir()
    cases = {}
    def check(name, code, message, config_file=config, runtime_dir=runtime, extra=(), partial=False):
        dest = root / name
        args = [java, "-jar", str(jar), "bridgeprs", "run", "--populations", str(config_file),
                "--runtime-dir", str(runtime_dir), "--phenotype", "y", "--out", str(dest),
                *extra]
        result = subprocess.run(args, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=900)
        if not (dest / "analysis-status.json").is_file():
            raise RuntimeError(f"{name}: no status file, rc={result.returncode}, stderr={result.stderr}")
        status = json.loads((dest / "analysis-status.json").read_text())
        warnings = (dest / "WARNINGS.md").read_text()
        if (result.returncode != code or status["exit_code"] != code or message not in warnings
                or warnings.strip() not in result.stderr or (dest / "original").exists()
                or (dest / "diagnostic-original").is_dir() != partial
                or any((dest / p).exists() for p in ("inputs", "engine", "controls"))):
            raise RuntimeError(f"{name}: {result.returncode}/{code}, {status}, {warnings}, stderr={result.stderr}")
        cases[name] = dict(exit_code=code, status=status["status"], recovery_visible=True, admitted_model=False,
                           retained_partial_tree=partial, diagnostic_message=message)
    check("missing-manifest", 3, "SKIP3", root / "absent.tsv")
    check("unknown-release", 2, "--release must be 0.1 or 2023-11-13", extra=["--release", "latest"])
    check("duplicate-population", 2, "two distinct populations", wrong)
    check("missing-runtime", 3, "SKIP3", runtime_dir=root / "absent-runtime")
    check("source-drift", 2, "source differs", runtime_dir=changed)
    check("missing-plink", 3, "Executable", extra=["--plink", str(root / "absent-plink")])
    check("missing-rscript", 3, "Executable", extra=["--rscript", str(root / "absent-rscript")])
    check("missing-r-packages", 3, "Install the R packages", extra=["--r-library", str(empty)])
    check("missing-chromosome", 3, "chr1.glm.linear.gz", short)
    check("unrecognized-summary-suffix", 2, "--summary-suffix", extra=["--summary-suffix", "../unsafe"])
    check("wrong-plink-runtime", 2, "requires PLINK 1.9", extra=["--plink", "/usr/bin/Rscript"])
    check("invalid-covariate-name", 2, "Invalid covariate column", extra=["--covariates", "INVALID VALUE"])
    check("invalid-snp-header", 2, "upstream", extra=["--snp-column", "NONEXISTENT_SNP_HEADER", "--cores", "2", "--seed", "25176"], partial=True)
    return dict(status="PASS", jar_sha256=digest(jar), source_version="0.1", driver_sha256=digest(runtime / "src/Bash/BridgePRS.sh"),
                cases=cases, full_workflow_comparisons="ORIGINAL-COMPARISON.json")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("jar", "scratch", "runtime", "data", "report"):
        p.add_argument("--" + arg, type=Path, required=True)
    p.add_argument("--java", default="java")
    a = p.parse_args()
    out = run(a.jar.resolve(), a.scratch.resolve(), a.runtime.resolve(), a.data.resolve(), a.java)
    a.report.write_text(json.dumps(out, indent=2) + "\n")
