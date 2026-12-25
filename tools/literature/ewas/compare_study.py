#!/usr/bin/env python3
"""Compare native bacon on all six P173 summary tables. Requires Python 3.11+ and JAVA_HOME."""
# SPDX-License-Identifier: GPL-3.0-or-later
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess
import sys

from study import FIELDS, MD5, NAME, SIZE, THRESHOLD, TRAITS, digest, require

ARCHIVE = "e00757561beea34cb5479d8d21fb3f6b531e709ff72c2ecdf2e449fc786fb1bc"
MEMBERS = {
    "Glucose": "a90e0009b211b8a04e359f633bfc4eaa4244827610c8ecc3d7770ae0a792250a",
    "HDL_cholesterol": "7effbbae4872cfbef856aa364a4e8a3d97430c11d392158ab308b4072e6e2cca",
    "Total_cholesterol": "54418118d3f4de11a1b1e3e9ab44df4947b5e0682ee13310c995500da2890be7",
    "bmi": "8d0dc0f5d146ef7933baf6dc3c0ed8ecbf47cfb146d728284436262887a467c5",
    "body_fat": "05794065ad910888e1fb704b2260c4cb9d2beb532bb496c7b59938768ee7bbe3",
    "whr": "6714893a72c5b4ee7d6c25e0c62d5933ae4580b39b6e0151c4a794f14a8d6b4b",
}
FIT = ["mode", "bias", "inflation", "n", "used", "significant"]
ADJUSTED = ["id", "z", "z_INF", "beta_INF", "se_INF", "P_INF", "significant"]
ROWS = 752722
SEED = 173
ABS_TOL = 1e-12
REL_TOL = 1e-11
P_REL_TOL = 1e-8


def verify_inputs(folder):
    metadata = json.loads((folder / "metadata.json").read_text(encoding="utf-8"))
    pub = metadata["source"]
    require(pub["name"] == NAME and pub["bytes"] == SIZE and pub["publisher_checksum"] == "md5:" + MD5
            and pub["sha256"] == ARCHIVE and pub["whole_archive_verified"] is True,
            "Unexpected source archive metadata")
    require(metadata["threshold"] == THRESHOLD and metadata["strict_less_than"] is True
            and metadata["rows"] == ROWS * len(TRAITS) and metadata["omitted_rows"] == 0,
            "Unexpected study scope or exclusions")
    members = metadata["members"]
    require(set(members) == set(TRAITS) == set(MEMBERS), "Expected all six 20-PC traits")
    for trait in TRAITS:
        info = members[trait]
        name = f"Hannah_Smith_{trait}_OSCA_EWAS_20methPCs.csv"
        require(info["name"] == name and info["fields"] == FIELDS and
                info["rows"] == info["complete_rows"] == ROWS and info["omitted_rows"] == 0 and
                math.isfinite(info["bias"]) and math.isfinite(info["inflation"]) and info["inflation"] > 0,
                "Unexpected inputs for " + trait)
        require((folder / name).stat().st_size == info["bytes"] and
                digest(folder / name) == info["sha256"] == MEMBERS[trait], "Changed table for " + trait)
    return members


def read_fit(file, info, fixed):
    with file.open(encoding="utf-8", newline="") as handle:
        fields, row = csv.reader(handle, delimiter="\t", strict=True)
    require(fields == FIT and len(row) == len(FIT) and row[0], "Malformed fit.tsv")
    mode, bias, inflation, n, used, significant = row
    bias, inflation = float(bias), float(inflation)
    n, used, significant = int(n), int(used), int(significant)
    require(math.isfinite(bias) and math.isfinite(inflation) and inflation > 0
            and n == info["rows"] and 0 <= used <= n and 0 <= significant <= n,
            "Invalid fit.tsv summary")
    if fixed:
        require(math.isclose(bias, info["bias"], rel_tol=REL_TOL, abs_tol=ABS_TOL) and
                math.isclose(inflation, info["inflation"], rel_tol=REL_TOL, abs_tol=ABS_TOL),
                "Published correction parameters were not used")
    return dict(mode=mode, bias=bias, inflation=inflation, n=n, used=used, significant=significant)


def compare(original, adjusted, fit, info, fixed):
    source = csv.reader(original, strict=True)
    native = csv.reader(adjusted, delimiter="\t", strict=True)
    require(next(source, None) == FIELDS and next(native, None) == ADJUSTED, "Unexpected table headers")
    total = published = significant = overlap = 0
    max_beta = max_se = max_p = max_relative = 0.0
    bias, inflation = fit["bias"], fit["inflation"]
    root_two = math.sqrt(2)
    close = math.isclose
    for total, (left, right) in enumerate(zip(source, native, strict=True), 1):
        if len(left) != len(FIELDS) or len(right) != len(ADJUSTED) or left[2] != right[0]:
            raise ValueError(f"Probe order or row width differs at observation {total}")
        # Published layout has P_INF before se_INF. Native output reverses this pair.
        b, s = float(left[6]), float(left[7])
        pub_beta, pub_p, pub_se = float(left[10]), float(left[11]), float(left[12])
        z, z_inf, beta, se, p = map(float, right[1:6])
        if not (se > 0 and 0 <= p <= 1 and 0 < pub_p <= 1 and
                close(z, b / s, abs_tol=ABS_TOL, rel_tol=REL_TOL) and
                close(z_inf, (z - bias) / inflation, abs_tol=ABS_TOL, rel_tol=REL_TOL) and
                close(beta, b - bias * s, abs_tol=ABS_TOL, rel_tol=REL_TOL) and
                close(se, s * inflation, abs_tol=ABS_TOL, rel_tol=REL_TOL) and
                close(p, math.erfc(abs(z_inf) / root_two), rel_tol=P_REL_TOL)):
            raise ValueError(f"Inconsistent native correction at observation {total}")
        pub_hit, hit = pub_p < THRESHOLD, p < THRESHOLD
        if right[6] != ("true" if hit else "false"):
            raise ValueError(f"Wrong significance flag at observation {total}")
        published += pub_hit
        significant += hit
        overlap += pub_hit and hit
        max_beta = max(max_beta, abs(beta - pub_beta))
        max_se = max(max_se, abs(se - pub_se))
        max_p = max(max_p, abs(p - pub_p))
        max_relative = max(max_relative, abs(p - pub_p) / pub_p)
        if fixed and not (close(beta, pub_beta, abs_tol=ABS_TOL, rel_tol=REL_TOL) and
                          close(se, pub_se, abs_tol=ABS_TOL, rel_tol=REL_TOL) and
                          close(p, pub_p, rel_tol=P_REL_TOL) and hit == pub_hit):
            raise ValueError(f"Published correction differs at observation {total}")
    require(total == fit["n"] == info["rows"] and published == info["significant"] and
            significant == fit["significant"], "Incorrect row count or significant-hit total")
    return dict(rows=total, published_significant=published, significant=significant, overlap=overlap,
                lost=published - overlap, gained=significant - overlap, max_p_relative=max_relative,
                max_abs=dict(beta_INF=max_beta, se_INF=max_se, P_INF=max_p))


def run(java, jar, work, csv_path, info, fixed):
    label = "fixed" if fixed else "fresh"
    output = work / label
    log = work / (label + ".log")
    parameters = (["--bias", str(info["bias"]), "--inflation", str(info["inflation"])]
                  if fixed else ["--seed", str(SEED)])
    args = [java, "-Xmx1800m", "-XX:-UsePerfData", "-Djava.io.tmpdir=" + str(work), "-jar", jar,
            "bacon", "--input", csv_path, "--format", "p173", *parameters, "--out", output,
            "--no-config"]
    with log.open("xb") as target:
        status = subprocess.run(args, cwd=work, stdout=target, stderr=subprocess.STDOUT,
                                stdin=subprocess.DEVNULL).returncode
    if status == 3:
        sys.exit(f"SKIP3. Restore prerequisites and inspect {work.name}/{label}.log before retrying.")
    require(status == 0, f"Java exited with {status}. Inspect {work.name}/{label}.log")
    fit_file, adjusted = output / "fit.tsv", output / "adjusted.tsv"
    fit = read_fit(fit_file, info, fixed)
    with csv_path.open(encoding="utf-8", newline="") as source, adjusted.open(encoding="utf-8", newline="") as native:
        counts = compare(source, native, fit, info, fixed)
    return {**fit, **counts, "fit_sha256": digest(fit_file), "adjusted_sha256": digest(adjusted)}


def aggregate(traits, mode):
    values = [r[mode] for r in traits.values()]
    keys = ("rows", "published_significant", "significant", "overlap", "lost", "gained")
    return {**{k: sum(r[k] for r in values) for k in keys},
            "max_abs": {k: max(r["max_abs"][k] for r in values) for k in ("beta_INF", "se_INF", "P_INF")},
            "max_p_relative": max(r["max_p_relative"] for r in values)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", metavar="DIR", type=Path, help="Output from study.py")
    parser.add_argument("jar", metavar="JAR", type=Path)
    parser.add_argument("out", metavar="OUT", type=Path, help="New or empty comparison directory")
    args = parser.parse_args()
    if not os.environ.get("JAVA_HOME"):
        sys.exit("SKIP3. Set JAVA_HOME to the JDK installation directory.")
    java = Path(os.environ["JAVA_HOME"]).resolve() / "bin" / ("java.exe" if os.name == "nt" else "java")
    if not java.is_file() or not args.jar.is_file() or not (args.directory / "metadata.json").is_file():
        sys.exit("SKIP3. Supply JAVA_HOME, the executable JAR and study.py outputs.")
    source, jar, out = args.directory.resolve(), args.jar.resolve(), args.out.resolve()
    out.mkdir(parents=True, exist_ok=True)
    require(not any(out.iterdir()), "Choose an empty comparison directory")
    metadata = source / "metadata.json"
    inputs = dict(jar_sha256=digest(jar), metadata_sha256=digest(metadata), source_sha256=ARCHIVE,
                  compare_sha256=digest(Path(__file__)), study_sha256=digest(Path(__file__).with_name("study.py")))
    members = verify_inputs(source)
    traits = {}
    for trait in TRAITS:
        work = out / trait
        work.mkdir()
        info = members[trait]
        path = source / info["name"]
        entry = dict(input_sha256=info["sha256"])
        for mode in ("fixed", "fresh"):
            entry[mode] = run(java, jar, work, path, info, mode == "fixed")
            print(trait, mode, entry[mode]["significant"], "significant,", entry[mode]["overlap"],
                  "shared with published results", flush=True)
        require(digest(path) == entry["input_sha256"], "Source CSV changed during comparison")
        traits[trait] = entry
    require(digest(metadata) == inputs["metadata_sha256"] and digest(jar) == inputs["jar_sha256"],
            "JAR or metadata changed during comparison")
    summary = dict(status="PASS", inputs=inputs, rows=ROWS * len(TRAITS), threshold=THRESHOLD,
                   seed=SEED, strict_less_than=True, fixed=aggregate(traits, "fixed"),
                   fresh=aggregate(traits, "fresh"), traits=traits,
                   tolerances=dict(abs=ABS_TOL, rel=REL_TOL, p_relative=P_REL_TOL),
                   scope="Fixed runs replay parameters inferred from published columns. Fresh fits "
                         "are independent estimates. Counts measure probe and trait pairs.")
    with (out / "summary.json").open("x", encoding="utf-8", newline="\n") as target:
        json.dump(summary, target, indent=2, allow_nan=False)
        target.write("\n")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, TypeError, KeyError, ArithmeticError, csv.Error) as error:
        sys.exit(f"FAIL2. {error}. Inspect the CSVs, hashes and run logs. Retry in a new folder.")
