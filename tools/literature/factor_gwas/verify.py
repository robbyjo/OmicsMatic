# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline checks against stats::factanal on reproducible, heterogeneous covariance matrices."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys


HERE = Path(__file__).resolve().parent
REF = HERE / "reference.R"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def run(argv, expected=0):
    result = subprocess.run(argv, capture_output=True, timeout=300)
    require(result.returncode == expected,
            f"{argv[0]} exit {result.returncode}, expected {expected}. "
            f"{result.stderr[-700:]!r} {result.stdout[-300:]!r}")
    return result


def reference(rscript, input_path, factors, rotation, observations, lower, dest):
    """Use a new output directory, an iterable of factor counts and None for unknown N."""
    result = run([rscript, "--vanilla", REF, input_path, ",".join(map(str, factors)),
                  rotation, str(observations) if observations is not None else "NA", str(lower), dest])
    return result.stdout.decode(errors="replace").strip()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        result = list(reader)
        require(result and len(set(reader.fieldnames)) == len(reader.fieldnames)
                and all(None not in r and None not in r.values() for r in result), f"Invalid {path}")
        return result


def matrix(records, columns):
    return [[float(r[k]) for k in columns] for r in records]


def signed_order(a, b):
    """Align columns by their nearest signed reference, requiring a bijection."""
    ref = list(zip(*b))
    answer = []
    for col in zip(*a):
        _, index, sign = min((sum((v - s*w)**2 for v, w in zip(col, other)), j, s)
                             for j, other in enumerate(ref) for s in (1, -1))
        answer.append((index, sign))
    require(len({j for j, _ in answer}) == len(ref), "No unique column alignment. Check factor identification")
    return answer


def implied(load, phi, unique):
    structure = [[sum(x*y for x, y in zip(row, col)) for col in zip(*phi)] for row in load]
    return [[sum(x*y for x, y in zip(row, other)) + (unique[i] if i == j else 0)
             for j, other in enumerate(load)] for i, row in enumerate(structure)]


def compare(java_dir, ref_dir):
    """Compare all requested fits, allowing factor signs and permutations only."""
    actual, expected = Path(java_dir), Path(ref_dir)
    peak, counts, alignments = {}, {}, {}

    def check(field, a, b, tol, rel=0.0):
        a, b = float(a), float(b)
        diff = abs(a - b)
        require(math.isfinite(a) and math.isfinite(b) and diff <= tol + rel * abs(b),
                f"{actual.name} {field}: Java={a:.12g}, R={b:.12g}, error={diff:.6g}")
        peak[field] = max(peak.get(field, 0), diff)
        counts[field] = counts.get(field, 0) + 1

    def tables(name, key):
        x, y = rows(actual/name), rows(expected/name)
        require([v[key] for v in x] == [v[key] for v in y], f"Different {key} order in {name}")
        return x, y

    kmo, base = tables("kmo.tsv", "trait")
    require(kmo[0]["trait"] == "overall", "Expected overall KMO in the first row")
    for a, b in zip(kmo, base):
        check("msa", a["msa"], b["msa"], 2e-8)
    models, refs = tables("models.tsv", "factors")
    for model, ref in zip(models, refs):
        k = int(ref["factors"])
        require(int(model["df"]) == int(ref["df"]), "Degrees of freedom disagree")
        check("objective", model["objective"], ref["objective"], 1e-7, 1e-8)
        for col, tol, rel in [("statistic", 3e-5, 1e-7), ("p", 1e-300, 5e-5)]:
            if ref[col] == "NA":
                require(model[col] == "NA", f"Expected unavailable {col}")
            else:
                check(col, model[col], ref[col], tol, rel)
        folder = Path(f"factor-{k}")
        names = [f"Factor{i+1}" for i in range(k)]
        x, y = tables(folder/"loadings.tsv", "trait")
        require([r["trait"] for r in x] == [r["trait"] for r in kmo[1:]], "Trait order differs from KMO")
        p = len(x)
        a, b = matrix(x, names), matrix(y, names)
        order = signed_order(a, b)
        alignments[str(k)] = [s*(j+1) for j, s in order]
        for left, right in zip(x, y):
            for key in ("uniqueness", "communality"):
                check(key, left[key], right[key], 1e-4)
        for left, right in zip(a, b):
            for i, (j, sign) in enumerate(order):
                check("pattern", left[i], right[j] * sign, 2e-4)
        u, v = tables(folder/"phi.tsv", "factor")
        require([r["factor"] for r in u] == names, "Phi rows differ from loadings columns")
        pa, pb = matrix(u, names), matrix(v, names)
        for i, (h, sign) in enumerate(order):
            for j, (g, other) in enumerate(order):
                check("phi", pa[i][j], pb[h][g] * sign * other, 2e-4)
        left = implied(a, pa, [float(r["uniqueness"]) for r in x])
        right = implied(b, pb, [float(r["uniqueness"]) for r in y])
        for urow, vrow in zip(left, right):
            for observed, reference_value in zip(urow, vrow):
                check("implied_correlation", observed, reference_value, 1e-4)
        var, base_var = tables(folder/"variance.tsv", "factor")
        require([r["factor"] for r in var] == names, "Variance rows differ from loadings columns")
        cumulative = 0.0
        for i, (j, _) in enumerate(order):
            ss = float(base_var[j]["ss"])
            cumulative += ss / p
            check("ss", var[i]["ss"], ss, 4e-4)
            check("proportion", var[i]["proportion"], ss / p, 4e-4 / p)
            check("cumulative", var[i]["cumulative"], cumulative, 2e-4)
    return dict(models=len(models), traits=len(kmo)-1, signed_r_columns=alignments, comparisons=counts,
                numeric_checks=sum(counts.values()), max_errors=peak)


def covariance(seed, traits, groups, boundary=False):
    rng = random.Random(seed)
    pattern = []
    for i in range(traits):
        row = [rng.uniform(-0.09, 0.23) for _ in range(groups)]
        row[i % groups] = (0.80 - 0.075 * (i % groups) + rng.uniform(-0.08, 0.08)) * (-1 if i == 4 else 1)
        pattern.append(row)
    if boundary:
        pattern[0] = [0.97] + [0.0] * (groups - 1)
    # Small positive definite residual component avoids artificially exact fits.
    noise = [[rng.uniform(-0.05, 0.05) for _ in range(4)] for _ in range(traits)]
    features = [row + err for row, err in zip(pattern, noise)]
    return [[1.0 if i == j else sum(x*y for x, y in zip(row, other))
             for j, other in enumerate(features)] for i, row in enumerate(features)]


def write_matrix(path, cv):
    labels = [f"trait_{j+1}" for j in range(len(cv))]
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["trait", *labels])
        for label, values in zip(labels, cv):
            writer.writerow([label, *values])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "rscript", "work"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    java, jar, rscript, work = (f.resolve() for f in (args.java, args.jar, args.rscript, args.work))
    for f in (java, jar, rscript, REF):
        if not f.is_file():
            raise FileNotFoundError(2, "Missing prerequisite", str(f))
    work.mkdir(parents=True)
    command = [java, "-jar", jar, "r-stats", "factor"]
    report = dict(jar_sha256=sha(jar), verifier_sha256=sha(__file__), reference_sha256=sha(REF),
                  cases={}, negative={}, max_errors={}, numeric_checks=0, models=0)
    base = covariance(12733, 12, 3)
    scales = [2.0 ** (i % 7 - 3) for i in range(len(base))]
    scaled = [[value * scales[i] * scales[j] for j, value in enumerate(row)]
              for i, row in enumerate(base)]
    for label, cv, ks, rotation, obs, lower in [
            ("unrotated", base, [1, 2, 3], "none", 145, 0.005),
            ("varimax", base, [1, 2, 3], "varimax", None, 0.005),
            ("promax", base, [1, 2, 3], "promax", 145, 0.005),
            ("scaled", scaled, [1, 2, 3], "promax", 145, 0.005),
            ("bound", covariance(526, 8, 2, True), [2], "varimax", 95, 0.2)]:
        folder = work/label
        folder.mkdir()
        source, dest, ref = folder/"covariance.tsv", folder/"java", folder/"r"
        write_matrix(source, cv)
        report["r_version"] = reference(rscript, source, ks, rotation, obs, lower, ref)
        cmd = [*command, "--input", source, "--factors", ",".join(map(str, ks)),
               "--rotation", rotation, "--out", dest]
        if obs is not None:
            cmd += ["--observations", str(obs)]
        if lower != 0.005:
            cmd += ["--lower", str(lower)]
        run(cmd)
        result = compare(dest, ref)
        result.update(input_sha256=sha(source), rotation=rotation, observations=obs, lower=lower)
        if label == "bound":
            for path in (ref, dest):
                values = [float(r["uniqueness"]) for r in rows(path/"factor-2/loadings.tsv")]
                require(abs(min(values) - lower) < 1e-8, "Bound case failed to reach lower uniqueness")
        if label == "scaled":
            result["scale_invariance"] = compare(dest, work/"promax/java")
        report["cases"][label] = result
        report["numeric_checks"] += result["numeric_checks"]
        report["models"] += result["models"]
        for key, maximum in result["max_errors"].items():
            report["max_errors"][key] = max(report["max_errors"].get(key, 0), maximum)
    asymmetric = [row[:] for row in base]
    asymmetric[0][1] += 0.1
    write_matrix(work/"asymmetric.tsv", asymmetric)
    for name, code in [("missing", 3), ("asymmetric", 2)]:
        dest = work/name
        run([*command, "--input", work/(name+".tsv"), "--factors", "1", "--rotation", "none",
             "--out", dest], expected=code)
        require(not (dest/"models.tsv").exists(), "Outputs on unavailable or malformed input")
        report["negative"][name] = code
    (work/"comparison.json").write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n",
                                        encoding="utf-8")
    print(report["models"], "models,", report["numeric_checks"], "comparisons against R", report["max_errors"])


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Restore {exc.filename} before repeating the comparison.", file=sys.stderr)
        sys.exit(3)
    except Exception as exc:
        print(f"FAIL2. {exc}. Check the input files and builds, then use a fresh directory.", file=sys.stderr)
        sys.exit(2)
