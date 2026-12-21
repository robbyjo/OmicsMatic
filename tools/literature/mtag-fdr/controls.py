"""Compare native MTAG maxFDR with the project's saved MTAG 1.0.8 executions.

Python 3.11+, standard library only. No upstream environment or network needed.
All examples use software controls, not the participants of the catalog papers.
"""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess
import zipfile


ARCHIVE_SHA256 = "829d08b835301454b2822ce6572b5573ec847b036da237094c396963848a0731"
SOURCE_SHA256 = "42ed6fd6bb207681d7d6634c7f3d5a98d63e259a87733650959c8f28df5fe1dc"
PREFIX = "build/literature-review/mtag-runtime/"
# Archive path, number of simplex intervals, feasible points, SNP count.
CASES = {
    "default": ("workflow-options-2/default-ten-interval-fdr", 10, 4093, 1000),
    "parallel": ("workflow-options-2/fdr-two-cores", 2, 8, 1000),
    "ldsc": ("dispatch-validation-2/root-full-ldsc-maxfdr", 2, 8, 20000),
}
TOLERANCE = 2e-11


def require(valid, context):
    if not valid:
        raise ValueError(f"MTAG reference mismatch: {context}")


def sha256(path):
    with path.open("rb") as source:
        return hashlib.file_digest(source, "sha256").hexdigest()


def table(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8")), delimiter="\t"))


def matrix(raw, rows, cols, name):
    result = [list(map(float, line.split(b"\t"))) for line in raw.splitlines()]
    require(len(result) == rows and all(len(row) == cols for row in result), (name, "dimensions"))
    require(all(math.isfinite(x) for row in result for x in row), (name, "nonfinite"))
    return result


def write_inputs(read, folder, variants):
    for name in ("omega", "sigma"):
        (folder / f"{name}.txt").write_bytes(read(f"original/mtag_{name}_hat.txt"))
    records = table(read("captured/effective-inputs.tsv"))
    require(len(records) == len({r["SNP"] for r in records}) == variants, "input keys")
    # Use the exact values captured after upstream parsing, QC and harmonization.
    with (folder / "input.tsv").open("x", encoding="utf-8", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(["variant", "Z1", "N1", "Z2", "N2", "Z3", "N3"])
        for record in records:
            writer.writerow([record["SNP"]] + [
                repr(float.fromhex(record[f"{key}{j}_hex"])) for j in range(3) for key in ("Z", "N")
            ])
    return records


def compare_grid(read, result, points):
    original = matrix(read("original/mtag_prob_grid.txt"), points, 8, "reference grid")
    actual = matrix((result / "prob_grid.txt").read_bytes(), points, 8, "Java grid")
    require(actual == original, "probability values or grid order")
    expected = matrix(read("original/mtag_fdr_mat.txt"), points, 3, "reference FDR")
    observed = matrix((result / "fdr_mat.txt").read_bytes(), points, 3, "Java FDR")
    require(all(0 <= v <= 1 for row in observed for v in row), "FDR range")
    peak, i, j = max((abs(a - b), i, j)
                     for i, (left, right) in enumerate(zip(expected, observed))
                     for j, (a, b) in enumerate(zip(left, right)))
    require(peak < TOLERANCE, ("FDR", i, j + 1, expected[i][j], observed[i][j]))
    return expected, observed, peak


def summaries(read, result, records, expected, observed):
    log = read("original/mtag.log").decode("utf-8")
    lines = log.split("GWAS equiv. (max) N")[1].splitlines()[1:4]
    maxima = re.findall(r"Max FDR of Trait (\d+): (\S+) at probs = \[([^\]]+)\]", log)
    indices, = re.findall(r"grid point indices for max FDR for each trait: \[([^\]]+)\]", log)
    indices = list(map(int, indices.split()))
    actual = table((result / "summary.tsv").read_bytes())
    require(len(actual) == len(lines) == len(maxima) == len(indices) == 3, "trait count")
    sigma = matrix(read("original/mtag_sigma_hat.txt"), 3, 3, "sigma")
    grid = matrix(read("original/mtag_prob_grid.txt"), len(expected), 8, "grid")
    fitted_rows = table((result/"effects.tsv").read_bytes())
    require(len(fitted_rows) == 3*len(records), "expected all fitted trait results")
    effect_errors = dict(beta=0.0, se=0.0, z=0.0, p=0.0)
    checks = []
    for j, row in enumerate(actual):
        trait = j + 1
        label, _, variants, n_max, n_mean, gwas_log, mtag_log, equiv = lines[j].split()
        require(int(label) == int(row["trait"]) == trait, ("trait order", trait))
        for name, number in [("variants", variants), ("n_max", n_max),
                             ("n_mean", n_mean), ("equivalent_n", equiv)]:
            require(int(row[name]) == int(number), (trait, name, row[name], number))

        # The source log rounds chi-square means to three decimals. Also check
        # full precision from original per-variant output, independently of Java.
        fitted = table(read(f"original/mtag_trait_{trait}.txt"))
        require(len(fitted) == len(records) == int(variants), (trait, "SNP count"))
        require(all(a["SNP"] == b["SNP"] and float(a["Z"]) == float.fromhex(b[f"Z{j}_hex"])
                    and float(a["N"]) == float.fromhex(b[f"N{j}_hex"])
                    for a, b in zip(fitted, records)), (trait, "variant, Z or N"))
        for original, java in zip(fitted, fitted_rows[j::3]):
            require(java["variant"] == original["SNP"] and int(java["trait"]) == trait
                    and float(java["N"]) == float(original["N"]), ("effects keys", trait))
            freq = float(original["FRQ"])
            # The archived allele-scale effect and SE must be standardized for this comparison.
            scale = math.sqrt(2*freq*(1-freq))
            for key, column, factor in (("beta","mtag_beta",scale), ("se","mtag_se",scale),
                                        ("z","mtag_z",1), ("p","mtag_pval",1)):
                ref = float(original[column])*factor
                val = float(java[key])
                delta = abs(ref-val)
                require(delta < TOLERANCE and (key != "p" or (val == 0) == (ref == 0)),
                        (trait, java["variant"], key, ref, val))
                effect_errors[key] = max(effect_errors[key], delta)
        gwas = math.fsum(float(r["Z"])**2 for r in fitted) / len(fitted) / sigma[j][j]
        mtag = math.fsum(float(r["mtag_z"])**2 for r in fitted) / len(fitted)
        errors = {}
        for key, printed, precise in [("gwas_mean_chi2", gwas_log, gwas),
                                      ("mtag_mean_chi2", mtag_log, mtag)]:
            x = float(row[key])
            errors[key] = abs(x - precise)
            require(abs(x - float(printed)) <= 0.0005 and errors[key] < TOLERANCE,
                    (trait, key, x, printed, precise))

        # NumPy argmax returns the first occurrence even in a tie.
        best = max(range(len(expected)), key=lambda i: expected[i][j])
        found = max(range(len(observed)), key=lambda i: observed[i][j])
        require(best == indices[j] == int(row["grid_index"]) == found, (trait, "grid index"))
        maximum = expected[best][j]
        t, logged, priors = maxima[j]
        require(int(t) == trait and list(map(float, priors.split())) == grid[best], (trait, "priors"))
        require(abs(float(logged) - maximum) < 5e-13, (trait, "log maximum"))
        require(float(row["max_fdr"]) == observed[found][j], (trait, "reported maximum"))
        checks.append(dict(trait=trait, grid_index=best, max_fdr=maximum,
                           equivalent_n=int(equiv), absolute_chi2_errors=errors))
    return checks, effect_errors


def compare(jar: Path, java: str, root: Path, archive: Path) -> dict:
    """Replay three unrestricted saved grids, leaving example files in root/default."""
    require(root.is_dir() and not any(root.iterdir()), "use an existing empty directory")
    require(sha256(archive) == ARCHIVE_SHA256, "verify controls.zip")
    report = dict(archive_sha256=ARCHIVE_SHA256, source_sha256=SOURCE_SHA256,
                  jar_sha256=sha256(jar), cases={}, tolerance=TOLERANCE,
                  skipped={"fdr-spike-slab": "The original run used --fit_ss."})
    with zipfile.ZipFile(archive) as bundle:
        files = json.loads(bundle.read("logical-files.json"))["files"]

        def load(name):
            obj = files[name]
            data = bundle.read("objects/" + obj["sha256"])
            require(hashlib.sha256(data).hexdigest() == obj["sha256"] and len(data) == obj["bytes"], name)
            return data

        require(hashlib.sha256(load("upstream/source/mtag.py")).hexdigest() == SOURCE_SHA256,
                "verify upstream source")
        for name, (case, intervals, points, variants) in CASES.items():
            folder = root / name
            folder.mkdir()

            def read(file, prefix=PREFIX + case + "/analysis/"):
                return load(prefix + file)

            opts = json.loads(read("original-options.json"))
            require("--std_betas" not in opts and "--fdr" in opts and "--fit_ss" not in opts
                    and int(opts[opts.index("--intervals") + 1]) == intervals
                    and float(opts[opts.index("--p_sig") + 1]) == 5e-8, (case, "source options"))
            records = write_inputs(read, folder, variants)
            cmd = [java, "-jar", jar.resolve(), "mtag-tools", "maxfdr",
                   "--omega", "omega.txt", "--sigma", "sigma.txt", "--input", "input.tsv",
                   "--intervals", str(intervals), "--effects", "true", "--out", "result"]
            if name == "parallel":
                cmd.extend(["--p-sig", "5e-8"])
            proc = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=600)
            require(proc.returncode == 0, (case, proc.returncode, (proc.stdout + proc.stderr)[-1000:]))
            result = folder / "result"
            expected, observed, error = compare_grid(read, result, points)
            traits, errors = summaries(read, result, records, expected, observed)
            report["cases"][name] = dict(
                source=case, intervals=intervals, variants=variants, grid_rows=points,
                probability_values=points*8, fdr_values=points*3, max_abs_fdr_error=error,
                traits=traits, effect_rows=3*variants, effect_errors=errors,
                inputs={p: sha256(folder / p) for p in ("input.tsv", "omega.txt", "sigma.txt")},
                products={p: sha256(result / p) for p in ("prob_grid.txt", "fdr_mat.txt", "summary.tsv", "effects.tsv")},
            )
    return report
