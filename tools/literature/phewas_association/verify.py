"""Check adjusted PheWAS 0.99.6 association results against the pinned original R functions."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile
import urllib.request

COMMIT = "e6a726dd4c5a5a3365e484254aa9fadfcb24c001"
BASE = "https://raw.githubusercontent.com/PheWAS/PheWAS/" + COMMIT + "/R/"
PINS = {
    "phe_as.R": "a42ae3298807329e33c8b74507993565436c1a7ad75ff1182fcfcf49e6212a4e",
    "phewas.R": "0bea55fe90b87e78393a9e8dc00426cd030c62dc0bc3d8f1777883932f314a87",
}


def reference(root, local, rscript):
    for name, digest in PINS.items():
        if local:
            data = (local / name).read_bytes()
        else:
            with urllib.request.urlopen(BASE + name, timeout=60) as response:
                data = response.read()
        if hashlib.sha256(data).hexdigest() != digest:
            raise ValueError("Wrong source file " + name)
        (root / name).write_bytes(data)
    subprocess.run([rscript, "--vanilla", Path(__file__).resolve().with_name("reference.R")],
                   cwd=root, check=True, stdout=sys.stderr)


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(root, java, jar, mode):
    base = [java, "-jar", jar, "phewas", "associate", "--input", mode + ".tsv",
            "--predictors", "x1,x2", "--coding", mode, "--covariates", "age,sex,pc"]
    args = ["--binary", "disease,other,rare,fixed", "--quantitative", "trait"]
    dest = root / mode
    subprocess.run(base + args + ["--out", dest], cwd=root, check=True, stdout=sys.stderr)
    expected = read(root / (mode + ".expected.tsv"))
    actual = read(dest / "models.tsv")
    accepted = read(dest / "associations.tsv")
    assert len(expected) == len(actual) == 10 and len(accepted) == 6
    assert [s for s in actual if s["p"] != "NA"] == accepted
    assert "Omitted 4" in (dest / "WARNINGS.md").read_text()
    exact = "phenotype snp type n_total n_cases n_controls n_no_snp p.value bonferroni fdr".split()
    errors = dict.fromkeys("beta SE OR p q allele_freq HWE_p".split(), 0.)
    for obs, exp in zip(actual, expected):
        key = (exp["phenotype"], exp["snp"])
        for field in exact:
            assert obs[field] == exp[field], (key, field, obs[field], exp[field])
        assert bool(obs["note"]) == bool(exp["note"])
        for field in errors:
            if exp[field] == "NA":
                assert obs[field] == "NA", (key, field)
                continue
            a, b = float(obs[field]), float(exp[field])
            assert math.isfinite(a) and math.isfinite(b)
            assert math.isclose(a, b, rel_tol=1e-9, abs_tol=0 if field in ("p", "q") else 1e-11), (key, field, a, b)
            errors[field] = max(errors[field], abs(a-b))
        if exp["HWE_p"] != "NA":
            assert abs(float(obs["HWE_upper"]) + float(exp["HWE_p"]) - 1) < 1e-12
        else:
            assert obs["HWE_upper"] == "NA"

    # Confirm that the long-form bridge drops both kinds of nonparticipants
    # and matches the same binary regressions even when the roster order differs.
    panel = read(root / (mode + ".tsv"))
    path = root / (mode + ".deep.tsv")
    with path.open("w", encoding="utf-8", newline="\n") as f:
        f.write("eid\tphecode\tclassification\n")
        for name in ("disease", "other", "rare", "fixed"):
            skipped = 0
            for row in reversed(panel):
                if row[name] == "NA":
                    state = ("below_threshold", "excluded")[skipped % 2]
                    skipped += 1
                else:
                    state = ("control", "case")[int(row[name])]
                f.write(f"{row['eid']}\t{name}\t{state}\n")
    bridge = root / (mode + ".deep")
    subprocess.run(base + ["--deep", path, "--out", bridge], cwd=root, check=True, stdout=sys.stderr)
    reduced = [s for s in actual if s["phenotype"] != "trait"]
    other = read(bridge / "models.tsv")
    assert len(other) == len(reduced) == 8
    for a, b in zip(reduced, other):
        assert all(a[k] == b[k] for k in a if k not in {"q", "bonferroni", "fdr"})
    return dict(people=len(panel), requested=len(actual), fitted=len(accepted), omitted=4,
                nominal=sum(r["p.value"] == "TRUE" for r in actual),
                fdr=sum(r["fdr"] == "TRUE" for r in actual),
                bonferroni=sum(r["bonferroni"] == "TRUE" for r in actual),
                max_absolute_error=errors, matched_deep_models=len(other))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--sources", type=Path, help="Optional directory containing both original R files")
    options = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        directory = Path(tmp)
        reference(directory, options.sources, options.rscript)
        runs = {mode: check(directory, options.java, options.jar.resolve(), mode)
                for mode in ("score", "genotype")}
        print(json.dumps(dict(source=COMMIT, sha256=PINS, comparisons=runs), indent=2))
