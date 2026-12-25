# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a packaged burden-table likelihood CLI with simulated base R controls."""
import argparse
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        header = table.fieldnames or []
        require(header and len(set(header)) == len(header), f"{path.name}: malformed header")
        rows = list(table)
    require(rows and all(None not in r and None not in r.values() for r in rows),
            f"{path.name}: empty or malformed table")
    return rows


def index(rows, keys):
    result = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        require(all(key) and key not in result, f"Empty or duplicate key {key}")
        result[key] = row
    return result


def value(row, column):
    number = float(row[column])
    require(math.isfinite(number), f"Nonfinite {column} in {row}")
    return number


def compare(name, expected, observed, keys, columns, *, supplied=False, simplex=()):
    left = index(expected, keys)
    right = index(observed, keys)
    require(left.keys() == right.keys(), f"{name} key mismatch {left.keys() ^ right.keys()}")
    maximum = dict.fromkeys(columns, 0.0)
    for key, ref in left.items():
        row = right[key]
        for col in columns:
            a, b = value(ref, col), value(row, col)
            if col in simplex or col in ("alpha", "posterior", "p"):
                require(0 <= b <= 1, f"{name} {key}: invalid probability {col}={b}")
            if col in ("eta", "eta1", "eta2"):
                require(.05 <= b <= 50, f"{name} {key}: rate outside the fitted range")
            if col in ("logLik", "nullLogLik", "statistic"):
                limit = 2e-9 if supplied else 2e-6
            elif col == "p":
                limit = 1e-12 + 5e-6*abs(a)
            else:
                limit = (2e-9 if supplied else 3e-6)*max(1, abs(a))
            delta = abs(a-b)
            require(delta <= limit, f"{name} {key} {col}: R {a}, Java {b}, error {delta} > {limit}")
            maximum[col] = max(maximum[col], delta)
        if simplex:
            require(abs(math.fsum(value(row, k) for k in simplex)-1) <= 2e-12,
                    f"{name} {key}: probabilities do not sum to one")
    return dict(rows=len(left), fields=len(columns)*len(left), max_abs=maximum)


def verify_optim(folder, log_likelihoods):
    actual = index(read(folder/"optim.tsv"), ("target",))
    require(set(actual) == {(k,) for k in log_likelihoods}, "Unexpected optimizer targets")
    errors = dict(logLik=0.0, difference=0.0)
    for target, ll in log_likelihoods.items():
        row = actual[(target,)]
        require(value(row, "convergence") == 0, f"R optimizer did not converge for {target}")
        diff = value(row, "difference")
        current = value(row, "logLik")-ll
        require(abs(diff-current) < 1e-9 and abs(diff) < 1e-6,
                f"Optimizer disagreement for {target}: reported {diff}, observed {current}")
        errors["logLik"] = max(errors["logLik"], abs(current))
        errors["difference"] = max(errors["difference"], abs(diff))
    return dict(rows=len(actual), fields=len(actual)*3, max_abs=errors, convergence=0)


def fixed_priors(genes, traits):
    result = []
    for trait in traits:
        terms = []
        for row in genes:
            if row["trait"] == trait:
                x = math.log(.12)+value(row, "logBF")
                y = math.log1p(-.12)
                terms.append(max(x, y)+math.log1p(math.exp(-abs(x-y))))
        result.append(dict(trait=trait, alpha=.12, eta=2.4, logLik=math.fsum(terms)))
    return result


def run(command, cwd, expected=0):
    result = subprocess.run(command, cwd=cwd, capture_output=True, text=True, errors="replace")
    require(result.returncode == expected,
            f"Expected exit {expected}, observed {result.returncode}\n{result.stdout[-900:]}\n{result.stderr[-1200:]}")


def check_mode(root, reference, common, rscript, mode):
    folder = root/mode
    supplied = mode == "supplied"
    joint = mode in ("full", "marginal", "fixed")
    extra = ["--alpha", "0.12", "--eta", "2.4"] if supplied else ["--rscript", rscript]
    run([*common, "--input", reference/"counts.tsv", "--out", folder,
         "--mode", "single" if supplied else mode, *extra], root)
    status = json.loads((folder/"analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == 0, f"Unexpected completion status {status}")
    ref_genes = [r for r in read(reference/"genes.tsv") if r["fit"] == ("fixed" if supplied else "mle")]
    ref_singles = read(reference/"single.tsv")
    traits = [s["trait"] for s in ref_singles]
    require(len(ref_genes) == 200 and traits == ["A", "B"], "Incomplete reference controls")
    if supplied:
        ref_singles = fixed_priors(ref_genes, traits)
    singles = read(folder/"single.tsv")
    genes = read(folder/"genes.tsv")
    outcome = dict(
        single=compare("single", ref_singles, singles, ("trait",), ("alpha", "eta", "logLik"),
                       supplied=supplied),
        genes=compare("genes", ref_genes, genes, ("trait", "gene"),
                      ("alpha", "eta", "logBF", "posterior", "Ebeta", "ERR", "lambda", "percentFRR"), supplied=supplied))
    ordered = index(singles, ("trait",))
    targets = {f"single{i}": value(ordered[(t,)], "logLik") for i, t in enumerate(traits, 1)}
    if joint:
        ref_models = [r for r in read(reference/"joint.tsv") if r["fit"] == mode]
        ref_posts = [r for r in read(reference/"posteriors.tsv") if r["fit"] == mode]
        require(len(ref_models) == 1 and len(ref_posts) == 100, f"Incomplete {mode} controls")
        fits = read(folder/"joint.tsv")
        posts = read(folder/"posteriors.tsv")
        masses = ("pi00", "pi10", "pi01", "pi11")
        probabilities = ("p00", "p10", "p01", "p11")
        outcome["joint"] = compare("joint", ref_models, fits, ("fit",),
                                   ("eta1", "eta2", *masses, "logLik", "nullLogLik", "statistic", "p"),
                                   simplex=masses)
        outcome["posteriors"] = compare("posteriors", ref_posts, posts, ("fit", "gene"),
                                         probabilities, simplex=probabilities)
        fit = fits[0]
        null = math.fsum(targets.values())
        targets["joint"] = value(fit, "logLik")
        require(abs(null-value(fit, "nullLogLik")) < 1e-9, "Joint null differs from separate fits")
        require(abs(max(0, 2*(targets["joint"]-null))-value(fit, "statistic")) < 1e-9,
                "Inconsistent likelihood ratio")
        if mode != "full":
            for i, (trait, mass) in enumerate(zip(traits, ("pi10", "pi01")), 1):
                single = ordered[(trait,)]
                require(abs(value(fit, mass)+value(fit, "pi11")-value(single, "alpha")) < 1e-10,
                        f"Marginal prevalence changed for {trait}")
                if mode == "fixed":
                    require(abs(value(fit, f"eta{i}")-value(single, "eta")) < 1e-10,
                            f"Fixed rate changed for {trait}")
    else:
        require(not any((folder/name).exists() for name in ("joint.tsv", "posteriors.tsv")),
                f"Unexpected joint output for {mode}")
    if supplied:
        require(not (folder/"optim.tsv").exists(), "Unexpected optimizer for supplied parameters")
    else:
        outcome["optim"] = verify_optim(folder, targets)
    return outcome


def check_failures(root, reference, common):
    rows = read(reference/"counts.tsv")
    rows[0]["c0"] = str(int(rows[0]["n0"])+1)
    malformed = root/"malformed.tsv"
    with malformed.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    failures = {}
    for tag, source, extra, expected in (
        ("missing_runtime", reference/"counts.tsv", ["--rscript", root/"absent-Rscript"], 3),
        ("bad_counts", malformed, [], 2),
    ):
        folder = root/tag
        run([*common, "--input", source, "--mode", "single", "--out", folder, *extra], root, expected)
        status = json.loads((folder/"analysis-status.json").read_text(encoding="utf-8"))
        code = "SKIP3" if expected == 3 else "FAIL2"
        require(status["exit_code"] == expected and code in (folder/"WARNINGS.md").read_text(encoding="utf-8"),
                f"Missing {code} diagnostic")
        require(not list(folder.rglob("*.tsv")), f"{tag} published partial model results")
        failures[tag] = expected
    return failures



def public_panels(root, common, refs):
    """Score selected rows only. The published model also adjusted for CNV frequency."""
    from hashlib import sha256
    from openpyxl import load_workbook
    from pypdf import PdfReader
    from study import PINS

    pins = {}
    for name in ("mmc1.pdf", "mmc2.xlsx"):
        path = refs/name
        pins[name] = sha256(path.read_bytes()).hexdigest()
        require((path.stat().st_size, pins[name]) == PINS[name][:2], f"Restore original {name}")
    book = load_workbook(refs/"mmc2.xlsx", read_only=True, data_only=True)
    text = " ".join(PdfReader(refs/"mmc1.pdf").pages[17].extract_text().split())
    require("Table S15" in text and "MSH6 1.000 2.94 19.01 1.1070 14.666" in text,
            "Check the endometrial results in Table S15")
    endo = {"MSH6": [1., 2.94, 19.01, 1.1070, 14.666]}
    ovary = {}
    for row in book["ST 16. FRR Ovarian cancer"].iter_rows(min_row=5, values_only=True):
        if row[0] is None:
            continue
        require(row[0] not in ovary and all(math.isfinite(v) for v in row[1:6]), "Check Table S16")
        ovary[row[0]] = list(row[1:6])
    identity = max(abs(100*math.log2(v[3])-v[4]) for v in ovary.values())
    require(len(ovary) == 133 and identity < 1e-11, "Check S16 percent FRR convention")
    panels = dict(pins=pins, percent_identity_max=identity, percent_identity_rows=len(ovary))
    for trait, sheet, alpha, eta, reference, expected, shared in (
        ("Ovarian", "ST 3. Ovarian Cancer", .037, 2.4, ovary, 115, 61),
        ("Endometrial", "ST 2. Endometrial Cancer", .0014, 1.3, endo, 80, 1)
    ):
        source, folder = root/(trait+".tsv"), root/trait
        with source.open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t")
            writer.writerow("trait gene stratum n0 n1 n2 n3 c0 c1 c2 c3".split())
            for row in book[sheet].iter_rows(min_row=5, values_only=True):
                key, u0, c0, u2, c2 = row[:5]
                require(key and all(type(v) is int and v >= 0 for v in row[1:5]), "Check carrier columns")
                writer.writerow([trait, key, "F", u0+c0, 0, u2+c2, 0, c0, 0, c2, 0])
        run([*common, "--input", source, "--out", folder, "--alpha", str(alpha), "--eta", str(eta)], root)
        scored = {k[0]: v for k, v in index(read(folder/"genes.tsv"), ("gene",)).items()}
        keys = sorted(set(scored).intersection(reference))
        require(len(scored) == expected and len(keys) == shared, "Check exact gene keys and study sheet")
        names = ["posterior", "Ebeta", "ERR", "lambda", "percentFRR"]
        rows = [dict(gene=k, published=reference[k], calculated=[value(scored[k], c) for c in names])
                for k in keys]
        thresholds = {}
        for cutoff in (.5, .9):
            left = sorted(k for k in reference if reference[k][0] > cutoff)
            right = sorted(k for k in scored if value(scored[k], "posterior") > cutoff)
            thresholds[str(cutoff)] = dict(published=left, calculated=right)
        panels[trait] = dict(alpha=alpha, eta=eta, scored=len(scored), published=len(reference),
                             matched=len(keys), columns=names, comparisons=rows, thresholds=thresholds)
    book.close()
    return panels


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--refs", type=Path, help="Directory with original mmc1.pdf and mmc2.xlsx")
    args = parser.parse_args()
    java = shutil.which(args.java)
    rscript = shutil.which(args.rscript)
    require(java and rscript, "Resolve --java and --rscript to installed executables before validation")
    root = args.out.resolve()
    root.mkdir()
    reference = root/"reference"
    run([rscript, "--vanilla", Path(__file__).resolve().with_name("reference.R"), reference], root)
    count_rows = read(reference/"counts.tsv")
    require(len(index(count_rows, ("trait", "gene", "stratum"))) == 400, "Incomplete simulated counts")
    common = [java, "-jar", args.jar.resolve(strict=True), "burden-table", "likelihood",
              "--no-config", "--no-log"]
    results = dict(counts=len(count_rows), models={})
    for mode in ("supplied", "single", "full", "marginal", "fixed"):
        print(f"Checking {mode}", flush=True)
        results["models"][mode] = check_mode(root, reference, common, rscript, mode)
    results["failures"] = check_failures(root, reference, common)
    if args.refs:
        results["public"] = public_panels(root, common, args.refs.resolve(strict=True))
    (root/"checks.json").write_text(json.dumps(results, indent=2, allow_nan=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    main()
