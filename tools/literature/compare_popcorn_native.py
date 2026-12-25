"""Compare native Popcorn scores with the repository-pinned unmodified compute.py files.

Run from the project checkout with Python 3.11 and the documented Popcorn packages.
Supply --sources DIR containing <profile>/compute.py for each profile, --panels DIR
containing the authors' 20a29e8c test files, --out NEW, and optionally --jar JAR.
Without --jar, produce reference tables. With --jar, check the saved references.
"""
import argparse
import contextlib
import hashlib
import importlib.metadata
import importlib.util
import json
from pathlib import Path
import subprocess
from types import SimpleNamespace

import numpy as np
import pandas as pd


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def synthetic(directory):
    rng = np.random.default_rng(774201)
    prefixes = []
    for k, n in enumerate((101, 137)):
        base = directory / ("panel" + str(k))
        prefixes.append(str(base))
        calls = rng.binomial(2, rng.uniform(.09, .91, (1301, 1)), (1301, n))
        calls[rng.random(calls.shape) < .056] = -1
        pairs = ["AC", "TG", "CA", "GT"] if k else ["AC"] * 4
        with base.with_suffix(".bed").open("wb") as bed, base.with_suffix(".bim").open("w") as bim, \
                base.with_suffix(".h2weight").open("w") as weights:
            bed.write(bytes([108, 27, 1]))
            for i, row in enumerate(calls):
                alleles = "AT" if i % 31 == 0 else pairs[i % 4]
                ident = f"rs{i}" if i % 29 else f"private{k}_{i}"
                bim.write(f"1\t{ident}\t0\t{100+i*500}\t{alleles[0]}\t{alleles[1]}\n")
                weight = "NA" if i % (17 + k) == 0 else str(.25 + (i + k) % 8)
                weights.write(f"{ident}\t{weight}\n")
                codes = np.array([0, 2, 3, 1], dtype=np.uint8)[row]
                padded = np.pad(codes, (0, (-n) % 4)).reshape(-1, 4)
                bed.write((padded @ np.array([1, 4, 16, 64], dtype=np.uint8)).tobytes())
        base.with_suffix(".fam").write_text("".join(f"f s{i} 0 0 0 -9\n" for i in range(n)))
    extract = directory / "keep.txt"
    extract.write_text("".join(f"rs{i}\n" for i in range(0, 1301, 2)))
    return prefixes, str(extract)


def original(args):
    args.out.mkdir()
    profiles = json.loads(Path("src/main/resources/org/jlinalg/omics/popcorn/profiles.json").read_text())["profiles"]
    synth, extract = synthetic(args.out)
    cases = {}
    for number, (profile, info) in enumerate(profiles.items()):
        for name, version in info["packages"].items():
            assert importlib.metadata.version(name) == version
        source = args.sources / profile / "compute.py"
        assert digest(source) == info["source_files"]["popcorn/compute.py"]["sha256"]
        spec = importlib.util.spec_from_file_location("compute", source)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        requests = {
            "impact": {},
            "effect": dict(correlation="genetic-effect", window_type="SNP", window_size=7),
            "weights": dict(h2weight=True, window_size=2, use_bias=True),
            "range": dict(extract=extract, from_bp=1100, to_bp=400450, window_size=3, h2weight=True),
            "authors-raw": dict(use_bias=True, window_size=1000,
                                correlation="genetic-impact" if number else "genetic-effect"),
            "authors-adjusted": dict(window_size=1000, correlation="genetic-impact" if number else "genetic-effect"),
        }
        for key, overrides in requests.items():
            name = profile + "-" + key
            refs = [str(args.panels / (pop + "_ref")) for pop in ("EUR", "EAS")] if key.startswith("authors") else synth
            request = dict(schema_version=1, profile=profile, preparation="Popcorn software control " + key,
                           references=refs, extract=None, correlation="genetic-impact", maf=.05 if key.startswith("authors") else .01,
                           window_type="KBP", window_size=5, store_snps=10000, use_bias=False, h2weight=False,
                           from_bp=None, to_bp=None)
            request.update(overrides)
            opts = SimpleNamespace(**request, bfile1=refs[0], bfile2=refs[1], SNPs_to_read=1000, no_align=False,
                                   SNPs_to_store=request["store_snps"], gen_effect=request["correlation"] == "genetic-effect",
                                   out=str(args.out / (name + ".tsv")))
            with (args.out / (name + ".log")).open("w") as log, contextlib.redirect_stdout(log):
                model = module.covariance_scores_2_pop(opts)
                model.write(opts)
            (args.out / (name + ".json")).write_text(json.dumps(request))
            cases[name] = digest(Path(opts.out))
            print(name, model.M, flush=True)
    (args.out / "references.json").write_text(json.dumps(cases, indent=2))


def compare(args):
    cases = json.loads((args.out / "references.json").read_text())
    assert len(cases) == 12
    results = {}
    dest = args.out / digest(args.jar)
    dest.mkdir(exist_ok=True)
    if any(dest.iterdir()):
        raise FileExistsError(dest)
    for name, sha in cases.items():
        ref = args.out / (name + ".tsv")
        assert digest(ref) == sha
        run = dest / name
        cmd = [str(args.java), "-jar", str(args.jar), "popcorn-tools", "--engine", "native"]
        for flags in (["--request", str(args.out / (name + ".json")), "--out", str(run)],
                      ["--verify", str(run), "--scratch", str(dest / (name + "-replay"))]):
            subprocess.run(cmd + flags, check=True, stdout=subprocess.PIPE)
        x = pd.read_table(ref, header=None, float_precision="round_trip")
        y = pd.read_table(run / "scores.tsv", header=None, float_precision="round_trip")
        sensitivity = pd.read_table(run / "SENSITIVITY.tsv", float_precision="round_trip")
        audit = json.loads((run / "AUDIT.json").read_text())
        assert x.shape == y.shape == (audit["retained"], 10)
        assert x.iloc[:, :5].equals(y.iloc[:, :5]) and x[2].equals(sensitivity.id)
        assert int(sensitivity.zero_pairs.sum()) == 2 * audit["exact_zero_products"]
        diff = np.abs(x.iloc[:, 5:].values - y.iloc[:, 5:].values)
        tol = 1e-9
        assert np.all(np.isfinite(diff)) and np.max(diff[:, :4]) < tol
        bounds = sensitivity.max_abs_cross_change_from_zero_signs.values
        assert np.all(np.isfinite(bounds)) and np.all(bounds >= 0)
        assert np.all(bounds[sensitivity.zero_pairs.values == 0] == 0)
        assert np.all(diff[:, 4] <= bounds + tol)
        # Keep discrepancies visible. A bounded difference is not numerical agreement.
        if name.endswith("authors-raw"):
            assert not bounds.any() and diff.max() < tol
        results[name] = dict(rows=len(x), pairs=audit["pairs"], zero_pairs=audit["exact_zero_products"],
                             rows_with_nonzero_bound=int(np.count_nonzero(bounds)),
                             max_abs_by_column=diff.max(axis=0).tolist(),
                             max_abs_cross_outside_ties=float(diff[bounds == 0, 4].max(initial=0)),
                             cross_differences_above_tolerance=int((diff[:, 4] > tol).sum()),
                             native_sha256=digest(run / "scores.tsv"), original_sha256=sha)
        print(name, results[name]["cross_differences_above_tolerance"], flush=True)
    (dest / "results.json").write_text(json.dumps(results, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ["sources", "panels", "out", "jar", "java"]:
        parser.add_argument("--" + option, type=Path, required=option == "out")
    args = parser.parse_args()
    args.out = args.out.resolve()
    if args.jar:
        args.java = args.java or "java"
        compare(args)
    else:
        args.panels = args.panels.resolve()
        original(args)
