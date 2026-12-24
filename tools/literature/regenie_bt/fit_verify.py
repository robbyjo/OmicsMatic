#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check one native Y1 binary fit and model-based associations against five synthetic REGENIE controls."""

import argparse
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
from reference import CASES, FIXTURES, PIN, RELEASES, check_inputs, mask
from verify import FIRTH_LIMIT, SPECIAL, compare, digest, printed, read, require

HERE = Path(__file__).resolve().parent
PANEL = FIXTURES / "example_3chr"
VERSIONS = ("2.2.4", "3.1.1", "3.2.2", "3.2.5", "4.1.3")
CHROMOSOMES = tuple(str(i) for i in range(1, 24))


def controls(root, generator_hash):
    """Check each Linux archive, executable, generator, fixture and output against its manifest."""
    releases = json.loads(RELEASES.read_bytes())
    require(set(releases) == set(VERSIONS), "Review the five pinned Linux releases in releases.json")
    hashes = {}
    for version in VERSIONS:
        folder = root / version
        profile = releases[version]["linux"]
        record = folder / "provenance.json"
        rec = json.loads(record.read_bytes())
        require(rec["version"] == version and rec["script_sha256"] == generator_hash
                and rec["fixtures_sha256"] == PIN and rec["archive_sha256"] == profile["sha256"]
                and rec["executable_sha256"] == profile["executable_sha256"],
                f"{version} provenance mismatch. Regenerate the original Linux controls with reference.py")
        names = ["commands.json", "binary.loco"]
        names.extend(k + ".regenie" for k in CASES if SPECIAL.get(k, version) == version)
        require(rec["outputs"] == {name: digest(folder / name) for name in names},
                f"{version} changed outputs. Restore the complete reference.py control directory")
        hashes[version] = digest(record)
    return hashes


def read_loco(path, roster):
    """Index all 23 chromosomes by FID_IID, including chromosomes absent from the BED."""
    rows = {}
    with path.open(encoding="utf-8") as stream:
        header = stream.readline().split()
        keys = header[1:]
        require(header[:1] == ["FID_IID"] and len(keys) == len(roster) and set(keys) == roster,
                f"{path.name} must include every FID_IID from the example FAM exactly once")
        for line, text in enumerate(stream, 2):
            fields = text.split()
            require(len(fields) == len(header) and fields[0] in CHROMOSOMES and fields[0] not in rows,
                    f"{path.name} line {line} has incorrect width or invalid or repeated chromosome")
            row = {}
            for key, token in zip(keys, fields[1:]):
                value = float(token)
                require(math.isfinite(value), f"{path.name} line {line} nonfinite prediction for {key}")
                row[key] = value
            rows[fields[0]] = row
    require(set(rows) == set(CHROMOSOMES), f"{path.name} must contain chromosomes 1 through 23")
    return rows


def compare_loco(control, roster, actual, output_hash):
    expected = read_loco(control, roster)
    exact = failed = 0
    maximum = 0.0
    worst = None
    for chrom in CHROMOSOMES:
        for key, x in expected[chrom].items():
            y = actual[chrom][key]
            delta = abs(x - y)
            maximum = max(maximum, delta)
            exact += int(delta == 0)
            bound = printed(x)
            if delta > bound:
                failed += 1
                if worst is None or delta > worst[0]:
                    worst = (delta, chrom, key, x, y, bound)
    if worst:
        delta, chrom, key, x, y, bound = worst
        raise ValueError(f"{failed} LOCO mismatches. Largest failing error {delta} exceeds {bound} "
                         f"at chromosome {chrom}, sample {key}, reference {x}, Java {y}")
    return dict(samples=len(roster), chromosomes=len(expected), cells=len(roster) * len(expected),
                exact_values=exact, max_abs_error=maximum, control_sha256=digest(control),
                output_sha256=output_hash)


def invoke(args, dest, method, panel, order, *options):
    command = [args.java, "-jar", args.jar, "regenie-tools", "--method", method,
               "--genotypes", panel, "--phenotype-columns", "Y1", "--genome-build", "b37",
               "--allele-order", order, *options, "--out", dest, "--no-config", "--no-log"]
    proc = subprocess.run(list(map(str, command)), cwd=dest.parent, capture_output=True,
                          text=True, errors="replace", timeout=240)
    warning = dest / "WARNINGS.md"
    if proc.returncode:
        message = (proc.stderr or proc.stdout).strip()[-800:]
        if warning.is_file():
            message += "\n" + warning.read_text(encoding="utf-8", errors="replace")[:1200]
        error = FileNotFoundError if proc.returncode == 3 else ValueError
        raise error(f"{dest.name} Java exit {proc.returncode}. {message}")
    status = dest / "analysis-status.json"
    require(status.is_file() and json.loads(status.read_bytes())["exit_code"] == 0,
            f"{dest.name} missing or unsuccessful Java analysis status")


def associations(args, version, fit, cache):
    folder = args.reference / version
    scores = read(folder / "score.regenie")
    results = {}
    for case, (order, mac, mode, back) in CASES.items():
        if SPECIAL.get(case, version) != version:
            continue
        panel = fit.parent / "masked" if case == "masked" else PANEL
        threshold = {"p126": .999, "rare": .5}.get(case, .05)
        options = ["--model", fit, "--min-mac", str(mac)]
        carriers = mode == "firth-approx" and version == "4.1.3"
        if mode != "none":
            options.extend(["--correction", mode, "--p-threshold", str(threshold), "--firth-se", str(back).lower()])
            if carriers:
                options.extend(["--approx-carriers", "true"])
        # Share only identical Java invocations. Each original release still gets its own comparison.
        key = (panel, order, *options)
        if key not in cache:
            dest = fit.parent / ("test-" + case + ("-carriers" if carriers else ""))
            invoke(args, dest, "bt-java", panel, order, *options)
            output = dest / "results.tsv"
            excluded = dest / "excluded.tsv"
            require(output.is_file() and excluded.is_file() and (dest / "WARNINGS.md").is_file(),
                    f"{case} missing results, exclusions or warnings from bt-java")
            require(len(excluded.read_text(encoding="utf-8").splitlines()) == (11 if case == "masked" else 1),
                    f"{case} unexpected number of excluded variants")
            cache[key] = read(output), digest(output)
        actual, output_hash = cache[key]
        control = folder / (case + ".regenie")
        stats = compare(read(control), actual, scores, case, mode, threshold)
        results[case] = dict(**stats, allele_order=order, min_mac=mac, correction=mode,
                             p_threshold=threshold if mode != "none" else None, firth_se=back,
                             approx_carriers=carriers, control_sha256=digest(control), output_sha256=output_hash)
    return results


def replay(args, root):
    ids = ["_".join(line.split()[:2]) for line in PANEL.with_suffix(".fam").read_text().splitlines()]
    roster = set(ids)
    require(len(ids) == len(roster) == 500, "Expected 500 distinct FID_IID keys in the REGENIE example")
    fit = root / "fit"
    invoke(args, fit, "bt-fit-java", PANEL, "last", "--phenotypes", FIXTURES / "phenotype_bin.txt",
           "--binary-coding", "0/1", "--covariates", FIXTURES / "covariates.txt",
           "--covariate-columns", "V1,V2,V3", "--block-size", "100", "--folds", "5")
    loco = fit / "predictions/p0.loco"
    model = fit / "regenie-model.json"
    require(loco.is_file() and model.is_file(), "Missing predictions/p0.loco or regenie-model.json after bt-fit-java")
    mask(FIXTURES, root)
    masked = root / "masked.bed"
    inputs = {p: digest(p) for p in (loco, model, masked)}
    actual = read_loco(loco, roster)
    cases, cache = {}, {}
    for version in VERSIONS:
        try:
            stats = compare_loco(args.reference / version / "binary.loco", roster, actual, inputs[loco])
            cases[version] = dict(loco=stats, associations=associations(args, version, fit, cache))
        except (ValueError, KeyError) as exc:
            raise ValueError(f"REGENIE {version}. {exc}") from exc
    require(all(digest(p) == h for p, h in inputs.items()), "Java model, predictions or masked panel changed")
    return cases, len(cache), inputs[masked]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    for name in ("jar", "reference", "report"):
        parser.add_argument("--" + name, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Choose a new --report file")
    require(args.report.parent.is_dir(), "Create the parent directory for --report")
    java = shutil.which(args.java)
    if not java:
        raise FileNotFoundError(f"Missing Java executable {args.java}")
    args.java = Path(java).resolve(strict=True)
    args.jar = args.jar.resolve(strict=True)
    args.reference = args.reference.resolve(strict=True)
    check_inputs(FIXTURES)
    files = dict(jar=args.jar, verifier=Path(__file__), comparator=HERE / "verify.py",
                 generator=HERE / "reference.py", releases=RELEASES, fixtures=FIXTURES / "provenance.json")
    hashes = {name + "_sha256": digest(path) for name, path in files.items()}
    records = controls(args.reference, hashes["generator_sha256"])
    with tempfile.TemporaryDirectory(prefix="regenie-bt-fit-") as tmp:
        cases, runs, masked_hash = replay(args, Path(tmp).resolve())
    check_inputs(FIXTURES)
    require(all(hashes[name + "_sha256"] == digest(path) for name, path in files.items())
            and records == controls(args.reference, hashes["generator_sha256"]),
            "JAR, scripts, fixtures or controls changed during validation")
    tests = [result for v in cases.values() for result in v["associations"].values()]
    predictions = sum(v["loco"]["cells"] for v in cases.values())
    rows = sum(t["rows"] for t in tests)
    corrected = sum(t["corrected"] for t in tests)
    require((predictions, len(tests), rows, corrected) == (57500, 33, 16450, 1097),
            "Review changes to the five-release binary comparison coverage")
    report = dict(**hashes, versions=VERSIONS, synthetic=True, provenance_sha256=records,
                  masked_bed_sha256=masked_hash, step2_runs=runs, total_cases=len(tests),
                  total_predictions=predictions, max_abs_error=max(v["loco"]["max_abs_error"] for v in cases.values()),
                  total_rows=rows, corrected=corrected, reference_significant_digits=6,
                  tolerance="Allow 2e-8 plus 0.51 units of the sixth significant digit, 2e-8 alone at zero. "
                            "For corrected associations use the larger of this and the stated Firth limit.",
                  firth_limits=FIRTH_LIMIT, cases=cases)
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write("\n")
    print(f"Verified {predictions} LOCO values from one fit and {rows} ordered associations "
          f"including {corrected} Firth corrections across {len(tests)} comparisons ({runs} Java replays).")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError) as failure:
        print(f"SKIP3. {failure}. Check execution access and restore Java, the JAR, fixtures and "
              "all five reference.py control directories.", file=sys.stderr)
        sys.exit(3)
    except (OSError, ValueError, KeyError, TypeError, IndexError, ArithmeticError, subprocess.TimeoutExpired) as failure:
        print(f"FAIL2. {failure}. Check the indicated inputs and rerun with a new --report path.", file=sys.stderr)
        sys.exit(2)
