"""Check native PICS against a pinned gentropy likelihood and independent LD estimates."""
import argparse
import ast
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import pandas as pd
import scipy
from scipy.stats import norm

SOURCE_HASH = "bf3caf8a72cbca1e7655373881933845cdb47b06467a3845f75a20c88d0a461c"


def reference(source):
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SOURCE_HASH:
        raise ValueError("Use the raw gentropy source at the commit in docs/pics.md")
    # Isolate the original pandas UDF body and spread constant. No Spark session.
    nodes = [n for n in ast.parse(raw).body if (
        isinstance(n, ast.FunctionDef) and n.name == "_likelihood_batch"
    ) or (
        isinstance(n, ast.Assign) and isinstance(n.targets[0], ast.Name)
        and n.targets[0].id == "_ZERO_SPREAD"
    )]
    scope = dict(np=np, pd=pd, norm=norm)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(source), "exec"), scope)
    return scope["_likelihood_batch"]


def table(path, header, records):
    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(records)


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def require(condition, problem):
    if not condition:
        raise AssertionError(problem)


def check(work, command, likelihood, name, signals, rule, target, doses=None):
    folder = work / name
    folder.mkdir()
    result = folder / "result"
    table(folder / "leads.tsv", "signal lead neglog10p",
          [(key, lead, score) for key, (lead, score, _) in signals.items()])
    args = [*command, "finemap", "--signals", "leads.tsv", "--rule", rule,
            "--coverage", str(target), "--out", "result"]
    external = {f"v{i * 4:03d}" for i in range(53)}
    if doses is None:
        table(folder / "ld.tsv", "signal lead variant r2",
              ((key, lead, variant, value) for key, (lead, _, ld) in signals.items()
               for variant, value in reversed(list(ld.items()))))
        args += ["--ld", "ld.tsv"]
    else:
        table(folder / "dosage.tsv", "signal variant sample dosage", doses)
        table(folder / "external.tsv", "set variant", (("external", x) for x in sorted(external)))
        args += ["--dosages", "dosage.tsv", "--compare", "external.tsv"]
    subprocess.run(args, check=True, cwd=folder)
    summary = read(result / "signals.tsv")
    all_rows = read(result / "results.tsv")
    exclusions = read(result / "excluded.tsv")
    require([r["signal"] for r in summary] == list(signals), "Signal order")
    errors = dict(r2=0.0, likelihood=0.0, posterior=0.0, cumulative=0.0)
    sets = {}
    total = 0
    for signal, (lead, score, ld) in signals.items():
        use = {k: r for k, r in ld.items() if r > 0.5 or (rule == "gentropy" and r == 0.5)}
        omit = {r["variant"] for r in exclusions if r["signal"] == signal}
        require(omit == set(ld) - set(use), "Eligibility")
        n = len(use)
        weights = likelihood(pd.Series([score] * n), pd.Series(list(use.values())), pd.Series([6.4] * n))
        expected = pd.DataFrame({
            "variant": list(use), "r2": list(use.values()), "likelihood": weights,
            "posterior": weights / weights.sum(), "other": [k != lead for k in use]
        }).sort_values(["posterior", "other", "variant"], ascending=[False, True, True])
        expected["cumulative"] = expected["posterior"].cumsum()
        expected["credible"] = expected["cumulative"].shift(fill_value=0) < target
        observed = [r for r in all_rows if r["signal"] == signal]
        total += n
        require([r["variant"] for r in observed] == list(expected["variant"]), "Posterior ranking")
        require([int(r["rank"]) for r in observed] == list(range(1, n + 1)), "Ranks")
        for key in errors:
            actual = np.array([float(r[key]) for r in observed])
            ref = expected[key].to_numpy()
            np.testing.assert_allclose(actual, ref, rtol=1e-10, atol=1e-12, err_msg=f"{name} {signal} {key}")
            errors[key] = max(errors[key], float(np.max(np.abs(actual - ref))))
        selected = expected[expected["credible"]]
        cs = set(selected["variant"])
        require(cs == {r["variant"] for r in observed if r["credible"] == "true"}, "Credible set")
        entry = next(r for r in summary if r["signal"] == signal)
        require(int(entry["eligible"]) == n and int(entry["provided"]) == len(ld), "Panel size")
        require(int(entry["credible_size"]) == len(cs), "Summary count")
        np.testing.assert_allclose(float(entry["credible_mass"]), selected["posterior"].sum(), atol=1e-12, rtol=0)
        sets[signal] = {"eligible": n, "selected": len(cs)}
        if doses is not None:
            shared = [r for r in read(result / "shared.tsv") if r["signal"] == signal]
            require(cs & external == {r["variant"] for r in shared}, "Overlap membership")
            overlap = next(r for r in read(result / "overlap.tsv") if r["signal"] == signal)
            require(int(overlap["shared"]) == len(cs & external), "Overlap count")
            mass = selected.loc[selected["variant"].isin(external), "posterior"].sum()
            np.testing.assert_allclose(float(overlap["shared_posterior"]), mass, atol=1e-12, rtol=0)
            sets[signal].update(shared=len(cs & external), samples=int(entry["samples"]))
    require(total == len(all_rows), "Unexpected output rows")
    return dict(total=total, signals=sets, maximum_absolute_errors=errors)


def audit_clumps(payload):
    """Check what the released clump labels can establish before looking for LD inputs."""
    digest = hashlib.sha256(payload).hexdigest()
    require(digest == "8b82733d768f77a9e082b0821a87b52c54e27c7f2a29a1b564c149613f132a7a",
            "Check the edition of LD_clumped_eQTLs.txt")
    reader = csv.DictReader(payload.decode("utf8").splitlines(), delimiter="\t")
    require(reader.fieldnames == ["phenotype_id", "variant_id", "qtl_clump_index"], "Unexpected columns")
    rnf14 = [row for row in reader if row["phenotype_id"] == "ENSG00000013561"]
    variants = {row["variant_id"] for row in rnf14}
    return dict(sha256=digest, columns=reader.fieldnames, gene="ENSG00000013561", variants=len(variants),
                clumps=len({row["qtl_clump_index"] for row in rnf14}),
                cd_top_variant_present="chr5:142146492:C:A" in variants)


def run(work, command, source):
    likelihood = reference(source)
    report = dict(gentropy_sha256=SOURCE_HASH, scipy=scipy.__version__, numpy=np.__version__, pandas=pd.__version__)
    ld = {f"variant{i}": i / 1000 for i in range(1000)}
    ld.update(lead=1.0, twin=1.0)
    panels = {f"s{i}": ("lead", score, ld) for i, score in enumerate([1.5, 3, 10, 27, 400])}
    panels["pair"] = ("lead", 10.0, {"lead": 1.0, "tag": 0.8})
    for rule in ("farh", "gentropy"):
        report[rule] = check(work, command, likelihood, rule, panels, rule, 0.95)

    # Independent cohorts and artificial dosages, using only the published group sizes.
    rng = np.random.default_rng(70121)
    panels = {}
    rows = []
    for key, size, score in [("groupA", 58, 2.95), ("groupB", 262, 4.2)]:
        lead = rng.binomial(2, 0.36, size)
        names = [f"v{i:03d}" for i in range(210)]
        variants = [lead]
        for i in range(1, len(names)):
            # Some proxies have the opposite allele orientation.
            dosage = np.clip(lead + rng.normal(0, 0.05 + i / 230, size), 0, 2)
            variants.append(2 - dosage if i % 2 else dosage)
        r2 = np.corrcoef(variants)[0] ** 2
        r2[0] = 1
        panels[key] = (names[0], score, dict(zip(names, r2)))
        for variant, dose in zip(names, variants):
            rows.extend((key, variant, f"S{j}", dose[j]) for j in rng.permutation(size))
    report["dosages"] = check(work, command, likelihood, "dosages", panels, "farh", 0.95, rows)
    require([r["samples"] for r in report["dosages"]["signals"].values()] == [58, 262], "Cohort size")

    table(work / "signals.tsv", "signal lead neglog10p", [("A", "lead", 12), ("B", "tag", 7)])
    table(work / "bad.tsv", "signal lead variant r2", [("A", "lead", "lead", 1)])
    for code, filename, diagnostic in [(2, "bad.tsv", "FAIL2"), (3, "absent.tsv", "SKIP3")]:
        folder = work / diagnostic
        proc = subprocess.run([*command, "finemap", "--signals", "signals.tsv", "--ld", filename,
                               "--out", folder], cwd=work, capture_output=True, text=True)
        require(proc.returncode == code and diagnostic in proc.stderr, diagnostic)
        require(diagnostic in (folder / "WARNINGS.md").read_text(encoding="utf8"), "Missing diagnostic")
        require(not list(folder.glob("*.tsv")), "Partial results exposed")
        report[diagnostic] = code
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("source", type=Path)
    parser.add_argument("--clumps", type=Path, help="Optional uncompressed IBDverse clump table")
    args = parser.parse_args()
    cmd = ["java", "-jar", args.jar.resolve(), "pics", "--no-config", "--no-log"]
    with tempfile.TemporaryDirectory() as directory:
        results = run(Path(directory), cmd, args.source.resolve())
        if args.clumps:
            results["public_clumps"] = audit_clumps(args.clumps.read_bytes())
        print(json.dumps(results, indent=2))
