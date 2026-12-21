# SPDX-License-Identifier: GPL-3.0-or-later
"""Check Java against R LineModels. Optional study differences have no pass threshold."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
import sys


PARAM = "REGION STAGE MODEL SLOPE COR SCALE WEIGHT LOGLIK".split()
POST = "REGION TRAIT MODEL PRIOR PROBABILITY FITTED_PROBABILITY".split()
CLASS = "REGION TRAIT BEST PROBABILITY GROUP".split()
PUBLISHED = "TRAIT REGION F_XCI E_XCI N_XCI".split()
DIFF = "REGION TRAIT MODEL PUBLISHED JAVA DIFFERENCE ABS_ERROR ROUNDED_MATCH PUBLISHED_GROUP JAVA_GROUP".split()
STAGES = ("initial", "shared", "separate")
SCENARIOS = ("F-XCI", "E-XCI", "N-XCI")
EXAMPLE = ("same", "opposite", "shallow")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path, header, numbers, hashes):
    data = path.read_bytes()
    hashes[path.name] = sha256(data).hexdigest()
    source = csv.reader(StringIO(data.decode("utf-8")), delimiter="\t", strict=True)
    require(next(source, None) == header, f"Unexpected header in {path}")
    rows = []
    for line, cells in enumerate(source, 2):
        require(len(cells) == len(header) and all(s and s == s.strip() for s in cells),
                f"Missing or malformed fields in {path} line {line}")
        row = dict(zip(header, cells, strict=True))
        for col in numbers:
            row[col] = float(row[col])
            require(math.isfinite(row[col]), f"Nonfinite {col} in {path} line {line}")
        rows.append(row)
    require(rows, f"No records in {path}")
    return rows


def simplex(values, label, tolerance=1e-10):
    require(all(0 <= x <= 1 for x in values) and abs(math.fsum(values) - 1) <= tolerance,
            f"Invalid probability vector for {label}")


def winner(models, values):
    # max returns the first model on a tie. Figure 4 uses a strict cutoff.
    i = max(range(len(values)), key=values.__getitem__)
    return models[i], values[i], models[i] if values[i] > .80 else "uncategorized"


def validate(params, post, path):
    regions = list(dict.fromkeys(r["REGION"] for r in params))
    require(regions == ["custom"] or set(regions) == {"X", "autosome"},
            f"Unexpected regions in {path}")
    models = EXAMPLE if regions == ["custom"] else SCENARIOS
    expected = [(r, s, m) for r in regions for s in STAGES for m in models]
    require([(r["REGION"], r["STAGE"], r["MODEL"]) for r in params] == expected,
            f"Check parameter stage and model order in {path}")
    priors = {}
    for i in range(0, len(params), 3):
        block = params[i:i + 3]
        region, stage = block[0]["REGION"], block[0]["STAGE"]
        require(all(0 <= r["COR"] <= 1 and r["SCALE"] > 0 for r in block),
                f"Invalid correlation or scale for {region} {stage}")
        require(len({r["LOGLIK"] for r in block}) == 1, f"Conflicting likelihoods for {region} {stage}")
        if stage == "shared":
            require(len({r["SCALE"] for r in block}) == 1, f"Shared scales differ for {region}")
        weights = [r["WEIGHT"] for r in block]
        simplex(weights, f"{path} {region} {stage} weights")
        if stage == "initial":
            priors[region] = weights
    require(list(dict.fromkeys(r["REGION"] for r in post)) == regions, f"Missing posterior region in {path}")
    groups = {}
    for i in range(0, len(post), 3):
        block = post[i:i + 3]
        key = block[0]["REGION"], block[0]["TRAIT"]
        require(key not in groups and tuple(r["MODEL"] for r in block) == models
                and all((r["REGION"], r["TRAIT"]) == key for r in block),
                f"Duplicate or incomplete models for {key} in {path}")
        for col in POST[3:]:
            simplex([r[col] for r in block], f"{path} {key} {col}")
        require(all(abs(r["PRIOR"] - w) <= 1e-12 for r, w in zip(block, priors[key[0]], strict=True)),
                f"Final prior differs from input for {key}")
        groups[key] = [r["PROBABILITY"] for r in block]
    return models, groups


def summary(items):
    errors = [r["ABS_ERROR"] for r in items]
    return dict(probabilities=len(items), rounded_matches=sum(r["ROUNDED_MATCH"] for r in items),
                mean_abs_error=math.fsum(errors)/len(errors), max_abs_error=max(errors))


def paper(path, models, groups):
    require(models == SCENARIOS, "Use --study only for the XCI scenarios")
    hashes = {}
    published = read(path / "published.tsv", PUBLISHED, PUBLISHED[2:], hashes)
    lookup = {(r["REGION"], r["TRAIT"]): r for r in published}
    require(len(lookup) == len(published) and set(lookup) == set(groups),
            "Published and fitted trait/region keys must match once each")
    details, mismatches = [], []
    for key, values in groups.items():
        region, trait = key
        ref = [lookup[key][col] for col in PUBLISHED[2:]]
        # S9 prints three probabilities rounded to four decimal places.
        simplex(ref, f"published {key}", .00015 + 1e-12)
        published_group = winner(models, ref)[2]
        java_group = winner(models, values)[2]
        if java_group != published_group:
            mismatches.append(dict(region=region, trait=trait, published=published_group, java=java_group))
        for model, expected, result in zip(models, ref, values, strict=True):
            delta = result - expected
            details.append(dict(REGION=region, TRAIT=trait, MODEL=model, PUBLISHED=expected, JAVA=result,
                                DIFFERENCE=delta, ABS_ERROR=abs(delta), ROUNDED_MATCH=round(result, 4) == expected,
                                PUBLISHED_GROUP=published_group, JAVA_GROUP=java_group))
    by_region = {}
    for region in ("X", "autosome"):
        subset = [r for r in details if r["REGION"] == region]
        by_region[region] = dict(**summary(subset), rows=len(subset)//3,
                                 models={m: summary([r for r in subset if r["MODEL"] == m]) for m in models})
    return dict(**summary(details), rows=len(lookup), published_sha256=hashes["published.tsv"],
                scope="Descriptive differences from Table S9 at four decimals. No equivalence test.",
                by_region=by_region, group_mismatches=mismatches, group_matches=len(lookup)-len(mismatches)), details


def compare(java, oracle, study=None, atol=1e-6, rtol=1e-5):
    require(all(math.isfinite(t) and t >= 0 for t in (atol, rtol)), "Use finite, nonnegative tolerances")

    def load(folder):
        hashes = {}
        params = read(folder / "parameters.tsv", PARAM, PARAM[3:], hashes)
        post = read(folder / "posterior.tsv", POST, POST[3:], hashes)
        models, groups = validate(params, post, folder)
        return params, post, models, groups, hashes

    jp, jq, models, groups, jhash = load(java)
    rp, rq, _, expected, rhash = load(oracle)
    classes = read(java / "classification.tsv", CLASS, ["PROBABILITY"], jhash)
    fields, failures = {}, []

    def check_number(field, key, value, reference):
        delta = abs(value - reference)
        require(math.isfinite(delta), f"Overflow in {field} at {key}")
        denom = max(abs(value), abs(reference))
        rel = delta / denom if denom else 0
        record = fields.setdefault(field, dict(count=0, max_abs_error=0, max_relative_error=0))
        record["count"] += 1
        record["max_abs_error"] = max(record["max_abs_error"], delta)
        record["max_relative_error"] = max(record["max_relative_error"], rel)
        if delta > atol + rtol*abs(reference):
            failures.append(dict(field=field, key=key, java=value, oracle=reference))

    for table, header, actual, original in (("parameters", PARAM, jp, rp), ("posterior", POST, jq, rq)):
        for a, b in zip(actual, original, strict=True):
            key = [a[k] for k in header[:3]]
            require(key == [b[k] for k in header[:3]], f"Check {table} identities and order at {key}")
            for col in header[3:]:
                check_number(table+"."+col, key, a[col], b[col])
    for key, row in zip(groups, classes, strict=True):
        require((row["REGION"], row["TRAIT"]) == key, f"Check classification order at {key}")
        best, probability, group = winner(models, groups[key])
        require((row["BEST"], row["GROUP"]) == (best, group) and row["PROBABILITY"] == probability,
                f"Classification inconsistent with Java probabilities at {key}")
        ref_best, ref_max, ref_group = winner(models, expected[key])
        check_number("classification.PROBABILITY", key, probability, ref_max)
        if (best, group) != (ref_best, ref_group):
            failures.append(dict(field="classification", key=key, java=[best, group], oracle=[ref_best, ref_group]))
    report, details = paper(study, models, groups) if study else (None, [])
    result = dict(status="FAIL" if failures else "PASS", scope="Same-input software agreement only.",
                  rule="Absolute error <= atol + rtol * abs(R). Relative errors use the larger magnitude.",
                  atol=atol, rtol=rtol, parameter_rows=len(jp), posterior_rows=len(jq), classifications=len(classes),
                  numeric_fields=sum(r["count"] for r in fields.values()), fields=fields,
                  max_abs_error=max(r["max_abs_error"] for r in fields.values()),
                  max_relative_error=max(r["max_relative_error"] for r in fields.values()),
                  failures=failures, java_sha256=jhash, oracle_sha256=rhash, study=report)
    return result, details


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "oracle", "study", "out"):
        parser.add_argument("--"+key, type=Path, required=key != "study")
    parser.add_argument("--atol", type=float, default=1e-6)
    parser.add_argument("--rtol", type=float, default=1e-5)
    args = parser.parse_args()
    try:
        require(not args.out.exists(), "Choose a new output directory")
        result, details = compare(args.java, args.oracle, args.study, args.atol, args.rtol)
        args.out.mkdir()
        with (args.out / "comparison.json").open("x", encoding="utf8") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
        if details:
            with (args.out / "discrepancy.tsv").open("x", encoding="utf8", newline="") as f:
                writer = csv.DictWriter(f, DIFF, delimiter="\t", lineterminator="\n")
                writer.writeheader()
                writer.writerows(details)
            print("WARNING. Table S9 differences are descriptive. Review discrepancy.tsv.", file=sys.stderr)
        if result["failures"]:
            raise ValueError(f"Software disagreement. See comparison.json. First failure {result['failures'][0]}")
        print(f"Checked {result['numeric_fields']} numerical fields and {result['classifications']} classifications.")
    except (OSError, ValueError, OverflowError, csv.Error) as exc:
        parser.exit(2, f"FAIL2. {exc}\nCheck both runs, training data, model settings and row order. Retry in a new directory.\n")


if __name__ == "__main__":
    main()
