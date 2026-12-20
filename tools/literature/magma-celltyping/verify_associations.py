#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check packaged MAGMA.Celltyping against the saved P035 adult Siletti comparisons."""
import argparse
import csv
import hashlib
import json
import re
import shutil
import subprocess
import tempfile
from collections import Counter
from decimal import Decimal, localcontext
from pathlib import Path

HERE = Path(__file__).resolve()
DATA = HERE.parents[3] / "docs/literature/magma-celltyping"
INPUTS = {"tests": "STUDY-ASSOCIATIONS.tsv", "magma": "STUDY-MAGMA.tsv",
          "ewce": "STUDY-EWCE.tsv", "published": "STUDY-PUBLISHED.tsv"}
PINS = {
    "STUDY-ASSOCIATIONS.tsv": "4b9cb7a901dc0576c28a799e252ea97fdcadc8648b17eba5044447773cc235ae",
    "STUDY-MAGMA.tsv": "0f2c60fb65d032f43c45a2a46ab0533a5777016be1090ec02c2d514cf2f58292",
    "STUDY-EWCE.tsv": "033b09f12164c75cffde76da4efc71939b713f0aa73050f91215d393285aa508",
    "STUDY-PUBLISHED.tsv": "c50b5d4e49586563f133413425ec8c4ca771639c0af8ed5d69044861c3d399c8",
    "STUDY-ASSOCIATIONS.json": "508324d399d0d4c8e162be6521e13319daeef462922b0601083e17f1f2de921e",
}
FOCAL = {"F2": "SB", "F4": "Int", "P": "P-factor"}
MODES = ("linear_positive", "linear_twosided", "marker_default")
FAMILIES = {"all": "bh_6_factors_x_10_cells", "focal": "bh_3_factors_x_10_cells"}
CLASSES = ("both_significant", "published_only", "reanalysis_only", "both_nonsignificant")
KEY = ("factor", "mode", "cell_type")
FIELDS = KEY + ("test_direction", "tested_genes", "beta", "standardized_beta", "se", "p")
FOCAL_FIELDS = ("bh_focal", "published_factor", "published_magma_fdr", "ewce_fdr", "published_average",
                "mean_all", "mean_focal", "class_all", "class_focal", "mean_class_all", "mean_class_focal")
ALPHA = Decimal("0.05")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def table(path, keys, count):
    result = {}
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t", strict=True)
        header = reader.fieldnames
        require(header and len(set(header)) == len(header), f"{path}: missing or repeated headers")
        if path.name == "associations.tsv":
            require(tuple(header[:9]) == FIELDS, "Unexpected association columns")
        for row in reader:
            require(None not in row and None not in row.values(), f"{path}:{reader.line_num}: malformed row")
            key = tuple(row[k] for k in keys)
            require(all(key) and key not in result, f"{path}: missing or duplicate key {key}")
            result[key] = row
    require(len(result) == count, f"{path}: expected {count} rows, got {len(result)}")
    return result


def publication():
    keys = ("stage", "dataset", "region", "cell_class", "cell_type", "factor")
    magma, ewce, reported = (table(DATA / INPUTS[name], keys, 210) for name in ("magma", "ewce", "published"))
    require(magma.keys() == ewce.keys() == reported.keys(), "Published study keys disagree")
    result = {}
    for key, row in magma.items():
        if key[:3] != ("adult", "Siletti et al.", "NonNeuronal"):
            continue
        pair = key[5], key[4]
        require(pair not in result, f"Repeated Siletti comparison {pair}")
        result[pair] = (Decimal(row["fdr"]), Decimal(ewce[key]["fdr"]), Decimal(reported[key]["average_fdr"]))
    require(len(result) == 30, "Expected 30 adult non-neuronal comparisons")
    return result


def adjust(rows):
    # Direct BH definition over ascending order statistics, independent of the Java implementation.
    ordered = sorted((Decimal(row["p"]), key) for key, row in rows.items())
    scaled = [p * len(ordered) / rank for rank, (p, _) in enumerate(ordered, 1)]
    return {key: min(Decimal(1), min(scaled[i:])) for i, (_, key) in enumerate(ordered)}


def classify(published, calculated):
    return CLASSES[2 * (published >= ALPHA) + (calculated >= ALPHA)]


def reference():
    published = publication()
    tests = table(DATA / INPUTS["tests"], KEY, 180)
    archive = json.loads((DATA / "STUDY-ASSOCIATIONS.json").read_bytes())
    require(archive["table_sha256"] == PINS[INPUTS["tests"]], "Archived comparison hash mismatch")
    result, summaries = {}, {}
    for mode in MODES:
        group = {k: v for k, v in tests.items() if k[1] == mode}
        focal = {k: v for k, v in group.items() if k[0] in FOCAL}
        require(len(group) == 60 and len(focal) == 30, f"{mode}: incomplete family")
        for key, row in group.items():
            result[key] = {name: row[name] if name in FIELDS[:4] else Decimal(row[name]) for name in FIELDS}
            result[key].update(dict.fromkeys(FOCAL_FIELDS, "NA"))
        for family, column in FAMILIES.items():
            q = adjust(group if family == "all" else focal)
            counts = {"magma": Counter(), "mean": Counter()}
            for key, value in q.items():
                saved = Decimal(group[key][column])
                require(abs(saved - value) <= abs(value) * Decimal("1e-14"), f"Archived BH differs for {key}")
                r = result[key]
                r["bh_" + family] = value
                if key not in focal:
                    continue
                factor = FOCAL[key[0]]
                original, ewce, average = published[factor, key[2]]
                require(Decimal(group[key]["published_magma_fdr"]) == original, f"Published MAGMA mismatch {key}")
                # The workbook rounded its own average. Never replace it by the mean of its printed inputs.
                r.update(published_factor=factor, published_magma_fdr=original, ewce_fdr=ewce,
                         published_average=average)
                mean = (value + ewce) / 2
                r["mean_" + family] = mean
                r["class_" + family] = classify(original, value)
                r["mean_class_" + family] = classify(average, mean)
                counts["magma"][r["class_" + family]] += 1
                counts["mean"][r["mean_class_" + family]] += 1
            for metric, counter in counts.items():
                summary = {"compared": len(focal), **{label: counter[label] for label in CLASSES}}
                if metric == "magma":
                    require(summary == archive["comparisons"][mode][column], f"Archived summary differs for {mode}")
                summaries[mode, family, metric] = {"family_size": len(q), **summary}
    return result, summaries


def compare(out):
    expected, targets = reference()
    rows = table(out / "associations.tsv", KEY, 180)
    require(rows.keys() == expected.keys(), "Association identities differ")
    errors = {}
    adjusted = 0
    for key, predicted in expected.items():
        for name, value in predicted.items():
            text = rows[key][name]
            label = f"{key} {name}: expected {value}, got {text}"
            if isinstance(value, Decimal):
                actual = Decimal(text)
                require(actual.is_finite(), label)
                difference = abs(value - actual)
                require(difference <= abs(value) * Decimal("1e-12"), label)
                errors[name] = max(errors.get(name, 0), float(difference))
                if name in ("bh_all", "bh_focal"):
                    adjusted += 1
            else:
                require(text == value, label)
    require(adjusted == 270, f"Expected 270 adjusted probabilities, got {adjusted}")
    names = ("mode", "family", "metric")
    summary = table(out / "summary.tsv", names, 12)
    require(summary.keys() == targets.keys(), "Summary identities differ")
    checked = []
    for key, expected_counts in targets.items():
        counts = {field: int(summary[key][field]) for field in expected_counts}
        require(counts == expected_counts, f"{key}: expected {expected_counts}, got {counts}")
        checked.append({**dict(zip(names, key)), **counts})
    return dict(rows=len(rows), adjusted_values=adjusted, summaries=checked, max_absolute_errors=errors)


def check_manifest(out, hashes):
    # Only look for the exact, short scalar digest entries emitted by the CLI's YAML writer.
    manifest = (out / "manifest.yaml").read_text(encoding="utf-8")
    expected = {name: PINS[file] for name, file in INPUTS.items()}
    for name, digest in {**expected, **hashes}.items():
        pattern = r"(?:^|[,\s{])" + re.escape(name) + r":\s*" + digest + r"(?=$|[,\s}])"
        require(re.search(pattern, manifest), f"Manifest missing expected SHA-256 for {name}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists() or args.out.is_symlink():
        parser.error("--out must be a new JSON file")
    java = shutil.which(args.java)
    if java is None:
        parser.error("--java must identify an available Java executable")
    jar = args.jar.resolve(strict=True)
    jar_hash, verifier_hash = sha(jar), sha(HERE)
    require({name: sha(DATA / name) for name in PINS} == PINS, "P035 reference files differ from pinned inputs")
    with tempfile.TemporaryDirectory(prefix="p035-") as temporary, localcontext() as ctx:
        ctx.prec = 50
        out = Path(temporary) / "results"
        command = [str(Path(java).resolve()), "-jar", str(jar), "magma-celltyping",
                   "compare-associations", "--profile", "p035"]
        for option, file in INPUTS.items():
            command.extend(["--" + option, str(DATA / file)])
        command.extend(["--out", str(out)])
        subprocess.run(command, cwd=temporary, check=True, timeout=120, stdin=subprocess.DEVNULL)
        state = json.loads((out / "analysis-status.json").read_bytes())
        require(state["exit_code"] == 0 and state["status"] in ("completed", "completed-with-warnings"),
                f"Study comparison did not complete: {state}")
        hashes = {name: sha(out / name) for name in ("associations.tsv", "summary.tsv")}
        check_manifest(out, hashes)
        report = compare(out)
        require(all(sha(out / name) == pin for name, pin in hashes.items()), "Output files changed during comparison")
    require(sha(jar) == jar_hash and sha(HERE) == verifier_hash, "Program or verifier changed during comparison")
    require(all(sha(DATA / name) == pin for name, pin in PINS.items()), "Source files changed during comparison")
    report.update(status="PASS", jar_sha256=jar_hash, verifier_sha256=verifier_hash, source_sha256=PINS,
                  output_sha256=hashes, profile="p035",
                  scope="Comparison with published adjusted values for 30 adult Siletti tests using saved MAGMA fits.")
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print("PASS: 180 associations, 270 adjusted values, 12 summaries.")


if __name__ == "__main__":
    main()
