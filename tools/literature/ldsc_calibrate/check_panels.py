# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify fitted LDSC panels and supplied intercepts against the pinned CBIIT controls."""

import csv
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path
import subprocess

FIXTURES = Path(__file__).resolve().parents[3] / "src/test/resources/org/jlinalg/xwas/ldsc-hsq"
PROVENANCE_SHA256 = "7c4c81690ee2d8199f22674e6052b552324d0561740ee6b698b3e6070a2e95e2"
MODEL = "ANALYSIS POLICY INTERCEPT REFERENCE_VARIANTS BLOCKS TWO_STEP SCALE"
PANEL = "ANALYSIS MARKER CHI2 LD WEIGHT_LD N RESIDUAL_BETA REFERENCE_BETA"
TARGET = "ANALYSIS MARKER BETA SE CHI2"
FIT_FIELDS = {"INTERCEPT": "intercept", "INTERCEPT_SE": "intercept_se", "H2": "h2",
              "H2_SE": "h2_se", "MEAN_CHI2": "mean_chi", "LAMBDA_GC": "lambda_gc"}


def _require(condition, message):
    if not condition:
        raise ValueError(message)


def _sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _rows(path):
    with path.open(encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        names = reader.fieldnames
        _require(names and len(set(names)) == len(names), f"{path.name} missing or duplicate columns")
        for r in reader:
            _require(None not in r and None not in r.values(), f"{path.name} incomplete row {reader.line_num}")
            yield r


def _write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def _source():
    provenance = FIXTURES / "PROVENANCE.json"
    _require(_sha(provenance) == PROVENANCE_SHA256, "Restore the pinned LDSC Hsq provenance")
    meta = json.loads(provenance.read_text(encoding="utf-8"))
    _require(meta["status"] == "PASS_UNCHANGED_SELECTED_CORE_REFERENCE" and meta["models"] == 72
             and meta["upstream_repository"] == "CBIIT/ldsc"
             and meta["commit"] == "6c673952cee74bd5c57aef1555a03b1c015399a0"
             and not meta["original_source_modified"], "Unexpected upstream LDSC reference")
    hashes = {provenance.name: PROVENANCE_SHA256}
    for name in ("models.tsv", "inputs.tsv", "expected.tsv"):
        path = FIXTURES / name
        hashes[name] = _sha(path)
        _require(dict(bytes=path.stat().st_size, sha256=hashes[name]) == meta["files"][name],
                 f"Restore the original Hsq control {name}")
    observations, expected = defaultdict(list), defaultdict(dict)
    for r in _rows(FIXTURES / "inputs.tsv"):
        observations[r["id"]].append(r)
    for r in _rows(FIXTURES / "expected.tsv"):
        if r["field"] in FIT_FIELDS.values():
            expected[r["id"]][r["field"]] = r["value"]
    return list(_rows(FIXTURES / "models.tsv")), observations, expected, hashes


def _prepare(root):
    models, observations, expected, hashes = _source()
    model_rows, panel_rows, targets, oracle = [], [], [], {}
    for i, model in enumerate(models):
        key, intercept, threshold = model["id"], model["intercept"], model["two_step"]
        ref = expected[key]
        calibration = float(ref["intercept"])
        scale, n, stage = 1., 0, 0
        fixed = intercept != "None"
        if fixed:
            # The CLI consumes the declared intercept only. No fit diagnostics are expected.
            _require(float(intercept) == calibration > 0, f"{key} fixed intercept")
            model_rows.append([key, "as-estimated", intercept, "NA", "NA", "NA", 1])
        else:
            model_rows.append([key, "as-estimated", "fit", model["reference_variants"], model["blocks"],
                               "NA" if threshold == "None" else threshold, "paired"])
            xy, xx = 0, 0
            for j, row in enumerate(observations[key]):
                _require(int(row["row"]) == j, f"{key} unexpected panel order")
                chi = row["chi_square"]
                stage += int(threshold == "None" or float(chi) < float(threshold))
                # Simulated effects are dyadic fractions. Integer cross-products give an exact
                # through-origin reference slope independently of floating-point accumulation.
                x = 2 * ((43*j + 13*i) % 61) - 59
                y = (17 + i % 9) * x + ((17*j + 11*i) % 29) - 14
                xy += x * y
                xx += x * x
                panel_rows.append([key, row["row"], chi, row["ld_score"], row["weight_ld_score"],
                                   row["n"], x / 64, y / 1024])
            scale = xy / (16 * xx)
            n = len(observations[key])
        oracle[key] = (ref, calibration, scale, n, stage)
        for j, (beta, se) in enumerate(((-1-i/128, .5), (.125+i/1024, .2), (-.75, .125), (1., .0625))):
            targets.append([key, f"b{j}", beta, se, "NA"])
        if fixed:
            targets.extend([[key, "c0", "NA", "NA", .07+i/128], [key, "c1", "NA", "NA", 100.]])
    _require(len(oracle) == 72 and len(panel_rows) == 5616 and len(targets) == 336, "Control inventory")
    paths = [root / name for name in ("models.tsv", "panel.tsv", "target.tsv")]
    for path, header, data in zip(paths, (MODEL, PANEL, TARGET), (model_rows, panel_rows, targets)):
        _write(path, header, data)
    return paths, hashes, oracle, targets


def _check(row, name, expected):
    actual = row[name]
    if expected == "NA":
        _require(actual == "NA", f"{row['ANALYSIS']} {name} should be unavailable")
        return
    # Hsq has the same bounds as the upstream fit controls. Use relative error down to
    # the smallest tested tail probability to catch substitution by zero.
    rel, floor = (2e-9, 2e-13) if name in FIT_FIELDS else (2e-11, 2e-13)
    if name == "P":
        rel, floor = 2e-9, 0.
    _require(math.isclose(float(actual), float(expected), rel_tol=rel, abs_tol=floor),
             f"{row['ANALYSIS']} {row.get('MARKER', '')} {name} expected {expected}, observed {actual}")


def _models(path, oracle):
    missing = set(oracle)
    one = two = fixed = 0
    for row in _rows(path):
        key = row["ANALYSIS"]
        _require(key in missing, f"Unexpected or repeated model {key}")
        missing.remove(key)
        ref, applied, scale, n, stage = oracle[key]
        for name, field in FIT_FIELDS.items():
            _check(row, name, ref[field] if n or name == "INTERCEPT" else "NA")
        _check(row, "APPLIED", applied)
        _check(row, "SCALE", scale)
        if n:
            _check(row, "PANEL_ROWS", n)
            _check(row, "STEP1_ROWS", stage)
            one += int(stage == n)
            two += int(stage < n)
        else:
            fixed += 1
            for name in ("PANEL_ROWS", "STEP1_ROWS"):
                _require(row[name] in ("0", "NA"), f"{key} unexpected {name} on supplied intercept")
    _require(not missing and (one, two, fixed) == (24, 24, 24), f"Missing model checks {missing}")


def _adjusted(path, oracle, targets):
    remaining = {(key, marker): (beta, se, chi) for key, marker, beta, se, chi in targets}
    for row in _rows(path):
        key = row["ANALYSIS"], row["MARKER"]
        _require(key in remaining, f"Unexpected or duplicate target {key}")
        beta, se, chi = remaining.pop(key)
        _, applied, scale, _, _ = oracle[key[0]]
        new_beta = new_se = "NA"
        if beta != "NA":
            chi = (beta / se)**2
            new_beta, new_se = beta * scale, se * scale * math.sqrt(applied)
        adjusted = chi / applied
        p = math.erfc(math.sqrt(adjusted / 2))
        values = dict(BETA=beta, SE=se, CHI2=chi, ADJUSTED_BETA=new_beta, ADJUSTED_SE=new_se,
                      ADJUSTED_CHI2=adjusted, P=p, NEG_LOG10_P=-math.log10(p))
        for name, value in values.items():
            _check(row, name, value)
        status = row["Status"].upper()
        _require(status and not any(s in status for s in ("MISSING", "SKIP", "FAIL", "UNAVAILABLE")),
                 f"{key} unexpected status {status}")
    _require(not remaining, f"Missing {len(remaining)} target rows")


def validate(cmd, root):
    """Check 48 fits and 24 supplied intercepts in one CLI invocation."""
    root = Path(root).resolve()
    root.mkdir(parents=True, exist_ok=False)
    (models, panel, target), hashes, oracle, targets = _prepare(root)
    dest = root / "result"
    subprocess.run([*cmd, "--models", models, "--panel", panel, "--input", target, "--out", dest], check=True)
    _models(dest / "models.tsv", oracle)
    _adjusted(dest / "adjusted.tsv", oracle, targets)
    return dict(models=72, fitted=48, one_step=24, two_step=24, fixed=24,
                panel_rows=sum(v[3] for v in oracle.values()), step1_rows=sum(v[4] for v in oracle.values()),
                targets=len(targets), beta_se=288, chi_only=48, fixtures=hashes,
                inputs={p.name: _sha(p) for p in (models, panel, target)},
                outputs={name: _sha(dest / name) for name in ("models.tsv", "adjusted.tsv")})
