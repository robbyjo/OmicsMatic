# SPDX-License-Identifier: GPL-3.0-or-later
"""Check every result, exclusion and selection against numeric results() contrasts."""
import argparse
import json
import math
from pathlib import Path
from verify import execute, rows

CASES = ("pair", "average", "equivalence", "joint", "negative", "unit", "interaction",
         "difference", "zero", "zero_less", "same_sign", "paired")


def compare(data, dest, cfg):
    n = int(cfg["n"])
    alpha = float(cfg["alpha"])
    left, right = rows(data / "expected.tsv"), rows(dest / "results.tsv")
    fields = next(left)
    if fields != next(right) or len(fields) != 7:
        raise ValueError("Unexpected result columns")
    hits, ids = [], []
    audit = rows(dest / "audit.tsv")
    header = next(audit)
    maxima = dict.fromkeys(fields[1:], 0.)
    retries = masked = filtered = missing = 0
    for ref, actual, state in zip(left, right, audit, strict=True):
        info = dict(zip(header, state, strict=True))
        gene = ref[0]
        if actual[0] != gene or info["gene"] != gene:
            raise ValueError(f"Row mismatch for {gene}")
        ids.append(gene)
        for col, a, b in zip(fields[1:], ref[1:], actual[1:], strict=True):
            if a == b == "NA":
                continue
            x, y = float(a), float(b)
            if not (math.isfinite(x) and math.isfinite(y)) or abs(x-y) > 1e-8 * max(1, abs(x)):
                raise ValueError(f"{dest.name} {gene} {col}: expected {a}, got {b}")
            maxima[col] = max(maxima[col], abs(x-y))
        if ref[-1] != "NA" and float(ref[-1]) < alpha:
            hits.append(gene)
        status = "zero" if ref[1] == "0" else "cooks" if ref[-2] == "NA" else "tested"
        drop = ref[-2] != "NA" and ref[-1] == "NA"
        if info["status"] != status or info["filtered"] != str(drop).lower():
            raise ValueError(f"Exclusion mismatch for {gene}")
        retries += int(info["full_retry"] == "true")
        masked += int(status == "cooks")
        missing += int(status == "zero")
        filtered += int(drop)
    if len(ids) != n or len(set(ids)) != n:
        raise ValueError("Wrong family size or duplicate identifiers")
    selected = rows(dest / "selected.tsv")
    if next(selected) != fields or [r[0] for r in selected] != hits:
        raise ValueError("Selected identifiers differ")
    zeroed = list(rows(data / "zeroed.tsv"))
    if list(rows(dest / "contrast-zeros.tsv")) != zeroed:
        raise ValueError("Numeric zero rule differs")
    recorded = rows(dest / "contrast.tsv")
    requested = rows(data / "contrast.tsv")
    if next(requested) != next(recorded):
        raise ValueError("Weight header differs")
    for (name, x), (label, y) in zip(requested, recorded, strict=True):
        if name != label or float(x) != float(y):
            raise ValueError("Saved contrast differs")
    if len(zeroed) > 1 and "contrast-zeros.tsv" not in (dest / "WARNINGS.md").read_text(encoding="utf8"):
        raise ValueError("Missing contrast warning")
    return dict(rows=n, all_zero=missing, cooks=masked, filtered=filtered, selected=len(hits),
                zeroed=len(zeroed)-1, retries=retries, max_abs_error=maxima)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("controls", "out", "jar"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--java", default="java")
    opt = parser.parse_args()
    opt.out.mkdir()
    command = [opt.java, "-Xmx3g", "-jar", opt.jar, "deseq2-tools", "fit", "--no-config", "--no-log"]
    report = {}
    for name in CASES:
        data = opt.controls / name
        header, values = rows(data / "settings.tsv")
        cfg = dict(zip(header, values, strict=True))
        args = ["--lfc-threshold", cfg["threshold"], "--alternative", cfg["alt"]]
        for key in ("minmu", "alpha", "filtering", "cooks"):
            args.extend(["--"+key, cfg[key].lower()])
        for key in ("design", "counts", "contrast", "dispersions", "size-factors", "normalization-factors"):
            path = data / (key+".tsv")
            if path.exists():
                args.extend(["--"+key, path])
        dest = opt.out / name
        execute(command, args, dest)
        report[name] = compare(data, dest, cfg)
        print(name, report[name]["rows"], report[name]["selected"], flush=True)
    if report["paired"]["rows"] != 12353 or report["paired"]["selected"] != 1048:
        raise ValueError("Unexpected GSE50760 family size or selection")
    if report["zero"]["zeroed"] != 1 or report["zero_less"]["zeroed"] != 1 or report["same_sign"]["zeroed"]:
        raise ValueError("Special zero cases were not exercised")
    with (opt.out / "comparison.json").open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
