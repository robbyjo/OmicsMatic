#!/usr/bin/env python3
"""Check completed P192 and P193 population-reference runs, independently of the paper figures."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import sys
from xml.etree.ElementTree import ParseError

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from haploview_study_compare import group

POPULATIONS = {"ALL", "AFR", "AMR", "EAS", "EUR", "SAS"}
GROUPS = {"P192": {"FIN-male", "GBR-male", "FIN-all", "GBR-all"},
          "P193": POPULATIONS, "P193-S2": POPULATIONS}


def audit(panel):
    markers = {}
    with (panel / "panel.vcf").open() as vc:
        for line in vc:
            if line.startswith("#"):
                continue
            fields = line.rstrip().split("\t")
            gt = fields[9:]
            if any(g not in ("0|0", "0|1", "1|0", "1|1") for g in gt):
                raise ValueError(f"{panel.name} requires complete phased biallelic SNPs")
            if fields[2] in markers:
                raise ValueError(f"Duplicate marker in {panel.name}")
            markers[fields[2]] = [int(x) for g in gt for x in (g[0], g[2])]
    expected = {frozenset(pair) for pair in itertools.combinations(markers, 2)}
    errors = []
    with (panel / "native-phased/pairs.LD").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            a, b = r["L1"], r["L2"]
            key = frozenset((a, b))
            if key not in expected:
                raise ValueError(f"Unexpected or repeated pair in {panel.name}")
            expected.remove(key)
            x, y = markers[a], markers[b]
            n = len(x)
            nx, ny = sum(x), sum(y)
            nxy = sum(i * j for i, j in zip(x, y))
            if not (0 < nx < n and 0 < ny < n and len(y) == n):
                raise ValueError(f"Monomorphic marker or unequal sample counts in {panel.name}")
            # Phi squared, computed directly from phased chromosome-copy counts.
            value = (n * nxy - nx * ny) ** 2 / (nx * ny * (n - nx) * (n - ny))
            errors.append(abs(value - float(r["r^2"])))
    if expected or not all(map(math.isfinite, errors)):
        raise ValueError(f"Missing or invalid pairs in {panel.name}")
    return {"phased_pairs": len(errors), "max_abs_delta": max(errors),
            "beyond_three_decimal_rounding": sum(d > 0.000500001 for d in errors)}


def verify(stage):
    if not __debug__:
        raise ValueError("Run without Python optimization to enable all SVG checks.")
    panels = json.loads((stage / "panel-summary.json").read_text(encoding="utf-8"))
    panels.update(json.loads((stage / "supplement-panel-summary.json").read_text(encoding="utf-8")))
    results = {}
    for paper, names in GROUPS.items():
        groups = panels[paper]["groups"]
        if set(groups) != names:
            raise ValueError(f"Unexpected groups in {paper}")
        for name in sorted(names):
            panel = stage / "study" / paper / name
            # The existing comparison checks native and adapter status, complete LD tables
            # and the original vector plot. It does not use any protected cohort genotype.
            snapshot = group(panel, groups[name])
            calculated = audit(panel)
            if calculated["beyond_three_decimal_rounding"]:
                raise ValueError(f"{paper}/{name} exceeds phased r² rounding tolerance.")
            expected = calculated["phased_pairs"]
            for phase in ("phased", "unphased"):
                one = snapshot[phase]
                for key in ("pairs", "native_equal_pairs", "adapter_equal_pairs",
                            "map_cells", "map_stock_svg_fills_equal", "map_stock_svg_labels_equal"):
                    if one[key] != expected:
                        raise ValueError(f"{paper}/{name} {phase} {key} differs from {expected}")
            results[f"{paper}/{name}"] = {"independent": calculated, "comparison": snapshot}
    total = sum(x["independent"]["phased_pairs"] for x in results.values())
    if total != 6384:
        raise ValueError(f"Unexpected pair count {total}. Restore the specified population release.")
    return {"scope": "Public Phase 3 GRCh38 population comparisons. No study cohort genotypes.",
            "groups": len(results), "phased_pairs": total, "ld_rows_both_phase_modes": 2 * total,
            "max_abs_delta_from_phased_counts": max(x["independent"]["max_abs_delta"] for x in results.values()),
            "panels": results}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage", type=Path, required=True, help="completed haploview_study_run.py directory")
    ap.add_argument("--out", type=Path, required=True, help="new aggregate JSON file")
    args = ap.parse_args()
    if args.out.exists():
        raise ValueError("Supply a new output filename.")
    result = verify(args.stage)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS. Matched 12,768 LD rows and map cells. Checked 6,384 phased r² values directly.")


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print(f"SKIP3. Missing input. Restore all prepared panels and completed runs. {exc}", file=sys.stderr)
        sys.exit(3)
    except (AssertionError, IndexError, KeyError, ValueError, OSError, ParseError) as exc:
        print(f"FAIL2. {exc} Check panel membership, phase and plot outputs before retrying.", file=sys.stderr)
        sys.exit(2)
