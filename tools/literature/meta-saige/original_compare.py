"""Compare every published chromosome 7 result cell, including missing calls and partial masks."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path

from original_run import CASES

FIXTURES = {
    "t2d-all": "GC_t2d_chr7_0.01_missense_lof_res_Rscript.txt",
    "ldl-all": "GC_LDL_chr7_only.txt",
    "t2d-gck": "test_trait_binary_chr7_GCK.txt",
    "ldl-npc1l1": "GC_LDL_chr7_only.txt",
    "t2d-gck-ancestry": "test_ancestry_multi_ancestry_chr7_GCK.txt",
    "t2d-gck-mac5": "col_co_val5_GCK.txt",
    "t2d-gck-mac15": "col_co_val15_GCK.txt",
}
HEADER = ["CHR", "GENE", "Group", "Pval", "MAC", "#Rare Variants", "#Ultra Rare Variants",
          "P-value of Collapsed Ultra Rare"]


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def table(path, gene=None):
    rows = {}
    with path.open() as stream:
        rr = csv.reader(stream, delimiter="\t")
        if next(rr) != HEADER:
            raise ValueError(f"unexpected header in {path}")
        for row in rr:
            if len(row) != len(HEADER):
                raise ValueError(f"bad row width in {path}")
            key = tuple(row[:3])
            if key in rows:
                raise ValueError(f"duplicate result in {path}: {key}")
            if gene is None or key[1] == gene:
                rows[key] = row
    if not rows:
        raise ValueError(f"no selected result in {path}")
    return rows


def numerical(direct, expected, pos):
    max_abs = max_log = 0.0
    abs_key = log_key = None
    counts = Counter()
    for key in sorted(expected.keys() & direct.keys()):
        a, b = direct[key][pos], expected[key][pos]
        counts["compared"] += 1
        if a == b:
            counts["identical_strings"] += 1
        if a in {"NA", "NaN"} or b in {"NA", "NaN"}:
            counts["missing_match" if a == b else "missing_disagreement"] += 1
            continue
        x, y = float(a), float(b)
        if not (0 <= x <= 1 and 0 <= y <= 1):
            raise ValueError(f"invalid probability for {key}: {a}, {b}")
        counts["numeric_pairs"] += 1
        delta = abs(x-y)
        if delta > max_abs:
            max_abs, abs_key = delta, key
        if x == 0 or y == 0:
            counts["both_zero" if x == y else "zero_disagreement"] += 1
        else:
            log_delta = abs(math.log10(x)-math.log10(y))
            if log_delta > max_log:
                max_log, log_key = log_delta, key
            if log_delta > 0.01:
                counts["abs_log10_difference_gt_0.01"] += 1
            if log_delta > 1.0:
                counts["abs_log10_difference_gt_1"] += 1
        if math.isclose(x,y,abs_tol=0,rel_tol=1e-6):
            counts["within_relative_1e_minus_6"] += 1
        if (x < 2.5e-6) != (y < 2.5e-6):
            counts["crosses_2.5e_minus_6"] += 1
    def worst(key):
        if key is not None:
            return dict(key=list(key), direct=direct[key][pos], archived=expected[key][pos])
    return dict(counts=counts, largest_absolute_difference=max_abs, worst_absolute=worst(abs_key),
                largest_absolute_log10_difference=max_log, worst_log10=worst(log_key))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--fixtures", type=Path, required=True, help="release extdata/test_output")
    p.add_argument("--direct", type=Path, required=True)
    p.add_argument("--packaged", type=Path, help="optional independent OmicsMatic runs")
    p.add_argument("--stock-control", type=Path, help="optional raw GCK result from the stock SKAT control")
    p.add_argument("--jar", type=Path, help="JAR used for packaged comparisons")
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if bool(a.packaged) != bool(a.jar):
        p.error("--packaged and --jar must be supplied together")
    report = {}
    for case, fixture in FIXTURES.items():
        subject = a.direct/case
        if (subject/"exit.txt").read_text().strip() != "0":
            raise ValueError(f"direct execution incomplete for {case}")
        direct_file, expected_file = subject/"results.tsv", a.fixtures/fixture
        direct = table(direct_file)
        expected = table(expected_file, "NPC1L1" if case == "ldl-npc1l1" else None)
        common = direct.keys() & expected.keys()
        count_differences = {HEADER[i]:sum(direct[k][i] != expected[k][i] for k in common) for i in (4,5,6)}
        genes = {k[1] for k in direct}
        mask_counts = Counter(k[1] for k in direct if k[2] != "Cauchy")
        mask_histogram = Counter(mask_counts[g] for g in genes)
        record = dict(trait=CASES[case][0], cohorts=CASES[case][2], selected_gene=CASES[case][1],
                      annotation_masks=CASES[case][5], maf_cutoffs=CASES[case][6],
                      collapse_mac=CASES[case][4], ancestry_codes=CASES[case][3],
                      direct_sha256=sha(direct_file), original_exit=0, fixture=fixture,
                      fixture_sha256=sha(expected_file), direct_rows=len(direct), archived_rows=len(expected),
                      direct_genes=len(genes), reportable_mask_rows=sum(mask_counts.values()),
                      mask_count_per_gene=dict(sorted(mask_histogram.items())),
                      no_mask_Cauchy={k[1]:v[3] for k,v in direct.items() if k[2]=="Cauchy" and not mask_counts[k[1]]},
                      direct_only_keys=[list(k) for k in sorted(direct.keys()-expected.keys())],
                      archived_only_keys=[list(k) for k in sorted(expected.keys()-direct.keys())],
                      same_key_order=list(direct)==list(expected), count_field_discrepancies=count_differences,
                      probability=numerical(direct,expected,3), collapsed_probability=numerical(direct,expected,7))
        if a.packaged:
            directory = a.packaged/case
            code = int((directory/"exit.txt").read_text())
            run = directory/"packaged"
            raw = next((run/f for f in ("upstream-results.tsv","results.tsv") if (run/f).is_file()), None)
            if raw is None:
                raise ValueError(f"packaged {case}: missing original raw output")
            record["packaged"] = dict(exit_code=code, raw=raw.name, raw_sha256=sha(raw),
                                      byte_identical_to_direct=raw.read_bytes()==direct_file.read_bytes())
            reportable = run/"results.tsv"
            masks_per_gene = len(CASES[case][5])*len(CASES[case][6])
            # Each raw mask in these public panels must itself be valid before counting it.
            good_masks = set()
            for k,row in direct.items():
                if k[2] == "Cauchy":
                    continue
                probability, mac, rare, ultra = float(row[3]), float(row[4]), int(row[5]), int(row[6])
                if not (0 <= probability <= 1 and mac > 0 and 0 <= ultra <= rare and rare > 0):
                    raise ValueError(f"unexpected invalid mask in chromosome 7 data: {k}")
                good_masks.add(k)
            complete = {k for k in direct if k[2] == "Cauchy" and mask_counts[k[1]] == masks_per_gene}
            admitted = table(reportable) if reportable.is_file() else {}
            raw_rows = table(raw)
            if list(raw_rows) != list(direct):
                raise ValueError(f"{case}: original and packaged result keys or order differ")
            differences = []
            for key,row in direct.items():
                new = raw_rows[key]
                if row[4:7] != new[4:7]:
                    raise ValueError(f"{case}: original and packaged count fields differ for {key}")
                for i in (3,7):
                    if row[i] == new[i]:
                        continue
                    if row[i] in {"NA","NaN"} or new[i] in {"NA","NaN"}:
                        raise ValueError(f"{case}: numeric and missing status differ for {key}")
                    differences.append(dict(key=key, column=HEADER[i], direct=row[i], packaged=new[i]))
                    if not math.isclose(float(row[i]),float(new[i]),rel_tol=1e-10,abs_tol=0):
                        raise ValueError(f"{case}: numeric replay outside relative 1e-10 tolerance for {key}")
            record["packaged"].update(ordered_keys_equal=True, count_fields_equal=True,
                                      numerical_relative_tolerance=1e-10, differing_fields=differences)
            if good_masks | complete != admitted.keys() or any(raw_rows[k] != row for k,row in admitted.items()):
                raise ValueError(f"{case}: reported group or combined tests differ from coverage")
            if code != (0 if good_masks else 2):
                raise ValueError(f"{case}: incorrect packaged exit {code}")
            record["packaged"].update(reportable_rows=len(admitted), source_rows_unchanged=True,
                                      admitted_mask_rows=len(good_masks), admitted_combined_rows=len(complete))
        report[case] = record
    result = dict(source_release="v1.0", packaged_jar_sha256=sha(a.jar) if a.jar else None, comparisons=report)
    if a.stock_control:
        stock = table(a.stock_control)
        original = table(a.direct/"t2d-gck/results.tsv")
        result["stock_SKAT_GCK_control"] = dict(
            original_sha256=sha(a.stock_control),
            stock_masks=[k[2] for k in stock if k[2] != "Cauchy"],
            absent_masks=[k[2] for k in original if k not in stock],
            stock_combined=stock[("7","GCK","Cauchy")][3],
            fork_combined=original[("7","GCK","Cauchy")][3])
    with a.out.open("x") as fd:
        json.dump(result,fd,indent=2,allow_nan=False)
        fd.write("\n")


if __name__ == "__main__":
    main()
