# SPDX-License-Identifier: GPL-3.0-or-later
"""R019. Check numerical ensemble controls and summary calculations. No caller execution."""
import argparse
from bisect import bisect_right
from collections import Counter
import csv
from decimal import Decimal
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

ORG = "https://raw.githubusercontent.com/kbolton-lab/"
ARCH = ORG+"ArCH/8578d6c0763022cc900ac7966e455b013d726e26/"
STUDY = ORG+"PARPCarbo_CH/a2023efc2d0cf73ba67271f7b58673febd577997/"
FILES = {
    "article": ("https://pmc-oa-opendata.s3.amazonaws.com/PMC13649601.1/PMC13649601.1.xml",
                "e8f826d412f1983e79fb11827fb78f81e8d2499e951ffd4dcd5a3202e17d4709"),
    "guide": (ARCH+"README.md", "d72762627c256b6e6d3242de555ad488cf4b11e3013e50fc6e535cea316fa811"),
    "combine": (ARCH+"R_Docker/combine/ArCHCombine.R",
                "45f896b3620850737cb69680256c46584cf9b2c5484f640a9a91f4dbe94e8fbe"),
    "post": (ARCH+"R_Docker/post_pipeline/ArCHPostPipeline.R",
             "5413d2d534f5449904a3206f149df3d45c5155f167637e0ba714b79f74593422"),
    "figure": (STUDY+"PARPiCarbo_CH.Rmd",
               "41501aa6a64e2e14ef70379bc8f4e533cf8230a8c672cc2ae0061900d41c99a6"),
    "measurements": (STUDY+"data/parp_carbo_df.minimum.tsv",
                     "e6388bc68ba2fedae3d734d0b2dd9d8bde6e1d3299a587708d69c194662d3c52"),
    "pairs": (STUDY+"data/timepoints.minimum.csv",
              "3d2a7a2d10638c3e5ccc07432962b1d06dc609762404398da6e47f4ee4625099"),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(key):
    url, digest = FILES[key]
    with urlopen(url, timeout=75) as f:
        data = f.read(4_000_000)
    require(sha256(data).hexdigest() == digest, f"Unexpected SHA-256 of {key}")
    return data.decode("utf-8-sig")


def source_rules():
    for key, snippets in {
        "article": ["ArCH v2.2.0", "0.2% VAF", "50% of mutations"],
        "guide": ["ArCHPostPipeline.R", "2.114164905e-6"],
        "combine": ["2.114164905e-6", "average_AF >= 0.001", "pon_af_zscore >= 1.96", "<= opt$p_value"],
        "post": ["<= 2.1e-6", "average_AD > 5", "average_AD > 10", "median_AF >= 0.35",
                 "nsamples < count_threshold", "nsamples > bb_count_threshold"],
        "figure": ["fig2b", "average_AF >= 0.002", 'whereincycle == "pre"', "group_by(Gene, vaf_bin)"],
    }.items():
        text = fetch(key)
        for snippet in snippets:
            require(snippet in text, f"Missing {snippet} in {key}")


def write(path, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def invoke(root, args, op, file, status=0):
    tag = op+str(status)
    cmd = [args.java.resolve(), "-Xmx192m", "-jar", args.jar.resolve(), "blood-ensemble", op,
           "--input", file, "--out", tag, "--no-config", "--no-log"]
    p = subprocess.run(cmd, cwd=root, capture_output=True, text=True, errors="replace", timeout=120)
    dest = root/tag
    require(p.returncode == status, f"{tag} returned {p.returncode}\n{p.stdout}\n{p.stderr}")
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == status, "status mismatch")
    if status:
        marker = {2: "FAIL2", 3: "SKIP3"}[status]
        require(marker in p.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf8"), "diagnostics")
        require(not list(dest.glob("*.tsv")), "partial result")
        return
    with (dest/(op+".tsv")).open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with (dest/"summary.tsv").open(encoding="utf8", newline="") as f:
        summary = {r["metric"]: int(r["count"]) for r in csv.DictReader(f, delimiter="\t")}
    return rows, summary


def check_figure(root, args):
    # Recompute Figure 2b with decimal bins and only opaque group aliases in Java.
    levels = ["0.2-0.5% VAF", "0.5-1% VAF", "1-5% VAF", ">=5% VAF"]
    limits = list(map(Decimal, ("0.002", "0.005", "0.01", "0.05")))
    groups = {}
    matrix, totals, all_bins = Counter(), Counter(), Counter()
    cells = [["id", "group_id", "stage", "average_AF"]]
    for i, r in enumerate(csv.DictReader(StringIO(fetch("measurements")), delimiter="\t")):
        gene, af = r["Gene"], r["average_AF"]
        group = "NA" if gene in ("NA", "") else groups.setdefault(gene, f"g{len(groups)}")
        stage = "pre" if r["whereincycle"] == "pre" else "other"
        cells.append([i, group, stage, af or "NA"])
        if group != "NA" and stage == "pre" and af not in ("", "NA"):
            pos = bisect_right(limits, Decimal(af))-1
            if pos >= 0:
                matrix[group, levels[pos]] += 1
                totals[group] += 1
                all_bins[levels[pos]] += 1
    write(root/"summary-input.tsv", cells)
    rows, summary = invoke(root, args, "bins", "summary-input.tsv")
    require([all_bins[label] for label in levels] == [495, 197, 198, 75], "pre-therapy range totals")
    require(summary["rows"] == 2758 and summary["groups"] == 9 and summary["included"] == 965, "figure cohort")
    expected = {(g, b) for g in totals for b in levels}
    for r in rows:
        g, b = r["group_id"], r["bin"]
        expected.remove((g, b))
        require(int(r["count"]) == matrix[g, b] and int(r["total"]) == totals[g], "cell count")
        require(abs(float(r["percentage"])-100*matrix[g, b]/totals[g]) <= 1e-12, "percentage")
    require(not expected, "missing cell")
    return dict(summary=summary, totals=all_bins, matched_group_bins=len(rows),
                smallest_bin_percentage=100*495/965)


def finite(s):
    return s not in ("NA", "", "#NAME?") and math.isfinite(float(s))


def check_growth(root, args):
    # Compare both availability and finite numerical values with published columns.
    published = list(csv.DictReader(StringIO(fetch("pairs"))))
    fields = ["preVAF", "postVAF", "change_in_days"]
    write(root/"pairs.tsv", [["id", *fields]]+[[i, *(r[k] for k in fields)] for i, r in enumerate(published)])
    rows, summary = invoke(root, args, "growth", "pairs.tsv")
    require(summary["rows"] == len(rows) == len(published) == 1391, "growth denominator")
    require(summary["strictly_above"] == 773 and summary["zero"] == 81, "boundary and zero totals")
    unavailable = Counter(r["growth_rate"] for r in published if not finite(r["growth_rate"]))
    require(unavailable == {"Inf": 65, "#NAME?": 14, "": 2}, "published nonnumeric growth")
    report = dict(summary=summary, unavailable_in_public_table=unavailable)
    for field, source, n, discrepant in [("per_day", "growth_rate", 1310, 17),
                                         ("sensitivity_per_day", "growth_rate_sensitivity", 799, 12)]:
        error = []
        for i, (r, ref) in enumerate(zip(rows, published)):
            require(int(r["id"]) == i, "order")
            require(finite(r[field]) == finite(ref[source]), "availability")
            if finite(r[field]):
                observed = float(r[field])
                ratio = float(ref["postVAF"])/float(ref["preVAF"])
                require(abs(observed-math.log(ratio)/float(ref["change_in_days"])) < 1e-15, "log ratio")
                error.append(abs(observed-float(ref[source])))
        large = sum(e > 1e-8 for e in error)
        require(len(error) == n and max(error) < 5e-8 and large == discrepant, "published rate difference")
        report[field] = dict(finite=n, above_1e_8=large, max_abs_difference=round(max(error), 15))
    return report


def check_controls(root, args):
    # Hand calculated from the pinned expressions, independent of Java's generated schema.
    fields = ("subject_id sample_id event_id PONvafmean PONvafstd ch_pd synonymous n.HGVSc CosmicCount "
              "recurrence_exception long_indel_pass bcbio_pass di_tri_vard_pass long100_indel_pass").split()
    fields += ["FP_Filter_"+k for k in "DETP20 MMQS100 MMQSD50 NRC PB10 RLD25 MVC4 SB1".split()]
    fields += [metric+"_"+caller for caller in ("Mutect", "Lofreq", "Vardict")
               for metric in ("status", "gt_AF", "gt_AD_alt", "AltFwd", "AltRev", "pon_pvalue")]
    tests, expected = [fields], []

    def add(subject, event, reason="NA", **updates):
        default = [subject, len(tests), event, 0, 0.0001, 1, 0, 0, 0, 0, 1, 1, 1, 1]
        default += [0]*8 + ["PASS", .01, 5, 1, 4, 2.1e-6]+["NA"]*12
        record = dict(zip(fields, default))
        require(set(updates) <= record.keys(), "control fields")
        record.update(updates)
        tests.append(list(record.values()))
        expected.append(reason)

    add(0, "split", gt_AF_Mutect=.0005, gt_AD_alt_Mutect=4, status_Lofreq="FILTERED", gt_AF_Lofreq=.0015,
        gt_AD_alt_Lofreq=20, AltFwd_Lofreq=19, AltRev_Lofreq=1)
    add(0, "no_p", "combine_pon", pon_pvalue_Mutect="NA")
    add(0, "post", "post_pon", pon_pvalue_Mutect=2.11e-6)
    add(0, "solo", "mutect_only_low", gt_AF_Mutect=.00999)
    add(0, "depth", FP_Filter_MVC4=1)
    add(0, "depth2", "MVC4", FP_Filter_MVC4=1, gt_AD_alt_Mutect=6)
    add(0, "too_low", "panel_z", PONvafstd=.01)
    add(0, "none", "no_PASS", status_Mutect="FILTERED")
    for i in range(5):
        add(i, "shared", "NA" if i == 0 else "recurrent", recurrence_exception=1,
            gt_AF_Mutect=.05 if i == 0 else .049, CosmicCount=51)
        add(i, "limited", "limited_support", recurrence_exception=1, gt_AF_Mutect=.05, CosmicCount=50)
        add(1, "repeat", gt_AF_Mutect=.4)
    for i in (5, 6):
        add(i, "median", "high_median_unreported", gt_AF_Mutect=.3 if i == 5 else .4)
    write(root/"controls.tsv", tests)
    rows, summary = invoke(root, args, "review", "controls.tsv")
    require([r["first_exclusion"] for r in rows] == expected, "numerical review outcomes")
    require(float(rows[0]["average_AF"]) == .001 and float(rows[0]["average_AD"]) == 12, "caller means")
    require(summary["subjects_after_median"] == 5 and summary["after_recurrence"] == 8, "cohort review")
    invoke(root, args, "review", "absent.tsv", 3)
    invoke(root, args, "review", "pairs.tsv", 2)
    return dict(synthetic=summary, invalid=2, missing=3)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out requires a new file")
    source_rules()
    with TemporaryDirectory(dir=args.source) as folder:
        root = Path(folder)
        report = dict(figure_2b=check_figure(root, args), growth=check_growth(root, args),
                      controls=check_controls(root, args))
    report.update(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(),
                  upstream_sha256={key: value[1] for key, value in FILES.items()})
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
