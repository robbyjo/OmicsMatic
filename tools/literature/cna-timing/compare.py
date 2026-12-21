#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare sequenza peaks, trajectory and focal with the pinned P042 public examples offline."""
import argparse
import csv
from decimal import Decimal
import hashlib
import io
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET
import zipfile


FETCH = Path(__file__).resolve().parents[3] / "docs/literature/sequenza/fetch.py"
TIMING = "Figure_5/timing_analysis.R"
FOCAL = "Figure_4/focal_amplifications.R"
SCRIPTS = {
    TIMING: "316b4aedf13760bde6095208d03dd8379725aaf942708072e736c133424a786b",
    FOCAL: "41ef986ddafe1a08ec99745cf88705f8903b18ff18a8ef9f4414b0a5bb1b31f4",
}
EXAMPLES = {"peaks": "df_amp.tsv", "trajectory": "df_trajectory.tsv", "focal": "df_focal.tsv"}
LIMIT = Decimal("1e-12")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(data):
    reader = csv.reader(io.StringIO(data.decode("utf-8")), delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(reader, [])
    require(header and len(set(header)) == len(header), "Empty or duplicate TSV header")
    return header, [dict(zip(header, row, strict=True)) for row in reader]


def sources(refs, fetch):
    pins = fetch["FILES"]
    report = {"revision": fetch["REV"], "scripts_sha256": SCRIPTS, "examples_sha256": {}}
    for name in ("P042.xml", "P042.zip"):
        url, expected = pins[name]
        require(fetch["digest"](refs / name) == expected, f"Restore the pinned {name}. SHA-256 mismatch.")
        report[name] = {"url": url, "sha256": expected}
    article = "".join(ET.parse(refs / "P042.xml").getroot().itertext())
    require(all(x in article for x in ("10.1038/s41586-025-09812-3", "SBS1 and SBS5",
                                       "but larger than 0.75", "segment with the maximum copy number")),
            "Check the P042 clock, point mutation and F-score Methods")
    examples = {}
    with zipfile.ZipFile(refs / "P042.zip") as archive:
        prefix = "breast_cancer-" + fetch["REV"] + "/"
        for name, digest in SCRIPTS.items():
            require(hashlib.sha256(archive.read(prefix + name)).hexdigest() == digest,
                    f"Check exact author script {name}")
        for name in (*EXAMPLES.values(), "df_sig_snv_proportion.tsv", "df_hrd.tsv", "df_gistic.tsv"):
            examples[name] = archive.read(prefix + "Example_data/" + name)
            report["examples_sha256"][name] = hashlib.sha256(examples[name]).hexdigest()
    return examples, report


def overlap(examples):
    def tumors(name):
        return {row["tumor_id"] for row in table(examples["df_" + name + ".tsv"])[1]}

    peaks, trajectories = tumors("amp"), tumors("trajectory")
    signatures, hrd = tumors("sig_snv_proportion"), tumors("hrd")
    columns, gistic = table(examples["df_gistic.tsv"])
    intervals = {(row["chrom"], row["start"], row["end"]) for row in gistic}
    matching = sum((row["chrom"], row["start"], row["end"]) in intervals
                   for row in table(examples["df_amp.tsv"])[1])
    counts = dict(peaks_with_signatures=len(peaks & signatures), peaks_with_gistic=len(peaks.intersection(columns)),
                  trajectory_with_signatures=len(trajectories & signatures), trajectory_with_hrd=len(trajectories & hrd),
                  peaks_with_trajectory=len(peaks & trajectories))
    require(not any(counts.values()) and matching == 2, "Check P042 example overlap and GISTIC coordinates")
    return dict(**counts, peak_intervals_found_in_gistic=matching)


def check(path, columns, expected, *, key=None):
    """Keep source identifiers private, including in discrepancy messages."""
    header, actual = table(path.read_bytes())
    require(header == columns.split(), f"Unexpected {path.name} header")
    require(len(actual) == len(expected), f"Unexpected {path.name} row count")
    if key:
        actual.sort(key=lambda row: tuple(row[k] for k in key))
        expected.sort(key=lambda row: tuple(str(row[header.index(k)]) for k in key))
    for i, (row, values) in enumerate(zip(actual, expected, strict=True), 1):
        for col, value in zip(header, values, strict=True):
            raw = row[col]
            if isinstance(value, Decimal):
                valid = abs(Decimal(raw) - value) <= LIMIT
            else:
                valid = raw == str(value)
            require(valid, f"Check {path.name} comparison row {i}, field {col}")


def peaks(dest, rows, *, descriptors=None):
    # Each public tumour contributes a single point in a single wide peak.
    expected = []
    threshold = Decimal("0.75")
    pre = paper_post = 0
    matched = []
    for r in rows:
        require(r["chrom"] == r["#CHROM"] and int(r["start"]) < int(r["POS"]) < int(r["end"]),
                "Point outside strict peak bounds")
        require(Decimal(r["vaf"]) == Decimal(r["format"].split(":")[2]), "Exported VAF mismatch")
        major, mut = Decimal(r["mean_majCN"]), Decimal(r["mutCN"])
        cutoff = major * threshold
        before, after = int(mut > cutoff), int(threshold < mut < cutoff)
        pre += before
        paper_post += after
        location = (r["chrom"], r["start"], r["end"])
        label = descriptors.get(location) if descriptors is not None else None
        if label is not None:
            matched.append(label)
        # The two matched descriptors each occur once. Neither tumour has a signature row.
        selection = (1, "NA", "NA", 0, "N_LE_30") if label is not None else (
            "NA", "NA", "NA", "NA", "NO_DESCRIPTOR")
        expected.append((label if label is not None else "NA", *location, r["tumor_id"], 1, major, cutoff,
                         before, 1 - before, before, after, 1 - before - after, "NA", "NA", "NA",
                         "NA", *selection))
    check(dest / "peaks.tsv", "Descriptor chrom start end tumor_id mutations meanCN cutoff pre post "
          "paper_pre paper_post paper_unclassified v3_1 pre_clocklike post_clocklike ratio n q10 q90 retained status",
          expected, key=("tumor_id",))
    require((pre, paper_post) == (4, 5), "Check the two mutation threshold interpretations")
    if descriptors is not None:
        require(len(matched) == len(set(matched)) == 2, "Check matched public descriptor frequencies")
        return dict(groups=len(rows), matched_descriptors=len(matched), n_le_30=len(matched),
                    no_descriptor=len(rows) - len(matched), missing_signatures=len(rows),
                    undefined_ratios=len(rows), retention_unavailable=len(rows) - len(matched), retained=0)
    return dict(mutations=len(rows), pre=pre, post=len(rows) - pre, paper_pre=pre, paper_post=paper_post,
                paper_unclassified=len(rows) - pre - paper_post, no_descriptor=len(rows), retention_unavailable=len(rows),
                discrepancy="Figure 5 lines 62-66 count all remaining mutations as post. "
                            "The Methods additionally require a value greater than 0.75 and below the cutoff.")


def trajectory(dest, rows):
    # All ten tumours are distinct. A zero range from one eligible segment is a
    # property of this small example, not a measured duration for the tumour.
    ordered, gaps, cumulative = [], [], []
    pre = post = eligible = 0
    for r in sorted(rows, key=lambda x: x["tumor_id"]):
        tid = r["tumor_id"]
        segment = f"{r['chrom']}:{r['start']}-{r['end']}"
        n, a, b = (int(r[field]) for field in ("n", "pre", "post"))
        early, late = Decimal(r["pre_clock"]), Decimal(r["post_clock"])
        ratio = Decimal(a) / n
        require(a + b == n and early + late > 0 and abs(ratio - early / (early + late)) <= LIMIT
                and abs(ratio - Decimal(r["ratio"])) <= LIMIT and r["segment"] == segment,
                "Check published trajectory counts, segment name and both clock ratios")
        pre += a
        post += b
        ordered.append((tid, r["chrom"], r["start"], r["end"], Decimal(r["majCN"]), Decimal(r["minCN"]),
                        n, a, b, early, late, ratio, segment))
        gained = int(r["majCN"]) >= 2
        include = gained and 0 < ratio < 1
        eligible += int(include)
        bounds = (ratio, ratio, Decimal(0)) if include else ("NA", "NA", "NA")
        gaps.append((tid, 1, int(include), *bounds, "NA", "NA"))
        if gained and n > 10:
            cumulative.extend([(tid, segment, ratio, ratio, 0), (tid, "NA", Decimal(1), ratio, 1)])
    check(dest / "trajectory.tsv", "tumor_id chrom start end majCN minCN n pre post pre_clock post_clock ratio segment",
          ordered)
    check(dest / "gaps.tsv", "tumor_id n_segments n_eligible min_ratio max_ratio gap hrd_prop hrd_bin",
          gaps, key=("tumor_id",))
    check(dest / "cumulative.tsv", "tumor_id segment ratio cumulative anchor", cumulative)
    require((pre, post, eligible, len(cumulative)) == (629, 1246, 9, 16), "Check trajectory eligibility")
    return dict(segments=len(rows), mutations=pre + post, pre=pre, post=post, ratios_checked=len(rows),
                single_segment_gaps=eligible, cumulative_segments=len(cumulative) // 2, anchors=len(cumulative) // 2,
                discrepancy="Methods cite SBS1 and SBS5. Figure 5 lines 66 and 140 use SBS1 alone. "
                            "A common positive multiplier cancels, so the ratios cannot identify that multiplier.")


def focal(dest, rows):
    # Each example tile has one tumour. Without all segments a maximum is proven
    # only if an observed ratio reaches the upper bound in these multi-segment rows.
    require(len({r["segment"] for r in rows}) == len(rows), "Duplicate example tile")
    tiles, contributions = [], []
    differences = unavailable = 0
    for row in rows:
        if int(row["n_segments"]) <= 1:
            continue
        chrom, start, end = re.split("[:-]", row["segment"])
        narrow = Decimal(row["narrowest_width"])
        highest = Decimal(row["highest_majCN"]) * 1_000_000
        script = Decimal(row["narrowest_majCN"]) * 1_000_000 / narrow
        prose = highest / Decimal(row["highest_width"])
        require(int(row["n_segments"]) >= 3, "Check maximum-ratio identifiability for this example")
        upper = highest / narrow
        known = max(script, prose) == upper
        equation = upper if known else "NA"
        differences += int(script != prose)
        unavailable += int(not known)
        tiles.append((chrom, start, end, 1, script, prose, equation))
        contributions.append((row["tumor_id"], row["segment"], Decimal(row["narrowest_width"]),
                              Decimal(row["narrowest_majCN"]), Decimal(row["narrowest_minCN"]),
                              Decimal(row["highest_width"]), Decimal(row["highest_majCN"]),
                              Decimal(row["highest_minCN"]), row["n_segments"], script, prose, equation))
    check(dest / "focal.tsv", "chrom start end n_tumors script_score highest_score max_ratio_score",
          tiles, key=("chrom", "start", "end"))
    check(dest / "contributions.tsv", "tumor_id segment narrowest_width narrowest_majCN narrowest_minCN "
          "highest_width highest_majCN highest_minCN n_segments script_ratio highest_ratio max_ratio",
          contributions, key=("tumor_id",))
    require((len(tiles), differences, unavailable) == (3, 2, 2), "Check public multi-segment summaries")
    return dict(input_tiles=len(rows), scored_tiles=len(tiles), single_segment_exclusions=len(rows) - len(tiles),
                different_highest_scores=differences, unavailable_max_ratios=unavailable,
                discrepancy="Figure 4 lines 73-83 use the narrowest segment. The Methods describe the "
                            "highest copy number, while the equation maximizes copy number divided by width. "
                            "Scores here use width in Mb. No cohort or centromere filters were available.")


def run(args, work, mode, example, compare, *, extra=()):
    _, rows = table(example)
    require(len(rows) == len({r["tumor_id"] for r in rows}) == 10, f"Check {mode} source counts")
    path, dest = work / EXAMPLES[mode], work / mode
    path.write_bytes(example)
    command = [args.java, "-jar", args.jar, "sequenza", mode, "--input", path, "--out", dest]
    for flag, name, data in extra:
        (work / name).write_bytes(data)
        command.extend([flag, work / name])
    command.extend(["--no-config", "--no-log"])
    proc = subprocess.run(command, cwd=work, timeout=180, capture_output=True)
    if proc.returncode == 3:
        raise FileNotFoundError(f"sequenza {mode} reported missing prerequisites")
    require(proc.returncode == 0, f"sequenza {mode} exited {proc.returncode}. Check the JAR and reference versions.")
    require(path.read_bytes() == example, f"{mode} modified its input")
    for _, name, data in extra:
        require((work / name).read_bytes() == data, f"{mode} modified {name}")
    try:
        return compare(dest, rows)
    except FileNotFoundError as exc:
        raise ValueError(f"Missing sequenza {mode} output. Check the JAR version.") from exc


def joined_peaks(args, work, examples):
    # Use the exact same annotated mutations, with the two original lookup tables.
    # overlap() checked the empty signature intersection before any Java invocation.
    labels = table(examples["df_gistic.tsv"])[1]
    descriptors = {(r["chrom"], r["start"], r["end"]): r["Descriptor"] for r in labels}
    require(len(descriptors) == len(labels), "Duplicate public descriptor coordinates")
    work.mkdir()
    return run(args, work, "peaks", examples[EXAMPLES["peaks"]],
               lambda dest, rows: peaks(dest, rows, descriptors=descriptors),
               extra=(("--descriptors", "df_gistic.tsv", examples["df_gistic.tsv"]),
                      ("--signatures", "df_sig_snv_proportion.tsv", examples["df_sig_snv_proportion.tsv"])))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("refs", "java", "jar", "out"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--examples", type=Path, help="Optional new private directory for three original TSVs")
    args = parser.parse_args()
    for path in (args.out, args.examples):
        if path is not None:
            require(path.parent.is_dir() and not path.exists() and not path.is_symlink(),
                    "Use new output paths under existing writable directories.")
    require(args.examples is None or args.examples.resolve() != args.out.resolve(),
            "Use distinct paths for --out and --examples.")
    args.jar = args.jar.resolve(strict=True)
    args.java = args.java.resolve(strict=True)
    fetch = runpy.run_path(str(FETCH))
    digest = fetch["digest"]
    examples, provenance = sources(args.refs, fetch)
    report = dict(status="PASS", paper="P042", jar_sha256=digest(args.jar), sources=provenance,
                  absolute_tolerance=float(LIMIT), overlap=overlap(examples),
                  scope="Public examples only. No raw variant calls, full tumour histories or cohort comparisons.")
    with TemporaryDirectory(prefix="cna-timing-") as tmp:
        work = Path(tmp)
        for mode, verify in (("peaks", peaks), ("trajectory", trajectory), ("focal", focal)):
            report[mode] = run(args, work, mode, examples[EXAMPLES[mode]], verify)
        report["peaks_joined"] = joined_peaks(args, work / "joined", examples)
        require(digest(args.jar) == report["jar_sha256"], "JAR changed during comparison")
        for name in ("P042.xml", "P042.zip"):
            require(digest(args.refs / name) == provenance[name]["sha256"], f"{name} changed during comparison")
    if args.examples is not None:
        args.examples.mkdir(mode=0o700)
        for name in EXAMPLES.values():
            with (args.examples / name).open("xb") as stream:
                stream.write(examples[name])
    with args.out.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, sort_keys=True, indent=2, allow_nan=False)
        stream.write("\n")
    print("PASS. Checked P042 mutation calls, trajectory summaries and focal scores.")
    print("WARNING. Review the three Methods discrepancies and unavailable inputs in the report. "
          "Keep any extracted example TSVs private.", file=sys.stderr)


if __name__ == "__main__":
    try:
        main()
    except FileNotFoundError as exc:
        print("SKIP3. Restore P042.zip and P042.xml under --refs and verify --java and --jar.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, ArithmeticError, csv.Error, ET.ParseError, zipfile.BadZipFile,
            subprocess.SubprocessError) as exc:
        print("FAIL2. Check source hashes, JAR version and fresh output paths.", exc, file=sys.stderr)
        sys.exit(2)
