"""Combine qualified source, native, archive and printed-figure evidence for P046."""
import argparse
import csv
import io
import itertools
import hashlib
import json
from pathlib import Path


RECEIPTS = (
    "LOCAL-VALIDATION", "P046-FIGURE", "P046-STUDY", "P046-CONTACT-REFERENCES",
    "NATIVE-VALIDATION", "ORIGINAL-VALIDATION", "ORIGINAL-STUDY-ARCHIVES",
    "ORIGINAL-BENCHMARK-REFERENCE", "ORIGINAL-METHOD-ARCHIVE", "P046-GROUPS", "P046-FIGURE-THRESHOLDS",
    "P046-FIGURE-COMPARISON", "ANCHOR-VALIDATION", "PUBLISHED-BENCHMARK",
    "PREPARATION-QC-ARCHIVE", "NATIVE-BENCHMARK-ARCHIVE", "ORIGINAL-RUNTIME-COMPARISON",
    "PREPARATION-FIT", "PREPARATION-ARCHIVE", "NATIVE-STUDY-SCORES-ARCHIVE",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def qualify(directory):
    data = {}
    hashes = {}
    for name in RECEIPTS:
        # Git stores these text files using LF, including on Windows checkouts using CRLF.
        content = (directory / (name + ".json")).read_bytes().replace(b"\r\n", b"\n")
        data[name] = json.loads(content)
        hashes[name + ".json"] = hashlib.sha256(content).hexdigest()
    roster_bytes = (directory / "P046-LIBRARIES.tsv").read_bytes().replace(b"\r\n", b"\n")
    roster = list(csv.DictReader(io.StringIO(roster_bytes.decode()), delimiter="\t"))
    specimens = {r["published_library"]:{i.strip() for i in r["individuals"].split(",")} for r in roster}
    cell_types = {r["published_library"]:r["figure_label"].rsplit("_R", 1)[0] for r in roster}
    overlap = {"within":0, "between":0}
    for first,second in itertools.combinations(specimens, 2):
        if specimens[first] & specimens[second]:
            overlap["within" if cell_types[first] == cell_types[second] else "between"] += 1
    n_specimens = len(set.union(*specimens.values()))
    roster_digest = hashlib.sha256(roster_bytes).hexdigest()
    require(len(specimens) == 12 and n_specimens == 8 and {lib for lib in specimens if len(specimens[lib]) > 1} == {"IJ361"}
            and overlap == {"within":0, "between":6} and roster_digest == data["P046-FIGURE"]["library_table_sha256"],
            "Roster or shared-specimen structure changed")
    hashes["P046-LIBRARIES.tsv"] = roster_digest
    local, original, native = (data[k] for k in ("LOCAL-VALIDATION", "ORIGINAL-VALIDATION", "NATIVE-VALIDATION"))
    require(all(d["status"] == "PASS" and d["jar_sha256"] == local["jar_sha256"]
                for d in (local, original, native)), "Qualification needs the same tested JAR in all three records")
    qc = data["PREPARATION-QC-ARCHIVE"]
    benchmark = data["NATIVE-BENCHMARK-ARCHIVE"]
    require(qc["status"] == "PASS" and qc["all_members_read_back"] and qc["members"] and
            benchmark["status"] == "PASS" and benchmark["full_member_readback"] and len(benchmark["members"]) == 9,
            "Scientific preparation and benchmark archives are incomplete")
    depth = original["depth_matched_autosomes"]
    scored = native["cases"]["human-depth-matched"]
    archives = data["ORIGINAL-STUDY-ARCHIVES"]
    groups = data["P046-GROUPS"]["depth_matched"]
    compare = groups["reference_comparison"]
    require(archives["status"] == "PASS" and archives["original_archives"] == 15
            and archives["all_original_and_native_members_read_back"] and len(archives["per_library"]) == 12,
            "Expected fully verified original and native result archives")
    require(archives["original_score_sha256"] == depth["score_table_sha256"] == compare["reference_input_sha256"]
            and archives["native_score_sha256"] == groups["input_scores_sha256"],
            "Cross-checkers used different score tables")
    require(depth["chromosomes"] == scored["chromosomes"] == compare["chromosome_count"] == 22
            and depth["samples"] == 12 and depth["pairs"] == scored["sample_pairs"] == 66
            and depth["scores"] == archives["scores"] == scored["compared_scc"] == 1452
            and scored["compared_strata_reconstructions"] == 290400
            and depth["normalization_fits"] == 528 and depth["anchor_bins"] == 31045
            and scored["h"] == scored["original_selected_h"] == int(depth["tuning"]["smooth"]) == 6,
            "Incomplete coverage of depth matching, training, normalization or scoring")
    require(archives["maximum_absolute_score_difference"] <= 1e-10 and
            scored["maximum_absolute_scc_difference"] <= 1e-10 and compare["all_threshold_counts_match"]
            and archives["threshold_disagreements"] == 0, "Original and native scores or threshold counts differ")
    for name, count in (("within", 264), ("between", 1188)):
        require(groups["groups"][name]["chromosome_scores"]["count"] == archives["groups"][name]["count"] == count
                and compare["maximum_absolute_summary_difference"][name] <= 1e-10, "Incomplete group comparison")
    figure = data["P046-FIGURE-COMPARISON"]
    require(figure["scores_sha256"] == archives["native_score_sha256"] and figure["pair_count"] == 66
            and figure["threshold"] == 0.9 and figure["chromosome_count"] == 22,
            "Printed classes and score tables refer to different comparisons")
    figure_counts = {}
    for agg, strata in figure["counts_by_figure_class_then_reconstructed_class"].items():
        matched = sum(group[k][k] for group in strata.values() for k in ("below", "above"))
        unresolved = sum(sum(group["indeterminate"].values()) for group in strata.values())
        require(matched == 41 and unresolved == 22, "Printed heatmap comparison differs: " + agg)
        figure_counts[agg] = dict(classified=66-unresolved, agreed=matched, differed=66-unresolved-matched,
                                  indeterminate=unresolved)
    summary = (f"Native Java and the original R workflow agreed on all 1,452 chromosome-level concordance scores "
               f"for 66 pairs of developing human cortex libraries across 22 autosomes. The maximum absolute "
               f"difference was {archives['maximum_absolute_score_difference']:.3g}. Both selected a smoothing "
               "half-width of six bins. Reconstructed pair means agreed with 41 of 44 readable threshold classes "
               "in Extended Data Fig. 1f. The other 22 printed classes were indeterminate.")
    return dict(status="PASS", paper_id="P046", jar_sha256=local["jar_sha256"], source_commit=original["source_commit"],
                qualified_scope=("Java maps peak intervals to anchor bins and computes fixed or trained HPRep scores. "
                                 "The upstream adapter runs the original positive-Poisson normalization and R scoring."),
                summary=summary, depth_matching="Ten million eligible contacts per library from a reproducible draw.",
                depth_matched=dict(chromosomes=22, libraries=12, named_specimens=n_specimens, shared_specimen_library_pairs=overlap, library_pairs=66,
                                   max_absolute_score_difference=archives["maximum_absolute_score_difference"],
                                   scores=1452, smoothing_half_width_bins=6, threshold_disagreements=0,
                                   within_type_chromosome_scores=264, between_type_chromosome_scores=1188),
                figure_comparison_at_0_9=figure_counts,
                study_limits=("The authors' exact random draw, HPRep release, smoothing seed, normalized inputs, "
                              "numerical heatmap matrix and chromosome aggregation are unavailable. Several libraries "
                              "share specimens, and one library pools three. Group summaries are descriptive."),
                full_study_workflows_reproduced=False, receipts=hashes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    result = qualify(args.receipts)
    with args.out.open("x", encoding="utf8", newline="\n") as output:
        json.dump(result, output, indent=2, allow_nan=False)
        output.write("\n")
