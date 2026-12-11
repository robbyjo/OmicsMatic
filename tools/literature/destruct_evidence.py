"""Check the immutable DeStruct caller, Java review and source-study evidence used for catalog credit."""
import hashlib
import json
import re

from dragen_catalog import raw_git
from paper_role_publication import require

DIR = "docs/literature/destruct/"


def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}", commit or "") is not None, "Supply the full scientific commit")
    hashes = {}
    def blob(path):
        data = raw_git(commit, path)
        require(bool(data), "Empty evidence file " + path)
        hashes[path] = hashlib.sha256(data).hexdigest()
        return data
    def read(name):
        return json.loads(blob(DIR + name + ".json"))

    run, review, region, caller = [read(name) for name in
        ("PACKAGED-VALIDATION", "NATIVE-VALIDATION", "REGIONAL-VALIDATION", "UPSTREAM-VALIDATION")]
    jar = run["jar_sha256"]
    require(all(row["status"] == "PASS" and row["jar_sha256"] == jar for row in (run,review,region,caller)),
            "The four qualifications must use the same packaged JAR")
    require(set(run["help"]) == {"call","review","region-summary"} and
            {k:v["exit_code"] for k,v in run["cases"].items()} == {"missing_runtime":3,"duplicate_input":2} and
            sum(v["tests"] for v in run["tests"].values()) >= 7 and
            all(not any(v[k] for k in ("failures","errors","skipped")) for v in run["tests"].values()),
            "CLI coverage or error handling changed")
    cases = {v["case"]:v for v in review["cases"]}
    require(cases["p011-num_reads"]["selected_rows"] == 8769 and cases["p011-evidence_reads"]["selected_rows"] == 10142 and
            cases["p011-num_reads"]["outputs"]["predictions.tsv"] == region["input_predictions_sha256"] and
            review["summed_prediction_checks"] == 388111 and review["mondrian_raw_fragment_check"]["support_rows_matched"] == 314,
            "Complete source and read-support comparison required")

    study,stats,replay = [read(name) for name in ("STUDY-RESULTS","STUDY-STATISTICS","STUDY-AUTHOR-REPLAY")]
    joint = study["joint"]
    require(all(row["status"] == "PASS" for row in (study,stats,replay)) and
            (joint["source_predictions"],joint["canonical_predictions"],joint["canonical_predictions_by_condition_count"]["1"],
             joint["support"]["raw_rows"],joint["support"]["distinct_comments"]) ==
            (193899,192013,111746,1420302,710151), "Source-study joint-call counts changed")
    require(region["region_rows"] == study["region_oracle"]["rows"] == 1017 and
            region["location_rows"] == study["location_oracle"]["rows"] == 256 and len(region["rank_tests"]) == 3 and
            region["whole_amplicon_figure_counts_compared"] == 36 and len(replay["matched_svg_quantities"]) == 6 and
            set(replay["products"]) >= {"num_duplications.pdf","deletions_fragile_overlap.svg"}, "Figure evidence changed")
    require(region["study_sha256"] == hashes[DIR+"STUDY-RESULTS.json"] and
            region["stats_sha256"] == hashes[DIR+"STUDY-STATISTICS.json"], "Study and candidate outputs differ")

    direct = caller["comparison"]["packaged_vs_direct"]
    rows = direct["complete_rows_by_oriented_breakends"]
    require(caller["exit_code"] == 0 and not caller["original_study_bams_recalled"] and
            all(r["left"] == r["right"] == r["identical"] and r["left"] > 0 for r in rows.values()),
            "Direct and packaged original-caller outputs differ")
    fixture = caller["comparison"]["direct_vs_deposited"]
    loc = fixture["oriented_breakends"]
    require(loc["right"] == 313 and loc["left"] == rows["breakpoints"]["left"], "Original benchmark comparison missing")
    original = read("ORIGINAL-RUN")
    require(original["destruct_reported_version"] == caller["original_version"] and
            original["completed_job_messages"] == 60 and not original["pypeliner_failure_markers"] and
            original["comparison"]["reads"]["comments_with_added_cell_barcode_suffix"] == 8120 and
            original["comparison"]["libraries"]["same_rows_in_order"], "Original caller results or discrepancy audit changed")
    companion = read("COMPANION-TOOLS")
    require(companion["paper_id"] == "P011" and len(companion["direct_tools"]) == 6,
            "Released-code scope changed")
    figures = read("FIGURE-ADAPTER-VALIDATION")
    require(figures["status"] == "PASS" and figures["matched_svg_files"] == 6 and figures["figure_products"] == 7,
            "Missing execution of the deposited figure program")
    for name in ("NATIVE-REFERENCES","ORIGINAL-REFERENCES"):
        require(read(name)["gcs"]["full_generation_readback"], "Missing verified runtime or input references")
    require(read("STUDY-REFERENCES")["full_generation_readback"] and read("STUDY-ARCHIVE")["remote_member_readback"],
            "Study input or row-level comparison missing")
    read("STUDY-INPUTS")
    for name in ("PAPERS.md","README.md","NATIVE.md","ORIGINAL.md","P011-REGIONS.tsv","COMPANION-TOOLS.md"):
        blob(DIR+name)
    for name in ("study_counts","study_replay","study_statistics","compare_joint_calls","original_compare",
                 "original_reference","native_verify","qualify_package","verify_regions","run_study_figures"):
        blob("tools/literature/destruct/"+name+".py")
    require(figures["exit_codes"] == {"completed":0,"missing_environment":3,"invalid_archive":2,"absent_archive":3,"existing_output":2}
            and figures["adapter_sha256"] == hashes["tools/literature/destruct/run_study_figures.py"]
            and figures["verifier_sha256"] == hashes["tools/literature/destruct/study_replay.py"]
            and figures["author_script_sha256"] == replay["input_sha256"]["scripts/make_figures.py"],
            "Published figure code, figure verification or recovery behavior changed")
    for name in ("DestructCli","DestructCall","DestructRegions","DestructReview","DestructReviewInputs"):
        blob("src/main/java/org/jlinalg/cli/"+name+".java")
    for name in ("DestructWorkflowTest","DestructReviewTest"):
        blob("src/test/java/org/jlinalg/cli/"+name+".java")

    comparison = (f"On the two-library human-reference software benchmark the packaged original caller matched "
                  f"the direct run across {rows['breakpoints']['left']:,} predictions, "
                  f"{rows['libraries']['left']:,} library-support rows and {rows['reads']['left']:,} read ends. "
                  f"All {loc['identical']:,} oriented breakpoint pairs matched the deposit. Three score columns and some read comments differ.")
    summary = ("Java reviewed 193,899 joint COLO320DM breakpoint predictions across four populations. It reproduced "
               "1,017 regional events, 256 plotted locations, 36 whole-amplicon counts and three two-sided "
               "deletion-overlap tests from the authors’ code. " + comparison)
    scope = (summary + " Outside chromosomes 6, 8 and 13, three reported reads select 8,769 exclusive calls. "
             "Three distinct read comments select 10,142. The original four study BAMs are public. "
             "The study’s original joint call was skipped and its caller version is unreported.")
    return dict(scientific_commit=commit, files_sha256=hashes, packaged_jar_sha256=jar,
                qualified_scope=scope, summary=summary)
