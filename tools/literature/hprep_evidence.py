"""Verify HPRep's native, upstream and donor-level evidence in a fixed Git commit."""
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import subprocess

from dragen_catalog import raw_git
from paper_role_publication import require

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/hprep/"
CODE = "tools/literature/hprep/"
ORIGINAL = "e4182f2cd828cfba46c9587a3894f752fafbfa82"


def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}", commit or "") is not None, "Use an immutable scientific commit")
    paths = subprocess.check_output(["git","ls-tree","-r","--name-only",commit,"--",
            DOC,CODE,"src/main/java/org/jlinalg/cli","src/test/java/org/jlinalg/cli",
            "src/test/resources/hprep","src/test/resources/hprep-native"],cwd=ROOT,text=True).splitlines()
    paths = [p for p in paths if (p.startswith((DOC,CODE,"src/test/resources/")) or
             Path(p).name.startswith("HpRep") or p.endswith("JLinAlgCli.java"))
             and Path(p).name not in ("CATALOG-SCOPE.json","REGISTRY.json","check_catalog.cjs") and "CLEANUP" not in p]
    pending = [name for name in ("P046-GROUPS.json", "NATIVE-VALIDATION.json", "ORIGINAL-VALIDATION.json",
                                 "QUALIFIED-SCOPE.json") if DOC+name not in paths]
    require(not pending, "HPRep catalog validation is pending these committed study receipts: " + ", ".join(pending))
    hashes = {p:hashlib.sha256(raw_git(commit,p)).hexdigest() for p in paths}

    def read(name):
        return json.loads(raw_git(commit,DOC+name+".json"))

    paper = read("P046-FIGURE")
    require(paper["paper_id"]=="P046" and paper["doi"]=="10.1038/s41586-026-10987-6" and
            paper["reported_hprep_build"] is None and paper["displayed_pairwise_values"] is False and
            paper["library_table_sha256"]==hashes[DOC+"P046-LIBRARIES.tsv"], "Figure or study library roster changed")
    samples = list(csv.DictReader(io.StringIO(raw_git(commit,DOC+"P046-LIBRARIES.tsv").decode()),delimiter="\t"))
    require(len(samples)==12 and [s["figure_label"] for s in samples]==paper["displayed_row_labels"]
            and len({s["published_library"] for s in samples})==12, "Missing or duplicate study library")
    local = read("LOCAL-VALIDATION")
    jar = local["jar_sha256"]
    require(local["status"]=="PASS" and local["global_help"] and set(local["operation_help"])==
            {"score","original","original-normalize"} and local["unknown_operation_exit_code"]==2
            and local["reference_tuning_trials"]==190 and local["total_tests"]>=8 and not local["github_actions_used"]
            and all(all(s[k]==0 for k in ("failures","errors","skipped")) for s in local["tests"])
            and hashes["src/test/resources/hprep/tuning-original.tsv"]==local["r_controls_sha256"],
            "Missing packaged controls or changed tuning fixture")
    anchors = read("ANCHOR-VALIDATION")
    anchor_package = read("ANCHOR-PACKAGE")
    anchor_study = anchors["study_replay"]
    anchor_coords = anchor_study["coordinate_comparison"]
    anchor_tables = anchor_study["scoring_tables_with_identical_bytes"]
    require(anchors["status"] == "PASS" and anchor_study["source_reference_jar_sha256"] == jar
            and anchors["anchor_jar_sha256"] == anchor_study["jar_sha256"]
            and anchor_package["new_jar_sha256"] == anchors["anchor_jar_sha256"]
            and anchor_package["old_score_jar_sha256"] == jar
            and anchor_package["changed_entries"] == ["org/jlinalg/cli/HpRepCli.class"]
            and sum(anchor_package["junit_counts"].values()) == 15
            and anchor_coords["native_bytes_identical_to_original"] and anchor_coords["anchor_bins"] == 31045
            and [anchor_tables[k]["data_rows"] for k in ("scores.tsv", "strata.tsv", "tuning.tsv", "results.tsv")]
                == [1452, 290400, 80, 66]
            and anchors["public_original_controls_sha256"] == hashes[DOC + "ORIGINAL-ANCHORS.json"]
            and anchors["verifier_sha256"] == hashes[CODE + "check_anchor_bins.py"],
            "Native anchor preparation or the end-to-end study score comparison is incomplete")
    official = read("PUBLISHED-BENCHMARK")
    require(official["jar_sha256"]==jar and official["upstream_commit"]==ORIGINAL
            and official["compared_scc"]==114 and official["h"]==7
            and official["maximum_absolute_scc_difference"]<2e-15,"Published reference table differed")
    direct = official["direct_original"]
    require(direct["original_selected_h"] == 7 and direct["compared_chromosome_scores"] == 114
            and direct["chromosomes_completed"] == 19 and direct["maximum_absolute_score_difference"] == 0
            and direct["direct_table_sha256"] == direct["published_table_sha256"] == official["original_table_sha256"],
            "Fresh upstream run differs from the published mouse benchmark")
    require(all(r["full_byte_readback"] and r["generation"] for r in read("P046-REFERENCES")),
            "Unverified article references")
    native = read("NATIVE-VALIDATION")
    require(native["status"]=="PASS" and native["jar_sha256"]==jar and native["upstream_commit"]==ORIGINAL,
            "Native results lack verified source/runtime provenance")
    measured = native["cases"]
    for key,chromosomes,number,strata in (("official-19",19,114,11400),("human",2,132,26400),
                                          ("human-depth-matched",22,1452,290400)):
        row = measured[key]
        require(row["status"]=="PASS" and row["chromosomes"]==chromosomes and row["compared_scc"]==number
                and row["compared_strata_reconstructions"]==strata and row["maximum_absolute_scc_difference"]<=1e-10,
                "Incomplete source comparison for "+key)
    for key in ("human","human-depth-matched"):
        r=measured[key]
        require(r["sample_pairs"]==66 and r["h"]==r["original_selected_h"] and r["tuning_trials"]>0,
                "Human smoothing selection was not verified")
    for key in ("fixed-0","fixed-1","fixed-3"):
        require(measured[key]["compared_scc"]==6 and measured[key]["zero_scc"]>0 and
                measured[key]["negative_scc"]>0,"Missing fixed-width or degenerate controls")
    source=read("P046-SOURCE")
    accessions=source["independent_4dn_libraries"]
    require(len(accessions)==12 and {r["library"] for r in accessions}=={s["published_library"] for s in samples}
            and all(r["assembly"]=="GRCh38" and r["processed_contacts_status"]=="released" for r in accessions),
            "Public processed-library sources do not cover the published roster")
    prep=read("PREPARATION-SOURCE")
    require(prep["byte_identical"] and prep["sha256"]==hashlib.sha256(raw_git(commit,prep["existing_maps_source"])).hexdigest(),
            "Different HPRep/MAPS splitter")
    prepared=read("PREPARATION-COMPARISON")
    groups=prepared["groups"]
    require(prepared["jar_sha256"]==jar and prepared["validation_script_sha256"]==hashes[CODE+"qualify_preparation.py"]
            and prepared["status"]=="MATCHED_BY_GENOMIC_BIN_PAIR"
            and [groups[g]["unique_coordinate_pairs_compared"] for g in ("and","xor")]==[28750,224328]
            and all(not r["keyed_scientific_fields_out_of_tolerance"] and r["source_only"]==r["native_only"]==0
                    and not r["same_row_order"] and r["source_index_differences_by_coordinate"]>0
                    for r in groups.values()),"Native preparation bin identity, field checks or ordering discrepancy changed")
    fit=read("PREPARATION-FIT")
    require(fit["status"]=="PASS" and fit["paired_contacts"]==248335 and fit["both_strata_printed_aic_bic_exact"]
            and not any(fit["outside_tolerance"].values()) and read("PREPARATION-ARCHIVE")["full_member_readback"],
            "Original model fit from native-prepared inputs was not verified")
    original=read("ORIGINAL-VALIDATION")
    require(original["jar_sha256"]==jar and original["source_commit"]==ORIGINAL, "Wrong upstream implementation")
    full=original["depth_matched_autosomes"]
    require([full[k] for k in ("samples","chromosomes","normalization_fits","pairs","scores","anchor_bins")]
            ==[12,22,528,66,1452,31045], "Original full depth-matched execution is incomplete")
    study=read("P046-STUDY")
    require([study[k] for k in ("libraries","autosomes","chromosome_library_inputs","target_eligible_per_library",
                                "total_selected_eligible","whole_genome_reg_raw_tables")]==[12,22,264,10000000,120000000,528],
            "Incorrect reconstructed depth or contact tables")
    require({s["sample"] for s in study["sample_rows"]}=={s["published_library"] for s in samples} and
            all(s["selected_eligible"]==10000000 and s["eligible_population"]>=s["selected_eligible"]
                for s in study["sample_rows"]), "Unequal or incomplete per-library sampling")
    refs=read("P046-CONTACT-REFERENCES")
    require(refs["autosomal_source_groups"]==264 and refs["reused_anchor_verified"] and
            refs["nested_source_files_verified"] and all(r["generation"] and r["full_generation_readback"]
                for r in refs["references"]), "Unverified public contact source")
    detail=read("QUALIFIED-SCOPE")
    require(detail["jar_sha256"]==jar and detail["full_study_workflows_reproduced"] is False,
            "Unqualified claim of historical reproduction")
    for name,sha in detail["receipts"].items():
        require(hashes.get(DOC+name)==sha,"Changed scientific receipt "+name)
    require({"P046-FIGURE.json","P046-STUDY.json","P046-CONTACT-REFERENCES.json","NATIVE-VALIDATION.json",
             "ORIGINAL-VALIDATION.json","LOCAL-VALIDATION.json","P046-GROUPS.json"}<=set(detail["receipts"]),
            "Missing scope evidence")
    groups=read("P046-GROUPS")["depth_matched"]
    require(groups["groups"]["within"]["chromosome_scores"]["count"]==264 and
            groups["groups"]["between"]["chromosome_scores"]["count"]==1188 and
            not groups["published_numerical_matrix_available"],"Invalid within- and between-type comparison")
    comparison = groups["reference_comparison"]
    require(comparison["reference_input_sha256"] != groups["input_scores_sha256"]
            and comparison["chromosome_count"] == 22 and comparison["all_threshold_counts_match"]
            and set(comparison["maximum_absolute_summary_difference"]) == {"within", "between"}
            and all(0 <= delta <= 1e-10 for delta in comparison["maximum_absolute_summary_difference"].values()),
            "Depth-matched group summaries differ between native and original score tables")
    figure_classes = read("P046-FIGURE-THRESHOLDS")
    figure_summary = read("P046-FIGURE-COMPARISON")
    require(figure_classes["article_pdf_sha256"] == paper["figure_pdf_sha256"]
            and figure_classes["script_sha256"] == hashes[CODE + "study_figure_colors.py"]
            and figure_classes["class_tsv_sha256"] == hashes[DOC + "P046-DISPLAYED-THRESHOLDS.tsv"]
            and figure_summary["class_tsv_sha256"] == figure_classes["class_tsv_sha256"]
            and figure_summary["scores_sha256"] == groups["input_scores_sha256"]
            and figure_summary["pair_count"] == 66 and figure_summary["chromosome_count"] == 22,
            "Paper figure comparison does not match the confirmed inputs and score table")
    for method in ("mean", "median"):
        counts = figure_summary["counts_by_figure_class_then_reconstructed_class"][method]
        matching = sum(g[k][k] for g in counts.values() for k in ("above", "below"))
        ambiguous = sum(sum(g["indeterminate"].values()) for g in counts.values())
        require(matching == 41 and ambiguous == 22, "Unexpected comparison to printed heatmap classes")
    article=dict(paper_id=paper["paper_id"],pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["fulltext_xml_sha256"],
                 methods=dict(index=paper["methods_paragraph_index"],sha256=paper["methods_sha256"],
                              section="Methods / PLAC-seq library creation and analysis"))
    return dict(scientific_commit=commit,jar_sha256=jar,article=article,files_sha256=hashes,
                qualified_scope=detail["qualified_scope"],summary=detail["summary"],
                anchor_jar_sha256=anchors["anchor_jar_sha256"], native_commands=["hprep anchors","hprep score"],
                upstream_commands=["hprep original-normalize","hprep original"],full_study_workflows_reproduced=False)
