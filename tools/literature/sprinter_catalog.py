"""Publish the observed P079 clone-phase summaries while preserving the inference family's open status."""
import argparse
import hashlib
import json
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER, read_baseline
from illumina_study_catalog import update_checksums
from numpy_p204_catalog import replace_once
from paper_role_publication import publish_review_views, require, update_outputs


BASE = "f433a7a7b9e91cc5a716230baf95cc2bbb70b9f0"
DIR = "docs/literature/sprinter/"
REGISTRY = DIR + "REGISTRY.json"
SCOPE = DIR + "CATALOG-SCOPE.json"
GUIDE = "literature/sprinter/NATIVE.md"
COMMAND = "sprinter clone-proliferation"
SOURCE = "src/main/java/org/jlinalg/singlecell/SprinterCloneProliferation.java"
XML = "7caba2fdd0455dc9c05e509ae46a0a19b3f1db1d22b2cab66bd75ebe3c8312a5"
ANCHOR = "72f445e15cfa9d5ee716355ce32a125b3c4be19bb80f9c120efb2f12858d98c0"
METHOD = ("Java counts G1, S and G2 cells within each annotated sample and clone. It reports the observed "
          "S, G2 and S + G2 fractions and G2/S ratio. Inferring copy numbers, clones and phases from "
          "genomic read counts remains pending.")
STUDY = ("All 11,504 observed counts, fractions and ratios matched an independent calculation across seven analyses. "
         "The released lung cancer table contains 14,994 cells. Its 9,713 assigned cells include 5,977 G1, "
         "2,184 S and 1,552 G2 cells. Another 5,281 cells have no assigned clone. For breast and ovarian cancer, "
         "the authors’ 475 reported G2/S entries agree with the medians of their released bootstrap ratios. "
         "The Java command reports the ratio of observed cell counts.")
ACTION = ("Supply one annotation row per cell and preserve each sample's clone identifiers. Inspect the counts "
          "of unassigned cells and unresolved phases before interpreting the fractions. Read G2/S as undefined "
          "when both counts are zero and infinite when only S is zero. For SKIP3 supply the missing file or "
          "licensed runtime named in the warning. For FAIL2 correct the reported schema, duplicate cell ID or "
          "upstream error and retry in a fresh output directory.")


def evidence(commit):
    require(re.fullmatch("[0-9a-f]{40}", commit), "Supply the immutable commit containing the P079 comparisons.")
    names = ("PACKAGED-VALIDATION.json", "ORIGINAL-VALIDATION.json", "P079-RESULTS.json", "P079-ARCHIVE.json",
             "P079-SORTED-CELLS.json", "P079-REFERENCES.json")
    files = {name: raw_git(commit, DIR + name) for name in names}
    study = json.loads(files["P079-RESULTS.json"])
    require(study["paper"] == "P079" and study["operation"] == COMMAND
            and study["dataset"] == "10.5281/zenodo.13754279"
            and re.fullmatch("[0-9a-f]{64}", study["jar_sha256"]), "Missing packaged P079 study identity")
    packaged = json.loads(files["PACKAGED-VALIDATION.json"])
    require(packaged["jar_sha256"] == study["jar_sha256"] and packaged["command"] == COMMAND
            and packaged["targeted_junit_tests"]["org.jlinalg.singlecell.SprinterCloneProliferationTest"] == 5
            and packaged["packaged_cli_exit_codes"]["custom-columns"] == 0
            and packaged["packaged_cli_exit_codes"]["refused-overwrite"] == 2
            and packaged["packaged_cli_exit_codes"]["missing-input"] == 3, "Incomplete packaged native checks")
    original = json.loads(files["ORIGINAL-VALIDATION.json"])
    require(original["jar_sha256"] == study["jar_sha256"] and original["upstream_tag"] == "v1.0.0"
            and original["packaged_controls"]["missing-distribution"]["exit_code"] == 3
            and original["packaged_controls"]["bad-counts"]["exit_code"] == 2,
            "Missing original adapter preflight and warning controls")
    reference = json.loads(files["P079-REFERENCES.json"])
    demos = {name for name, item in reference["members"].items() if item["record"] == "14060548"}
    require(demos == {"gt_diploid.tsv.gz", "gt_tetraploid.tsv.gz"} and reference["sha256"] == reference["readback_sha256"],
            "The public inputs need complete verified archive readback")
    scopes = study["study_scopes"]
    require(set(scopes) == {"diploid", "tetraploid", "lung", "tnbc_hgsc_all_merged", "tnbc_hgsc_all_per_library",
                            "tnbc_hgsc_selected_merged", "tnbc_hgsc_selected_per_library"}, "Missing study scope")
    for case in scopes.values():
        require(case["count_fields_verified"] == case["fraction_and_ratio_fields_verified"] == 4 * case["groups"]
                and case["included_cells"] + sum(case["excluded"].values()) == case["input_cells"]
                and sum(case["counts"].values()) == case["included_cells"]
                and re.fullmatch("[0-9a-f]{64}", case["input_sha256"]), "Incomplete clone comparison")
    require(sum(c["count_fields_verified"] + c["fraction_and_ratio_fields_verified"] for c in scopes.values()) == 11504,
            "Wrong combined comparison field count across the seven overlapping scopes")
    lung = scopes["lung"]
    require(lung["input_cells"] == 14994 and lung["counts"] == {"G1": 5977, "S": 2184, "G2": 1552}
            and lung["included_cells"] == 9713, "NSCLC group totals changed")
    fig3 = study["nsclc_figure_comparison"]
    require((fig3["figure3_tumor_cells"], fig3["figure3_primary_cells"], fig3["figure3_metastatic_cells"])
            == (7312, 4265, 3047) and fig3["repeats_per_group"] == 300, "Figure 3 comparison differs")
    fig10 = study["tnbc_hgsc_figure_comparison"]
    require(fig10["exact_group_sizes"] == fig10["compared_groups"] == 280
            and fig10["published_ratio_rows_within_tolerance"] == 475
            and fig10["maximum_published_ratio_error"] <= 1e-12, "Extended Data Figure 10 comparison differs")
    sorted_cells = json.loads(files["P079-SORTED-CELLS.json"])["datasets"]
    for ploidy, cells in (("diploid", 3077), ("tetraploid", 3087)):
        controls = sorted_cells[ploidy]
        require(controls["resampling_populations"] == 100 and controls["unique_sorted_cells"] == cells
                and controls["method_observations"] == 600000, "Sorted-cell evidence changed")
    return {"science_commit": commit, "jar_sha256": study["jar_sha256"],
            "sha256": {name: hashlib.sha256(blob).hexdigest() for name, blob in files.items()}}


def transition(proof):
    before, papers, tools, summary, ledger, providers, registry, prior, notice = read_baseline(BASE)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    require(registry == "docs/literature/spyrrow/REGISTRY.json" and notice == "spyrrow-communication-notice",
            "Unexpected preceding catalog")
    expected = dict(papers=250, named_labels=608, reviewed_uses=3138, pending_uses=0,
                    native=190, upstream=260, scoped_families=450, missing_labels=134)
    require(all(prior[k] == v for k, v in expected.items()), "Unexpected preceding counts")
    extension = summary["released_code_extension"]
    require((extension["combined_distinct_tools"], extension["combined_documented_observations"]) == (620, 3152),
            "Released-code extension changed")
    paper, = (p for p in papers if p["paper_id"] == "P079")
    require((paper["pmcid"], paper["doi"], paper["xml_sha256"]) == ("PMC11735394", "10.1038/s41588-024-01989-z", XML),
            "P079 citation or full text changed")
    use, = (u for u in paper["tools"] if u["tool_id"] == "sprinter")
    review, = (r for r in ledger["reviews"] if r["tool_id"] == "sprinter" and r["pmcid"] == paper["pmcid"])
    require(use["evidence_paragraph_index"] == 29 and use["evidence_paragraph_sha256"] == ANCHOR
            and review["evidence_paragraph_sha256"] == ANCHOR and review["use_summary"] == use["use_summary"],
            "P079 source role changed")
    for row in (use, review):
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row.update(implementation_scope_note=METHOD + " " + STUDY, sprinter_component_qualification=SCOPE)
    tool, = (t for t in tools if t["id"] == "sprinter")
    require(tool["papers"] == ["P079"] and tool["implementation_status"] == "missing",
            "The prior SPRINTER status changed")
    tool.update(implementation_scope=METHOD, native_helper_source=SOURCE, downstream_commands=[COMMAND],
                downstream_phase_summary_qualification=SCOPE, validation_note=ACTION, study_validation_note=STUDY,
                source_roles_reviewed=1, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=0, new_native_family_credit=0, new_upstream_family_credit=0)
    repairs = reconcile_named_coverage(tools, providers)["provider_fields_corrected"]
    require(repairs == {"current_coverage": 0, "existing_source": 0, "coverage_note": 1},
            "Unexpected additional provider changes")
    summary.update(current_effective_registry=REGISTRY, sprinter_component_scope=SCOPE)
    require(validate(papers, tools, summary, ledger, providers) == prior, "Catalog counts changed")
    scope = dict(status="verified-downstream-component", previous_catalog=BASE, counts=prior, evidence=proof,
                 applied_papers=["P079"], applied_labels=["sprinter"], qualified_scope=METHOD,
                 source_anchor=dict(index=29, sha256=ANCHOR), study=STUDY, required_actions=ACTION,
                 pending_operations=["read-count-to-phase inference", "de novo clone and copy-number inference"],
                 new_article_observations=0, new_scoped_integration_credit=0,
                 new_native_family_credit=0, new_upstream_family_credit=0)
    data = (papers, tools, summary, ledger, providers, scope)
    after = {path: encode(value) for path, value in zip([*META[:3], META[7], REGISTRY, SCOPE], data)}
    blocks = before[HANDOVER].decode().split("\n\n")
    blocks[1] = replace_once(blocks[1], "spyrrow/REGISTRY.json", "sprinter/REGISTRY.json")
    priority, = (i for i, block in enumerate(blocks) if block.startswith("**Next implementation priority.**"))
    require("P079" in blocks[priority], "Unexpected preceding priority")
    blocks[priority] = ("**Next implementation priority.** The public diploid and tetraploid SPRINTER read-count "
                        "inputs are archived and verified. Once eligibility for the private academic runtime is "
                        "confirmed, run both demos and compare their phase calls with the independent sorted-cell "
                        "labels. Raw TRACERx and PEACE patient reads require controlled access for a separate "
                        "patient-cohort rerun. [Verified demo inputs](sprinter/P079-REFERENCES.json) · "
                        "[Study evidence](sprinter/P079.md)")
    blocks.insert(2, STUDY + " " + METHOD + " [P079 study comparison](sprinter/P079.md)")
    after[HANDOVER] = "\n\n".join(blocks).encode()
    priority_file = "docs/literature/IMPLEMENTATION_PRIORITY.md"
    before[priority_file] = raw_git(BASE, priority_file)
    priorities = before[priority_file].decode().split("\n\n")
    previous, = (i for i, block in enumerate(priorities) if block.startswith("The current handover tracks the HPRep"))
    priorities[previous] = ("Java now summarizes the P079 lung, breast and ovarian tumor clone annotations. "
                            "Both public read-count demo inputs are archived and verified. Confirm eligibility for "
                            "the private SPRINTER runtime, then compare the new phase calls with the independent "
                            "sorted-cell labels. HPRep and PyWGCNA have separate study qualifications. "
                            "[Live handover](HANDOVER_CURRENT.md) · [Verified demo inputs](sprinter/P079-REFERENCES.json) · "
                            "[SPRINTER study](sprinter/P079.md) · "
                            "[HPRep results](hprep/README.md) · [PyWGCNA results](pywgcna/PAPERS.md)")
    after[priority_file] = "\n\n".join(priorities).encode()
    census = ("250 papers · 620 distinct names · 450 validated families (190 native, 260 upstream) · "
              "3,152 documented observations · 134 missing article-text labels")
    roles = {"P079": {"use_summary": use["use_summary"], "primary": {"section": use["evidence_section"]}}}
    banner = ("SPRINTER clone proliferation in human tumors", census, STUDY + " " + METHOD, ACTION,
              GUIDE, "sprinter-phase-notice", notice)
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, roles)], None, banner))
    marker = "(p.paper_id==='P167'&&['spyrrow','italk'].includes(t.tool_id))?'<p>'+esc(t.implementation_scope_note)"
    updated = marker.replace(")?'", ")||(p.paper_id==='P079'&&t.tool_id==='sprinter')?'")
    after[META[8]] = replace_once(after[META[8]].decode(), marker, updated).encode()
    update_checksums(before, after)
    return before, after, scope


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--science", required=True, help="Commit containing the packaged public study comparisons")
    mode = parser.add_mutually_exclusive_group(required=True)
    for setting in ("plan", "apply", "check"):
        mode.add_argument("--" + setting, action="store_true")
    options = parser.parse_args()
    old, new, verified = transition(evidence(options.science))
    if not options.plan:
        update_outputs(ROOT, DATA, SUMS, old, new, options.apply)
    print(json.dumps(dict(science=options.science, counts=verified["counts"], files=sorted(new))))
