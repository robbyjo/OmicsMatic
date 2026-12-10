"""Refresh the frozen 250-paper catalog from the verified FitHiChIP package and study comparisons."""
import argparse
from collections import Counter
import hashlib
import json

import bgen_python_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "9ceb9341ec328aa389a1909d905dbb28bbe21fec"
STUDY = "7c123a61d6fe7adf0b3e4a2e1b8f9b3ff751b40b"
TOOL = "fithichip"
DIR = "docs/literature/fithichip/"
REGISTRY, SCOPE, ROLES = (DIR + name for name in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/FitHiChIPCli.java"
GUIDE, NOTICE = "literature/fithichip/PAPERS.md", "fithichip-notice"
NATIVE = ["fit-hichip " + name for name in ("coverage-bias","score-expected","merge")]
UPSTREAM = ["fit-hichip call-original"]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
DETAIL = ("Java calculates raw cis coverage and peak-stratified bias, tests fitted expected counts, and merges "
          "significant contacts. The original FitHiChIP adapter fits the coverage regression and calls loops.")
NOTE = ("P013 specified 1-kb mouse Micro-C, MACS2 broad peaks, IntType=5, a 1-kb to 2-Mb separation, "
        "coverage bias, a 0.01 q-value threshold and merged interactions. The authors did not specify an exact software revision.")
ACTION = ("Use the matching genome, bin size and broad peaks. Keep the fitted contact background and the effect of "
          "restricting the genomic region visible when comparing q-values. Use the publication-era runtime for MCOOL input. "
          "If an upstream fit fails, run the other interaction types separately and report the failed model. "
          "For SKIP3 restore the input or the documented "
          "Linux runtime. For FAIL2 correct the indicated format or configuration and retry in a new output directory.")


def totals():
    n = previous.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1,
                missing_labels=n["missing_labels"] - 1)


def handover(raw, qualification):
    blocks = raw.decode().split("\n\n")
    blocks[0] = "# Omics toolbox handover, 2026-12-10"
    for old, new in [("**407 tool families**","**408 tool families**"),("157 native","158 native"),
                     ("172 missing labels","171 missing labels"),("bgen-python/REGISTRY.json","fithichip/REGISTRY.json")]:
        require(old in blocks[1], "Predecessor handover changed at " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    i = next(i for i, text in enumerate(blocks) if text.startswith("**Next feasible chromatin tool is FitHiChIP"))
    tail = blocks[i].index("BCLConvert (three studies)")
    blocks[i] = ("**Next accessible ATAC-seq priority is ataqv 1.0.0 (P187).** Compare the paper’s pseudobulk "
                 "transcription start site enrichment and fraction of reads in peaks for liver single-nucleus profiles. "
                 "[AJHG study](https://doi.org/10.1016/j.ajhg.2025.11.009). " + blocks[i][tail:])
    info = [DETAIL + " [Commands and study comparison](fithichip/PAPERS.md)",
            qualification + " [Public inputs and comparison limits](fithichip/PAPERS.md)",
            ACTION + " [Coverage and normalization](fithichip/COVERAGE.md)"]
    return "\n\n".join(blocks[:2] + info + blocks[2:]).encode()


def transition(study):
    paths = [*META, SUMS, HANDOVER, previous.REGISTRY]
    before = {path: raw_git(BASE, path) for path in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[path]) for path in
                                               [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Invalid predecessor census")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    scope, qualification = evidence(study)
    tool, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    paper, = [p for p in papers if p["paper_id"] == "P013"]
    use, = [u for u in paper["tools"] if u["tool_id"] == TOOL]
    review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
    require(tool["papers"] == ["P013"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "FitHiChIP coverage or paper census changed")
    require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] ==
            "a062cfcccb3cf2cf5f0add9a7772f0d30b1e9e1c1b4c4761767bb284f587c845", "P013 source paragraph changed")
    for target in (use, review):
        target["implementation_scope_note"] = NOTE
        target["source_role_qualification"].update(method_review=ROLES, source_method=use["analysis_role"])
    for row in (tool, provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, study_validation_note=qualification, current_documentation="docs/"+GUIDE,
                public_commands=PUBLIC, native_commands=NATIVE, upstream_commands=UPSTREAM, current_qualification=SCOPE,
                public_CLI_available=True, project_adapter_available=True, global_CLI_dispatch_available=True,
                source_role_qualification=ROLES, source_roles_reviewed=1, paper_role_coverage={"P013":NOTE},
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n, counts = totals(), Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, fithichip_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
            including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    correction = reconcile_named_coverage(tools, registry)
    require(not any(correction["provider_fields_corrected"].values()) and
            validate(papers, tools, summary, ledger, registry)==n, "Invalid catalog transition")
    for rows, old, field in [(tools,json.loads(before[META[1]]),"id"),
                             (registry,json.loads(before[previous.REGISTRY]),"id"),
                             (ledger["reviews"],json.loads(before[META[7]])["reviews"],"tool_id")]:
        require([r for r in rows if r[field] != TOOL] == [r for r in old if r[field] != TOOL], "Unrelated record changed")
    prior_papers = json.loads(before[META[0]])
    require([r for r in papers if r["paper_id"] != "P013"] == [r for r in prior_papers if r["paper_id"] != "P013"],
            "Unrelated paper changed")
    prior = next(r for r in prior_papers if r["paper_id"] == "P013")
    require(dict(paper,tools=[u for u in paper["tools"] if u["tool_id"] != TOOL]) ==
            dict(prior,tools=[u for u in prior["tools"] if u["tool_id"] != TOOL]), "Unrelated P013 field changed")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=["P013"],
                 new_observations=0, direct_uses=1, paper_notes={"P013":NOTE}, implementation_scope=DETAIL,
                 required_actions=ACTION, covered_families=[TOOL], qualified_family_credit=1,
                 new_native_family_credit=1,new_upstream_family_credit=0,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after = {p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY], [papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER] = handover(before[HANDOVER], qualification)
    headline = "250 papers · 600 named tools · 408 validated families (158 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 171 missing labels"
    notice = ("FitHiChIP for peak-anchored chromatin contacts",headline,DETAIL+" "+qualification,ACTION,GUIDE,NOTICE,previous.NOTICE)
    methods = {"P013":{"use_summary":use["use_summary"],"primary":{"section":use["evidence_section"]}}}
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,methods)],None,notice))
    update_checksums(before, after)
    return before, after


def evidence(study):
    require(study and len(study) == 40, "Supply the immutable published evidence commit")
    hashes = {}
    def document(name):
        content = raw_git(study, DIR + name)
        hashes[name] = hashlib.sha256(content).hexdigest()
        return json.loads(content) if name.endswith(".json") else content

    prior_package = document("BUILD.json")["jar_sha256"]
    build = document("BUILD-FINAL.json")
    jar = build["jar_sha256"]
    require(build["status"] == "PASS" and build["total_tests"] >= 28 and not build["hosted_actions_used"]
            and len(build["packaged_entry_checks"]) >= 19, "The qualified package controls changed")
    for name, expected in build["source_sha256_lf"].items():
        require(hashlib.sha256(raw_git(study, name).replace(b"\r\n", b"\n")).hexdigest() == expected,
                "Published source differs from package: " + name)
    roles = document("SOURCE-ROLES.json")
    require(roles["frozen_papers"] == 250 and roles["direct_uses"] == 1 and set(roles["papers"]) == {"P013"}
            and roles["papers"]["P013"]["primary"]["sha256"] ==
            "a062cfcccb3cf2cf5f0add9a7772f0d30b1e9e1c1b4c4761767bb284f587c845", "Unverified paper attribution")
    coverage = document("COVERAGE-COMPARISON.json")
    require(coverage["jar_sha256"] == prior_package and coverage["status"] == "PASS" and
            coverage["matched_coverage_and_peak_rows"] == 683150 and len(coverage["cases"]) == 9,
            "Coverage input panels or package changed")
    for case in coverage["cases"].values():
        cov = case["tables"]["coverage.tsv"]
        bias = case["tables"]["coverage-bias.tsv"]
        require(case["java_jar_sha256"] == prior_package and cov["original_sha256"] == cov["packaged_sha256"]
                and cov["rows"] == bias["rows"] and bias["max_abs_bias_difference"] < 5e-13, "Coverage differs")
    final_coverage = document("COVERAGE-FINAL.json")
    require(final_coverage["jar_sha256"] == jar and final_coverage["matched_bin_rows"] == 683150
            and set(final_coverage["cases"]) == set(coverage["cases"]), "Final coverage case set changed")
    for case, record in final_coverage["cases"].items():
        require(record["package"] == jar and record["coverage_sha256"] ==
                coverage["cases"][case]["tables"]["coverage.tsv"]["original_sha256"] and record["bias_sha256"] ==
                coverage["cases"][case]["tables"]["coverage-bias.tsv"]["packaged_sha256"], "Final coverage differs")
    historical = document("NATIVE-COMPARISON-FINAL.json")
    all_models = document("NATIVE-FOREGROUNDS.json")
    require(historical["package_sha256"] == all_models["package_sha256"] == prior_package
            and historical["merged"]["retained"] == 1094 and historical["merged"]["identical_ordered_columns"] == 15
            and (all_models["total_tests"],all_models["total_significant"],all_models["total_merged"]) == (120342,152,110)
            and all(v["q01_decisions_disagree"] == 0 for v in all_models["foregrounds"].values()),
            "Unverified fitted scoring or merged calls")
    refs = document("STUDY-REFERENCES.json")
    figure = document("STUDY-FIGURE.json")
    require(refs["full_generation_readback"] and len(refs["sha256"]) == 64 and figure["status"] == "PASS"
            and figure["printed_mm9_chr6"] == [122530505,122829920] and len(figure["annotated_arrowheads"]) == 4,
            "Unverified mouse locus or reference generation")
    direct = document("STUDY-DIRECT.json")
    require(direct["complete_foregrounds"] == 31 and direct["arrow_comparisons"] == 62 and
            [(x["panel"],x["foreground"]) for x in direct["upstream_failures"]] == [("MEF-SOX2","Peak2Peak")],
            "Incomplete study regression provenance")
    for name in ("COVERAGE.md","NATIVE.md","ORIGINAL.md","STUDY-CALLS.tsv","STUDY-OVERLAP.tsv"):
        document(name)

    release = document("NATIVE-RELEASE.json")
    fg = release["four_human_foregrounds"]
    controls = release["historical_chr16_and_invalid_input_controls"]
    require(release["package_sha256"] == jar and fg["total_tests"] == 120342 and fg["total_merged"] == 110 and
            controls["reference_rows"] == 275041 and controls["original_and_java_semantic_match"] and
            all(x["exit"] == 2 and not x["published_loops"] for x in controls["invalid_input_controls"].values()),
            "Final package merging or header controls differ")
    installer = document("ORIGINAL-INSTALLER.json")
    original_refs = document("ORIGINAL-REFERENCES.json")
    require(installer["historical_source_only"]["exit"] == installer["publication_era_full"]["exit"] == 0 and
            all(r["full_generation_readback"] for r in original_refs["objects"]), "Original installer or reference readback missing")
    paper_native = document("STUDY-NATIVE-FINAL.json")
    require(paper_native["jar_sha256"] == jar and paper_native["requested_foregrounds"] == 32 and
            (paper_native["full_foregrounds"],paper_native["tested"],paper_native["significant"],paper_native["merged"]) ==
            (31,5105661,15000,11034) and all(x["q01_decision_mismatches"] == 0 for x in paper_native["cases"]),
            "Final paper panel comparisons changed")

    upstream = document("ORIGINAL-QUALIFICATION.json")
    results = {x["case"]:[y["significant"] for y in x["results"]] for x in upstream["cases"]}
    require(upstream["package_sha256"] == jar and all(x["direct_packaged_byte_identical"] for x in upstream["cases"]) and
            results == {"recent":[8,21,53,70],"tag":[8,21,53,70],"strict":[6],"tiny":[3],"zero":[0]} and
            (upstream["exponent_issue"]["original_retained"],upstream["exponent_issue"]["numeric_eligible"]) == (5386,0) and
            {x["case"]:x["code"] for x in upstream["negative_controls"]} ==
            {"historical-mcool":3,"invalid-resolution":2,"cool-size-mismatch":2,"missing-matrix":3} and
            not any(x["published_scientific_products"] for x in upstream["negative_controls"]),
            "Original regressions, small cutoffs or recovery controls differ")

    adapter = document("STUDY-PACKAGE-FINAL.json")
    require(adapter["status"] == "PASS" and adapter["jar_sha256"] == jar and
            (adapter["foregrounds"],adapter["tested"],adapter["finite_p_q"],adapter["significant"],adapter["merged"]) ==
            (31,5105661,5105661,15000,11034) and adapter["byte_identical_tables"] == 90 and
            adapter["full_significant_merged_tables"] == 93 and
            all(r[k]["scientific_agreement"] for r in adapter["cases"] for k in ("full","significant","merged")),
            "Final upstream and packaged study outputs differ")
    comparison = document("STUDY-RELEASES.json")
    require(comparison["status"] == "PASS", "Release comparison failed")
    for name in ("PAPERS.md","STUDY-SOURCES.json","NATIVE-REFERENCE.json"):
        document(name)
    qualification = ("On two public 8-Mb mouse Micro-C panels and four peak sets, 31 of 32 fits completed. "
                     "The packaged workflow matched the original decisions across 5,105,661 tested rows and "
                     "11,034 merged entries. One regional MEF–SOX2 peak-to-peak fit failed in the original R smoothing step. "
                     "The original genome-wide numerical loop table was unavailable in the audited releases.")
    scope = dict(evidence_commit=study, evidence_sha256=hashes, package_sha256=jar, public_commands=PUBLIC,
                 native_commands=NATIVE, upstream_commands=UPSTREAM, source_versions=["0ea1ac21be870908c672316ffbb630189dc6fae2",
                 "d12860422a1e3bc9965220b1c7de78b0c88f7fa3"], checked_study_foregrounds=31, upstream_failed_models=1,
                 exact_study_tables=90, scientifically_matching_study_tables=93, study_qualification=qualification)
    return scope, qualification


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", default=STUDY, help="Published study and package evidence commit")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--plan", action="store_true", help="Calculate the transition in memory")
    modes.add_argument("--apply", action="store_true", help="Write the reviewed artifacts and checksums")
    args = parser.parse_args()
    before, after = transition(args.study)
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
