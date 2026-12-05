"""Register original scCODA 0.1.9 HMC and review CIBERSORTx in two frozen papers."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import sccoda_sources as sources
import souporcell_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "4dbf412618559e7acfda1af53ad01530c2c14dd9"
DIR = "docs/literature/sccoda/"
REGISTRY, QUAL, SOURCE = (DIR + n for n in ("REGISTRY.json","FIT-PACKAGED.json","SOURCE-ROLES.json"))
HANDOVER = previous.HANDOVER
GUIDE = "literature/sccoda/WORKFLOW.md"
NOTICE = "sccoda-compositional-model-notice"
ENTRY = "src/main/java/org/jlinalg/cli/SccodaCli.java"
SCOPE = ("Fit scCODA 0.1.9 models to sample-by-cell-type counts with the original CPU HMC runtime. "
         "Native Java aggregates cell annotations and recalculates posterior inclusion, credible effects, expected counts and fold changes at a chosen expected FDR.")
CIBERSORT_SCOPE = ("Two studies used CIBERSORTx for human bulk RNA deconvolution. P046 used a matched cortex single-cell reference. "
                   "P148 used the LM22 immune-cell signature. CIBERSORTx execution remains pending.")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, upstream=old["upstream"]+1, missing_labels=old["missing_labels"]-1,
                reviewed_uses=old["reviewed_uses"]+2, pending_uses=old["pending_uses"]-2)


def load(stem):
    return json.loads((ROOT/DIR/(stem+".json")).read_bytes())


def verify_native(jar):
    evidence = load("EFFECTS-COMPARISON")
    require(evidence["jar_sha256"] == jar and evidence["original_release"] == "0.1.9" and evidence["status"] == "passed",
            "Wrong release or package for posterior comparisons")
    require(evidence["original_result_classes_sha256"] == "81f72e7aa4ae843984dd07297399134b1f964e69bf910f1020eb84073d924b89"
            and evidence["fdr_targets"] == [0,.05,.2,1] and len(evidence["input_modes"]) == 3, "Incomplete posterior test")
    actual = evidence["saved_posterior_comparisons"]
    require(actual.keys() == {"published","factorial","p046-sh4","p046-sh7","p225-all"}, "Expected five software comparisons")
    for key, case in actual.items():
        require(case["mode_and_fdr_runs"] == 12 and case["all_credible_decisions_equal"] and case["all_applied_thresholds_equal"]
                and case["all_ordered_indices_equal"] and case["finite_and_nonfinite_checks_passed"] and case["original_adjacent_fit_statistics_checked"] == 8
                and case["compared_numeric_values"] == 72*case["dimensions"]["covariates"]*case["dimensions"]["cell_types"],
                "Posterior comparison differs: "+key)
    require(actual["published"]["linked_unreportable_warnings"] == 8, "The rejected original benchmark lost its warning")
    require(len(evidence["constructed_edge_cases"]) == 6
            and all(c["all_credible_decisions_equal"] and c["matching_numeric_fields"] == 5
                    for levels in evidence["constructed_edge_cases"].values() for c in levels.values()), "Missing edge controls")
    unicode = load("AGGREGATE-UNICODE")
    require(unicode["jar_sha256"] == jar and unicode["status"] == "passed" and unicode["input_rows"] == 6 and unicode["retained_rows"] == 5
            and unicode["all_count_cells_equal"] and unicode["ordered_type_and_sample_labels_equal"]
            and unicode["aligned_covariate_values_equal"] and unicode["missing_label_warning"], "Aggregate from_scanpy comparison changed")


def verify_study_and_fit(jar):
    fit = load("FIT-PACKAGED")
    require(fit["jar_sha256"] == jar and fit["tested_source_version"] == "0.1.9"
            and fit["benchmark_archive_sha256"] == load("BENCHMARK-REFERENCE")["sha256"], "Original runtime or benchmark differs")
    require(fit["cases"].keys() == {"published","factorial","fixed-step"}, "Incomplete original runtime controls")
    for key, (ref, draws) in {"published":("4",15000), "factorial":("8",900), "fixed-step":("4",2000)}.items():
        case = fit["cases"][key]
        require(case["settings"]["retained_draws"] == draws and case["reference"] == ref and case["original_axes_identical"],
                "Source model dimensions or reference differ: "+key)
        frozen = case["frozen_original_posterior_rescoring"]
        require(frozen.keys() == {"effects","intercepts"} and all(t["values"] > 0 and t["unequal_values"] == 0 for t in frozen.values()),
                "Original deterministic summaries differ: "+key)
        require(len(case["full_parameter_and_diagnostic_arrays"]) > 5 and "effects" in case["complete_tables"],
                "Missing original sampling comparisons: "+key)
    short = fit["short_controls"]
    require(short["direct_retained_draws"] == [1,2,3] and short["direct_output_sets_present"] and short["packaged_retained_draws"] == 1
            and short["original_undefined_statistics_retained"] and short["short_draw_and_nonfinite_warnings"], "Short-chain control differs")
    require(fit["fixed_seed_original_repeat"]["posterior_comparison"], "Missing independent source repeat")
    failed = load("UNREPORTABLE-CONTROL")
    require(failed["qualified_jar_sha256"] == jar and failed["inference_status"] == "unreportable" and failed["accepted_draws"] == 0
            and failed["retained_draws"] == failed["divergent_draws"] == 15000 and failed["original_trace_hash_verified_privately"]
            and failed["additional_zero_accepted_and_all_divergent_boundaries"], "Missing genuine failed-fit retention or diagnostic")
    source = load("STUDY-INPUTS")
    require(source["P225"]["donors"] == 20 and source["P225"]["cell_types"] == 17 and "P046" in source,
            "Published sample or cell-type input differs")
    aggregate = load("STUDY-AGGREGATION")
    require(aggregate["jar_sha256"] == jar and aggregate["version"] == "0.1.9" and aggregate["samples"] == 12
            and aggregate["cell_types"] == 8 and aggregate["compared_count_cells"] == 96
            and aggregate["all_packaged_and_original_counts_equal_published_after_axis_alignment"] and aggregate["all_replicate_covariates_identical"],
            "P046 observed aggregate differs")
    study = load("STUDY-COMPARISON")
    require(study["jar_sha256"] == jar and study["scCODA"] == "0.1.9"
            and study["fits"].keys() == {"P046-sh4","P046-sh7","P225-all"}, "Study model coverage differs")
    for name, case in study["fits"].items():
        require(case["retained_per_chain"] == 15000 and len(case["chains"]) == 3
                and len(case["independent_0.05_credible_decisions_matching_packaged"]) == 2
                and set(case["between_chain_diagnostics_three_independent_executions"]) == {"alpha","beta"},
                "Missing study chain diagnostics: "+name)
        saved = case["same_packaged_posterior_original_package_reread"]
        require(saved.keys() == {"effects.tsv","intercepts.tsv"} and all(t["numeric_entries"] > 0 for t in saved.values()),
                "Incomplete study postprocessing: "+name)


def verify_receipts():
    build = load("BUILD")
    jar = build["jar_sha256"]
    require(build["status"] == "passed" and len(jar) == 64 and build["skipped_tests"] == 0
            and build["targeted_tests_passed"] == {"org.jlinalg.cli.SccodaCliTest":5,"org.jlinalg.cli.SccodaEffectsTest":8}
            and build["normal_entry_help"] == dict.fromkeys(("aggregate","fit","effects"),True), "Incomplete package tests")
    for result in build["recovery_controls"].values():
        require(result["exit"] in (2,3) and result["terminal_warning"] and result["warning_file"]
                and result["manifest"] and not result["scientific_results_published"], "Recovery control differs")
    ref = load("BENCHMARK-REFERENCE")
    require(ref["source_doi"] == "10.5281/zenodo.6473255" and ref["full_generation_readback"] and ref["readback_identical_to_source"]
            and ref["sha256"] == "e2d5967d36215770b5647386aeaabb2eca740dff47a2d63253906fe8e099e3eb", "Published simulation benchmark differs")
    verify_native(jar)
    verify_study_and_fit(jar)


def review(papers, tools, registry, ledger, cache):
    evidence = sources.census(ROOT, DATA, papers, cache)
    groups = []
    for tid, roles in evidence["roles"].items():
        item, = [t for t in tools if t["id"] == tid]
        definition, = [t for t in registry if t["id"] == tid]
        require(set(item["papers"]) == roles.keys() and definition["current_coverage"] == item["implementation_status"] == "missing",
                "Prior implementation or paper set changed: "+tid)
        if tid == "cibersort":
            rendered = review_uses(papers, ledger, tid, roles, SOURCE)
            definition["coverage_note"] = CIBERSORT_SCOPE
            item.update(coverage_note=CIBERSORT_SCOPE, implementation_scope=CIBERSORT_SCOPE, current_documentation=DIR+"STUDY-ROLES.md",
                        source_role_qualification=SOURCE, source_roles_reviewed=2)
        else:
            rendered = roles
            definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
            item.update(definition, implementation_status=definition["current_coverage"], implementation_scope=SCOPE, implementation_source=ENTRY,
                        current_documentation="docs/"+GUIDE, current_qualification=QUAL, native_component_commands=["sccoda aggregate","sccoda effects"],
                        native_component_qualifications=[DIR+"AGGREGATE-UNICODE.json", DIR+"EFFECTS-COMPARISON.json"],
                        native_component_family_credit=0, source_role_qualification=SOURCE, study_qualification=DIR+"STUDY-COMPARISON.json",
                        new_scoped_integration_credit=1, new_upstream_family_credit=1, new_native_family_credit=0,
                        public_CLI_available=True, global_CLI_dispatch_available=True,
                        validation_note="Original CPU HMC qualifies the family. Native code aggregates inputs and reevaluates saved posteriors. "
                                        "Use reported sampling diagnostics and study-specific model details when interpreting results.")
        for pid, role in roles.items():
            paper, = [p for p in papers if p["paper_id"] == pid]
            use, = [u for u in paper["tools"] if u["tool_id"] == tid]
            reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == tid and r["pmcid"] == paper["pmcid"]]
            require(use["use_summary"] == reviewed["use_summary"] == role["use_summary"] and use["evidence_paragraph_sha256"]
                    == reviewed["evidence_paragraph_sha256"] == role["primary"]["paragraph_sha256"], "Prior paper attribution changed")
            for target in (use,reviewed):
                target.update(implementation_scope_note=role["scope"], reported_software_name=role["reported_name"],
                              current_source_role_qualification=SOURCE)
                if tid == "sccoda":
                    target["current_implementation_qualification"] = QUAL
                else:
                    target["version_reported"] = role["version_reported"]
        groups.append((item,rendered))
    return evidence, groups


def handover(raw):
    text = raw.decode()
    changes = [("**283 tool families**", "**284 tool families**"), ("222 upstream integrations","223 upstream integrations"),
               ("2,827 have individually reviewed sources and 44 await review","2,829 have individually reviewed sources and 42 await review"),
               ("202 missing labels","201 missing labels"), ("[Effective registry](souporcell/REGISTRY.json)","[Effective registry](sccoda/REGISTRY.json)")]
    for old,new in changes:
        require(text.count(old) == 1, "Handover baseline changed: "+old)
        text = text.replace(old,new)
    old, = [p for p in text.split("\n\n") if p.startswith("The next cross-study priority is scCODA 0.1.9")]
    new = ("scCODA 0.1.9 fits compositional models from sample counts. Java aggregates cell labels and recalculates credible effects and expected counts from a saved posterior. "
           "P046 reported the release and published both Condition contrasts. P225 released donor counts but omitted the original model design and reference cell type. "
           "One simulation fit accepted zero draws and flagged all 15,000 as divergent. Its credible calls are unreportable. Inspect divergences and compare independent chains before interpreting other fits. "
           "CIBERSORTx bulk deconvolution in P046 and P148 remains pending. "
           "[Commands and prerequisites](sccoda/WORKFLOW.md) · [Study comparisons](sccoda/STUDIES.md) · [Posterior checks](sccoda/EFFECTS.md) · [Paper roles](sccoda/STUDY-ROLES.md)\n\n"
           "The next cross-study GWAS priority is DeepRVAT gene impairment scoring in P141 and P154. P141 averaged 30 pretrained models using 34 annotations. "
           "Benchmark score generation on public inputs. The studies’ individual-level UK Biobank cohort analyses require controlled access. "
           "[Paper software release](https://doi.org/10.5281/zenodo.12742874) · [Pretrained model workflow](https://deeprvat.readthedocs.io/en/latest/pretrained_models.html)")
    return text.replace(old,new).encode()


def transition(cache):
    verify_receipts()
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,previous.REGISTRY,HANDOVER]}
    keys = [*META[:3],META[7]]
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*keys,previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == previous.totals(), "Souporcell predecessor differs")
    evidence, groups = review(papers,tools,registry,ledger,cache)
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, implementation_status_counts=dict(counts), sccoda_qualification=QUAL,
                   sccoda_and_bulk_composition_sources=SOURCE, reviewed_tool_uses=len(ledger["reviews"]), pending_tool_use_reviews=expected["pending_uses"])
    summary["integration_family_counts"].update(scoped=expected["scoped_families"],upstream=expected["upstream"],
                                               including_existing_adapters=expected["scoped_families"]+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry) == expected, "Updated scCODA catalog totals differ")
    after = {n:encode(v) for n,v in zip([*keys,REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,evidence])}
    notice = ("Sample-level cell composition with scCODA",
              f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              SCOPE, "Use the pinned runtime for HMC fits. Inspect reference cell type, model design, divergences and posterior uncertainty. "
                     "CIBERSORTx bulk deconvolution in P046 and P148 remains pending.", GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    after[HANDOVER] = handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args = parser.parse_args()
    old,new = transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(totals(),indent=2))
