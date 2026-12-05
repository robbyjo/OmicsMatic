"""Register qualified CELLEX expression specificity and review seven existing single-cell observations."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import cellex_sources as sources
import isotwas_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "cba66deca3be0796976e42ed4db7d128d36072b8"
DIR = "docs/literature/cellex/"
REGISTRY, QUAL, SOURCE = [DIR + n for n in ("REGISTRY.json", "ORIGINAL-PACKAGED.json", "SOURCE-ROLES.json")]
GUIDE = "literature/cellex/STUDY-ROLES.md"
HANDOVER = previous.HANDOVER
NOTICE = "cellex-single-cell-methods-notice"
ENTRY = "src/main/java/org/jlinalg/omics/CellexStatistics.java"
SCOPE = ("Calculate the CELLEX 1.2.2 DET, EP, GES and NSI estimators, their nulls, empirical probabilities, "
         "specificity ranks, ESmu and ESsd in Java from original summaries. For raw counts the package runs original preprocessing "
         "or the complete upstream analysis. CELLECT LD-score enrichment is a separate pending family.")
MATRICES = {m + "." + x for m in ("det", "ep", "ges", "nsi") for x in ("esw", "esw_null", "esw_s", "pvals")} | {"esmu", "essd"}


def totals():
    old = previous.totals()
    return dict(old, reviewed_uses=old["reviewed_uses"] + 7, pending_uses=old["pending_uses"] - 7,
                missing_labels=old["missing_labels"] - 1, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1)


def verify_comparisons():
    def read(stem):
        return json.loads((ROOT / DIR / (stem + ".json")).read_bytes())

    build = read("BUILD")
    jar = build["packaged_jar_sha256"]
    require(build["status"] == "passed" and len(jar) == 64 and build["skipped_tests"] == 0
            and build["targeted_tests_passed"] == {"org.jlinalg.cli.CellexCliTest": 5, "org.jlinalg.cli.CellexSummaryTablesTest": 3,
                                                   "org.jlinalg.omics.CellexStatisticsTest": 6}, "Incomplete CELLEX package tests")
    native = read("NATIVE-ESTIMATORS")
    require(native["status"] == "passed" and native["release"] == "1.2.2"
            and build["source_sha256_lf"][ENTRY] == native["source_sha256_lf"][ENTRY], "Native estimator source differs")
    for name, digest in native["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT / name).read_bytes().replace(b"\r\n", b"\n")).hexdigest() == digest, "Changed source: " + name)
    require(set(native["cases"]) == {"float32","float64"}, "Both estimator precisions are required")
    for case in native["cases"].values():
        require(set(case["tables"]) == MATRICES and case["values_compared"] == 400140
                and case["unequal_numeric_values"] == case["nonfinite_mismatches"] == 0, "Original-summary estimator comparison failed")
    upstream = read("ORIGINAL-CONTROLS")
    require(upstream["status"] == "passed" and upstream["upstream_commit"] == native["source_commit"]
            and upstream["bridge_sha256"] == build["bridge_sha256_as_packaged"], "Original CELLEX control differs")
    for dtype in native["cases"]:
        tables = upstream["direct_vs_bridge"][dtype]
        require(tables.keys() == MATRICES and all(t["cells"] == 22230 and t["different_finite"] == 0 for t in tables.values()),
                "Incomplete original bridge controls")
        summary = upstream["direct_vs_summary_export"][dtype]
        require(len(summary) == 10 and all(t["different_finite"] == 0 for t in summary.values()), "Original summary preservation differs")
    edge = read("ORIGINAL-EDGE-CONTROLS")
    require(edge["status"] == "passed" and edge["bridge_sha256"] == build["bridge_sha256_as_packaged"]
            and edge["original_nonfinite_cells_preserved"] > 0 and edge["nonfinite_warning_visible"]
            and all(x["empty_publication"] and x["action_in_stderr"] for x in edge["failure_controls"].values()),
            "Failure diagnostics or nonfinite controls differ")
    packed = read("ORIGINAL-PACKAGED")
    require(packed["status"] == "passed" and packed["jar_sha256"] == jar and packed["compared_cells"] == 2400840
            and len(packed["comparisons"]) == 6, "Incomplete final original mouse package comparisons")
    for mode, tables in packed["comparisons"].items():
        require(tables.keys() == MATRICES and all(t["cells"] == 22230 and t["different_finite"] == 0
                and t["maximum_absolute_error"] == 0 for t in tables.values()), "Mouse comparison differs: " + mode)
    require(set(packed["comparisons"]) == {m+"-"+d for m in ("auto","hybrid","original") for d in ("float32","float64")}, "Missing raw count precision or engine")
    for dtype in native["cases"]:
        saved = packed["prepare_score"][dtype]
        require(saved["python_unavailable"] and len(saved["summary_tables"]) == 10
                and saved["native_scores"].keys() == MATRICES and all(t["different_finite"] == 0
                for t in [*saved["summary_tables"].values(), *saved["native_scores"].values()]), "Saved-summary native scoring differs")
    rejection = packed["modified_summary_manifest_check"]
    require(rejection == dict(exit_code=2, action_visible=True, no_score_tables=True), "Modified summary input diagnostics changed")
    study_references = read("P192-PUBLIC-REFERENCES")
    require(study_references["doi"] == "10.1016/j.ajhg.2024.10.001" and len(study_references["objects"]) == 13
            and all(o["full_generation_readback_verified"] and o["generation"] and len(o["sha256"]) == 64
                    for o in study_references["objects"]), "Incomplete published P192 reference recovery")
    verify_cohorts(read("P192-QUALIFICATION"), jar)


def verify_cohorts(study, jar):
    require(study["jar_sha256"] == jar and study["cellex_version"] == "1.2.2"
            and study["rtol"] == 5e-7 and study["atol"] == 1e-8, "P192 software or tolerances differ")
    expected = {"KOBS": (10979,11), "CRYO": (13492,16), "RYSA": (16387,13)}
    require(study["cohorts"].keys() == expected.keys(), "A P192 study cohort is missing")
    for name, (genes, types) in expected.items():
        cohort = study["cohorts"][name]
        require(cohort["retained_genes"] == genes and cohort["engines"].keys() == {"default","original","prepare-score"},
                "Incomplete original and Java modes: " + name)
        for mode, result in cohort["engines"].items():
            require(result["outputs"].keys() == MATRICES, "Missing study output tables: " + name + "/" + mode)
            require(result["total_cells_compared"] == 18 * genes * types and result["all_axis_orders_match"]
                    and result["numerically_different"] == result["nonfinite_disagreements"] == result["outside_tolerance"] == 0,
                    "Observed complete P192 release comparison differs: " + name + "/" + mode)
            if mode == "prepare-score":
                saved = result["prepared_input_verification"]
                require(saved["upstream_summaries"] == 10 and saved["all_source_and_score_digests_verified"]
                        and saved["effective_dtype"] == "float32" and saved["engine"] == "native", "P192 saved summaries differ")
            for key, table in result["outputs"].items():
                require(table["identical_axis_membership"] and table["identical_axis_order"] and table["cells"] == types * genes
                        and table["matched_finite"] + table["matched_nonfinite"] == table["cells"]
                        and table["nonfinite_mask_or_sign_disagreements"] == table["outside_tolerance"] == 0,
                        "Study output differs: " + "/".join((name, mode, key)))
                if key in ("esmu", "essd"):
                    require(table["within_cell_type_gene_ranks"]["rank_disagreements"] == 0, "Aggregate ranking differs: " + name)
                require(table["exact_or_matched_nonfinite"] == table["cells"] and table["max_finite_absolute_difference"] == 0
                        and table["finite_rmse"] == 0, "Study numerical parity differs: " + "/".join((name, mode, key)))


def review_provider(tid, records, papers, ledger, registry, tools):
    item, = [t for t in tools if t["id"] == tid]
    definition, = [t for t in registry if t["id"] == tid]
    status = "method-overlap" if tid == "scater" else "missing"
    require(set(item["papers"]) == records.keys() and item["implementation_status"] == definition["current_coverage"] == status,
            "Prior coverage or paper membership differs: " + tid)
    pending = {pid: role for pid, role in records.items() if not role.get("prior_review")}
    rendered = review_uses(papers, ledger, tid, pending, SOURCE)
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in records:
            continue
        use, = [u for u in paper["tools"] if u["tool_id"] == tid]
        review, = [u for u in ledger["reviews"] if u["tool_id"] == tid and u["pmcid"] == paper["pmcid"]]
        spec = records[pid]
        if pid not in pending:
            anchor, = [a for a in spec["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"]]
            require(use["use_summary"] == review["use_summary"], "Existing use and ledger disagree")
            if tid == "cellex":
                # Preserve the original study attribution and its first review, but refresh its dated implementation status.
                for target in (use, review):
                    target["implementation_scope_note"] = spec["scope"]
                    target["current_implementation_qualification"] = QUAL
            rendered[pid] = dict(primary=anchor, use_summary=use["use_summary"])
            continue
        for target in (use, review):
            target.update(evidence_source_kind="primary-jats", evidence_locator=use["evidence_locator"],
                          version_reported=spec["version_reported"])
            if "version_paragraph" in spec:
                target["version_evidence"] = dict(doi=paper["doi"], paragraph=spec["version_paragraph"])
            if "archive_version" in spec:
                target.update(archived_release=spec["archive_version"], archived_release_source=spec["archive"])
            if "author_code" in spec:
                target["additional_study_evidence"] = spec["author_code"]["url"]
    scope = SCOPE if tid == "cellex" else " ".join(spec["scope"] for spec in records.values())
    definition["coverage_note"] = scope
    item.update(coverage_note=scope, implementation_scope=scope, source_role_qualification=SOURCE, source_roles_reviewed=len(records),
                current_documentation="docs/" + GUIDE, validation_note=scope)
    if tid == "cellex":
        definition.update(current_coverage="native-subset-validated", existing_source=ENTRY)
        item.update(current_coverage=definition["current_coverage"], implementation_status=definition["current_coverage"],
                    existing_source=ENTRY, implementation_source=ENTRY, current_qualification=QUAL, study_qualification=DIR+"P192-QUALIFICATION.json",
                    estimator_qualification=DIR+"NATIVE-ESTIMATORS.json", current_documentation=DIR+"WORKFLOW.md",
                    original_component_command="cellex specificity --engine original", original_component_family_credit=0,
                    public_CLI_available=True, global_CLI_dispatch_available=True, new_scoped_integration_credit=1,
                    new_native_family_credit=1, new_upstream_family_credit=0,
                    validation_note="All 18 outputs were compared to the original 1.2.2 release on the authors' mouse example and three complete deposited P192 cohorts.")
    return item, rendered


def transition(cache):
    verify_comparisons()
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == previous.totals(), "isoTWAS catalog differs")
    source = sources.census(ROOT,DATA,papers,cache)
    groups = [review_provider(tid,roles,papers,ledger,registry,tools) for tid,roles in source["roles"].items()]
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]), pending_tool_use_reviews=expected["pending_uses"],
                   cellex_qualification=QUAL, cellex_and_related_roles=SOURCE)
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
                                               including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry) == expected, "Updated catalog totals differ")
    after = {n: encode(v) for n,v in zip([*keys, REGISTRY,SOURCE], [papers,tools,summary,ledger,registry,source])}
    notice = ("Cell-type expression specificity and seven related software uses",
              f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              "CELLEX provides 18 specificity tables from annotated counts or saved release summaries. Seven newly reviewed paper observations cover cell-type annotation, communication, dimensionality reduction, accessibility and composition.",
              "Raw counts require the original CELLEX 1.2.2 environment. Use prepare to save the ten summaries for subsequent Java scoring. P192 donor and cell-type selections differ across deposits. CELLECT enrichment and the seven related software operations still need separate qualification.",
              GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice, guide_label="Software, study inputs and qualification limits"))
    handover = before[HANDOVER].decode()
    changes = [
        ("**281 tool families**", "**282 tool families**"), ("60 native Java families", "61 native Java families"),
        ("2,820 have individually reviewed sources and 51 await review", "2,827 have individually reviewed sources and 44 await review"),
        ("204 missing labels", "203 missing labels"), ("[Effective registry](isotwas/REGISTRY.json)", "[Effective registry](cellex/REGISTRY.json)"),
        ("CELLEX and CELLECT are promising next targets because all three P192 cohorts have public counts and cell-type annotations, and Table S1 supplies enrichment results. ", ""),
        ("\n\nThe isoTWAS 1.0.0 commands", "\n\nCELLEX 1.2.2 now computes four specificity estimators and their aggregate scores in Java from original summaries. Original preprocessing is available for count matrices. All 18 outputs were compared in the authors' mouse benchmark and three deposited human adipose cohorts. "
         "CELLECT 1.3.0 remains the P192 follow-up. Qualify its annotations and stratified LD-score regression against Table S1 using the documented cohort labels. "
         "[Commands and prerequisites](cellex/WORKFLOW.md) · [Study comparisons](cellex/P192.md) · [Single-cell software roles](cellex/STUDY-ROLES.md)\n\n"
         "The higher-priority cross-study target is Souporcell. P008 and P032 used it to separate pooled cells by donor genotype. P032 also matched donor VCFs across wells. "
         "Start with the upstream four-donor benchmark, then verify the separate cross-well matching step. [Original Demuxlet benchmark](https://github.com/wheaton5/souporcell#practicetesting-data-set-demuxlet-paper-data)\n\nThe isoTWAS 1.0.0 commands")]
    for old,new in changes:
        require(handover.count(old) == 1, "Handover baseline changed: " + old)
        handover = handover.replace(old,new)
    after[HANDOVER] = handover.encode()
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    old, new = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
