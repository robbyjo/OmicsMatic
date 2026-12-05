"""Review seven existing human omics observations and admit the isoTWAS 1.0.0 burden test."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import igraph_catalog as previous
import isotwas_sources as sources
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "802f3148c2d97f0404d5479ecbfaaaf07cb674e7"
DIR = "docs/literature/isotwas/"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "ORIGINAL-COMPARISON.json"
SOURCE = DIR + "SOURCE-ROLES.json"
GUIDE = "literature/isotwas/STUDY-ROLES.md"
HANDOVER = previous.HANDOVER
NOTICE = "isotwas-burden-methods-notice"
ENTRY = "src/main/java/org/jlinalg/cli/IsoTwasBurden.java"
SCOPE = ("Test a supplied transcript model against GWAS summary statistics and paired LD with the "
         "isoTWAS 1.0.0 burdenTest operation. Screen genes, confirm transcripts and apply the P108 FDR procedure to a complete supplied testing family. The original R backend also runs burdenTest.")


def totals():
    old = previous.totals()
    return dict(old, reviewed_uses=old["reviewed_uses"] + 7, pending_uses=old["pending_uses"] - 7,
                missing_labels=old["missing_labels"] - 1, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1)


def verify_comparisons():
    def read(name):
        return json.loads((ROOT / DIR / name).read_bytes())

    build = read("BUILD.json")
    jar = build["packaged_jar_sha256"]
    require(build["status"] == "passed" and len(jar) == 64 and build["skipped_tests"] == 0 and
            build["targeted_tests_passed"] == {"org.jlinalg.cli.IsoTwasBurdenTest": 6, "org.jlinalg.cli.IsoTwasStagewiseTest": 5},
            "Incomplete packaged isoTWAS build")
    burden = read("ORIGINAL-COMPARISON.json")
    require(burden["status"] == "passed" and burden["jar_sha256"] == jar and burden["package_version"] == "1.0.0"
            and burden["software_commit"] == "f9563cd9018129f1e1c5548570968d1d18066977"
            and burden["original_burden_source_sha256"] == "0630163d668de2ee8446f222c109a30d01140b43dd182e4e49964013d9fd44d8",
            "Original burden evidence changed")
    cases = burden["cases"]
    require(set(cases) == {f"{engine}-{a}" for engine in ("original", "native") for a in ("alt","ref","default")},
            "Incomplete model, allele or permutation control")
    for case in cases.values():
        require(case["genes"] == 3 and case["transcripts"] == 10
                and case["ordered_features_and_top_SNP"] == case["empirical_counts"] == "passed"
                and case["maximum_absolute_difference"] == dict.fromkeys(("Z","P","permute.P","topSNP.P"),0.0),
                "Original vs packaged burden mismatch")
    diagnostics = burden["diagnostics"]
    require(len(diagnostics) == 9 and all(v["status"] == "passed" for v in diagnostics.values())
            and diagnostics["duplicate-missing-r"]["expected_exit"] == 3
            and diagnostics["duplicate-native"]["expected_exit"] == 2, "Missing runtime and no-result checks")
    published = burden["published"]
    require(set(published["archived_vignette"]["fields_matching_at_published_precision"].values()) == {10}
            and published["published_adult_cortex"]["agreements"]["same_signed_Z"] == 0
            and published["published_adult_cortex"]["agreements"]["reverse_signed_Z"] == 10
            and published["published_adult_cortex"]["agreements"]["same_permutation_P"] == 8,
            "Published results or the recorded allele/permutation differences changed")
    control = read("BURDEN-CONTROLS.json")
    require(control["status"] == "passed" and control["jar_sha256"] == jar and control["number_of_cli_calls"] == 35,
            "Burden software controls differ")
    stage = read("STAGEWISE-COMPARISON.json")
    require(stage["status"] == "passed" and stage["jar_sha256"] == jar and stage["package_version"] == "1.0.0"
            and stage["acat_version"] == "0.91" and stage["study_cases"] == 30
            and stage["compared_gene_rows"] == 460337 and stage["compared_transcript_rows"] == 1498428
            and stage["all_ordered_labels_and_decisions_equal"] and stage["max_relative_error"] <= 1e-11
            and stage["max_absolute_error"] <= 1e-12, "Full published tissue/trait table parity differs")
    controls = stage["controls"]
    expected = {"vignette-p","vignette-z","vignette-study","endpoints","ties","no-screened-genes","mixed-endpoints","missing"}
    require(set(controls) == expected and controls["endpoints"]["both_endpoint_warnings_present"], "Incomplete stagewise controls")
    for name, result in controls.items():
        if name in ("missing","mixed-endpoints"):
            require(result["exit"] == 2 and result["results_absent"] and result["warnings_present"], "Unusable rejection: " + name)
        else:
            require(result["all_ordered_ids_and_decisions_equal"] and result["max_relative_error"] <= 1e-11,
                    "Stagewise control differs: " + name)
            if name.startswith("vignette"):
                require(result["genes_rows"] == 3 and result["transcripts_rows"] == 10, "Incomplete release example")


def review_provider(tid, records, papers, ledger, registry, tools):
    item, = [t for t in tools if t["id"] == tid]
    definition, = [t for t in registry if t["id"] == tid]
    require(set(item["papers"]) == records.keys() and item["paper_count"] == len(records)
            and item["implementation_status"] == definition["current_coverage"] == "missing",
            "Unexpected prior paper membership or provider status: " + tid)
    rendered = review_uses(papers, ledger, tid, records, SOURCE)
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in records:
            continue
        role = records[pid]
        use, = [u for u in paper["tools"] if u["tool_id"] == tid]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == tid and r["pmcid"] == paper["pmcid"]]
        for target in (use, review):
            target.update(evidence_source_kind="primary-jats", evidence_locator=use["evidence_locator"],
                          version_reported=role["version_reported"], version_evidence=role["version_evidence"],
                          version_reported_near_name=role["version_reported"] if tid == "cellect" else None)
            if "author_code" in role:
                target["additional_study_evidence"] = role["author_code"]["url"]
    scope = SCOPE if tid == "isotwas" else next(iter(records.values()))["scope"]
    definition["coverage_note"] = scope
    item.update(coverage_note=scope, implementation_scope=scope, source_role_qualification=SOURCE,
                source_roles_reviewed=len(records), current_documentation="docs/" + GUIDE)
    if tid == "isotwas":
        definition.update(current_coverage="native-subset-validated", existing_source=ENTRY)
        item.update(current_coverage=definition["current_coverage"], existing_source=ENTRY,
                    implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                    current_qualification=QUAL, stagewise_qualification=DIR + "STAGEWISE-COMPARISON.json",
                    stagewise_source="src/main/java/org/jlinalg/cli/IsoTwasStagewise.java", original_component_command="isotwas burden --engine original",
                    original_component_family_credit=0, public_CLI_available=True, global_CLI_dispatch_available=True,
                    new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                    validation_note="The burden test matched original release models, LD and GWAS. Stagewise results matched the original R functions on 30 published tissue/trait input families.")
    else:
        item["validation_note"] = scope
    return item, rendered


def transition(cache):
    verify_comparisons()
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "igraph predecessor differs")
    source = sources.census(ROOT, DATA, papers, cache)
    groups = [review_provider(tid, records, papers, ledger, registry, tools) for tid, records in source["roles"].items()]
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, implementation_status_counts=dict(counts),
                   reviewed_tool_uses=len(ledger["reviews"]), pending_tool_use_reviews=expected["pending_uses"],
                   isotwas_qualification=QUAL, isotwas_and_related_roles=SOURCE)
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
                                               including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Catalog totals differ after the review")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY, SOURCE], [papers, tools, summary, ledger, registry, source])}
    notice = ("Isoform association and six related human omics methods",
        f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
        f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
        f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
        "The isoTWAS burden and stagewise commands are available. Six additional reviews document cell-type enrichment, differential splicing, duplicate-read QC and Bayesian shrinkage.",
        "Check model allele orientation against the GWAS and supply a complete eligible tissue/trait family for FDR. The six additional tools await qualification. Study-specific inputs and access requirements appear in the linked review.",
        GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice,
                                      guide_label="Study inputs, source versions and replay limits"))
    handover = before[HANDOVER].decode()
    changes = [
        ("# Omics toolbox handover, 2026-12-04", "# Omics toolbox handover, 2026-12-05"),
        ("**280 tool families**", "**281 tool families**"), ("59 native Java families", "60 native Java families"),
        ("2,813 have individually reviewed sources and 58 await review", "2,820 have individually reviewed sources and 51 await review"),
        ("205 missing labels", "204 missing labels"),
        ("[Effective registry](igraph/REGISTRY.json)", "[Effective registry](isotwas/REGISTRY.json)"),
        ("\n\nThe igraph commands cover",
         "\n\nThe isoTWAS 1.0.0 commands cover the per-transcript burden test and stagewise association testing. The stagewise comparison used both original cortex association workbooks across all 15 traits. "
         "CELLEX and CELLECT are promising next targets because all three P192 cohorts have public counts and cell-type annotations, and Table S1 supplies enrichment results. "
         "[Burden test](isotwas/NATIVE.md) · [Stagewise testing](isotwas/STAGEWISE.md) · [Original burden comparison](isotwas/ORIGINAL-COMPARISON.json) · [Independent discovery worksheet comparison](isotwas/SELECTED-TABLES.md) · [Seven study uses and input availability](isotwas/STUDY-ROLES.md)"
         "\n\nThe igraph commands cover")]
    for old, new in changes:
        require(handover.count(old) == 1, "Handover baseline changed")
        handover = handover.replace(old, new)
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
