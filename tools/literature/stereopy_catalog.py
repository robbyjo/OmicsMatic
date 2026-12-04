"""Admit the paper-scoped Stereopy operations after independent public-data comparisons."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess

import gsmap_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "188fe422fb02f37078dbbaec36577e59902e90d4"
DIR = "docs/literature/stereopy/"
REGISTRY = DIR + "REGISTRY.json"
SOURCE = DIR + "SOURCE-ROLES.json"
QUAL = DIR + "QUALIFICATION.json"
ENTRY = "src/main/java/org/jlinalg/cli/StereopyCli.java"
SCOPE = ("Stereopy GEF and GEM conversion to AnnData, native Java binning of count-based tissue GEM "
         "under the 1.1.0 default rules, and H5AD-to-Seurat conversion with the upstream R script.")
ACTION = ("Select the matching Stereopy and GEFpy versions and inspect WARNINGS.md on a failed or skipped run. "
          "Craniofacial bin-30 replay requires the original tissue GEF. The adrenal GEO deposit supplies "
          "molecule counts for tissue binning and separate segmented-cell H5ADs.")


def totals():
    return dict(previous.totals(), scoped_families=267, upstream=213, missing_labels=194)


def qualification():
    """Bind the catalog credit to actual whole-sample comparisons and counterexamples."""
    directory = ROOT / DIR
    names = ["SOURCE-ROLES.json", "ADRENAL-STUDY.json", "ADRENAL-REFERENCE-GCS.json", "ADRENAL-RDS.json",
             "RDS-QUALIFICATION.json", "RDS-REFERENCE-GCS.json", "FACE-DIRECT.json", "FACE-PACKAGED.json",
             "FACE-COUNTS.json", "FACE-REFERENCE-GCS.json", "JAVA-QUALIFICATION.json", "UPSTREAM-CONTROLS.json",
             "UPSTREAM-CELLBIN.json", "UPSTREAM-TISSUE-AXES.json", "UPSTREAM-NATIVE.json",
             "UPSTREAM-RUNTIMES.json", "UPSTREAM-DEPLOYMENT.json", "CHECKPOINT-WARNING.json"]
    receipts = {name: read(directory / name) for name in names}
    study = receipts["ADRENAL-STUDY.json"]
    sections = study["cases"]
    require(set(sections) == {"GSM8874476", "GSM8874477", "GSM8874478"}, "Adrenal GEO series changed")
    for accession, case in sections.items():
        paths = {"direct", "native", "adapter"}
        if accession == "GSM8874478":
            paths.update(["final-native", "final-adapter"])
        require(set(case["comparisons"]) == paths, "Missing complete sample paths for " + accession)
        for key, result in case["comparisons"].items():
            require(result["status"] == "all_axes_and_nonzero_counts_match" and
                    (key == "direct" or result["cli_input_and_scientific_output_sha256_verified"]),
                    "Whole-study counts, axes or provenance differed")
    expected_totals = dict(sections=3, gem_records=311944347, bins=268597, nonzero_pairs=212370650, total_midcount=449170140)
    require(study["section_totals"] == expected_totals, "Unexpected complete sample totals")
    software = receipts["JAVA-QUALIFICATION.json"]
    jar = software["final_package"]["sha256"]
    for name in ["UPSTREAM-CONTROLS.json", "UPSTREAM-CELLBIN.json", "UPSTREAM-TISSUE-AXES.json", "UPSTREAM-NATIVE.json", "RDS-QUALIFICATION.json"]:
        require(receipts[name]["jar_sha256"] == jar, "JAR identity differs in " + name)
    converted = receipts["UPSTREAM-CONTROLS.json"]["cases"]
    require(len(converted) == 11 and all(r["identical_matrix_and_annotations"] for r in converted),
            "Original-release positive controls incomplete")
    native = receipts["UPSTREAM-NATIVE.json"]["cases"]
    require(len(native) == 3 and all(r["identical_axes_coordinates_and_counts"] for r in native),
            "Incomplete native reference comparisons")
    cell = next(v for v in receipts["UPSTREAM-CELLBIN.json"]["cases"] if v["case"] == "bad-legacy")
    axis = next(v for v in receipts["UPSTREAM-TISSUE-AXES.json"]["cases"] if v["case"] == "bad-old-required-ids")
    require(cell["exit"] == 2 and cell["h5ad_admitted"] is False and cell["direct_original_mismatched_cell_gene_entries"] > 0,
            "Known upstream cell-count corruption was admitted")
    require(axis["packaged_exit"] == 2 and axis["h5ad_admitted"] is False and axis["original_primary_ids_matching_input"] == 0,
            "Known upstream primary identifier corruption was admitted")
    profiles = receipts["UPSTREAM-DEPLOYMENT.json"]["profiles"]
    versions = [p["stereopy"] for p in profiles]
    require(versions == ["0.12.1", "1.1.0", "1.5.1"] and all(p["matrix_axes_coordinates_annotations_and_raw_equal"] for p in profiles),
            "A pinned installation failed independent replay")
    require(len(receipts["RDS-QUALIFICATION.json"]["negative_controls"]) == 5 and
            receipts["RDS-REFERENCE-GCS.json"]["files"]["section.rds"]["full_generation_readback_verified"], "RDS controls or recovery missing")
    warning = receipts["CHECKPOINT-WARNING.json"]
    comparison = warning["package_comparison"]
    require(comparison["original_sha256"] == jar and comparison["changed_entry"] == "org/jlinalg/cli/StereopyCli.class"
            and comparison["uncompressed_entries_compared"] == comparison["byte_identical_entries"] + 1
            and warning["skipped_checkpoint"]["exit"] == 2 and warning["skipped_checkpoint"]["published_results"] is False
            and warning["supplied_checkpoint"]["exit"] == 0 and warning["tests"]["passed"] == 6,
            "The checkpoint diagnostic update changed scientific code or failed its original-release repeat")
    return dict(jar_sha256=jar, diagnostic_update_jar_sha256=comparison["patch_sha256"], final_jar_verified=True,
                source_profiles=versions,
                source_role_census_papers=250, directly_attributed_papers=["P094", "P117"],
                whole_adrenal_tissue_samples_compared=3, native_whole_sample_counts_equal=True,
                packaged_whole_sample_counts_equal=True, adrenal_totals=expected_totals,
                known_cellbin_corruption_rejected=True, known_tissue_gene_id_corruption_rejected=True,
                public_original_craniofacial_gef_used=False, whole_tool_qualified=False, whole_paper_reproduced=False,
                evidence_sha256={n:hashlib.sha256((directory/n).read_bytes()).hexdigest() for n in names})


def transition(cache):
    paths = [*META, SUMS, previous.REGISTRY]
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT) for p in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Unexpected previous catalog")
    definition = next(t for t in registry if t["id"] == "stereopy")
    tool = next(t for t in tools if t["id"] == "stereopy")
    source = read(ROOT / SOURCE)
    verify_roles(papers, cache, source, patterns={"stereopy": re.compile(definition["pattern"], re.I)})
    roles = source["roles"]["stereopy"]
    require(set(roles) == set(tool["papers"]) == {"P094", "P117"} and tool["implementation_status"] == "missing",
            "Study roles or previous coverage changed")
    q = read(ROOT / QUAL)
    require(q == qualification(), "Saved qualification differs from study and runtime receipts")
    require(q["final_jar_verified"] and len(q["jar_sha256"]) == 64 and q["source_profiles"] == ["0.12.1", "1.1.0", "1.5.1"],
            "Missing packaged runtime validation")
    for name, sha in q["evidence_sha256"].items():
        require(hashlib.sha256((ROOT / DIR / name).read_bytes()).hexdigest() == sha, "Changed evidence: " + name)
    require(q["whole_adrenal_tissue_samples_compared"] == 3 and q["native_whole_sample_counts_equal"]
            and q["packaged_whole_sample_counts_equal"] and q["known_cellbin_corruption_rejected"]
            and q["known_tissue_gene_id_corruption_rejected"], "Incomplete count or identifier controls")
    face = read(ROOT / (DIR + "FACE-PACKAGED.json"))["comparisons"]
    require(len(face) == 5 and all(v["nonzero_pairs"] == 409755 and v["unequal_counts"] == 0
            and v["all_coordinates_equal"] for v in face.values()), "Incomplete public facial comparison")
    rds = read(ROOT / (DIR + "ADRENAL-RDS.json"))
    require(rds["cells"] == 147301 and rds["nonzero_counts"] == 13344526 and rds["count_mismatches"] == 0
            and rds["ordered_gene_and_cell_ids_equal"] and rds["original_and_packaged_assay_data_identical"],
            "Incomplete adrenal Seurat RDS comparison")
    rendered = {}
    for p in papers:
        pid = p["paper_id"]
        if pid not in roles:
            continue
        r = roles[pid]
        use = next(u for u in p["tools"] if u["tool_id"] == "stereopy")
        saved = next(u for u in ledger["reviews"] if u["tool_id"] == "stereopy" and u["pmcid"] == p["pmcid"])
        anchor = next(a for a in r["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(saved["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Original citation anchor changed")
        for row in (use, saved):
            row.update(use_summary=r["use_summary"], implementation_scope_note=r["scope"],
                       source_role_qualification=dict(record=SOURCE, attribution=anchor["section"]),
                       version_reported_near_name=r["version_reported"])
        rendered[pid] = dict(r, primary=anchor)
    definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, source_roles_reviewed=2, source_role_qualification=SOURCE,
                additional_native_component="stereopy-bin-gem", whole_tool_qualified=False, whole_paper_reproduced=False,
                current_qualification=QUAL, current_documentation="docs/stereopy.md", new_upstream_family_credit=1,
                new_native_family_credit=0, new_scoped_integration_credit=1,
                public_CLI_available=True, global_CLI_dispatch_available=True)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, stereopy_qualification=QUAL, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=267, native=54, upstream=213,
                                               including_existing_adapters=267+statuses["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Final catalog counts differ")
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("Stereopy spatial expression conversion",
              "250 papers · 267 validated tool families (54 native, 213 upstream) · 2,683 reviewed observations · 139 pending observations · 194 missing labels",
              SCOPE, ACTION, "stereopy.md", "stereopy-notice", "gsmap-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    original, updated = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, original, updated, args.apply)
    print(json.dumps(totals(), indent=2))
