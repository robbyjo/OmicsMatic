"""Publish original MSstats DDA processing and fixed-effects Java contrasts in the 250-paper catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import phewas_mapping_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import list_item_paragraphs, paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "93e8b80708777dc937f5a6beac1fc5ac6c349cb6"
DIR = "docs/literature/msstats/"
REGISTRY, SOURCE = DIR + "REGISTRY.json", DIR + "SOURCE-ROLES.json"
GUIDE, NOTICE = "literature/msstats/WORKFLOW.md", "msstats-protein-contrasts-notice"
ENTRY = "src/main/java/org/jlinalg/cli/MsstatsFixedEffects.java"
BRIDGE = "src/main/resources/org/jlinalg/omics/msstats/workflow.R"
NAMED = re.compile(r"\b(?:MSstats\w*|artMS)\b", re.I)
SCOPE = ("Java computes fixed-effects contrasts from eligible protein-run summaries. The original MSstats 4.8.7 "
         "runtime processes DDA feature intensities and fits contrasts with MSstatsConvert 1.10.5.")
ACTION = ("Use the original runtime when biological replicates require a mixed model. To reproduce P032, obtain "
          "the MaxQuant feature intensities, artMS run keys, settings and signed contrast. The public SAINTexpress "
          "tables report interaction confidence against IgG controls.")


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def record(name):
    return json.loads((ROOT / DIR / (name + ".json")).read_bytes())


def sources(cache, papers):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    previous = json.loads(baseline("docs/literature/omics-study-roles/SOURCE-ROLES.json"))["roles"]
    require(previous["msstats"].keys() == previous["artms"].keys() == {"P032"}, "Unexpected prior study attribution")
    roles, hits, lists = {}, {}, 0
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Frozen article differs: " + pid)
        doc = ET.fromstring(raw)
        listed = list(list_item_paragraphs(doc))
        lists += len(listed)
        require(not any(NAMED.search(x["match_text"]) for x in listed), "Review a new list-item use: " + pid)
        for row in paragraphs(doc):
            matches = NAMED.findall(row["match_text"])
            if not matches:
                continue
            require(pid == "P032" and row["paragraph_index"] == 47 and matches == ["MSstats", "artMS"],
                    "Review additional named contexts: " + pid)
            digest = hashlib.sha256(row["text"].encode()).hexdigest()
            source = previous["msstats"][pid]
            require(source["primary"]["paragraph_sha256"] == previous["artms"][pid]["primary"]["paragraph_sha256"] == digest
                    and source["version_reported"] == "4.8.7" and previous["artms"][pid]["version_reported"] == "1.18.0"
                    and "MSstats (v4.8.7)" in row["text"] and "artMS (v1.18.0)" in row["text"], "Source version changed")
            hits[pid] = [dict(paragraph_index=47, section=row["section"], paragraph_sha256=digest, matched_text=x)
                         for x in matches]
            roles[pid] = dict(source, separate_artms_version="1.18.0", supplementary_input_audit=DIR + "P032-SOURCES.json",
                              package_operation_reproduced_for_participants=False, study_replay_limits=ACTION)
    require(set(roles) == {"P032"} and lists == 528, "Incomplete primary corpus review")
    return dict(frozen_full_texts=len(papers), list_item_paragraphs=lists, search_pattern=NAMED.pattern,
                named_contexts=hits, roles=roles, release_qualification=DIR + "SPIKEIN-PACKAGED.json",
                native_qualification=DIR + "NATIVE-COMPARISON.json")


def original_sources():
    study = record("P032-SOURCES")
    dep = study["pride"]
    info = study["release_archives"]
    saint = study["aggregate_saint_sources"]
    require((info["MSstats"]["Version"], info["artMS"]["Version"]) == ("4.8.7", "1.18.0")
            and dep["file_count"] == 27 and {k:len(v) for k,v in dep["files_by_category"].items()} ==
            {"database":1, "design":2, "search":12, "raw":12}
            and list(dep["search_header_engine_version"].values()) == [["X! Tandem", "MSFragger-3.8"]] * 12
            and saint["ordered_keys_identical"] and saint["shared_keys"] == 1789 and saint["compared_cells"] == 32202
            and not any(saint["disagreements_by_column"].values()), "P032 source inputs or interaction tables changed")
    runtime = record("RUNTIME")
    ref = record("SPIKEIN-REFERENCE")
    require(runtime["installed_core_versions"] == {"MSstats":"4.8.7", "MSstatsConvert":"1.10.5"} and
            runtime["existing_and_fresh_version_reports_equal"] and runtime["core_and_two_pinned_dependencies_resolve_to_fresh_library"]
            and runtime["fresh_vs_published_original_byte_identical"] == ref["two_fresh_processes_byte_identical"]
            and ref["full_generation_readback_verified"] and ref["sha256"] == info["MSstats"]["sha256"]
            and runtime["recovery_controls"] == {"missing_rscript":3, "absent_library":3, "package_integrity_failure":2}
            and runtime["invalid_install_left_no_library"], "Original release, setup or reference control differs")


def technical_evidence():
    original_sources()
    build, native, original = (record(n) for n in ("BUILD", "NATIVE-COMPARISON", "SPIKEIN-PACKAGED"))
    jar = build["jar_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", jar) and native["jar_sha256"] == original["jar_sha256"] == jar,
            "Original and native paths have not qualified on the same package")
    checks = {row["case"]:row["exit"] for row in build["executable_jar_controls"]}
    require(build["passing_tests"] == {"org.jlinalg.cli.MsstatsCliTest":9}
            and build["failures"] == build["skipped"] == 0 and build["top_level_family_and_two_operations_help_checked"]
            and build["sha256_packaged"]["org/jlinalg/omics/msstats/workflow.R"] == build["sha256_sources"][BRIDGE]
            and {"org/jlinalg/cli/MsstatsCli.class","org/jlinalg/cli/MsstatsFixedEffects.class"}.issubset(build["sha256_packaged"])
            and checks == {"independent":0,"unreportable":2,"paired":2,"missing-input":3,
                           "misweighted":2,"missing-R":3,"invalid-class":2,"existing-output":2},
            "Missing packaged fixed-effects, original R bridge or CLI recovery verification")
    require(native["original_release"] == "MSstats 4.8.7" and set(native["modes"]) == {"none", "equalizeMedians"},
            "The normal numeric comparisons do not cover both normalization settings")
    for name, expected_covered in (("none", 25), ("equalizeMedians", 30)):
        measured = native["modes"][name]
        require(measured["protein_contrast_keys"] == measured["exact_issue_labels"] ==
                measured["corrected_decisions_agree"] == measured["known_spike_direction_agreement"] == 90
                and measured["known_spike_within_technical_95pct_interval"] == expected_covered and
                measured["max_absolute_difference"].keys() == native["comparison_tolerances"].keys() and
                all(0 <= v <= native["comparison_tolerances"][key] for key,v in measured["max_absolute_difference"].items()),
                "Native fixed effects differ from original reference in " + name)
    edge = native["missing_condition_controls"]
    require(edge["rows"] == 24 and edge["issue_counts"] == {"oneConditionMissing":7, "NA":15, "completeMissing":2}
            and edge["signed_infinities_missing_values_and_adjustments_verified"],
            "Incomplete missing-condition and signed-infinity comparison")
    expected_cases = {"spike-none", "spike-equalizeMedians", "spike-quantile", "spike-character"}
    require(original["msstats_version"] == "4.8.7" and original["msstatsconvert_version"] == "1.10.5"
            and original["workflow_r_sha256"] == build["sha256_sources"][BRIDGE] and set(original["cases"]) == expected_cases,
            "Missing original model, normalization or class control")
    for case, result in original["cases"].items():
        require(result["rows"] == {"input_features":2070, "processed_features":2070, "protein_runs":107, "comparisons":90}
                and result["model_classes"] == {"lm":6} and result["original_issue_rows"] == 0
                and result["usable_comparisons"] == 90, "Incomplete original spike-in fit: " + case)
        for tab in ("features", "protein_runs", "contrasts"):
            for channel in ("objects", "tsv"):
                block = result[tab][channel]
                expected = {"GROUP":2070} if case == "spike-character" and tab == "features" else {}
                categories = block["categorical_differences"]
                require(block["finite_numeric_differences"] == block["numeric_outside_tolerance"] == block["nonfinite_mismatches"] == 0 and
                        (categories == expected or not categories and not expected),
                        "Changed original results or condition-class coding: " + case + "/" + tab)
        for tab in ("model_qc", "models"):
            block = result[tab]
            require(not block["categorical_differences"] and block["finite_numeric_differences"] == block["numeric_outside_tolerance"] == block["nonfinite_mismatches"] == 0,
                    "Changed original model or model QC: " + case)
    return jar


def handover(before):
    title, header, rest = before.decode().split("\n\n", 2)
    old, new = prior.totals(), totals()
    for a,b in ((f"**{old['scoped_families']} tool families**", f"**{new['scoped_families']} tool families**"),
                (f"{old['native']} native Java families", f"{new['native']} native Java families"),
                (f"{old['missing_labels']} missing labels", f"{new['missing_labels']} missing labels"),
                (prior.REGISTRY.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))):
        require(header.count(a) == 1, "Handover census changed: " + a)
        header = header.replace(a,b)
    pending = "The P153 scE2G GWAS benchmark and P032 MSstats analysis now have reviewed descriptions. Their tested integrations remain priorities."
    require(rest.count(pending) == 1, "Previous MSstats priority changed")
    rest = rest.replace(pending, "The P153 scE2G GWAS benchmark remains an implementation priority.")
    priorities = ("The next implementation priorities have public comparison data. P153 supplies scE2G prediction tables "
                  "and fine-mapped GWAS benchmark outputs. P032 publishes SAINT tables; reproducing its MSstats analysis "
                  "requires the missing intensities.")
    require(rest.count(priorities) == 1, "Expected source-specific priorities in the handover")
    rest = rest.replace(priorities, "P153 supplies scE2G prediction tables and fine-mapped GWAS benchmark outputs. "
                        "For P032, the remaining artMS 1.18.0 wrapper can be tested with the public two-cell-line example "
                        "described in the study audit. The authors’ original intensity tables are still needed for the study fit.")
    paragraph = ("MSstats 4.8.7 now supports DDA intensity processing in the original R runtime and fixed-effects "
                 "protein contrasts in Java. Six public spike-in standards provide 180 reference contrasts across "
                 "two normalization settings. In P032, artMS 1.18.0 supplied the MSstats workflow. Historical "
                 "between-state fits require the original MaxQuant feature intensities and analysis configuration. "
                 "[CLI](msstats/WORKFLOW.md) · [Install or restore R](msstats/SETUP.md) · "
                 "[Spike-in results](msstats/SPIKEIN.md) · [P032 data and missing inputs](msstats/P032.md)")
    return "\n\n".join((title, header, paragraph, rest)).encode()


def transition(cache):
    keys = [*META[:3], META[7]]
    before = {n:baseline(n) for n in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry) == prior.totals(), "Predecessor inventory differs")
    census = sources(cache,papers)
    jar = technical_evidence()
    item, = [r for r in inventory if r["id"] == "msstats"]
    definition, = [r for r in registry if r["id"] == "msstats"]
    artms, = [r for r in inventory if r["id"] == "artms"]
    require(item["implementation_status"] == definition["current_coverage"] == artms["implementation_status"] == "missing"
            and item["papers"] == artms["papers"] == ["P032"], "Existing coverage or attribution differs")
    require(all((ROOT / n).is_file() for n in (ENTRY, BRIDGE, "docs/" + GUIDE, DIR+"SETUP.md")),
            "Compiled implementation, upstream bridge or guide missing")
    definition.update(current_coverage="native-subset-validated", existing_source=ENTRY, coverage_note=SCOPE)
    item.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, validation_note=ACTION, current_documentation="docs/" + GUIDE,
                current_qualification=DIR+"NATIVE-COMPARISON.json", original_component_qualification=DIR+"SPIKEIN-PACKAGED.json",
                source_role_qualification=SOURCE, public_CLI_available=True, global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                original_component_family_credit=0, original_component_commands=["msstats dda"])
    paper, = [p for p in papers if p["paper_id"] == "P032"]
    role = census["roles"]["P032"]
    observation, = [r for r in paper["tools"] if r["tool_id"] == "msstats"]
    review, = [r for r in ledger["reviews"] if r["tool_id"] == "msstats" and r["pmcid"] == paper["pmcid"]]
    for row in (observation, review):
        require(row["evidence_paragraph_sha256"] == role["primary"]["paragraph_sha256"], "Reviewed paper source changed")
        row.update(implementation_scope_note=SCOPE + " " + ACTION, current_implementation_qualification=DIR+"BUILD.json",
                   source_role_qualification=dict(record=SOURCE, attribution="individually reviewed study methods"))
    counts = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, implementation_status_counts=dict(statuses), msstats_qualification=DIR+"BUILD.json")
    summary["integration_family_counts"].update(scoped=counts["scoped_families"], native=counts["native"],
                                              including_existing_adapters=counts["scoped_families"] + statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry) == counts, "Final catalog counts differ")
    after = {n:encode(x) for n,x in zip([*keys, REGISTRY], [papers, inventory, summary, ledger, registry])}
    after[SOURCE] = encode(dict(census, qualified_jar_sha256=jar))
    status = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
              f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
              f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("MSstats quantitative proteomics", status, SCOPE, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,census["roles"])],None,notice))
    after[HANDOVER] = handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args = parser.parse_args()
    before,after = transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
