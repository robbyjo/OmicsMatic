"""Admit the verified PheWAS 0.99.6 code-mapping operation in the fixed paper catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import recurring_pipeline_roles as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import list_item_paragraphs, paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "0887d6fac5246bd580f1331ced9bed054c4e4bd6"
DIR = "docs/literature/phewas-r/"
REGISTRY, SOURCE = DIR + "REGISTRY.json", DIR + "SOURCE-ROLES.json"
GUIDE = "literature/phewas-r/WORKFLOW.md"
NOTICE = "phewas-diagnosis-mapping-notice"
ENTRY = "src/main/java/org/jlinalg/cli/PhewasMapCli.java"
KEY = "phewas-r"
RELEASE = "e6a726dd4c5a5a3365e484254aa9fadfcb24c001"
NAMED = re.compile(r"\bphewas(?:s)?\b|\bcreatePhewasTable\b|\bmapCodesToPhecodes\b", re.I)
SCOPED = "Java translates vocabulary-tagged ICD codes to phecodes using PheWAS 0.99.6, with optional hierarchy expansion and duplicate removal."
ACTION = ("Choose the ICD vocabulary and map release explicitly. In the international ICD10 table, hierarchy expansion "
          "removes all output for 105 diagnosis codes. Participant case and control definitions, EHR event "
          "aggregation, covariate adjustment and association tests require separate inputs and validation.")
STUDIES = {
    "P090": (41, "2018-03-12",
             "The authors mapped ICD-9 and ICD-10 in UK Biobank death and hospital records with Phecode Map 1.2. "
             "They tested polygenic scores by covariate-adjusted logistic regression in binary phenotypes with at least "
             "20 cases, using the dated PheWAS package in R 4.0.3.",
             "Exact 2018-03-12 software snapshot and vocabulary tables, UK Biobank phenotype construction and fitted associations remain pending."),
    "P141": (60, None,
             "The authors used the PheWAS R package to translate ICD-10 codes to phecodes for binary diseases among "
             "100 quantitative and binary phenotypes in their UK Biobank exome study.",
             "The paper does not give a PheWAS package edition. Individual UK Biobank diagnoses and disease assignments were not released here."),
    "P147": (26, None,
             "The authors used PheCode Map 1.2 in the PheWAS R library to derive 1,866 binary phenotypes from ICD-9 "
             "and ICD-10 entries for 42,823 European participants aged 20–80 in eMERGE-III.",
             "Version 1.2 identifies the map. Reproducing the binary phenotype calls requires the original vocabulary release, records and case rules."),
    "P235": (14, None,
             "The authors describe ICD-10 to ICD-9 translation, aggregation of duplicate EHR observations and a minimum of "
             "two related codes in All of Us. They used PheWAS to test associations with mucin genotypes, adjusting for "
             "sex at birth, age and three genetic principal components.",
             "The paper describes ICD-9 output. The qualified 0.99.6 function produces phecodes. "
             "That historical crosswalk, duplicate aggregation, participant assignments and mucin association tests remain pending."),
}


def totals():
    counts = prior.totals()
    return dict(counts, scoped_families=counts["scoped_families"] + 1, native=counts["native"] + 1,
                missing_labels=counts["missing_labels"] - 1)


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def sha(payload):
    return hashlib.sha256(payload).hexdigest()


def source_census(cache, papers, package_pattern):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    historical = json.loads(baseline("docs/literature/deeprvat/STUDY-METHODS.json"))
    frozen_hits = historical["named_package_census"]["PheWAS R package"]
    original = json.loads(baseline("docs/literature/deeprvat/RELATED-SOURCE-ROLES.json"))["roles"][KEY]
    require(set(original) == set(STUDIES), "Original PheWAS package attributions changed")
    roles, candidates, list_count = {}, {}, 0
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(sha(raw) == paper["xml_sha256"], "Frozen article differs: " + pid)
        doc = ET.fromstring(raw)
        rows = list(paragraphs(doc))
        items = list(list_item_paragraphs(doc))
        list_count += len(items)
        hits = [dict(paragraph_index=r["paragraph_index"], section=r["section"],
                     paragraph_sha256=sha(r["text"].encode()), matched_text=m[0])
                for r in rows if (m := NAMED.search(r["match_text"]))]
        require(not any(NAMED.search(it["match_text"]) for it in items), "Review an additional list-item hit: " + pid)
        require([h["paragraph_index"] for h in hits] == frozen_hits.get(pid, {}).get("matching_paragraphs", []),
                "Revisit PheWAS primary contexts for " + pid)
        if hits:
            candidates[pid] = dict(paragraphs=hits, disposition=(
                "article identifies the PheWAS R package" if pid in STUDIES else
                "phenome-wide study design, results or other software; this paper does not identify the PheWAS R package"))
        if pid not in STUDIES:
            continue
        index, version, summary, limits = STUDIES[pid]
        anchor, = [a for a in hits if a["paragraph_index"] == index]
        require(anchor["paragraph_sha256"] == original[pid]["primary"]["paragraph_sha256"] and
                original[pid]["version_reported"] == version, "Original paper source changed for " + pid)
        row, = [r for r in rows if r["paragraph_index"] == index]
        named = package_pattern.search(row["text"])
        require(named is not None, "No actual R package name in the primary evidence for " + pid)
        roles[pid] = dict(primary=dict(anchor, matched_text=named[0]), doi=paper["doi"],
                          pmcid=paper["pmcid"], fulltext_url=paper["fulltext_url"],
                          xml_sha256=paper["xml_sha256"], reported_package_version=version,
                          reported_map_version="1.2" if pid in {"P090", "P147"} else None,
                          use_summary=summary, study_limits=limits)
    require(set(candidates) == set(frozen_hits) and set(roles) == set(STUDIES) and
            list_count == historical["list_item_paragraphs_separately_checked"], "Candidate census incomplete")
    return dict(papers_checked=len(papers), list_paragraphs_checked=list_count, search_pattern=NAMED.pattern,
                name_hit_papers=len(candidates), directly_attributed_papers=len(roles), roles=roles, candidates=candidates)


def read_record(name):
    return json.loads((ROOT / DIR / (name + ".json")).read_bytes())


def verify_qualification():
    original, native, build = (read_record(n) for n in ("REFERENCE-MAPPING", "NATIVE-COMPARISON", "BUILD"))
    jar = build["jar_sha256"]
    require(native["jar_sha256"] == jar and re.fullmatch(r"[0-9a-f]{64}", jar), "Qualifying JAR differs")
    require(build["passing_tests"] == {"org.jlinalg.cli.PhewasMapCliTest": 7} and
            build["failures"] == build["skipped"] == 0 and build["top_level_family_and_operation_help_checked"]
            and build["sha256_sources"][ENTRY] == "ca32527fb6b99f04e41d847c97ae288b4190597ff86204a577aecfd087852f2e"
            and {"org/jlinalg/cli/PhewasMapCli.class", "org/jlinalg/cli/JLinAlgCli.class"}.issubset(build["sha256_classes"]),
            "Missing compiled native mapping, CLI dispatch or passing tests")
    require({c["case"]: c["exit_code"] for c in build["executable_jar_controls"]} ==
            {"distinct": 0, "multiplicity": 0, "missing": 3, "bad_width": 2,
             "bad_reference": 2, "settings": 2, "existing_output": 2},
            "Packaged mapped, missing-input or invalid-input behavior differs")
    require(native["commit"] == original["commit"] == RELEASE and native["release"] == original["release"] == "0.99.6"
            and native["upstream_function_sha256"] == original["source_files"]["R/mapCodesToPhecodes.R"]["sha256"],
            "Source edition or released R function changed")
    require(native["all_eight_original_ordered_outputs_equal"] and original["rollup_rows"] == 3319 and
            set(native["cases"]) == set(original["cases"]) == {"clinical_modification", "international_icd10"},
            "Missing original vocabulary comparisons")
    expected_modes = {"direct_distinct", "direct_with_multiplicity", "rollup_distinct", "rollup_with_multiplicity"}
    row_count = 0
    for vocabulary, case in original["cases"].items():
        actual = native["cases"][vocabulary]
        require(set(actual) == set(case["results"]) == expected_modes, "Missing mapping modes for " + vocabulary)
        for mode, expected in case["results"].items():
            test = actual[mode]
            require(test["ordered_output_equal"] and test["unmapped_counts_equal"] and test["unmapped_rows"] == 1
                    and all(test[k] == expected[k] for k in ("output_rows", "distinct_phecodes", "ordered_input_row_phecode_sha256")),
                    "Complete ordered mapping or unmapped diagnostic differs: " + vocabulary + "/" + mode)
            row_count += expected["output_rows"]
    coverage = native["hierarchy_coverage"]["international_icd10"]
    require(coverage["input_codes_with_empty_direct_phecode"] == 139 and
            coverage["input_codes_losing_all_output"] == 105 and
            coverage["input_codes_with_empty_direct_phecode_retaining_another_target"] == 34,
            "International ICD10 empty-target behavior differs")
    require(row_count == 465258 and read_record("OFFLINE-RESTORE")["all_eight_comparisons_reproduced_offline"],
            "Complete released mapping results changed")
    refs = read_record("REFERENCES-GCS")
    require(refs["release"] == original["commit"] and len(refs["files"]) == 3 and
            all(v["full_generation_readback"] and v["generation"] and
                original["source_files"][v["file"]]["sha256"] == v["sha256"] for v in refs["files"]),
            "Missing generation-verified release vocabularies")
    exported = read_record("TSV-REFERENCES-GCS")
    require(exported["commit"] == RELEASE and len(exported["files"]) == 3 and
            all(f["full_generation_readback_verified"] and f["generation"] and
                native["exported_tables"][Path(f["uri"]).name]["sha256"] == f["sha256"]
                for f in exported["files"]), "Native TSV reference recovery is incomplete")
    return jar


def update_handover(raw):
    title, header, rest = raw.decode().split("\n\n", 2)
    old, new = prior.totals(), totals()
    for before, after in ((f"**{old['scoped_families']} tool families**", f"**{new['scoped_families']} tool families**"),
                          (f"{old['native']} native Java families", f"{new['native']} native Java families"),
                          (f"{old['missing_labels']} missing labels", f"{new['missing_labels']} missing labels"),
                          (prior.REGISTRY.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))):
        require(header.count(before) == 1, "Handover census changed: " + before)
        header = header.replace(before, after)
    old_pending = (" Four human genetics papers used PheWAS. Both ICD vocabulary tables "
                   "in PheWAS 0.99.6 have been checked with order-preserving joins.")
    require(rest.count(old_pending) == 1, "Previous PheWAS handover changed")
    rest = rest.replace(old_pending, "")
    paragraph = ("Java now maps diagnosis codes with PheWAS 0.99.6. The four modes across both released vocabulary "
                 "tables matched all 465,258 original ordered output rows. Four studies used the R package. The P090 "
                 "historical map and package snapshot, EHR phenotype construction and association tests remain pending. "
                 "[Mapping command](phewas-r/WORKFLOW.md) · [Four study roles](phewas-r/FOUR-STUDIES.md) · "
                 "[Comparison with R](phewas-r/NATIVE-COMPARISON.json)")
    return "\n\n".join((title, header, paragraph, rest)).encode()


def transition(cache):
    keys = [*META[:3], META[7]]
    before = {name: baseline(name) for name in [*META, SUMS, prior.REGISTRY, HANDOVER]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*keys, prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor inventory differs")
    item, = [row for row in inventory if row["id"] == KEY]
    definition, = [row for row in registry if row["id"] == KEY]
    census = source_census(cache, papers, re.compile(definition["pattern"], re.I))
    roles = census["roles"]
    require(definition["current_coverage"] == item["implementation_status"] == "missing"
            and set(item["papers"]) == set(roles), "PheWAS already covered or paper list changed")
    jar = verify_qualification()
    require((ROOT / ("docs/" + GUIDE)).is_file() and (ROOT / ENTRY).is_file(), "Missing source or public CLI guide")
    definition.update(current_coverage="native-subset-validated", existing_source=ENTRY, coverage_note=SCOPED)
    item.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPED, validation_note=ACTION, current_documentation="docs/" + GUIDE,
                current_qualification=DIR + "NATIVE-COMPARISON.json", source_role_qualification=SOURCE,
                public_CLI_available=True, global_CLI_dispatch_available=True, new_scoped_integration_credit=1,
                new_native_family_credit=1, new_upstream_family_credit=0)
    for paper in papers:
        if paper["paper_id"] not in roles:
            continue
        source = roles[paper["paper_id"]]
        observation, = [r for r in paper["tools"] if r["tool_id"] == KEY]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == KEY and r["pmcid"] == paper["pmcid"]]
        for entry in (observation, review):
            require(entry["evidence_paragraph_sha256"] == source["primary"]["paragraph_sha256"] and
                    entry.get("version_reported") == source["reported_package_version"], "Reviewed paper anchor/version differs")
            entry.update(use_summary=source["use_summary"], matched_text=source["primary"]["matched_text"],
                         implementation_scope_note=SCOPED + " " + source["study_limits"],
                         current_implementation_qualification=DIR + "NATIVE-COMPARISON.json",
                         source_role_qualification=dict(record=SOURCE, attribution="individually reviewed study methods"))
    counts = totals()
    statuses = Counter(row["implementation_status"] for row in inventory)
    summary.update(current_effective_registry=REGISTRY, implementation_status_counts=dict(statuses),
                   phewas_mapping_qualification=DIR + "NATIVE-COMPARISON.json")
    summary["integration_family_counts"].update(scoped=counts["scoped_families"], native=counts["native"],
                                              including_existing_adapters=counts["scoped_families"] + statuses["existing-adapter"])
    require(validate(papers, inventory, summary, ledger, registry) == counts, "Final catalog invariants differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY], [papers, inventory, summary, ledger, registry])}
    after[SOURCE] = encode(dict(census, software_release="0.99.6", release_commit=RELEASE, qualified_jar_sha256=jar,
                                current_operation="phewas map-codes", participant_analyses_reproduced=False))
    count_text = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
                  f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
                  f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("PheWAS diagnosis-code mapping", count_text, SCOPED, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    after[HANDOVER] = update_handover(before[HANDOVER])
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
