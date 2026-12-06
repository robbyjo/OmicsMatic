"""Publish and verify the LOVD family and the two source-reviewed paper uses."""
import argparse
from collections import Counter
import json
from pathlib import Path

import deepripe_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from lovd.source_roles import audit
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "252e2c9318b17c91e72a3a037b14507c42e67f8f"
DIR = "docs/literature/lovd/"
SOURCE, SCOPE, REGISTRY = [DIR + f for f in ("PAPERS-SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
NOTICE = "lovd-notice"
GUIDE = "literature/lovd/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/LovdCli.java"
COMMANDS = ["lovd variants", "lovd study-apc", "lovd study-jag1"]
EVIDENCE = ["BUILD.json", "PAPERS-SOURCE-ROLES.json", "NATIVE-COMPARISON.json", "ORIGINAL-COMPARISON.json",
            "ORIGINAL-REFERENCES.json", "STUDY-COMPARISON.json", "STUDY-REFERENCES.json"]
DETAIL = ("LOVD queries dated variant exports by record ID, database ID or literal HGVS with transcript or chromosome context. "
          "The study commands reconcile all 10,228 published APC variants and all 181 JAG1 controls.")
NOTES = {
    "P206": ("The combined study table contains 9,121 ClinVar and 1,887 LOVD variants, with 780 shared. "
             "Of 6,142 initial variants of uncertain significance, 3,866 remained after the published algorithm and pilot step. "
             "The separate follow-up column brings this to 3,843. Supplemental Table S1 lists 1,877 unique database records; Figure 4 and the variant workbook attribute 1,887 rows to LOVD."),
    "P232": ("The published control sets attribute two benign or likely benign and six pathogenic or likely pathogenic alleles to LOVD. "
             "All eight match measured assay alleles. Six of the full 181 controls lack an exact assay match."),
}
METHODS = {
    "P206": "Combined the May 2022 APC LOVD download with ClinVar records and followed source membership, initial classifications and subsequent review.",
    "P232": "Supplemented JAG1 benign and pathogenic control sets with eight LOVD-sourced alleles for comparison with the functional assay.",
}
ACTION = ("For a historical lookup, restore the dated export from the applicable LOVD installation. The APC supplement supplies one identifier per shared row. "
          "The JAG1 supplement identifies its LOVD controls by allele and supplies no database accessions. "
          "For SKIP3 restore the named export or workbook. For FAIL2 check the indicated input, column or query and retry in a new directory.")
PRIORITY = ("**Next accessible multi-paper opportunity: TreeAnnotator.** Qualify the original maximum-clade-credibility summary on a released "
            "posterior tree set and verify the mitochondrial study’s dating and access conditions. "
            "For higher-use vendor tools, MaxQuant (six papers) is pending a licensed archive, Guppy (five) needs source-compatible "
            "basecalling software and DRAGEN (four) needs a compatible platform. BCL Convert, Revvity Harmony and MSFragger each appear in three papers. "
            "At the recent rate of roughly 21 families per active day, 225 missing labels represent about 11 further active days if access and difficulty stay comparable. "
            "[Mitochondrial study](https://doi.org/10.1038/s41586-023-06831-w) · [TreeAnnotator](https://beast.community/treeannotator)")
raw_git, sha = prior.raw_git, prior.sha


def totals():
    counts = prior.totals()
    return dict(counts, scoped_families=counts["scoped_families"]+1, native=counts["native"]+1,
                missing_labels=counts["missing_labels"]-1)


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def handover(raw):
    first, intro, *sections = raw.decode().split("\n\n")
    for pattern, key in [("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")]:
        before = pattern.format(prior.totals()[key])
        require(intro.count(before) == 1, "Unexpected handover census")
        intro = intro.replace(before, pattern.format(totals()[key]))
    old = prior.REGISTRY.removeprefix("docs/literature/")
    require(old in intro and sections.count(prior.PRIORITY) == 1, "Unexpected prior family handover")
    intro = intro.replace(old, REGISTRY.removeprefix("docs/literature/"))
    info = DETAIL + " [Commands](lovd/README.md) · [Paper comparisons](lovd/PAPERS.md)"
    notes = "\n".join("- **" + paper + "** " + note for paper, note in NOTES.items())
    return "\n\n".join([first, intro, info, notes, ACTION, PRIORITY, *[s for s in sections if s != prior.PRIORITY]]).encode()


def qualify():
    build = read("BUILD.json")
    require(build["status"] == "PASS" and build["hosted_actions_used"] is False, "Build verification incomplete")
    require(set(build["packaged_commands"]) == {c.split()[1] for c in COMMANDS}, "Packaged routes differ")
    require(sum(build["unit_and_regression_test_counts"].values()) >= 5, "Focused tests are missing")
    for name, digest in build["implementation_files"].items():
        blob = raw_git(build["tested_implementation_commit"], name)
        require(sha(blob) == digest, "Committed source mismatch for " + name)
    checksum = build["jar_sha256"]
    native = read("NATIVE-COMPARISON.json")
    study = read("STUDY-COMPARISON.json")
    require(native["status"] == study["status"] == "PASS" and native["jar_sha256"] == study["jar_sha256"] == checksum,
            "Upstream examples, study tables and packaged application differ")
    cases = list(native["cases"].values())
    require(len(cases) == 4 and all(c["all_source_rows_and_fields_equal"] and c["all_ordered_query_hits_and_misses_equal"] for c in cases)
            and sum(c["compared_fields"] for c in cases) == 1015 and sum(c["query_paths"] for c in cases) == 124,
            "LOVD3 source fixtures or literal lookup results differ")
    apc, jag1 = study["P206"], study["P232"]
    require(apc["all_native_fields_equal"] and apc["source_rows"] == 10228 and apc["native_variant_fields_checked"] == 143192
            and apc["main_text_and_workbook_lovd_rows"] == 1887 and apc["supplement_S1_lovd_unique"] == 1877
            and apc["override_rows"] == 40 and apc["source_id_types"]["ClinVar, InSiGHT LOVD"]["numeric"] == 780,
            "APC membership, classification stages or source discrepancy changed")
    require(jag1["all_native_fields_equal"] and jag1["truth_rows"] == 181 and jag1["assay_rows"] == 2832
            and jag1["matched_rows"] == 175 and jag1["missing_rows"] == 6 and jag1["lovd_rows"] == 8
            and jag1["native_truth_fields_checked"] == 3620, "JAG1 control or assay comparisons differ")
    original = read("ORIGINAL-COMPARISON.json")
    require(original["status"] == "PASS" and original["jar_sha256"] == checksum
            and original["original_release"] == "3.0-30" and original["source_commit"] == native["source_commit"]
            and original["observations"] == original["public_dataset_rows_preserved"] == original["genome_transcript_join_anchors_checked"] == 803
            and original["distinct_gene_protein_pairs"] == 802 and all(original["permission_controls"].values()),
            "Original LOVD3 exporter or duplicate-preserving human data comparison differs")
    original_refs = read("ORIGINAL-REFERENCES.json")
    require(original_refs["status"] == "PASS" and original_refs["commit"] == original["source_commit"]
            and len(original_refs["objects"]) == 2 and sum(r["bytes"] for r in original_refs["objects"]) == 22008152
            and all(r["generation"] and r["full_generation_readback_verified"] for r in original_refs["objects"]),
            "Original version and downloadable source generations differ")
    refs = read("STUDY-REFERENCES.json")["objects"]
    require(len(refs) == 4 and sum(r["bytes"] for r in refs) == 2581804 and all(r["generation"]
            and r["full_generation_readback_verified"] for r in refs), "Study input generations are incomplete")
    evidence = {f: sha((ROOT/DIR/f).read_bytes()) for f in EVIDENCE}
    return dict(jar_sha256=build["jar_sha256"], jar_bytes=build["jar_bytes"], source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence, public_commands=COMMANDS, native_commands=COMMANDS, upstream_commands=[])


def transition(cache):
    base = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(base[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Baseline census differs")
    verify_fixed_cohort(ROOT, ROOT/DATA, papers)
    record = audit(cache)
    require(record == read("PAPERS-SOURCE-ROLES.json") and set(record["matches"]) == set(METHODS), "Article evidence changed")
    scope = qualify()
    item, = [t for t in inventory if t["id"] == "lovd"]
    provider, = [t for t in registry if t["id"] == "lovd"]
    require(item["papers"] == list(METHODS) and item["implementation_status"] == provider["current_coverage"] == "missing", "Initial LOVD coverage changed")
    for p in papers:
        pid = p["paper_id"]
        if pid not in METHODS:
            continue
        entry, = [t for t in p["tools"] if t["tool_id"] == "lovd"]
        review, = [t for t in ledger["reviews"] if t["tool_id"] == "lovd" and t["pmcid"] == p["pmcid"]]
        finding = record["matches"][pid]
        anchor, = [a for a in finding["paragraphs"] if a["paragraph_index"] == finding["primary_index"]]
        for r in (entry, review):
            require(r["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Reviewed source anchor changed")
            r.update(use_summary=METHODS[pid], implementation_scope_note=NOTES[pid],
                     source_role_qualification=dict(record=SOURCE, role="applied", study_comparison=DIR+"STUDY-COMPARISON.json",
                                                    previous_source_review=r.get("source_role_qualification")))
    status = "native-subset-validated"
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=COMMANDS, upstream_commands=[], public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, paper_role_coverage=NOTES, current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY, lovd_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(inventory, registry)
    require(not any(checks["provider_fields_corrected"].values()), "Provider fields changed unexpectedly")
    require(validate(papers, inventory, summary, ledger, registry) == n, "Updated catalog totals differ")
    for current, name, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(base[name])
        if name == META[7]:
            old = old["reviews"]
        require([row for row in current if row[key] != "lovd"] == [row for row in old if row[key] != "lovd"],
                "Another tool changed in " + name)
    def other_observations(records):
        return [dict(p, tools=[row for row in p["tools"] if row["tool_id"] != "lovd"]) for p in records]
    require(other_observations(papers) == other_observations(json.loads(base[META[0]])), "Unrelated paper evidence changed")
    scope.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing", status=status,
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0, new_observations=0,
                 applied_papers=list(METHODS), quantitatively_checked_papers=list(METHODS),
                 implementation_scope=DETAIL, required_actions=ACTION, paper_notes=NOTES)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(base[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("LOVD human variant lookup and curation", counts, DETAIL+" "+" ".join(NOTES.values()), ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(base, META, papers, inventory, summary, [(item, METHODS)], None, notice))
    update_checksums(base, after)
    return base, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    missing = [f for f in EVIDENCE if not (ROOT/DIR/f).is_file()]
    if missing:
        parser.exit(3, "SKIP3. Finish qualification for " + ", ".join(missing) + "\n")
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
