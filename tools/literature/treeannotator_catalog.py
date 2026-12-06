"""Publish and verify TreeAnnotator and the two source-reviewed paper uses."""
import argparse
from collections import Counter
import json
from pathlib import Path

import lovd_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from treeannotator.source_roles import audit
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "a8cfdfec211a06dfa2aff1cf5029f29b27926126"
DIR = "docs/literature/treeannotator/"
SOURCE, SCOPE, REGISTRY = [DIR + f for f in ("PAPERS-SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
NOTICE = "treeannotator-notice"
GUIDE = "literature/treeannotator/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/TreeAnnotatorCli.java"
COMMANDS = ["treeannotator summarize", "treeannotator summarize-original"]
EVIDENCE = ["BUILD.json", "PAPERS-SOURCE-ROLES.json", "NATIVE-COMPARISON.json", "ORIGINAL-COMPARISON.json",
            "ORIGINAL-REFERENCES.json", "HOMININ-COMPARISON.json", "HOMININ-REFERENCES.json",
            "STUDY-COMPARISON.json", "STUDY-REFERENCES.json"]
DETAIL = ("TreeAnnotator selects a maximum clade credibility tree and estimates clade support and node heights from "
          "ordinary rooted bifurcating posterior trees. The original adapter runs the verified BEAST 2.6.0 or 2.6.7 release.")
NOTES = {
    "P002": ("The authors report an MCC tree in Fig. 4 from their BEAST 2.6.7 posterior. This entry has published-method evidence only."),
    "P041": ("The authors used BEAST 2.6.0 and TreeAnnotator for the human mitochondrial MCC tree. Four published clade-age markers in "
             "Extended Data Fig. 10 read 30.8, 18.1, 28.5 and 24.0 thousand years. The historical posterior is unavailable from the public "
             "supplements. Access to study sequence data, variant calls and metadata is governed by NCIG."),
}
METHODS = {
    "P002": "Summarized the sampled trees into the published maximum clade credibility tree in Fig. 4.",
    "P041": "Summarized the human mitochondrial posterior into the MCC tree plotted in Extended Data Fig. 10.",
}
ACTION = ("Set burn-in and node heights from the analysis record. BEAST 2.6.0 applies common-ancestor heights when asked to keep target heights. "
          "With nonzero burn-in its common-ancestor metadata also includes zero-filled discarded draws, while output branch lengths use retained draws. "
          "For SKIP3 restore the posterior or the correct original beast.jar. For FAIL2 inspect the stated tree, taxa, runtime or height setting. "
          "Use the original release when a posterior contains sampled ancestors or richer trait annotations.")
PRIORITY = ("**Next practical family is ggtree.** Run ggtree 3.2.1 on a public dated-tree example, then check the tree figures in P235 against "
            "the study’s human mucin assemblies. Verify whether the historical tree files were released before attributing an exact replay. "
            "The catalog currently names P037 and P235. P041 Supplementary Note 7 explicitly adds a third applied use to review "
            "in the next milestone. For CIBERSORTx, P046 and P148 used human expression deconvolution. An authorized login and Docker token are "
            "prerequisites for an original run. Higher-frequency tools remain pending, including MaxQuant (6), Guppy (5), DRAGEN (4) and "
            "BCL Convert, Revvity Harmony and MSFragger (3 each). At roughly 21 families per active day, 224 remaining labels would take about "
            "11 active days if access and effort remain comparable. [Human mucin study](https://doi.org/10.1016/j.ajhg.2024.06.007) · "
            "[ggtree](https://bioconductor.org/packages/ggtree) · [P041 Supplementary Note 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf) · "
            "[CIBERSORTx access](https://cibersortx.stanford.edu/download.php)")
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
    info = DETAIL + " [Commands](treeannotator/README.md) · [Paper comparisons](treeannotator/PAPERS.md)"
    notes = "\n".join("- **" + paper + "** " + note for paper, note in NOTES.items())
    return "\n\n".join([first, intro, info, notes, ACTION, PRIORITY, *[s for s in sections if s != prior.PRIORITY]]).encode()


def qualify():
    build = read("BUILD.json")
    require(build["status"]=="PASS" and build["hosted_actions_used"] is False, "Packaged qualification incomplete")
    require(set(build["packaged_commands"])=={c.split()[1] for c in COMMANDS} and
            sum(build["unit_and_regression_test_counts"].values())>0, "Entry checks missing")
    for path, digest in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],path))==digest,"Tested implementation changed: "+path)
    checksum=build["jar_sha256"]
    native,original,hominin=[read(f) for f in ("NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","HOMININ-COMPARISON.json")]
    for doc in (native,original,hominin):
        require(doc["status"]=="PASS" and doc["jar_sha256"]==checksum, "Independent scientific producer mismatch")
    rows=native["controls"]
    require(len(rows)==10 and {r["release"] for r in rows}=={"2.6.0","2.6.7"} and
            Counter(r["denominator"] for r in rows)=={901:8,8001:2} and
            all(r["score_count"]==r["denominator"] and r["target_nodes"]==23 and r["maximum_absolute_error"]<1e-9
                and r["maximum_absolute_score_error"]==0 and r["original_metadata_and_edges_compared"]>0 for r in rows),
            "Original versus native posterior denominators differ")
    require(set(original["cases"])=={"2.6.0","2.6.7"},"Original releases missing")
    for release,cases in original["cases"].items():
        require({"default","mean","median_low_memory","keep","ca","threshold","sampled_target","long_posterior","gzip",
                 "traits_discrete","traits_no_2d"}<=set(cases) and all(c["direct_exit"]==c["packaged_exit"]==0 and
                c["complete_nexus_byte_identical"] and c["bytes"]>0 for c in cases.values()),"Original output changed for "+release)
    require(original["cases"]["2.6.0"]["ca"]["ca_root"]["zero_placeholders_in_original_metadata"]==100 and
            original["cases"]["2.6.7"]["ca"]["ca_root"]["zero_placeholders_in_original_metadata"]==0,
            "Historical release difference in CA metadata changed")
    require(all(d["warning_present"] and not d["scientific_result_published"] for d in original["diagnostics"].values())
            and {d["exit"] for d in original["diagnostics"].values()}=={2,3},"Original diagnostic scope incomplete")
    require(hominin["trees"]==36008 and set(hominin["cases"])=={"dembo","flores","naledi","sediba"} and
            hominin["original_release"]=="2.6.0" and hominin["ape_version"]=="5.8.1","External hominin study cases incomplete")
    require(all(c["trees"]==9002 and c["taxa"]==25 and c["original_target_equals_packaged_original"] and
                c["native_and_original_target_clade_sets_equal"] and c["clade_count_matches"]==c["distinct_clades_including_tips"]
                and max(c["max_clade_height_errors_ma"].values())<=c["comparison_tolerance_ma"] and
                c["max_log_score_error"]<1e-10 for c in hominin["cases"].values()),"Hominin clade or height comparison differs")
    study=read("STUDY-COMPARISON.json")
    require(study["status"]=="PASS" and study["historical_posterior_status"]=="SKIP" and study["public_figure_only"]
            and study["historical_machine_readable_tree_available"] is False and
            study["P3_and_N13_markers_within_32000_years"] and study["all_markers_within_35000_years"] and
            study["max_absolute_difference_between_image_estimates_years"]<14, "P041 figure scope differs")
    for form in ("pdf_figure","pmc_figure"):
        require([r["lineage"] for r in study[form]["colored_markers"]]==["P3","P3","N13","Q2"] and
                study[form]["tick_labels_years"]==list(range(60000,-1,-10000)),"P041 published figure markers differ")
    refs=read("STUDY-REFERENCES.json")["objects"]
    require(len(refs)==4 and sum(r["bytes"] for r in refs)==20748037 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in refs),"P041 public material recovery incomplete")
    original_refs=read("ORIGINAL-REFERENCES.json")
    require(original_refs["status"]=="PASS" and len(original_refs["objects"])>=13 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in original_refs["objects"]),
            "Original runtime and independent input recovery incomplete")
    hominin_refs=read("HOMININ-REFERENCES.json")
    require(len(hominin_refs["files"])==1 and any(str(r.get("generation"))=="1796599721454338"
            and r["full_generation_readback_verified"] and r["bytes"]==12043584 for r in hominin_refs["files"].values()),
            "Hominin reference archival generation differs")
    return dict(jar_sha256=checksum,jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256={f:sha((ROOT/DIR/f).read_bytes()) for f in EVIDENCE},public_commands=COMMANDS,
                native_commands=COMMANDS[:1],upstream_commands=COMMANDS[1:])


def transition(cache):
    base = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(base[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Baseline census differs")
    verify_fixed_cohort(ROOT, ROOT/DATA, papers)
    record = audit(cache)
    require(record == read("PAPERS-SOURCE-ROLES.json") and set(record["matches"]) == set(METHODS), "Article evidence changed")
    scope = qualify()
    item, = [t for t in inventory if t["id"] == "treeannotator"]
    provider, = [t for t in registry if t["id"] == "treeannotator"]
    require(item["papers"] == list(METHODS) and item["implementation_status"] == provider["current_coverage"] == "missing", "Initial TreeAnnotator coverage changed")
    for p in papers:
        pid = p["paper_id"]
        if pid not in METHODS:
            continue
        entry, = [t for t in p["tools"] if t["tool_id"] == "treeannotator"]
        review, = [t for t in ledger["reviews"] if t["tool_id"] == "treeannotator" and t["pmcid"] == p["pmcid"]]
        finding = record["matches"][pid]
        anchor, = [a for a in finding["paragraphs"] if a["paragraph_index"] == finding["primary_index"]]
        for r in (entry, review):
            require(r["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Reviewed source anchor changed")
            r.update(use_summary=METHODS[pid], implementation_scope_note=NOTES[pid],
                     source_role_qualification=dict(record=SOURCE, role="applied", study_comparison=(DIR+"STUDY-COMPARISON.json" if pid=="P041" else None),
                                                    quantitative_scope=("four published figure markers" if pid=="P041" else "literature evidence only"),
                                                    previous_source_review=r.get("source_role_qualification")))
    status = "native-subset-validated"
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=COMMANDS[:1], upstream_commands=COMMANDS[1:], public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, paper_role_coverage=NOTES, current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY, treeannotator_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(inventory, registry)
    require(not any(checks["provider_fields_corrected"].values()), "Provider fields changed unexpectedly")
    require(validate(papers, inventory, summary, ledger, registry) == n, "Updated catalog totals differ")
    for current, name, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(base[name])
        if name == META[7]:
            old = old["reviews"]
        require([row for row in current if row[key] != "treeannotator"] == [row for row in old if row[key] != "treeannotator"],
                "Another tool changed in " + name)
    def other_observations(records):
        return [dict(p, tools=[row for row in p["tools"] if row["tool_id"] != "treeannotator"]) for p in records]
    require(other_observations(papers) == other_observations(json.loads(base[META[0]])), "Unrelated paper evidence changed")
    scope.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing", status=status,
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0, new_observations=0,
                 applied_papers=list(METHODS), quantitatively_checked_papers=["P041"], paper_posterior_replays=[],
                 independent_external_controls=["primate mitochondrial posterior", "hominin divergence-time posterior"],
                 implementation_scope=DETAIL, required_actions=ACTION, paper_notes=NOTES)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(base[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("TreeAnnotator posterior-tree summaries", counts, DETAIL+" "+" ".join(NOTES.values()), ACTION, GUIDE, NOTICE, prior.NOTICE)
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
