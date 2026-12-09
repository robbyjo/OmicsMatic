"""Qualify the MatchIt exon propensity-score matching operation in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import gwas_sumstats_harmoniser_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
frozen = prior.frozen
BASE = "ad3eaf5e71f78fc55e65588291032f8b62325e8f"
PACKAGE = "67dbf102b19daa9ffbff085892f7eff29c920364"
STUDY = "9afa6677596a6a7f151557cb66e56499ee8f89ce"
TOOL = "matchit"
DIR = "docs/literature/" + TOOL + "/"
SCRIPTS = "tools/literature/" + TOOL + "/"
GUIDE = "literature/" + TOOL + "/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
NOTICE = "matchit-notice"
ENTRY = "src/main/java/org/jlinalg/cli/MatchItCli.java"
NATIVE = [TOOL + " nearest"]
UPSTREAM = [TOOL + " original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
IDS = ["P216"]
METHOD_DIGEST = "1f86416fdcf75d9d602eef37578c281db7318b5c63ae3d184aea862dcaa0da1c"
DETAIL = ("Native Java fits binomial propensity scores and greedily matches controls to treated units without replacement. "
          "The study used exon GC fraction and length, named calipers, common-support trimming and up to 100 controls per Y exon. "
          "The R adapter runs MatchIt 4.5.5, 4.6.0 or 4.7.2.")
ACTION = ("Preserve the source input order and rounded GC, check common support, caliper units and unmatched exons. "
          "MatchIt 4.6.0 reproduced the archived exon pairs. Its exported subclass labels and weights can disagree with those pairs. "
          "Inspect the consistency warning before using 4.6.0 weights, or rerun with 4.7.2. For SKIP3, supply the missing data or "
          "install the requested R release. For FAIL2, correct the listed columns, treatment groups or model and retry in a fresh directory.")
RESULTS = ("The released P216 analysis contains 46,169 exons. Java and original MatchIt 4.7.2 agreed on all 18,114 "
           "ordered control matches. The final xGen panel has 17,031 published control assignments. All were reproduced with the "
           "173 published Y exons and a sensitivity analysis retaining missing copy-number counts. The archived fit shared 12,827 of those pairs.")
NOTES = {"P216": "The authors' archived v1 R script matches autosomal exons to selected Y exons using GC and length. "
         "The code keeps controls with up to ten copy gains and losses; the text describes fewer than ten. "
         "The paper leaves the MatchIt version unspecified."}


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    pieces = previous.decode().split("\n\n")
    for old, new in (("**390 tool families**", "**391 tool families**"), ("142 native Java", "143 native Java"),
                     ("184 missing labels", "183 missing labels"), ("gwas-sumstats-harmoniser/REGISTRY.json", TOOL + "/REGISTRY.json")):
        require(pieces[1].count(old) == 1, "Previous handover census differs")
        pieces[1] = pieces[1].replace(old, new)
    queue, = [p for p in pieces if p.startswith("**Next priority is MatchIt (P216).**")]
    pieces.remove(queue)
    eta, = [p for p in pieces if p.startswith("**Estimated time for the remaining 184")]
    pieces[pieces.index(eta)] = eta.replace("184", "183").replace("172 occur in one paper", "171 occur in one paper")
    next_tool = ("**Next human genetics priority is GERMLINE2 (P078).** Review the ancient human DNA study's "
                 "identity-by-descent comparison and its separate GERMLINE and GERMLINE2 attributions. "
                 "[P078](https://doi.org/10.1038/s41588-023-01582-w)")
    intro = [DETAIL + " [Commands](" + TOOL + "/README.md)", RESULTS + " [Study evidence](" + TOOL + "/PAPERS.md)", ACTION, next_tool]
    return "\n\n".join(pieces[:2] + intro + pieces[2:]).encode()


def qualify_package():
    evidence = {}
    def report(name):
        data = frozen(PACKAGE, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data
    build = report("BUILD.json")
    report("NATIVE.md")
    require(build["status"] == "PASS" and not build["hosted_actions_used"] and build["total_tests"] == 9
            and build["focused_tests"] == {"org.jlinalg.cli.MatchItNativeTest": 6,
                                          "org.jlinalg.cli.MatchItOriginalTest": 3}
            and build["jar_sha256"] == "460f9e058eed33691dde2623d13892138dbefd67ada13df45b550c7a1e97b229"
            and build["public_commands"] == COMMANDS, "Packaged commands, digest or regression results differ")
    for path, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE, path).replace(b"\r\n", b"\n")) == digest, "Tested source differs: " + path)
    return dict(evidence_commit=PACKAGE, evidence_sha256=evidence, package_sha256=build["jar_sha256"],
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def qualify_study(jar):
    evidence = {}
    def report(name):
        data = frozen(STUDY, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data
    for name in ("PAPERS.md", "ORIGINAL.md", "NEIGHBOURS.md", "README.md"):
        report(name)
    roles = report("SOURCE-ROLES.json")
    require(roles["status"] == "PASS" and roles["screened"] == 250 and roles["direct"] == IDS, "Full-corpus source screen differs")
    gc = report("STUDY-GC.json")
    require(gc["source_matching"] == gc["tested_exons"] == 46169 and gc["bed_matching"] == 25994, "Study GC units differ")
    audit = report("NEIGHBOURS-COMPARISON.json")
    require(audit["status"] == "PASS" and audit["package_sha256"] == jar and audit["source_release"] == "MatchIt 4.7.2",
            "Independent solver or package differs")
    for variant, figures in {"inclusive": (46169,18114,6514,14173), "strict": (41333,18012,5650,13840)}.items():
        for engine in ("native", "original"):
            result = audit["packaged"][variant][engine]
            require(tuple(result[k] for k in ("exons","assigned_controls","discarded_controls","matched_slots_with_distance_ties")) == figures
                    and result["rounds"] == 100 and result["maximum_excess_over_nearest_probability_gap"] <= 1e-12
                    and result["score_max_absolute_difference"] < 1e-10 and result["maximum_weight_difference"] < 1e-10,
                    "Independent neighbour, probability, caliper or weight audit differs for "+engine+" "+variant)
    for comparison in audit["threshold_comparison"].values():
        require([comparison[k] for k in ("shared_controls","same_y_control_assignments","same_slots")] == [16274,12894,1580],
                "Copy-number threshold sensitivity differs")
    refs = report("STUDY-REFERENCES.json")
    original_ref = report("ORIGINAL-REFERENCES.json")
    require(original_ref["complete_generation_readback"] and int(original_ref["generation"]) > 0, "LaLonde reference recovery differs")
    require(len(refs["objects"]) == 19 and all(x["full_generation_readback_verified"] and int(x["generation"]) > 0
            and x["bytes"] > 0 and len(x["sha256"]) == 64 for x in refs["objects"].values()),
            "Study reference inventory or generation checks differ")
    panels = report("STUDY-PANELS.json")
    require(panels["status"] == "PASS" and panels["jar_sha256"] == jar and panels["full_final_pairs_reproduced_by_both_engines"]
            and len(panels["journal_tables"]) == 4 and panels["reason_for_867_final_controls_absent_from_released_script"] == {"gain_missing":449,"loss_missing":418}
            and [panels[k]["shared_exact_y_control_pairs"] for k in ("historical_model_vs_S1","final_Y_fit_vs_S1","sensitivity_vs_S1")] == [12827,13368,17031],
            "The released table or missing-count sensitivity differs")
    study = report("STUDY-COMPARISON.json")
    require(study["status"] == "PASS" and study["jar_sha256"] == jar
            and (study["nominal_treated"],study["nominal_controls"],study["discarded_controls"]) == (184,45985,6514),
            "Archived matching model comparison differs")
    require(set(study["comparisons"]) == {"native","4.5.5","4.6.0","4.7.2"}, "Archived study comparison release set differs")
    for engine, x in study["comparisons"].items():
        checked = x["checks"]
        require(x["tested_units"] == 46169 and x["tested_pairs"] == checked["control_id_matches"] == 18114
                and checked["distance_within_tolerance"] == checked["discard_matches"] == 46169,
                "Archived propensity score, common support or paired ID differs in "+engine)
        if engine == "4.6.0":
            require(checked["unit_subclass_conflicts_with_pair"] == 17831 and checked["weights_within_tolerance"] == 28056
                    and x["maximum_absolute_difference"]["weights"] > 97,
                    "MatchIt 4.6.0 inconsistency no longer matches the retained source behavior")
        else:
            require(checked["unit_subclass_conflicts_with_pair"] == 0
                    and checked["weights_within_tolerance"] == checked["subclass_matches"] == 46169,
                    "Subclass or weight comparison differs in "+engine)
    original = report("ORIGINAL-COMPARISON.json")
    require(original["status"] == "PASS" and original["jar_sha256"] == jar
            and set(original["releases"]) == {"4.5.5","4.6.0","4.7.2"}, "Original release comparisons differ")
    for release, evidence_row in original["releases"].items():
        for name, profile in evidence_row["profiles"].items():
            require(profile["units"] == profile["equal_propensities"] == profile["equal_weights"] == 614
                    and profile["pairs"] == {"largest":185,"smallest":312,"data":334}[name],
                    "Original LaLonde comparison differs for "+release+" "+name)
            conflicts = (profile["pair_subclass_conflicts"],profile["matrix_weight_conflicts"])
            expected = {"smallest":(126,254),"data":(150,301)}.get(name,(0,0)) if release == "4.6.0" else (0,0)
            require(conflicts == expected, "Original release's ordering inconsistency differs")
    require(set(original["study_checks"]) == {"study455","study460","study472","studyFinalY","studyMissing"}
            and all(a["equal_direct_bytes"] for a in original["study_checks"].values()), "Direct versus packaged R tables differ")
    return dict(evidence_commit=STUDY, evidence_sha256=evidence, package_sha256=jar), roles


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = qualify_package()
    record["study_evidence"], roles = qualify_study(record["package_sha256"])
    audit = runpy.run_path(str(ROOT / "tools/literature/matchit/source_roles.py"))["audit"]
    require(audit(cache) == roles, "Full text role review differs from the published source audit")
    role = roles["papers"]["P216"]
    require(role["primary"]["sha256"] == METHOD_DIGEST and role["reported_version"] is None
            and role["units"] == "Genomic exons on GRCh38", "Paper attribution differs")
    item, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(item["papers"] == IDS and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior MatchIt coverage differs")
    methods = {}
    for pid in IDS:
        paper, = [p for p in papers if p["paper_id"] == pid]
        use, = [t for t in paper["tools"] if t["tool_id"] == TOOL]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        source = roles["papers"][pid]
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == source["primary"]["sha256"],
                "Reviewed passage differs for " + pid)
        for row in (use, review):
            previous = row.get("source_role_qualification", {})
            require(previous.get("record") == "docs/literature/mosdepth/SOURCE-ROLES.json", "Prior source attribution differs")
            row.update(implementation_scope_note=NOTES[pid], source_role_qualification=dict(
                previous, record=SOURCE, previous_record=previous["record"], reported_version=source["reported_version"],
                source_release=source["source_release"]))
        methods[pid] = {"use_summary": use["use_summary"], "primary": source["primary"]}
    for row in (provider, item):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    item["previous_source_role_qualification"] = item["source_role_qualification"]
    item.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM,
                current_qualification=SCOPE, public_CLI_available=True, project_adapter_available=True,
                canonical_adapter_available=True, global_CLI_dispatch_available=True, current_documentation="docs/" + GUIDE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, new_scoped_integration_credit=1,
                new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    frequencies = Counter(len(t["papers"]) for t in tools if t["implementation_status"] == "missing")
    require(frequencies == {1:171, 2:6, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, matchit_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                               including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    checked = reconcile_named_coverage(tools, registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Updated census differs")
    for rows, key, path in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[path])
        rows_before = old["reviews"] if path == META[7] else old
        require([r for r in rows if r[key] != TOOL] == [r for r in rows_before if r[key] != TOOL], "Unrelated catalog row changed")
    def unrelated(rows):
        return [dict(p, tools=[t for t in p["tools"] if t["tool_id"] != TOOL]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper evidence changed")
    record.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=IDS,
                  new_observations=0, missing_labels_by_paper_count=frequencies, implementation_scope=DETAIL,
                  required_actions=ACTION, paper_notes=NOTES, covered_families=[TOOL], qualified_family_credit=1,
                  new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, record, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    census = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("Exon propensity matching with MatchIt", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, methods)], None, notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
