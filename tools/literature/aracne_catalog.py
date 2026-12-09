"""Qualify the ARACNe-AP network reconstruction in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import viper_activity_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
frozen = prior.frozen
BASE = "0929a0bcb7bc30baf4425a19e68c6c32a8e5f675"
PACKAGE = "bcdeada0d781c1e76e7a1051f525886a2dbd28d9"
STUDY = "d0fbf93d46152894c570c892c6f4743c7fd0c5a9"
JAR = "40440e1467d5faa997b645f33bbd0e3ad8d292de7a4de8caeab6050c2980c37d"
TOOL = "aracne"
CLI = "aracne-ap"
DIR = "docs/literature/" + TOOL + "/"
SCRIPTS = "tools/literature/" + TOOL + "/"
GUIDE = "literature/" + TOOL + "/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + name for name in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
NOTICE = TOOL + "-notice"
ENTRY = "src/main/java/org/jlinalg/cli/AracneApCli.java"
IDS = ["P134"]
NATIVE = [CLI + " infer", CLI + " dpi"]
UPSTREAM = [CLI + " infer-original", CLI + " network-original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "upstream-adapter-validated"
SOURCE_SHA = "597ca34ec0420567f98969bbfd3711b528ebde384343b37aadc4b3b0dc3a7d22"
ORIGINAL_SHA = "7fefa7ff7b908decfba46a0c1517f709cb1a7494b287afab85d7da758f2da5d1"
DETAIL = ("The upstream adapter runs the April 2016 ARACNe-AP release to calibrate mutual information, reconstruct "
          "regulator–target networks and consolidate seeded bootstrap runs. The native implementation estimates "
          "mutual information independently and provides a separate DPI operation for supplied candidate edges.")
ACTION = ("For release-specific scores, use infer-original or network-original with your own authorized JAR and Java 8. "
          "Native mutual-information scores differ materially on real expression data. For SKIP3, restore the specified "
          "runtime or input. For FAIL2, correct the expression or regulator IDs, cutoff or input format and use a new output directory.")
NOTES = {"P134": "ARACNe-AP inferred CUMC, ICGC and UNC bulk pancreatic regulatory networks. The authors reused a TCGA "
         "network and separately constructed single-cell and single-nucleus networks. They report 100 bootstraps and an "
         "MI p-value of 10⁻⁸. The exact software build and sampled single-cell identifiers are unreported."}
RESULTS = "On 242 CUMC epithelial expression profiles, the upstream adapter reproduced all 2,930 consensus edges from the original 100-bootstrap run, including MI and p-values. Native DPI reproduced all 1,706 retained edges at a cutoff of 0.04 nats using the original candidates. On the 6,249-gene B-cell panel, native and original MI selected 384 and 869 candidates, with 94 shared. These are panel reconstructions. Exact inputs for the five historical patient networks remain incomplete."


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, upstream=old["upstream"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    blocks = previous.decode().split("\n\n")
    for old, new in (("**396 tool families**", "**397 tool families**"), ("248 upstream", "249 upstream"),
                     ("178 missing labels", "177 missing labels"), ("viper-activity/REGISTRY.json", TOOL + "/REGISTRY.json")):
        require(blocks[1].count(old) == 1, "Previous handover census differs")
        blocks[1] = blocks[1].replace(old, new)
    idx, = [i for i,b in enumerate(blocks) if b.startswith("**Next human cancer methods priority is ARACNe in P134.**")]
    blocked = blocks.pop(idx).split("MaxQuant (six papers)", 1)[1]
    queue = ("**Next human genetics priority is SNPTEST in P107.** The APOE-stratified Alzheimer’s GWAS names "
             "three association packages. Verify which cohorts used SNPTEST and qualify additive association with "
             "genotype probabilities and covariates on public data. MaxQuant (six papers)" + blocked)
    idx, = [i for i,b in enumerate(blocks) if b.startswith("**Estimated time for the remaining 178")]
    blocks[idx] = blocks[idx].replace("178", "177").replace("166 occur in one paper", "165 occur in one paper")
    return "\n\n".join(blocks[:2] + [DETAIL + " [Commands](" + TOOL + "/README.md)",
                      RESULTS + " [Study evidence](" + TOOL + "/PAPERS.md)", ACTION, queue] + blocks[2:]).encode()


def qualify_package():
    raw = frozen(PACKAGE, DIR + "BUILD.json")
    b = json.loads(raw)
    require(b["status"] == "PASS" and b["java_release"] == 17 and not b["hosted_actions_used"] and b["jar_sha256"] == JAR
            and b["focused_tests"] == {"org.jlinalg.cli.AracneApNativeTest":9, "org.jlinalg.cli.AracneApOriginalTest":4}
            and b["public_commands"] == COMMANDS, "Packaged ARACNe qualification differs")
    for name, digest in b["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE, name).replace(b"\r\n", b"\n")) == digest, "Tested source differs: " + name)
    return dict(evidence_commit=PACKAGE, evidence_sha256={"BUILD.json":sha(raw)}, package_sha256=JAR,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def qualify_study():
    evidence = {}

    def report(name):
        data = frozen(STUDY, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data

    for name in ("PAPERS.md", "README.md", "ORIGINAL.md", "NATIVE.md", "PARTITION-CONTROLS.md"):
        report(name)
    roles = report("SOURCE-ROLES.json")
    require(roles["screened"] == 250 and roles["direct_use"] == roles["full_text_candidates"] == IDS
            and roles["reported_software_build"] is None and roles["roles"]["new_bulk"] == ["CUMC", "ICGC", "UNC"]
            and roles["roles"]["reused_bulk"] == ["TCGA"] and roles["roles"]["bulk_parameters"]["bootstraps"] == 100
            and roles["roles"]["scNET_parameters"]["mi_pvalue"] == 1e-8
            and roles["papers"]["P134"]["primary"]["sha256"] == SOURCE_SHA, "Study role attribution differs")
    refs = report("STUDY-REFERENCES.json")["objects"]
    require(len(refs) == 10 and all(o["full_generation_readback"] and int(o["generation"]) > 0 and
            o["bytes"] > 0 and len(o["sha256"]) == 64 for o in refs), "GCS reference evidence differs")
    original_control = report("PARTITION-ORIGINAL.json")
    native_control = report("PARTITION-NATIVE.json")
    require(native_control["status"] == original_control["status"] == "PASS" and native_control["package_sha256"] == JAR
            and original_control["original_release_sha256"] == ORIGINAL_SHA
            and [r["samples"] for r in native_control["profiles"]] == [128, 256, 512], "Partition controls differ")
    for n, o in zip(native_control["profiles"], original_control["profiles"], strict=True):
        require(n["expression_sha256"] == o["input_sha256"] and o["requested_p_value"] == 1e-8
                and o["null_permutations"] == 1024 and o["null_permutations_retained"] == 0
                and n["heldout_permutations"] == 512, "Control data or original null counts differ")
    chain = native_control["gaussian_chain"]
    require(chain["samples"] == 1024 and {(v["regulator"],v["target"]):v["retained_after_dpi"] for v in chain["edges"]}
            == {("X","M"):True, ("M","Y"):True, ("X","Y"):False}, "Independent chain DPI control differs")
    original = report("ORIGINAL-RESULTS.json")
    require(original["all_checks_passed"] and original["aracne_jar_sha256"] == ORIGINAL_SHA
            and original["omicsmatic_jar_sha256"] == JAR and original["sourceforge_release"] == "2016-04-01"
            and original["bcellViper_release"] == "1.48.0", "Original B-cell qualification differs")
    panel = original["panels"]["full"]
    require(panel["genes"] == 6249 and panel["samples"] == 25 and panel["direct_dpi_edges_removed"] == 1,
            "Expected real B-cell DPI reduction differs")
    for k, count in (("no-dpi", 869), ("dpi", 868), ("native_dpi_from_original_mi", 868)):
        comparison = panel["comparisons"][k]
        require(comparison["direct_edges"] == comparison["compared_edges"] == comparison["identical_numeric_rows"] == count,
                "Direct B-cell original or native pruning rows differ")
    small = original["panels"]["compact"]
    for key, edges in (("bonferroni",69), ("uncorrected",1509)):
        boot = small["comparisons"][key]
        require(boot["direct_edges"] == boot["identical_numeric_rows"] == edges and boot["max_abs_pvalue"] == 0
                and boot["direct_bootstraps"] == boot["packaged_bootstraps"] == 20 and boot["identical_bootstrap_set"],
                "Original B-cell bootstrap and consolidation results differ")
    estimator = report("ORIGINAL-NATIVE-ESTIMATOR.json")
    measured = estimator["panels"]["full"]
    require(estimator["omicsmatic_jar_sha256"] == JAR and measured["within_gene_tied_rows"] == 0
            and measured["no-dpi"]["direct_edges"] == 869 and measured["no-dpi"]["compared_edges"] == 384
            and measured["no-dpi"]["matched_keys"] == 94, "Measured native-estimator discrepancy differs")
    study = report("STUDY-COMPARISON.json")
    prep, direct = study["preparation"], study["original"]
    require(study["packaged"]["candidate_sha256"] == JAR and direct["jar_sha256"] == ORIGINAL_SHA
            and direct["bootstraps"] == 100 and direct["mi_pvalue"] == 1e-8
            and prep["epithelial_sample_columns"] == 242 and prep["tested_regulators"] == 64
            and prep["ordered_nonself_pairs"] == 135104, "CUMC input panel or release differs")
    comparisons = study["comparisons"]
    for name, count in (("original_single_vs_adapter",8), ("original_unpruned_vs_adapter",8),
                        ("original_consensus_vs_adapter",2930), ("diagnostic_native_pruning_of_original_candidates",1706)):
        matched = comparisons[name]
        require(matched["reference_edges"] == matched["comparison_edges"] == matched["shared_edges"] == count
                and matched["max_abs_mi"] == matched.get("max_abs_pvalue",0) == 0, "CUMC numerical comparison differs")
    require(comparisons["primary_original_vs_native"]["comparison_edges"] == 0 and
            comparisons["diagnostic_original_unpruned_vs_native"]["reference_edges"] == 1722 and
            comparisons["diagnostic_original_unpruned_vs_native"]["comparison_edges"] == 633,
            "CUMC native-estimator discrepancy differs")
    return dict(evidence_commit=STUDY, evidence_sha256=evidence, package_sha256=JAR), roles


def transition(cache):
    before = {p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record = qualify_package()
    record["study_evidence"],roles = qualify_study()
    screen = runpy.run_path(str(ROOT/SCRIPTS/"study_roles.py"))["screen"]
    require(screen(cache)==roles, "Whole-cohort source audit differs")
    paper, = [p for p in papers if p["paper_id"]=="P134"]
    item, = [t for t in tools if t["id"]==TOOL]
    provider, = [t for t in registry if t["id"]==TOOL]
    require(item["papers"]==IDS and item["implementation_status"]==provider["current_coverage"]=="missing",
            "Prior ARACNe attribution or coverage differs")
    use, = [r for r in paper["tools"] if r["tool_id"]==TOOL]
    review, = [r for r in ledger["reviews"] if r["tool_id"]==TOOL and r["pmcid"]==paper["pmcid"]]
    passage, = [r for r in roles["indexed_paragraphs"]["P134"] if r["sha256"]==SOURCE_SHA]
    require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==SOURCE_SHA and
            roles["ledger_sha256"]["P134"]==[SOURCE_SHA] and passage["paragraph"]==use["evidence_paragraph_index"],
            "P134 reviewed methods passage differs")
    for row in (use,review):
        row.update(implementation_scope_note=NOTES["P134"],source_role_qualification=dict(
            record=SOURCE,reported_version=None,software="ARACNe-AP",source_role=NOTES["P134"]))
    methods = {"P134":{"use_summary":use["use_summary"],"primary":dict(passage,paragraph_index=passage["paragraph"])}}
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider, implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                validation_note=ACTION,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                current_qualification=SCOPE,public_CLI_available=True,project_adapter_available=True,
                canonical_adapter_available=True,global_CLI_dispatch_available=True,current_documentation="docs/"+GUIDE,
                source_role_qualification=SOURCE,paper_role_coverage=NOTES,new_scoped_integration_credit=1,
                new_native_family_credit=0,new_upstream_family_credit=1)
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    frequencies = Counter(len(t["papers"]) for t in tools if t["implementation_status"] == "missing")
    require(frequencies == {1:165, 2:6, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, aracne_scope=SCOPE, implementation_status_counts=dict(counts))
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
                  independent_native_mi_matches_original=False,
                  required_actions=ACTION, paper_notes=NOTES, covered_families=[TOOL], qualified_family_credit=1,
                  new_native_family_credit=0, new_upstream_family_credit=1)
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, record, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    census = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("ARACNe pancreatic regulatory-network inference", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
