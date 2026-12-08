"""Admit P078's independently qualified IBIS workflows to the fixed omics catalog."""
import argparse
from collections import Counter
import json
import subprocess
from pathlib import Path

from importlib import import_module
audit = import_module("ibis.study_roles").audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from cibersortx_catalog import refresh_product_notices, SCOPE as CIBERSORTX_SCOPE
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import ROOT, META, DATA, SUMS, update_checksums
from popcorn_catalog import encoded as encode
from saw_catalog import raw_git, sha
from paper_role_publication import publish_review_views, require, update_outputs

HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
PREVIOUS_REGISTRY = "docs/literature/hapne-ibd/REGISTRY.json"
PREVIOUS_NOTICE = "hapne-ibd-notice"
PREVIOUS_TOTALS = dict(papers=250,named_labels=579,provider_definitions=620,observations=2990,reviewed_uses=2990,pending_uses=0,scoped_families=355,native=120,upstream=235,missing_labels=203,whole_goal_complete=False)
BASE = "ff533f2e81de2a5da8aa84279db777bedcf6efad"
SCIENCE = "831676589cc1cf98621a3f99c1ff3ae0468baf4f"
DIR = "docs/literature/ibis/"
SOURCE, SCOPE, REGISTRY = [DIR+n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/IbisCli.java"
GUIDE = "literature/ibis/README.md"
NOTICE = "ibis-notice"
NATIVE = ["ibis "+s for s in ("detect","add-map","map-length","coefficients","evaluate")]
UPSTREAM = ["ibis original"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P078":"The authors used IBIS 1.20.9 to call shared segments in high-coverage ancient genomes for visual review and benchmarked its precision and recall when the genotypes were downsampled. The detector tests for opposing homozygotes in unphased genotypes."}
DETAIL = ("IBIS calls long identity-by-descent segments from unphased diploid genotypes. Java detects IBD1, IBD2 and individual HBD, prepares genetic maps, estimates pairwise kinship and evaluates segment overlap. "
          "The original IBIS 1.20.9 executable is also available through a validated adapter.")
NOTES = {"P078":"The authors released 8,000 benchmark replicates. The IBIS results include 500 positive precision values in the 5–6 cM bin, below the documented 7 cM default. The exact original downsampled calls and 134 curated segments were unavailable. Separate chromosome 3 checks used six Hazelton individuals and five study negative controls."}
ACTION = ("Check the genetic map units and the PLINK FAM order. The qualified original IBIS 1.20.9 build misreads sample slots 33–64 in each 64-person block. In each of two 99-person panels it reported 595 false whole-chromosome IBD2 calls. "
          "Use native ibis detect or the documented original panel-union script, which checks all pairs with at most 32 people per run. SKIP3 reports an unavailable input or runtime. FAIL2 reports an invalid input or failed analysis. When evaluating calls, use --fam to reconcile FID:IID and IID labels and verify that the truth and call sets share sample pairs. Read the run warnings before using results.")
NEXT = ("**Next priority is BWA-meth (P174).** This human KDM2A study aligned enzymatic methyl-sequencing reads from peripheral blood to GRCh38 with BWA-meth. The MIT-licensed upstream software and the authors’ pipeline are public. Public human blood methylomes allow an independent alignment check alongside the study evidence. "
        "[P174](https://doi.org/10.1016/j.ajhg.2025.12.004) · [BWA-meth](https://github.com/brentp/bwa-meth) · [Study pipeline](https://github.com/StephanHolgerD/methylmappdedupmethyldackelsnakemake)")
REQUIRED_EVIDENCE = {"README.md","BUILD.json","NATIVE.md","ORIGINAL.md","UTILITIES.md","PAPERS.md","SOURCE-ROLES.json","STUDY-PUBLISHED.json","STUDY-FIGURE-STATISTICS.tsv","STUDY-NATIVE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","UTILITIES-COMPARISON.json","UTILITIES-RETENTION.json","ORIGINAL-COMPARISON.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","NATIVE-REPLAY.json","NATIVE-COMPARISON.json","NATIVE-ORDER-CONTROL.json","NATIVE-REFERENCES.json","NATIVE-RETENTION.json","NATIVE-DIAGNOSTICS.json","ORIGINAL-LARGE-PANEL.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-PUBLICATION.json","UTILITIES-PUBLICATION.json"}

def totals():
    old = PREVIOUS_TOTALS
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for old,new in [("**355 tool families**","**356 tool families**"),("120 native Java","121 native Java"),("203 missing labels","202 missing labels"),("hapne-ibd/REGISTRY.json","ibis/REGISTRY.json")]:
        require(intro.count(old)==1,"Previous handover changed")
        intro=intro.replace(old,new)
    previous,=[s for s in sections if s.startswith("**Next priority is IBIS")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 203")]
    eta=old_eta.replace("203","202").replace("7.4 weeks","7.2 weeks").replace("2.0–6.8","2.0–6.7").replace("191 occur","190 occur")
    other=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [previous,old_eta,*other]]
    links=" [Native segment detector](ibis/NATIVE.md) · [Original detector](ibis/ORIGINAL.md) · [Study comparison](ibis/PAPERS.md)"
    return "\n\n".join([title,intro,DETAIL+links,NOTES["P078"],ACTION,NEXT,*other,eta,*history]).encode()


def qualify():
    paths = subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names = sorted(path[len(DIR):] for path in paths if path.endswith((".json",".md",".tsv")) and "CLEANUP" not in path)
    require(REQUIRED_EVIDENCE.issubset(names),"Missing science evidence: "+str(REQUIRED_EVIDENCE.difference(names)))
    data, hashes = {}, {}
    statuses={"NATIVE-COMPARISON.json":"PASS_WITH_REPRODUCED_ORIGINAL_COHORT_SIZE_DISCREPANCY","NATIVE-ORDER-CONTROL.json":"PASS_WITH_REPRODUCED_ORIGINAL_COHORT_SIZE_DISCREPANCY"}
    for name in names:
        raw = raw_git(SCIENCE, DIR+name)
        local = (ROOT/DIR/name).read_bytes()
        require(raw == local or raw == local.replace(b"\r\n",b"\n"), "Evidence differs from frozen commit: "+name)
        hashes[name] = sha(raw)
        if name.endswith(".json"):
            data[name] = json.loads(raw)
            if "status" in data[name]:
                expected = statuses.get(name,"PASS")
                require(data[name]["status"]==expected,"Unqualified evidence: "+name)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(build["tests_passed"]==len(build["tests"]) and len(build["packaged_entry_sha256"])>=10, "Missing packaged tests/classes")
    native_replay = data["NATIVE-REPLAY.json"]
    original_replay = data["ORIGINAL-PUBLICATION.json"]
    utility_replay = data["UTILITIES-PUBLICATION.json"]
    initial = native_replay["initial_jar_sha256"]
    require(jar != initial and native_replay["jar_sha256"] == jar and
            (original_replay["original_qualification_jar_sha256"], original_replay["publication_jar_sha256"]) == (initial, jar) and
            (utility_replay["first_verified_jar"], utility_replay["jar_sha256"]) == (initial, jar), "Unlinked release artifacts")
    initial_receipts = {"ORIGINAL-COMPARISON.json", "ORIGINAL-DIAGNOSTICS.json", "ORIGINAL-RETENTION.json",
                        "UTILITIES-COMPARISON.json", "UTILITIES-RETENTION.json"}
    for name, receipt in data.items():
        if "jar_sha256" in receipt:
            require(receipt["jar_sha256"] == (initial if name in initial_receipts else jar), "Unexpected artifact: " + name)
    require(len(original_replay["scientific_profiles"]) == 10 and len(original_replay["identical_failure_diagnostics"]) == 8
            and original_replay["source_row_counts_match_initial_qualification"], "Original release replay differs")
    require(utility_replay["matched_archived_scientific_products"] == 17 and
            utility_replay["fam_crosswalk"] == dict(cohort=23, original_segments=56, unmapped_matches_in_each_direction=0,
                                                    mapped_matches_in_each_direction=56, unmapped_warning_present=True),
            "FAM crosswalk or other final utilities differ")
    figure = data["STUDY-PUBLISHED.json"]
    require((figure["replicate_cells"], figure["ibis_cells"], figure["positive_ibis_precision_observations_bin_5_6"]) == (8000,4000,500)
            and (figure["figure_verification"]["points"], figure["figure_verification"]["error_bars"]) == (80,160),
            "Source benchmark or 5–6 cM observation differs")
    study = data["STUDY-NATIVE.json"]
    segments = {(x["panel"], x["minimum_cm"]): x["segments"] for x in study["studies"]}
    expected = {("negative-diploid",4):0, ("negative-diploid",7):0, ("hazelton-gt",4):29,
                ("hazelton-gt",7):22, ("hazelton-gp99",4):35, ("hazelton-gp99",7):26}
    require(segments == expected and len(study["studies"]) == 6 and study["original_ancibd_comparator"]["pairs"] == 15 and
            all(x["direct_original_vs_packaged_original_bytes_identical"] and x["native_full_row_multisets_agree"]
                and x["native_compared_columns"] == 12 and x["fam_crosswalk_metrics_byte_identical"] for x in study["studies"]),
            "Study panel, native/direct segment content or FAM-aware scores differ")
    roles=data["SOURCE-ROLES.json"]
    require(roles["direct_applications"]==["P078"] and "Bin Chicken" in roles["source_roles"]["P054"]["role"], "Paper role or unrelated name changed")
    native=data["NATIVE-COMPARISON.json"]
    require(native["case_count"]==13 and native["exact_segment_fields"]==104652,"Native segment comparison differs")
    control=data["NATIVE-ORDER-CONTROL.json"]["populations"]
    require(set(control)=={"CEU","FIN"} and all(v["whole_chr_ibd2_pairs"]==595 and v["affected_people"]==35 and v["all_pairs_tested"]==4851 and v["full_chr_ibd2_confirmed_by_small_pairs"]==0 for v in control.values()),"Original participant order discrepancy changed")
    require(len(data["NATIVE-DIAGNOSTICS.json"]["cases"])==8 and data["NATIVE-REFERENCES.json"]["fully_restored_generations"]==3 and data["NATIVE-RETENTION.json"]["all_members_reread"],"Missing detector admission or retention evidence")
    require(data["NATIVE-REPLAY.json"]["all_final_outputs_exactly_match_original_private_archive"] and len(data["ORIGINAL-COMPARISON.json"]["profiles"])==10 and len(data["ORIGINAL-DIAGNOSTICS.json"]["cases"])==8, "Final replay or original workflow controls differ")
    require(data["UTILITIES-COMPARISON.json"]["map"]["markers"]==693051 and len(data["UTILITIES-COMPARISON.json"]["kinship"])==4,"Map or kinship qualification differs")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                initial_qualification_jar_sha256=initial,source_commit=build["implementation_commit"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, PREVIOUS_REGISTRY, CIBERSORTX_SCOPE]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], PREVIOUS_REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == PREVIOUS_TOTALS, "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "ibis"]
    provider, = [r for r in registry if r["id"] == "ibis"]
    require(item["papers"] == ["P078"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous IBIS coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P078"]
    src = record["source_roles"]["P078"]
    primary, = [p for p in src["passages"] if p["section"] == "Results / Evaluating ancIBD / Comparing to other methods" and p["index"]==12]
    matching = [r for r in paper["tools"] if r["tool_id"]=="ibis"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="ibis"]
    require(paper["pmcid"]==src["pmcid"] and len(matching)==len(reviewed)==1 and
            all(r["evidence_paragraph_sha256"]==primary["sha256"] for r in matching+reviewed), "P078 evidence changed")
    for r in matching+reviewed:
        r.update(use_summary=METHODS["P078"],implementation_scope_note=NOTES["P078"],
                 source_role_qualification=dict(record=SOURCE,role=src["role"],reported_version="1.20.9",
                        qualified_releases=["1.20.9"],methods_paragraphs=[12],references=src["references"]))
    status = "native-subset-validated"
    stale = item["implementation_scope"]
    if stale not in item.get("superseded_coverage_notes", []):
        item.setdefault("superseded_coverage_notes", []).append(stale)
    if stale not in provider.setdefault("superseded_coverage_notes", []):
        provider["superseded_coverage_notes"].append(stale)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True,
                project_adapter_available=True, canonical_adapter_available=True, global_CLI_dispatch_available=True, current_qualification=SCOPE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 190, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, ibis_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", PREVIOUS_REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "ibis"] == [x for x in old if x[key] != "ibis"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "ibis"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P078"],
                  new_observations=0, quantitatively_checked_papers=["P078"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("IBIS shared segments in ancient and modern human genomes", counts, DETAIL + " P078 " + NOTES["P078"], ACTION, GUIDE, NOTICE, PREVIOUS_NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "ibis", notice))
    after[CIBERSORTX_SCOPE] = before[CIBERSORTX_SCOPE]
    refresh_product_notices(after)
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
