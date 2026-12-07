"""Admit P154's independently qualified STAAR workflows to the fixed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from importlib import import_module
audit_roles = import_module("staar.study_roles").main
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import ROOT, META, DATA, SUMS, update_checksums
from popcorn_catalog import encoded as encode
from saw_catalog import raw_git, sha
from paper_role_publication import publish_review_views, require, update_outputs

HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
PREVIOUS_REGISTRY = "docs/literature/dexseq/REGISTRY.json"
PREVIOUS_NOTICE = "dexseq-notice"
PREVIOUS_TOTALS = dict(papers=250,named_labels=579,provider_definitions=620,observations=2990,reviewed_uses=2990,
                       pending_uses=0,scoped_families=350,native=115,upstream=235,missing_labels=208,whole_goal_complete=False)
BASE = "db32d842dd355756459dab60773230178a31483d"
SCIENCE = "875efe912a20b8c770047fad5fa37196fa71f944"
DIR = "docs/literature/staar/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/StaarCli.java"
GUIDE = "literature/staar/README.md"
NOTICE = "staar-notice"
NATIVE = ["staar score-test","staar combine-components","staar correct-masks"]
UPSTREAM = ["staar original"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P154":"Used STAAR 0.9.6 to test five coding variant masks per gene using PHRED-scaled annotations. The authors compared STAAR-O discoveries and replication across quantitative traits and examined calibration in binary traits. Their script applies Bonferroni correction across observed masks per gene and then across tested genes per trait. The paper reports 19,388 genes."}
DETAIL = ("STAAR tests rare-variant sets for association using functional annotations. Java calculates Burden, SKAT and ACAT-V from keyed scores and covariance, combines their weighted components, and applies the P154 corrections. "
          "The original R adapter fits quantitative or binary null models, supports kinship in the standard profile, and runs each requested gene and mask.")
NOTES = {"P154":"Published P154 figures report 255 STAAR discoveries in training traits and 70 in held-out traits. The held-out replication curve marks rank 69. Participant-level UK Biobank data require approved access. Independent LDLR tests matched original fits on measured expression in 445 GEUVADIS participants and on recorded sex as a population-adjusted negative control in 2,504 1000 Genomes participants."}
ACTION = ("EAC sums the input effect-allele dosages across a mask before MAF filtering. The cumulative minor allele count describes the variants retained by the test. P154 skips raw EAC below 10 and retains variants with MAF strictly below 0.001. "
          "Selected findings alone cannot establish the full study denominator. SKIP3 identifies unavailable dependencies or inputs, or a batch without eligible masks. FAIL2 identifies invalid data, failed original models or incompatible options. Read WARNINGS.md and runtime.log before retrying in a fresh directory.")
NEXT = ("**Next priority is CAVIAR (P104).** The human brain eQTL atlas used CAVIAR 2.0.0 with study LD, one causal variant and 95% credible sets. "
        "Start with the authors’ public summary results and credible-set sizes in Supplementary Table 1. Validate the original executable on an accessible locus with aligned Z scores and LD. Participant-level data require approval. "
        "[P104](https://doi.org/10.1038/s41588-026-02733-5) · [Analysis archive](https://doi.org/10.5281/zenodo.21226934) · [Original software](https://github.com/fhormoz/caviar)")


def totals():
    old = PREVIOUS_TOTALS
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**350 tool families**","**351 tool families**"),("115 native Java","116 native Java"),
                    ("208 missing labels","207 missing labels"),("dexseq/REGISTRY.json","staar/REGISTRY.json")]:
        require(intro.count(old)==1, "Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [s for s in sections if s.startswith("**Next priority is STAAR")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 208")]
    eta = ("**Estimated time for the remaining 207 named tools.** Between November 23 and December 7, 128 labels in the original missing list gained validated implementations. "
           "That rate would cover a fixed list of 207 in about 3.2 weeks. The two individual weeks resolved 30 and 99 labels, equivalent to 2.1–6.9 weeks before access delays. "
           "After additions, aliases and other catalog changes, the overall missing list fell from 258 to 234 to 207, equivalent to 8.1 weeks if the net pace continues. "
           "Of the 207 outstanding labels, 195 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "
           "[November 23](https://github.com/robbyjo/OmicsMatic/blob/4853aece34ed8eac483059c7f6b26b18a7f2e7a6/docs/literature/omics-2023-2026/tool-inventory.json) · "
           "[November 30](https://github.com/robbyjo/OmicsMatic/blob/0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8/docs/literature/omics-2023-2026/tool-inventory.json) · [Current inventory](omics-2023-2026/tool-inventory.json)")
    other = [s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [s for s in sections if s not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native methods](staar/NATIVE.md) · [Original workflow](staar/ADAPTER.md) · [Study comparisons](staar/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P154"],ACTION,NEXT,*other,eta,*history]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        path = Path(scratch)/"roles.json"
        audit_roles(argparse.Namespace(xml_cache=cache,out=path))
        return json.loads(path.read_bytes())


def qualify():
    names = ["BUILD.json","SOURCE-ROLES.json","NATIVE-COMPARISON.json","NATIVE-RETENTION.json",
             "ADAPTER-DIAGNOSTICS.json","ADAPTER-HUMAN.json","ADAPTER-PRIVATE-RETENTION.json","ADAPTER-REFERENCES.json",
             "ORIGINAL-RUNTIME.json","ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-SCIENCE.json",
             "STUDY-TABLES.json","STUDY-NATIVE.json","STUDY-FIGURES.json","STUDY-PRIVATE-RETENTION.json","STUDY-REFERENCES.json",
             "README.md","NATIVE.md","ADAPTER.md","ORIGINAL.md","PAPERS.md"]
    data, hashes = {}, {}
    for name in names:
        raw = raw_git(SCIENCE, DIR+name)
        local = (ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"), "Evidence differs from frozen source: "+name)
        hashes[name] = sha(raw)
        if name.endswith(".json"):
            data[name] = json.loads(raw)
            require(data[name]["status"]=="PASS", "Unqualified evidence: "+name)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(jar=="effd09529c5d67432786d5b6a56d1518bf1520cb0fd4a51203e362cfdd35bb88" and build["jar_bytes"]==252525420 and
            build["implementation_commit"]=="fd48e7ceecbd2e5a1ee74e000defa56cb4b2f87e" and
            build["tests_passed"]==len(build["tests"])==13 and len(build["packaged_entry_sha256"])==14, "Build or regression tests differ")
    for name in ["NATIVE-COMPARISON.json","ADAPTER-DIAGNOSTICS.json","ADAPTER-HUMAN.json","ORIGINAL-COMPARISON.json","STUDY-NATIVE.json"]:
        require(data[name]["jar_sha256"]==jar,"Different tested executable in "+name)
    role = data["SOURCE-ROLES.json"]
    require(role["articles"]==250 and role["catalog_tool_uses"]==2990 and role["direct_applications"]==["P154"] and
            set(role["source_roles"])=={"P106","P127","P141","P154","P204","P207","P231"} and
            role["source_roles"]["P154"]["method_references"]==["CR28"],"Corpus role or underlying references differ")
    native=data["NATIVE-COMPARISON.json"]
    require(native["samples"]==91 and native["cases"]==36 and native["eligibility_checks"]==1248 and native["pvalues_checked"]==612 and
            native["disagreements"]==0 and native["max_absolute_difference"]<3e-10 and
            all(x["roundtrip_byte_identical"] for x in native["comparisons"]) and data["NATIVE-RETENTION.json"]["full_readback"],
            "Native allele eligibility, score tests or result preservation differ")
    orig=data["ORIGINAL-COMPARISON.json"]; science=data["ORIGINAL-SCIENCE.json"]
    require(orig["runs"]==16 and orig["totals"]==dict(sets=32,strictly_identical_original_sets=32,variant_memberships=1992,
            component_rows=972,table_numbers=3124,original_object_numbers=1100,null_values=223760) and
            orig["maximum_differences"]["max_null_abs"]==orig["maximum_differences"]["max_object_abs"]==0 and
            set(data["ORIGINAL-RUNTIME.json"]["releases"])=={"0.9.6","0.9.8.2"} and
            all(r["full_generation_readback_verified"] for r in data["ORIGINAL-REFERENCES.json"]["files"]) and
            science["original_simulation"]["samples"]==10000 and sum(r["matched_to_printed_rounding"] for r in science["historical_vignette"])==154 and
            science["small_pedigree"]["samples"]==400 and science["private_scientific_retention"]["all_members_reverified"] and
            all({r["profile"] for r in science["direct_source_analyses"] if r["release"]==v}>={"pedigree-binomial","pedigree-related"}
                for v in ("0.9.6","0.9.8.2")),"Original mixed-model or reference cohort results differ")
    diag=data["ADAPTER-DIAGNOSTICS.json"]["cases"]; human=data["ADAPTER-HUMAN.json"]["profiles"]
    require(Counter(x["exit_code"] for x in diag)=={0:1,3:4,2:8} and diag[-1]["unchanged"] and
            sum(x.get("admitted_test_sets",0) for x in diag)==3 and
            sum(x["tsv_numeric_checks"] for x in human.values())==230 and
            sum(x["complete_original_S4_or_list_results_exact"] for x in human.values())==10 and
            sum(x["fitted_values_and_residuals_exact"] for x in human.values())==11796 and
            sum(x["rare_variant_flags_exact"] for x in human.values())==74 and
            all(human[v+"-expression"]["samples"]==445 and human[v+"-binary"]["samples"]==2504 for v in ("0.9.6","0.9.8.2")),
            "Diagnostic statuses, published result admission or LDLR comparisons differ")
    require(data["ADAPTER-REFERENCES.json"]["new_reference"]["readback"] and data["ADAPTER-REFERENCES.json"]["reused_generation_readbacks"]==3 and
            data["ADAPTER-PRIVATE-RETENTION.json"]["files"]==41 and data["ADAPTER-PRIVATE-RETENTION.json"]["full_private_readback"],
            "Independent real human result preservation differs")
    figures=data["STUDY-FIGURES.json"]; trained=figures["quantitative"]["trained"]; held=figures["quantitative"]["held_out"]
    require(trained["discoveries"]["STAAR"]["total"]==255 and held["discoveries"]["STAAR"]["total"]==70 and
            trained["replication"]["STAAR"]["replicated_at_significant_rank"]==205 and
            held["replication"]["STAAR"]["significant_rank"]==69 and held["replication"]["STAAR"]["replicated_at_significant_rank"]==53 and
            figures["binary"]["plotted_STAAR_markers"]==38 and figures["binary"]["tabulated_binary_traits"]==63 and
            data["STUDY-TABLES.json"]["P154"]["printed_flag_vs_exact_Ensembl_join_differences"]==0,"P154 published findings differ")
    profiles=data["STUDY-NATIVE.json"]["profiles"]
    require(set(profiles)=={"source","paper-wide"} and profiles["source"]["denominators"]=={"LDL-C":7,"TC":6} and
            profiles["paper-wide"]["denominators"]=={"LDL-C":19388,"TC":19388} and all(
            p["eligible_mask_rows"]==17 and p["gene_trait_pairs"]==13 and p["numeric_gene_and_outer_p_checks"]==26 and
            p["all_threshold_decisions_exact"] and p["selected_input_warning_present"] for p in profiles.values()) and
            data["STUDY-PRIVATE-RETENTION.json"]["complete_private_readback"] and data["STUDY-REFERENCES.json"]["complete_generation_readback"],
            "Public post-fit reference, correction family or study result custody differs")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                source_commit=build["implementation_commit"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, PREVIOUS_REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], PREVIOUS_REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == PREVIOUS_TOTALS, "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "staar"]
    provider, = [r for r in registry if r["id"] == "staar"]
    require(item["papers"] == ["P154"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous STAAR coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P154"]
    src = record["source_roles"]["P154"]
    primary, = [p for p in src["paragraphs"] if p["section"] == "Methods / Alternative RVAT methods / STAAR" and p["index"]==40]
    matching = [r for r in paper["tools"] if r["tool_id"]=="staar"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="staar"]
    require(paper["xml_sha256"]==src["article_sha256"] and len(matching)==len(reviewed)==1 and
            all(r["evidence_paragraph_sha256"]==primary["sha256"] for r in matching+reviewed), "P154 evidence changed")
    for r in matching+reviewed:
        r.update(use_summary=METHODS["P154"],implementation_scope_note=NOTES["P154"],
                 source_role_qualification=dict(record=SOURCE,role=src["source_role"],reported_version="0.9.6",
                        qualified_releases=["0.9.6","0.9.8.2"],methods_paragraphs=[40],references=src["method_references"]))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 195, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, staar_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", PREVIOUS_REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "staar"] == [x for x in old if x[key] != "staar"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "staar"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P154"],
                  new_observations=0, quantitatively_checked_papers=["P154"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("STAAR and the P154 rare-variant association comparison", counts, DETAIL + " P154 " + NOTES["P154"], ACTION, GUIDE, NOTICE, PREVIOUS_NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "staar", notice))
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
