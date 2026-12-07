"""Admit P104's independently qualified CAVIAR workflows to the fixed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from importlib import import_module
audit_roles = import_module("caviar.study_roles").main
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import ROOT, META, DATA, SUMS, update_checksums
from popcorn_catalog import encoded as encode
from saw_catalog import raw_git, sha
from paper_role_publication import publish_review_views, require, update_outputs

HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
PREVIOUS_REGISTRY = "docs/literature/staar/REGISTRY.json"
PREVIOUS_NOTICE = "staar-notice"
PREVIOUS_TOTALS = dict(papers=250,named_labels=579,provider_definitions=620,observations=2990,reviewed_uses=2990,
                       pending_uses=0,scoped_families=351,native=116,upstream=235,missing_labels=207,whole_goal_complete=False)
BASE = "893328e097c17b7bb6c4a4071453639884b7b55d"
SCIENCE = "a3a8135e83107d82c8e7bf95e0fb923786f09411"
DIR = "docs/literature/caviar/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/CaviarCli.java"
GUIDE = "literature/caviar/README.md"
NOTICE = "caviar-notice"
NATIVE = ["caviar prepare-ld","caviar finemap"]
UPSTREAM = ["caviar original"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P104":"The authors used single-trait CAVIAR to fine-map human brain cis-eQTL loci, allowing one causal variant. Their workflow matched signed Z scores to study LD, excluded exactly zero Z, and called the executable for a peak absolute Z of at least 2. CAVIAR ranked normalized variant weights to select a set with cumulative mass of at least 0.95."}
DETAIL = ("CAVIAR fine-maps a single locus from signed Z scores and LD. Java converts signed PLINK pairs into position-ordered inputs and fits the source likelihood with a specified causal-count cap. "
          "The original adapter verifies CAVIAR 2.0 and 2.2 and reports set weights, marginal causal posteriors, credible sets and causal-count probabilities.")
NOTES = {"P104":"The P104 supplement reports 44,185 gene–cell entries across eight classes and 80,291 across 24 subclasses. Exact per-locus posteriors and cohort LD were unavailable. Independent GTEx frontal-cortex checks at four reported loci returned three concordant sets and one excluded locus. A separate 445-person GEUVADIS LDLR analysis used 70 measured common variants, with 65 selected in the one- and two-causal models. The packaged preparation is checked against the deposited Perl converter on 2,415 signed PLINK correlations."}
ACTION = ("Check signed dosage alleles, Z/LD order and the source model version. The original set-selection weight is normalized across variants. Marginal causal probabilities also reflect null-model mass. "
          "SKIP3 identifies a missing runtime or input, a version mismatch, or an excluded study locus. FAIL2 reports invalid LD, a failed original likelihood or inconsistent posterior outputs. Review WARNINGS.md and diagnostics, then choose a fresh destination.")
NEXT = ("**Next priority is SUPPA2 (P201).** The authors ran generateEvents on Ensembl GRCh38 release 110 and calculated sample-level splicing PSI from Salmon 1.9.0 transcript TPMs. "
        "The MIT-licensed software, public study tables and preserved human annotation reference allow independent qualification. The original participant TPMs require approved EGA access. "
        "[P201](https://doi.org/10.1016/j.ajhg.2024.09.004) · [Study references](dexseq/STUDY-REFERENCES.json) · [SUPPA2](https://github.com/comprna/SUPPA)")


def totals():
    old = PREVIOUS_TOTALS
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**351 tool families**","**352 tool families**"),("116 native Java","117 native Java"),
                    ("207 missing labels","206 missing labels"),("staar/REGISTRY.json","caviar/REGISTRY.json")]:
        require(intro.count(old)==1, "Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [s for s in sections if s.startswith("**Next priority is CAVIAR")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 207")]
    eta = ("**Estimated time for the remaining 206 named tools.** Between November 23 and December 7, 129 labels in the original missing list gained validated implementations. "
           "That rate would cover a fixed list of 206 in about 3.2 weeks. The two individual weeks resolved 30 and 100 labels, equivalent to 2.1–6.9 weeks before access delays. "
           "After additions, aliases and other catalog changes, the overall missing list fell from 258 to 234 to 206, equivalent to 7.9 weeks if the net pace continues. "
           "Of the 206 outstanding labels, 194 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "
           "[November 23](https://github.com/robbyjo/OmicsMatic/blob/4853aece34ed8eac483059c7f6b26b18a7f2e7a6/docs/literature/omics-2023-2026/tool-inventory.json) · "
           "[November 30](https://github.com/robbyjo/OmicsMatic/blob/0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8/docs/literature/omics-2023-2026/tool-inventory.json) · [Current inventory](omics-2023-2026/tool-inventory.json)")
    other = [s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [s for s in sections if s not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native methods](caviar/NATIVE.md) · [Original workflow](caviar/ADAPTER.md) · [Study comparisons](caviar/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P104"],ACTION,NEXT,*other,eta,*history]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        path = Path(scratch)/"roles.json"
        audit_roles(argparse.Namespace(xml_cache=cache,out=path))
        return json.loads(path.read_bytes())


JAR="025046cdd4f5fbce22cf7ebf47b86b459f658457fb9df9a2a8363c8105060fc4"
SCIENCE_EXTRA=["NATIVE-RETENTION.json","STUDY-NATIVE.json","STUDY-PRIVATE-RETENTION.json"]

def qualify():
    names=["BUILD.json","README.md","NATIVE.md","ADAPTER.md","ORIGINAL.md","PAPERS.md","SOURCE-ROLES.json",
           "ADAPTER-LOCUS.json","ADAPTER-HUMAN.json","ADAPTER-DIAGNOSTICS.json","ADAPTER-PREPARE-LD.json","ADAPTER-RETENTION.json",
           "NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIRECT.json","ORIGINAL-READER.json","ORIGINAL-SCIENCE.json",
           "ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","STUDY-TABLES.json","STUDY-REFERENCES.json"]
    names+=SCIENCE_EXTRA
    data,hashes={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name);local=(ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Evidence differs from published science: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):
            data[name]=json.loads(raw)
            if "status" in data[name]:require(data[name]["status"]=="PASS","Unqualified evidence: "+name)
    build=data["BUILD.json"];jar=build["jar_sha256"]
    require(jar==JAR and build["tests_passed"]==len(build["tests"]) and build["tests_passed"]==17 and
            len(build["packaged_entry_sha256"])==17 and build["jar_bytes"]==252578747 and build["implementation_commit"]=="ed23dceb740e6a0668d25d66e1d5838e4d9ac1ad","Packaged build or regression-test evidence differs")
    for name in ["ADAPTER-HUMAN.json","ADAPTER-DIAGNOSTICS.json","ADAPTER-PREPARE-LD.json","ORIGINAL-COMPARISON.json","NATIVE-COMPARISON.json"]:
        require(data[name]["jar_sha256"]==jar,"Different artifact in "+name)
    role=data["SOURCE-ROLES.json"]
    require(role["articles"]==250 and role["catalog_tool_uses"]==2990 and role["direct_applications"]==["P104"] and
            set(role["source_roles"])=={"P104","P181","P183"} and role["source_roles"]["P104"]["method_references"]==["CR63"],"CAVIAR paper roles differ")
    human=data["ADAPTER-HUMAN.json"]["comparisons"]
    require(len(human)==4 and all(r["variants"]==70 and r["selected"]==65 and r["identical_original_files"]==4 for r in human) and
            sum(r["exact_posterior_numbers"] for r in human)==560 and sum(r["variant_selection_flags"] for r in human)==280 and
            data["ADAPTER-LOCUS.json"]["samples"]==445 and data["ADAPTER-LOCUS.json"]["reference"]["full_generation_readback"] and
            data["ADAPTER-RETENTION.json"]["files"]==70 and data["ADAPTER-RETENTION.json"]["full_private_readback"],"LDLR source results or restoration differ")
    diag=data["ADAPTER-DIAGNOSTICS.json"]["cases"];prep=data["ADAPTER-PREPARE-LD.json"]
    require(Counter(r["code"] for r in diag)=={0:1,3:5,2:7} and diag[-1]["existing_bundle_preserved"] and
            prep["samples"]==445 and prep["variants"]==70 and prep["original_signed_pairs"]==2415 and prep["matched_matrix_cells"]==4900 and
            all(prep[k] for k in ["all_effect_alleles_pinned_ALT","exact_original_labelled_bytes","exact_original_numeric_bytes","exact_source_Z_lookup_bytes"]),
            "PLINK/Perl source conversion or command failure controls differ")
    orig=data["ORIGINAL-COMPARISON.json"];source=data["ORIGINAL-SCIENCE.json"]
    require(orig["models"]==20 and orig["reportable"]==18 and orig["original_raw_files_identical"]==70 and orig["diagnostic_raw_files_identical"]==4 and
            orig["numeric_exports_identical"]==2316 and source["original_results"]==23 and source["reportable"]==21 and len(source["known_unreportable"])==2 and
            all(v["numeric"]["equals_expected"] and not v["labelled"]["equals_expected"] for v in data["ORIGINAL-READER.json"]["results"].values()) and
            source["private_measured_archive"]["all_members_read_back"] and set(data["ORIGINAL-RUNTIME.json"]["releases"])=={"1.0","2.0","2.2"},
            "Original two-version outcomes, reader test or historical sensitivity differ")
    tables=data["STUDY-TABLES.json"];q=tables["quantitative"]
    require(q["class"]["reported_cell_rows"]==8 and q["class"]["gene_cell_entries"]==44185 and q["subclass"]["reported_cell_rows"]==24 and
            q["subclass"]["gene_cell_entries"]==80291 and q["class"]["published_median_range"]==[10,22] and q["subclass"]["published_median_range"]==[10,30] and
            tables["published_code_commit"]=="71323f6bb1354888f4998bbd72b515d8253bd5f8" and data["STUDY-REFERENCES.json"]["complete_generation_readback"],
            "P104 supplement or complete study source recovery differs")
    native=data["NATIVE-COMPARISON.json"]; retained=data["NATIVE-RETENTION.json"]
    require(native["tested_fits"]==len(native["results"])==24 and native["configuration_posteriors_checked"]==32738 and
            native["reported_original_matches"]==22 and Counter(r["original_comparison"] for r in native["results"])=={
                "matches_printed_original":22,"original_2.2_incoherent_count_posterior":1,"original_2.0_aborted_singular_inverse":1} and
            retained["members_fully_read_back"]==120,"Native enumerated fits or singular model classification differs")
    clinical=data["STUDY-NATIVE.json"]; retention=data["STUDY-PRIVATE-RETENTION.json"]
    require(clinical["jar_sha256"]==jar and clinical["numeric_posterior_values_checked"]==176 and
            clinical["maximum_absolute_difference_vs_printed_original"]<5e-7 and set(clinical["results"])=={"EGFR","NGEF","RERE","SUPT3H"} and
            all(m["exit"]==3 and m["warning_visible"] and m["posterior_rows"]==0 for m in clinical["results"]["SUPT3H"]["methods"].values()) and
            all(m["exit"]==0 for gene in ("EGFR","NGEF","RERE") for m in clinical["results"][gene]["methods"].values()) and
            retention["public_reference_generations"]==6 and retention["private_scientific_files"]==85 and retention["complete_private_readback"],
            "Independent brain-locus results or private retained inputs differ")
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
    item, = [r for r in tools if r["id"] == "caviar"]
    provider, = [r for r in registry if r["id"] == "caviar"]
    require(item["papers"] == ["P104"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous CAVIAR coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P104"]
    src = record["source_roles"]["P104"]
    primary, = [p for p in src["paragraphs"] if p["section"] == "Methods / Sample selection and preprocessing / Fine-mapping of cis-eQTLs" and p["index"]==43]
    matching = [r for r in paper["tools"] if r["tool_id"]=="caviar"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="caviar"]
    require(paper["xml_sha256"]==src["article_sha256"] and len(matching)==len(reviewed)==1 and
            all(r["evidence_paragraph_sha256"]==primary["sha256"] for r in matching+reviewed), "P104 evidence changed")
    for r in matching+reviewed:
        r.update(use_summary=METHODS["P104"],implementation_scope_note=NOTES["P104"],
                 source_role_qualification=dict(record=SOURCE,role=src["source_role"],reported_version="2.0.0",
                        qualified_releases=["2.0","2.2"],methods_paragraphs=[43],references=src["method_references"]))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 194, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, caviar_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", PREVIOUS_REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "caviar"] == [x for x in old if x[key] != "caviar"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "caviar"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P104"],
                  new_observations=0, quantitatively_checked_papers=["P104"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("CAVIAR and the P104 human brain cis-eQTL fine-mapping", counts, DETAIL + " P104 " + NOTES["P104"], ACTION, GUIDE, NOTICE, PREVIOUS_NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "caviar", notice))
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
