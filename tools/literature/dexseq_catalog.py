"""Admit P201's independently qualified DEXSeq workflows to the fixed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from importlib import import_module
audit_roles = import_module("dexseq.study_roles").main
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import ROOT, META, DATA, SUMS, update_checksums
from popcorn_catalog import encoded as encode
from saw_catalog import raw_git, sha
from paper_role_publication import publish_review_views, require, update_outputs

HANDOVER = "docs/literature/HANDOVER_CURRENT.md"
PREVIOUS_REGISTRY = "docs/literature/eqtl-enrichment/REGISTRY.json"
PREVIOUS_NOTICE = "eqtlenrichment-notice"
PREVIOUS_TOTALS = dict(papers=250,named_labels=579,provider_definitions=620,observations=2990,reviewed_uses=2990,
                       pending_uses=0,scoped_families=349,native=114,upstream=235,missing_labels=209,whole_goal_complete=False)
BASE = "6a8f1c25d258d8c16c53ebcd3cf389e8acd4f2da"
SCIENCE = "400adab23fcb06452388d04f003a1ad703d9bc9f"
DIR = "docs/literature/dexseq/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/DexSeqCli.java"
GUIDE = "literature/dexseq/README.md"
NOTICE = "dexseq-notice"
NATIVE = ["dexseq prepare-counts","dexseq per-gene-qvalue","dexseq usage","dexseq switches"]
UPSTREAM = ["dexseq original"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P201":"Used DEXSeq in the authors’ IST_DEX workflow to test within-gene transcript usage between Korowai, Mentawai and Sumba. The source rounded transcript counts, fitted a sample- and covariate-adjusted feature interaction model, disabled independent filtering, and selected isoforms with adjusted p < 0.05 and absolute dIF > 0.1."}
DETAIL = ("DEXSeq tests differential exon or transcript usage. The Java commands prepare feature counts and within-gene alternatives, calculate exact per-gene q-values, summarize isoform fractions and evaluate published switches. "
          "The original Bioconductor adapter fits the negative-binomial model and supports the P201 transcript workflow, including robust abundance correction when covariates are supplied.")
NOTES = {"P201":"All 509 released transcript–contrast rows were checked. The strict switch criteria pass 506 using printed values, with three on the rounded dIF boundary. All 9,639 listed exon coordinates match Ensembl 110. The raw participant counts require approved EGA access. A separate six-sample GEUVADIS analysis checked 646 measured transcripts in 195 genes against independent original R fits."}
ACTION = ("Use the complete tested feature family and the intended count-based contrast. P201 rounds estimated counts and turns off independent filtering. Undefined isoform fractions and unavailable p-values remain visible. "
          "Inspect robust-regression nonconvergence before interpreting corrected fractions. SKIP3 identifies missing software, a release mismatch or missing inputs. FAIL2 identifies invalid keys, confounded conditions or a failed fit. Read WARNINGS.md and runtime.log and rerun in a new output directory.")
NEXT = ("**Next priority is STAAR (P154).** This GPL-3 R package performs annotation-weighted rare-variant association tests. The authors’ analysis includes R and Snakemake code for five variant masks and correction across 19,388 genes. "
        "Start with their method settings, public comparison tables and a public genotype benchmark. Reanalysis of their UK Biobank participant data requires approved access. MetaSTAAR has its own qualified meta-analysis workflow. "
        "[P154](https://doi.org/10.1038/s41588-024-01919-z) · [Archived analysis](https://doi.org/10.5281/zenodo.12742896) · [STAAR](https://github.com/xihaoli/STAAR)")


def totals():
    old = PREVIOUS_TOTALS
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**349 tool families**","**350 tool families**"),("114 native Java","115 native Java"),
                    ("209 missing labels","208 missing labels"),("eqtl-enrichment/REGISTRY.json","dexseq/REGISTRY.json")]:
        require(intro.count(old)==1, "Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [s for s in sections if s.startswith("**Next priority is DEXSeq")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 209")]
    eta = ("**Estimated time for the remaining 208 named tools.** Between November 23 and December 7, 127 labels in the original missing list gained validated implementations. "
           "That rate would cover a fixed list of 208 in about 3.3 weeks. The two individual weeks resolved 30 and 98 labels, equivalent to 2.1–6.9 weeks before access delays. "
           "After additions, aliases and other catalog changes, the overall missing list fell from 258 to 234 to 208, equivalent to 8.3 weeks if the net pace continues. "
           "Of the 208 outstanding labels, 196 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "
           "[November 23](https://github.com/robbyjo/OmicsMatic/blob/4853aece34ed8eac483059c7f6b26b18a7f2e7a6/docs/literature/omics-2023-2026/tool-inventory.json) · "
           "[November 30](https://github.com/robbyjo/OmicsMatic/blob/0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8/docs/literature/omics-2023-2026/tool-inventory.json) · [Current inventory](omics-2023-2026/tool-inventory.json)")
    other = [s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [s for s in sections if s not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native methods](dexseq/NATIVE.md) · [Original workflow](dexseq/ADAPTER.md) · [Study comparisons](dexseq/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P201"],ACTION,NEXT,*other,eta,*history]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        path = Path(scratch)/"roles.json"
        audit_roles(argparse.Namespace(xml_cache=cache,out=path))
        return json.loads(path.read_bytes())


def qualify():
    names = ["BUILD.json","SOURCE-ROLES.json","NATIVE-COMPARISON.json","NATIVE-RETENTION.json","NATIVE-REFERENCE.json",
             "ADAPTER-DIAGNOSTICS.json","ADAPTER-GEUVADIS.json","ADAPTER-IDENTIFIERS.json","ADAPTER-PRIVATE-RETENTION.json","ADAPTER-REFERENCES.json",
             "ORIGINAL-RUNTIME.json","ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-SCIENCE.json","ORIGINAL-SOURCE-TESTS.json",
             "STUDY-TABLES.json","STUDY-NATIVE.json","STUDY-PRIVATE-RETENTION.json","STUDY-REFERENCES.json",
             "README.md","NATIVE.md","ADAPTER.md","ORIGINAL.md","PAPERS.md"]
    data,hashes={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        local=(ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Evidence differs from frozen source: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):
            data[name]=json.loads(raw)
            if "status" in data[name]:
                require(data[name]["status"]=="PASS","Unqualified evidence: "+name)
    build=data["BUILD.json"]
    jar=build["jar_sha256"]
    require(jar=="58b659504967bfac3615b47b9d4a9c9bfebd1bface8d5576c842e392a06ebfd3" and build["jar_bytes"]==252477981 and
            build["implementation_commit"]=="df97bfe2b0ed72a40286487a84288fdc37f5687d" and
            build["tests_passed"]==len(build["tests"])==105 and
            len(build["packaged_entry_sha256"])>=5,"Build or tests differ")
    role=data["SOURCE-ROLES.json"]
    require(role["articles"]==250 and role["catalog_tool_uses"]==2990 and role["direct_applications"]==["P201"] and
            role["source_roles"]["P201"]["references"]==["bib47"],"Corpus or source role differs")
    native=data["NATIVE-COMPARISON.json"]
    require(native["passed"] and native["jar_sha256"]==jar and native["dexseq"]=="1.58.0" and
            native["human_input"]["matched_versioned_transcripts"]==205870 and
            all(check["passed"] and check["disagreements"]==0 for check in native["checks"].values()),"Native input, q-value or usage comparison differs")
    require(data["NATIVE-REFERENCE.json"]["full_generation_readback"] and data["NATIVE-RETENTION.json"]["full_member_readback"],
            "Native public references or private statistical results not restored")
    diag=data["ADAPTER-DIAGNOSTICS.json"]
    require(diag["jar_sha256"]==jar and Counter(c["actual_exit"] for c in diag["cases"])=={2:9,3:3} and
            all(c["actual_exit"]==c["expected_exit"] for c in diag["cases"]) and diag["cases"][-1]["existing_bundle_unchanged"],
            "Dependency or failure controls differ")
    human=data["ADAPTER-GEUVADIS.json"]
    require(human["jar_sha256"]==jar and human["conditions"]=={"AA":2,"G_carrier":4} and
            set(human["profiles"])=={"standard","p201"} and all(r["transcripts"]==646 and r["genes"]==195 and r["original_finite_p"]==605 and
                len(r["identical_original_result_columns"])==r["original_object_columns"] and len(r["identical_fit_assays"])==4 for r in human["profiles"].values()) and
            sum(r["checked_tsv_numeric_cells"] for r in human["profiles"].values())==16538 and human["profiles"]["p201"]["fraction_values"]==3876 and
            human["profiles"]["p201"]["robust_nonconvergence_warnings"]==81,"Independent human models or warnings differ")
    ids=data["ADAPTER-IDENTIFIERS.json"]
    require(ids["jar_sha256"]==jar and ids["feature_results_byte_identical"] and ids["all_feature_gene_minima_match"] and ids["original_identifier_warning_reported"],
            "DEXSeq fitted gene ID handling differs")
    require(data["ADAPTER-REFERENCES.json"]["full_readback"] and data["ADAPTER-REFERENCES.json"]["bytes"]==869008 and
            data["ADAPTER-PRIVATE-RETENTION.json"]["full_private_readback"],"Human scientific preservation differs")
    runtime=data["ORIGINAL-RUNTIME.json"]
    require(runtime["tested_release"]=="1.58.0" and runtime["current_source_comparator"]=="1.60.0" and
            runtime["full_git_commits"]["1.58.0"]=="847ca9b8fec10d109175501051311f6cca1453d7","Original software or version differs")
    original=data["ORIGINAL-SCIENCE.json"]
    require(len(original["fits"])==8 and set(original["inputs"])=={"airway","pasilla","transcript"} and
            original["retained_scientific_archive"]["all_read_back"],"Original model evidence differs")
    refs=data["ORIGINAL-REFERENCES.json"]
    require(len(refs["files"])==9 and refs["bytes"]==63457757 and all(f["full_generation_readback_verified"] for f in refs["files"]),
            "Original model reference inputs or editions differ")
    controls=data["ORIGINAL-SOURCE-TESTS.json"]
    require(controls["original_constructor_assertions_passed"]==11 and all(x["exact"] for x in controls["source_gene_qvalue_comparisons"]),
            "Original constructor or gene-level q-value source tests differ")
    fits=data["ORIGINAL-COMPARISON.json"]
    require(fits["jar_sha256"]==jar and fits["release"]=="1.58.0" and len(fits["comparisons"])==8 and
            fits["finite_values"]==30989 and fits["undefined"]==5338 and fits["max_absolute_error"]<2.62e-10 and
            all(v["features_in_same_order"] and v["r_object_comparison"]["exact_complete_count_assay"] and
                v["r_object_comparison"]["exact_all_size_factors"] and v["r_object_comparison"]["max_gene_q_difference"]<=8e-14 for v in fits["comparisons"]) and
            sum(v["r_object_comparison"]["qvalues_exact"] for v in fits["comparisons"])==7,
            "Original Pasilla, airway or transcript fits differ")
    study=data["STUDY-NATIVE.json"]
    tables=data["STUDY-TABLES.json"]
    bridged=build["earlier_study_switches_artifact"]
    require(study["jar_sha256"]==jar or (study["jar_sha256"]==bridged["jar_sha256"] and bridged["native_implementation_byte_identical"] and
            set(bridged["changed_packaged_dexseq_entries_since_comparison"])=={"org/jlinalg/cli/DexSeqCli.class","org/jlinalg/cli/DexSeqOriginal.class","org/jlinalg/dexseq/run.R"}),
            "P201 native binary identity differs")
    require(len(study["profiles"])==2 and all(
            p["rows"]["rows"]==509 and p["rows"]["strict_passes"]==506 and p["rows"]["boundary_rows"]==3 and
            all(p[k] for k in ("exact_fractions","exact_published_dIF","exact_q_and_minima","exact_strict_decisions"))
            for p in study["profiles"].values()) and tables["Table_S10"]["coordinates_match_reference"]==9639,
            "Released transcript thresholds or exon annotation differs")
    retention=data["STUDY-PRIVATE-RETENTION.json"]
    require(retention["public_reference_generations"]==3 and retention["public_reference_bytes"]==195017901 and
            retention["private_scientific_files"]==9 and retention["private_scientific_bytes"]==304930 and
            retention["final_replay_exact_TSVs"]==3 and retention["complete_reference_readback"] and retention["complete_private_readback"],
            "P201 storage qualification differs")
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
    item, = [r for r in tools if r["id"] == "dexseq"]
    provider, = [r for r in registry if r["id"] == "dexseq"]
    require(item["papers"] == ["P201"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous DEXSeq coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P201"]
    src = record["source_roles"]["P201"]
    primary, = src["passages"]
    matching = [r for r in paper["tools"] if r["tool_id"]=="dexseq"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"]==src["pmcid"] and r["tool_id"]=="dexseq"]
    require(paper["xml_sha256"]==src["source_sha256"] and primary["index"]==12 and len(matching)==len(reviewed)==1 and
            all(r["evidence_paragraph_sha256"]==primary["sha256"] for r in matching+reviewed),"P201 evidence changed")
    for r in matching+reviewed:
        r.update(use_summary=METHODS["P201"],implementation_scope_note=NOTES["P201"],
                 source_role_qualification=dict(record=SOURCE,role=src["role"],reported_version=None,
                                                qualified_release="1.58.0",methods_paragraphs=[12],references=src["references"]))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 196, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, dexseq_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", PREVIOUS_REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "dexseq"] == [x for x in old if x[key] != "dexseq"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "dexseq"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P201"],
                  new_observations=0, quantitatively_checked_papers=["P201"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("DEXSeq and the P201 differential transcript usage analysis", counts, DETAIL + " P201 " + NOTES["P201"], ACTION, GUIDE, NOTICE, PREVIOUS_NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "dexseq", notice))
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
