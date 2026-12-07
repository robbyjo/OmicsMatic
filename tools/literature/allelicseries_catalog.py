"""Admit P204's independently qualified COAST and COAST-SS tests to the fixed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import ashr_catalog as prior
from allelicseries.study_roles import main as audit_roles
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "eaa4e0e2518d2042c75cf3b6fa32a00c70e2b05e"
SCIENCE = "cb2d72070d29cdcf92568798688412211fe6f933"
DIR = "docs/literature/allelicseries/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/AllelicSeriesCli.java"
GUIDE = "literature/allelicseries/README.md"
NOTICE = "allelicseries-notice"
NATIVE = ["allelic-series summary"]
UPSTREAM = ["allelic-series original-summary","allelic-series original-genotype","allelic-series original-sumstats"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P204":"Tested for an allelic series across benign missense, damaging missense and truncating variants in genes associated with four lipid traits. COAST-SS combined class-specific burden, weighted burden and allelic SKAT tests using summary effects, standard errors, allele frequencies and LD. The authors used UK Biobank LD for the UK Biobank/MVP meta-analysis and the TOPMed follow-up and treated unavailable LD as independence."}
DETAIL = ("AllelicSeries tests whether the effects of rare coding variants within a gene vary across functional classes. Java runs the COAST-SS burden, allelic SKAT and omnibus summary tests. "
          "The original R adapters run COAST-SS and individual-level COAST and produce marginal statistics and LD from individual data. The qualified CRAN releases are 0.1.1.2 and 0.1.1.5.")
NOTES = {"P204":"Figure 5 reports 108 associations across 64 genes and four lipid traits. The public MVP-only reanalysis had at least three eligible variants for 68 of these pairs, and 33 passed the paper's per-trait threshold. It used ancestry-specific MVP summary statistics, public coding annotations and identity LD. The original combined UK Biobank/MVP analysis used UK Biobank LD. P204 reports version 1.1.2. Its exact correspondence to the archived 0.1.1.2 release remains unresolved."}
ACTION = ("Align allele orientation, variant IDs, sample IDs and annotation definitions before fitting. Missing LD invokes an identity matrix, and a missing variant class can produce a zero coefficient and SE. "
          "Check the component results when the omnibus remains reportable after an allelic SKAT failure. For the independent GEUVADIS analysis, 445 participants supplied LDLR expression and nine retained missense variants. Both release-specific COAST and COAST-SS omnibus P values were 1. "
          "SKIP3 identifies a missing input or R dependency or an unavailable original option. FAIL2 identifies invalid data or an unreportable model. Verify allele counts, phenotype coding and the named issue in WARNINGS.md before rerunning in a fresh output directory.")
NEXT = ("**Next priority is eQTLEnrichment (P153).** The authors provide the MIT-licensed workflow they used to benchmark published enhancer–gene annotations against fine-mapped human eQTLs. "
        "It measures overlap enrichment and target-gene recall using eQTL Catalogue release 7 and common 1000 Genomes variants. The study compared 19 biosamples with predictions in 32 matching cell types. "
        "Start with one documented biosample match and its published thresholds. "
        "[Study workflow](https://github.com/EngreitzLab/eQTLEnrichment/tree/integrated) · [Archived analysis](https://doi.org/10.5281/zenodo.18320671) · [P153](https://doi.org/10.1038/s41588-026-02695-8)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**347 tool families**","**348 tool families**"),("112 native Java","113 native Java"),
                    ("211 missing labels","210 missing labels"),("ashr/REGISTRY.json","allelicseries/REGISTRY.json")]:
        require(intro.count(old)==1, "Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [s for s in sections if s.startswith("**Next priority is AllelicSeries")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 211")]
    eta = ("**Estimated time for the remaining 210 named tools.** Between November 23 and December 7, 126 labels in the original missing list gained validated implementations. "
           "That rate would cover a fixed list of 210 in about 3.3 weeks. The two individual weeks resolved 30 and 97 labels, equivalent to 2.2–7.0 weeks before access delays. "
           "After additions, aliases and other catalog changes, the overall missing list fell from 258 to 234 to 210, equivalent to 8.8 weeks if the net pace continues. "
           "Of the 210 outstanding labels, 198 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "
           "[November 23](https://github.com/robbyjo/OmicsMatic/blob/4853aece34ed8eac483059c7f6b26b18a7f2e7a6/docs/literature/omics-2023-2026/tool-inventory.json) · "
           "[November 30](https://github.com/robbyjo/OmicsMatic/blob/0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8/docs/literature/omics-2023-2026/tool-inventory.json) · [Current inventory](omics-2023-2026/tool-inventory.json)")
    other = [s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [s for s in sections if s not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native methods](allelicseries/NATIVE.md) · [Original workflow](allelicseries/ADAPTER.md) · [Study comparisons](allelicseries/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P204"],ACTION,NEXT,*other,eta,*history]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        path = Path(scratch)/"roles.json"
        audit_roles(argparse.Namespace(xml_cache=cache,out=path))
        return json.loads(path.read_bytes())


def qualify():
    names = ["BUILD.json","SOURCE-ROLES.json","ADAPTER-HUMAN.json","ADAPTER-HUMAN-RETENTION.json","ADAPTER-DIAGNOSTICS.json","ADAPTER-REFERENCES.json",
             "ORIGINAL-RUNTIME.json","ORIGINAL-SOURCE-TESTS.json","ORIGINAL-ORACLES.json","ORIGINAL-REFERENCES.json","ORIGINAL-COMPARISON.json",
             "NATIVE-COMPARISON.json","STUDY-FIGURES.json"]
    study_names = ["STUDY-MVP-VALIDATION.json","STUDY-MVP-SOURCES.json","STUDY-PRIVATE-RETENTION.json"]
    tables = ["STUDY-FIGURE5.tsv","README.md","NATIVE.md","ADAPTER.md","ORIGINAL.md","PAPERS.md"]
    hashes, data = {}, {}
    for name in names + study_names + tables:
        raw = raw_git(SCIENCE,DIR+name)
        require(raw == (ROOT/DIR/name).read_bytes(),"Evidence differs from published science: "+name)
        hashes[name] = sha(raw)
        if name.endswith(".json"):
            data[name] = json.loads(raw)
            if "status" in data[name]:
                require(data[name]["status"]=="PASS","Evidence did not pass: "+name)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(build["implementation_commit"]=="6d17003176996b0d5505809646130d8411e4edb1" and jar=="c32b255cba1dafb3f27bf6c70a7d90420ca1ee2db99949c062400ccf0f58f01f" and
            build["jar_bytes"]==252361606 and build["tests_passed"]==len(build["tests"])==18,"Packaged artifact or tests differ")
    roles = data["SOURCE-ROLES.json"]
    details = roles["mentions_or_method_citations"]
    require(roles["articles"]==250 and roles["catalog_tool_uses"]==2990 and roles["direct_applications"]==["P204"] and
            set(details)=={"P002","P045","P180","P204","P229"} and len(details["P204"]["paragraphs"])==29 and
            details["P204"]["cited_references"]==["bib6"] and all(details[k]["category"]=="unrelated" for k in details if k!="P204"),"Fixed corpus scan differs")
    versions = ["0.1.1.2","0.1.1.5"]
    oss = data["ORIGINAL-SOURCE-TESTS.json"]["suites"]
    require([x["version"] for x in oss]==versions and [x["cases"] for x in oss]==[35,42] and
            [x["totals"]["passed"] for x in oss]==[135,152] and all(x["totals"]["nb"]==x["totals"]["passed"] for x in oss),"Original test suites differ")
    oracles = data["ORIGINAL-ORACLES.json"]["benchmarks"]
    require([x["release"] for x in oracles]==versions and all(x["numeric_vignette_cells"]==90 for x in oracles),"Original printed results differ")
    original = data["ORIGINAL-COMPARISON.json"]
    require(original["jar_sha256"]==jar and original["failed"]==0 and original["calls"]==48 and original["tables"]==100 and
            original["numeric_values"]==690740 and original["labels"]==4568 and original["max_absolute_error"]<2.17e-19,"Original numerical comparison differs")
    refs = data["ORIGINAL-REFERENCES.json"]
    require(len(refs["files"])==20 and refs["bytes"]==15580107 and len(refs["version_source_comparisons"])==2 and
            [r["version"] for r in data["ORIGINAL-RUNTIME.json"]["runtimes"]]==versions,"Original release and reference receipts differ")
    native = data["NATIVE-COMPARISON.json"]
    require(native["jar_sha256"]==jar and len(native["profiles"])==36 and native["unique_native_analyses"]==31 and not native["disagreements"],"Native source comparisons differ")
    humans = data["ADAPTER-HUMAN.json"]
    require(humans["jar_sha256"]==jar and humans["participants"]==445 and humans["observed_rare_snps_annotated"]==441 and
            humans["variant_categories"]=={"1":5,"2":4} and sorted(humans["fits"])==versions and len(humans["populations"])==5,"Human benchmark input differs")
    for profile in humans["fits"].values():
        require(sum(x["finite_numeric_fields"] for x in profile["original_tables"].values())==174 and
                all(x["max_absolute_difference"]==0 for x in profile["original_tables"].values()) and
                sum(x["finite_numeric_fields"] for x in profile["native_summary"].values())==12 and
                max(x["max_absolute_difference"] for x in profile["native_summary"].values())<3.56e-15 and
                profile["genotype_pvalues"]["omni"]==profile["summary_pvalues"]["omni"]==1,"GEUVADIS results differ")
    human_refs = data["ADAPTER-REFERENCES.json"]
    require(len(human_refs["files"])==5 and human_refs["total_bytes"]==92641034 and all(x["full_generation_readback"] and x["generation"] for x in human_refs["files"]),"Reference restoration differs")
    retention = data["ADAPTER-HUMAN-RETENTION.json"]
    require(retention["full_private_readback"] and retention["retained_files"]==48 and retention["comparison_sha256"]==hashes["ADAPTER-HUMAN.json"],"Private scientific archive differs")
    diagnostics = data["ADAPTER-DIAGNOSTICS.json"]
    require(diagnostics["jar_sha256"]==jar and Counter(s["exit_code"] for s in diagnostics["cases"].values())=={0:2,2:5,3:6} and
            all(s["stderr_and_warning_visible"] for s in diagnostics["cases"].values()) and diagnostics["cases"]["original-omni"]["existing_output_preserved"],"Diagnostic boundaries differ")
    fig = data["STUDY-FIGURES.json"]
    require(fig["association_values"]==108 and fig["unique_genes"]==64 and fig["tested_genes"]==17503 and
            [x["figure5_associations"] for x in fig["traits"].values()]==[21,41,22,24],"Figure 5 numbers differ")
    stored = data["STUDY-PRIVATE-RETENTION.json"]
    require(stored["reusable_public_reference_objects"]==9 and stored["private_scientific_files"]==715 and
            stored["full_GCS_generation_readback"] and stored["full_private_readback"] and stored["complete_original_files_protected_in_place"]==4 and
            stored["complete_original_bytes_protected_in_place"]==1933827983 and stored["complete_original_SHA256_readback"],"MVP retention or public reference verification differs")
    sources = data["STUDY-MVP-SOURCES.json"]
    require(sources["public_verma_release_accession"]=="phs002453" and len(sources["sources"])==4 and
            sources["regional_input_verification"].startswith("PASS"),"Public MVP source cohort or aggregation differs")
    mvp = data["STUDY-MVP-VALIDATION.json"]
    require(mvp["jar_sha256"]==jar and mvp["reported_UKB_MVP_pairs"]==108 and mvp["pairs_testable_on_public_MVP_only"]==68 and
            mvp["packaged_executions"]==136 and mvp["independent_direct_R_executions"]==68 and mvp["MVP_only_significant_at_paper_threshold"]==33 and
            mvp["component_threshold_decision_disagreements"]==0 and mvp["packaged_original_vs_native"]["pval"]["comparisons"]==272 and
            mvp["packaged_original_vs_native"]["pval"]["max_absolute_error"]<2.76e-13,"MVP-only lipid reanalysis differs")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                source_commit=build["implementation_commit"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "allelicseries"]
    provider, = [r for r in registry if r["id"] == "allelicseries"]
    require(item["papers"] == ["P204"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous AllelicSeries coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P204"]
    src = record["mentions_or_method_citations"]["P204"]
    primary, = [r for r in src["paragraphs"] if r["index"] == 36]
    matching = [r for r in paper["tools"] if r["tool_id"] == "allelicseries"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "allelicseries"]
    require(paper["xml_sha256"] == src["source_sha256"] and paper["pmcid"] == src["pmcid"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["sha256"] for r in matching + reviewed), "P204 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P204"], implementation_scope_note=NOTES["P204"],
                 source_role_qualification=dict(record=SOURCE, role=src["category"], qualified_releases=["0.1.1.2","0.1.1.5"], reported_version="1.1.2", paper_build_equivalence_proven=False,
                                                methods_paragraphs=[36]))
    status = "native-subset-validated"
    stale = item["implementation_scope"]
    if stale not in item.get("superseded_coverage_notes", []):
        item.setdefault("superseded_coverage_notes", []).append(stale)
    if stale not in provider.setdefault("superseded_coverage_notes", []):
        provider["superseded_coverage_notes"].append(stale)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True,
                project_adapter_available=True, canonical_adapter_available=True, global_CLI_dispatch_available=True, root_dispatch_available=True,
                available_candidate_versions=["0.1.1.2","0.1.1.5"], qualified_source_releases=["0.1.1.2","0.1.1.5"],
                historical_development_validation=item["workflow_validation"], workflow_validation=SCOPE,
                historical_source_role_coverage=item["source_role_coverage"], source_role_coverage=SOURCE,
                uncovered_roles=["Exact paper-reported 1.1.2 artifact and analysis settings",
                                "UK Biobank/MVP/TOPMed author-specific joint individual inputs, annotations and LD",
                                "Binary or discrete calibration and ancestry-specific model validation",
                                "Published genome-wide runtime and all original study gene tests"], current_qualification=SCOPE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 198, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, allelicseries_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "allelicseries"] == [x for x in old if x[key] != "allelicseries"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "allelicseries"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P204"],
                 paper_build_equivalence_proven=False, new_observations=0, quantitatively_checked_papers=["P204"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("AllelicSeries COAST-SS and P204 lipid associations", counts, DETAIL + " P204 " + NOTES["P204"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "allelicseries", notice))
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
