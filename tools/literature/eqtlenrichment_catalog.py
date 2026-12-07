"""Admit P153's independently qualified human eQTL benchmarking workflow to the fixed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import allelicseries_catalog as prior
from importlib import import_module
audit_roles = import_module("eqtl-enrichment.study_roles").main
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "4aba19785023703afdef84483ca569309e49aeb7"
SCIENCE = "e579b45ffe5746c5d8767ccd1848181554727d6c"
DIR = "docs/literature/eqtl-enrichment/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/EqtlEnrichmentCli.java"
GUIDE = "literature/eqtl-enrichment/README.md"
NOTICE = "eqtlenrichment-notice"
NATIVE = ["eqtl-enrichment prepare","eqtl-enrichment benchmark","eqtl-enrichment metrics"]
UPSTREAM = ["eqtl-enrichment original"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P153":"Benchmarked previously scored human annotation intervals against fine-mapped eQTL Catalogue v7 variants across matched biosamples. The authors measured relative overlap with a common-variant background and recall of the assigned target gene by distance, score cutoff and tissue match. The text describes a PIP cutoff of 0.5. Released v1.0 includes variants at the cutoff."}
DETAIL = ("eQTLEnrichment benchmarks published human annotation intervals against eQTLs. Native Java prepares interval and gene inputs, calculates enrichment and target-gene recall by distance and score threshold, and reconstructs metrics from deposited count tables. "
          "The original v1.0 workflow runs the authors’ statistical Snakemake, R and bedtools rules with user-supplied matched biosamples and common variants.")
NOTES = {"P153":"The authors’ released fine and coarse tissue comparisons provide 3,757 matched rows. Independent interval processing recovers all 50 checked counts for K562 blood and spleen. A separate chromosome 22 GM12878–LCL reanalysis found 4.69-fold enrichment and correct-gene recall of 14/76 using a public European 1000 Genomes background; the deposited genome-wide enrichment was 7.01."}
ACTION = ("Use a common assembly and coordinate convention, explicit tissue matches and the intended common-SNP background. A missing or zero denominator can produce a missing or infinite metric. Inspect counts and affected tissues before interpretation. "
          "The original uses distinct counting rules for variants and variant–gene pairs. Threshold inclusion and the handling of empty intersections can affect comparisons. "
          "SKIP3 identifies missing files, runtimes or incompatible source. FAIL2 identifies invalid input, failed original rules or incomplete output. Correct the named issue, check runtime.log and choose a fresh output directory.")
NEXT = ("**Next priority is DEXSeq (P201).** The authors’ IST_DEX helper used differential transcript usage to compare Indonesian populations. Their released script and Data S1 switch tables give source-specific analysis and result checks. "
        "Begin with the GPL-licensed Bioconductor package and its public count-model example, then verify accessible transcript-level outputs. The original participant counts require approved access under EGAS00001003671. "
        "[Author analysis](https://gitlab.svi.edu.au/igr-lab/indo_splicing/-/blob/035c9cf8c55bca4aa09152ff713eb2a54125b7df/scripts/analysis_code/ISA/IsoformSwitchingAnalysis.R) · [Bioconductor](https://bioconductor.org/packages/DEXSeq) · [P201](https://doi.org/10.1016/j.ajhg.2024.09.004)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**348 tool families**","**349 tool families**"),("113 native Java","114 native Java"),
                    ("210 missing labels","209 missing labels"),("allelicseries/REGISTRY.json","eqtl-enrichment/REGISTRY.json")]:
        require(intro.count(old)==1, "Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [s for s in sections if s.startswith("**Next priority is eQTLEnrichment")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 210")]
    eta = ("**Estimated time for the remaining 209 named tools.** Between November 23 and December 7, 126 labels in the original missing list gained validated implementations. "
           "That rate would cover a fixed list of 209 in about 3.3 weeks. The two individual weeks resolved 30 and 97 labels, equivalent to 2.2–7.0 weeks before access delays. "
           "After additions, aliases and other catalog changes, the overall missing list fell from 258 to 234 to 209, equivalent to 8.5 weeks if the net pace continues. "
           "Of the 209 outstanding labels, 197 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "
           "[November 23](https://github.com/robbyjo/OmicsMatic/blob/4853aece34ed8eac483059c7f6b26b18a7f2e7a6/docs/literature/omics-2023-2026/tool-inventory.json) · "
           "[November 30](https://github.com/robbyjo/OmicsMatic/blob/0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8/docs/literature/omics-2023-2026/tool-inventory.json) · [Current inventory](omics-2023-2026/tool-inventory.json)")
    other = [s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [s for s in sections if s not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native methods](eqtl-enrichment/NATIVE.md) · [Original workflow](eqtl-enrichment/ADAPTER.md) · [Study comparisons](eqtl-enrichment/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P153"],ACTION,NEXT,*other,eta,*history]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        path = Path(scratch)/"roles.json"
        audit_roles(argparse.Namespace(xml_cache=cache,out=path))
        return json.loads(path.read_bytes())


def qualify():
    names = ["BUILD.json","SOURCE-ROLES.json","NATIVE-COMPARISON.json","ADAPTER-DIAGNOSTICS.json","ADAPTER-LCL.json","ADAPTER-LCL-RETENTION.json","ADAPTER-REFERENCES.json",
             "ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-SCIENCE.json","ORIGINAL-COMPARISON.json",
             "STUDY-FIGURES.json","STUDY-NATIVE.json","STUDY-K562.json","STUDY-PRIVATE-RETENTION.json","STUDY-REFERENCES.json",
             "README.md","NATIVE.md","ADAPTER.md","ORIGINAL.md","PAPERS.md"]
    data,hashes={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        require(raw==(ROOT/DIR/name).read_bytes(),"Evidence differs from frozen source: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):
            data[name]=json.loads(raw)
            if "status" in data[name]:
                require(data[name]["status"]=="PASS","Unqualified evidence: "+name)
    build=data["BUILD.json"]
    jar=build["jar_sha256"]
    require(jar=="ebef4814dbd81faefe8b93649b41e7ac0b5852e70811833ff350e0055c964fee" and
            build["implementation_commit"]=="0e739cae18d05ff98ecff54dcc71309f161e85f4" and build["jar_bytes"]==252428552 and
            build["tests_passed"]==len(build["tests"])==33,"Build or focused tests differ")
    role=data["SOURCE-ROLES.json"]
    require(role["articles"]==250 and role["catalog_tool_uses"]==2990 and role["direct_applications"]==["P153"] and
            set(role["mentions_or_method_citations"])=={"P153"} and role["mentions_or_method_citations"]["P153"]["cited_references"]==["CR88"],
            "Source role or frozen corpus differs")
    src=data["ORIGINAL-RUNTIME.json"]
    require(src["tag"]=="v1.0" and src["upstream_commit"]=="b04a2a1aaf4c5a2a811347289981e217579d239b" and
            src["license"]=="MIT" and src["archive"]["sha256"]=="9e146ce58639018e2b7a4505391c5fcff773c46e3a339c712313f07979bd827e","Original release differs")
    ref=data["ORIGINAL-REFERENCES.json"]
    require(len(ref["files"])==15 and ref["bytes"]==3530283260,"Published reference generations differ")
    sci=data["ORIGINAL-SCIENCE.json"]
    require(sci["numeric_checks"]==512 and sci["nonfinite_checks"]==12 and sci["max_absolute_error"]<2.49e-14 and sci["filtered_eqtl_gene_tissue_rows"]==150,
            "Independent regional benchmark differs")
    orig=data["ORIGINAL-COMPARISON.json"]
    require(orig["jar_sha256"]==jar and orig["upstream_rules"]==56 and len(orig["compared_tables"])==orig["complete_table_content_sha256_matches"]==22 and
            orig["rows"]==574 and orig["finite_values"]==5304 and orig["labels"]==1532 and orig["undefined_or_infinite"]==54,
            "Original B or NK statistical tables differ")
    native=data["NATIVE-COMPARISON.json"]
    require(native["passed"] and native["jar_sha256"]==jar and len(native["methods"])==2 and
            all(len(v)==5 and all(m["passed"] for m in v.values()) and v["thresholds.tsv"]["source"]==v["thresholds.tsv"]["native"] for v in native["methods"].values()),
            "Prepared-interval counts, statistics or thresholds differ")
    lcl=data["ADAPTER-LCL.json"]
    require(lcl["jar_sha256"]==jar and lcl["biosample"]=="GM12878" and lcl["matched_tissue"]=="LCL" and lcl["raw_annotation"]["regional_rows"]==307995 and
            lcl["totals"]==dict(rows=12720,finite=102929,nonfinite_or_missing=6472,labels=32208) and lcl["original_missing_metric_warning"] and
            len(lcl["quantitative_tables"])==10 and all(v["decompressed_bytes_identical"] for v in lcl["quantitative_tables"].values()),"LCL benchmark differs")
    lr=data["ADAPTER-REFERENCES.json"]
    lt=data["ADAPTER-LCL-RETENTION.json"]
    require(lr["bytes"]==722303685 and lr["full_generation_readback"] and lr["generation"] and lt["retained_files"]==34 and lt["full_private_readback"] and
            lt["comparison_sha256"]==hashes["ADAPTER-LCL.json"],"Regional scientific retention differs")
    diag=data["ADAPTER-DIAGNOSTICS.json"]
    require(diag["jar_sha256"]==jar and Counter(s["exit_code"] for s in diag["cases"].values())=={2:5,3:6} and
            all(s["warning_and_stderr_visible"] and not s["scientific_results_published"] for s in diag["cases"].values()) and
            diag["cases"]["invalid-cores"]["prior_output_preserved"],"Missing dependency, input errors or warning controls differ")
    figures=data["STUDY-FIGURES.json"]["overall"]
    require(figures["curve_rows"]==54640 and figures["fixed_rows"]==figures["fixed_rows_at_nearest_admissible_recall"]==1146 and
            figures["pairwise_tests"]==10076,"Released threshold-curve or figure comparison differs")
    k562=data["STUDY-K562.json"]
    metrics=data["STUDY-NATIVE.json"]
    require(metrics["jar_sha256"]==jar and metrics["metrics"]["rows"]==3757 and len(k562["rows"])==10 and
            k562["field_comparisons"]==k562["exact_source_count_matches"]==metrics["K562"]["published_eQTL_count_fields_exact"]==50 and
            metrics["K562"]["pooled_correct_pairs"]==328 and metrics["K562"]["pooled_total_pairs"]==3464,"K562 matched counts or paper statistics differ")
    retained=data["STUDY-PRIVATE-RETENTION.json"]
    require(retained["full_GCS_generation_readback"] and retained["full_private_readback"] and
            retained["versioned_reusable_reference_objects"]==3 and retained["versioned_reusable_reference_bytes"]==13926889 and
            retained["private_scientific_files"]==15 and retained["private_scientific_bytes"]==1973060 and
            retained["final_study_TSVs_byte_identical_to_retained_results"]==6 and retained["final_JAR_validated"] and
            data["STUDY-REFERENCES.json"]["full_generation_SHA256_readback"],"Study input/output retention differs")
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
    item, = [r for r in tools if r["id"] == "eqtlenrichment"]
    provider, = [r for r in registry if r["id"] == "eqtlenrichment"]
    require(item["papers"] == ["P153"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous eQTLEnrichment coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P153"]
    src = record["mentions_or_method_citations"]["P153"]
    primary, = [r for r in src["paragraphs"] if r["index"] == 61]
    matching = [r for r in paper["tools"] if r["tool_id"] == "eqtlenrichment"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "eqtlenrichment"]
    require(paper["xml_sha256"] == src["source_sha256"] and paper["pmcid"] == src["pmcid"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["sha256"] for r in matching + reviewed), "P153 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P153"], implementation_scope_note=NOTES["P153"],
                 source_role_qualification=dict(record=SOURCE, role=src["category"], reported_version="integrated branch", qualified_release="v1.0",
                                                methods_paragraphs=[61], archive_doi="10.5281/zenodo.18320671"))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 197, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, eqtlenrichment_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "eqtlenrichment"] == [x for x in old if x[key] != "eqtlenrichment"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "eqtlenrichment"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P153"],
                  new_observations=0, quantitatively_checked_papers=["P153"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("eQTLEnrichment and the P153 human eQTL benchmark", counts, DETAIL + " P153 " + NOTES["P153"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "eqtlenrichment", notice))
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
