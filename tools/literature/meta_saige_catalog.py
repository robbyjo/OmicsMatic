"""Record the P106 Meta-SAIGE results and commands in the existing 250-paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path

import megahit_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from meta_saige_source_roles import audit
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "df62d6fe3b9035dd7736ed0f82401d3bfeab736d"
SCIENCE = "884d2eab379f11daf6bcc8c611b23d8018bef736"
DIR = "docs/literature/meta-saige/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/MetaSaigeCli.java"
GUIDE = "literature/meta-saige/README.md"
NOTICE = "meta-saige-notice"
NATIVE = ["meta-saige combine-masks", "meta-saige scan-results"]
UPSTREAM = ["meta-saige run"]
COMMANDS = NATIVE + UPSTREAM
EVIDENCE = ["BUILD.json", "SOURCE-ROLES.json", "NATIVE-COMPARISON.json", "ORIGINAL-COMPARISON.json",
            "ORIGINAL-HISTORY.json", "ORIGINAL-RUNTIME.json", "ORIGINAL-REFERENCES.json", "ADAPTER-DIAGNOSTICS.json",
            "STUDY-COMPARISON.json", "STUDY-REFERENCES.json", "STUDY-DIAGNOSTICS.json", "STUDY-PACKAGED.json"]
METHODS = {"P106": "Developed Meta-SAIGE to combine cohort variant scores and gene LD matrices, compared it with individual-level SAIGE-GENE+, and studied 83 binary traits in UK Biobank and All of Us. Also evaluated ancestry-specific ultrarare collapsing for type 2 diabetes and colorectal cancer."}
DETAIL = ("Meta-SAIGE tests gene-level rare-variant associations across cohorts. Native Java scans reported combined probabilities and reproduces the publication function for combining supplied mask probabilities. "
          "The original R adapter runs the publication workflow from cohort-level GWAS, marker info and sparse LD files.")
NOTES = {"P106": "The 83 public phenotype files contain 1,500,955 gene–phenotype tests. At the exome-wide threshold the reported combined rows identify 228 associations, 211 shared with the 237 in Supplementary Table 4. Recombining the deposited mask values gives 254 associations, 235 shared. P127 cites a related per-variant SPA strategy for REMETA."}
ACTION = ("Use scan-results for the deposited Cauchy rows. Meta-SAIGE can adjust the displayed mask probabilities after computing its combined test. "
          "The 435,750 out-of-range mask values prevent fresh combinations for 313,815 gene–phenotype tests. For a new analysis restore per-cohort variant summaries, marker tables, LD matrices and the authors’ SKAT fork. "
          "SKIP3 identifies missing input or software. FAIL2 identifies invalid input, failed execution or a run without a reportable mask.")
NEXT = ("**Next priority is BridgePRS (P076).** This cross-ancestry polygenic score methods paper provides a direct comparison target. Its authors released MIT-licensed software, examples and model weights. "
        "[Method](https://doi.org/10.1038/s41588-023-01583-9) · [Software and examples](https://github.com/clivehoggart/BridgePRS) · [Model weights](https://github.com/clivehoggart/BridgePRS_data)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1, missing_labels=old["missing_labels"] - 1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old, new in [("**340 tool families**", "**341 tool families**"), ("105 native Java", "106 native Java"),
                     ("218 missing labels", "217 missing labels"), ("megahit/REGISTRY.json", "meta-saige/REGISTRY.json")]:
        require(intro.count(old) == 1, "Previous handover count differs")
        intro = intro.replace(old, new)
    prior_next, = (s for s in sections if s.startswith("**Next priority is Meta-SAIGE."))
    old_eta, = (s for s in sections if s.startswith("**Estimated time for the remaining 218"))
    eta = old_eta.replace("218", "217").replace("206 occur", "205 occur").replace("2.5–7.3 weeks", "2.5–7.2 weeks")
    other = [s for s in sections if s.startswith(("**Other candidates.", "**Higher-use vendor tools."))]
    historical = [s for s in sections if s not in [prior_next, old_eta, *other]]
    detail = DETAIL + " Across chromosome 7, direct and packaged runs agreed on all 4,369 type 2 diabetes and 8,733 LDL row identities and counts. Five probability fields differed by at most 1.0 × 10⁻¹⁵. Five diabetes genes and eight LDL genes produced no mask tests." + " [Commands](meta-saige/README.md) · [Original runs](meta-saige/ORIGINAL.md) · [Public study](meta-saige/PAPERS.md)"
    return "\n\n".join([title, intro, detail, NOTES["P106"], ACTION, NEXT, *other, eta, *historical]).encode()


def qualify():
    data, hashes = {}, {}
    for name in EVIDENCE:
        content = raw_git(SCIENCE, DIR + name)
        data[name] = json.loads(content)
        require(data[name] == json.loads((ROOT / DIR / name).read_bytes()), "Published evidence differs: " + name)
        hashes[name] = sha(content)
    build = data["BUILD.json"]
    require(build["status"] == "PASS" and build["focused_tests"] == len(build["tests"]) == 14 and
            set(build["help_operations"]) == {s.split()[1] for s in COMMANDS}, "Packaged commands or tests differ")
    for path, digest in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"], path)) == digest, "Implementation changed: " + path)
    native = data["NATIVE-COMPARISON.json"]
    require(native["cross_platform_cli_output_identical"] and all(native[p]["jar_sha256"] == build["jar_sha256"] and
            native[p]["panels"] == 612 for p in ("windows", "linux")), "Native Cauchy comparison differs")
    diag = data["ADAPTER-DIAGNOSTICS.json"]
    require(diag["status"] == "PASS" and diag["jar_sha256"] == build["jar_sha256"] and len(diag["cases"]) == 12 and
            diag["cases"]["ancestry-no-mask"]["exit_code"] == 2 and diag["cases"]["standard-skat"]["exit_code"] == 3 and
            diag["cases"]["continuous-npc1l1"]["rows"] == 10 and diag["cases"]["binary-gck"]["rows"] == 5, "Adapter checks differ")
    runtime = data["ORIGINAL-RUNTIME.json"]
    require(runtime["source_commit"] == "83700615c97d1b0eb2603378af64b9a37c2e2465" and
            runtime["skat_commit"] == "0af21aa712d2edab6e210c832f56a60b6aff3877", "Original source pin differs")
    study = data["STUDY-COMPARISON.json"]
    d = study["public_deposit"]
    require(study["status"] == "PASS" and study["pheno_files"] == 83 and d["file_rows"] == 14835572 and
            d["gene_tests"] == 1500955 and d["invalid_component_rows"] == 435750 and d["source_cct_rejected_genes"] == 313815 and
            study["publication"]["supplementary_table4_rows"] == 237 and d["deposited_exome"] == 228 and d["recombined_exome"] == 254 and
            study["deposited_vs_supplement"]["shared_at_exome"] == 211 and study["recombined_vs_supplement"]["shared_at_exome"] == 235,
            "Study deposit and supplemental comparison differs")
    require(data["SOURCE-ROLES.json"]["articles_checked"] == 250 and data["ORIGINAL-HISTORY.json"]["same_keys"] and
            data["ORIGINAL-HISTORY.json"]["archived_rows"] == 13, "Source audit or historical verification differs")
    final_science_gate(data, build["jar_sha256"])
    return dict(evidence_commit=SCIENCE, evidence_sha256=hashes, jar_sha256=build["jar_sha256"], jar_bytes=build["jar_bytes"],
                source_commit=build["tested_implementation_commit"], public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def compare_original_runs(original, jar_sha256):
    runs = original["comparisons"]
    require(original["source_release"] == "v1.0" and original["packaged_jar_sha256"] == jar_sha256 and
            set(runs) == {"t2d-all", "ldl-all", "t2d-gck", "ldl-npc1l1", "t2d-gck-ancestry", "t2d-gck-mac5", "t2d-gck-mac15"},
            "Direct and packaged original cases differ")
    for name, r in runs.items():
        p = r["packaged"]
        differences = {"t2d-all": 1, "ldl-all": 4}.get(name, 0)
        require(r["original_exit"] == 0 and p["ordered_keys_equal"] and p["count_fields_equal"] and p["source_rows_unchanged"] and
                p["byte_identical_to_direct"] == (not differences) and len(p["differing_fields"]) == differences and
                all(x["column"] == "Pval" and abs(float(x["direct"]) - float(x["packaged"])) <= 1e-15 for x in p["differing_fields"]) and
                p["numerical_relative_tolerance"] <= 1e-10 and p["reportable_rows"] == p["admitted_mask_rows"] + p["admitted_combined_rows"] and
                p["admitted_mask_rows"] == r["reportable_mask_rows"], "Reported or raw original test differs")
    for name, cohorts, genes, rows, admitted in [("t2d-all", 2, 879, 4369, 4361), ("ldl-all", 3, 882, 8733, 8721)]:
        r = runs[name]
        require(r["cohorts"] == cohorts and r["direct_genes"] == genes and r["packaged"]["exit_code"] == 0 and
                r["direct_rows"] == rows and r["packaged"]["reportable_rows"] == admitted, "Chromosome 7 result differs")
    ancestry = runs["t2d-gck-ancestry"]
    require(ancestry["packaged"]["exit_code"] == 2 and ancestry["no_mask_Cauchy"] == {"GCK": "0.5"} and
            not ancestry["packaged"]["reportable_rows"], "Empty original ancestry result differs")


def final_science_gate(data, jar_sha256):
    packed = data["STUDY-PACKAGED.json"]
    counts = packed["classification_and_numerical_counts"]
    require(packed["status"] == "PASS" and packed["jar_sha256"] == jar_sha256 and packed["public_phenotypes"] == 83 and
            counts["original_numeric"] == counts["java_r_close"] == 1187140 and counts["same_rejected_groups"] == 313815 and
            counts["reported_gene_values_exact"] == 1500955 and packed["maximum_relative_error"] < 1.2e-14,
            "Packaged study results differ from the original R comparisons")
    diagnostic = data["STUDY-DIAGNOSTICS.json"]
    require(diagnostic["status"] == "PASS" and diagnostic["identical_files"] and
            diagnostic["original_field_counts"]["above_one"] == 435750, "Invalid mask diagnostics differ")
    study_refs = data["STUDY-REFERENCES.json"]
    refs = list(data["ORIGINAL-REFERENCES.json"]["files"].values())
    require(study_refs["objects_count"] == len(study_refs["objects"]) == 89 and
            sum(r["bytes"] for r in study_refs["objects"]) == study_refs["bytes"] == 668633901 and len(refs) == 2 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in [*refs, *study_refs["objects"]]),
            "Public references lack complete generation readback")
    compare_original_runs(data["ORIGINAL-COMPARISON.json"], jar_sha256)


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "metasaige"]
    provider, = [r for r in registry if r["id"] == "metasaige"]
    require(item["papers"] == ["P106"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous Meta-SAIGE coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P106"]
    src = record["applied"]["P106"]
    primary, = [r for r in src["evidence"] if r["paragraph_index"] == 39]
    matching = [r for r in paper["tools"] if r["tool_id"] == "metasaige"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "metasaige"]
    require(paper["xml_sha256"] == src["xml_sha256"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["paragraph_sha256"] for r in matching + reviewed), "P106 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P106"], implementation_scope_note=NOTES["P106"],
                 source_role_qualification=dict(record=SOURCE, role=src["role"], reported_version=src["reported_version"]))
    status = "native-subset-validated"
    stale = item["implementation_scope"]
    if stale not in item.get("superseded_coverage_notes", []):
        item.setdefault("superseded_coverage_notes", []).append(stale)
    legacy_keys = ("internal_data_audit_candidate", "internal_data_audit_candidate_sha256", "data_foundation_validation")
    item["prior_saige_family_evidence"] = {key: item.pop(key) for key in legacy_keys}
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True,
                project_adapter_available=True, canonical_adapter_available=True, global_CLI_dispatch_available=True, current_qualification=SCOPE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 205, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, meta_saige_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "metasaige"] == [x for x in old if x[key] != "metasaige"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "metasaige"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P106"],
                 citation_only_papers=["P127"], new_observations=0, quantitatively_checked_papers=["P106"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("Meta-SAIGE rare-variant meta-analysis", counts, DETAIL + " P106 " + NOTES["P106"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "Meta-SAIGE", notice))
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
