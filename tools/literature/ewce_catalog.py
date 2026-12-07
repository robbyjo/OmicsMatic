"""Publish EWCE's P035 human brain enrichment methods in the fixed literature catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path

import magma_celltyping_catalog as prior
from ewce_source_roles import audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "8f0b0eaf7588c577054fc350e2f2582107b0a601"
SCIENCE = "b4361e40d7339807d8ac9b5fa014fd8c91c53ce6"
DIR = "docs/literature/ewce/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/EwceCli.java"
GUIDE = "literature/ewce/README.md"
NOTICE = "ewce-notice"
NATIVE = ["ewce enrich", "ewce adjust-study"]
UPSTREAM = ["ewce run"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P035": "Used EWCE 1.16.0 to test whether psychiatric factor target genes showed increased specificity for adult and fetal brain cell types. Sampled 100,000 equal-sized gene lists, adjusted across cell types and gene lists within brain region and dataset, and averaged EWCE and MAGMA FDR-adjusted probabilities."}
DETAIL = ("EWCE compares the summed cell-type specificity of a target gene list with the same sum in size-matched random lists. Native Java tests a prepared specificity matrix and applies BH across factors and cell types in each stage, dataset and region. "
          "The original R adapter performs species mapping, length/GC-matched or cell-type-conditional sampling and returns its complete bootstrap object.")
NOTES = {"P035": "Of 210 printed EWCE comparisons, 18 had FDR below 0.05. A reanalysis of ten adult Siletti cell groups used 100,000 draws per list. With the historical default background, the p-factor in oligodendrocyte precursors (FDR 0.00120) was the only one of two published associations to cross 0.05 again. Internalizing in Bergmann glia had FDR 0.44635. With all expressed genes as background, neither published association crossed 0.05 and five other associations did. The exact original references, gene background and FDR families remain unavailable."}
ACTION = ("Supply the CTD species, annotation level, target genes and intended background. Inspect the effective hit count and the number of resamples before interpreting empirical zeros. In P035 the FDR family spans multiple target lists. "
          "SKIP3 identifies missing files, software or required reference resources. Restore the named dependency. FAIL2 identifies invalid inputs or an unsuccessful enrichment. Inspect WARNINGS.md and runtime.log, then choose a new output directory.")
NEXT = ("**Next priority is MiXeR 1.3 (P035).** The authors estimated univariate polygenicity and selected eight disorders for bivariate analysis of shared causal variation. Compare the original release examples with the study’s published estimates, including the stated power and AIC criteria. "
        "P131’s GSA-MiXeR gene-set analysis remains a separate catalog entry. [Study and supplementary results](https://www.nature.com/articles/s41586-025-09820-3) · [MiXeR 1.3.0 reference, source and examples](https://github.com/comorment/mixer/tree/v1.3.0)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1, missing_labels=old["missing_labels"] - 1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old, new in [("**343 tool families**", "**344 tool families**"), ("108 native Java", "109 native Java"),
                     ("215 missing labels", "214 missing labels"), ("magma-celltyping/REGISTRY.json", "ewce/REGISTRY.json")]:
        require(intro.count(old) == 1, "Previous handover count differs")
        intro = intro.replace(old, new)
    prior_next, = (s for s in sections if s.startswith("**Next priority is EWCE"))
    old_eta, = (s for s in sections if s.startswith("**Estimated time for the remaining 215"))
    eta = old_eta.replace("215", "214").replace("203 occur", "202 occur").replace("2.4–7.2 weeks", "2.4–7.1 weeks")
    other = [s for s in sections if s.startswith(("**Other candidates.", "**Higher-use vendor tools."))]
    historical = [s for s in sections if s not in [prior_next, old_eta, *other]]
    detail = DETAIL + " Seven original-versus-packaged reference cases agreed on all 89 cell-type results and 78,200 bootstrap values. In eleven study runs, native Java and R agreed on all empirical probabilities and every bootstrap sum to within 7.2 × 10⁻¹⁵. [Native methods](ewce/NATIVE.md) · [Original workflow](ewce/ADAPTER.md) · [Study comparison](ewce/PAPERS.md)"
    return "\n\n".join([title, intro, detail, NOTES["P035"], ACTION, NEXT, *other, eta, *historical]).encode()


def qualify():
    names = ["BUILD.json", "SOURCE-ROLES.json", "ADAPTER-DIAGNOSTICS.json", "ORIGINAL-RUNTIME.json", "ORIGINAL-REFERENCES.json",
             "ORIGINAL-COMPARISON.json", "ORIGINAL-NATIVE.json", "STUDY-INPUTS.json", "STUDY-REFERENCES.json", "STUDY-COMPARISON.json", "STUDY-RETENTION.json"]
    data, hashes = {}, {}
    for name in names:
        raw = raw_git(SCIENCE, DIR + name)
        require(raw == (ROOT / DIR / name).read_bytes().replace(b"\r\n", b"\n"), "Published evidence differs: " + name)
        data[name], hashes[name] = json.loads(raw), sha(raw)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(build["status"] == "PASS" and build["passed"] == sum(map(len, build["tests"].values())) == 19 and build["packaged_help_exit"] == 0
            and "org/jlinalg/cli/EwceCli.class" in build["package_entry_sha256"], "Packaged build qualification differs")
    for path, digest in build["source_git_blob_sha256"].items():
        require(sha(raw_git(build["tested_implementation_commit"], path)) == digest, "Tested implementation changed: " + path)
    diag = data["ADAPTER-DIAGNOSTICS.json"]
    optional = diag["cases"]["unadjusted-unsorted"]
    require(diag["status"] == "PASS" and diag["jar_sha256"] == jar and diag["package_version"] == "1.16.0" and
            Counter(x["exit_code"] for x in diag["cases"].values()) == {0:1, 2:10, 3:5} and
            optional["original_table_byte_identical"] and set(optional["original_fields_identical"]) == {"results","hit.cells","gene_data","bootstrap_data"}
            and optional["replicates"] == 25 and len(optional["cell_types"]) == 6, "Packaged diagnostics differ")
    native = data["ORIGINAL-NATIVE.json"]
    require(native["status"] == "PASS" and native["jar_sha256"] == jar and set(native["runs"]) == {"seeded","replay"} and
            all(r["status"] == "PASS" and r["statistics"]["fields_compared"] == 30 and r["bootstrap_sums"]["fields_compared"] == 600 and
                all(max(r[k]["max_absolute_difference_by_field"].values()) <= 1e-12 for k in ("statistics","bootstrap_sums"))
                for r in native["runs"].values()), "Native seeded enrichment or explicit draw replay differs")
    runtime = data["ORIGINAL-RUNTIME.json"]
    require(runtime["status"] == "PASS" and runtime["tested_version"] == "1.16.0" and runtime["fresh_install_successful"]
            and runtime["all_durable_and_fresh_R_function_digests_match"] and runtime["installed_functions_compared"] == 104
            and runtime["experimenthub_annotation"]["original_lookup_verified_offline"], "Original runtime restore or matched sampling data differs")
    refs = data["ORIGINAL-REFERENCES.json"]
    require(refs["status"] == "PASS" and len(refs["files"]) == 9 and sum(v["bytes"] for v in refs["files"].values()) == 25283255
            and all(v["generation"] and v["full_generation_readback_verified"] for v in refs["files"].values()), "Original reference readback differs")
    original = data["ORIGINAL-COMPARISON.json"]
    runs = original["runs"]
    require(original["status"] == "PASS" and original["packaged_jar_sha256"] == jar and original["source_commit"] == runtime["commit"]
            and set(runs) == {"vignette","vignette-10k","gc","microglia","astrocytes","human","schizophrenia-level2"} and
            original["total_original_tests"] == sum(v["cell_types"] for v in runs.values()) == 89 and
            original["total_original_null_values"] == sum(v["null_values"] for v in runs.values()) == 78200 and
            all(v["packaged"]["status"] == "PASS" and v["packaged"]["object_fields_identical"] and v["packaged"]["result_table_identical"]
                and v["packaged"]["all_bootstrap_values_and_labels_identical"] and v["packaged"]["all_gene_data_columns_and_rows_identical"]
                for v in runs.values()), "Original R biological results or draw-level comparisons differ")
    study = data["STUDY-INPUTS.json"]
    require(study["displayed_ewce_cells"] == 210 and study["sibling_audit_counts"] == {"duplicated_keys":0,"below_0_05":18} and
            [study["target_genes"][s]["unique_gene_labels"] for s in ("fetal","adult")] == [715,572] and
            sha(raw_git(SCIENCE, DIR + "STUDY-TARGETS.tsv")) == study["target_memberships_sha256"], "Published study targets or values differ")
    refs = data["STUDY-REFERENCES.json"]
    require(refs["status"] == "PASS" and refs["count"] == len(refs["objects"]) == 5 and refs["bytes"] == 312052824 and
            all(v["generation"] and v["full_readback"] for v in refs["objects"]), "Study references differ")
    fits = data["STUDY-COMPARISON.json"]
    require(fits["status"] == "PASS" and fits["native_jar_sha256"] == jar and len(fits["runs"]) == 11 and
            fits["original_permutations"] == 1100000 and fits["original_vs_java_cell_specific_sums"] == 11000000 and
            sum(r["binary64_exact_sums"] for r in fits["runs"]) == 10997257 and
            all(r["replicates"] == 100000 and r["numeric_sums"] == 1000000 and r["max_abs_bootstrap_sum"] <= 7.2e-15 and
                r["max_abs_result_delta"]["p"] == 0 and r["max_abs_result_delta"]["q"] <= 1.2e-16 for r in fits["runs"]) and
            sha(raw_git(SCIENCE, DIR + "STUDY-RESULTS.tsv")) == fits["table_sha256"], "Native-versus-original study bootstrap changed")
    families = {r["name"]:r for r in fits["families"]}
    require(len(families) == 5 and sum(r["tests"] for r in families.values()) == 170 and
            all(r["original_raw_p_to_independent_and_native_BH_verified"] for r in families.values()) and
            (families["displayed_3_factors"]["both_below_0_05"], families["displayed_3_factors"]["published_only"], families["displayed_3_factors"]["rerun_only"]) == (0,2,5)
            and (families["default_homologene_3"]["both_below_0_05"], families["default_homologene_3"]["published_only"],
                 families["default_homologene_3"]["rerun_only"]) == (1,1,0), "Study grouped FDR or published comparisons differ")
    retained = data["STUDY-RETENTION.json"]
    require(retained["verified_files"] == len(retained["files"]) == 46 and retained["verified_bytes"] == 100730483,
            "Scientific study products retention differs")
    return dict(evidence_commit=SCIENCE, evidence_sha256=hashes, jar_sha256=jar, jar_bytes=build["jar_bytes"],
                source_commit=build["tested_implementation_commit"], public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "ewce"]
    provider, = [r for r in registry if r["id"] == "ewce"]
    require(item["papers"] == ["P035"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous EWCE coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P035"]
    src = record["applied"]["P035"]
    primary, = [r for r in src["evidence"] if r["paragraph_index"] == 47]
    matching = [r for r in paper["tools"] if r["tool_id"] == "ewce"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "ewce"]
    require(paper["pmcid"] == src["pmcid"] and paper["doi"] == src["doi"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["paragraph_sha256"] for r in matching + reviewed), "P035 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P035"], implementation_scope_note=NOTES["P035"],
                 source_role_qualification=dict(record=SOURCE, role=src["role"], reported_version=src["reported_version"],
                                                methods_paragraphs=[46,47], version_paragraph=54))
    status = "native-subset-validated"
    stale = item["implementation_scope"]
    if stale not in item.get("superseded_coverage_notes", []):
        item.setdefault("superseded_coverage_notes", []).append(stale)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True,
                project_adapter_available=True, canonical_adapter_available=True, global_CLI_dispatch_available=True, current_qualification=SCOPE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 202, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, ewce_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "ewce"] == [x for x in old if x[key] != "ewce"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "ewce"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P035"],
                 new_observations=0, quantitatively_checked_papers=["P035"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("EWCE brain cell-type enrichment", counts, DETAIL + " P035 " + NOTES["P035"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "EWCE", notice))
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
