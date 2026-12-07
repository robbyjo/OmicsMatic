"""Publish MAGMA.Celltyping's P035 human brain enrichment methods in the fixed literature catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path

import bridgeprs_catalog as prior
from magma_celltyping_source_roles import audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "087baf8ac4406d6b9133b39cdb8673704b3c5ac1"
SCIENCE = "9d0adb7c7c943d86f93f48e4c32bbf18438f34b5"
DIR = "docs/literature/magma-celltyping/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/MagmaCelltypingCli.java"
GUIDE = "literature/magma-celltyping/README.md"
NOTICE = "magma-celltyping-notice"
NATIVE = ["magma-celltyping prepare-covariates", "magma-celltyping combine-results"]
UPSTREAM = ["magma-celltyping run"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P035": "Used MAGMA.Celltyping 2.0.15 for competitive regression of genome-wide factor associations on brain cell-type specificity. Used European 1000 Genomes LD, GRCh37 and 35 kb upstream / 10 kb downstream gene windows. Averaged separately adjusted MAGMA and EWCE probabilities."}
DETAIL = ("MAGMA.Celltyping tests whether genes associated with a trait have higher specificity for a cell type. Native Java prepares gene covariates and top-decile sets, and combines the paper’s separately adjusted method probabilities. "
          "The original R adapter runs linear gene-property and top-decile competitive tests on MAGMA gene statistics and an EWCE cell-type reference.")
NOTES = {"P035": "In Supplementary Tables 48 and 49, all 210 comparisons agreed on the reported average’s 0.05 cutoff (19 fetal and four adult). Recalculation from rounded method values differed by at most 0.00069. Among 30 adult Siletti comparisons, 14 were significant in the paper. The two-sided model marked 15 and shared eight with the paper. The package’s positive-direction model marked 14 and shared the same eight. P055 cites prior enrichment results. P125 uses a specificity protocol for stratified LD score regression."}
ACTION = ("Use matched gene-level LD and statistics, check the organism and select the intended reference level. Review missing cell types or gene mappings and report the two original adjusted probabilities alongside their average. "
          "The average has no established false-discovery guarantee. The exact study CTDs and complete correction groups are unavailable. For the fetal Polioudakis reference, the secondary source contained 1,700 of 33,976 original barcodes. A new whole-atlas fit requires the original counts or complete cell-class means. For large samples, use the input N and inspect the MAGMA mean-N header separately. SKIP3 identifies missing software or input files. FAIL2 identifies invalid input or an analysis without reportable results.")
NEXT = ("**Next priority is EWCE (P035).** The authors used EWCE 1.16.0 with 100,000 background gene lists per enrichment test. Their published fetal and adult probability tables and the original R runtime supply independent comparison targets. "
        "[Study and supplementary tables](https://www.nature.com/articles/s41586-025-09820-3) · [EWCE software](https://github.com/NathanSkene/EWCE)")

def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1, missing_labels=old["missing_labels"] - 1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old, new in [("**342 tool families**", "**343 tool families**"), ("107 native Java", "108 native Java"),
                     ("216 missing labels", "215 missing labels"), ("bridgeprs/REGISTRY.json", "magma-celltyping/REGISTRY.json")]:
        require(intro.count(old) == 1, "Previous handover count differs")
        intro = intro.replace(old, new)
    prior_next, = (s for s in sections if s.startswith("**Next priority is MAGMA.Celltyping"))
    old_eta, = (s for s in sections if s.startswith("**Estimated time for the remaining 216"))
    eta = old_eta.replace("216", "215").replace("204 occur", "203 occur").replace("2.5–7.2 weeks", "2.4–7.2 weeks")
    other = [s for s in sections if s.startswith(("**Other candidates.", "**Higher-use vendor tools."))]
    historical = [s for s in sections if s not in [prior_next, old_eta, *other]]
    detail = DETAIL + " In six original-versus-packaged example runs, 244 association rows agreed and all 12 MAGMA input and 12 output files matched byte for byte. [Commands](magma-celltyping/README.md) · [Original workflow](magma-celltyping/ADAPTER.md) · [Study comparisons](magma-celltyping/PAPERS.md)"
    return "\n\n".join([title, intro, detail, NOTES["P035"], ACTION, NEXT, *other, eta, *historical]).encode()


def qualify():
    evidence = ["BUILD.json", "SOURCE-ROLES.json", "NATIVE-COMPARISON.json", "NATIVE-STUDY.json", "NATIVE-REFERENCES.json", "ADAPTER-DIAGNOSTICS.json",
                "ORIGINAL-COMPARISON.json", "ORIGINAL-RUNTIME.json", "ORIGINAL-DEPENDENCIES.json", "ORIGINAL-REFERENCES.json",
                "STUDY-TABLES.json", "STUDY-REFERENCES.json", "STUDY-GENES.json", "STUDY-GENE-AUDIT.json", "STUDY-SILETTI.json",
                "STUDY-SILETTI-R.json", "STUDY-ASSOCIATIONS.json", "STUDY-N-HEADER.json", "FETAL-SOURCE.json", "FETAL-REFERENCES.json"]
    data, hashes = {}, {}
    for name in evidence:
        raw = raw_git(SCIENCE, DIR + name)
        require(raw == (ROOT / DIR / name).read_bytes().replace(b"\r\n", b"\n"), "Published evidence differs: " + name)
        data[name], hashes[name] = json.loads(raw), sha(raw)
    build = data["BUILD.json"]
    require(build["status"] == "PASS" and build["passed"] == sum(map(len, build["tests"].values())) == 12 and
            build["packaged_help_exit"] == 0 and "org/jlinalg/cli/MagmaCelltypingCli.class" in build["package_entry_sha256"], "Package evidence differs")
    for path, digest in build["source_git_blob_sha256"].items():
        require(sha(raw_git(build["tested_implementation_commit"], path)) == digest, "Tested implementation changed: " + path)
    package = build["jar_sha256"]
    native = data["NATIVE-COMPARISON.json"]
    require(native["status"] == "PASS" and native["jar_sha256"] == package and native["gene_map_rows"] == 25721 and
            native["cases"]["AIBS_raw"]["linear"] == native["cases"]["AIBS_saved"]["linear"] and
            native["cases"]["AIBS_raw"]["linear"]["records"] == 12415 and native["cases"]["AIBS_raw"]["set_memberships"] == 7209 and
            "tied_sparse_constant" in native["cases"], "Native covariate or set comparison differs")
    refs = data["NATIVE-REFERENCES.json"]
    require(refs["status"] == "PASS" and len(refs["files"]) == 2 and sum(r["bytes"] for r in refs["files"]) == 1938788 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in refs["files"]), "Native reference readback differs")
    diag = data["ADAPTER-DIAGNOSTICS.json"]
    require(diag["status"] == "PASS" and diag["jar_sha256"] == package and
            Counter(r["exit_code"] for r in diag["cases"].values()) == {0:1, 2:6, 3:5} and
            diag["cases"]["top-decile-prepared"]["rows"] == 6, "Packaged diagnostics or precomputed specificity regression differs")
    check_original(data, package)
    check_study(data, package)
    return dict(evidence_commit=SCIENCE, evidence_sha256=hashes, jar_sha256=package, jar_bytes=build["jar_bytes"],
                source_commit=build["tested_implementation_commit"], public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def check_study(data, package):
    table = data["STUDY-TABLES.json"]
    require(table["combinations"] == 210 and [r["factor_combinations"] for r in table["groups"]] == [75,135] and
            [r["methods_below_0_05"]["published"] for r in table["groups"]] == [19,4] and
            all(r["exact_below_threshold_agreement"] for r in table["groups"]), "Public probability tables differ")
    study = data["NATIVE-STUDY.json"]
    require(study["status"] == "PASS" and study["jar_sha256"] == package and study["rows"] == 210 and
            study["maximum_error_vs_decimal_arithmetic"] <= 1e-15 and study["classification_disagreements_at_0_05"] == 0,
            "Published rounded-probability comparison differs")
    for name, digest in study["sources"].items():
        require(sha(raw_git(SCIENCE, DIR + "STUDY-" + name + ".tsv")) == digest, "Source probability table differs: " + name)
    refs = data["STUDY-REFERENCES.json"]
    require(refs["count"] == len(refs["objects"]) == 17 and sum(o["bytes"] for o in refs["objects"]) == refs["bytes"] == 1335122276
            and all(o["generation"] and o["full_readback"] for o in refs["objects"]), "Public study reference generation checks differ")
    atlas = data["STUDY-SILETTI.json"]
    independent = data["STUDY-SILETTI-R.json"]
    require(atlas["jar_sha256"] == package and atlas["atlas_cells"] == 3369219 and atlas["selected_cells"] == 888263 and
            len(atlas["selected_superclusters"]) == 10 and atlas["mapped_entrez_genes"] == 21435 and independent["status"] == "PASS" and
            atlas["gene_covariates_sha256"] == independent["gene_covariates_sha256"] and atlas["sets_sha256"] == independent["set_sha256"],
            "Native and original atlas preparation differs")
    genes = data["STUDY-GENES.json"]
    require({g["factor"] for g in genes} == {"F1","F2","F3","F4","F5","P"} and
            all(g["tested_genes"] == 17393 and g["input_rows"] == 2795800 for g in genes), "Public factor gene analysis changed")
    require(data["STUDY-GENE-AUDIT.json"]["all_six_snp_chr_bp_rows_identical"], "Factor variant and coordinate concordance differs")
    fit = data["STUDY-ASSOCIATIONS.json"]
    require((fit["analyses"],fit["cell_type_tests"],fit["reported_cells"]) == (18,180,30) and
            sha(raw_git(SCIENCE, DIR + "STUDY-ASSOCIATIONS.tsv")) == fit["table_sha256"] and
            all(s == {"compared":30,"both_significant":8,"published_only":6,"reanalysis_only":6,"both_nonsignificant":10}
                for s in fit["comparisons"]["linear_positive"].values()), "Study regression and public concordance differ")
    require(all(s == {"compared":30,"both_significant":8,"published_only":6,"reanalysis_only":7,"both_nonsignificant":9}
                for s in fit["comparisons"]["linear_twosided"].values()), "Two-sided real-data comparison differs")
    fetal = data["FETAL-SOURCE.json"]
    require(fetal["status"] == "VERIFIED_SOURCE_LIMIT" and fetal["original_labels"]["rows"] == 33976 and
            fetal["secondary_match"]["unique_exact_original_barcodes"] == 1700 and not fetal["full_primary_count_matrix_recovered"] and
            fetal["additional_gene_property_fits"] == 0, "Fetal source recovery status differs")
    fetal_refs = data["FETAL-REFERENCES.json"]
    require(fetal_refs["status"] == "PASS" and len(fetal_refs["files"]) == 3 and fetal_refs["bytes"] == 102489074 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in fetal_refs["files"].values()), "Fetal source readbacks differ")
    sample_sizes = data["STUDY-N-HEADER.json"]
    require({r["factor"] for r in sample_sizes} == {"F2","F4","P"} and
            all(r["complete_non_mean_header_and_all_fit_rows_byte_identical"] for r in sample_sizes), "Sample-size header sensitivity differs")


def check_original(data, package):
    refs = data["ORIGINAL-REFERENCES.json"]
    require(refs["status"] == "PASS" and len(refs["files"]) == 5 and all(r["generation"] and r["full_generation_readback_verified"]
            for r in refs["files"].values()) and len(data["ORIGINAL-DEPENDENCIES.json"]) == 37, "Original reference or dependency evidence differs")
    original = data["ORIGINAL-COMPARISON.json"]
    runs = original["packaged_runs"]
    require(original["status"] == "PASS" and original["packaged_jar_sha256"] == package and set(runs) ==
            {"AIBS-1","AIBS-1-prepared","Zeisel2015-1","Zeisel2015-2","canonical-1","canonical-2"} and
            all(v["status"] == "PASS" and set(v["modes"]) == {"linear","top10"} for v in runs.values()), "Original run set differs")
    tests = [r for v in runs.values() for r in v["modes"].values()]
    require(sum(r["rows"] for r in tests) == 244 and all(r["all_scientific_fields_equal"] and r["identical_input_bytes"]
            and r["identical_gsa_bytes"] for r in tests), "Scientific fields or original MAGMA model inputs and outputs differ")
    runtime = data["ORIGINAL-RUNTIME.json"]
    require(runtime["status"] == "PASS" and runtime["fresh_private_restore"] and runtime["source_commit"] ==
            "4e6725fe1a13a2f92836401139d9b013bc0a09f6", "Original runtime source or restore differs")


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "magma-celltyping"]
    provider, = [r for r in registry if r["id"] == "magma-celltyping"]
    require(item["papers"] == ["P035"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous MAGMA.Celltyping coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P035"]
    src = record["applied"]["P035"]
    primary, = [r for r in src["evidence"] if r["paragraph_index"] == 47]
    matching = [r for r in paper["tools"] if r["tool_id"] == "magma-celltyping"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "magma-celltyping"]
    require(paper["xml_sha256"] == src["xml_sha256"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["paragraph_sha256"] for r in matching + reviewed), "P035 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P035"], implementation_scope_note=NOTES["P035"],
                 source_role_qualification=dict(record=SOURCE, role=src["role"], reported_version=src["reported_version"]))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 203, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, magma_celltyping_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "magma-celltyping"] == [x for x in old if x[key] != "magma-celltyping"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "magma-celltyping"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P035"],
                 citation_only_papers=["P055"], related_protocol_papers=["P125"], new_observations=0, quantitatively_checked_papers=["P035"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("MAGMA.Celltyping brain-cell enrichment", counts, DETAIL + " P035 " + NOTES["P035"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "MAGMA.Celltyping", notice))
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
