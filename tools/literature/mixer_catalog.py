"""Publish MiXeR's P035 polygenicity and shared causal-variant methods in the fixed literature catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path

import ewce_catalog as prior
from mixer_source_roles import audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "a42d37fdb747cb792cbf5b2dff54e3bbaede25e3"
SCIENCE = "7589a4e51891f076c4b49fd4af40e91cf114ce4b"
DIR = "docs/literature/mixer/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/MixerCli.java"
GUIDE = "literature/mixer/README.md"
NOTICE = "mixer-notice"
NATIVE = ["mixer architecture", "mixer combine", "mixer eligibility", "mixer overlap", "mixer power"]
UPSTREAM = ["mixer fit1", "mixer test1", "mixer fit2", "mixer test2"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P035": "Fitted MiXeR 1.3 univariate models to 14 psychiatric disorders. Estimated shared and trait-specific causal variation in 28 pairs among eight disorders selected using effective sample size, SNP heritability and model fit. Included anorexia nervosa after reviewing near-threshold power and AIC."}
DETAIL = ("MiXeR estimates trait-specific and shared causal variation from GWAS summary statistics and an LD reference. Its four original commands fit and test one- and two-trait models. "
          "Native Java derives architecture from original model parameters, combines replicate estimates, screens traits on effective sample size and heritability, computes overlap from published counts and effect correlations, and estimates the sample size needed to capture a specified fraction of heritability from original power curves.")
NOTES = {"P035": "The paper selected seven traits by its reported power threshold and included anorexia nervosa after reviewing its near-threshold result and AIC. Using the printed inputs and their rounding, 27 of 28 Dice scores, 20 genetic correlations and 17 within-shared concordance fractions are compatible with their published values. For ADHD–anorexia nervosa, the two chromosome 21 fits gave Dice 0.318 and 0.439, and genetic correlations −0.200 and −0.020. The genome-wide paper reported 0.82 and 0.16. Both chromosome fits had negative AIC differences against both overlap boundaries."}
ACTION = ("Use a matching LD panel, trait alleles and replicate extraction lists. Keep fitted parameters in trait order and inspect the optimizer and evidence for distinguishable overlap boundaries. "
          "With four threads, seven of 37 ADHD–anorexia bivariate estimates exceeded the replay tolerance (largest absolute difference 6.68 × 10⁻⁷). Both overlap-boundary AIC decisions agreed. With one thread all 183 model, estimate and optimizer numbers matched exactly. Use one thread and a fixed seed for numerical replay. A single-chromosome result covers only that reference universe. P131 used the separate GSA-MiXeR gene-set model. SKIP3 identifies a missing or incompatible runtime or input. FAIL2 identifies invalid input or an unsuccessful analysis. Read WARNINGS.md and the original log before rerunning.")
NEXT = ("**Next priority is GSA-MiXeR 2.1.1 (P131).** Its tagged GPL source, public factor GWAS, Gene Ontology sets and European LD reference make this one-paper genetics workflow runnable. Compare the supplement’s exploratory and MAGMA-filtered gene sets. DrugBank ATC sets require separate access. "
        "Higher-use vendor tools below still need authorized runtimes. MaxQuant execution was skipped by request, and FragPipe and MSFragger share P027 and P133. "
        "[Study](https://www.nature.com/articles/s41588-026-02735-3) · [Factor summary statistics](https://doi.org/10.6084/m9.figshare.32916761) · [GSA-MiXeR 2.1.1](https://github.com/precimed/gsa-mixer/tree/v2.1.1)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1, missing_labels=old["missing_labels"] - 1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old, new in [("**344 tool families**", "**345 tool families**"), ("109 native Java", "110 native Java"),
                     ("214 missing labels", "213 missing labels"), ("ewce/REGISTRY.json", "mixer/REGISTRY.json")]:
        require(intro.count(old) == 1, "Previous handover count differs")
        intro = intro.replace(old, new)
    prior_next, = (s for s in sections if s.startswith("**Next priority is MiXeR"))
    old_eta, = (s for s in sections if s.startswith("**Estimated time for the remaining 214"))
    eta = old_eta.replace("214", "213").replace("202 occur", "201 occur").replace("3.7 weeks", "3.6 weeks")
    other = [s for s in sections if s.startswith(("**Other candidates.", "**Higher-use vendor tools."))]
    historical = [s for s in sections if s not in [prior_next, old_eta, *other]]
    detail = DETAIL + " Across 12 benchmark runs, the packaged engine and a direct original run matched on all 2,170,034 finite values, including two complete 1,001 × 1,001 density grids. Both preserved 5,792 NaNs and 40 positive infinities, and all 196 reported estimates matched. [Native methods](mixer/NATIVE.md) · [Original fit and test workflow](mixer/ADAPTER.md) · [Study comparisons](mixer/PAPERS.md)"
    return "\n\n".join([title, intro, detail, NOTES["P035"], ACTION, NEXT, *other, eta, *historical]).encode()


def qualify():
    names = ["BUILD.json", "POWER-BUILD.json", "STUDY-NATIVE-POWER.json", "SOURCE-ROLES.json", "ADAPTER-DIAGNOSTICS.json", "ORIGINAL-RUNTIME.json", "ORIGINAL-REFERENCES.json",
             "ORIGINAL-INPUTS.json", "ORIGINAL-RECONSTRUCTION.json", "ORIGINAL-SOURCE.json", "STUDY-TABLES.json", "STUDY-REFERENCES.json", "STUDY-NATIVE-TABLES.json", "STUDY-ARCHITECTURE.json", "STUDY-GWAS.json", "NATIVE-STUDY.json", "NATIVE-STUDY-RETENTION.json", "STUDY-RETENTION.json", "STUDY-ADAPTER.json", "STUDY-ADAPTER-RETENTION.json", "NATIVE-COMPARISON.json", "ORIGINAL-COMPARISON.json", "ORIGINAL-DENSITY.json"]
    data, hashes = {}, {}
    for name in names:
        raw = raw_git(SCIENCE, DIR + name)
        require(raw == (ROOT / DIR / name).read_bytes().replace(b"\r\n", b"\n"), "Published evidence differs: " + name)
        data[name], hashes[name] = json.loads(raw), sha(raw)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(build["status"] == "PASS" and build["passed"] == sum(map(len, build["tests"].values())) == 13 and build["packaged_help_exit"] == 0
            and "org/jlinalg/cli/MixerCli.class" in build["package_entry_sha256"], "Package entry points or tests differ")
    for path, digest in build["source_git_blob_sha256"].items():
        require(sha(raw_git(build["tested_implementation_commit"], path)) == digest, "Tested implementation changed: " + path)
    diag = data["ADAPTER-DIAGNOSTICS.json"]
    fit = diag["cases"]["source-adhd-fast-fit"]
    require(diag["status"] == "PASS" and diag["jar_sha256"] == jar and Counter(x["exit_code"] for x in diag["cases"].values()) == {0:1,2:8,3:6}
            and fit["original_parameters_identical"] and fit["original_optimizers_identical"] and fit["original_ci_identical"] and
            (fit["source_stats"],fit["decoded_reference_snps"],fit["analyzed_tags"]) == (6,138712,6102), "Original diagnostic fit or failure verification differs")
    runtime = data["ORIGINAL-RUNTIME.json"]
    require(runtime["status"] == "PASS" and runtime["wrapper_commit"] == "4960c85cb2a43e499b616dc16178becfe48203f8" and
            runtime["runtime_commit"] == diag["source_commit"] == "ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b" and runtime["image_bytes"] == 1852837888
            and runtime["image_sha256"] == "93b225aac7bc17de0b59f27dbb5e5203fcf933e507b63ef9d336c9d022f53ade" and
            runtime["programs"]["lib/libbgmg.so"] == "87d941501df9b5b259dc3c611879349f99ab28be7d6a85cd6744f656816bbd44", "Original engine or tagged release differs")
    refs = data["ORIGINAL-REFERENCES.json"]
    require(refs["status"] == "PASS" and len(refs["files"]) == 15 and refs["bytes"] == sum(o["bytes"] for o in refs["files"]) == 453131896
            and all(o["generation"] and o["full_generation_readback_verified"] for o in refs["files"]), "Original release reference restoration differs")
    inputs = data["ORIGINAL-INPUTS.json"]
    require(inputs["status"] == "PASS" and inputs["original_cli_python_files_matching_public_commit"] == 8 and
            inputs["simulator"]["trait1_only_trait2_only_shared"] == [50,50,50] and inputs["simulator"]["people"] == 10000 and
            inputs["simulator"]["ld_reference_snps"] == 138712, "Original simulation and example inputs changed")
    study = data["STUDY-TABLES.json"]
    require(study["univariate_rows"] == 14 and study["bivariate_rows"] == 28 and study["reported_vs_multiplied_screen_disagreements"] == ["AN"]
            and set(study["selected"]) == {"ADHD","AN","ANX","AUD","BIP","MD","PTSD","SCZ"} and study["min_and_max_aic_both_positive"] == 5
            and [study["metrics"][k]["compatible_with_printed_input_and_output_rounding"] for k in
                 ("dice","rg","fraction_concordant_within_shared")] == [27,20,17], "Published power, overlap or model-fit evidence differs")
    refs = data["STUDY-REFERENCES.json"]
    require(refs["status"] == "PASS" and refs["count"] == len(refs["objects"]) == 3 and refs["bytes"] == 17190730 and
            all(o["generation"] and o["full_readback"] for o in refs["objects"]), "Study references differ")
    printed = data["STUDY-NATIVE-TABLES.json"]
    require(printed["status"] == "PASS" and printed["jar_sha256"] == jar and
            (printed["univariate_compared"], printed["strict_threshold_selected"], printed["after_one_study_exception"]) == (14,7,8) and
            (printed["pairs_compared"], printed["scalar_comparisons"]) == (28,196) and
            max(printed["max_absolute_difference_by_derived_field"].values()) == 0, "Native published-table comparison differs")
    source_examples = data["ORIGINAL-SOURCE.json"]
    require(source_examples["status"] == "PASS" and len(source_examples["files"]) == 10 and
            all(v["generation"] and v["full_generation_readback_verified"] for v in source_examples["files"]),
            "Published example and source readbacks differ")
    rebuilt = data["ORIGINAL-RECONSTRUCTION.json"]
    require(rebuilt["status"] == "PASS" and len(rebuilt["identical"]) == 7 and
            {k:v["sha256"] for k,v in rebuilt["identical"].items()} == inputs["simulator"]["input_sha256"],
            "Independent release dataset reconstruction differs")
    final = data["POWER-BUILD.json"]
    require(final["status"] == "PASS" and final["base_jar_sha256"] == jar and final["passed"] == sum(map(len, final["tests"].values())) == 16 and
            final["packaged_help_exit"] == 0 and set(final["changed_base_entries"]) == {"org/jlinalg/cli/MixerCli.class","org/jlinalg/cli/MixerNative.class"}
            and len(final["base_entries_byte_identical"]) == 10, "Supplemental power build or original-engine class continuity differs")
    for path, digest in final["source_git_blob_sha256"].items():
        require(sha(raw_git(final["tested_implementation_commit"], path)) == digest, "Power-tested source changed: " + path)
    power = data["STUDY-NATIVE-POWER.json"]
    require(power["status"] == "PASS" and power["jar_sha256"] == final["jar_sha256"] and
            (power["curves"], power["grid_points_per_curve"], power["all_nested_replicate_comparisons"]) == (6,50,4) and
            power["max_abs_n_at_target_difference"] == 0, "Study power curve projections differ")
    cohort = data["STUDY-GWAS.json"]
    require(cohort["source_rows"] == 14993326 and {r["trait"]:r["counts"]["output_rows"] for r in cohort["records"]} == {"ADHD":76848, "AN":82868},
            "Filtered source GWAS counts differ")
    architecture = data["STUDY-ARCHITECTURE.json"]
    require(architecture["status"] == "PASS" and architecture["jar_sha256"] == jar and architecture["stages"] == 12 and
            architecture["source_point_estimates"] == architecture["numerically_exact"] == 196 and
            sha(raw_git(SCIENCE, DIR + "STUDY-FITS.tsv")) == architecture["output_sha256"], "Filtered original model comparisons differ")
    study_native = data["NATIVE-STUDY.json"]
    n = study_native["totals"]
    require(study_native["status"] == "PASS" and study_native["jar_sha256"] == jar and n["groups"] == len(study_native["groups"]) == 6
            and (n["fit_test_replicates"],n["architecture_values"],n["combined_values"],n["matching_nonfinite"]) == (12,200,1034224,1859)
            and n["max_absolute_error"] <= 5e-16 and study_native["prefilter_pilot"]["totals"]["groups"] == 4,
            "Native filtered ADHD–AN model and replicate summary comparison differs")
    kept = data["NATIVE-STUDY-RETENTION.json"]
    require(kept["status"] == "PASS" and kept["full_readback_files"] == len(kept["files"]) == 40 and kept["full_readback_bytes"] == 54660266,
            "Native study full readbacks differ")
    retained = data["STUDY-RETENTION.json"]
    require(retained["verified_files"] == len(retained["files"]) == 57 and retained["verified_compressed_bytes"] == 44891821 and
            retained["source_bytes"] == 116101593, "Study model and diagnostics retention differs")
    replay = data["STUDY-ADAPTER.json"]
    serial = replay["single_thread_pair_control"]
    parallel = replay["four_thread_replay"]
    fit2, = [r for r in parallel["stages"] if r["stage"] == "fit2"]
    differences = fit2["sections"]["ci"]
    require(replay["jar_sha256"] == final["jar_sha256"] and serial["status"] == "PASS" and serial["threads"] == 1 and
            sum(r["numeric"] for r in serial["sections"].values()) == sum(r["equal"] for r in serial["sections"].values()) == 183 and
            parallel["status"] == "DIFFERENCES" and len(parallel["stages"]) == 4 and
            (differences["numeric"],differences["equal"],differences["outside_tolerance"]) == (37,14,7)
            and 6.67e-7 < differences["max_abs"] < 6.68e-7, "Original thread-dependent results or one-thread agreement differs")
    models = replay["pair_model_selection"]
    require(all(models[k][key] < 0 for k in models for key in ("best_vs_min_AIC","best_vs_max_AIC")),
            "Original ADHD/AN overlap-boundary AIC decision differs")
    archived = data["STUDY-ADAPTER-RETENTION.json"]
    require(archived["verified_files"] == len(archived["files"]) == 15 and archived["verified_compressed_bytes"] == 9552574,
            "Additional frozen clinical fit readbacks differ")
    native = data["NATIVE-COMPARISON.json"]
    metrics = native["totals"]
    require(native["status"] == "PASS" and native["jar_sha256"] == jar and metrics["groups"] == len(native["groups"]) == 6
            and (metrics["fit_test_replicates"],metrics["architecture_values"],metrics["combined_values"],metrics["matching_nonfinite"]) == (12,200,1034224,2856)
            and metrics["max_absolute_error"] <= 6e-17, "Native benchmark architecture and replicate comparisons differ")
    original = data["ORIGINAL-COMPARISON.json"]
    cases = original["observations"]
    require(original["status"] == "PASS" and original["source_release"] == "1.3.0" and original["source_commit"] == runtime["runtime_commit"]
            and original["packaged_jar_sha256"] == jar and original["stages"] == len(cases) == 12
            and all(c["adapter"]["status"]["exit_code"] == 0 for c in cases.values()), "Original benchmark workflow differs")
    for case in cases.values():
        require(case["results_table"]["rows"] > 0 and case["results_table"]["max_absolute_difference"] == 0,
                "Published original result tables differ")
    density = data["ORIGINAL-DENSITY.json"]
    require(density["status"] == "PASS" and density["test2_replicates_with_common_weight_inputs"] == 2 and density["grid_output_cells"] == 1002001
            and density["positive_weight_tags_after_downsampling"] == 1453, "Original bivariate density configuration differs")
    totals = Counter()
    for case in cases.values():
        totals.update(case["adapter"]["compared"])
    require((totals["numeric"],totals["exact_numeric"],totals["matching_NaN"],totals["matching_positive_infinity"]) == (2175866,2170034,5792,40)
            and sum(c["results_table"]["rows"] for c in cases.values()) == 196 and max(c["adapter"]["max_abs_difference"] for c in cases.values()) == 0
            and [c["adapter"]["group_counts"]["pdf"]["exact_numeric"] for tag,c in cases.items() if ".test2." in tag] == [1002001]*2,
            "Original-engine results, full bivariate densities or empirical nonfinite values differ")
    figures = original["partial_figure_comparison"]
    require({key for key,v in figures.items() if v["two_replicate_matches_printed_precision"]} == {"nc1@p9","nc2@p9","nc12@p9"}
            and -0.186 < figures["rg"]["mean"] < -0.185 and figures["rg"]["reported_20_replicate_figure"] == -0.17,
            "Two-replicate comparison with the authors' 20-replicate figure differs")
    return dict(evidence_commit=SCIENCE, evidence_sha256=hashes, jar_sha256=final["jar_sha256"], jar_bytes=final["jar_bytes"],
                base_jar_sha256=jar, base_fit_test_source_commit=build["tested_implementation_commit"], source_commit=final["tested_implementation_commit"], public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "mixer"]
    provider, = [r for r in registry if r["id"] == "mixer"]
    require(item["papers"] == ["P035"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous MiXeR coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P035"]
    src = record["applied"]["P035"]
    primary, = [r for r in src["evidence"] if r["paragraph_index"] == 39]
    matching = [r for r in paper["tools"] if r["tool_id"] == "mixer"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "mixer"]
    require(paper["xml_sha256"] == src["xml_sha256"] and paper["pmcid"] == src["pmcid"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["paragraph_sha256"] for r in matching + reviewed), "P035 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P035"], implementation_scope_note=NOTES["P035"],
                 source_role_qualification=dict(record=SOURCE, role=src["role"], reported_version="1.3",
                                                methods_paragraphs=[39], version_paragraph=54))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 201, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, mixer_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "mixer"] == [x for x in old if x[key] != "mixer"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "mixer"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P035"],
                 related_gene_set_model_papers=["P131"], unrelated_matches=["P113"], new_observations=0, quantitatively_checked_papers=["P035"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("MiXeR genetic architecture and overlap", counts, DETAIL + " P035 " + NOTES["P035"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "MiXeR", notice))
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
