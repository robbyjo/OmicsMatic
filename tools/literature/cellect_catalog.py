"""Publish CELLECT 1.3.0 and its P192 evidence in the fixed paper catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import omics_study_roles as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "d9470ded2973c7925f8d8ac765f344b38de735b7"
DIR = "docs/literature/cellect/"
SOURCE, REGISTRY = DIR + "SOURCE-ROLES.json", DIR + "REGISTRY.json"
GUIDE = "literature/cellect/WORKFLOW.md"
NOTICE = "cellect-gwas-notice"
ENTRY = "src/main/java/org/jlinalg/omics/CellectAnnotation.java"
RELEASE = "01fbc33df0be0ea2d2a7ca04f5ce470a6de33931"
SCOPE = ("Java maps gene identifiers and assigns cell-type specificity and the all-genes control to reference variants. "
         "CELLECT 1.3.0 and its pinned LDSC fork compute LD scores and fit stratified LD-score regressions. "
         "The WHRadjBMI comparison covers three deposited P192 adipose cohorts.")
STUDY_LIMITS = ("The CRYO donor selection and some CRYO and RYSA historical labels remain unresolved. "
                "MASLD requires the original genome-wide statistics and phenotype definition. "
                "T2D requires the original Pan-UK Biobank phenotype key, release and ancestry column.")
WARNINGS = "For Table S1 comparisons, use the documented cohort labels and the 108-test correction. " + STUDY_LIMITS


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def baseline(name):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)


def roles(papers, pattern, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    frozen = json.loads(baseline("docs/literature/isotwas/SOURCE-ROLES.json"))["roles"]["cellect"]
    require(set(frozen) == {"P192"}, "Prior CELLECT attribution changed")
    result = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Full-text identity changed for " + pid)
        named = []
        for row in paragraphs(ET.fromstring(raw)):
            match = pattern.search(row["match_text"])
            if match:
                named.append(dict(paragraph_index=row["paragraph_index"], section=row["section"], matched_text=match[0],
                                  paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        require(named == frozen.get(pid, {}).get("named_paragraphs", []), "Named CELLECT contexts changed in " + pid)
        if named:
            src = frozen[pid]
            require([r["paragraph_index"] for r in named] == [22, 35, 36, 45] and
                    (paper["pmcid"], paper["doi"], paper["xml_sha256"]) == (src["pmcid"], src["doi"], src["xml_sha256"]) and
                    src["version_reported"] == "1.3.0", "P192 source or edition differs")
            result[pid] = dict(src, primary=named[0], named_paragraphs=named, scope=SCOPE)
    return result


def record(name):
    return json.loads((ROOT / DIR / (name + ".json")).read_bytes())


def technical_evidence():
    build = record("BUILD")
    jar = build["jar_sha256"]
    candidate = build["qualification_jar_comparison"]["initial"]
    mapped_jar = build["qualification_jar_comparison"]["final"]
    require(build["failures"] == build["skipped"] == 0 and sum(build["passing_tests"].values()) == 12 and
            build["qualification_jar_comparison"]["changed"] == ["org/jlinalg/cli/CellectGeneMap.class"] and
            build["label_validation_fix"]["preceding_jar_sha256"] == mapped_jar and
            build["label_validation_fix"]["java_classes_unchanged"] == 12 and
            build["label_validation_fix"]["changed_resource"] == "org/jlinalg/omics/cellect/workflow.py" and
            build["label_validation_fix"]["six_executable_controls_and_two_help_entries_rerun"],
            "Compiled implementation or qualification JAR changed")
    require({k: v["exit_code"] for k, v in build["executable_jar_controls"].items()} ==
            {"native_ok": 0, "map_ok": 0, "missing_input": 3, "missing_runtime": 3,
             "ambiguous_prioritization": 2, "invalid_worker_count": 2}, "Missing CLI recovery control")
    recovery = record("ORIGINAL-RECOVERY")
    require(recovery["jar_sha256"] == jar and {k: v["exit"] for k, v in recovery["cases"].items()} ==
            {"missing_reference_block": 3, "changed_reference_identity": 2, "changed_score_bytes": 2} and
            all(row["scientific_results_absent"] and row["warning_in_cli_and_file"] and
                row["prompt_for_restoration_or_recomputation"] for row in recovery["cases"].values()),
            "Incomplete LD-score recovery checks")
    runtime, refs = record("ORIGINAL-RUNTIME"), record("ORIGINAL-REFERENCES")
    require(runtime["version"] == "1.3.0" and runtime["cellect_commit"] == refs["source_commit"] == RELEASE and
            runtime["ldsc_commit"] == "d869cfd1e9fe1abc03b65c00b8a672bd530d0617" and
            refs["full_generation_readback_verified"] and refs["count"] == len(refs["files"]) == 158,
            "Original runtime or reference basis changed")
    require(record("ORIGINAL-INSTALLATION")["public_author_mousebrain_chr22"]["complete_decompressed_table_contents_identical"],
            "Fresh source installation comparison missing")
    status = record("ORIGINAL-RESULT-STATUS")
    require(status["raw_original_fields_preserved"] and
            [status["cases"][k]["status"] for k in ("valid", "partial", "unreportable")] ==
            ["completed", "completed-with-warnings", "unreportable"], "Incomplete original reporting controls")
    upstream, labels = record("ORIGINAL-PACKAGED"), record("ORIGINAL-LABELS")
    require(upstream["jar_sha256"] == labels["jar_sha256"] == jar and
            upstream["complete_chromosome_run_jar_sha256"] == candidate and upstream["autosomes"] == 22 and
            upstream["exact_ld_files"] == 792 and upstream["final_jar_chromosome22_exact_ld_files"] == 36 and
            upstream["source_ld_text_exact_after_decompression"] and upstream["all_original_ld_score_and_regression_function_bodies_unchanged"] and
            upstream["exact_regression_numeric_fields"] == 33 and upstream["ordered_regression_labels"] == 11 and
            labels["technical_cell_type_labels_only"] == ["CD40", "0"] and labels["missing_chr2_exit"] == 3 and
            labels["scientific_results_absent_on_incomplete_cache"], "Original regression or label controls incomplete")
    native, genome, mapping = record("NATIVE-COMPARISON"), record("NATIVE-GENOME"), record("GENE-MAPPING")
    require(native["passed"] and native["jar_sha256"] == genome["genome_jar_sha256"] == candidate and
            native["source_commit"] == genome["source_commit"] == RELEASE and genome["passed"] and
            genome["final_chr22"]["jar_sha256"] == mapping["jar_sha256"] == mapped_jar and genome["final_chr22"]["passed"] and
            all(genome["final_chr22"]["exact_repeat_of_previous_package_decompressed"].values()),
            "Native or mapped implementation changed")
    for name, rows in {"edge": 21, "mousebrain_chr22": 141123, "kobs_chr22": 141123}.items():
        case = native["controls"][name]
        require(case["passed"] and case["bim_rows"] == rows and
                all(case["direct_vs_packaged_original_uncompressed_tables_byte_identical"].values()),
                "Incomplete original interval comparison: " + name)
    whole = genome["whole_genome"]
    annotation, control = (whole["comparison"][k] for k in ("annotation", "control"))
    require(whole["passed"] and whole["chromosome_count"] == 22 and whole["bim_rows_tested_against_original_bim"] == 9997231 and
            whole["unreportable_or_failed_chromosomes"] == whole["bim_axis_mismatches"] == 0 and
            annotation["numeric_values"] == 109969541 and control["numeric_values"] == 9997231 and
            annotation["axes_or_labels_mismatches"] == control["axes_or_labels_mismatches"] == 0 and
            annotation["max_abs_difference"] <= 1e-14 and control["max_abs_difference"] == 0, "Missing genome-wide annotation parity")
    for name, n in {"KOBS": 8480, "CRYO": 11399, "RYSA": 10866}.items():
        matrices = mapping["cohorts"][name]["matrices"]
        require(matrices["specificity.csv"]["data_rows"] == n and all(r["all_fields_identical"] for r in matrices.values()),
                "Identifier crosswalk changed for " + name)
    return jar, candidate


def study_evidence(jar, candidate):
    study = record("P192-QUALIFICATION")
    require(study["paper"] == "P192" and study["trait"] == "WHRadjBMI" and study["autosomes"] == 22 and
            study["release_commit"] == RELEASE and study["scheduler"] == "Snakemake 5.4.5" and
            study["prioritize_package_sha256"] == jar and study["ld_score_package_sha256"] == candidate and
            set(study["cohorts"]) == {"KOBS", "CRYO", "RYSA"} and
            all(study["scope"][t].startswith("Skipped") for t in ("MASLD", "T2D")), "Wrong P192 analysis or package")
    compare = []
    for name, types, matches in (("KOBS", 11, 11), ("CRYO", 16, 6), ("RYSA", 13, 9)):
        cohort = study["cohorts"][name]
        sw = cohort["software_concordance"]
        products = cohort["original_packaged_ld_products"]
        paper = cohort["original_against_publication"]
        require(cohort["cohort"] == name and cohort["publication"]["total_tests"] == 108 and
                len(paper["matched_labels"]) == matches and sw["cell_types_compared"] == types and
                sw["all_rows_binary64_equal"] and all(x == 0 for x in sw["maximum_absolute_difference"].values()) and
                products["autosomes"] == 22 and products["ordered_regression_labels"] == types and
                products["exact_raw_regression_numeric_fields"] == 3 * types and
                products["exact_files_after_decompression"] == 22 * 3 * (types + 1),
                "Incomplete P192 software or published comparison for " + name)
        compare.append(paper)
    return compare


def handover(text, comparisons):
    for old, new in (
            ("**287 tool families**", "**288 tool families**"), ("64 native Java families", "65 native Java families"),
            ("238 missing labels", "237 missing labels"), ("](omics-study-roles/REGISTRY.json)", "](cellect/REGISTRY.json)"),
            (" CELLECT 1.3.0 remains the P192 follow-up. Qualify its annotations and stratified LD-score regression "
             "against Table S1 using the documented cohort labels.", ""),
            (" CELLECT in P192 is the next GWAS enrichment priority. Compare the three adipose cohorts against Table S1.", ""),
            ("Start with the 11 KOBS cell types for waist-to-hip ratio adjusted for BMI, verify the gene identifier mapping, "
             "and compare the reported coefficient, standard error and P value. Prioritize implementation of P153 scE2G "
             "and P032 MSstats using their public benchmarks. [scE2G benchmark](https://github.com/EngreitzLab/GWAS_E2G_benchmarking) "
             "· [P032 study code](https://doi.org/10.5281/zenodo.13924126)",
             "The next implementation priorities have public comparison data. P153 supplies scE2G prediction tables "
             "and fine-mapped GWAS benchmark outputs. P032 publishes SAINT tables; reproducing its MSstats analysis "
             "requires the missing intensities. Four human genetics papers used PheWAS. Both ICD vocabulary tables "
             "in PheWAS 0.99.6 have been checked with order-preserving joins. [P153 scE2G](sce2g/GWAS-BENCHMARK.md) · "
             "[P032 MSstats](msstats/P032.md) · [PheWAS studies and vocabulary checks](phewas-r/FOUR-STUDIES.md)")):
        require(text.count(old) == 1, "Unexpected handover passage: " + old)
        text = text.replace(old, new)
    decisions = sum(s["matching_adjusted_significance_decisions_at_0_05"] for s in comparisons)
    signs = sum(s["matching_coefficient_signs"] for s in comparisons)
    require(all(s["adipocyte_top_ranked_in_both"] and s["adipocyte_padj_under_0_05_in_both"] for s in comparisons),
            "Adipocyte interpretation differs from the three study comparisons")
    maximum_p_difference = max(s["max_absolute_discrepancy_vs_rounded_table"]["pvalue"] for s in comparisons)
    paragraph = ("CELLECT 1.3.0 now supports GWAS cell-type prioritization. On all 22 KOBS autosomes, Java matched the "
                 "original annotation for 9,997,231 variants to a maximum absolute difference of 2.22 × 10⁻¹⁶. The packaged and direct original "
                 "WHRadjBMI fits yielded identical coefficients, standard errors and P values across 40 deposited cell-type "
                 "labels. Of these, 26 could be matched to Table S1 (11 KOBS, 6 CRYO and 9 RYSA). "
                 f"At the published 108-test Bonferroni threshold, {decisions} of 26 significance decisions and {signs} of 26 coefficient signs agreed. "
                 "Adipocytes ranked first and passed correction in all three cohorts in both analyses. "
                 f"The largest absolute difference from a published one-sided P value was {maximum_p_difference:.3g}. "
                 + STUDY_LIMITS + " [Commands](cellect/WORKFLOW.md) · [Genome-wide check](cellect/NATIVE-GENOME.json) · "
                 "[P192 results and remaining inputs](cellect/P192.md)")
    title, census, rest = text.split("\n\n", 2)
    return "\n\n".join((title, census, paragraph, rest))


def transition(cache):
    before = {n: baseline(n) for n in [*META, SUMS, prior.REGISTRY, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    item, = [t for t in tools if t["id"] == "cellect"]
    definition, = [t for t in registry if t["id"] == "cellect"]
    sources = roles(papers, re.compile(definition["pattern"], re.I), cache)
    require(definition["current_coverage"] == item["implementation_status"] == "missing" and
            set(item["papers"]) == set(sources) == {"P192"}, "CELLECT prior coverage differs")
    jar, candidate = technical_evidence()
    comparisons = study_evidence(jar, candidate)

    definition.update(current_coverage="native-subset-validated", existing_source=ENTRY, coverage_note=SCOPE)
    item.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, validation_note="Check the published study comparison and documented unresolved inputs.",
                current_documentation="docs/" + GUIDE, current_qualification=DIR + "NATIVE-GENOME.json",
                source_role_qualification=SOURCE, original_component_qualification=DIR + "ORIGINAL-PACKAGED.json",
                study_qualification=DIR + "P192-QUALIFICATION.json", public_CLI_available=True, global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                original_component_family_credit=0,
                original_component_commands=["cellect annotate --backend original", "cellect ld-scores", "cellect prioritize"])
    source = sources["P192"]
    paper, = [p for p in papers if p["paper_id"] == "P192"]
    observation, = [o for o in paper["tools"] if o["tool_id"] == "cellect"]
    review, = [r for r in ledger["reviews"] if r["tool_id"] == "cellect" and r["pmcid"] == paper["pmcid"]]
    for obj in (observation, review):
        require(obj["evidence_paragraph_sha256"] == source["primary"]["paragraph_sha256"], "Reviewed P192 source changed")
        obj.update(use_summary=source["use_summary"], analysis_role=source["role"], implementation_scope_note=SCOPE,
                   current_implementation_qualification=DIR + "BUILD.json",
                   source_role_qualification=dict(record=SOURCE, attribution="study methods"))
    expected = totals()
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, implementation_status_counts=dict(statuses), cellect_qualification=DIR + "BUILD.json")
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
                                              including_existing_adapters=expected["scoped_families"] + statuses["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated census differs")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY], [papers, tools, summary, ledger, registry])}
    after[SOURCE] = encode(dict(checked_papers=len(papers), jar_sha256=jar, roles=sources, upstream_release_commit=RELEASE,
                                chromosome_ld_score_jar_sha256=candidate, gene_mapping_jar_sha256=record("GENE-MAPPING")["jar_sha256"],
                                implemented_study_trait="WHRadjBMI", study_qualification=DIR + "P192-QUALIFICATION.json"))
    census = (f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · "
              f"{expected['missing_labels']} missing labels")
    notice = ("CELLECT cell-type prioritization from GWAS", census, SCOPE, WARNINGS, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, sources)], None, notice))
    after[HANDOVER] = handover(before[HANDOVER].decode(), comparisons).encode()
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
