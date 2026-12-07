"""Admit P131 GSA-MiXeR 2.1.1 enrichment methods to the fixed, reviewed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import mixer_catalog as prior
from gsa_mixer.study_roles import main as audit_roles
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "9231c9b650b027088c4779a6c2e11a45e17747fd"
SCIENCE = "52aa4f5578511654488211dbe8049c2afa9bf7fa"
DIR = "docs/literature/gsa-mixer/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/GsaMixerCli.java"
GUIDE = "literature/gsa-mixer/README.md"
NOTICE = "gsa-mixer-notice"
NATIVE = ["gsa-mixer partition", "gsa-mixer report", "gsa-mixer select"]
UPSTREAM = ["gsa-mixer split", "gsa-mixer prepare-ld", "gsa-mixer baseline", "gsa-mixer full", "gsa-mixer magma"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P131": "Applied GSA-MiXeR 2.1.1 to four disease–MDD factors and MDD alone. Estimated heritability and fold enrichment of GO/SynGO and ATC gene sets, screened exploratory results on positive AIC difference and enrichment above one, and compared them with a Bonferroni MAGMA screen."}
DETAIL = ("GSA-MiXeR estimates partitioned gene-set heritability and enrichment from GWAS summary statistics, LD and gene annotations. "
          "The original workflow splits summary data by chromosome, packs LD, fits baseline and full models, and runs MAGMA 1.10 competitive gene-set tests. "
          "Native Java partitions SNP heritability by gene set, reconstructs the original ST5/ST7/ST9 reports and applies P131’s exploratory and MAGMA criteria.")
NOTES = {"P131": "Of 665 published exploratory rows, 655 match both stated criteria using the printed values. Ten report enrichment below one. The paper lists 50 conservative results and six trait–set pairs appear in both lists. The 715 displayed enrichment ratios agree with the rounded heritability fractions. Reanalysis of four factors on chromosomes 21 and 22 tested three open GOA sets. None passed either its positive-AIC or MAGMA Bonferroni screen."}
ACTION = ("Keep the baseline JSON and its per-SNP table together, and use matching chromosome and reference SNP order. Read gene-set standard errors and the original logs. "
          "Use the actual number of MAGMA tests for multiple-testing correction. The study did not release every hypothesis-family size. Check the 10 exploratory rows with enrichment below one against the stated rule. "
          "The regional GOA memberships and regional MAGMA background define the scope of the reruns. DrugBank ATC membership requires separate access. P035 uses ordinary MiXeR for genetic overlap. "
          "SKIP3 identifies unavailable inputs or runtime dependencies. FAIL2 identifies invalid data, incomplete outputs or original-stage failures. Restore or correct the named item and use a new output directory.")
NEXT = ("**Next priority is ashr (P244).** Its GPL-licensed adaptive shrinkage methods estimate posterior sign probabilities and local false-sign rates from effects and standard errors. The AJHG authors provide the platelet figure code, factor loadings, enrichment results and Supplementary Tables S10–S11. Reconstruct the Fisher log odds ratios and standard errors from public inputs and compare with Figure S20. The figure script refers to two intermediate result tables on the authors’ private scratch system. "
        "[Original R package](https://cran.r-project.org/package=ashr) · [Platelet analysis code](https://github.com/aomdahl/gleanr_workflow/blob/bbda8297ed2e26d11cbdb71ade1641f3989cbf31/manuscript_analyses/figure_scripts/Fig4EF_S18-S20_platelet_factor_enrichments.Rmd) · [Deposited results](https://doi.org/10.5281/zenodo.15190916)")

def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1, missing_labels=old["missing_labels"] - 1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old, new in [("**345 tool families**", "**346 tool families**"), ("110 native Java", "111 native Java"),
                     ("213 missing labels", "212 missing labels"), ("mixer/REGISTRY.json", "gsa-mixer/REGISTRY.json")]:
        require(intro.count(old) == 1, "Previous handover count differs")
        intro = intro.replace(old, new)
    prior_next, = (s for s in sections if s.startswith("**Next priority is GSA-MiXeR"))
    old_eta, = (s for s in sections if s.startswith("**Estimated time for the remaining 213"))
    eta = old_eta.replace("213", "212").replace("201 occur", "200 occur")
    other = [s for s in sections if s.startswith(("**Other candidates.", "**Higher-use vendor tools."))]
    historical = [s for s in sections if s not in [prior_next, old_eta, *other]]
    detail = DETAIL + " Java matched the released schizophrenia workbook across 7,344 cells. The four regional P131 MAGMA runs matched all 16 independently generated files, covering 2,516 gene tests and 12 set tests. [Native methods](gsa-mixer/NATIVE.md) · [Original workflow](gsa-mixer/ADAPTER.md) · [Study comparisons](gsa-mixer/PAPERS.md)"
    return "\n\n".join([title, intro, detail, NOTES["P131"], ACTION, NEXT, *other, eta, *historical]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        output = Path(scratch) / "roles.json"
        audit_roles(cache, output)
        return json.loads(output.read_bytes())


def qualify():
    names = ["BUILD.json","SOURCE-ROLES.json","ADAPTER-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","ORIGINAL-PREPARED-LD.json","ORIGINAL-REFERENCES.json","ORIGINAL-COMPARISON.json",
             "NATIVE-PARTITION.json","NATIVE-REPORT.json","NATIVE-RETENTION.json","STUDY-TABLES.json","STUDY-ANNOTATIONS.json","STUDY-FACTORS.json","STUDY-REGIONAL.json",
             "STUDY-NATIVE-SELECT.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","STUDY-MAGMA.json","STUDY-MAGMA-RETENTION.json"]
    data, hashes = {}, {}
    for name in names:
        raw = raw_git(SCIENCE, DIR + name)
        require(raw == (ROOT / DIR / name).read_bytes().replace(b"\r\n", b"\n"), "Published evidence differs: " + name)
        data[name], hashes[name] = json.loads(raw), sha(raw)
    build = data["BUILD.json"]
    jar, release = build["jar_sha256"], "ab28c098d5394b1c95c0f3494915da4e825e0d3e"
    require(build["status"] == "PASS" and build["tests_passed"] == len(build["tests"]) == 12 and build["packaged_help_exit"] == 0 and
            build["jar_bytes"] == 252261050 and jar == "c3bb8aee8eabf469f2794df37b0cea678702273f4b6223a0f5e5ada993f3b92f",
            "Packaged test or dispatch evidence changed")
    for path, digest in build["source_sha256"].items():
        require(sha(raw_git(build["implementation_commit"], path)) == digest, "Tested source differs: " + path)
    source = data["SOURCE-ROLES.json"]
    require(source["direct_applications"] == ["P131"] and source["source_roles"]["P035"]["role"] == "related" and
            source["source_roles"]["P113"]["role"] == "unrelated" and source["articles_checked"] == 250, "Source attribution differs")
    runtime = data["ORIGINAL-RUNTIME.json"]
    require(runtime["status"] == "PASS" and runtime["release"] == "2.1.1" and runtime["source_commit"] == release and
            runtime["manifest_sha256"] == "40044493c0939aa983f3740991ecc5c59c2f81274bb15ed2d97fea44a0a9fbc3" and
            runtime["programs"]["lib/libbgmg.so"] == "e53719b3ef26ea82f5a65a19a4545002d806a362f16f3b3b71986caba09411b3", "Original release differs")
    refs = data["ORIGINAL-REFERENCES.json"]
    packed = data["ORIGINAL-PREPARED-LD.json"]
    study_refs = data["STUDY-REFERENCES.json"]
    require(refs["status"] == packed["status"] == study_refs["status"] == "PASS" and len(refs["files"]) == 41 and len(packed["files"]) == 2 and
            refs["bytes"] == sum(o["bytes"] for o in refs["files"]) == 166422723 and
            [o["path"] for o in refs["files"] if o.get("restore_from_upstream_only")] == ["toy/go-file-geneset.csv"] and
            all(o["generation"] and o["full_generation_readback_verified"] for o in refs["files"] + packed["files"] if not o.get("restore_from_upstream_only")) and
            study_refs["count"] == len(study_refs["objects"]) == 7 and study_refs["bytes"] == 48090587 and
            all(o["generation"] and o["full_readback"] for o in study_refs["objects"]), "Reusable reference restoration differs")
    diagnostics = data["ADAPTER-DIAGNOSTICS.json"]
    split = diagnostics["cases"]["tutorial-chromosome-split"]
    require(diagnostics["status"] == "PASS" and diagnostics["jar_sha256"] == jar and diagnostics["source_commit"] == release and
            Counter(v["exit_code"] for v in diagnostics["cases"].values()) == {0:1,2:6,3:6} and split["existing_output_protected"] and
            [split["chromosomes"][k]["rows"] for k in ("21","22")] == [17206,17752] and
            all(v["all_columns_byte_identical"] for v in split["chromosomes"].values()), "Packaged diagnostic or scientific split changed")
    original = data["ORIGINAL-COMPARISON.json"]
    mag = original["magma"]
    require(original["status"] == "PASS" and original["jar_sha256"] == jar and original["source_commit"] == release and original["fixture_samples"] == 503 and
            len(original["upstream_test_models"]) == 5 and [m["adam_epochs"] for m in original["default_workflow_models"].values()] == [100,100] and
            all(t["source_variants"] == 34958 for t in original["traits"].values()) and original["annotation_rows"] == 6 and
            all(c["rows"] == 283 and c["source_memberships"] == 370 for c in original["gene_set_algebra"].values()) and
            (mag["source_sets"],mag["tested_sets"],mag["omitted_single_gene_sets"]) == (271,70,201), "Original tutorial or default scientific outputs differ")
    partition = data["NATIVE-PARTITION.json"]
    require(partition["status"] == "PASS" and partition["jar_sha256"] == jar and partition["original_tutorial"]["matching_GO_categories"] == 283 and
            len(partition["p131_regional_fits"]) == 4 and all(x["matching_GO_categories"] == 640 and x["variants"] == 279835 for x in partition["p131_regional_fits"]) and
            all(x["disagreements"] == 0 for r in [partition["original_tutorial"], *partition["p131_regional_fits"]] for x in r["statistics"].values()) and
            partition["tutorial_summary"]["enrich"]["maximum_absolute_difference"] == 0 and partition["p131_summary"]["enrich"]["values"] == 2560,
            "Native partition, enrichment or uncertainty comparison differs")
    report = data["NATIVE-REPORT.json"]
    require(report["status"] == "PASS" and report["jar_sha256"] == jar and
            all(sum(t["data_cells"] for t in report[k].values()) == 7344 and
                all(t["cell_disagreements"] == t["order_disagreements"] == 0 for t in report[k].values())
                for k in ("released_workbook_vs_java","regenerated_original_vs_java")), "Original schizophrenia workbook comparison differs")
    tables = data["STUDY-TABLES.json"]
    require((tables["exploratory_reported"],tables["positive_reported_aic"],tables["strict_exploratory_from_printed_values"],len(tables["depleted_published_exploratory"])) == (665,665,655,10)
            and tables["conservative_reported"] == 50 and len(tables["observed_in_both_publications"]) == 6 and
            tables["delta_aic_compatible_with_rounded_loglik_and_integer_df"] == 665 and tables["fold_enrichment_compatible_with_rounded_h2_fractions"] == 715,
            "P131 printed tables differ")
    selection = data["STUDY-NATIVE-SELECT.json"]
    comparisons = selection["comparisons"]
    require(selection["status"] == "PASS" and selection["jar_sha256"] == jar and
            comparisons["exploratory"]["selected"]["exploratory"] == 655 and comparisons["conservative-unassessed"]["unassessed"]["magma_prefilter"] == 50 and
            comparisons["conservative-GO-example-denominator"]["selected"]["magma_prefilter"] == 42 and
            comparisons["regional-GOA"]["decisions_compared"] == 60, "Paper thresholds or missing-family handling differ")
    annotations = data["STUDY-ANNOTATIONS.json"]
    regional = data["STUDY-REGIONAL.json"]
    factors = data["STUDY-FACTORS.json"]
    require(annotations["fit_coding_genes"] == 635 and sorted(v["matched_coding_genes_chr21_22"] for v in annotations["groups"]) == [0,0,1,2,33,41] and
            regional["status"] == "PASS" and set(factors) == set(regional["traits"]) and len(factors) == 4 and
            all(t["raw_enrichment_rows"] == 640 and t["regional_reference_snps"] == 279835 for t in regional["traits"].values()) and
            (regional["unweighted_rows"],regional["positive_aic"],regional["magma_prefilter"]) == (12,0,0), "Regional fits or open GOA terms differ")
    m = data["STUDY-MAGMA.json"]
    require(m["status"] == "PASS" and m["jar_sha256"] == jar and (m["gene_tests"],m["competitive_tests"]) == (2516,12) and
            max(m["significant_in_three_test_regional_family"].values()) == 0 and
            sum(v["exact_file"] for f in m["factor_results"].values() for v in f["compared"].values()) == 16,
            "P131 regional MAGMA results differ")
    native_files = data["NATIVE-RETENTION.json"]
    study_files = data["STUDY-PRIVATE-RETENTION.json"]
    magma_files = data["STUDY-MAGMA-RETENTION.json"]
    require(native_files["status"] == study_files["status"] == magma_files["status"] == "PASS" and native_files["private_files_verified"] == 16 and
            study_files["verified_files"] == 68 and study_files["full_private_readback"] and magma_files["verified_files"] == 48 and
            magma_files["compressed_bytes"] == 1904906 and magma_files["full_readback_verified"], "Study retention readbacks differ")
    return dict(evidence_commit=SCIENCE, evidence_sha256=hashes, jar_sha256=jar, jar_bytes=build["jar_bytes"],
                source_commit=build["implementation_commit"], public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "gsa-mixer"]
    provider, = [r for r in registry if r["id"] == "gsa-mixer"]
    require(item["papers"] == ["P131"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous GSA-MiXeR coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P131"]
    src = record["source_roles"]["P131"]
    primary, = [r for r in src["evidence"] if r["paragraph_index"] == 44]
    matching = [r for r in paper["tools"] if r["tool_id"] == "gsa-mixer"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "gsa-mixer"]
    require(paper["xml_sha256"] == src["xml_sha256"] and paper["pmcid"] == src["pmcid"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["paragraph_sha256"] for r in matching + reviewed), "P131 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P131"], implementation_scope_note=NOTES["P131"],
                 source_role_qualification=dict(record=SOURCE, role=src["role"], reported_version="2.1.1",
                                                methods_paragraphs=[44], results_paragraph=15))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 200, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, gsa_mixer_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "gsa-mixer"] == [x for x in old if x[key] != "gsa-mixer"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "gsa-mixer"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P131"],
                 related_genetic_overlap_model_papers=["P035"], unrelated_matches=["P113"], new_observations=0, quantitatively_checked_papers=["P131"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("GSA-MiXeR gene-set heritability and enrichment", counts, DETAIL + " P131 " + NOTES["P131"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "GSA-MiXeR", notice))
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
