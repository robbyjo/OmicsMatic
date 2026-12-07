"""Publish the qualified P076 BridgePRS operations in the fixed paper and tool catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path

import meta_saige_catalog as prior
from bridgeprs_source_roles import audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "b4b612fd80b7bbb044d66e35025f8d1f16da9271"
SCIENCE = "365b444304f74b2f827857a3539257e947a80fe0"
DIR = "docs/literature/bridgeprs/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/BridgePrsCli.java"
GUIDE = "literature/bridgeprs/README.md"
NOTICE = "bridgeprs-notice"
NATIVE = ["bridgeprs fit-locus", "bridgeprs transfer-locus", "bridgeprs score-weights"]
UPSTREAM = ["bridgeprs run"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P076": "BridgePRS trained locus-level effects in a discovery GWAS and updated them with a target-ancestry GWAS. The authors evaluated predictions in simulations and in UK Biobank and BioMe across African, South Asian and East Asian ancestry groups."}
DETAIL = ("BridgePRS estimates cross-ancestry polygenic scores. Native Java fits a locus, transfers a fitted posterior to a target population and scores autosomal diploid PLINK genotypes with deposited weights. "
          "The Linux adapter runs the original two-population workflow using the article’s release 0.1 or the November 2023 revision.")
NOTES = {"P076": "The 51 deposited models produced 127,704 chromosome 22 scores in 2,504 public 1000 Genomes samples. Java scores matched the independently computed allele-count scores. The paper’s phenotype predictions use separate UK Biobank and BioMe cohorts. The 308 published figure points and 24 box medians were checked separately. P177 and P224 cite BridgePRS as background."}
ACTION = ("Provide allele-aligned LD or matching genotypes for locus fitting and transfer. Inspect variant coverage and effect-allele mismatch counts before interpreting new scores. "
          "For the original workflow supply GWAS summaries, LD and scoring genotypes, and phenotype files for both populations. SKIP3 identifies missing inputs or software. FAIL2 identifies invalid inputs, runtime errors or incomplete products.")
NEXT = ("**Next priority is MAGMA.Celltyping (P035).** The 14-disorder psychiatric GWAS names wrapper version 2.0.15. The project already has a standalone MAGMA adapter. "
        "The paper’s Supplementary Tables 48 and 49 contain the separate MAGMA and EWCE cell-type results for comparison. "
        "[Paper and supplementary tables](https://www.nature.com/articles/s41586-025-09820-3) · [Package and examples](https://neurogenomics.github.io/MAGMA_Celltyping/)")

def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1, missing_labels=old["missing_labels"] - 1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old, new in [("**341 tool families**", "**342 tool families**"), ("106 native Java", "107 native Java"),
                     ("217 missing labels", "216 missing labels"), ("meta-saige/REGISTRY.json", "bridgeprs/REGISTRY.json")]:
        require(intro.count(old) == 1, "Previous handover count differs")
        intro = intro.replace(old, new)
    prior_next, = (s for s in sections if s.startswith("**Next priority is BridgePRS"))
    old_eta, = (s for s in sections if s.startswith("**Estimated time for the remaining 217"))
    eta = old_eta.replace("217", "216").replace("205 occur", "204 occur")
    other = [s for s in sections if s.startswith(("**Other candidates.", "**Higher-use vendor tools."))]
    historical = [s for s in sections if s not in [prior_next, old_eta, *other]]
    detail = DETAIL + " Four pairs of direct and packaged continuous and binary runs produced 13,090 identical scientific files after decompression. Each fitted model was evaluated on 1,000 held-out example samples. [Commands](bridgeprs/README.md) · [Original workflow](bridgeprs/ADAPTER.md) · [Study comparisons](bridgeprs/PAPERS.md)"
    return "\n\n".join([title, intro, detail, NOTES["P076"], ACTION, NEXT, *other, eta, *historical]).encode()


EVIDENCE = ["BUILD.json", "SOURCE-ROLES.json", "NATIVE-LOCUS.json", "NATIVE-SCORING.json", "ADAPTER-DIAGNOSTICS.json",
            "ORIGINAL-RUNTIME.json", "ORIGINAL-REFERENCES.json", "ORIGINAL-COMPARISON.json", "STUDY-FIGURES.json",
            "STUDY-MODELS.json", "STUDY-SCORES.json", "STUDY-PACKAGED.json", "STUDY-REFERENCES.json"]


def qualify():
    data, hashes = {}, {}
    for name in EVIDENCE:
        encoded = raw_git(SCIENCE, DIR + name)
        require(encoded == (ROOT / DIR / name).read_bytes(), "Published evidence differs: " + name)
        data[name], hashes[name] = json.loads(encoded), sha(encoded)
    build = data["BUILD.json"]
    require(build["status"] == "PASS" and build["passed"] == sum(map(len, build["tests"].values())) == 14 and
            build["packaged_help_exit"] == 0 and "org/jlinalg/cli/BridgePrsCli.class" in build["package_entry_sha256"], "Packaged commands or focused tests differ")
    for path, digest in build["source_git_blob_sha256"].items():
        require(sha(raw_git(build["tested_implementation_commit"], path)) == digest, "Implementation changed: " + path)
    package = build["jar_sha256"]
    check_native_and_adapter(data, package)
    check_study(data, package)
    check_original(data, package)
    return dict(evidence_commit=SCIENCE, evidence_sha256=hashes, jar_sha256=package, jar_bytes=build["jar_bytes"],
                source_commit=build["tested_implementation_commit"], public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def check_native_and_adapter(data, package):
    native = data["NATIVE-LOCUS.json"]
    require(native["jar_sha256"] == package and native["source_loci"] == 172 and native["target_loci"] == 165 and
            native["cli_invocations"] == 382 and max(native["maximum_absolute_difference"].values()) <= native["tolerance"] == 1e-11,
            "Native locus comparisons differ")
    controls = data["NATIVE-SCORING.json"]
    require(controls["jar_sha256"] == package and set(controls["cases"]) == {"missing-founders", "mixed"} and
            all(r["founders"] == 56 and r["people"] == 64 for r in controls["cases"].values()), "Native scoring controls differ")
    diag = data["ADAPTER-DIAGNOSTICS.json"]
    require(diag["status"] == "PASS" and diag["jar_sha256"] == package and
            Counter(r["exit_code"] for r in diag["cases"].values()) == {2: 7, 3: 6} and
            diag["cases"]["invalid-snp-header"]["retained_partial_tree"] and
            all(r["recovery_visible"] and not r["admitted_model"] for r in diag["cases"].values()), "Adapter diagnostics differ")


def check_study(data, package):
    study = data["STUDY-PACKAGED.json"]
    require(study["status"] == "PASS" and study["jar_sha256"] == package and study["full_and_strict_score_files_identical"] and
            all(q["scores"] == 127704 for q in study["per_input_panel"].values()), "Packaged deposited-model scores differ")
    oracle = data["STUDY-SCORES.json"]
    require(oracle["status"] == "PASS" and (oracle["individuals"], oracle["models"], oracle["scores"]) == (2504, 51, 127704) and
            oracle["all_partial_chromosome22"] and all(m["original_used_ids_match"] for m in oracle["per_model"]), "Independent VCF score comparison differs")
    figures, models = data["STUDY-FIGURES.json"], data["STUDY-MODELS.json"]
    require(figures["status"] == "PASS" and figures["marker_ordinates_read"] == 308 and figures["box_medians_read"] == 24 and
            figures["maximum_difference_across_rendered_medians"] < 3e-5 and len(models["inventory"]) == 51 and models["selected_union"] == 48247,
            "Study figure and model comparison differs")
    refs = data["STUDY-REFERENCES.json"]
    require(refs["count"] == len(refs["objects"]) == 64 and all(r["generation"] and r["full_readback"] for r in refs["objects"]) and
            sum(r["bytes"] for r in refs["objects"]) == refs["bytes"], "Study reference generation checks differ")


def check_original(data, package):
    version, snapshot = "fc7eb56a30aaee2d45c4fc3f0a8e5ee45105576b", "e441bccdc5b831b9e32796933ade05acd3c55e99"
    runtimes = data["ORIGINAL-RUNTIME.json"]
    require(runtimes["status"] == "PASS" and runtimes["shared_complete_example_identity"] and runtimes["fresh_paper_runtime_and_data_restore_verified"] and
            {k: v["source_commit"] for k,v in runtimes["releases"].items()} == {"0.1": version, "2023-11-13": snapshot}, "Original source restore differs")
    refs = data["ORIGINAL-REFERENCES.json"]
    require(refs["paper_release"] == version and refs["november_revision"] == snapshot and len(refs["files"]) == 5 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in refs["files"].values()), "Original release copy differs")
    checks = data["ORIGINAL-COMPARISON.json"]
    require(checks["status"] == "PASS" and checks["included_packaged"] and checks["packaged_jar_sha256"] == package and
            set(checks["runs"]) == {"paper-continuous", "paper-binary", "direct-continuous", "direct-binary"} and
            checks["seed"] == 25176 and checks["cores"] == 2, "Full original workflow comparisons differ")
    require(sum(r["packaged"]["files"] for r in checks["runs"].values()) == 13090, "Scientific output total differs")
    for name, r in checks["runs"].items():
        compared = r["packaged"]
        require(compared["status"] == "PASS" and compared["files"] == compared["packaged_files"] == compared["identical_uncompressed_files"] and
                r["original_warnings"] == r["packaged_warnings"] and
                r["validation_samples"] == 1000 and r["matched_phenotype_and_id"] and
                r["finite_snp_effects"] == r["snp_weight_rows"] > 0 and
                max(m["absolute_difference"] for m in r["performance"].values()) < 2e-10,
                "Original clumping, models, effects or held-out predictions differ: " + name)

def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous snapshot differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = audit(cache)
    require(record == json.loads((ROOT / SOURCE).read_bytes()), "Corpus source hashes or citations differ")
    scope = qualify()
    item, = [r for r in tools if r["id"] == "bridgeprs"]
    provider, = [r for r in registry if r["id"] == "bridgeprs"]
    require(item["papers"] == ["P076"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous BridgePRS coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P076"]
    src = record["applied"]["P076"]
    primary, = [r for r in src["evidence"] if r["paragraph_index"] == 6]
    matching = [r for r in paper["tools"] if r["tool_id"] == "bridgeprs"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "bridgeprs"]
    require(paper["xml_sha256"] == src["xml_sha256"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["paragraph_sha256"] for r in matching + reviewed), "P076 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P076"], implementation_scope_note=NOTES["P076"],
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 204, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, bridgeprs_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "bridgeprs"] == [x for x in old if x[key] != "bridgeprs"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "bridgeprs"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P076"],
                 citation_only_papers=["P177", "P224"], new_observations=0, quantitatively_checked_papers=["P076"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("BridgePRS cross-ancestry polygenic scores", counts, DETAIL + " P076 " + NOTES["P076"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "BridgePRS", notice))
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
