"""Refresh the frozen 250-paper catalog from the verified dupradar package and study comparisons."""
import argparse
from collections import Counter
import hashlib
import json

import bowtie1_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "5f2430dd9f2975f809ac4f18e9b44551f8956984"
STUDY = "adaaa0ed01850d6ae318956f8aa053cf245567a0"
TOOL = "dupradar"
DIR = "docs/literature/dupradar/"
REGISTRY, SCOPE, ROLES = (DIR + name for name in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/DupRadarCli.java"
GUIDE, NOTICE = "literature/dupradar/PAPERS.md", "dupradar-notice"
NATIVE = ["dupradar rates", "dupradar fit", "dupradar expression-bins"]
UPSTREAM = ["dupradar analyze-original"]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
DETAIL = ("Java reconstructs per-gene duplication rates and expression from four count sets, fits the "
          "original unit-weight binomial model and summarizes the distribution by expression. The original "
          "adapter counts a duplicate-marked BAM against its gene annotation and can run the source fit and plot.")
NOTE = ("P182 jointly names Picard and dupRadar for duplicate processing of cartilage RNA-seq. "
        "Supplementary Figure S3 labels its PCA covariate Duplication_pct_picard_dupradar. Figure S1 "
        "uses a separate fastp duplication percentage. The exact dupRadar function and release are unspecified.")
ACTION = ("Supply a duplicate-marked BAM, matching GTF, strand setting and paired-end convention, or four "
          "compatible count sets with the original mapped-library denominators. Zero-count rates are NaN. "
          "Check WARNINGS.md for an unestimable or nonconverged fit. SKIP3 identifies unavailable inputs "
          "or an absent R package; FAIL2 identifies invalid inputs or an original execution failure. "
          "The authors' clinical RNA-seq alignments require controlled access.")


def totals():
    n = previous.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1,
                missing_labels=n["missing_labels"] - 1)


def handover(raw, qualification):
    blocks = raw.decode().split("\n\n")
    blocks[0] = "# Omics toolbox handover, 2026-12-10"
    for old, new in [("**410 tool families**","**411 tool families**"),("160 native","161 native"),
                     ("169 missing labels","168 missing labels"),("bowtie1/REGISTRY.json","dupradar/REGISTRY.json")]:
        require(old in blocks[1], "Predecessor handover changed at " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    i = next(i for i, text in enumerate(blocks) if text.startswith("**Next feasible RNA-seq priority is dupRadar"))
    tail = blocks[i].index("BCLConvert (three studies)")
    blocks[i] = ("**Next feasible priority is biobambam2 (P056).** Qualify release 2.0.79 for the paper's "
                 "clipping and duplicate-marking steps against suitable public alignments. "
                 "[Original release](https://github.com/gt1/biobambam2/releases/tag/2.0.79-release-20171006114010). "
                 + blocks[i][tail:])
    info = [DETAIL + " [Commands and study comparison](dupradar/PAPERS.md)",
            qualification + " [Public inputs and comparison limits](dupradar/PAPERS.md)",
            ACTION + " [Count and model definitions](dupradar/NATIVE.md)"]
    return "\n\n".join(blocks[:2] + info + blocks[2:]).encode()


def transition(study):
    paths = [*META, SUMS, HANDOVER, previous.REGISTRY]
    before = {path: raw_git(BASE, path) for path in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[path]) for path in
                                               [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Invalid predecessor census")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    scope, qualification = evidence(study)
    tool, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    paper, = [p for p in papers if p["paper_id"] == "P182"]
    use, = [u for u in paper["tools"] if u["tool_id"] == TOOL]
    review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
    require(tool["papers"] == ["P182"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "dupradar coverage or paper census changed")
    require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] ==
            "519f224c8489e92e951812f943dfe4087329c8e8fff25bdb3bc55c6660c2f382", "P182 source paragraph changed")
    for target in (use, review):
        target["implementation_scope_note"] = NOTE
        target.setdefault("source_role_qualification", {}).update(method_review=ROLES, source_method=use["analysis_role"])
    for row in (tool, provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    require(tool["source_role_qualification"] == "docs/literature/isotwas/SOURCE-ROLES.json", "Previous P182 role missing")
    tool["prior_source_role_qualification"] = tool["source_role_qualification"]
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, study_validation_note=qualification, current_documentation="docs/"+GUIDE,
                public_commands=PUBLIC, native_commands=NATIVE, upstream_commands=UPSTREAM, current_qualification=SCOPE,
                public_CLI_available=True, project_adapter_available=True, global_CLI_dispatch_available=True,
                source_role_qualification=ROLES, source_roles_reviewed=1, paper_role_coverage={"P182":NOTE},
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n, counts = totals(), Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, dupradar_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
            including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    correction = reconcile_named_coverage(tools, registry)
    require(not any(correction["provider_fields_corrected"].values()) and
            validate(papers, tools, summary, ledger, registry)==n, "Invalid catalog transition")
    for rows, old, field in [(tools,json.loads(before[META[1]]),"id"),
                             (registry,json.loads(before[previous.REGISTRY]),"id"),
                             (ledger["reviews"],json.loads(before[META[7]])["reviews"],"tool_id")]:
        require([r for r in rows if r[field] != TOOL] == [r for r in old if r[field] != TOOL], "Unrelated record changed")
    prior_papers = json.loads(before[META[0]])
    require([r for r in papers if r["paper_id"] != "P182"] == [r for r in prior_papers if r["paper_id"] != "P182"],
            "Unrelated paper changed")
    prior = next(r for r in prior_papers if r["paper_id"] == "P182")
    require(dict(paper,tools=[u for u in paper["tools"] if u["tool_id"] != TOOL]) ==
            dict(prior,tools=[u for u in prior["tools"] if u["tool_id"] != TOOL]), "Unrelated P182 field changed")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=["P182"],
                 new_observations=0, direct_uses=1, paper_notes={"P182":NOTE}, implementation_scope=DETAIL,
                 required_actions=ACTION, covered_families=[TOOL], qualified_family_credit=1,
                 new_native_family_credit=1,new_upstream_family_credit=0,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after = {p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY], [papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER] = handover(before[HANDOVER], qualification)
    headline = "250 papers · 600 named tools · 411 validated families (161 native, 250 upstream) · 3,075 reviewed observations · 0 pending · 168 missing labels"
    notice = ("dupRadar for expression-dependent RNA-seq duplication",headline,DETAIL+" "+qualification,ACTION,GUIDE,NOTICE,previous.NOTICE)
    methods = {"P182":{"use_summary":use["use_summary"],"primary":{"section":use["evidence_section"]}}}
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,methods)],None,notice))
    update_checksums(before, after)
    return before, after


def evidence(study):
    require(study and len(study) == 40, "Supply the immutable published package and scientific evidence commit")
    hashes = {}
    def document(name):
        content = raw_git(study, DIR + name)
        hashes[name] = hashlib.sha256(content).hexdigest()
        return json.loads(content) if name.endswith(".json") else content

    build = document("BUILD-FINAL.json")
    jar = build["jar_sha256"]
    require(len(jar) == 64 and build["status"] == "PASS", "Final native and original package is unverified")
    for name, expected in build["source_sha256_lf"].items():
        require(hashlib.sha256(raw_git(study,name).replace(b"\r\n",b"\n")).hexdigest() == expected,
                "Packaged source differs: " + name)
    roles = document("SOURCE-ROLES.json")
    role = roles["papers"]["P182"]
    require(roles["status"] == "PASS" and roles["frozen_papers"] == 250 and roles["direct_uses"] == 1 and
            set(roles["papers"]) == {"P182"} and role["pmcid"] == "PMC11639091" and
            role["doi"] == "10.1016/j.ajhg.2024.10.019" and role["version"] is None and
            role["primary"]["sha256"] == "519f224c8489e92e951812f943dfe4087329c8e8fff25bdb3bc55c6660c2f382",
            "P182 source attribution or edition changed")
    native = document("NATIVE-FINAL.json")
    require(native["status"] == "PASS" and native["jar_sha256"] == jar and
            len(native["measured_counts"]) == 6 and len(native["glm_controls"]) == 20 and
            {r["edition"] for r in native["measured_counts"]} == {"1.36.0","1.44.0"} and
            all(r["genes"] == 6 and r["max_scaled_rate_error"] < 2e-13 for r in native["measured_counts"]) and
            sum(r["original_fit_estimable"] for r in native["measured_counts"]) == 4 and
            sum(r["fit_estimable"] for r in native["glm_controls"]) == 16, "Native rates or fits incomplete")
    require(sum(r["compared_numeric_fields"] for r in native["measured_counts"]) == 468 and
            sum(r["undefined_rate_fields"] for r in native["measured_counts"]) == 46 and
            sum(r.get("ordered_fitted_fields", 0) for r in native["glm_controls"]) == 206970 and
            all(r["max_scaled_rate_error"] == 0 for r in native["measured_counts"]) and
            all(r["max_scaled_model_error"] < 1e-12 for r in native["glm_controls"]
                if r.get("converged") and not r.get("raw_boundary_iterate")), "Native numerical controls changed")
    compat = document("SNAPATAC-FINAL.json")
    require(compat["status"] == "PASS" and compat["jar_sha256"] == jar and "links.tsv" in compat["identical_outputs"]
            and len(compat["identical_aliased_failure_warning_sha256"]) == 64, "SnapATAC behavior changed")
    bins = document("EXPRESSION-FINAL.json")
    require(bins["status"] == "PASS" and bins["jar_sha256"] == jar and
            {(r["dupRadar"],r["sample"]) for r in bins["cases"]} == {(v,n) for v in ("1.36.0","1.44.0") for n in ("dm","dm.bad")} and
            sum(r["comparisons"]["bins.tsv"]["rows"] for r in bins["cases"]) == 80 and
            sum(r["comparisons"]["members.tsv"]["rows"] for r in bins["cases"]) == 92908 and
            all(r["comparisons"]["members.tsv"]["max_absolute_numeric_difference"] == 0 for r in bins["cases"]),
            "Expression-distribution comparison incomplete")
    study_check = document("STUDY-FINAL-COMPARISON.json")
    packages = document("ORIGINAL-REFERENCES.json")["packages"]
    require(len(packages) == 4 and all(r["full_gcs_readback"] and str(r["generation"]).isdigit() and
            r["bytes"] > 0 and len(r["sha256"]) == 64 for r in packages), "Package archives unverified")
    restores = document("ORIGINAL-INSTALLER.json")
    require(restores["status"] == "PASS" and len(restores["restorations"]) == 2, "Original installation unverified")
    original = document("ORIGINAL-FINAL.json")
    require(study_check["status"] == "PASS" and study_check["jar_sha256"] == jar and
            original["status"] == "PASS" and original["jar_sha256"] == jar, "Independent original or study comparison incomplete")
    originals = original["scientific_cases"]
    versions = ("current", "historical")
    require(set(originals) == {prefix + "-s" + str(i) for prefix in versions for i in range(3)} |
            {"compressed-gtf", "unmarked-current", "nonoverlap"} and
            original["previous_and_final_outputs_equal"] is True and
            all(originals[prefix + "-s" + str(i)]["rates"]["maximum_finite_abs_difference"] == 0
                for prefix in versions for i in range(3)), "Complete original counting checks are absent")
    required_codes = {"current-s2-fit": 2, "current-s2-plot": 2, "historical-s2-fit": 2, "historical-s2-plot": 2,
                      "wrong-version": 3, "missing-bam": 3, "bad-bam": 2, "truncated-real-bam": 2}
    require({name: r["exit_code"] for name,r in original["admitted_failure_controls"].items()} == required_codes,
            "Original skip and error diagnostic coverage changed")
    runs = {f"ERR12730{i}" for i in range(6,10)}
    controls = {run + "-marked-s0" for run in runs} | {"ERR127306-marked-s1", "ERR127306-marked-s2",
                                                       "ERR127306-unmarked-s0"}
    inputs = document("STUDY-INPUTS.json")
    require(inputs["status"] == "PASS" and {row["run"] for row in inputs["runs"]} == runs and
            study_check["unique_public_lanes"] == 4 and study_check["cases_per_release"] == 7 and
            set(study_check["per_release"]) == {"1.36.0", "1.44.0"}, "Measured control inputs changed")
    for cases in study_check["per_release"].values():
        require(set(cases) == controls, "Incomplete original and native study-independent controls")
        for name, case in cases.items():
            unmarked = name == "ERR127306-unmarked-s0"
            require(all(case[method]["genes"] == 2244 and case[method]["max_scaled_error"] < 1e-12
                        for method in ("native_rates", "original_rates")) and
                    case["original_fit"]["status"] == ("FAIL2_NONCONVERGED" if unmarked else "PASS") and
                    case["native_fit"]["converged"] is (not unmarked) and
                    (not unmarked or case["original_fit"]["counts_only_recovery"] == "PASS") and
                    case["native_fit"]["max_error_scaled"] < 1e-8 and
                    case["native_fit"]["maximum_fitted_probability_abs_error"] < 1e-10,
                    "Public RNA-seq rates or fits differ from their source reference")
    refs = document("STUDY-REFERENCES.json")
    publication = document("STUDY-PUBLICATION.json")
    require(refs["status"] == "PASS" and refs["complete_generation_readback"] and
            len(refs["verified_members"]) == 6 and refs["exact_object"].rsplit("#",1)[-1].isdigit() and
            len(refs["sha256"]) == 64 and refs["bytes"] > 0, "Measured source archive unverified")
    require(publication["status"] == "PASS" and publication["study"] == "P182" and
            publication["supplementary_figure_S3"]["colour"] == "Duplication_pct_picard_dupradar" and
            publication["supplementary_figure"]["inspected_axis_labels"]["A"] == "Duplication_pct_fastp" and
            publication["study_dupRadar_matrix_or_fit_available_in_inspected_sources"] is False,
            "P182 figure attribution or released data status changed")
    for name in ("PAPERS.md", "NATIVE.md", "ORIGINAL.md", "EXPRESSION-BINS.md"):
        document(name)
    qualification = ("Both tested dupRadar releases and the Java methods were compared on four public HeLa "
                     "RNA-seq lanes using 2,244 chromosome 14 genes. Those controls cover duplicate flags and "
                     "strand settings. The public P182 figures and tables omit the per-gene results and patient-level "
                     "values needed to reproduce its cartilage analysis.")
    scope = dict(evidence_commit=study, evidence_sha256=hashes, package_sha256=jar, public_commands=PUBLIC,
                 native_commands=NATIVE, upstream_commands=UPSTREAM, source_versions=["1.36.0","1.44.0"],
                 study_qualification=qualification)
    return scope, qualification

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", default=STUDY, help="Published study and package evidence commit")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--plan", action="store_true", help="Calculate the transition in memory")
    modes.add_argument("--apply", action="store_true", help="Write the reviewed artifacts and checksums")
    args = parser.parse_args()
    before, after = transition(args.study)
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
