"""Admit P244's independently qualified univariate adaptive-shrinkage methods to the fixed omics catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import gsa_mixer_catalog as prior
from ashr.study_roles import main as audit_roles
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha = prior.raw_git, prior.sha
BASE = "ca5b07818931a5f6712cc9a6cc7e8ebd66cc2bb8"
SCIENCE = "99037d6fae7f1f9e7b2a1f9fb8ef536908f3463d"
DIR = "docs/literature/ashr/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY = "src/main/java/org/jlinalg/cli/AshrCli.java"
GUIDE = "literature/ashr/README.md"
NOTICE = "ashr-notice"
NATIVE = ["ashr fit","ashr posterior","ashr fisher"]
UPSTREAM = ["ashr original"]
COMMANDS = NATIVE + UPSTREAM
METHODS = {"P244":"Fitted two adaptive shrinkage models to Fisher conditional log odds ratios and approximate standard errors, one for platelet disease-gene sets and one for PanglaoDB cell markers. Figure S20 displays the posterior probability of positive enrichment and local false-sign rate for each factor and gene set."}
DETAIL = ("ashr fits univariate adaptive shrinkage models to effect estimates and standard errors. Native Java learns normal or uniform mixture priors, computes posterior summaries, sign probabilities, false-sign rates and intervals, "
          "and derives the Fisher log odds ratios and standard errors used in P244. The original R 2.2-63 adapter also fits truncated normal components and supports the original Student-t likelihood for applicable mixture families.")
NOTES = {"P244":"Two separate original fits on the reconstructed 12 platelet and nine PanglaoDB tables reproduce all 21 positive-enrichment bar heights and all 19 visible false-sign colors within the resolution of Figure S20. Two zero-cell platelet tables have negative-infinite log odds and missing SE; the original returns zero positive probability and a local false-sign rate of 0.16051 for both. The supplemental Enrichr panel is retained as a separate marker-source comparison."}
ACTION = ("Use full background membership counts including top genes for P244 and fit the two study panels separately. Inspect observations with missing SE and original probabilities inherited from the fitted prior. "
          "Keep Figure S20's marker source distinct from the expanded Enrichr list. Inspect optimizer warnings and fit convergence. On the measured Pasilla panel the original cxxMixSquarem solver exited with a segmentation fault. A credible-interval request on the missing-observation profile also failed. Use an available solver or inspect the affected inputs and original R log. "
          "SKIP3 identifies missing inputs, R or the pinned package. FAIL2 identifies invalid arguments, original-process failures or incomplete outputs. Correct the named issue and choose a fresh output directory.")
NEXT = ("**Next priority is AllelicSeries (P204).** The paper's COAST-SS method tests for a progression in effect across benign missense, deleterious missense and truncating variants using effects, standard errors, frequencies and LD. "
        "Start with the authors’ BSD-licensed 0.1.1.5 release and runnable summary-statistics vignette. The paper reports variant-to-gene results for four lipid traits. Its original UK Biobank individual records and MVP/TOPMed datasets require approved access. "
        "[Original implementation](https://github.com/insitro/AllelicSeries) · [Summary-statistics vignette](https://cran.r-project.org/web/packages/AllelicSeries/vignettes/coast_ss.html) · [P204](https://doi.org/10.1016/j.ajhg.2025.09.012)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(raw):
    title, intro, *sections = raw.decode().split("\n\n")
    for old,new in [("**346 tool families**","**347 tool families**"),("111 native Java","112 native Java"),
                    ("212 missing labels","211 missing labels"),("gsa-mixer/REGISTRY.json","ashr/REGISTRY.json")]:
        require(intro.count(old)==1, "Previous handover changed")
        intro = intro.replace(old,new)
    previous, = [s for s in sections if s.startswith("**Next priority is ashr")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 212")]
    eta = ("**Estimated time for the remaining 211 named tools.** Between November 23 and December 7, 125 labels in the original missing list gained validated implementations. "
           "That rate would cover a fixed list of 211 in about 3.4 weeks. The two individual weeks resolved 30 and 96 labels, equivalent to 2.2–7.0 weeks before access delays. "
           "After additions, aliases and other catalog changes, the overall missing list fell from 258 to 234 to 211, equivalent to about 9 weeks if the net pace continues. "
           "Of the 211 outstanding labels, 199 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "
           "[November 23](https://github.com/robbyjo/OmicsMatic/blob/4853aece34ed8eac483059c7f6b26b18a7f2e7a6/docs/literature/omics-2023-2026/tool-inventory.json) · "
           "[November 30](https://github.com/robbyjo/OmicsMatic/blob/0acd6b71b7767f9d4bda478d9aa54ebd52cc78f8/docs/literature/omics-2023-2026/tool-inventory.json) · [Current inventory](omics-2023-2026/tool-inventory.json)")
    other = [s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history = [s for s in sections if s not in [previous,old_eta,*other]]
    detail = DETAIL + " [Native methods](ashr/NATIVE.md) · [Original workflow](ashr/ADAPTER.md) · [Study comparisons](ashr/PAPERS.md)"
    return "\n\n".join([title,intro,detail,NOTES["P244"],ACTION,NEXT,*other,eta,*history]).encode()


def audit(cache):
    with TemporaryDirectory() as scratch:
        path = Path(scratch)/"roles.json"
        audit_roles(argparse.Namespace(xml_cache=cache,out=path))
        return json.loads(path.read_bytes())


def qualify():
    names = ["BUILD.json","SOURCE-ROLES.json","ADAPTER-DIAGNOSTICS.json","ADAPTER-FISHER-RETENTION.json","ORIGINAL-REFERENCES.json",
             "ORIGINAL-RUNTIME.json","ORIGINAL-CLOSED-FORM.json","ORIGINAL-OPTIMIZER.json","ORIGINAL-COMPARISON.json",
             "STUDY-SOURCES.json","STUDY-FIGURE.json","STUDY-S11-ORIGINAL.json","STUDY-STORAGE.json",
             "NATIVE-COMPARISON.json","STUDY-PACKAGED.json","STUDY-COMPONENTS.json"]
    data, hashes = {}, {}
    for name in names:
        raw = raw_git(SCIENCE,DIR+name)
        require(raw == (ROOT/DIR/name).read_bytes(), "Working evidence differs from published science: "+name)
        hashes[name] = sha(raw)
        data[name] = json.loads(raw)
        require(data[name].get("status",data[name].get("assessment",{}).get("status"))=="PASS", "Unqualified scientific evidence: "+name)
    for name in ["STUDY-ESTIMATES.tsv","STUDY-FACTOR-SELECTION.tsv","STUDY-FIGURE-S20.tsv","STUDY-LIBRARY-COMPARISON.tsv","STUDY-S11.tsv"]:
        raw = raw_git(SCIENCE,DIR+name)
        require(raw == (ROOT/DIR/name).read_bytes(), "Study table differs: "+name)
        hashes[name] = sha(raw)
    build = data["BUILD.json"]
    jar = build["jar_sha256"]
    require(build["tests_passed"]==len(build["tests"])==13 and build["jar_bytes"]==252319025 and
            jar=="091ac5035d6f795b349b257ac4b2f313b5f82354ebed64ee5ef03bf245a8225e" and len(build["packaged_entry_sha256"])==18,
            "Packaged test evidence changed")
    for path, digest in build["git_blob_sha256"].items():
        require(sha(raw_git(build["implementation_commit"],path))==digest, "Qualified source changed: "+path)
    source = data["SOURCE-ROLES.json"]
    require((source["articles"],source["catalog_tool_uses"],source["direct_applications"])==(250,2990,["P244"]) and
            sorted(k for k,v in source["mentions_or_method_citations"].items() if v["category"]=="related")==["P019","P092","P104","P201","P213"],"Source roles differ")
    diag = data["ADAPTER-DIAGNOSTICS.json"]
    require(diag["jar_sha256"]==jar and diag["source_release"]=="2.2-63" and Counter(x["exit_code"] for x in diag["cases"].values())=={0:1,2:6,3:5} and
            diag["cases"]["platelet-missing-SE"]["existing_output_protected"] and diag["cases"]["platelet-missing-SE"]["boundary_rows"]==2 and
            diag["cases"]["platelet-missing-SE"]["source_component_weight_sums_for_excluded_rows"]==[1.7427313777051654,0.2572686222948346] and
            sum(x["tables"] for x in diag["study_fisher"].values())==60 and
            sum(s["finite"]+s["matching_nonfinite"] for x in diag["study_fisher"].values() for s in x["fields"].values())==360 and
            sum(s["matching_nonfinite"] for x in diag["study_fisher"].values() for s in x["fields"].values())==4 and
            max(s["maximum_absolute_difference"] for x in diag["study_fisher"].values() for s in x["fields"].values())<1.5e-14,"Fisher statistics or diagnostic handling differ")
    ret = data["ADAPTER-FISHER-RETENTION.json"]
    require(ret["full_private_readback"] and ret["retained_files"]==29 and ret["comparison_sha256"]==hashes["ADAPTER-DIAGNOSTICS.json"],"Private scientific retention differs")
    original = data["ORIGINAL-RUNTIME.json"]
    require(original["source_sha256"]=="7fa1957ed3cf0f1f20939b6ebf71fc04ab983ca77616f7b80ce9e9e6fad457c9" and
            original["source_test_suite"]=={"nb":127,"failed":0,"skipped":2,"error":0,"warning":0,"passed":125} and original["source_test_cases"]==60,"Pinned package or upstream test outcomes differ")
    refs = data["ORIGINAL-REFERENCES.json"]
    require(refs["version"]=="2.2-63" and len(refs["files"])==13 and refs["bytes"]==2886048,"Reference restore record differs")
    fit = data["ORIGINAL-OPTIMIZER.json"]
    require(fit["observed_estimates"]==12359 and fit["components"]==23 and fit["solver_status"]=="converged to optimal solution","Pasilla model changed")
    fig = data["STUDY-FIGURE.json"]
    require(fig["posterior_probability_bars_compared"]==21 and fig["false_sign_colors_compared"]==19 and
            fig["max_probability_difference"]<0.00261 and fig["max_visible_lfsr_difference"]<0.00608 and
            fig["s11_exact_overlap_sets"]==9 and fig["augmented_bars_agreeing_with_s20b"]==0,"Figure S20 or source-marker distinction differs")
    sup = data["STUDY-S11-ORIGINAL.json"]
    require(sup["complete_rows"]==sup["ranks_and_overlap_memberships_reproduced"]==sup["independent_full_library_symbol_overlaps_matched"]==465 and
            sup["numeric_fields_compared"]==1860,"P244 S11 comparison changed")
    store = data["STUDY-STORAGE.json"]
    require(store["reusable_reference_count"]==5 and store["full_generation_readback"] and store["full_private_file_readback"],"Paper data retention changed")
    original_fit = data["ORIGINAL-COMPARISON.json"]
    source_results = [s for r in original_fit["profiles"] for s in r["verified"].values() if isinstance(s,dict) and "max_absolute_error" in s]
    require(original_fit["jar_sha256"]==jar and len(original_fit["profiles"])==16 and sum(r["observations"] for r in original_fit["profiles"])==31543 and
            sum(s["finite_numeric"] for s in source_results)==1052923 and sum(s["nonfinite"] for s in source_results)==4531 and
            max(s["max_absolute_error"] for s in source_results)==0 and all(r["exit_code"]==2 and not r["result_certified"] for r in original_fit["expected_source_failures"]),
            "Original profile, retained failure or scientific field differs")
    native = data["NATIVE-COMPARISON.json"]
    require(native["jar_sha256"]==jar and native["assessment"]["failures"]==[] and native["assessment"]["complete_profile_pairs"]==24 and
            native["assessment"]["observation_comparisons_including_repeated_analyses"]==62510,"Native profile admission differs")
    paper = data["STUDY-PACKAGED.json"]
    components = data["STUDY-COMPONENTS.json"]
    require(paper["jar_sha256"]==components["jar_sha256"]==jar and {k:v["rows"] for k,v in paper["families"].items()}=={"platelet":12,"panglao":9,"enrichr":9} and
            all(len(v["comparisons"])==4 for v in paper["families"].values()) and
            sum(r["row_component_values"] for v in components["comparison"].values() for r in v.values())==960,"Packaged P244 comparison differs")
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
    item, = [r for r in tools if r["id"] == "ashr"]
    provider, = [r for r in registry if r["id"] == "ashr"]
    require(item["papers"] == ["P244"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous ashr coverage differs")
    paper, = [p for p in papers if p["paper_id"] == "P244"]
    src = record["mentions_or_method_citations"]["P244"]
    primary, = [r for r in src["paragraphs"] if r["index"] == 47]
    matching = [r for r in paper["tools"] if r["tool_id"] == "ashr"]
    reviewed = [r for r in ledger["reviews"] if r["pmcid"] == src["pmcid"] and r["tool_id"] == "ashr"]
    require(paper["xml_sha256"] == src["source_sha256"] and paper["pmcid"] == src["pmcid"] and len(matching) == len(reviewed) == 1 and
            all(r["evidence_paragraph_sha256"] == primary["sha256"] for r in matching + reviewed), "P244 evidence changed")
    for r in matching + reviewed:
        r.update(use_summary=METHODS["P244"], implementation_scope_note=NOTES["P244"],
                 source_role_qualification=dict(record=SOURCE, role=src["category"], reported_version=None, qualified_release="2.2-63",
                                                methods_paragraphs=[47], results_paragraph=77))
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
    require(sum(t["implementation_status"] == "missing" and len(t["papers"]) == 1 for t in tools) == 199, "Singleton backlog differs")
    summary.update(current_effective_registry=REGISTRY, ashr_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                               including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    checks = reconcile_named_coverage(tools, registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Post-transition count mismatch")
    for records, key, name in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([x for x in records if x[key] != "ashr"] == [x for x in old if x[key] != "ashr"], "Unrelated record changed: " + name)
    def unrelated(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != "ashr"]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(counts=n, previous_catalog=BASE, status=status, previous_status="missing", applied_papers=["P244"],
                 related_multivariate_shrinkage_papers=["P019","P092","P104","P201","P213"], new_observations=0, quantitatively_checked_papers=["P244"], implementation_scope=DETAIL,
                 required_actions=ACTION, paper_notes=NOTES, qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(obj) for p, obj in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("ashr adaptive shrinkage and P244 platelet enrichments", counts, DETAIL + " P244 " + NOTES["P244"], ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, METHODS)], "ashr", notice))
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
