"""Publish paper-level statsmodels coverage from a verified science commit."""
import argparse
from collections import Counter
import hashlib
import json
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER, read_baseline
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

BASE = "8518bdcbba92eb9db3f67cad7a758dd54d7e5e14"
DIR = "docs/literature/statsmodels/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
ENTRY = "src/main/java/org/jlinalg/cli/StatsmodelsCli.java"
GUIDE = "literature/statsmodels/README.md"
NUMERICAL = "docs/literature/numerical-package-review/README.md"
STATUS = "native-subset-validated"
OPERATION = ("Native unweighted OLS and published t or z contrasts. A version-checked upstream adapter "
             "runs OLS, binomial GLM with optional frequency weights, discrete logit and clustered GEE.")
ACTION = ("Supply the observed design for refitting. For summary inference, check the reference distribution, "
          "degrees of freedom and publication rounding. Inspect rank, separation and convergence warnings. "
          "For SKIP3 restore the missing input or select a matching interpreter with --python. "
          "For FAIL2 check the named model and rerun into a fresh output directory.")
PAPERS = {"P009", "P062", "P084", "P194", "P240", "P246"}


def qualification(commit):
    require(re.fullmatch("[0-9a-f]{40}", commit), "Supply the immutable science commit")
    source = raw_git(commit, DIR + "QUALIFICATION.json")
    proof = json.loads(source)
    require(proof["status"] == "PASS" and set(proof["studies"]) == PAPERS, "Incomplete six-paper review")
    records = {}
    for name, digest in proof["evidence_sha256"].items():
        require(re.fullmatch(r"[A-Za-z0-9_-]+\.json", name), "Unexpected evidence path")
        content = raw_git(commit, DIR + name)
        require(hashlib.sha256(content).hexdigest() == digest, "Changed evidence " + name)
        records[name] = json.loads(content)
    local, nist = records["LOCAL-VALIDATION.json"], records["NIST-VALIDATION.json"]
    jar = proof["jar_sha256"]
    require(local["tests"] >= 4 and local["jar_sha256"] == nist["jar_sha256"] == jar
            and all(local[key] for key in ["packaged_global_help","packaged_command_help","packaged_fit_help","packaged_summary_help"])
            and sum(r["nist_fields"] for r in nist["certified"]) == 32 and len(nist["design_controls"]) == 6,
            "Packaged or independent numerical checks missing")
    require(set(proof["original_releases"]) == {"0.13.2","0.14.1","0.14.5","0.14.6"}, "Missing upstream versions")
    original = records["ORIGINAL-VALIDATION.json"]
    require(original["status"] == "PASS" and original["jar_sha256"] == jar
            and set(original["versions"]) == set(proof["original_releases"])
            and original["total_model_fits"] == 104 and original["maximum_absolute_difference"] == 0,
            "Original-release fit comparisons incomplete")
    for pid in ("P084","P240"):
        result = records[pid+"-RESULTS.json"]
        require(result["jar_sha256"] == jar and result["private_study_archive"]["complete_member_readback"],
                "Study archive or JAR differs for "+pid)
        for key, member in result["private_study_archive"]["members"].items():
            if key.startswith("verifier/"):
                data = raw_git(commit, "tools/literature/statsmodels/"+key.split("/")[1])
                require(hashlib.sha256(data).hexdigest() == member["sha256"], "Study verifier differs: "+key)
    blood, enrollment = records["P084-RESULTS.json"], records["P240-RESULTS.json"]
    require(blood["package_comparison"]["models_and_terms"] == 33543
            and not blood["release_comparison"]["failed_model_counts"]
            and enrollment["package_comparison"]["models"] == 221
            and all(v == 0 for v in enrollment["package_comparison"]["max_absolute_differences"].values())
            and sum(r["odds_ci_all_within_published_rounding"] for r in enrollment["release_comparison"]["sheets"].values()) == 183,
            "Unexpected published-study coverage")
    require(records["P194-SECONDARY-OLS.json"]["jar_sha256"] == jar
            and records["P194-SECONDARY-OLS.json"]["checked_values"] == 52
            and records["P194-AUDIT.json"]["rows"] == 214
            and records["P246-AUDIT.json"]["published_matched_phecodes"] == 1020,
            "Unexpected P194 or P246 study coverage")
    return dict(proof, science_commit=commit, qualification_sha256=hashlib.sha256(source).hexdigest())


def transition(base, proof):
    before,papers,tools,summary,ledger,providers,registry,prior,notice = read_baseline(base)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    counts = dict(prior, scoped_families=prior["scoped_families"]+1, native=prior["native"]+1,
                  missing_labels=prior["missing_labels"]-1)
    ext = dict(summary["released_code_extension"])
    tool, = (r for r in tools if r["id"] == "statsmodels")
    provider, = (r for r in providers if r["id"] == "statsmodels")
    require(tool["implementation_status"] == provider["current_coverage"] == "missing"
            and set(tool["paper_role_coverage"]) == PAPERS and tool["paper_count"] == len(PAPERS),
            "Unexpected statsmodels census")
    views = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in PAPERS:
            continue
        use, = (r for r in paper["tools"] if r["tool_id"] == tool["id"])
        review, = (r for r in ledger["reviews"] if r["pmcid"] == paper["pmcid"] and r["tool_id"] == tool["id"])
        role = tool["paper_role_coverage"][pid]
        require(role == review["use_summary"] == use["use_summary"] and
                use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"], "Changed attribution for "+pid)
        for r in (use, review):
            r["implementation_scope_note"] = proof["studies"][pid]
            r["statsmodels_qualification"] = dict(record=SCOPE, coverage=proof["study_coverage"][pid])
        views[pid] = dict(use_summary=role, primary=dict(section=use["evidence_section"]))
    require(views.keys() == PAPERS, "Missing original study entry")
    for row in (tool,provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
        row.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=OPERATION)
    tool.update(implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=OPERATION,
                native_commands=["statsmodels fit --method ols","statsmodels summary"],
                upstream_commands=["statsmodels fit --method "+m+" --python EXE" for m in ["ols","binomial","logit","gee"]],
                public_commands=["statsmodels fit","statsmodels summary"], current_qualification=SCOPE,
                current_documentation="docs/"+GUIDE, validation_note=ACTION, public_CLI_available=True,
                global_CLI_dispatch_available=True, native_workflow_available=True, project_adapter_available=True,
                paper_comparison_scope=proof["study_coverage"], whole_library_implemented=False,
                full_study_workflows_reproduced=False,new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,statsmodels_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(native=counts["native"],upstream=counts["upstream"],scoped=counts["scoped_families"],
                            including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(not any(reconcile_named_coverage(tools,providers)["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers)==counts and ext==summary["released_code_extension"]
            and counts["reviewed_uses"]==3138 and ext["combined_distinct_tools"]==620
            and ext["combined_documented_observations"]==3152, "Unexpected change in corpus or family credits")
    record = dict(status="verified", previous_catalog=base, counts=counts, prior_counts=prior, evidence=proof,
                  qualified_scope=OPERATION, required_actions=ACTION, source_roles_preserved=len(PAPERS), new_article_observations=0)
    after = {p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,providers,record])}
    detail = proof["headline"]
    blocks = before[HANDOVER].decode().split("\n\n")
    for old,new in [(f"**{prior['scoped_families']} tool families**", f"**{counts['scoped_families']} tool families**"),
                    (f"{prior['native']} native Java families", f"{counts['native']} native Java families"),
                    (f"{prior['missing_labels']} missing labels", f"{counts['missing_labels']} missing labels"),
                    (registry.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))]:
        require(blocks[1].count(old)==1, "Unexpected handover headline")
        blocks[1] = blocks[1].replace(old,new)
    for i,block in enumerate(blocks):
        if block.startswith("**Next implementation priority.** Statsmodels"):
            blocks[i] = ("**Next implementation priority.** Public population-genetics data can support P204's NumPy "
                         "allele-frequency and linkage-disequilibrium calculations. The six MaxQuant and three MSFragger "
                         "paper roles still await licensed execution. [Outstanding paper roles](numerical-package-review/README.md)")
        if block.startswith("**Remaining numerical software.**"):
            blocks[i] = ("**Remaining numerical software.** Semopy and DiAna each appear in one paper. Eight NumPy, "
                         "12 SciPy and 25 scikit-learn article attributions still need paper-specific validation. "
                         "[Numerical package review](numerical-package-review/README.md)")
    blocks.insert(2,detail+" [Regression commands, study results and limitations](statsmodels/README.md)")
    after[HANDOVER] = "\n\n".join(blocks).encode()
    before[NUMERICAL] = raw_git(base, NUMERICAL)
    old = "Statsmodels, semopy and DiAna remain pending."
    require(before[NUMERICAL].decode().count(old)==1,"Unexpected numerical review")
    after[NUMERICAL] = before[NUMERICAL].decode().replace(old,
        "Statsmodels regression and published contrast inference have been qualified. Semopy and DiAna remain pending. "
        "[Regression methods and study comparisons](../statsmodels/README.md)").encode()
    headline = (f"250 papers · 620 distinct names · {counts['scoped_families']} validated families "
                f"({counts['native']} native, {counts['upstream']} upstream) · 3,152 documented observations · "
                f"{counts['missing_labels']} missing article-text labels")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,views)],None,
                 ("Regression with statsmodels",headline,detail,ACTION,GUIDE,"statsmodels-regression-notice",notice)))
    update_checksums(before,after)
    return before,after,record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base",default=BASE)
    parser.add_argument("--study",required=True)
    mode=parser.add_mutually_exclusive_group(required=True)
    for name in ["plan","apply","check"]:
        mode.add_argument("--"+name,action="store_true")
    args=parser.parse_args()
    old,new,record=transition(args.base,qualification(args.study))
    if not args.plan:
        update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(record["counts"]))
