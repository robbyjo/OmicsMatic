"""Admit the qualified NumPy line fit and keep each original paper attribution intact."""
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


BASE = "83383a5f370bfefb56066d3735de36f0957fe49e"
DIR = "docs/literature/numpy/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
ENTRY = "src/main/java/org/jlinalg/cli/NumpyCli.java"
GUIDE = "literature/numpy/README.md"
STATUS = "native-subset-validated"
OPERATION = ("Java fits an unweighted float64 degree-one polynomial using NumPy's scaled design and default rank cutoff. "
             "An optional typed adapter runs the selected original NumPy release in a user-supplied interpreter.")
ACTION = ("Supply series, x and y in a tab-delimited file. Check predictor direction and units. "
          "Inspect rank warnings before interpreting slopes, and restore missing input after exit 3. "
          "To compare an ill-conditioned result with original NumPy, supply --python with the stated version. Read the named series diagnostic after exit 2.")


def qualification(commit):
    require(re.fullmatch("[0-9a-f]{40}", commit), "Supply the immutable NumPy science commit")
    data = raw_git(commit, DIR + "QUALIFICATION.json")
    proof = json.loads(data)
    require(proof["status"] == "PASS", "Original and native qualification is incomplete")
    sources = {}
    for name, digest in proof["evidence_sha256"].items():
        require(re.fullmatch(r"[A-Za-z0-9_-]+\.json", name), "Unexpected source record")
        content = raw_git(commit, DIR + name)
        require(hashlib.sha256(content).hexdigest() == digest, "Changed qualification record " + name)
        sources[name] = digest
    require(set(proof["studies"]) == {"P007","P009"} and
            {"LOCAL-VALIDATION.json", "CONDITIONING.json"} <= sources.keys(),
            "Expected both measured paper operations and the original-release checks")
    local = json.loads(raw_git(commit, DIR + "LOCAL-VALIDATION.json"))
    stress = json.loads(raw_git(commit, DIR + "CONDITIONING.json"))
    versions = {"1.21.6", "1.22.4", "1.24.4"}
    require(local["status"] == "PASS" and local["tests"] >= 5 and local["jar_sha256"] == proof["jar_sha256"]
            and local["packaged_global_help"] and local["packaged_command_help"], "Unqualified local package")
    require(set(stress["versions"]) == versions and all(row["status"] == "PASS"
            and row["jar_sha256"] == proof["jar_sha256"] and row["direct_and_original_worker_results_exact"] == 16
            and row["native_rank_matches"] == 16 and row["full_rank_ill_conditioning_warnings"] > 0
            and row["undefined_fit_exited_2"] and row["missing_input_exited_3"]
            for row in stress["versions"].values()), "Incomplete original or native execution checks")
    return dict(science_commit=commit, qualification_sha256=hashlib.sha256(data).hexdigest(),
                source_sha256=sources, study_notes=proof["studies"], jar_sha256=proof["jar_sha256"])


def transition(base, proof):
    before,papers,tools,summary,ledger,providers,registry,prior,previous_notice = read_baseline(base)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    counts = dict(prior, scoped_families=prior["scoped_families"] + 1,
                  native=prior["native"] + 1, missing_labels=prior["missing_labels"] - 1)
    ext = summary["released_code_extension"].copy()
    require(prior["reviewed_uses"] == 3138 and ext["combined_distinct_tools"] == 620
            and ext["combined_documented_observations"] == 3152, "Reviewed corpus changed")
    tool, = (row for row in tools if row["id"] == "numpy")
    provider, = (row for row in providers if row["id"] == "numpy")
    require(tool["implementation_status"] == provider["current_coverage"] == "missing",
            "NumPy already has a family credit")
    roles = tool["paper_role_coverage"]
    notes = proof["study_notes"]
    require(tool["paper_count"] == len(roles) == 10 and set(notes) <= roles.keys(), "NumPy article census changed")
    views = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        use, = (row for row in paper["tools"] if row["tool_id"] == "numpy")
        review, = (row for row in ledger["reviews"]
                   if row["pmcid"] == paper["pmcid"] and row["tool_id"] == "numpy")
        require(roles[pid] == use["use_summary"] == review["use_summary"]
                and review["evidence_paragraph_sha256"] == use["evidence_paragraph_sha256"],
                "Paper attribution differs for " + pid)
        for row in (use, review):
            row["implementation_scope_note"] = notes.get(pid, "This NumPy attribution awaits an operation-specific comparison.")
            row["numpy_qualification"] = dict(record=SCOPE, tested_paper_operation=pid in notes)
        views[pid] = dict(use_summary=roles[pid], primary=dict(section=use["evidence_section"]))
    require(views.keys() == roles.keys(), "Missing reviewed article")
    for row in (tool, provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
        row.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=OPERATION)
    tool.update(implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=OPERATION,
                native_commands=["numpy polyfit"], upstream_commands=["numpy polyfit --python EXE"], public_commands=["numpy polyfit"], current_qualification=SCOPE,
                current_documentation="docs/" + GUIDE, validation_note=ACTION, public_CLI_available=True,
                global_CLI_dispatch_available=True, native_workflow_available=True, project_adapter_available=True,
                paper_roles_with_tested_operation=sorted(notes), unvalidated_paper_package_roles=sorted(set(roles)-set(notes)),
                whole_library_implemented=False, full_study_workflows_reproduced=False,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    statuses = Counter(row["implementation_status"] for row in tools)
    summary.update(current_effective_registry=REGISTRY, numpy_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(native=counts["native"], upstream=counts["upstream"],
            scoped=counts["scoped_families"], including_existing_adapters=counts["scoped_families"] + statuses["existing-adapter"])
    require(not any(reconcile_named_coverage(tools,providers)["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers) == counts and summary["released_code_extension"] == ext,
            "Family credits or released-code attribution changed unexpectedly")
    record = dict(status="verified", previous_catalog=base, counts=counts, prior_counts=prior, evidence=proof,
                  qualified_scope=OPERATION, required_actions=ACTION, source_roles_preserved=len(roles),
                  new_article_observations=0)
    after = {p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE], [papers,tools,summary,ledger,providers,record])}
    blocks = before[HANDOVER].decode().split("\n\n")
    for old,new in [(f"**{prior['scoped_families']} tool families**", f"**{counts['scoped_families']} tool families**"),
                    (f"{prior['native']} native Java families", f"{counts['native']} native Java families"),
                    (f"{prior['missing_labels']} missing labels", f"{counts['missing_labels']} missing labels"),
                    (registry.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))]:
        require(blocks[1].count(old) == 1, "Unknown handover headline")
        blocks[1] = blocks[1].replace(old,new)
    description = " ".join(notes[pid] for pid in sorted(notes))
    blocks.insert(2,"**NumPy age fits.** " + description + " [Command and study comparisons](numpy/README.md)")
    for i,block in enumerate(blocks):
        if block.startswith("**Remaining numerical software.**"):
            blocks[i] = ("**Remaining numerical software.** Statsmodels appears in six papers. Semopy and DiAna each "
                         f"appear in one. {len(roles)-len(notes)} NumPy, 12 SciPy and 25 scikit-learn article attributions "
                         "still need paper-specific validation. [Paper requirements](numerical-package-review/README.md)")
    after[HANDOVER] = "\n\n".join(blocks).encode()
    headline = (f"250 papers · 620 distinct names · {counts['scoped_families']} validated families "
                f"({counts['native']} native, {counts['upstream']} upstream) · 3,152 documented observations · "
                f"{counts['missing_labels']} missing article-text labels")
    notice = ("NumPy age fits", headline, description, ACTION, GUIDE, "numpy-polyfit-notice", previous_notice)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,views)],None,notice))
    update_checksums(before, after)
    return before, after, record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default=BASE)
    parser.add_argument("--study", required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    for name in ("plan","apply","check"):
        mode.add_argument("--" + name, action="store_true")
    args = parser.parse_args()
    old,new,record = transition(args.base, qualification(args.study))
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(record["counts"]))
