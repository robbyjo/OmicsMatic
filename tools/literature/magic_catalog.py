"""Publish the P062 MAGIC qualification against the frozen 250-paper inventory."""
import argparse
from collections import Counter
import json

import scdist_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "a65cf5a49d815be522a8d11259f2101414e2db01"
DIR = "docs/literature/magic/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
GUIDE, NOTICE = "literature/magic/PAPERS.md", "magic-notice"
PAPER, TOOL = "P062", "magic"
PMCID, DOI = "PMC13668712", "10.1038/s41586-026-10964-z"
XML = "bcbebc68b9d568732820eb94dd23b42e575f6d5d037d28d9eabf64e4ad83d61f"
PARAGRAPH = "fdf34b81ceb66604bbc42478f2d06eb90c29805d1215bf9ec6862d0afe7f7af9"
SECTION = "Methods / snRNA-seq analysis"
ENTRY = "src/main/java/org/jlinalg/cli/MagicCli.java"
NATIVE = ["magic impute", "magic violin"]
UPSTREAM = ["magic impute-original"]
STATUS = "native-subset-validated"
DETAIL = ("Build an adaptive or unweighted cell graph, diffuse normalized expression and plot selected gene "
          "distributions by a cell annotation. Run the original magic-impute 3.0.0 for its own graph and solvers.")
ACTION = ("Supply normalized cells-by-genes expression and unique cell identifiers. Check WARNINGS.md for "
          "missing genes, a change of solver or ties at the neighbor cutoff. Ties can change native expression "
          "estimates. Supply the original graph to Java to reproduce diffusion on the same neighbors. "
          "For SKIP3, restore the input or install the pinned original "
          "runtime. For FAIL2, correct the matrix, annotation keys or graph settings and retry in a fresh directory.")
HEADLINE = ("250 papers · 602 named tools · 426 validated families (175 native, 251 upstream) · "
            "3,078 reviewed observations · 0 pending · 153 missing labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(raw, paragraph):
    blocks = raw.decode().split("\n\n")
    for old, new in (("**425 tool families**", "**426 tool families**"), ("174 native", "175 native"),
                     ("154 missing labels", "153 missing labels"), ("scdist/REGISTRY.json", "magic/REGISTRY.json")):
        require(blocks[1].count(old) == 1, "Handover baseline changed: " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    priority, = (i for i, block in enumerate(blocks) if block.startswith("**Remaining software priorities.**"))
    require("P062 used MAGIC" in blocks[priority], "Previous software priority changed")
    blocks[priority] = ("**Remaining software priorities.** P147 presents LTPI, a liability-based phenotype "
                        "method for human GWAS. Its authors provide public test files and summary statistics "
                        "that can support native and original comparisons. P216 provides published capture-kit "
                        "references for MosCoverY. MSFragger still requires a licensed executable for three "
                        "proteomics papers. [LTPI study](https://doi.org/10.1038/s41588-025-02370-4) · "
                        "[MosCoverY study](https://doi.org/10.1016/j.ajhg.2025.08.016) · "
                        "[MSFragger setup](msfragger/README.md)")
    blocks[2:2] = [paragraph + " [Study comparisons](magic/PAPERS.md)", ACTION + " [Commands](magic/README.md)"]
    return "\n\n".join(blocks).encode()


def transition(study=None, preflight=False):
    names = [*META, SUMS, HANDOVER, previous.REGISTRY]
    before = {name: raw_git(BASE, name) for name in names}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in (*META[:3], META[7], previous.REGISTRY)]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor census changed")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    paper, = (p for p in papers if p["paper_id"] == PAPER)
    use, = (u for u in paper["tools"] if u["tool_id"] == TOOL)
    review, = (r for r in ledger["reviews"] if r["tool_id"] == TOOL)
    tool, = (t for t in tools if t["id"] == TOOL)
    provider, = (t for t in registry if t["id"] == TOOL)
    require((paper["pmcid"], paper["doi"], paper["xml_sha256"]) == (PMCID, DOI, XML), "Paper source changed")
    require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == PARAGRAPH and
            use["evidence_section"] == SECTION and (review["pmcid"], review["doi"]) == (PMCID, DOI),
            "P062 primary evidence changed")
    require(use["evidence_paragraph_index"] == 43 and use["version_reported_near_name"] is None and
            use["use_summary"] == review["use_summary"] and "violin plots" in use["use_summary"],
            "Original MAGIC attribution changed")
    require(tool["papers"] == [PAPER] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Unexpected prior MAGIC status")
    if preflight:
        return dict(status="PREFLIGHT_ONLY", previous_catalog=BASE, expected_counts=totals(), writes=0)

    from magic_evidence import verify_evidence
    evidence = verify_evidence(study)
    qualification = evidence["study_summary"]
    role = evidence["reviewed_study_role"]
    for row in (use, review):
        row["superseded_use_summary"] = row["use_summary"]
        row["use_summary"] = role
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row["implementation_scope_note"] = DETAIL + " " + qualification
        row["magic_qualification"] = SCOPE
        row["version_reported"] = "3.0.0"
        row["version_evidence"] = dict(section="Methods / Python packages for data analysis", paragraph=41,
                                       sha256="fc94f72e4021ea383417332ae0708c3b1a9e051c304f71add3b322564f8d0502")
    for row in (provider, tool):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                native_commands=NATIVE, upstream_commands=UPSTREAM, public_commands=NATIVE + UPSTREAM,
                current_qualification=SCOPE, current_documentation="docs/" + GUIDE, paper_role_coverage={PAPER: role},
                source_roles_reviewed=1, public_CLI_available=True, project_adapter_available=True,
                global_CLI_dispatch_available=True, validation_note=ACTION, study_validation_note=qualification,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    counts = Counter(t["implementation_status"] for t in tools)
    n = totals()
    summary.update(current_effective_registry=REGISTRY, magic_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    changes = reconcile_named_coverage(tools, registry)
    require(not any(changes["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Final inventory disagrees with validated family counts")
    def before_qualification(row):
        if row["tool_id"] != TOOL:
            return row
        restored = dict(row)
        for field in ("magic_qualification", "version_reported", "version_evidence"):
            restored.pop(field)
        restored["use_summary"] = restored.pop("superseded_use_summary")
        restored["implementation_scope_note"] = restored.pop("superseded_implementation_scope_note")
        return restored

    restored_papers = [dict(p, tools=[before_qualification(u) for u in p["tools"]]) for p in papers]
    restored_ledger = dict(ledger, reviews=[before_qualification(u) for u in ledger["reviews"]])
    require(restored_papers == json.loads(before[META[0]]) and restored_ledger == json.loads(before[META[7]]),
            "An original paper or reviewed observation changed outside the MAGIC implementation note")
    for path, rows in ((META[1], tools), (previous.REGISTRY, registry)):
        require([r for r in rows if r["id"] != TOOL] == [r for r in json.loads(before[path]) if r["id"] != TOOL],
                "An unrelated tool changed in " + path)

    scope = dict(evidence, previous_catalog=BASE, counts=n, applied_papers=[PAPER], applied_labels=[TOOL],
                 new_observations=0, previous_status="missing", native_commands=NATIVE, upstream_commands=UPSTREAM,
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0, required_actions=ACTION,
                 missing_labels_by_paper_count=Counter(t["paper_count"] for t in tools if t["implementation_status"] == "missing"))
    after = {p: encode(data) for p, data in zip([*META[:3], META[7], REGISTRY, SCOPE], [papers, tools, summary, ledger, registry, scope])}
    study_text = role + " " + qualification
    after[HANDOVER] = handover(before[HANDOVER], study_text)
    group = (tool, {PAPER: {"use_summary": role, "primary": {"section": SECTION, "sha256": PARAGRAPH}}})
    notice = ("Single-nucleus expression imputation in P062", HEADLINE, study_text, ACTION, GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [group], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", help="Immutable source and results commit")
    modes = parser.add_mutually_exclusive_group(required=True)
    for name in ("preflight", "plan", "apply", "check"):
        modes.add_argument("--" + name, action="store_true")
    args = parser.parse_args()
    if args.preflight:
        result = transition(preflight=True)
    else:
        before, after = transition(args.study)
        if not args.plan:
            update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        result = dict(counts=totals(), evidence=args.study, paths=sorted(after), applied=args.apply)
    print(json.dumps(result, sort_keys=True))
