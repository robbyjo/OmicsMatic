"""Publish the P147 LTPI qualification against the frozen 250-paper inventory."""
import argparse
from collections import Counter
import json

import magic_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "9938ddf80e4d99576ffb439f90e15ad02d50575b"
DIR = "docs/literature/ltpi/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
GUIDE, NOTICE = "literature/ltpi/PAPERS.md", "ltpi-notice"
PAPER, TOOL = "P147", "ltpi"
PMCID, DOI = "PMC12597826", "10.1038/s41588-025-02370-4"
XML = "7047f4267081204079ed5ccd68a3ca7743fefb589b316ec4a51ed3a26622863d"
PARAGRAPH = "6ce01a6649fbd01683e64a254710bd6df06f673ba0f415d4a6ddbe1f004f8b1e"
SECTION = "Methods / Comprehensive analysis framework using the UKBB / LTPI score construction"
ENTRY = "src/main/java/org/jlinalg/cli/LtpiCli.java"
NATIVE = ["ltpi quantitative", "ltpi select", "ltpi rank-int"]
UPSTREAM = ["ltpi binary-original", "ltpi quantitative-original", "ltpi select-original"]
STATUS = "native-subset-validated"
DETAIL = ("Estimate genetic liability from binary phenotype patterns using the published LTPI 1.0 engine. "
          "Update liabilities using quantitative traits and select auxiliary traits in native Java or upstream Python. "
          "Run the separate rank-based inverse normal utility with the source tie conventions.")
ACTION = ("Provide matching phenotype headers, prevalence and labelled covariance columns in the study's trait order. "
          "Check the target, sample identifiers, missing traits and covariance conditioning in WARNINGS.md. "
          "Repeated covariance eigenvalues changed scores by up to 0.345 in one numerical control. "
          "Use quantitative-original when reproducing the original numerical routine. "
          "The published binary shrinkage branch can fail with a missing function. Read the upstream log. "
          "For SKIP3, restore the missing input or install the pinned LTPI runtime. For FAIL2, correct the named "
          "input, target or covariance and retry in a fresh directory.")
HEADLINE = ("250 papers · 602 named tools · 427 validated families (176 native, 251 upstream) · "
            "3,078 reviewed observations · 0 pending · 152 missing labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(raw, paragraph):
    blocks = raw.decode().split("\n\n")
    for old, new in (("**426 tool families**", "**427 tool families**"), ("175 native", "176 native"),
                     ("153 missing labels", "152 missing labels"), ("magic/REGISTRY.json", "ltpi/REGISTRY.json")):
        require(blocks[1].count(old) == 1, "Handover baseline changed: " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    priority, = (i for i, block in enumerate(blocks) if block.startswith("**Remaining software priorities.**"))
    require("P147 presents LTPI" in blocks[priority], "Previous software priority changed")
    blocks[priority] = ("**Remaining software priorities.** P216 provides capture-kit reference tables for MosCoverY "
                        "and published human association results. MSFragger still requires a licensed executable "
                        "for three proteomics papers. [MosCoverY study](https://doi.org/10.1016/j.ajhg.2025.08.016) · "
                        "[MSFragger setup](msfragger/README.md)")
    blocks[2:2] = [paragraph + " [Study comparisons](ltpi/PAPERS.md)", ACTION + " [Commands](ltpi/README.md)"]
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
            "P147 primary evidence changed")
    require(use["evidence_paragraph_index"] == 99 and use["version_reported_near_name"] is None and
            use["use_summary"] == review["use_summary"] and "REGENIE" in use["use_summary"],
            "Original LTPI attribution changed")
    require(tool["papers"] == [PAPER] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Unexpected prior LTPI status")
    if preflight:
        return dict(status="PREFLIGHT_ONLY", previous_catalog=BASE, expected_counts=totals(), writes=0)

    from ltpi_evidence import verify_evidence
    evidence = verify_evidence(study)
    qualification = evidence["study_summary"]
    role = evidence["reviewed_study_role"]
    for row in (use, review):
        row["superseded_use_summary"] = row["use_summary"]
        row["use_summary"] = role
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row["implementation_scope_note"] = DETAIL + " " + qualification
        row["ltpi_qualification"] = SCOPE
        if "version_reported" in row:
            row["superseded_version_reported"] = row["version_reported"]
        row["version_reported"] = "1.0"
        row["version_evidence"] = dict(section="Code availability", source="PMC12597826",
                                       sha256="f98464006e559d724dbfff6dc5a0d7394891f1caa4f699203af8ec49b9920b45")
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
    summary.update(current_effective_registry=REGISTRY, ltpi_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    changes = reconcile_named_coverage(tools, registry)
    require(not any(changes["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Final inventory disagrees with validated family counts")
    def before_qualification(row):
        if row["tool_id"] != TOOL:
            return row
        restored = dict(row)
        for field in ("ltpi_qualification", "version_reported", "version_evidence"):
            restored.pop(field)
        if "superseded_version_reported" in restored:
            restored["version_reported"] = restored.pop("superseded_version_reported")
        restored["use_summary"] = restored.pop("superseded_use_summary")
        restored["implementation_scope_note"] = restored.pop("superseded_implementation_scope_note")
        return restored

    restored_papers = [dict(p, tools=[before_qualification(u) for u in p["tools"]]) for p in papers]
    restored_ledger = dict(ledger, reviews=[before_qualification(u) for u in ledger["reviews"]])
    require(restored_papers == json.loads(before[META[0]]) and restored_ledger == json.loads(before[META[7]]),
            "An original paper or reviewed observation changed outside the LTPI implementation note")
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
    notice = ("Electronic health record phenotypes for human GWAS in P147", HEADLINE, study_text, ACTION, GUIDE, NOTICE, previous.NOTICE)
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
