"""Publish the P032 SAINTexpress qualification against the frozen 250-paper inventory."""
import argparse
import hashlib
from collections import Counter
import json

import rann_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "0d49b4b26d60d22b05c0ecef363901a3783113f2"
DIR = "docs/literature/saintexpress/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
GUIDE, NOTICE = "literature/saintexpress/PAPERS.md", "saintexpress-notice"
PAPER, TOOL = "P032", "saintexpress"
PMCID, DOI = "PMC11754113", "10.1038/s41586-024-08314-y"
XML = "b69e9f3d24233ed51dabe954b63664dcbf8e15e7af5d419babb0018173e1ecb6"
PARAGRAPH = "c611ed663da6512cd72637c8ddd52040d20f48ad6291a46c56efb2593c2402a0"
SECTION = "Methods / Mass spectrometry analysis"
ENTRY = "src/main/java/org/jlinalg/cli/SaintExpressCli.java"
NATIVE = ["saintexpress prepare", "saintexpress score", "saintexpress select"]
UPSTREAM = ["saintexpress score-original"]
STATUS = "native-subset-validated"
DETAIL = ("Prepare spectral-count tables, fit the SAINTexpress no-network model in Java, run the original 3.6.1 "
          "spectral-count engine, and select interactions by their reported Bayesian false discovery rate.")
ACTION = ("Supply matched test and control runs and preserve the complete scoring universe. A submitted zero and an "
          "absent interaction have different meanings. For SKIP3, restore the input or install SAINTexpress 3.6.1 "
          "using the pinned installer. For FAIL2, read WARNINGS.md, correct the named input and use a fresh output directory.")
HEADLINE = ("250 papers · 602 named tools · 424 validated families (173 native, 251 upstream) · "
            "3,078 reviewed observations · 0 pending · 155 missing labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"], named_labels=old["named_labels"] + 1,
                provider_definitions=old["provider_definitions"] + 1, observations=old["observations"] + 1,
                reviewed_uses=old["reviewed_uses"] + 1)


def handover(raw, paragraph):
    blocks = raw.decode().split("\n\n")
    for old, new in (("**423 tool families**", "**424 tool families**"), ("172 native", "173 native"),
                     ("601 named tools", "602 named tools"), ("3,077 cataloged", "3,078 cataloged"), ("rann/REGISTRY.json", "saintexpress/REGISTRY.json")):
        require(blocks[1].count(old) == 1, "Handover baseline changed: " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    priority, = (i for i, block in enumerate(blocks) if block.startswith("**Remaining software priorities.**"))
    require("P032 used SAINTexpress" in blocks[priority], "Previous software priority changed")
    blocks[priority] = ("**Remaining software priorities.** P046 used scDist 1.1.5 following SCTransform. Qualify its "
                        "cell-type expression comparisons and check the reported design. MSFragger awaits a licensed "
                        "executable for three proteomics papers. [MSFragger study records](msfragger/README.md)")
    blocks[2:2] = [paragraph + " [Study comparisons](saintexpress/PAPERS.md)", ACTION + " [Commands](saintexpress/NATIVE.md)"]
    return "\n\n".join(blocks).encode()


def add_saintq(study, papers, tools, ledger, registry):
    path = DIR + "STUDY-SAINTQ-ROLE.json"
    evidence = json.loads(raw_git(study, path))
    primary = evidence["primary"]
    require(evidence["status"] == "PASS" and evidence["frozen_papers"] == 250 and evidence["distinct_source_uses"] == 1
            and evidence["reference"]["doi"] == "10.1002/pmic.201500499" and primary["paper_id"] == "P029"
            and primary["sha256"] == "b0474843f6a2fae84d0ac82415507ce41a1fb6f71a1c4eb677a56985162148a2",
            "SAINTq full-corpus source audit changed")
    paper, = (p for p in papers if p["paper_id"] == primary["paper_id"])
    require(paper["xml_sha256"] == primary["xml_sha256"] and paper["doi"] == primary["doi"]
            and all(r["id"] != "saintq" for r in tools + registry), "SAINTq source or prior coverage changed")
    previous_use, = (u for u in paper["tools"] if u["tool_id"] == "diann")
    require(previous_use["evidence_paragraph_sha256"] == primary["sha256"] and "SAINTq" in previous_use["use_summary"],
            "DIA-NN and SAINTq source attribution changed")
    missing = "SAINTq fragment-intensity scoring remains unimplemented. Reproduction requires a qualified SAINTq engine."
    provider = dict(id="saintq", name="SAINTq", pattern=r"(?<![A-Za-z0-9_])SAINT[\s_-]*q(?![A-Za-z0-9_])",
                    role="Score protein interactions using peptide or fragment intensities",
                    current_coverage="missing", existing_source=None, coverage_note=missing)
    registry.append(provider)
    tool = dict(provider, paper_count=1, papers=["P029"], implementation_status="missing",
                implementation_source=None, implementation_scope=missing, validation_note=missing,
                additional_source_role_records=[path])
    tools.append(tool)
    attribution = dict(record=path, attribution="individually reviewed primary study")
    use = dict(tool_id="saintq",tool="SAINTq",usage_context="analysis-method-description",
               evidence_source_kind="primary-jats",analysis_role=provider["role"],
               use_summary=primary["role"],implementation_scope_note=missing,matched_text="SAINTq",
               evidence_paragraph_index=primary["paragraph"],evidence_paragraph_sha256=primary["sha256"],
               evidence_section=primary["section"],
               evidence_locator=paper["fulltext_url"]+" (article body paragraph 55, reference 80)",
               evidence_selection="individually-reviewed-complete-named-context-census",
               source_role_qualification=attribution,version_reported_near_name=primary["version_reported"],
               review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",extraction_score=None)
    paper["tools"].append(use)
    review = {k:v for k,v in use.items() if k not in {"tool","review_status","extraction_score"}}
    ledger["reviews"].append(dict(review,pmcid=paper["pmcid"],doi=paper["doi"],reported_settings=primary["reported_selection"]))
    return tool, {"P029":{"use_summary":primary["role"],"primary":primary}}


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
    for row in (review, use):
        require(row["evidence_paragraph_sha256"] == PARAGRAPH and row["evidence_section"] == SECTION,
                "P032 primary evidence changed")
    require(use["evidence_paragraph_index"] == 47 and use["version_reported_near_name"] == "3.6.1" and
            use["use_summary"] == review["use_summary"] and "spectral counts" in use["use_summary"]
            and "0.05" in use["use_summary"], "Spectral-count model and threshold attribution changed")
    require(tool["papers"] == [PAPER] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Unexpected prior SAINTexpress status")
    if preflight:
        return dict(status="PREFLIGHT_ONLY", previous_catalog=BASE, expected_counts=totals(), writes=0)

    from saintexpress_evidence import verify_evidence
    evidence = verify_evidence(study)
    qualification = evidence["study_summary"]
    role = use["use_summary"]
    for row in (use, review):
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row["implementation_scope_note"] = DETAIL + " " + qualification
        row["saintexpress_qualification"] = SCOPE
    for row in (provider, tool):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                native_commands=NATIVE, upstream_commands=UPSTREAM, public_commands=NATIVE + UPSTREAM,
                current_qualification=SCOPE, current_documentation="docs/" + GUIDE, paper_role_coverage={PAPER: role},
                source_roles_reviewed=1, public_CLI_available=True, project_adapter_available=True,
                global_CLI_dispatch_available=True, validation_note=ACTION, study_validation_note=qualification,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    quantitative = add_saintq(study, papers, tools, ledger, registry)
    counts = Counter(t["implementation_status"] for t in tools)
    n = totals()
    summary.update(distinct_named_tools=n["named_labels"], paper_tool_observations=n["observations"],
                   reviewed_tool_uses=n["reviewed_uses"], current_effective_registry=REGISTRY, saintexpress_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    changes = reconcile_named_coverage(tools, registry)
    require(not any(changes["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Final inventory disagrees with validated family counts")
    def before_qualification(row):
        if row["tool_id"] != TOOL:
            return row
        restored = dict(row)
        restored.pop("saintexpress_qualification")
        restored["implementation_scope_note"] = restored.pop("superseded_implementation_scope_note")
        return restored

    restored_papers = [dict(p, tools=[before_qualification(u) for u in p["tools"] if u["tool_id"] != "saintq"]) for p in papers]
    restored_ledger = dict(ledger, reviews=[before_qualification(u) for u in ledger["reviews"] if u["tool_id"] != "saintq"])
    require(restored_papers == json.loads(before[META[0]]) and restored_ledger == json.loads(before[META[7]]),
            "An original paper or reviewed observation changed outside the SAINTexpress implementation note")
    for path, rows in ((META[1], tools), (previous.REGISTRY, registry)):
        require([r for r in rows if r["id"] not in {TOOL,"saintq"}] == [r for r in json.loads(before[path]) if r["id"] != TOOL],
                "An unrelated tool changed in " + path)

    scope = dict(evidence, previous_catalog=BASE, counts=n, applied_papers=[PAPER], applied_labels=[TOOL],
                 new_observations=1, newly_reviewed_paper_uses=[["P029","saintq"]],
                 additional_missing_labels=["saintq"], saintq_source_record=DIR+"STUDY-SAINTQ-ROLE.json",
                 saintq_source_sha256=hashlib.sha256(raw_git(study, DIR+"STUDY-SAINTQ-ROLE.json")).hexdigest(),
                 previous_status="missing", native_commands=NATIVE, upstream_commands=UPSTREAM,
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0, required_actions=ACTION,
                 missing_labels_by_paper_count=Counter(t["paper_count"] for t in tools if t["implementation_status"] == "missing"))
    after = {p: encode(data) for p, data in zip([*META[:3], META[7], REGISTRY, SCOPE], [papers, tools, summary, ledger, registry, scope])}
    study_text = role + " " + qualification + " P029 separately used SAINTq for fragment-intensity scoring. Its implementation remains pending."
    after[HANDOVER] = handover(before[HANDOVER], study_text)
    group = (tool, {PAPER: {"use_summary": role, "primary": {"section": SECTION, "sha256": PARAGRAPH}}})
    notice = ("SAINTexpress spectral-count scoring in P032", HEADLINE, study_text, ACTION, GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [group, quantitative], None, notice))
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
