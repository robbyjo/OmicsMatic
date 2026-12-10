"""Publish the P051 RANN qualification against the frozen 250-paper inventory."""
import argparse
from collections import Counter
import json

import ballgown_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "e86497d516c6ae59aadf405077eef9ef7e6772c5"
DIR = "docs/literature/rann/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
GUIDE, NOTICE = "literature/rann/PAPERS.md", "rann-notice"
PAPER, TOOL = "P051", "rann"
PMCID, DOI = "PMC12823425", "10.1038/s41586-025-09807-0"
XML = "9182a4004117036e7be71b48cabb34755f397746ef0fe821dfad01f64fa2c129"
PARAGRAPH = "80af4122976cea28d7fe096ac068308a6fd8e6db90608889a369b0daeb6e5527"
SECTION = "Methods / Single-cell transcriptomics on human neutrophils / Neighbourhood analysis"
ENTRY = "src/main/java/org/jlinalg/cli/RannCli.java"
NATIVE = ["rann nn2", "rann graph"]
UPSTREAM = ["rann nn2-original"]
STATUS = "native-subset-validated"
DETAIL = ("Search for nearest neighbors of numeric coordinates and export ranked IDs, indices and physical distances. "
          "Build weighted undirected graphs from self-queries with explicit distance, self-edge and reciprocal-edge settings.")
ACTION = ("Use consistently scaled axes and specify the cutoff in the coordinate table's units. For repeated coordinates "
          "choose a k-d tree. For SKIP3, install RANN 2.6.2 or 2.6.3 in the selected R library. For FAIL2, inspect WARNINGS.md "
          "and correct the reported input or parameters.")
HEADLINE = ("250 papers · 601 named tools · 423 validated families (172 native, 251 upstream) · "
            "3,077 reviewed observations · 0 pending · 155 missing labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(raw, paragraph):
    blocks = raw.decode().split("\n\n")
    for old, new in (("**422 tool families**", "**423 tool families**"), ("171 native", "172 native"),
                     ("156 missing labels", "155 missing labels"), ("ballgown/REGISTRY.json", "rann/REGISTRY.json")):
        require(blocks[1].count(old) == 1, "Handover baseline changed: " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    priority, = (i for i, block in enumerate(blocks) if block.startswith("**Remaining software priorities.**"))
    require("P051 used RANN" in blocks[priority], "Previous software priority changed")
    blocks[priority] = ("**Remaining software priorities.** P032 used SAINTexpress 3.6.1 on human affinity-purification "
                        "mass spectrometry spectral counts with IgG controls. Compare the original engine with the "
                        "published bait–prey scores and identify any missing inputs. [P032 study records](msstats/P032.md) "
                        "MSFragger awaits a licensed executable for three proteomics papers. [MSFragger study records](msfragger/README.md)")
    blocks[2:2] = [paragraph + " [Study comparisons](rann/PAPERS.md)", ACTION + " [Commands](rann/NATIVE.md)"]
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
    for row in (review, use):
        require(row["evidence_paragraph_sha256"] == PARAGRAPH and row["evidence_section"] == SECTION,
                "P051 primary evidence changed")
    require(use["evidence_paragraph_index"] == 127 and use["version_reported_near_name"] == "2.6.2" and
            use["use_summary"] == review["use_summary"] and "six nearest neighbors" in use["use_summary"]
            and "250 units" in use["use_summary"], "Spatial-neighbor attribution changed")
    require(tool["papers"] == [PAPER] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Unexpected prior RANN status")
    if preflight:
        return dict(status="PREFLIGHT_ONLY", previous_catalog=BASE, expected_counts=totals(), writes=0)

    from rann_evidence import verify_evidence
    evidence = verify_evidence(study)
    qualification = evidence["study_summary"]
    role = use["use_summary"]
    for row in (use, review):
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row["implementation_scope_note"] = DETAIL + " " + qualification
        row["rann_qualification"] = SCOPE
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
    summary.update(current_effective_registry=REGISTRY, rann_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    changes = reconcile_named_coverage(tools, registry)
    require(not any(changes["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Final inventory disagrees with validated family counts")
    def before_qualification(row):
        if row["tool_id"] != TOOL:
            return row
        restored = dict(row)
        restored.pop("rann_qualification")
        restored["implementation_scope_note"] = restored.pop("superseded_implementation_scope_note")
        return restored

    restored_papers = [dict(p, tools=[before_qualification(u) for u in p["tools"]]) for p in papers]
    restored_ledger = dict(ledger, reviews=[before_qualification(u) for u in ledger["reviews"]])
    require(restored_papers == json.loads(before[META[0]]) and restored_ledger == json.loads(before[META[7]]),
            "An original paper or reviewed observation changed outside the RANN implementation note")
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
    notice = ("Spatial nearest neighbors in P051", HEADLINE, study_text, ACTION, GUIDE, NOTICE, previous.NOTICE)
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
