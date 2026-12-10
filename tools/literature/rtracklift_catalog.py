"""Publish the P201 Bioconductor liftOver qualification against the frozen 250-paper inventory."""
import argparse
from collections import Counter
import json

import moscovery_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "bc2661f3131c36eb9cf9a2c5f2f91533347e8ecc"
DIR = "docs/literature/rtracklayer-liftover/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
GUIDE, NOTICE = "literature/rtracklayer-liftover/PAPERS.md", "liftover-r-notice"
PAPER, TOOL = "P201", "liftover-r-workflow"
PMCID, DOI = "PMC11568790", "10.1016/j.ajhg.2024.09.004"
XML = "405d53aae833dabbdca2d4dcf82fd0ce5d250102cd27c27f0e707acbb3b4163f"
PARAGRAPH = "e9fbe85a71da9f6b4e608bbf694d921fbb71fa1c282c794e81a28f80b435a4bc"
SECTION = "Subjects, material, and methods / Identifying shared cis-sQTLs and differences in effect sizes"
ENTRY = "src/main/java/org/jlinalg/cli/RTrackLiftCli.java"
NATIVE = ["liftover-r ranges"]
UPSTREAM = ["liftover-r ranges-original","liftover-r catalog-original"]
STATUS = "native-subset-validated"
DETAIL = ("Map one-based genomic ranges through each aligned chain block, retaining input order, strand, "
          "metadata, multiple hits and unmapped rows. Run the original R engine or the Bioconductor "
          "1.26.0 GWAS Catalog workflow with its complete S4 object.")
ACTION = ("Select the chain in the input-to-output direction. Review counts.tsv for zero or multiple "
          "hits before joining by rsID or splicing event. Harmonize effect alleles separately. Use hg19 "
          "to hg38 for BLUEPRINT. The packaged GWAS Catalog example runs hg38 to hg19. "
          "SKIP3 flags an absent R runtime, the native chain or a requested GWAS Catalog RDS. "
          "FAIL2 includes missing range tables, a missing ranges-original chain, and invalid data. "
          "Read WARNINGS.md, restore the named prerequisite or correct the input, then retry in a fresh directory.")
HEADLINE = ("250 papers · 602 named tools · 429 validated families (178 native, 251 upstream) · "
            "3,078 reviewed observations · 0 pending · 150 missing labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(raw, paragraph):
    blocks = raw.decode().split("\n\n")
    for old,new in (("**428 tool families**","**429 tool families**"),("177 native","178 native"),
                    ("151 missing labels","150 missing labels"),("moscovery/REGISTRY.json","rtracklayer-liftover/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Handover baseline changed: "+old)
        blocks[1]=blocks[1].replace(old,new,1)
    i,=(i for i,b in enumerate(blocks) if b.startswith("**Remaining software priorities.**"))
    require("P201 converted BLUEPRINT" in blocks[i],"Previous priority changed")
    blocks[i]=("**Remaining software priorities.** P190 used MAJIQTL to map human splicing QTLs. "
               "Its association model and weighted testing are a distinct implementation target from "
               "the MAJIQ splicing quantifier. MSFragger remains a three-paper proteomics priority "
               "requiring a licensed executable. [AJHG splicing QTL study](https://doi.org/10.1016/j.ajhg.2025.10.012) · "
               "[MSFragger setup](msfragger/README.md)")
    blocks[2:2]=[paragraph+" [Study comparisons](rtracklayer-liftover/PAPERS.md)",
                 ACTION+" [Commands](rtracklayer-liftover/README.md)"]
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
            "P201 primary evidence changed")
    require(use["evidence_paragraph_index"] == 15 and use["version_reported_near_name"] == "1.26.0" and
            use["use_summary"] == review["use_summary"] and "BLUEPRINT" in use["use_summary"],
            "Original Bioconductor liftOver attribution changed")
    require(tool["papers"] == [PAPER] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Unexpected prior Bioconductor liftOver status")
    if preflight:
        return dict(status="PREFLIGHT_ONLY", previous_catalog=BASE, expected_counts=totals(), writes=0)

    from rtracklift_evidence import verify_evidence
    evidence = verify_evidence(study)
    qualification = evidence["study_summary"]
    role = evidence["reviewed_study_role"]
    for row in (use, review):
        row["superseded_use_summary"] = row["use_summary"]
        row["use_summary"] = role
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row["implementation_scope_note"] = DETAIL + " " + qualification
        row["liftover_r_qualification"] = SCOPE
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
    summary.update(current_effective_registry=REGISTRY, liftover_r_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    changes = reconcile_named_coverage(tools, registry)
    require(not any(changes["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Final inventory disagrees with validated family counts")
    def before_qualification(row):
        if row["tool_id"] != TOOL:
            return row
        restored = dict(row)
        restored.pop("liftover_r_qualification")
        restored["use_summary"] = restored.pop("superseded_use_summary")
        restored["implementation_scope_note"] = restored.pop("superseded_implementation_scope_note")
        return restored

    restored_papers = [dict(p, tools=[before_qualification(u) for u in p["tools"]]) for p in papers]
    restored_ledger = dict(ledger, reviews=[before_qualification(u) for u in ledger["reviews"]])
    require(restored_papers == json.loads(before[META[0]]) and restored_ledger == json.loads(before[META[7]]),
            "An original paper or reviewed observation changed outside the Bioconductor liftOver implementation note")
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
    notice = ("Genome assembly conversion for splicing QTLs in P201", HEADLINE, study_text, ACTION, GUIDE, NOTICE, previous.NOTICE)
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
