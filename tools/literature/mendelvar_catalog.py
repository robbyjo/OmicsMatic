"""Publish the tested MendelVar operations for the hypothyroidism GWAS in P120."""
import argparse
from collections import Counter
import json

import p040_spatial_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "d77e42a7c0faefd02f3e2edae31ccedb178b2755"
DIR = "docs/literature/mendelvar/"
GUIDE = "literature/mendelvar/README.md"
SCOPE, REGISTRY = DIR + "CATALOG-SCOPE.json", DIR + "REGISTRY.json"
NOTICE = "mendelvar-notice"
ANCHOR = "0876f6544d61b4752c7b0ec8d16ad276cd0c944edc68c1e52fa429f14cef05a7"
ROLE = ("The authors examined intervals extending 1 Mb on each side of the lead variants using MendelVar and a "
        "1000 Genomes European reference. They searched OMIM disease descriptions and Human Phenotype Ontology "
        "or Disease Ontology descriptions for thyroid, immune or immuno.")
ACTION = ("Choose the correct genome build for each input. Table 7 uses GRCh38 and Table 17 uses GRCh37. "
          "Table 17 retains genes supported by at least two methods. Rebuilding OMIM annotations requires your "
          "own authorized access. For SKIP3 restore the missing input, annotation or runtime. For FAIL2 inspect "
          "WARNINGS.md and the original log, correct the identified problem and rerun in a new output directory.")


def totals():
    prior = previous.totals()
    return dict(prior, scoped_families=prior["scoped_families"] + 1,
                upstream=prior["upstream"] + 1, missing_labels=prior["missing_labels"] - 1)


def handover(original, description):
    blocks = original.decode().split("\n\n")
    for old, new in (("**439 tool families**","**440 tool families**"),
                     ("255 upstream integrations","256 upstream integrations"),
                     ("140 missing labels","139 missing labels"),
                     ("p040-spatial/REGISTRY.json","mendelvar/REGISTRY.json")):
        require(blocks[1].count(old) == 1, "Previous catalog headline changed")
        blocks[1] = blocks[1].replace(old, new)
    blocks[2:2] = [description + " [Hypothyroidism study](mendelvar/PAPERS.md)",
                   ACTION + " [MendelVar commands and recovery](mendelvar/README.md)"]
    priority = next(i for i, s in enumerate(blocks) if s.startswith("**Remaining software priorities.**"))
    keep = blocks[priority].index("NS-Forest (P096)")
    blocks[priority] = "**Remaining software priorities.** " + blocks[priority][keep:]
    blocks[priority] = blocks[priority].replace(
        "reported 202 pediatric and 196 adult minimal marker genes",
        "reported 202 pediatric and 196 adult cell-type–marker pairs")
    start = blocks[priority].index("[MendelVar reference input and output]")
    end = blocks[priority].index("[P096 marker sheets]", start)
    blocks[priority] = blocks[priority][:start] + blocks[priority][end:]
    inputs = next(i for i, s in enumerate(blocks) if s.startswith("**MendelVar inputs.**"))
    blocks[inputs] = (
        "**Remaining MendelVar study inputs.** A full historical replay requires the authors’ original reference "
        "versions and appropriately licensed disease annotations. The published workbook and the smaller public "
        "annotation set are available now. Searching that set with the paper’s three keywords and the archived "
        "ontology releases selected 95 distinct locus–gene pairs, 16 of which also have a published combined-evidence flag. "
        "[Study comparison](mendelvar/PAPERS.md) · [Reference and license instructions](mendelvar/UPSTREAM.md)")
    return "\n\n".join(blocks).encode()


def transition(study):
    from mendelvar_evidence import verify_evidence
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, previous.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in (*META[:3], META[7], previous.REGISTRY)]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Previous counts differ")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    evidence = verify_evidence(study)
    paper, = (p for p in papers if p["paper_id"] == "P120")
    require(paper["pmcid"] == "PMC12695664" and paper["doi"] == "10.1038/s41588-025-02410-z" and
            paper["xml_sha256"] == "d81649b4a54ce2a23ed5d31137ef22c872736b5e5001859e62f81446cfe68afe", "Study identity differs")
    use, = (u for u in paper["tools"] if u["tool_id"] == "mendelvar")
    review, = (u for u in ledger["reviews"] if u["pmcid"] == paper["pmcid"] and u["tool_id"] == "mendelvar")
    require(use["evidence_paragraph_index"] == 28 and use["evidence_section"] == "Methods / Gene mapping" and
            use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == ANCHOR and
            use["version_reported_near_name"] is None and use["use_summary"] == review["use_summary"], "Primary role changed")
    scope = evidence["qualified_scope"]
    for row in (use, review):
        row["superseded_use_summary"] = row["use_summary"]
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row.update(use_summary=ROLE, implementation_scope_note=scope, mendelvar_qualification=SCOPE)
    tool, = (t for t in tools if t["id"] == "mendelvar")
    provider, = (t for t in registry if t["id"] == "mendelvar")
    require(tool["papers"] == ["P120"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Provider was already credited")
    entry = "src/main/java/org/jlinalg/cli/MendelVarCli.java"
    status = "upstream-adapter-validated"
    for row in (tool, provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=status, existing_source=entry, coverage_note=scope)
    native = evidence["native_commands"]
    upstream = evidence["upstream_commands"]
    tool.update(provider, implementation_status=status, implementation_source=entry, implementation_scope=scope,
                native_commands=native, upstream_commands=upstream, public_commands=native+upstream,
                current_qualification=SCOPE, current_documentation="docs/"+GUIDE,
                source_roles_reviewed=1, paper_role_coverage={"P120": ROLE}, validation_note=ACTION,
                study_validation_note=scope, public_CLI_available=True, global_CLI_dispatch_available=True,
                project_adapter_available=True, native_workflow_available=True, new_scoped_integration_credit=1,
                new_native_family_credit=0, new_upstream_family_credit=1, full_study_workflows_reproduced=False)
    counts = Counter(t["implementation_status"] for t in tools)
    census = totals()
    summary.update(current_effective_registry=REGISTRY, mendelvar_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"], upstream=census["upstream"],
        scoped=census["scoped_families"], including_existing_adapters=census["scoped_families"]+counts["existing-adapter"])
    corrections = reconcile_named_coverage(tools, registry)
    require(not any(corrections["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == census,
            "Provider reconciliation or updated counts differ")
    extension = summary["released_code_extension"]
    require(extension["combined_distinct_tools"] == 615 and extension["combined_documented_observations"] == 3092,
            "Release-only observations changed")
    persisted = dict(evidence, previous_catalog=BASE, counts=census, applied_papers=["P120"], applied_labels=["mendelvar"],
                     new_observations=0, new_native_family_credit=0, new_upstream_family_credit=1, required_actions=ACTION)
    after = {p: encode(v) for p,v in zip([*META[:3], META[7], REGISTRY, SCOPE], [papers,tools,summary,ledger,registry,persisted])}
    description = evidence["summary"]
    after[HANDOVER] = handover(before[HANDOVER], description)
    headline = ("250 papers · 615 distinct tool names · 440 validated families (184 native, 256 upstream) · "
                "3,078 article-text uses plus 14 released-code uses · 3,092 documented observations · 139 missing article-text labels")
    roles = {"P120": {"use_summary": ROLE, "primary": {"section": use["evidence_section"], "sha256": ANCHOR}}}
    notice = ("MendelVar in the hypothyroidism GWAS", headline, description, ACTION, GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool,roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", required=True)
    modes = parser.add_mutually_exclusive_group(required=True)
    for mode in ("plan", "apply", "check"):
        modes.add_argument("--"+mode, action="store_true")
    args = parser.parse_args()
    before, after = transition(args.study)
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(dict(study=args.study, counts=totals(), paths=sorted(after))))
