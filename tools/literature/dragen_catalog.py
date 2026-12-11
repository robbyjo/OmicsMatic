"""Publish the four reviewed DRAGEN roles and the scoped human DNA mapping and post-call qualification."""
import argparse
from collections import Counter
import json

import fragpipe_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "759fb2225eeaccc25ce3d5426b816b0fd1aa46c7"
DIR = "docs/literature/dragen/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
GUIDE, NOTICE, TOOL = "literature/dragen/PAPERS.md", "dragen-notice", "dragen"
ENTRY = "src/main/java/org/jlinalg/cli/DragenCli.java"
NATIVE = ["dragen trio-candidates", "dragen released-variants"]
UPSTREAM = ["dragen dragmap-index", "dragen dragmap-align", "dragen align-call-original", "dragen joint-trio-original"]
STATUS = "upstream-adapter-validated"
PAPERS = {
    "P029": ("PMC7618714", "10.1038/s41586-025-09834-x",
             "e4a97689207af74f04de28e08e53fd28f02f5589e0be6aa1fc53d12589ae281d",
             "6527f1221c6fd9e67102fe96e4da938dd9c02b027bdbf3beb309a1f0b9ec5c43",
             57, "Methods / Gene expression analysis", None),
    "P073": ("PMC11631754", "10.1038/s41588-024-02019-8",
             "1c5a9bc6f69280e434474ef1cb19729d0fb6bcbb8977c0daf6a68765553bdfe4",
             "6c5a15c7768c481e5a275ef4be3b2c912c16b389c4b9382f102a505518cdc8db",
             35, "Methods / scRNA-seq data processing and QC", "3.8.4"),
    "P208": ("PMC12808955", "10.1016/j.ajhg.2025.09.009",
             "89d54610e6bd493a525acc90eada392bf2a98f090e991e08652c33963f7b38e2",
             "6103659f4f118272e1a91bacd3e2eacefb927d77d4357388dbb1d532644fd26f",
             7, "Subjects and methods / WGS", "3.7.5"),
    "P222": ("PMC12510259", "10.1016/j.ajhg.2025.08.008",
             "61ee16460af7c0e99cc2cb7c0a5c008929f32efa3863efb62d910f55bf8e648f",
             "fbde1bc0391ca79a0cfc15852fe25be0e2a3667b6b3e321e5ff6b60c54f7091e",
             7, "Material and methods / Sample preparation and whole-genome sequencing / VWS and CPSeq cohorts", "3.7.5"),
}
ROLE = {
    "P029": "The authors aligned demultiplexed yeast RNA reads to S. cerevisiae R64-1-1 with the DRAGEN RNA "
            "app on BaseSpace and counted genes with Rsubread featureCounts. The RNA alignment remains unqualified.",
    "P073": "The paper names DRAGEN 3.8.4, Cell Ranger 7.0.1 and Freemuxlet collectively for preprocessing and "
            "QC of pooled 10x 5-prime PBMC libraries. It leaves DRAGEN’s specific operation unspecified.",
    "P208": "The authors used BaseSpace DRAGEN Germline 3.7.5 for CPSeq alignment, variant calling and QC. "
            "They generated individual gVCFs and joint-called trios with pedigrees to flag de novo candidates. "
            "The cleft-palate workbook reports 1,101 coding observations across cohorts. Other cohorts used distinct pipelines.",
    "P222": "DRAGEN Germline 3.7.5 on BaseSpace produced single-sample VCFs. The authors also used individual gVCFs "
            "and pedigree-aware joint calling to tag candidate de novo variants. The released Van der Woude syndrome "
            "workbook contains 73 published PRKCI observations at 49 sites.",
}
SCOPE_BY_PAPER = {
    "P029": "The published count matrix was inspected. The historical BaseSpace yeast RNA alignment remains unqualified.",
    "P073": "The article and released analysis code were checked. The individual DRAGEN module and pooled run remain unqualified.",
    "P208": "The native post-selection reader was checked against the published cohort table. Full trio-genotype quality fields "
            "were unavailable. CPSeq patient read alignment and pedigree calling were skipped.",
    "P222": "The native post-selection reader was checked against the published PRKCI table. The source’s uncertain inheritance "
            "category is retained. Private read alignment and pedigree calling were skipped.",
}
DETAIL = ("Illumina’s open-source DRAGMAP 1.3.0 built a DNA reference index and aligned public NA12878 reads. "
          "Native Java reviews trio DN and DQ annotations and reads both AJHG studies’ published variant tables.")
QUALIFICATION = ("The packaged mapper matched direct DRAGMAP on 1,238 primary paired-end reads and 272 singletons. "
                 "Across both workbooks, Java checked all 1,101 P208 observations and all 73 P222 observations. The native "
                 "trio review was checked against a documented DRAGEN pedigree example and quality boundaries. "
                 "Licensed DRAGEN 3.7.5 alignment, germline calling and pedigree inference were skipped. "
                 "P029 RNA alignment and P073 pooled single-cell preprocessing remain unqualified.")
ACTION = ("For SKIP3, supply the named input or runtime. For the licensed germline operations, supply your own "
          "compatible DRAGEN installation, processor, entitlement, hash table and eligible data. For FAIL2, review "
          "WARNINGS.md and the original log, correct the reported issue and retry in a new directory. "
          "Read the audit categories before interpreting a trio candidate with missing quality or frequency evidence.")
HEADLINE = ("250 papers · 602 named tools · 432 validated families (180 native, 252 upstream) · "
            "3,078 reviewed observations · 0 pending · 147 missing labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, upstream=old["upstream"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(raw):
    text = raw.decode()
    replacements = [
        ("# Omics toolbox handover, 2026-12-10", "# Omics toolbox handover, 2026-12-11"),
        ("**431 tool families**", "**432 tool families**"),
        ("251 upstream integrations", "252 upstream integrations"),
        ("148 missing labels", "147 missing labels"),
        ("[Effective registry](fragpipe/REGISTRY.json)", "[Effective registry](dragen/REGISTRY.json)"),
        ("The next priority is DRAGEN in human genomics, including the P208 cleft-palate and P222 "
         "Van der Woude studies. Assess the edition and public comparison data before a replay.",
         "The next three-paper candidate is BCL Convert. Check for an eligible sequencing run folder, "
         "sample sheet and authorized execution environment before attempting demultiplexing."),
        ("DRAGEN (four) requires an eligible licensed platform and inputs.",
         "DRAGEN’s historical callers require an eligible licensed platform and inputs. Its open-source mapper and "
         "native post-call operations now have scoped validation."),
        ("MaxQuant (six papers), Guppy (five), DRAGEN (four) and Revvity Harmony (three) also need the corresponding runtime.",
         "MaxQuant (six papers), Guppy (five) and Revvity Harmony (three) need the corresponding runtime. "
         "Historical DRAGEN Germline runs require the licensed caller."),
        ("The larger nf-core, Guppy, DRAGEN and MaxQuant gaps have documented execution or licensing constraints.",
         "Guppy, MaxQuant, the historical DRAGEN workflows and remaining nf-core pipelines have documented execution or licensing constraints."),
        ("Other missing labels include Guppy (5) and DRAGEN (4).", "Other missing labels include Guppy (5) and BCL Convert (3)."),
        ("Vendor analyses are skipped pending eligible BCL run data and a licensed DRAGEN platform.",
         "The historical vendor runs were skipped pending eligible BCL run data and a licensed DRAGEN platform. "
         "The open-source DNA mapper and post-call analyses are covered separately."),
    ]
    for old, new in replacements:
        require(text.count(old) == 1, "Handover predecessor changed: " + old)
        text = text.replace(old, new, 1)
    blocks = text.split("\n\n")
    blocks[2:2] = [DETAIL + " " + QUALIFICATION + " [Study comparisons](dragen/PAPERS.md)",
                   ACTION + " [Commands and setup](dragen/README.md)"]
    return "\n\n".join(blocks).encode()

def transition(study=None, preflight=False):
    names = [*META, SUMS, HANDOVER, previous.REGISTRY]
    before = {name: raw_git(BASE, name) for name in names}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in (*META[:3], META[7], previous.REGISTRY)]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor census changed")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    selected = {}
    for paper in papers:
        uses = [row for row in paper["tools"] if row["tool_id"] == TOOL]
        if not uses:
            continue
        pid = paper["paper_id"]
        pmc, doi, xml, paragraph, index, section, edition = PAPERS[pid]
        use, = uses
        review, = (row for row in ledger["reviews"] if (row["pmcid"], row["tool_id"]) == (pmc, TOOL))
        require((paper["pmcid"], paper["doi"], paper["xml_sha256"]) == (pmc, doi, xml)
                and review["doi"] == doi, "Paper source changed: " + pid)
        for row in [use, review]:
            require((row["evidence_paragraph_sha256"], row["evidence_paragraph_index"], row["evidence_section"],
                     row["version_reported_near_name"]) == (paragraph, index, section, edition),
                    "Primary DRAGEN use changed: " + pid)
        require(use["use_summary"] == review["use_summary"] and "DRAGEN" in use["use_summary"], "Reviewed role: " + pid)
        selected[pid] = (use, review)
    require(set(selected) == PAPERS.keys() and sum(r["tool_id"] == TOOL for r in ledger["reviews"]) == len(PAPERS),
            "Exactly four original DRAGEN observations")
    tool, = (row for row in tools if row["id"] == TOOL)
    provider, = (row for row in registry if row["id"] == TOOL)
    require(tool["papers"] == list(PAPERS) and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Unexpected prior DRAGEN status")
    handover_bytes = handover(before[HANDOVER])
    if preflight:
        return dict(status="PREFLIGHT_ONLY", previous_catalog=BASE, expected_counts=totals(), writes=0)

    from dragen_evidence import verify_evidence
    evidence = verify_evidence(study)
    for pid, pair in selected.items():
        for row in pair:
            row["superseded_use_summary"] = row["use_summary"]
            row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
            row["use_summary"] = ROLE[pid]
            row["implementation_scope_note"] = SCOPE_BY_PAPER[pid]
            row["dragen_qualification"] = SCOPE
    for row in (provider, tool):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL + " " + QUALIFICATION)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=provider["coverage_note"],
                native_commands=NATIVE, upstream_commands=UPSTREAM, public_commands=NATIVE + UPSTREAM,
                current_qualification=SCOPE, current_documentation="docs/" + GUIDE, paper_role_coverage=ROLE,
                source_roles_reviewed=len(PAPERS), public_CLI_available=True, project_adapter_available=True,
                global_CLI_dispatch_available=True, validation_note=ACTION, study_validation_note=QUALIFICATION,
                new_scoped_integration_credit=1, new_native_family_credit=0, new_upstream_family_credit=1,
                licensed_germline_execution="skipped", qualified_upstream_component="Illumina DRAGMAP 1.3.0 DNA mapping", full_study_workflows_reproduced=False)
    counts = Counter(t["implementation_status"] for t in tools)
    n = totals()
    summary.update(current_effective_registry=REGISTRY, dragen_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    repairs = reconcile_named_coverage(tools, registry)
    require(not any(repairs["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Final inventory disagrees with validated family counts")

    def rollback(row):
        if row["tool_id"] != TOOL:
            return row
        old = dict(row)
        old.pop("dragen_qualification")
        old["use_summary"] = old.pop("superseded_use_summary")
        old["implementation_scope_note"] = old.pop("superseded_implementation_scope_note")
        return old

    restored = [dict(p, tools=[rollback(u) for u in p["tools"]]) for p in papers]
    require(restored == json.loads(before[META[0]]) and dict(ledger, reviews=[rollback(u) for u in ledger["reviews"]])
            == json.loads(before[META[7]]), "A paper or observation changed outside the four identified uses")
    for path, rows in ((META[1], tools), (previous.REGISTRY, registry)):
        require([r for r in rows if r["id"] != TOOL] == [r for r in json.loads(before[path]) if r["id"] != TOOL],
                "An unrelated tool changed in " + path)
    scope = dict(evidence, previous_catalog=BASE, counts=n, applied_papers=list(PAPERS), applied_labels=[TOOL],
                 new_observations=0, previous_status="missing", native_commands=NATIVE, upstream_commands=UPSTREAM,
                 qualified_family_credit=1, new_native_family_credit=0, new_upstream_family_credit=1,
                 historical_vendor_workflows_qualified=False, required_actions=ACTION,
                 missing_labels_by_paper_count=Counter(t["paper_count"] for t in tools if t["implementation_status"] == "missing"))
    after = {p: encode(data) for p, data in zip([*META[:3], META[7], REGISTRY, SCOPE], [papers, tools, summary, ledger, registry, scope])}
    after[HANDOVER] = handover_bytes
    roles = {pid: {"use_summary": ROLE[pid], "primary": {"section": source[5], "sha256": source[3]}}
             for pid, source in PAPERS.items()}
    notice = ("DRAGEN across four papers, with public human DNA mapping and AJHG trio comparisons", HEADLINE, DETAIL + " " + QUALIFICATION,
              ACTION, GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", help="Full immutable Git commit containing the source and verified comparisons")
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
