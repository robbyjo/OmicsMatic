"""Publish the two FragPipe study roles against the fixed 250-paper catalog."""
import argparse
from collections import Counter
import json

import majiqtl_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "9ed5517fae16e7b03054501ca2dec464548c0520"
DIR = "docs/literature/fragpipe/"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
GUIDE, NOTICE, TOOL = "literature/fragpipe/PAPERS.md", "fragpipe-notice", "fragpipe"
ENTRY = "src/main/java/org/jlinalg/cli/FragPipeCli.java"
NATIVE = ["fragpipe protein-matrix", "fragpipe reprint"]
UPSTREAM = ["fragpipe check-centroid-original", "fragpipe run-original", "fragpipe dry-run-original"]
STATUS = "native-subset-validated"
PAPERS = {
    "P027": ("PMC12779559", "10.1038/s41586-025-09853-8",
             "5c7736fa8079efb345b09556dc4290f29b89ffc1ea02f7c7026616798b8c6fa1",
             "37665a75df2e8b9ddc641b1d610fcc57e31dc0f2cc46912098cbeddfa491ccba", 49, "Methods / IP–MS", "18.0"),
    "P133": ("PMC12695660", "10.1038/s41588-025-02388-8",
             "f70438623e8599bd86e6c1b747ee584bd36e8afbc84d715badca1641edf29f25",
             "977b932e4463c915150cdc272809613c2bc2899b16941a8dc9ae62d46e8a0f01", 29, "Methods / Mass spectrometry", None),
}
ROLE = {
    "P027": "The authors used FragPipe 18.0 for the MSFragger search and PeptideProphet filtering of spectra "
            "from the human CAAP1 co-immunoprecipitation experiment. Supplementary Table 4 reports peptide "
            "counts for 2,041 proteins in the control and CAAP1 samples.",
    "P133": "The authors used FragPipe’s default label-free workflow with human UniProt, contaminants and decoys. "
            "PeptideProphet and ProteinProphet validated identifications at 1% FDR. The released protein report "
            "contains five quantitative measures for 3,857 protein groups across six runs. The paper leaves the "
            "FragPipe and MSFragger editions unspecified.",
}
DETAIL = ("Native Java extracts experiment-level values from FragPipe protein reports and generates REPRINT "
          "spectral-count and razor-intensity tables. The original FragPipe 24 reader classified independent centroided and profile spectrum controls. "
          "The headless adapter invokes the installed FragPipe for execution or planning and records missing engines.")
QUALIFICATION = ("All 115,710 P133 measurement cells matched the five source projections. Both published REPRINT "
                 "tables from independent PXD083610 matched the native output, covering 6,118 spectral-count rows "
                 "and 5,816 intensity rows. The authors’ raw-to-protein searches in P027 and P133 were skipped.")
ACTION = ("For SKIP3, restore the named input or configure your own licensed MSFragger for the chosen edition. "
          "P133’s deposited FASTA contains submission metadata. Obtain the authentic search database and workflow "
          "for a historical replay. Use the reviewed sample mapping for P133’s numbered runs. For FAIL2, inspect "
          "WARNINGS.md and original.log, correct the reported issue "
          "and retry in a new directory. An upstream dry run produces a plan.")
HEADLINE = ("250 papers · 602 named tools · 431 validated families (180 native, 251 upstream) · "
            "3,078 reviewed observations · 0 pending · 148 missing labels")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(raw):
    text = raw.decode()
    replacements = [
        ("**430 tool families**", "**431 tool families**"),
        ("179 native Java families", "180 native Java families"),
        ("149 missing labels", "148 missing labels"),
        ("[Effective registry](majiqtl/REGISTRY.json)", "[Effective registry](fragpipe/REGISTRY.json)"),
        ("FragPipe orchestrated proteomics analysis in two papers. P133 used its label-free workflow in a study "
         "of human prostate cancer. MSFragger remains a three-paper priority requiring a licensed executable.",
         "MSFragger remains pending for three proteomics papers. Its licensed search was skipped per the user’s "
         "decision. The next priority is DRAGEN in human genomics, including the P208 cleft-palate and P222 "
         "Van der Woude studies. Assess the edition and public comparison data before a replay. MaxQuant (six "
         "papers) and Guppy (five) remain pending with vendor runtime requirements."),
        ("MAJIQTL association and effect estimation remain open.",
         "MAJIQTL association and effect estimation now have a scoped qualification. [MAJIQTL workflows](majiqtl/README.md)"),
        ("The three cataloged MSFragger uses still require a licensed search executable and FragPipe orchestration remains open.",
         "The three cataloged MSFragger searches remain skipped. FragPipe’s headless adapter records this missing prerequisite."),
        ("The largest missing labels by paper count include nf-core (6), Guppy (5) and DRAGEN (4).",
         "Other missing labels include Guppy (5) and DRAGEN (4). The application of nf-core to specific study pipelines remains open."),
        ("The MAJIQTL association workflow and the historical MAJIQ-CAT portal discrepancy remain open.",
         "The historical MAJIQ-CAT portal discrepancy remains open. MAJIQTL has a separately validated association workflow."),
        ("The catalog adds eight source-reviewed uses of four missing upstream tools across P027, P038 and P133.",
         "The earlier MetaboAnalyst review added eight source-reviewed uses across P027, P038 and P133."),
        ("MAJIQTL (P190) and the MAJIQ-CAT portal (P223) now have separate pending entries. MAJIQTL needs a "
         "downstream association and effect-estimation comparison.",
         "MAJIQTL (P190) now has downstream association and effect-estimation comparisons. The historical "
         "MAJIQ-CAT portal exports for P223 remain pending."),
        ("RNA-splicing follow-up includes MAJIQTL association testing, the MAJIQ-CAT tissue comparison and the "
         "original P027 read-to-fit reproduction.", "RNA-splicing follow-up includes the historical MAJIQ-CAT comparison and the "
         "original P027 read-to-fit reproduction. MAJIQTL association testing has since been qualified."),
    ]
    for old, new in replacements:
        require(text.count(old) == 1, "Handover predecessor changed: " + old)
        text = text.replace(old, new, 1)
    blocks = text.split("\n\n")
    blocks[2:2] = [DETAIL + " " + QUALIFICATION + " [Study comparisons](fragpipe/PAPERS.md)",
                   ACTION + " [Commands and setup](fragpipe/README.md)"]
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
                    "Primary FragPipe use changed: " + pid)
        require(use["use_summary"] == review["use_summary"] and "FragPipe" in use["use_summary"], "Reviewed role: " + pid)
        selected[pid] = (use, review)
    require(set(selected) == PAPERS.keys() and sum(r["tool_id"] == TOOL for r in ledger["reviews"]) == 2,
            "Exactly two original FragPipe observations")
    tool, = (row for row in tools if row["id"] == TOOL)
    provider, = (row for row in registry if row["id"] == TOOL)
    require(tool["papers"] == list(PAPERS) and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Unexpected prior FragPipe status")
    handover_bytes = handover(before[HANDOVER])
    if preflight:
        return dict(status="PREFLIGHT_ONLY", previous_catalog=BASE, expected_counts=totals(), writes=0)

    from fragpipe_evidence import verify_evidence
    evidence = verify_evidence(study)
    for pid, pair in selected.items():
        for row in pair:
            row["superseded_use_summary"] = row["use_summary"]
            row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
            row["use_summary"] = ROLE[pid]
            row["implementation_scope_note"] = DETAIL + " " + QUALIFICATION
            row["fragpipe_qualification"] = SCOPE
    for row in (provider, tool):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL + " " + QUALIFICATION)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=provider["coverage_note"],
                native_commands=NATIVE, upstream_commands=UPSTREAM, public_commands=NATIVE + UPSTREAM,
                current_qualification=SCOPE, current_documentation="docs/" + GUIDE, paper_role_coverage=ROLE,
                source_roles_reviewed=2, public_CLI_available=True, project_adapter_available=True,
                global_CLI_dispatch_available=True, validation_note=ACTION, study_validation_note=QUALIFICATION,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                raw_search_execution="skipped", full_study_workflows_reproduced=False)
    counts = Counter(t["implementation_status"] for t in tools)
    n = totals()
    summary.update(current_effective_registry=REGISTRY, fragpipe_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    repairs = reconcile_named_coverage(tools, registry)
    require(not any(repairs["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Final inventory disagrees with validated family counts")

    def rollback(row):
        if row["tool_id"] != TOOL:
            return row
        old = dict(row)
        old.pop("fragpipe_qualification")
        old["use_summary"] = old.pop("superseded_use_summary")
        old["implementation_scope_note"] = old.pop("superseded_implementation_scope_note")
        return old

    restored = [dict(p, tools=[rollback(u) for u in p["tools"]]) for p in papers]
    require(restored == json.loads(before[META[0]]) and dict(ledger, reviews=[rollback(u) for u in ledger["reviews"]])
            == json.loads(before[META[7]]), "A paper or observation changed outside the two identified uses")
    for path, rows in ((META[1], tools), (previous.REGISTRY, registry)):
        require([r for r in rows if r["id"] != TOOL] == [r for r in json.loads(before[path]) if r["id"] != TOOL],
                "An unrelated tool changed in " + path)
    scope = dict(evidence, previous_catalog=BASE, counts=n, applied_papers=list(PAPERS), applied_labels=[TOOL],
                 new_observations=0, previous_status="missing", native_commands=NATIVE, upstream_commands=UPSTREAM,
                 qualified_family_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                 historical_searches_qualified=False, required_actions=ACTION,
                 missing_labels_by_paper_count=Counter(t["paper_count"] for t in tools if t["implementation_status"] == "missing"))
    after = {p: encode(data) for p, data in zip([*META[:3], META[7], REGISTRY, SCOPE], [papers, tools, summary, ledger, registry, scope])}
    after[HANDOVER] = handover_bytes
    roles = {pid: {"use_summary": ROLE[pid], "primary": {"section": source[5], "sha256": source[3]}}
             for pid, source in PAPERS.items()}
    notice = ("FragPipe in the P027 and P133 human proteomics studies", HEADLINE, DETAIL + " " + QUALIFICATION,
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
