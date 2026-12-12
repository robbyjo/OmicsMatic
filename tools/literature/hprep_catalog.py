"""Reconcile the P046 HPRep method and its validated Java operations and upstream workflow."""
import argparse
import json
import re
from collections import Counter

import pycistarget_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, DATA, META, SUMS, HANDOVER = previous.ROOT, previous.DATA, previous.META, previous.SUMS, previous.HANDOVER
BASE = "a9dc64ab0b0a9ae5a09bc27321994659a29360e5"
DIR = "docs/literature/hprep/"
GUIDE = "literature/hprep/README.md"
SCOPE, REGISTRY = DIR + "CATALOG-SCOPE.json", DIR + "REGISTRY.json"
NOTICE = "hprep-notice"
STATUS = "native-subset-validated"
ROLE = ("The authors used HPRep to assess concordance among biological replicates of H3K4me3 PLAC-seq libraries "
        "from four developing human cortex cell types. They compared libraries after sampling roughly ten million usable "
        "reads per sample. Extended Data Fig. 1f shows their 12-library correlation heatmap.")
ACTION = ("Supply normalized contacts and one anchor list per library. Use hprep anchors to generate the list from a "
          "peak BED with matching autosomes and resolution. For trained Java or original scoring, "
          "record the chromosome 1 calibration pair and seed. Original normalization requires the specified HPRep R "
          "source and compatible statistical packages. If the positive-Poisson fit fails with VGAM 1.1-14, use the verified R 3.6.3 / VGAM 1.1-3 environment. For SKIP3 restore the named input or runtime. For FAIL2 inspect "
          "the model or chromosome diagnostic, correct the cause and retry in a fresh output directory.")


def totals(prior):
    return dict(prior, scoped_families=prior["scoped_families"] + 1, native=prior["native"] + 1,
                missing_labels=prior["missing_labels"] - 1)


def handover(before, summary, prior, census, registry):
    blocks = before.decode().split("\n\n")
    interim = [i for i, text in enumerate(blocks) if text.startswith("**HPRep validation in progress.**")]
    require(len(interim) == 1, "Expected exactly one pending HPRep study notice")
    del blocks[interim[0]]
    for old, new in (
        (f'**{prior["scoped_families"]} tool families**', f'**{census["scoped_families"]} tool families**'),
        (f'{prior["native"]} native Java families', f'{census["native"]} native Java families'),
        (f'{prior["missing_labels"]} missing labels', f'{census["missing_labels"]} missing labels'),
        (registry.removeprefix("docs/literature/"), "hprep/REGISTRY.json")
    ):
        require(blocks[1].count(old) == 1, "Unexpected base handover field: " + old)
        blocks[1] = blocks[1].replace(old, new)
    blocks[2:2] = [summary + " [Study evidence](hprep/README.md)",
                   ACTION + " [Commands and required inputs](hprep/README.md)"]
    priority = [i for i, block in enumerate(blocks) if block.startswith("**Remaining software priorities.** HPRep (P046)")]
    require(len(priority) == 1, "Expected one interim priority for HPRep")
    del blocks[priority[0]]
    blocks.insert(4, "**Next implementation priority.** Statsmodels appears in six papers. Start with P084’s "
                  "covariate-adjusted binomial and ordinary least-squares models using statsmodels 0.13.2. "
                  "P240 provides a second binomial enrollment analysis. P009 lists the package without assigning "
                  "it a specific calculation. Within NumPy, P062’s square-root transformation of normalized "
                  "counts and P204’s allele-frequency and linkage-disequilibrium calculations still need "
                  "study-specific implementations or validation. [Paper roles and versions](numerical-package-review/README.md)")
    blocks.insert(5, "**Runs skipped by request.** BCL Convert’s original demultiplexing was skipped in three "
                  "papers. Public FASTQs support checks of 512 read pairs across four runs. Repeating the original "
                  "conversion requires an eligible installation, an instrument run folder and its sample sheet. "
                  "MaxQuant and MSFragger remain pending licensed execution. CIBERSORTx users supply their own "
                  "license and private runtime configuration. [BCL Convert public-data checks](bcl-convert/PAPERS.md) · "
                  "[CIBERSORTx requirements](cibersortx/README.md)")
    return "\n\n".join(blocks).encode()


def read_baseline(base):
    require(re.fullmatch(r"[0-9a-f]{40}", base), "Supply an immutable catalog commit")
    before = {p: raw_git(base, p) for p in [*META, SUMS, HANDOVER]}
    papers, tools, summary, ledger = (json.loads(before[p]) for p in (*META[:3], META[7]))
    registry = summary["current_effective_registry"]
    require(re.fullmatch(r"docs/literature/[a-zA-Z0-9_-]+/REGISTRY\.json", registry), "Unexpected registry path")
    before[registry] = raw_git(base, registry)
    providers = json.loads(before[registry])
    prior = validate(papers, tools, summary, ledger, providers)
    notice = re.search(rb'<body><aside id="([a-z0-9_-]+)"', before[META[8]])
    require(notice is not None, "Missing previous browser notice")
    return before, papers, tools, summary, ledger, providers, registry, prior, notice[1].decode()


def transition(commit, base):
    from hprep_evidence import verify_evidence
    before, papers, tools, summary, ledger, providers, registry, prior, notice_id = read_baseline(base)
    old_extension = dict(summary["released_code_extension"])
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    proof = verify_evidence(commit)
    paper, = (p for p in papers if p["paper_id"] == "P046")
    use, = (u for u in paper["tools"] if u["tool_id"] == "hprep")
    reviewed, = (u for u in ledger["reviews"] if u["pmcid"] == paper["pmcid"] and u["tool_id"] == "hprep")
    source = proof["article"]
    require(paper["doi"] == source["doi"] and paper["xml_sha256"] == source["xml_sha256"], "P046 source differs")
    require(use["evidence_paragraph_index"] == source["methods"]["index"] == 37,
            "Recorded method paragraph index differs")
    for row in (use, reviewed):
        require(row["evidence_paragraph_sha256"] == source["methods"]["sha256"], "Method evidence differs")
        row["superseded_use_summary"] = row["use_summary"]
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row.update(use_summary=ROLE, implementation_scope_note=proof["qualified_scope"],
                   hprep_qualification=SCOPE)
    tool, = (t for t in tools if t["id"] == "hprep")
    provider, = (t for t in providers if t["id"] == "hprep")
    require(tool["papers"] == ["P046"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Wrong tool or prior credit")
    for row in (tool,provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    entry = "src/main/java/org/jlinalg/cli/HpRepCli.java"
    provider.update(current_coverage=STATUS, existing_source=entry, coverage_note=proof["qualified_scope"])
    tool.update(provider, implementation_status=STATUS, implementation_source=entry, implementation_scope=proof["qualified_scope"],
                native_commands=proof["native_commands"], upstream_commands=proof["upstream_commands"],
                public_commands=proof["native_commands"]+proof["upstream_commands"], current_qualification=SCOPE,
                current_documentation="docs/"+GUIDE, source_roles_reviewed=1, paper_role_coverage={"P046":ROLE},
                validation_note=ACTION, study_validation_note=proof["summary"], public_CLI_available=True,
                global_CLI_dispatch_available=True, project_adapter_available=True, native_workflow_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                full_study_workflows_reproduced=proof["full_study_workflows_reproduced"])
    counts=Counter(t["implementation_status"] for t in tools)
    census=totals(prior)
    summary.update(current_effective_registry=REGISTRY, hprep_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"], upstream=census["upstream"],
        scoped=census["scoped_families"], including_existing_adapters=census["scoped_families"]+counts["existing-adapter"])
    corrected = reconcile_named_coverage(tools,providers)
    require(not any(corrected["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers) == census, "New inventory counts differ")
    extension=summary["released_code_extension"]
    require(extension == old_extension,
            "Released-code census changed")
    scope=dict(proof, previous_catalog=base, counts=census, applied_papers=["P046"], applied_labels=["hprep"],
               new_observations=0, new_native_family_credit=1, new_upstream_family_credit=0, required_actions=ACTION)
    values=(papers,tools,summary,ledger,providers,scope)
    after={p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE],values)}
    after[HANDOVER]=handover(before[HANDOVER],proof["summary"],prior,census,registry)
    headline=(f"{census['papers']} papers · {extension['combined_distinct_tools']} distinct tool names · "
              f"{census['scoped_families']} validated families ({census['native']} native, {census['upstream']} upstream) · "
              f"{census['observations']:,} article-text uses plus {extension['combined_documented_observations'] - census['observations']} released-code uses · "
              f"{extension['combined_documented_observations']:,} documented observations · {census['missing_labels']} missing article-text labels")
    roles={"P046":{"use_summary":ROLE, "primary":{"section":source["methods"]["section"],"sha256":source["methods"]["sha256"]}}}
    notice=("HPRep concordance of human cortex PLAC-seq libraries",headline,proof["summary"],ACTION,GUIDE,NOTICE,notice_id)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles)],None,notice))
    update_checksums(before,after)
    return before,after,census


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--study",required=True)
    ap.add_argument("--base", default=BASE, help="Immutable current catalog snapshot before HPRep admission")
    mode=ap.add_mutually_exclusive_group(required=True)
    for s in ("plan","apply","check"):
        mode.add_argument("--"+s,action="store_true")
    opts=ap.parse_args()
    before,after,census=transition(opts.study,opts.base)
    if not opts.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, opts.apply)
    print(json.dumps(dict(scientific_commit=opts.study,counts=census,paths=sorted(after))))
