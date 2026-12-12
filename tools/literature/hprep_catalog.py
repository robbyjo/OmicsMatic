"""Reconcile the P046 HPRep method and its validated Java operations and upstream workflow."""
import argparse
import json
from collections import Counter

import pycistarget_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, DATA, META, SUMS, HANDOVER = previous.ROOT, previous.DATA, previous.META, previous.SUMS, previous.HANDOVER
BASE = "f931d002170ba01849e6e9ab8b575bb96e754410"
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


def totals():
    t = previous.totals()
    return dict(t, scoped_families=t["scoped_families"] + 1, native=t["native"] + 1,
                missing_labels=t["missing_labels"] - 1)


def handover(before, summary):
    blocks = before.decode().split("\n\n")
    require(blocks[2].startswith("**HPRep validation in progress.**"),"Published interim HPRep handover is missing")
    del blocks[2]
    for a,b in (("**443 tool families**","**444 tool families**"),("184 native Java families","185 native Java families"),
                ("136 missing labels","135 missing labels"),("pycistarget/REGISTRY.json","hprep/REGISTRY.json")):
        require(blocks[1].count(a)==1, "Unexpected base handover")
        blocks[1] = blocks[1].replace(a,b)
    blocks[2:2] = [summary + " [Study evidence](hprep/README.md)",
                   ACTION + " [Commands and required inputs](hprep/README.md)"]
    priorities = next(i for i,b in enumerate(blocks) if b.startswith("**Remaining software priorities.**"))
    blocks[priorities] = (
        "**Remaining software priorities.** In the Alzheimer’s study P062, the authors used PyWGCNA 2.2.1 "
        "to identify ten coexpression modules in mouse excitatory neurons. Start with the study’s GEO deposit "
        "GSE292137, which lists 18 mouse samples with count matrices, and compare the reconstructed modules with "
        "Extended Data Fig. 5c,d. The source workbook covers panels a, f, j and n. Record the selected cells, "
        "expression matrix and network settings. The authors link the package tutorial and report no custom analysis "
        "code. [Methods and figure](https://doi.org/10.1038/s41586-026-10964-z) · "
        "[Study data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE292137)")
    return "\n\n".join(blocks).encode()


def transition(commit):
    from hprep_evidence import verify_evidence
    before = {p: raw_git(BASE,p) for p in [*META,SUMS,previous.REGISTRY]}
    # The handover reports measured HPRep milestones between the two catalog admissions.
    before[HANDOVER] = raw_git(commit, HANDOVER)
    papers, tools, summary, ledger, providers = (json.loads(before[p]) for p in (*META[:3],META[7],previous.REGISTRY))
    require(validate(papers,tools,summary,ledger,providers) == previous.totals(), "Previous coverage changed")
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
    census=totals()
    summary.update(current_effective_registry=REGISTRY, hprep_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"], upstream=census["upstream"],
        scoped=census["scoped_families"], including_existing_adapters=census["scoped_families"]+counts["existing-adapter"])
    corrected = reconcile_named_coverage(tools,providers)
    require(not any(corrected["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers) == census, "New inventory counts differ")
    extension=summary["released_code_extension"]
    require(extension["combined_distinct_tools"] == 615 and extension["combined_documented_observations"] == 3092,
            "Released-code census changed")
    scope=dict(proof, previous_catalog=BASE, counts=census, applied_papers=["P046"], applied_labels=["hprep"],
               new_observations=0, new_native_family_credit=1, new_upstream_family_credit=0, required_actions=ACTION)
    values=(papers,tools,summary,ledger,providers,scope)
    after={p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE],values)}
    after[HANDOVER]=handover(before[HANDOVER],proof["summary"])
    headline=("250 papers · 615 distinct tool names · 444 validated families (185 native, 259 upstream) · "
              "3,078 article-text uses plus 14 released-code uses · 3,092 documented observations · 135 missing article-text labels")
    roles={"P046":{"use_summary":ROLE, "primary":{"section":source["methods"]["section"],"sha256":source["methods"]["sha256"]}}}
    notice=("HPRep concordance of human cortex PLAC-seq libraries",headline,proof["summary"],ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--study",required=True)
    mode=ap.add_mutually_exclusive_group(required=True)
    for s in ("plan","apply","check"):
        mode.add_argument("--"+s,action="store_true")
    opts=ap.parse_args()
    before,after=transition(opts.study)
    if not opts.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, opts.apply)
    print(json.dumps(dict(scientific_commit=opts.study,counts=totals(),paths=sorted(after))))
