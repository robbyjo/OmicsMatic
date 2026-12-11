"""Reconcile the P011 Mondrian method and its validated Java operations and upstream workflow."""
import argparse
import json
from collections import Counter

import nsforest_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, DATA, META, SUMS, HANDOVER = previous.ROOT, previous.DATA, previous.META, previous.SUMS, previous.HANDOVER
BASE = "0cf42c907d714c948d1a08f8403a3a1675a56827"
DIR = "docs/literature/mondrian/"
GUIDE = "literature/mondrian/README.md"
SCOPE, REGISTRY = DIR + "CATALOG-SCOPE.json", DIR + "REGISTRY.json"
NOTICE = "mondrian-notice"
STATUS = "upstream-adapter-validated"
ROLE = ("The authors used Mondrian within Isabl to process DLP+ single-cell whole-genome data for four "
        "COLO320DM populations. BWA-MEM aligned reads and DeStruct called structural variants jointly across "
        "the four samples. The paper does not report a Mondrian version.")
ACTION = ("For original alignment, supply the per-cell FASTQs, metadata and matching references. Joint calling "
          "requires the full BAMs, indexes, library metadata and a compatible reference. For SKIP3 restore the "
          "named prerequisite. For FAIL2 inspect WARNINGS.md and the engine logs, fix the cause and retry in a new directory.")


def totals():
    t = previous.totals()
    return dict(t, scoped_families=t["scoped_families"] + 1, upstream=t["upstream"] + 1,
                missing_labels=t["missing_labels"] - 1)


def handover(before, summary):
    blocks = before.decode().split("\n\n")
    for a,b in (("**441 tool families**","**442 tool families**"),("257 upstream integrations","258 upstream integrations"),
                ("138 missing labels","137 missing labels"),("ns-forest/REGISTRY.json","mondrian/REGISTRY.json")):
        require(blocks[1].count(a) == 1, "Unexpected base handover")
        blocks[1] = blocks[1].replace(a,b)
    blocks[2:2] = [summary + " [Four study populations](mondrian/PAPERS.md)",
                   ACTION + " [Run Mondrian and review results](mondrian/README.md)"]
    priorities = next(i for i,b in enumerate(blocks) if b.startswith("**Remaining software priorities.**"))
    blocks[priorities] = ("**Remaining software priorities.** pycisTarget (P008) has public human scATAC-seq and "
                          "atlas code for motif enrichment. Check its separate runtime terms and qualify the reported "
                          "operation against the released inputs. [P008 atlas](https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas)")
    return "\n\n".join(blocks).encode()


def transition(commit):
    from mondrian_evidence import verify_evidence
    before = {p: raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers, tools, summary, ledger, providers = (json.loads(before[p]) for p in (*META[:3],META[7],previous.REGISTRY))
    require(validate(papers,tools,summary,ledger,providers) == previous.totals(), "Previous coverage changed")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    proof = verify_evidence(commit)
    paper, = (p for p in papers if p["paper_id"] == "P011")
    use, = (u for u in paper["tools"] if u["tool_id"] == "mondrian")
    reviewed, = (u for u in ledger["reviews"] if u["pmcid"] == paper["pmcid"] and u["tool_id"] == "mondrian")
    source = proof["article"]
    require(paper["doi"] == source["doi"] and paper["xml_sha256"] == source["xml_sha256"], "P011 source differs")
    require(use["evidence_paragraph_index"] == source["methods"]["index"] == 62,
            "Recorded method paragraph index differs")
    for row in (use, reviewed):
        require(row["evidence_paragraph_sha256"] == source["methods"]["sha256"], "Method evidence differs")
        row["superseded_use_summary"] = row["use_summary"]
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row.update(use_summary=ROLE, implementation_scope_note=proof["qualified_scope"],
                   mondrian_qualification=SCOPE)
    tool, = (t for t in tools if t["id"] == "mondrian")
    provider, = (t for t in providers if t["id"] == "mondrian")
    require(tool["papers"] == ["P011"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Wrong tool or prior credit")
    for row in (tool,provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    entry = "src/main/java/org/jlinalg/cli/MondrianCli.java"
    provider.update(current_coverage=STATUS, existing_source=entry, coverage_note=proof["qualified_scope"])
    tool.update(provider, implementation_status=STATUS, implementation_source=entry, implementation_scope=proof["qualified_scope"],
                native_commands=proof["native_commands"], upstream_commands=proof["upstream_commands"],
                public_commands=proof["native_commands"]+proof["upstream_commands"], current_qualification=SCOPE,
                current_documentation="docs/"+GUIDE, source_roles_reviewed=1, paper_role_coverage={"P011":ROLE},
                validation_note=ACTION, study_validation_note=proof["summary"], public_CLI_available=True,
                global_CLI_dispatch_available=True, project_adapter_available=True, native_workflow_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=0, new_upstream_family_credit=1,
                full_study_workflows_reproduced=proof["full_study_workflows_reproduced"])
    counts=Counter(t["implementation_status"] for t in tools)
    census=totals()
    summary.update(current_effective_registry=REGISTRY, mondrian_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"], upstream=census["upstream"],
        scoped=census["scoped_families"], including_existing_adapters=census["scoped_families"]+counts["existing-adapter"])
    corrected = reconcile_named_coverage(tools,providers)
    require(not any(corrected["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers) == census, "New inventory counts differ")
    extension=summary["released_code_extension"]
    require(extension["combined_distinct_tools"] == 615 and extension["combined_documented_observations"] == 3092,
            "Released-code census changed")
    scope=dict(proof, previous_catalog=BASE, counts=census, applied_papers=["P011"], applied_labels=["mondrian"],
               new_observations=0, new_native_family_credit=0, new_upstream_family_credit=1, required_actions=ACTION)
    values=(papers,tools,summary,ledger,providers,scope)
    after={p:encode(v) for p,v in zip([*META[:3],META[7],REGISTRY,SCOPE],values)}
    after[HANDOVER]=handover(before[HANDOVER],proof["summary"])
    headline=("250 papers · 615 distinct tool names · 442 validated families (184 native, 258 upstream) · "
              "3,078 article-text uses plus 14 released-code uses · 3,092 documented observations · 137 missing article-text labels")
    roles={"P011":{"use_summary":ROLE, "primary":{"section":source["methods"]["section"],"sha256":source["methods"]["sha256"]}}}
    notice=("Mondrian single-cell alignment and breakpoint analysis",headline,proof["summary"],ACTION,GUIDE,NOTICE,previous.NOTICE)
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
