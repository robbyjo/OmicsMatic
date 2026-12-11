"""Apply the scoped BCL Convert qualification to the fixed literature catalog."""
import argparse
import json
from collections import Counter

import dragen_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "873666d19d2d64fc81019b1396c1a346ed58ae9b"
DIR = "docs/literature/bcl-convert/"
REGISTRY, SCOPE = DIR+"REGISTRY.json", DIR+"CATALOG-SCOPE.json"
ROLE_RECORD = "docs/literature/illumina-studies/SOURCE-ROLES.json"
TOOL = "bclconvert"
STATUS = "native-subset-validated"
NOTICE = "bcl-convert-notice"
GUIDE = "literature/bcl-convert/PAPERS.md"
ENTRY = "src/main/java/org/jlinalg/cli/BclConvertCli.java"
NATIVE = ["bcl-convert demultiplex", "bcl-convert report"]
UPSTREAM = ["bcl-convert convert-original"]
ACTION = ("Licensed conversion was skipped at the user's request. For SKIP3, restore the named prerequisite. For native conversion, supply a supported run folder, "
          "sample sheet and index orientation. Review the warnings for unsupported layouts or settings and the counts of "
          "undetermined reads. For FAIL2, check WARNINGS.md, correct the input and rerun in a new directory. Report review requires an original lane-level Demultiplex_Stats.csv.")
HEADLINE = "250 papers · 602 named tools · 433 validated families (181 native, 252 upstream) · 3,078 reviewed observations · 0 pending · 146 missing labels"


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, native=old["native"]+1, missing_labels=old["missing_labels"]-1)


def update_handover(body, detail):
    blocks = body.decode().split("\n\n")
    for old,new in [("**432 tool families**","**433 tool families**"),("180 native Java families","181 native Java families"),
                    ("147 missing labels","146 missing labels"),("dragen/REGISTRY.json","bcl-convert/REGISTRY.json")]:
        require(blocks[1].count(old)==1, "Unexpected prior handover headline for "+old)
        blocks[1] = blocks[1].replace(old,new)
    for i,block in enumerate(blocks):
        if "Other missing labels include Guppy (5) and BCL Convert (3)." in block:
            blocks[i]=block.replace("Other missing labels include Guppy (5) and BCL Convert (3).",
                                    "Other missing labels include Guppy (5) and Revvity Harmony (3).")
        elif "historical vendor runs were skipped pending eligible BCL run data" in block:
            blocks[i]=block.replace("The historical vendor runs were skipped pending eligible BCL run data and a licensed DRAGEN platform.",
                                    "The historical BCL Convert runs were skipped by request. The DRAGEN callers require a licensed platform.")
        elif block.startswith("**Remaining software priorities.**"):
            start=block.index("The next three-paper candidate is BCL Convert.")
            end=block.index("MaxQuant",start)
            blocks[i]=block[:start]+"Revvity Harmony appears in three papers. Check the availability of source images, instrument measurements and acquisition settings. "+block[end:]
        elif block.startswith("BCLConvert (three studies) needs"):
            start=block.index("Revvity Harmony")
            blocks[i]=block[start:]
    blocks[2:2]=[detail+" [Study evidence](bcl-convert/PAPERS.md)",ACTION+" [Report instructions](bcl-convert/REPORT.md)"]
    return "\n\n".join(blocks).encode()


def transition(study):
    from bcl_convert_evidence import verify_evidence
    before={path:previous.raw_git(BASE,path) for path in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[path]) for path in (*META[:3],META[7],previous.REGISTRY)]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Unexpected predecessor counts")
    verify_fixed_cohort(ROOT, ROOT/DATA,papers)
    facts=json.loads(previous.raw_git(BASE,ROLE_RECORD))["roles"][TOOL]
    require(list(facts)==["P029","P051","P158"],"Unexpected paper set")
    evidence=verify_evidence(study)
    detail=evidence["qualified_scope"]
    views={}
    for pid,source in facts.items():
        paper,=(p for p in papers if p["paper_id"]==pid)
        use,=(u for u in paper["tools"] if u["tool_id"]==TOOL)
        review,=(r for r in ledger["reviews"] if r["pmcid"]==source["pmcid"] and r["tool_id"]==TOOL)
        pointer,=source["named_paragraphs"]
        require((paper["doi"],paper["xml_sha256"])==(source["doi"],source["xml_sha256"]),"Paper changed: "+pid)
        for r in (use,review):
            require((r["evidence_paragraph_index"],r["evidence_paragraph_sha256"],r["evidence_section"])==
                    (pointer["paragraph_index"],pointer["paragraph_sha256"],pointer["section"]),"Evidence changed: "+pid)
            r["superseded_implementation_scope_note"]=r["implementation_scope_note"]
            r["implementation_scope_note"]=source["scope"]+" Original study demultiplexing was skipped. "+evidence["study_scopes"][pid]
            r["bcl_convert_qualification"]=SCOPE
        views[pid]={"use_summary":use["use_summary"],"primary":{"section":pointer["section"],"sha256":pointer["paragraph_sha256"]}}
    tool,=(r for r in tools if r["id"]==TOOL)
    provider,=(r for r in registry if r["id"]==TOOL)
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and tool["papers"]==list(facts),"Unexpected prior provider")
    for row in (provider,tool):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=detail)
    tool.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=detail,
                native_commands=NATIVE,upstream_commands=UPSTREAM,public_commands=NATIVE+UPSTREAM,
                current_qualification=SCOPE,current_documentation="docs/"+GUIDE,paper_role_coverage={p:r["use_summary"] for p,r in views.items()},
                source_roles_reviewed=len(facts),public_CLI_available=True,global_CLI_dispatch_available=True,project_adapter_available=True,
                validation_note=ACTION,study_validation_note=detail,new_scoped_integration_credit=1,new_native_family_credit=1,
                new_upstream_family_credit=0,licensed_conversion="skipped by user",full_study_workflows_reproduced=False)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,bcl_convert_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    corrections=reconcile_named_coverage(tools,registry)
    require(not any(corrections["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Catalog count validation failed")
    scope=dict(evidence,previous_catalog=BASE,counts=n,applied_papers=list(facts),applied_labels=[TOOL],new_observations=0,
               previous_status="missing",new_native_family_credit=1,new_upstream_family_credit=0,
               historical_vendor_workflows_qualified=False,required_actions=ACTION)
    after={p:previous.encode(data) for p,data in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=update_handover(before[HANDOVER],detail)
    notice=("BCL Convert in three omics studies",HEADLINE,detail,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,views)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",required=True,help="Immutable Git commit containing the verified feature and study evidence")
    modes=parser.add_mutually_exclusive_group(required=True)
    for mode in ("plan","apply","check"):
        modes.add_argument("--"+mode,action="store_true")
    args=parser.parse_args()
    before,after=transition(args.study)
    if not args.plan:
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps({"study":args.study,"counts":totals(),"paths":sorted(after)}))
