"""Apply the scoped Revvity Harmony imaging qualification to the fixed literature catalog."""
import argparse
import json
from collections import Counter

import bcl_convert_catalog as previous
from dragen_catalog import raw_git, encode
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "cd39e7ff3d29a889bfef48d4323643e575cfd665"
DIR = "docs/literature/harmony-imaging/"
REGISTRY, SCOPE = DIR+"REGISTRY.json", DIR+"CATALOG-SCOPE.json"
ROLE_RECORD = "docs/literature/harmony-embeddings/SOURCE-ROLES.json"
TOOL = "harmony-imaging"
STATUS = "native-subset-validated"
NOTICE = "harmony-imaging-notice"
GUIDE = "literature/harmony-imaging/PAPERS.md"
ENTRY = "src/main/java/org/jlinalg/cli/HarmonyImagingCli.java"
NATIVE = ["harmony-imaging measure", "harmony-imaging export"]
ACTION = ("The historical instrument workflows were skipped. Replaying them requires the corresponding images, "
          "analysis sequence and licensed Harmony installation. For native measurement use the documented image channel, "
          "calibrated threshold or supplied labels. For SKIP3 restore the missing input. For FAIL2 inspect WARNINGS.md, "
          "correct the image dimensions or export settings and retry in a new directory.")
HEADLINE = "250 papers · 602 named tools · 434 validated families (182 native, 252 upstream) · 3,078 reviewed observations · 0 pending · 145 missing labels"



def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, native=old["native"]+1, missing_labels=old["missing_labels"]-1)


def update_handover(body, detail):
    blocks = body.decode().split("\n\n")
    for old,new in [("**433 tool families**","**434 tool families**"),("181 native Java families","182 native Java families"),
                    ("146 missing labels","145 missing labels"),("bcl-convert/REGISTRY.json","harmony-imaging/REGISTRY.json")]:
        require(blocks[1].count(old)==1,"Unexpected prior handover headline for "+old)
        blocks[1]=blocks[1].replace(old,new)
    for i,block in enumerate(blocks):
        block=block.replace("Revvity Harmony appears in three papers. Check the availability of source images, instrument measurements and acquisition settings.",
                            "Bionano Solve and Bionano Access each appear in two human optical-mapping studies. Assess the public structural-variant and copy-number evidence in P082 and P225.")
        block=block.replace("Other missing labels include Guppy (5) and Revvity Harmony (3).",
                            "Other missing labels include Guppy (5), Bionano Solve (2) and Bionano Access (2).")
        block=block.replace("Revvity Harmony (three) needs the instrument software, images and measurement settings.",
                            "Full Revvity Harmony instrument replay requires images, licensed software and the original analysis sequence.")
        blocks[i]=block
    blocks[2:2]=[detail+" [Study evidence](harmony-imaging/PAPERS.md)",ACTION+" [Native imaging guide](harmony-imaging/NATIVE.md)"]
    return "\n\n".join(blocks).encode()


def transition(study):
    from harmony_imaging_evidence import verify_evidence
    before={path:raw_git(BASE,path) for path in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[path]) for path in (*META[:3],META[7],previous.REGISTRY)]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Unexpected predecessor counts")
    verify_fixed_cohort(ROOT, ROOT/DATA,papers)
    facts=json.loads(raw_git(BASE,ROLE_RECORD))["imaging"]
    require(list(facts)==["P046","P113","P220"],"Unexpected paper set")
    evidence=verify_evidence(study)
    detail=evidence["qualified_scope"]
    views={}
    for pid,source in facts.items():
        paper,=(p for p in papers if p["paper_id"]==pid)
        use,=(u for u in paper["tools"] if u["tool_id"]==TOOL)
        review,=(r for r in ledger["reviews"] if r["pmcid"]==source["pmcid"] and r["tool_id"]==TOOL)
        pointer=source["primary"]
        require((paper["doi"],paper["xml_sha256"])==(source["doi"],source["xml_sha256"]),"Paper changed: "+pid)
        require((use["evidence_paragraph_index"],use["evidence_paragraph_sha256"],use["evidence_section"])==
                (pointer["paragraph_index"],pointer["paragraph_sha256"],pointer["section"]),"Paper evidence changed: "+pid)
        require((review["evidence_paragraph_sha256"],review["doi"],review["use_summary"])==
                (pointer["paragraph_sha256"],source["doi"],use["use_summary"]),"Reviewed evidence changed: "+pid)
        for r in (use,review):
            r["superseded_implementation_scope_note"]=r["implementation_scope_note"]
            r["implementation_scope_note"]=source["scope"]+" The historical instrument image analysis was skipped. "+evidence["study_scopes"][pid]
            r["harmony_imaging_qualification"]=SCOPE
            r["reviewed_imaging_edition"]=source["edition"]
        views[pid]={"use_summary":use["use_summary"],"primary":{"section":pointer["section"],"sha256":pointer["paragraph_sha256"]}}
    tool,=(r for r in tools if r["id"]==TOOL)
    provider,=(r for r in registry if r["id"]==TOOL)
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and tool["papers"]==list(facts),"Unexpected prior provider")
    for row in (provider,tool):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=detail)
    tool.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=detail,
                native_commands=NATIVE,upstream_commands=[],public_commands=NATIVE,
                current_qualification=SCOPE,current_documentation="docs/"+GUIDE,paper_role_coverage={p:r["use_summary"] for p,r in views.items()},
                source_roles_reviewed=len(facts),public_CLI_available=True,global_CLI_dispatch_available=True,project_adapter_available=False,native_workflow_available=True,
                validation_note=ACTION,study_validation_note=detail,new_scoped_integration_credit=1,new_native_family_credit=1,
                new_upstream_family_credit=0,licensed_instrument_execution="skipped",full_study_workflows_reproduced=False)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,harmony_imaging_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    corrections=reconcile_named_coverage(tools,registry)
    require(not any(corrections["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Catalog count validation failed")
    scope=dict(evidence,previous_catalog=BASE,counts=n,applied_papers=list(facts),applied_labels=[TOOL],new_observations=0,
               previous_status="missing",new_native_family_credit=1,new_upstream_family_credit=0,
               historical_vendor_workflows_qualified=False,required_actions=ACTION)
    after={p:encode(data) for p,data in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=update_handover(before[HANDOVER],detail)
    notice=("Revvity Harmony imaging in three omics studies",HEADLINE,detail,ACTION,GUIDE,NOTICE,previous.NOTICE)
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
