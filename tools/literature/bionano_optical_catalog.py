"""Apply the four source-reviewed optical-mapping uses to the fixed literature catalog."""
import argparse
import json
from collections import Counter

import harmony_imaging_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "2370cb435bfda7afbedd03e6249fa0c90b3f6b51"
DIR = "docs/literature/bionano-optical-mapping/"
REGISTRY, SCOPE = DIR+"REGISTRY.json", DIR+"CATALOG-SCOPE.json"
ROLE_RECORD = "docs/literature/infercnv/COMPANION-ROLES.json"
COMPANIONS = "docs/literature/infercnv/COMPANION-TOOLS.md"
GUIDE = "literature/bionano-optical-mapping/README.md"
NOTICE = "bionano-optical-notice"
LABELS = ("bionano-solve","bionano-access")
NATIVE = {LABELS[0]:["bionano normalize-coverage","bionano cnv-review"], LABELS[1]:["bionano smap-review","bionano cnv-review"]}
UPSTREAM = {LABELS[0]:["bionano smap-to-vcf"],LABELS[1]:[]}
ENTRY = "src/main/java/org/jlinalg/cli/BionanoCli.java"
ACTION = ("Original study assembly, rare-variant calling and manual curation were skipped. Replaying them requires the original "
          "BNX maps, genome build, mask, controls and study-version software. For SKIP3 supply the named input or runtime. "
          "For FAIL2 check WARNINGS.md and correct the reference, coordinates or file pairing. Review original.log before using converted VCF records.")
HEADLINE = "250 papers · 602 named tools · 436 validated families (184 native, 252 upstream) · 3,078 reviewed observations · 0 pending · 143 missing labels"


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+2, native=old["native"]+2, missing_labels=old["missing_labels"]-2)


def handover(body, detail):
    blocks = body.decode().split("\n\n")
    for old,new in [("**434 tool families**","**436 tool families**"),("182 native Java families","184 native Java families"),
                    ("145 missing labels","143 missing labels"),("harmony-imaging/REGISTRY.json","bionano-optical-mapping/REGISTRY.json")]:
        require(blocks[1].count(old)==1,"Missing handover census "+old)
        blocks[1]=blocks[1].replace(old,new)
    for i,block in enumerate(blocks):
        block=block.replace("Bionano Solve and Bionano Access each appear in two human optical-mapping studies. Assess the public structural-variant and copy-number evidence in P082 and P225.",
                            "DeStruct is an open human cancer structural-variant caller used in P011. Check the four populations, joint calls and paper-specific read support before implementing it.")
        block=block.replace("Other missing labels include Guppy (5), Bionano Solve (2) and Bionano Access (2).","Guppy (five papers) remains pending with vendor runtime requirements.")
        block=block.replace("Runtime validation remains open for these four.","The two heat-map packages remain pending. See the current optical-mapping qualification above.")
        blocks[i]=block
    blocks[2:2]=[detail+" [Optical-mapping evidence](bionano-optical-mapping/PAPERS.md)",ACTION+" [Commands](bionano-optical-mapping/README.md)"]
    return "\n\n".join(blocks).encode()


def transition(commit):
    from bionano_optical_evidence import verify_evidence
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,COMPANIONS,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in (*META[:3],META[7],previous.REGISTRY)]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Predecessor counts differ")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    facts=json.loads(raw_git(BASE,ROLE_RECORD))["roles"]
    evidence=verify_evidence(commit)
    groups=[]
    for label in LABELS:
        roles=facts[label]
        require(set(roles)=={"P082","P225"},"Unexpected source papers")
        views={}
        for pid,source in roles.items():
            paper,=(p for p in papers if p["paper_id"]==pid)
            use,=(u for u in paper["tools"] if u["tool_id"]==label)
            review,=(r for r in ledger["reviews"] if r["pmcid"]==source["pmcid"] and r["tool_id"]==label)
            require((paper["doi"],paper["xml_sha256"])==(source["doi"],source["xml_sha256"]),"Changed paper or full-text checksum")
            pointer=source["primary"]
            for row in (use,review):
                require(row["use_summary"]==source["use_summary"] and row["version_reported_near_name"]==source["version_reported"],"Source edition or reported use changed")
                if pid=="P225":
                    require(row["evidence_pdf"]==source["evidence_pdf"] and row["evidence_pdf"]["page_number"]==15,"Published supplementary evidence changed")
                else:
                    require(row["evidence_paragraph_sha256"]==pointer["paragraph_sha256"],"JATS source changed")
                row["superseded_implementation_scope_note"]=row["implementation_scope_note"]
                row["implementation_scope_note"]=evidence["paper_scopes"][label][pid]
                row["bionano_optical_qualification"]=SCOPE
            views[pid]={"use_summary":use["use_summary"],"primary":{"section":pointer["section"],"sha256":
                        pointer.get("paragraph_sha256") or source["evidence_pdf"]["page_text_sha256"]}}
        tool,=(t for t in tools if t["id"]==label)
        provider,=(t for t in registry if t["id"]==label)
        require(tool["implementation_status"]==provider["current_coverage"]=="missing" and set(tool["papers"])==set(roles),"Bad prior provider")
        detail=evidence["qualified_scopes"][label]
        for row in (tool,provider):row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        provider.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=detail)
        tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,
                    implementation_scope=detail,native_commands=NATIVE[label],upstream_commands=UPSTREAM[label],
                    public_commands=NATIVE[label]+UPSTREAM[label],current_qualification=SCOPE,current_documentation="docs/"+GUIDE,
                    paper_role_coverage={p:r["use_summary"] for p,r in views.items()},source_roles_reviewed=len(roles),
                    public_CLI_available=True,global_CLI_dispatch_available=True,project_adapter_available=bool(UPSTREAM[label]),
                    native_workflow_available=True,validation_note=ACTION,study_validation_note=detail,new_scoped_integration_credit=1,
                    new_native_family_credit=1,new_upstream_family_credit=0,full_study_workflows_reproduced=False)
        groups.append((tool,views))
    counts=Counter(t["implementation_status"] for t in tools);n=totals()
    summary.update(current_effective_registry=REGISTRY,bionano_optical_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    corrections=reconcile_named_coverage(tools,registry)
    require(not any(corrections["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Catalog count mismatch")
    scope=dict(evidence,previous_catalog=BASE,counts=n,applied_papers=["P082","P225"],applied_labels=list(LABELS),
               new_observations=0,new_native_family_credit=2,new_upstream_family_credit=0,historical_workflows_reproduced=False,
               required_actions=ACTION)
    after={p:encode(x) for p,x in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    detail=evidence["summary"]
    after[HANDOVER]=handover(before[HANDOVER],detail)
    companion=before[COMPANIONS].decode().replace("**Runtime validation is pending for all four programs.**",
        "The two heat-map packages remain pending. Bionano call review, coverage normalization and the original conversion utility have public-data comparisons. [Current optical-mapping evidence](../bionano-optical-mapping/README.md)")
    require(companion.encode()!=before[COMPANIONS],"Old companion note not found")
    after[COMPANIONS]=companion.encode()
    notice=("Bionano human optical mapping in two studies",HEADLINE,detail,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study",required=True)
    modes=parser.add_mutually_exclusive_group(required=True)
    for mode in ("plan","apply","check"):modes.add_argument("--"+mode,action="store_true")
    args=parser.parse_args()
    before,after=transition(args.study)
    if not args.plan:update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(dict(study=args.study,counts=totals(),paths=sorted(after))))
