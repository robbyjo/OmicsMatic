"""Publish the corrected P117 corto attribution, human signature roles and qualified native scorer."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

import commot_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode,read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=previous.ROOT,previous.META,previous.DATA,previous.SUMS
BASE="5c3d470926e1aef2c8fe8f5dfd899d8f15ee5a48"
DIR="docs/literature/corto/"
REGISTRY=DIR+"REGISTRY.json"
QUAL=DIR+"QUALIFICATION.json"
SOURCE=DIR+"SOURCE-ROLES.json"
ENTRY="src/main/java/org/jlinalg/enrichment/CortoSsgsea.java"
SCOPE="Native unweighted corto 1.2.2/1.2.4 ssGSEA with cohort gene scaling, average ranks, inverse-normal scores and minimum measured signature size."
PATTERNS={t:re.compile(r"(?<![A-Za-z0-9_])"+t+r"(?![A-Za-z0-9_])",re.I) for t in ("gsva","ucell","corto")}


def totals():
    return dict(previous.totals(),named_labels=483,provider_definitions=522,observations=2823,
                reviewed_uses=2718,pending_uses=105,scoped_families=269,native=55)


def transition(cache):
    keys=[*META[:3],META[7]]
    before={p:subprocess.check_output(["git","cat-file","blob",BASE+":"+p],cwd=ROOT) for p in [*META,SUMS,previous.REGISTRY]}
    papers,tools,summary,ledger=[json.loads(before[p]) for p in keys]
    registry=json.loads(before[previous.REGISTRY])
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Prior inventory differs")
    source=read(ROOT/SOURCE)
    verify_roles(papers,cache,source,PATTERNS)
    q=read(ROOT/QUAL)
    require(q["release_versions"]==["1.2.2","1.2.4"] and q["native_and_original_passed"] and
            q["complete_tcga_tumors"]==79 and q["complete_gtex_samples"]==274 and q["unique_gtex_donors"]==268
            and q["tcga_published_five_correlations_matched"] is False, "Incomplete or mislabelled study comparison")
    for n,sha in q["evidence_sha256"].items():
        require(hashlib.sha256((ROOT/DIR/n).read_bytes()).hexdigest()==sha,"Changed qualification receipt: "+n)
    byid={t["id"]:t for t in tools}
    defs={t["id"]:t for t in registry}
    require("corto" not in defs and "corto" not in byid,"Duplicate package definition")
    require(set(byid["gsva"]["papers"])=={"P020","P032","P117","P165"},"Prior GSVA populations differ")
    gsva=byid["gsva"]
    # The previous broad alias treated every ssGSEA mention as a package match.
    gsva["pattern"]=defs["gsva"]["pattern"]=PATTERNS["gsva"].pattern
    gsva["implementation_scope"]=("Existing Java raw ssGSEA integrated-walk scoring. The reviewed papers report GSVA pathway analysis, "
                                  "including a Poisson kernel in P032; these kernel workflows still require separate qualification.")
    gsva["coverage_note"]=gsva["implementation_scope"]
    defs["gsva"].update(current_coverage=gsva["implementation_status"],existing_source=gsva["implementation_source"],
                        coverage_note=gsva["implementation_scope"])
    d=dict(id="corto",name="corto",pattern=PATTERNS["corto"].pattern,role="Single-sample rank enrichment in bulk expression",
           current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool=dict(d,paper_count=1,papers=["P117"],implementation_status=d["current_coverage"],implementation_source=ENTRY,
              implementation_scope=SCOPE,current_qualification=QUAL,current_documentation="docs/corto-ssgsea.md",
              public_CLI_available=True,global_CLI_dispatch_available=True,
              whole_tool_qualified=False,whole_paper_reproduced=False)
    registry.append(d)
    tools.append(tool)
    byid["corto"]=tool
    rendered=[]
    before_reviews=len(ledger["reviews"])
    for tid in ("gsva","ucell","corto"):
        roles=source["roles"][tid]
        t=byid[tid]
        for p in papers:
            pid=p["paper_id"]
            if pid not in roles:
                continue
            role=roles[pid]
            anchor=next(r for r in role["named_paragraphs"] if r["paragraph_index"]==role["primary_paragraph_index"])
            if tid=="corto":
                use=next(u for u in p["tools"] if u["tool_id"]=="gsva")
                require(use["matched_text"].lower()=="ssgsea" and use["evidence_paragraph_index"]==64, "Previous P117 anchor differs")
                use.update(tool_id=tid,tool=t["name"])
            elif tid=="gsva" and pid=="P087":
                require(not any(u["tool_id"]==tid for u in p["tools"]), "Unexpected existing P087 role")
                use=dict(tool_id=tid,tool=t["name"])
                p["tools"].append(use)
            else:
                use=next(u for u in p["tools"] if u["tool_id"]==tid)
            use.update(evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                       evidence_section=anchor["section"],evidence_locator=p["fulltext_url"]+" (section: "+anchor["section"]+")",
                       usage_context="reported-figure-analysis" if pid=="P087" else "analysis-method-description")
            p["tools"].sort(key=lambda u:u["tool"].casefold())
        t.update(paper_count=len(roles),papers=sorted(roles),source_roles_reviewed=len(roles),source_role_qualification=SOURCE)
        section=review_uses(papers,ledger,tid,roles,SOURCE)
        if tid=="gsva":
            row=next(r for r in ledger["reviews"] if r["tool_id"]==tid and r["pmcid"]==roles["P087"]["pmcid"])
            row["source_role_qualification"]["attribution"]="Figure 7c caption"
            use=next(u for p in papers if p["paper_id"]=="P087" for u in p["tools"] if u["tool_id"]==tid)
            use["source_role_qualification"]["attribution"]="Figure 7c caption"
        rendered.append((t,section))
    require(len(ledger["reviews"])==before_reviews+8,"Incorrect study observation admission")
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,distinct_named_tools=len(tools),implementation_status_counts=dict(statuses),
        paper_tool_observations=sum(len(p["tools"]) for p in papers),reviewed_tool_uses=len(ledger["reviews"]),corto_qualification=QUAL)
    summary["pending_tool_use_reviews"]=summary["paper_tool_observations"]-len(ledger["reviews"])
    summary["integration_family_counts"].update(scoped=269,native=55,upstream=214,including_existing_adapters=269+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New catalog totals differ")
    after={p:encode(v) for p,v in zip([*keys,REGISTRY],[papers,tools,summary,ledger,registry])}
    body=before[META[5]].decode()
    blocks=re.split(r"(?m)(?=^## P\d{3}:)",body)
    idx=next(i for i,s in enumerate(blocks) if s.startswith("## P117:"))
    require(blocks[idx].count("\n| GSVA |")==1,"Expected one previous P117 row")
    blocks[idx]=blocks[idx].replace("\n| GSVA |","\n| corto |",1)
    view_base=dict(before)
    view_base[META[5]]="".join(blocks).encode()
    notice=("Adrenal signature scoring with corto",
            "250 papers · 269 validated tool families (55 native, 214 upstream) · 2,718 reviewed observations · 105 pending observations · 193 missing labels",
            "P117 used corto for bulk adrenal signature scoring. The review also identified four papers using GSVA and three using UCell.",
            "Select the reported scoring method. The original TCGA expression intermediate is absent from the deposited code archive. Both public TCGA input comparisons retain the differences from the paper.",
            "corto-ssgsea.md","corto-notice","commot-notice")
    after.update(publish_review_views(view_base,META,papers,tools,summary,rendered,None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path,required=True)
    cli.add_argument("--apply",action="store_true")
    args=cli.parse_args()
    old,new=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(totals(),indent=2))
