"""Admit 46 source-reviewed uses of four TEMR companion tools from an immutable predecessor catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from urllib.parse import quote
from xml.etree import ElementTree

sys.setrecursionlimit(max(3000,sys.getrecursionlimit()))
import apex_catalog as history
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs
from temr.companion_audit import review

ROOT,META,DATA,SUMS,HANDOVER=history.ROOT,history.META,history.DATA,history.SUMS,history.HANDOVER
raw_git,encode=history.raw_git,history.encode
BASE="7e78f43570272157d88710f5b05dade46de1e42e"
PREVIOUS_REGISTRY="docs/literature/temr/REGISTRY.json"
DIR="docs/literature/temr/"
REGISTRY=DIR+"COMPANION-REGISTRY.json"
SCOPE=DIR+"COMPANION-CATALOG-SCOPE.json"
SOURCE=DIR+"COMPANION-TOOLS.json"
SOURCE_COMMIT="f04c22b9b4c61f3e2e3359e546b9f6db9558b8c7"
SOURCE_SHA="8c2583bd29f088d12cef9bcf694c40877ed1c65fb763b170441a7b0a29bbe6aa"
GUIDE="literature/temr/COMPANION-TOOLS.md"
NOTICE="temr-companions-notice"
TOOLS={
    "ggplot2":("ggplot2","Statistical graphics in R",
               "Prioritize author-script comparisons for observed box, heatmap, density, scatter and volcano plots. "
               "The source census identifies 37 visualization operations and four uses with unspecified figures."),
    "mendelianrandomization":("MendelianRandomization","Mendelian randomization using summarized genetic associations",
               "Three studies identify MR operations, including the P177 simulation comparator and P239 LD-aware IVW. "
               "Validate these operations against the original R package."),
    "plinkbinr":("plinkbinr","R package for locating the bundled PLINK executable",
               "P177 states that the package was used but leaves its exact invocation and inputs unspecified."),
    "ieugwasr":("ieugwasr","R interface to OpenGWAS services",
               "P177 states that the package was used but leaves its exact invocation, endpoint and inputs unspecified."),
}
CODE_PRIMARY={("ggplot2","P064"):("P064","Figure Scripts/Figure 2.Rmd","ggplot"),
              ("ggplot2","P129"):("P129","notebooks/figures.ipynb","ggplot"),
              ("ggplot2","P133"):("P133","atacseq_sgPTGES3/scripts/04_volcanoplot_extended_data_fig_9.R","ggplot"),
              ("ggplot2","P189"):("P189","GOplot.R","ggplot"),
              ("MendelianRandomization","P177"):("P177-simulation","two ancestries/code202401200830.R","MendelianRandomization::mr_ivw")}
EXCLUDE={"another_package_citation_only","resource_listing_only"}


def totals():
    import temr_catalog
    result=dict(temr_catalog.totals())
    for k,n in {"named_labels":4,"provider_definitions":4,"observations":46,
                "reviewed_uses":46,"missing_labels":4}.items():result[k]+=n
    return result


def primary(paper,name,row,authors,cache):
    key=name,paper["paper_id"]
    if key in CODE_PRIMARY:
        study,file,operation=CODE_PRIMARY[key]
        source,=[s for s in authors if s["study"]==study and s["file"]==file]
        loc=source["code_calls"][operation]["first"]
        uri="https://github.com/"+source["repo"]+"/blob/"+source["commit"]+"/"+quote(file)
        if loc.isdigit():uri+="#L"+loc
        return dict(evidence_source_kind="primary-author-code",evidence_section="Released author analysis script",
                    evidence_source_url=uri,evidence_locator=loc,evidence_paragraph_index=None,
                    evidence_paragraph_sha256=source["sha256"],matched_text=operation,
                    author_code=dict(commit=source["commit"],path=file,locator=loc,file_sha256=source["sha256"]))
    # Anchor the reviewed JATS node, including captions, back matter and typographically split names.
    anchors=[a for a in row["source_anchors"] if a["kind"]=="text"]
    require(bool(anchors),"Missing textual anchor for "+str(key))
    e=anchors[0]
    raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
    ps=paragraphs(ElementTree.fromstring(raw))
    for p in ps:
        if hashlib.sha256(p["text"].encode()).hexdigest()==e["text_sha256"]:
            return dict(evidence_source_kind="primary-jats",evidence_section=p["section"],
                        evidence_source_url=paper["fulltext_url"],evidence_locator=paper["fulltext_url"],
                        evidence_paragraph_index=p["paragraph_index"],evidence_paragraph_sha256=e["text_sha256"],
                        matched_text=e["term"])
    section=e["section"]
    if paper["paper_id"]=="P120":section="Code availability"
    return dict(evidence_source_kind="primary-jats",evidence_section=section,
                evidence_source_url=paper["fulltext_url"],evidence_locator=paper["fulltext_url"],
                evidence_paragraph_index=None,evidence_paragraph_sha256=e["text_sha256"],
                jats_node_locator=e["locator"],matched_text=e["term"])


def handover(raw,old,new,tools):
    blocks=raw.decode().split("\n\n")
    for a,b in [(str(old["named_labels"])+" named tools",str(new["named_labels"])+" named tools"),
                (str(old["missing_labels"])+" missing labels",str(new["missing_labels"])+" missing labels"),
                (f'{old["reviewed_uses"]:,}',f'{new["reviewed_uses"]:,}'),
                ("temr/REGISTRY.json","temr/COMPANION-REGISTRY.json")]:
        require(a in blocks[1],"Handover census changed: "+a)
        blocks[1]=blocks[1].replace(a,b)
    queue=[i for i,b in enumerate(blocks) if b.startswith("**Next ") and "MaxQuant (six papers)" in b]
    require(len(queue)==1,"Could not identify the current queue and retention of the higher-count runtime blockers")
    pos=queue[0];blocked="MaxQuant (six papers)"+blocks[pos].split("MaxQuant (six papers)",1)[1]
    blocks[pos]=("**Next implementation priority is ggplot2.** The review identifies 37 study plotting operations and four "
                 "additional package-use declarations. Start with public figures backed by authors’ code, and verify the plotted "
                 "values and geometry. Three studies separately support MendelianRandomization, including P239's correlated-instrument "
                 "analysis. [Companion study roles](temr/COMPANION-TOOLS.md). "+blocked)
    eta=[i for i,b in enumerate(blocks) if b.startswith("**Estimated time for the remaining ")]
    if eta:
        i,=eta;count=new["missing_labels"];single=sum(t["implementation_status"]=="missing" and t["paper_count"]==1 for t in tools)
        two=sum(t["implementation_status"]=="missing" and t["paper_count"]==2 for t in tools)
        b=blocks[i];b=re.sub(r"(?<!\d)"+str(old["missing_labels"])+r"(?!\d)",str(count),b)
        b=re.sub(r"about [0-9.]+ weeks",f"about {count/66:.1f} weeks",b)
        b=re.sub(r"equivalent to [0-9.]+[–-][0-9.]+ weeks",f"equivalent to {count/103:.1f}–{count/30:.1f} weeks",b)
        b=re.sub(r"equivalent to [0-9.]+ weeks if the net pace continues",f"equivalent to {count/26.5:.1f} weeks if the net pace continues",b)
        b=re.sub(r"\d+ occur in one paper and (?:\w+|\d+) occur in two papers",f"{single} occur in one paper and {two} occur in two papers",b)
        blocks[i]=b
    return "\n\n".join(blocks).encode()


def transition(cache,base=None):
    base=base or BASE
    require(base is not None and re.fullmatch(r"[a-f0-9]{40}",base),"Pass the full published TEMR catalog commit as --base")
    before={p:raw_git(base,p) for p in [*META,SUMS,HANDOVER,PREVIOUS_REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],PREVIOUS_REGISTRY]]
    require(summary["current_effective_registry"]==PREVIOUS_REGISTRY,"Expected the published TEMR predecessor catalog")
    import temr_catalog
    old=validate(papers,tools,summary,ledger,registry)
    require(old==temr_catalog.totals(),"Predecessor TEMR census changed")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    source_bytes=raw_git(SOURCE_COMMIT,SOURCE)
    require((ROOT/SOURCE).read_bytes()==source_bytes,"Local evidence differs from its published commit")
    require(hashlib.sha256(source_bytes).hexdigest()==SOURCE_SHA,"Companion evidence bytes changed")
    source=json.loads(source_bytes)
    require(review(ROOT/META[0],cache,source["targeted_author_files"])==source,"Replayed corpus differs from the reviewed 250-paper census")
    require(not set(TOOLS)&{t["id"] for t in tools+registry},"Existing companion inventory entry")
    groups=[];code=source["targeted_author_files"];role_counts=Counter()
    for tid,(name,role,scope) in TOOLS.items():
        observed={pid:r for pid,r in source["tools"][name].items() if r["disposition"] not in EXCLUDE}
        reg=dict(id=tid,name=name,pattern=r"(?<![A-Za-z0-9_])"+name+r"(?![A-Za-z0-9_])",role=role,
                 current_coverage="missing",existing_source=None,coverage_note=scope)
        inventory=dict(reg,paper_count=len(observed),papers=sorted(observed),implementation_status="missing",
                       implementation_source=None,implementation_scope=scope,current_documentation="docs/"+GUIDE,
                       source_roles_reviewed=len(observed),source_role_qualification=SOURCE,validation_note="Pending implementation and validation for the reviewed uses.",public_CLI_available=False,
                       global_CLI_dispatch_available=False,new_scoped_integration_credit=0,new_native_family_credit=0,new_upstream_family_credit=0)
        registry.append(reg);tools.append(inventory);render={}
        for paper in papers:
            pid=paper["paper_id"]
            if pid not in observed:continue
            record=observed[pid];disposition=record["disposition"];role_counts[disposition]+=1
            loc=primary(paper,name,record,code,cache)
            fields=dict(tool_id=tid,analysis_role=role,use_summary=record["role"],implementation_scope_note=scope,
                        version_reported_near_name=record["reported_version"],
                        usage_context="software-inventory-attribution" if disposition=="package_list_only" else "analysis-method-description",
                        source_role_qualification=dict(record=SOURCE,disposition=disposition,
                                                       specific_study_operation_identified=disposition!="package_list_only"),**loc)
            paper["tools"].append(dict(fields,tool=name,review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                                       evidence_selection="individually-reviewed-article-and-author-code-census",extraction_score=None))
            ledger["reviews"].append(dict(fields,pmcid=paper["pmcid"],doi=paper["doi"]))
            render[pid]={"use_summary":record["role"],"primary":{"section":loc["evidence_section"]}}
        groups.append((inventory,render))
    require([len(group) for _,group in groups]==[41,3,1,1] and role_counts["package_list_only"]==6,"Applied study counts changed")
    summary.update(current_effective_registry=REGISTRY,temr_companion_sources=SOURCE,paper_tool_observations=old["observations"]+46,
                   distinct_named_tools=len(tools),reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=0,
                   implementation_status_counts=dict(Counter(x["implementation_status"] for x in tools)))
    coverage=reconcile_named_coverage(tools,registry)
    counts=validate(papers,tools,summary,ledger,registry)
    require(counts==totals(),"Companion transition changes more than the source-only increments")
    scope=dict(previous_catalog=base,previous_registry=PREVIOUS_REGISTRY,current_registry=REGISTRY,
               source_evidence=SOURCE,source_commit=SOURCE_COMMIT,source_sha256=SOURCE_SHA,source_role_counts=dict(role_counts),
               applied_observations_by_label={t["name"]:t["paper_count"] for t,_ in groups},
               reviewed_uses_added=46,labels_added=4,validated_families_added=0,counts=counts,current_coverage_check=coverage)
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,registry,scope])}
    after[HANDOVER]=handover(before[HANDOVER],old,counts,tools)
    census=(f'250 papers · {counts["named_labels"]} named tools · {counts["scoped_families"]} validated families '
            f'({counts["native"]} native, {counts["upstream"]} upstream) · {counts["reviewed_uses"]:,} reviewed observations · '
            f'{counts["pending_uses"]} pending observations · {counts["missing_labels"]} missing labels')
    title="Four companion tools identified in the TEMR source audit"
    detail=("The census adds 46 reviewed uses across ggplot2, MendelianRandomization, plinkbinr and ieugwasr: "
            "40 identifiable operations and six declared package uses with unspecified tasks.")
    action=("All four families await a validated project command. Prioritize ggplot2's 37 identified plotting roles. "
            "Preserve the four separate ggplot2 package-only declarations, and establish explicit plinkbinr and ieugwasr operations before execution credit.")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,
                 (title,census,detail,action,GUIDE,NOTICE,temr_catalog.NOTICE),guide_label="Companion software and evidence"))
    # A code file and a caption/back-matter node must retain their own source link and locator.
    js_anchor=b"function primaryEvidence(t){"
    js_cases=(
        "if(t.source_role_qualification?.record==='"+SOURCE+"'){"
        "const code=t.evidence_source_kind==='primary-author-code';"
        "const where=code?t.evidence_locator:(t.jats_node_locator??('paragraph '+t.evidence_paragraph_index));"
        "return '<strong>'+ (code?'Released author analysis code':'Main article JATS') + '</strong><br>' + "
        "'<a data-link=\"'+esc(t.evidence_source_url)+'\">'+esc(t.evidence_section)+'</a><br>'+esc(where)+"
        "'<br><code>'+esc(t.evidence_paragraph_sha256)+'</code>';}"
    )
    require(after[META[8]].count(js_anchor)==1,"Review page evidence renderer changed")
    after[META[8]]=after[META[8]].replace(js_anchor,js_anchor+js_cases.encode())
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--base",help="Full immutable predecessor commit (published TEMR catalog)")
    p.add_argument("--xml-cache",type=Path,required=True)
    g=p.add_mutually_exclusive_group()
    g.add_argument("--plan",action="store_true",help="Construct and validate entirely in memory")
    g.add_argument("--apply",action="store_true")
    a=p.parse_args()
    before,after=transition(a.xml_cache,a.base)
    if not a.plan:update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
