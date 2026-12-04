"""Register six source-reviewed uses of four heat-map and optical-mapping programs."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import infercnv_roles_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums
from infercnv.companion_sources import DEFINITIONS, PATTERNS, SOURCE, sources
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "984dbd7c1a55288b970966697b8b10a32887c8bb"
REGISTRY = "docs/literature/infercnv/COMPANION-REGISTRY.json"
GUIDE = "literature/infercnv/COMPANION-TOOLS.md"


def totals():
    old = previous.totals()
    increments = {"named_labels": 4, "provider_definitions": 4, "observations": 6,
                  "reviewed_uses": 6, "missing_labels": 4}
    return dict(old, **{key:old[key] + change for key,change in increments.items()})


def new_use(paper, tid, name, role):
    source = role["evidence_source_kind"]
    anchor = role["primary"]
    fields = {"tool_id":tid, "analysis_role":role["role"], "use_summary":role["use_summary"],
              "version_reported_near_name":role["version_reported"], "evidence_section":anchor["section"],
              "usage_context":"software-inventory-attribution" if (tid, paper["paper_id"]) == ("bionano-access","P082") else "analysis-method-description",
              "implementation_scope_note":role["scope"], "evidence_source_kind":source,
              "source_role_qualification":{"record":SOURCE, "operation":role["role"], "reported_edition":role["version_reported"]}}
    if source == "supplementary-pdf":
        pdf = role["evidence_pdf"]
        fields.update(evidence_pdf=pdf, evidence_source_url=pdf["source_url"],
                      evidence_locator=pdf["source_url"]+"#page="+str(pdf["page_number"]))
        selection = "individually-reviewed-supplementary-PDF-page"
    else:
        fields.update(evidence_paragraph_index=anchor["paragraph_index"], evidence_paragraph_sha256=anchor["paragraph_sha256"],
                      matched_text=anchor["matched_text"], evidence_locator=paper["fulltext_url"]+" (section: "+anchor["section"]+")")
        selection = "individually-reviewed-complete-named-context-census"
    audit = dict(fields, pmcid=paper["pmcid"], doi=paper["doi"])
    use = dict(fields, tool=name, review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
               evidence_selection=selection, extraction_score=None)
    return use, audit


def transition(cache, pdf):
    before = {name:subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=ROOT)
              for name in [*META,SUMS,previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger = [json.loads(before[n]) for n in keys]
    registry = json.loads(before[previous.REGISTRY])
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Predecessor catalog changed")
    census = sources(papers,cache,pdf)
    require(census==json.loads((ROOT/SOURCE).read_bytes()),"Companion source evidence changed")
    require(not (set(DEFINITIONS) & {r["id"] for r in registry+tools}),"Companion provider is already present")
    groups = []
    for tid,(name,_,role,scope) in DEFINITIONS.items():
        reviewed = census["roles"][tid]
        definition = {"id":tid, "name":name, "pattern":PATTERNS[tid].pattern, "role":role,
                      "current_coverage":"missing", "existing_source":None, "coverage_note":scope}
        registry.append(definition)
        item = dict(definition,paper_count=len(reviewed),papers=sorted(reviewed),implementation_status="missing",
                    implementation_source=None,implementation_scope=scope,source_roles_reviewed=len(reviewed),
                    source_role_qualification=SOURCE,current_documentation="docs/"+GUIDE,
                    public_CLI_available=False,global_CLI_dispatch_available=False,new_scoped_integration_credit=0,
                    new_native_family_credit=0,new_upstream_family_credit=0)
        tools.append(item)
        for paper in papers:
            pid = paper["paper_id"]
            if pid in reviewed:
                use, audit = new_use(paper,tid,name,reviewed[pid])
                paper["tools"].append(use)
                ledger["reviews"].append(audit)
        groups.append((item, reviewed))
    observed=sum(len(paper["tools"]) for paper in papers)
    supplement_count=sum(use.get("evidence_source_kind")=="supplementary-pdf" for paper in papers for use in paper["tools"])
    require(supplement_count==summary["supplementary_pdf_observations"]+2,"Supplement-backed count differs")
    summary.update(paper_tool_observations=observed,distinct_named_tools=len(tools),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=observed-len(ledger["reviews"]),implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)),
                   current_effective_registry=REGISTRY,supplementary_pdf_observations=supplement_count,
                   infercnv_companion_sources=SOURCE)
    counts=validate(papers,tools,summary,ledger,registry)
    require(counts==totals(),"Four-provider, six-observation addition changed unrelated totals")
    for p, old in zip(papers,json.loads(before[META[0]])):
        retained=dict(p,tools=[u for u in p["tools"] if u["tool_id"] not in DEFINITIONS])
        require(retained==old,"Unrelated paper or observation changed")
    require(tools[:-4]==json.loads(before[META[1]]) and ledger["reviews"][:-6]==json.loads(before[META[7]])["reviews"],
            "Existing inventory rows or reviews changed")
    after={n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("Heat-map and optical-mapping software in two studies",
            f"250 papers · {counts['scoped_families']} validated tool families ({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} reviewed observations · {counts['pending_uses']} pending observations · {counts['missing_labels']} missing labels",
            "The review identifies NGCHM, infercnvNGCHM, Bionano Solve and Bionano Access across six paper uses.",
            "These four programs still need runtime validation. The guide identifies the source, historical version and comparison needed for each.",
            GUIDE,"infercnv-companions-notice","infercnv-roles-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice,guide_label="Study roles and validation needs"))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",required=True,type=Path)
    parser.add_argument("--p225-supplement",required=True,type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    old,new=transition(args.xml_cache,args.p225_supplement)
    update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(totals(),indent=2))
