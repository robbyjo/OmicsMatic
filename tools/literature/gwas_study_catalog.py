"""Review ten GWAS-related methods and add two previously unrecorded human brain QTL analyses."""
import argparse
import json
import re
import subprocess
from pathlib import Path

import arriba_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
BASE = "84c6537d4a6c5b6c597e4615f6d9428933b25d3a"
SOURCE = "docs/literature/gwas-study-roles/SOURCE-ROLES.json"
GUIDE = "gwas-study-roles.md"
EXISTING = {"lava":"P035", "mixer":"P035", "bridgeprs":"P076", "caviar":"P104", "snptest":"P107",
            "metasoft":"P115", "lcv":"P131", "fastgwa":"P140", "staar":"P154", "ecaviar":"P181"}
ADDITIONS = {("lava","P183"),("ecaviar","P183")}
CONTEXT = {("lava","P199"),("staar","P106"),("staar","P141"),("staar","P204"),("staar","P231")}


def totals():
    old = previous.totals()
    return dict(old, observations=old["observations"]+len(ADDITIONS),
                reviewed_uses=old["reviewed_uses"]+len(EXISTING)+len(ADDITIONS),
                pending_uses=old["pending_uses"]-len(EXISTING))


def transition(cache):
    names = [*META,SUMS,REGISTRY]
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in names}
    keys = [*META[:3],META[7]]
    papers, tools, summary, ledger = [json.loads(before[n]) for n in keys]
    registry = json.loads(before[REGISTRY])
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Previous full catalog differs")
    roles = read(ROOT / SOURCE)
    patterns = {d["id"]:re.compile(d["pattern"], re.I) for d in registry if d["id"] in EXISTING}
    verify_roles(papers,cache,roles,patterns)
    groups = []
    rejected = set()
    added = set()
    derived = set()
    for tid, original in EXISTING.items():
        tool = next(t for t in tools if t["id"]==tid)
        require(tool["papers"]==[original] and tool["paper_count"]==1,"Existing membership differs for "+tid)
        direct = {}
        for pid, role in roles["roles"][tid].items():
            disposition = role["review_disposition"]
            if disposition=="context-only":
                rejected.add((tid,pid))
                continue
            require(disposition in ("direct","derived-statistic"),"Unknown source disposition")
            if disposition=="derived-statistic":
                derived.add((tid,pid))
            direct[pid] = role
            paper = next(p for p in papers if p["paper_id"]==pid)
            anchors = [a for a in role["named_paragraphs"] if a["paragraph_index"]==role["primary_paragraph_index"]]
            require(len(anchors)==1,"Missing reviewed anchor in "+pid)
            anchor = anchors[0]
            existing = [u for u in paper["tools"] if u["tool_id"]==tid]
            if (tid,pid) in ADDITIONS:
                require(not existing,"New study use already exists")
                paper["tools"].append(dict(tool_id=tid,tool=tool["name"],usage_context="analysis-method-description",
                                           evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_source_kind="primary-jats",
                                           evidence_locator=paper["fulltext_url"]+" (section: "+anchor["section"]+")"))
                added.add((tid,pid))
            else:
                require(pid==original and len(existing)==1 and existing[0]["evidence_paragraph_sha256"]==anchor["paragraph_sha256"],
                        "Existing primary anchor changed in "+pid)
        rendered = review_uses(papers,ledger,tid,direct,SOURCE)
        for paper in papers:
            pid = paper["paper_id"]
            if pid not in direct:
                continue
            role = direct[pid]
            use = next(u for u in paper["tools"] if u["tool_id"]==tid)
            review = next(r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]==tid)
            attribution = "calculated eCAVIAR-style statistic from SuSiE PIPs" if (tid,pid) in derived else "study analysis"
            if (tid,pid) in added:
                review.update(evidence_source_kind="primary-jats",evidence_locator=use["evidence_locator"],
                              usage_context=use["usage_context"])
            for item in (use,review):
                item["source_role_qualification"] = dict(record=SOURCE,attribution=attribution,disposition=role["review_disposition"])
                if role["review_disposition"]=="derived-statistic":
                    item["usage_context"]="derived-colocalization-statistic"
        tool.update(papers=sorted(direct),paper_count=len(direct),source_role_qualification=SOURCE,source_roles_reviewed=len(direct))
        groups.append((tool,rendered))
    require(added==ADDITIONS and rejected==CONTEXT and derived=={("ecaviar","P181")},"Study dispositions changed")
    observed = sum(len(p["tools"]) for p in papers)
    summary.update(paper_tool_observations=observed,reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=observed-len(ledger["reviews"]),gwas_method_study_roles=SOURCE)
    expected=totals()
    require(validate(papers,tools,summary,ledger,registry)==expected,"Review and implementation totals differ")
    after={p:encode(v) for p,v in zip(keys,(papers,tools,summary,ledger))}
    notice=("GWAS association, fine-mapping and prediction methods",
            f"{expected['papers']} papers · {expected['scoped_families']} validated tool families ({expected['native']} native, {expected['upstream']} upstream) · "
            f"{expected['observations']:,} paper–tool observations · {expected['reviewed_uses']:,} reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
            "Twelve reviewed uses cover ten methods. The brain QTL study adds local genetic correlation with LAVA and multiple-causal-variant colocalization with eCAVIAR.",
            "For P181, calculate the reported sum of products of shared SuSiE inclusion probabilities. The paper supplies no evidence of an eCAVIAR software run. Check study-specific modes, versions and cohorts before replication.",
            GUIDE,"gwas-study-roles-notice","arriba-studies-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice,guide_label="Study methods and source evidence"))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    old,new=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,old,new,args.apply)
    print(json.dumps(totals(),indent=2))
