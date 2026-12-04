"""Correct clustering and LOVD roles in the paper catalog and its published views."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess

import loupe_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from community_source_roles import census, PATTERNS
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE="5704c4a9962cd5ef3ccd1a461df575c340965743"
DIR="docs/literature/community-clustering/"
REGISTRY, QUAL, SOURCE=(DIR+x+".json" for x in ["REGISTRY","QUALIFICATION","SOURCE-ROLES"])
GUIDE="docs/community-clustering.md"
NAMES={"leiden":"Leiden","louvain":"Louvain","lovd":"LOVD"}
NOTE="Leiden now supports Constant Potts Model partitions and a warm-started resolution sweep. All 3,500 assignments matched the atlas authors’ function on a public 700-cell blood graph."
ACTION="Check the graph, objective and resolution reported for each study. The chick study gives conflicting Leiden and Louvain attributions. LOVD is a variant database with two distinct curation uses."


def totals():
    return dict(prior.totals(),named_labels=470,provider_definitions=509,observations=2787,reviewed_uses=2455,pending_uses=332,missing_labels=215)


def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Previous complete catalog differs")
    source=read(ROOT/SOURCE)
    if cache:
        require(census(ROOT,papers,cache)==source,"Full-text census differs")
    q=read(ROOT/QUAL)
    require(q["java_tests"]==dict(tests=4,errors=0,failures=0,skipped=0),"Java validation differs")
    require(q["membership_cells_compared"]==3500 and q["all_memberships_equal"] and q["selected_resolution"]==0.001 and
            q["strict_boundary_rejected"] and q["above_boundary_accepted"] and q["invalid_grid_and_method_rejected"],"Graph control changed")
    for n,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/n).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Changed qualified source "+n)
    require(q["published_graph_sha256"]==read(ROOT/q["dataset_recovery"])["sha256"],"Reference differs")
    by_id={p["paper_id"]:p for p in papers}
    reviews={(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    removals={"P215","P218","P232"}
    for pid in removals:
        p=by_id[pid]
        old,=[u for u in p["tools"] if u["tool_id"]=="leiden"]
        require((p["pmcid"],"leiden") not in reviews and pid in source["excluded_from_clustering"],"Unexpected prior Leiden attribution")
        p["tools"].remove(old)
    render=[]
    for key,name in NAMES.items():
        group=source["roles"][key]
        if key=="lovd":
            require(not any(t["id"]==key for t in registry+inventory),"Previous LOVD entry already exists")
            scope="Historical APC database merging and JAG1 control ascertainment need the original exports and curation records. No LOVD workflow has been validated."
            provider=dict(id=key,name=name,pattern=PATTERNS[key],role="Locus-specific variant curation and control ascertainment",
                          current_coverage="missing",existing_source=None,coverage_note=scope)
            tool=dict(provider,implementation_status="missing",implementation_scope=scope,implementation_source=None,validation_note=scope)
            inventory.append(tool)
            registry.append(provider)
        else:
            provider=next(t for t in registry if t["id"]==key)
            tool=next(t for t in inventory if t["id"]==key)
            require(set(tool["papers"])-(removals if key=="leiden" else set())==group.keys(),"Historical paper list differs")
            provider["pattern"]=PATTERNS[key]
            if key=="leiden":
                scope=tool["implementation_scope"]+". Supports single-resolution CPM and seeded, warm-started CPM sweeps with explicit supplied graph and strict size-ratio cutoff."
                provider["coverage_note"]=scope
                tool.update(implementation_scope=scope,current_qualification=QUAL,validation_note=NOTE)
            tool.update(provider,current_documentation=GUIDE)
        tool.update(papers=sorted(group),paper_count=len(group),source_role_qualification=SOURCE,
                    paper_role_coverage={pid:r["scope"] for pid,r in group.items()})
        for pid,r in group.items():
            paper=by_id[pid]
            if key=="lovd":
                row=dict(tool_id=key,tool=name)
                paper["tools"].append(row)
                paper["tools"].sort(key=lambda u:u["tool_id"])
            else:
                row=next(u for u in paper["tools"] if u["tool_id"]==key)
            anchor=r["primary"]
            review_key=(paper["pmcid"],key)
            if review_key not in reviews:
                review=dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key)
                ledger["reviews"].append(review)
                reviews[review_key]=review
            review=reviews[review_key]
            version={("P161","leiden"):"0.8.10",("P206","lovd"):"3.0"}.get((pid,key))
            fields=dict(analysis_role=provider["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],
                        evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                        evidence_section=anchor["section"],matched_text=anchor["matched_text"],
                        supporting_evidence=[{k:a[k] for k in ("paragraph_index","paragraph_sha256","section")}
                                             for a in r["paragraphs"] if a!=anchor],
                        source_role_qualification=dict(reported_edition=version,attribution="reviewed primary paper source",record=SOURCE))
            row.update(fields,usage_context="analysis-method-description",review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                       evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None,version_reported_near_name=version,
                       evidence_locator=paper["fulltext_url"]+" (section: "+anchor["section"]+")")
            review.update(fields)
        render.append((tool,group))
    statuses=Counter(t["implementation_status"] for t in inventory)
    observations=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,community_clustering_qualification=QUAL,distinct_named_tools=len(inventory),
                   paper_tool_observations=observations,reviewed_tool_uses=len(reviews),pending_tool_use_reviews=observations-len(reviews),
                   implementation_status_counts=dict(statuses))
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"Updated catalog counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,inventory,summary,ledger,registry])}
    views=dict(before)
    sections=re.split(r"(?m)(?=^## P\d{3}:)",views[META[5]].decode())
    for i,s in enumerate(sections):
        if s[3:7] in removals:
            sections[i],n=re.subn(r"(?m)^\| Leiden \|[^\r\n]*\r?\n","",s)
            require(n==1,"Expected one false clustering row for "+s[3:7])
    views[META[5]]="".join(sections).encode()
    notice=("Leiden, Louvain and the Leiden Open Variation Database",
            "250 papers · 235 validated tool families (46 native, 189 upstream) · 2,455 reviewed uses · 332 pending uses · 215 missing labels",
            NOTE,ACTION,"community-clustering.md","community-clustering-notice","loupe-tools-notice")
    after.update(publish_review_views(views,META,papers,inventory,summary,render,None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):
            sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path)
    p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires frozen full texts")
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
