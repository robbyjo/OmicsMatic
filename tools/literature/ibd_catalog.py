"""Publish verified hap-ibd and ibd-ends workflows and distinct HapNe-IBD paper roles."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import community_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from ibd_source_roles import census, NAMES, PATTERNS
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="2e75e029f05b5d2ce5d65346b79663adb6424020"
DIR="docs/literature/ibd-tools/"
REGISTRY,QUAL,SOURCE=(DIR+x+".json" for x in ("REGISTRY","QUALIFICATION","SOURCE-ROLES"))
ENTRY="src/main/java/org/jlinalg/cli/IbdWorkflowCli.java"
GUIDE="docs/ibd-tools.md"
ROLES={"hapibd":"Phased identity-by-descent and homozygosity-by-descent segment detection",
       "ibd-ends":"Probabilistic IBD endpoint refinement",
       "hapne-ibd":"Demographic history inference from shared-segment lengths"}
NOTES={"hapibd":"Original hap-ibd detection from phased genotypes and a genetic map, paper-specific parameter profiles, and native filtering on reported cM.",
       "ibd-ends":"Original ibd-ends quantile and sampled endpoint estimation, cohort-specific mismatch rates, error diagnostics and source-tested effective population size.",
       "hapne-ibd":"Demographic inference from regional IBD summaries remains pending. Detection and the paper’s 3 cM input filtering are available."}
ACTION="Supply phased genotypes and a genetic map on the same assembly. Check sample exclusions, chromosomes and the upstream error-rate recommendation. Original study cohort calls and HapNe-IBD demographic inference remain open."


def totals():
    return dict(prior.totals(),named_labels=472,provider_definitions=511,observations=2791,reviewed_uses=2461,pending_uses=330,
                scoped_families=237,upstream=191)


def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    src=read(ROOT/SOURCE)
    if cache:
        require(census(ROOT,papers,cache)==src,"Full-text census differs")
    q=read(ROOT/QUAL)
    require(q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0),"Java regressions differ")
    require(len(q["detect"])==14 and all(r["all_direct_rows_equal"] for r in q["detect"].values()),"Detection qualification incomplete")
    require(len(q["refine"])==6 and all(r["all_direct_rows_equal"] for r in q["refine"].values())
            and q["refine"]["ceu-array-ukbb"]["rows"]>0,"Refinement qualification incomplete")
    require(q["controls"]["known_haplotypes_and_endpoints"] and q["controls"]["empty_result_warned"] and
            q["controls"]["bad_pair_missing_and_wrong_runtime"]==[2,3,3],"Missing controls")
    for f,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/f).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Changed qualified source "+f)
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(len(refs)==12 and all(r["full_generation_readback"] and r["generation"] and r["crc32c"] for r in refs.values()),"Reference recovery differs")
    require(refs["p179.pdf"]["sha256"]==q["supplement_sha256"]["P179"] and refs["p078.pdf"]["sha256"]==q["supplement_sha256"]["P078"],"Study supplement differs")
    by_id={p["paper_id"]:p for p in papers}
    reviews={(r["pmcid"],r["tool_id"]) for r in ledger["reviews"]}
    render=[]
    for key,name in NAMES.items():
        group=src["roles"][key]
        active=key!="hapne-ibd"
        status="upstream-adapter-validated" if active else "missing"
        provider=dict(id=key,name=name,role=ROLES[key],pattern=PATTERNS[key],current_coverage=status,
                      coverage_note=NOTES[key],existing_source=ENTRY if active else None)
        if key=="hapibd":
            tool=next(t for t in inventory if t["id"]==key)
            require(tool["papers"]==["P179","P209"] and tool["implementation_status"]=="missing","Prior hap-ibd population differs")
            next(t for t in registry if t["id"]==key).update(provider)
        else:
            require(not any(t["id"]==key for t in inventory+registry),"Prior provider already exists")
            registry.append(provider)
            tool={}
            inventory.append(tool)
        tool.update(provider,papers=sorted(group),paper_count=len(group),implementation_status=status,implementation_scope=NOTES[key],
                    implementation_source=provider["existing_source"],validation_note=NOTES[key],
                    source_role_qualification=SOURCE,paper_role_coverage={pid:r["scope"] for pid,r in group.items()})
        if active:
            tool.update(current_qualification=QUAL,current_documentation=GUIDE,public_CLI_available=True,global_CLI_dispatch_available=True,
                        new_scoped_integration_credit=1,new_upstream_family_credit=1,new_native_family_credit=0)
        for pid,r in group.items():
            paper=by_id[pid]
            anchor=r["primary"]
            row=next((u for u in paper["tools"] if u["tool_id"]==key),None)
            if row is None:
                row=dict(tool_id=key,tool=name)
                paper["tools"].append(row)
                paper["tools"].sort(key=lambda u:u["tool_id"])
            fields=dict(analysis_role=ROLES[key],use_summary=r["use_summary"],implementation_scope_note=r["scope"],
                        evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                        evidence_section=anchor["section"],matched_text=anchor["matched_text"],
                        supporting_evidence=[{k:a[k] for k in ("paragraph_index","paragraph_sha256","section")} for a in r["paragraphs"] if a!=anchor],
                        source_role_qualification=dict(attribution="reviewed study text",record=SOURCE))
            if pid in ("P078","P179"):
                fields["source_role_qualification"]["supplement"]={"P078":"Supplementary Note 10, PDF pages 27 and 30","P179":"Supplementary Table S1, PDF page 19"}[pid]
            row.update(fields,usage_context="analysis-method-description",review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                       evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None,version_reported_near_name=None,
                       evidence_locator=paper["fulltext_url"]+" (section: "+anchor["section"]+")")
            require((paper["pmcid"],key) not in reviews,"Already reviewed at baseline")
            ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key,**fields))
        render.append((tool,group))
    statuses=Counter(t["implementation_status"] for t in inventory)
    obs=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,ibd_tools_qualification=QUAL,implementation_status_counts=dict(statuses),
                   distinct_named_tools=len(inventory),paper_tool_observations=obs,reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=obs-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=237,upstream=191,including_existing_adapters=237+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"Updated inventory or ledger differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,inventory,summary,ledger,registry])}
    notice=("IBD segment detection and endpoint refinement",
            "250 papers · 237 validated tool families (46 native, 191 upstream) · 2,461 reviewed uses · 330 pending uses · 215 missing labels",
            NOTES["hapibd"]+" "+NOTES["ibd-ends"],ACTION,"ibd-tools.md","ibd-tools-notice","community-clustering-notice")
    after.update(publish_review_views(before,META,papers,inventory,summary,render,None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):
            sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    a=parser.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires the frozen full texts")
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
