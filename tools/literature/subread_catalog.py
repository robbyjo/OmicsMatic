"""Publish verified featureCounts operations without counting the Subread distribution twice."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess
import finemap_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views,require,update_outputs
from subread.source_roles import SUITE,COUNTER,census,roles

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
read,encode=prior.read,prior.encode
BASE="d98506a066a23a80bbc18e35b2bb7c5d57f10438"
DIR="docs/literature/subread/"
QUAL,REGISTRY,CENSUS=[DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","CENSUS")]
ENTRY="src/main/java/org/jlinalg/cli/FeatureCountsCli.java"
NOTE="The Subread suite name identifies the featureCounts gene or peak counter in these five papers. The CLI supports historical counting editions and native merging of gene-hit tables."
ACTION="Read WARNINGS.md. Select the reported edition, identify the counting unit and specify strand explicitly. The authors' combined raw table omits 92 ERCC controls present in their individual hit tables."
NOTICE="250 papers · 222 validated tool families (42 native, 180 upstream) · 2,390 reviewed uses · 395 pending uses · 224 missing labels"
def totals():
    return dict(prior.totals(),observations=2785,reviewed_uses=2390,pending_uses=395,missing_labels=224)

def transition(cache=None):
    q=read(ROOT/QUAL)
    for name,sha in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==sha,"Validation source differs: "+name)
    for name,sha in q["fixture_sha256"].items():
        require(hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==sha,"Fixture differs: "+name)
    require(q["study"]["samples"]==8 and q["study"]["genes"]==58143 and all(r["count_differences"]==0 for r in q["study"]["comparisons"].values()),"Study counts differ")
    require(q["study"]["comparisons"]["all"]["matched_values"]==464408,"Published cohort matrix differs")
    require(all(r["full_generation_readback"] for r in read(ROOT/DIR/"REFERENCE-GCS.json")["files"].values()),"Reference readback incomplete")
    releases=read(ROOT/"tools/literature/subread/releases.json")
    require(len(releases)==7 and q["editions"].keys()==releases.keys(),"Historical edition qualification incomplete")
    for version,profiles in q["editions"].items():
        require(profiles.keys()=={"reads","fragments"},"Missing count unit for "+version)
        for result in profiles.values():
            require(result["counts_compared"]==40 and result["count_mismatches"]==result["summary_mismatches"]==0 and all(result["assigned"]),"Release comparison failed: "+version)
    require(q["saf_intervals"]["features"]==50 and q["saf_intervals"]["count_mismatches"]==0 and q["controls"]["wrong-edition"]==3 and q["controls"]["unsupported-junction"]==2,"Positive or negative controls failed")
    require(all(c["all_extra_ids_are_ERCC"] and c["only_hit_table_genes"]==92 for c in q["study"]["comparisons"].values()),"Unaccounted matrix rows")
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Previous population differs")
    captured=census(papers,cache) if cache else read(ROOT/CENSUS)
    after={CENSUS:encode(captured)}
    groups=[]
    for key in (SUITE,COUNTER):
        tool=next(t for t in inventory if t["id"]==key)
        provider=next(t for t in registry if t["id"]==key)
        source=roles(captured,papers,key)
        supported=source["papers"]
        all_ids=captured["confirmed_papers"][key]
        path=DIR+key.upper()+"-SOURCE-ROLES.json"
        after[path]=encode(source)
        if key==SUITE:
            provider.update(current_coverage="validated-family-alias",existing_source=ENTRY,coverage_note=NOTE,
                            family_alias_of=COUNTER,implementation_family_id=COUNTER,upstream_family_credit_added=0,native_family_credit_added=0)
            tool.update(provider,implementation_status="validated-family-alias",implementation_source=ENTRY,implementation_scope=NOTE,validation_note="The original gene counter was compared on human RNA-seq alignments. One study also supplied eight original hit tables for a direct comparison with its published matrices.")
        else:
            scoped="Historical Subread count profiles and a native gene-hit table merge are now available alongside the existing 2.1.1 workflow. Check the version, assay and units for each study."
            provider.update(coverage_note=scoped)
            tool.update(coverage_note=provider["coverage_note"],implementation_scope=tool["implementation_scope"]+" "+scoped,validation_note=tool["validation_note"]+" Older releases were checked against their original Linux executables and the native merge against published raw matrices.")
        tool.update(papers=all_ids,paper_count=len(all_ids),source_role_qualification=path,
                    historical_count_qualification=QUAL,paper_role_coverage={**tool.get("paper_role_coverage",{}),**{pid:r["scope"] for pid,r in supported.items()}})
        groups.append((tool,supported))
        for paper in papers:
            pid=paper["paper_id"]
            if pid not in supported:continue
            r=supported[pid];a=r["primary"]
            uses=paper["tools"]
            use=next((u for u in uses if u["tool_id"]==key),None)
            if use is None:
                use=dict(tool_id=key,tool=tool["name"],extraction_score=None,version_reported_near_name=None)
                ix=next((i for i,u in enumerate(uses) if u["tool"].casefold()>tool["name"].casefold()),len(uses))
                uses.insert(ix,use)
            else:
                require(use["evidence_paragraph_sha256"]==a["paragraph_sha256"],"Previous primary paragraph differs: "+pid)
            record=dict(analysis_role=r["role"],use_summary=r["use_summary"],implementation_scope_note=r["scope"],
                        evidence_paragraph_sha256=a["paragraph_sha256"],supporting_evidence=r["paragraphs"][1:],
                        source_role_qualification=dict(operation=r["role"],reported_edition=r["edition"],attribution="reviewed study methods"))
            use.update(record,evidence_paragraph_index=a["paragraph_index"],evidence_section=a["section"],matched_text=a["matched_text"],
                       evidence_locator=paper["fulltext_url"]+" (section: "+a["section"]+")",usage_context="analysis-method-description",
                       review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                       evidence_selection="individually-reviewed-complete-named-context-census")
            review=next((u for u in ledger["reviews"] if u["tool_id"]==key and u["pmcid"]==paper["pmcid"]),None)
            if review is None:
                review=dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=key)
                ledger["reviews"].append(review)
            review.update(record)
    counts=Counter(t["implementation_status"] for t in inventory)
    n=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,subread_qualification=QUAL,paper_tool_observations=n,
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=n-len(ledger["reviews"]),implementation_status_counts=dict(counts))
    summary["integration_family_counts"]["validated_alias_labels_excluded_from_extra_credit"]=counts["validated-family-alias"]
    require(validate(papers,inventory,summary,ledger,registry)==totals(),"Updated population differs")
    after.update({k:encode(v) for k,v in zip([*META[:3],META[7],REGISTRY],[papers,inventory,summary,ledger,registry])})
    notice=("Subread featureCounts historical releases and gene-hit tables",NOTICE,NOTE,ACTION,"subread-counts.md","subread-counts-notice","finemap-notice")
    views=publish_review_views(before,META,papers,inventory,summary,groups,None,notice)
    # Earlier featureCounts studies keep their published role presentation.
    page=views[META[8]].decode()
    pattern=r"(\[(?:'[a-z0-9_-]+',)*'subread-suite'),'featurecounts'(\]\.includes\(t\.tool_id\)\?esc\(t\.tool\))"
    page,n=re.subn(pattern,r"t.tool_id==='featurecounts'&&t.source_role_qualification||\1\2",page)
    require(n==1,"Missing partial role selector")
    views[META[8]]=page.encode()
    body=views[META[6]].decode()
    body,n=re.subn(r"(?m)^\| featureCounts \| "+str(len(groups[1][1]))+r" \| ", "| featureCounts | 16 | ",body)
    require(n==1,"Partial featureCounts plan row differs")
    views[META[6]]=body.encode()
    after.update(views)
    sums=checksums(before[SUMS])
    for k,v in after.items():
        if k.startswith(DATA+"/"):sums[Path(k).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+eol for k,v in sorted(sums.items())).encode()
    return before,after

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true");a=p.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires the 250 original XML files")
    before,after=transition(a.xml_cache);update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
