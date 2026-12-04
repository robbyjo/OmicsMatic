"""Reconcile five reviewed genotype demultiplexing tools against the frozen catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import ibd_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from majiq_catalog import encode,read
from paper_role_publication import publish_review_views,require,update_outputs
from vireo_source_roles import NAMES,PATTERNS,SCOPE,census

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="defdc20c18f8f80b6543a191622196275e300331"
DIR="docs/literature/vireo/"
QUAL,REGISTRY,SOURCE=(DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY="src/main/java/org/jlinalg/cli/VireoCli.java"
GUIDE="docs/vireo.md"
ROLES={"vireo":"Probabilistic donor assignment and doublet detection in pooled single-cell data",
       "souporcell":"Genotype clustering of pooled cells and cross-well donor matching",
       "demuxlet":"Reference-genotype assignment and doublet detection per droplet",
       "freemuxlet":"Genotype-free donor deconvolution and doublet detection",
       "popscle":"Suite providing demuxlet and freemuxlet for pooled single-cell data"}
NOTE="Original Vireo 0.5.8 estimates donor and doublet probabilities from pooled allele counts, with a complete, partial or absent donor reference. Java exports its singlets with the original barcode suffixes."
ACTION="Check genome build, allele overlap, genotype tag and donor labels. Keep doublets and unassigned cells visible in donor_ids.tsv. The souporcell and popscle workflows and the two atlases’ original donor assignments remain open."

def totals():
    return dict(prior.totals(),named_labels=474,provider_definitions=513,observations=2795,reviewed_uses=2471,pending_uses=324,
                scoped_families=238,upstream=192,missing_labels=216)

def qualification():
    q=read(ROOT/QUAL);refs=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(q["java_tests"]==dict(tests=4,errors=0,failures=0,skipped=0),"Java regressions differ")
    cases=q["cases"]
    require(set(cases)=={"reference-matrix","reference-vcf","unknown","partial-reference","reference-as-prior","subset-reference","planted-GT","planted-GP"},"Missing comparisons")
    require(all(v["exact_upstream_tables"] and v["exact_selected_singlets"] and v["model_pair_values_preserved"] for v in cases.values()),"Upstream table mismatch")
    require(all(cases[k]["known_truth_checked"] and cases[k]["cells"]==28 for k in ("planted-GT","planted-GP")),"Known donor controls differ")
    require(cases["reference-matrix"]["cells"]==952 and q["controls"]["no_shared_sites_and_missing_runtime"]==[2,3],"Public comparison or failure controls missing")
    require(cases["reference-matrix"]["called_doublets_with_different_pair_label"]==18 and
            q["controls"]["public_cross_encoding"]==dict(common_cells=952,same_calls=952),"Public donor or pair assignments differ")
    require(refs["full_generation_readback"] and refs["generation"] and refs["sha256"]==q["source_distribution_sha256"],"Public input restore differs")
    for name,digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,"Changed qualified source "+name)

def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior inventory differs")
    qualification()
    source=read(ROOT/SOURCE)
    if cache: require(census(ROOT,papers,cache)==source,"Full-text chronology or role differs")
    byid={p["paper_id"]:p for p in papers}
    reviewed={(r["pmcid"],r["tool_id"]) for r in ledger["reviews"]}
    render=[]
    for k,name in NAMES.items():
        role=ROLES[k];group=source["roles"][k];active=k=="vireo"
        status="upstream-adapter-validated" if active else "missing"
        description=NOTE if active else SCOPE[k]
        provider=next((v for v in registry if v["id"]==k),None)
        tool=next((v for v in tools if v["id"]==k),None)
        if k in ("freemuxlet","popscle"):
            require(provider is None and tool is None,"Unexpected existing provider "+k)
            provider=dict(id=k,name=name,pattern=PATTERNS[k]);registry.append(provider)
            tool={};tools.append(tool)
        else:
            require(provider and tool and tool["implementation_status"]=="missing" and set(tool["papers"])==set(group),"Unexpected prior observations "+k)
        provider.update(role=role,current_coverage=status,coverage_note=description,existing_source=ENTRY if active else None)
        tool.update(provider,papers=sorted(group),paper_count=len(group),implementation_status=status,implementation_scope=description,
                    implementation_source=provider["existing_source"],validation_note=description,source_role_qualification=SOURCE,
                    paper_role_coverage={pid:r["scope"] for pid,r in group.items()})
        if active:
            tool.update(current_qualification=QUAL,current_documentation=GUIDE,public_CLI_available=True,global_CLI_dispatch_available=True,
                        new_scoped_integration_credit=1,new_upstream_family_credit=1,new_native_family_credit=0)
        for pid,r in group.items():
            paper=byid[pid];anchor=r["primary"]
            row=next((u for u in paper["tools"] if u["tool_id"]==k),None)
            if row is None:
                row=dict(tool_id=k,tool=name);paper["tools"].append(row);paper["tools"].sort(key=lambda u:u["tool_id"])
            fields=dict(analysis_role=role,use_summary=r["use_summary"],implementation_scope_note=r["scope"],evidence_section=anchor["section"],
                        evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                        matched_text=anchor["matched_text"],supporting_evidence=[a for a in r["paragraphs"] if a!=anchor],
                        source_role_qualification=dict(attribution="reviewed study methods",reported_edition=r["edition"],record=SOURCE))
            row.update(fields,usage_context="analysis-method-description",review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                       evidence_locator=paper["fulltext_url"]+" (section: "+anchor["section"]+")",
                       evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None,version_reported_near_name=r["edition"])
            require((paper["pmcid"],k) not in reviewed,"Already reviewed "+pid+"/"+k)
            ledger["reviews"].append(dict(pmcid=paper["pmcid"],doi=paper["doi"],tool_id=k,**fields))
        render.append((tool,group))
    statuses=Counter(t["implementation_status"] for t in tools);obs=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,vireo_qualification=QUAL,implementation_status_counts=dict(statuses),
                   distinct_named_tools=len(tools),paper_tool_observations=obs,reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=obs-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=238,upstream=192,including_existing_adapters=238+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("Genotype demultiplexing of pooled single-cell data",
            "250 papers · 238 validated tool families (46 native, 192 upstream) · 2,471 reviewed uses · 324 pending uses · 216 missing labels",
            NOTE,ACTION,"vireo.md","vireo-notice","ibd-tools-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,render,None,notice))
    sums=checksums(before[SUMS])
    for n,b in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(b).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    require(not args.apply or args.xml_cache,"Publishing requires the frozen full texts")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
