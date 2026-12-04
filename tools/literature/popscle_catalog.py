"""Publish the two popscle inference methods without counting the suite name twice."""
import argparse
from collections import Counter
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import subprocess

import vireo_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from majiq_catalog import encode,read
from paper_role_publication import publish_review_views,require,update_outputs
from vireo_source_roles import census

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="fbe2ade560c80bed29342480adc304c57b6b2499"
DIR="docs/literature/popscle/"
QUAL,REGISTRY,SOURCE=(DIR+n+".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY="src/main/java/org/jlinalg/cli/PopscleCli.java"
NOTES={
 "demuxlet":"Original popscle demuxlet matches BAM or pileup evidence to GT, GP or PL donor genotypes. Study profiles cover candidate donors, RNA UMI filtering, read qualities, MAC and call rate. Native Java selects upstream singlets.",
 "freemuxlet":"Original popscle v0.1-beta generates cell/SNP pileups, detects doublets, clusters cells without external donor genotypes and emits cluster genotypes.",
 "popscle":"The suite provides dsc-pileup and the validated demuxlet and freemuxlet workflows. Its name earns no additional integration-family credit."}
SCOPES={
 "P073":"The tagged freemuxlet and dsc-pileup commands are validated on pooled human reads and known mixtures. The original blood cohort and its other preprocessing tools were not rerun.",
 "P187":"The 1,000 RNA UMI rule, 40 candidate donors, GT, base quality 20, mapping quality 30, MAC 4 and call rate 0.95 were exercised together on labeled controls. The liver cohort's original wells and candidate genotypes were not available for comparison.",
 "P192":"Minimum mapping quality 30 and singlet selection are supported. Complete GP and PL controls recover the known pool. The article does not specify the imputed genotype field. Original participant assignments remain unverified."}
ACTION="Inspect non-finite results, the historical BEST.POSTERIOR scale, the supplied donor field and the raw RNA UMI count used for eligibility. Check study-specific input availability before interpreting assignments."

def totals():
    return dict(prior.totals(),scoped_families=240,upstream=194,missing_labels=213)

def qualification():
    q=read(ROOT/QUAL);controls=q["controls"]
    require(q["java_tests"]==dict(tests=3,errors=0,failures=0,skipped=0),"Java tests differ")
    require(all(r["exact_direct_tables"] for r in q["methods"].values()) and len(q["methods"])==9,"Direct comparisons missing")
    require(controls["known_mixtures"]["all_named_donors_and_pairs_correct"] and controls["known_mixtures"]["free_clusters_checked_up_to_label_permutation"],"Known labels differ")
    require(controls["published_full_data_comparison"]["slice_singlets"]==14 and controls["published_full_data_comparison"]["same_named_full_data_singlets"]==12,"Public comparator differences changed")
    require(controls["missing_GP"]["nonfinite_singlet_posteriors"]==29 and controls["missing_GP"]["diagnostics_match_upstream"] and controls["incompatible_pileup_and_absent_runtime"]==[2,3],"Invalid-run or skip controls missing")
    ref=read(ROOT/DIR/"REFERENCE-GCS.json")
    require(ref["full_generation_readback"] and len(ref["files"])==11 and ref["sha256"]==q["public_panel_sha256"],"Public reference missing")
    for name,h in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==h,"Changed qualified source "+name)

def transition(cache=None):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY,prior.SOURCE]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    original=json.loads(before[prior.SOURCE])
    if cache:require(census(ROOT,papers,cache)==original,"Frozen paper census differs")
    qualification()
    source=dict(checked_papers=250,roles={k:deepcopy(original["roles"][k]) for k in NOTES})
    render=[];byid={p["paper_id"]:p for p in papers}
    for key,note in NOTES.items():
        group=source["roles"][key]
        status="validated-family-alias" if key=="popscle" else "upstream-adapter-validated"
        tool=next(t for t in tools if t["id"]==key);provider=next(t for t in registry if t["id"]==key)
        require(tool["implementation_status"]=="missing" and sorted(group)==tool["papers"],"Unexpected prior coverage")
        for pid,r in group.items():
            scope=SCOPES[pid];r["scope"]=scope
            p=byid[pid];use=next(u for u in p["tools"] if u["tool_id"]==key)
            review=next(u for u in ledger["reviews"] if u["pmcid"]==p["pmcid"] and u["tool_id"]==key)
            for row in [use,review]:
                require(row["evidence_paragraph_sha256"]==r["primary"]["paragraph_sha256"],"Reviewed evidence differs")
                row["implementation_scope_note"]=scope;row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE)
        provider.update(current_coverage=status,coverage_note=note,existing_source=ENTRY)
        tool.update(provider,implementation_status=status,implementation_scope=note,implementation_source=ENTRY,current_qualification=QUAL,
            current_documentation="docs/popscle.md",validation_note=note,public_CLI_available=True,global_CLI_dispatch_available=True,
            source_role_qualification=SOURCE,paper_role_coverage={pid:r["scope"] for pid,r in group.items()},new_scoped_integration_credit=int(key!="popscle"),
            new_upstream_family_credit=int(key!="popscle"),new_native_family_credit=0)
        if key=="popscle":tool["validated_family_members"]=["demuxlet","freemuxlet"]
        render.append((tool,group))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,popscle_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=240,upstream=194,including_existing_adapters=240+statuses["existing-adapter"],
        validated_alias_labels_excluded_from_extra_credit=statuses["validated-family-alias"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    notice=("Demuxlet and freemuxlet donor assignment",
        "250 papers · 240 validated tool families (46 native, 194 upstream) · 2,471 reviewed uses · 324 pending uses · 213 missing labels",
        NOTES["demuxlet"]+" "+NOTES["freemuxlet"],ACTION,"popscle.md","popscle-notice","vireo-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,render,None,notice))
    sums=checksums(before[SUMS])
    for n,b in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(b).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path);parser.add_argument("--apply",action="store_true");a=parser.parse_args()
    require(not a.apply or a.xml_cache,"Publishing requires frozen full texts")
    before,after=transition(a.xml_cache);update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
