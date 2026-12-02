"""Publish the four reviewed StarDist uses and update the two linked bin2cell roles."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import bayesspace_catalog as prior
from visium_matrix_catalog import read,encode
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views,require,update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="a71f70018dba924d204cf1ebccda7ad874101df9"
DIR="docs/literature/stardist/"
QUAL,REGISTRY=DIR+"QUALIFICATION.json",DIR+"REGISTRY.json"
ENTRY="src/main/java/org/jlinalg/cli/StarDistCli.java"
NOTE="Original StarDist 0.9.1 segments prepared H&E and expression images using the study-specific bin2cell releases. It can also fit a 3D model from annotated volumes and apply a supplied model."
ACTION="Read WARNINGS.md. Confirm image resolution and model identity. The adrenal slides use 0.5 microns per pixel and probability 0.01. The lung study uses 0.38 and both thresholds 0.1. Obtain the original custom model for P010 or the in-house classifier for P158 before interpreting study-specific results."
NOTICE="250 papers · 220 validated tool families (42 native, 178 upstream) · 2,385 reviewed uses · 397 pending uses · 227 missing labels"
SCOPES={
 "stardist":{
  "P010":"Upstream 3D fitting and inference were tested on public annotated controls. Study-specific training images, preprocessing and fitted weights are required to repeat the field-of-view predictions.",
  "P051":"Both Python image profiles used the original 0.3.2 wrapper and named models. Controls were a public adrenal H&E patch and a fluorescence image. The original lung expression image and the separate ImageJ DAPI workflow remain untested.",
  "P117":"The archived notebook names the H&E model and probability threshold for both slides. Nucleus masks on one 1024-square patch per deposited slide were compared with direct StarDist. Full slides and HD bin assignment remain open.",
  "P158":"The paper reports a custom dentate gyrus classifier. The linked Zenodo record returned HTTP 410 and the checked repository contains sequencing analyses. Obtain the classifier, labels and thresholds to reproduce this role."},
 "bin2cell":{
  "P051":"The StarDist H&E and fluorescence calls run through bin2cell 0.3.2. Destriping, image generation, secondary labels, expansion and cell aggregation remain pending.",
  "P117":"StarDist masks were compared on both adrenal slides using bin2cell 0.3.0. The notebook also expands the masks and combines the 2-micron bins, which remain pending."}}
ADRENAL="Segmented male and female adrenal Visium HD H&E images at 0.5 microns per pixel with bin2cell 0.3.0 and the 2D_versatile_he model. The archived notebook sets probability to 0.01 and uses the model's NMS default."
def totals():
    return dict(prior.totals(),scoped_families=220,upstream=178,missing_labels=227)

def transition():
    q=read(ROOT/QUAL)
    require(q["java_tests"]==dict(tests=5,errors=0,failures=0,skipped=0) and q["fresh_install_verified"],"Missing test or runtime evidence")
    for name in ("adrenal-male","adrenal-female","lung-he","lung-gex","demo","custom"):
        check=q["comparisons"][name]
        require(check["objects"]>0 and check["compared"]>100000 and check["mismatches"]==0,"Incomplete labels: "+name)
    for field in ("probability","distances"):
        require(q["training_comparison"][field]["max_absolute_difference"]<1e-5,"3D fit differs")
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")["files"]
    require(len(refs)==13 and all(v["full_generation_readback"] and v["generation"] for v in refs.values()),"Reference readback incomplete")
    for k,digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,"Validated source differs: "+k)
    before={k:subprocess.check_output(["git","cat-file","blob",BASE+":"+k],cwd=ROOT) for k in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous totals differ")
    after={}
    groups=[]
    for tid,scopes in SCOPES.items():
        tool=next(t for t in tools if t["id"]==tid)
        provider=next(t for t in registry if t["id"]==tid)
        require(tool["implementation_status"]=="missing","Previous status differs")
        source=read(ROOT/tool["source_role_qualification"])
        source["study_scripts"]=DIR+"STUDY-SOURCES.json"
        roles=source["papers"]
        require(scopes.keys()==roles.keys(),"Source roles differ")
        where=DIR+("SOURCE-ROLES.json" if tid=="stardist" else "BIN2CELL-SOURCE-ROLES.json")
        if tid=="stardist":
            provider.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=NOTE)
            tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,
                        workflow_qualification=QUAL,implementation_scope=NOTE,validation_note="Exact 2D and 3D comparisons with upstream on public controls. The custom P158 classifier is pending.")
            roles["P117"]["use_summary"]=ADRENAL
        else:
            tool["implementation_scope"]="The two study-specific StarDist calls are available. Reconstruction of cell counts from spatial bins remains pending."
            provider["coverage_note"]=tool["implementation_scope"]
        tool.update(source_role_qualification=where,paper_role_coverage=scopes)
        for paper in papers:
            pid=paper["paper_id"]
            if pid not in roles:continue
            role=roles[pid]
            role["scope"]=scopes[pid]
            use=next(u for u in paper["tools"] if u["tool_id"]==tid)
            review=next(u for u in ledger["reviews"] if u["tool_id"]==tid and u["pmcid"]==paper["pmcid"])
            require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==role["primary"]["paragraph_sha256"],"Primary anchor changed")
            for row in (use,review):
                row.update(use_summary=role["use_summary"],implementation_scope_note=scopes[pid],study_code_evidence=source["study_scripts"])
        after[where]=encode(source)
        groups.append((tool,roles))
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,stardist_qualification=QUAL,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(upstream=178,scoped=220,including_existing_adapters=220+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New totals differ")
    after.update({k:encode(v) for k,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])})
    alert=("StarDist nuclear segmentation",NOTICE,NOTE,ACTION,"stardist.md","stardist-notice","bayesspace-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,alert))
    sums=checksums(before[SUMS])
    for k,v in after.items():
        if k.startswith(DATA+"/"):sums[Path(k).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+eol for k,v in sorted(sums.items())).encode()
    return before,after

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
