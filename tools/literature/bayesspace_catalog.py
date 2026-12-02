"""Publish BayesSpace's qualified study operations against the preceding catalog revision."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import visium_matrix_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "55e173f52cc4e63d9089ffa888c22e115626e45e"
DIR = "docs/literature/bayesspace/"
QUAL, SOURCE, REGISTRY = [DIR+n+".json" for n in ("QUALIFICATION","SOURCE-ROLES","REGISTRY")]
ENTRY = "src/main/java/org/jlinalg/cli/BayesSpaceCli.java"
NOTE = "BayesSpace 1.5.1 fits joint Harmony-adjusted spatial clusters, six subspots per Visium spot and XGBoost expression predictions. Java computes sample-weighted module means from supplied scores and labels."
ACTION = "Read WARNINGS.md. The temporal-cortex article and archived scripts use different iteration counts. Script 29 also attaches marker names in a different order from its flattened expression values. Check the profile and output labels. Skip upstream fits if the private R runtime is unavailable."
NOTICE = "250 papers · 219 validated tool families (42 native, 177 upstream) · 2,385 reviewed uses · 397 pending uses · 228 missing labels"
USE = {
    "P021": "Loaded nine published spatial domain labels, averaged module PC1 within each sample and domain, then averaged the available sample means within each domain.",
    "P085": "Offset slides in a grid, computed 50 PCs, corrected by sample with Harmony and selected nine human and fifteen mouse spatial clusters by anatomy. The archived human script tests five through ten clusters. Mouse code explicitly fits fifteen, ten and twenty.",
    "P096": "Used seven PCs and eight clusters to infer six subspots per Visium spot, then fit gene-specific XGBoost models. The paper reports 100000 iterations and 10000 burn-in. Both archived scripts use 10000 and 1000 across four samples."
}
SCOPES = {
    "P021":"The Java module-means profile reproduces the two-stage mean from supplied spot scores, sample identities and domain labels. The notebook reuses the spatialDLPFC labels. Upstream per-module PC1 construction and the cohort visualizations remain separate.",
    "P085":"The joint profiles reproduce the two slide-offset layouts, sample Harmony and archived candidate counts with upstream BayesSpace. The comparison used four human reference sections. The paper did not specify the BayesSpace release. Anatomical selection and original study specimens require independent review.",
    "P096":"Both iteration profiles were compared with direct BayesSpace 1.5.1 on an adjacent patch of the released DH1a section. The adapter provides matrix-labelled gene predictions and a separately labelled reconstruction of script 29's positive-value export. A full four-section analysis remains open."
}


def totals():
    return dict(prior.totals(),scoped_families=219,upstream=177,missing_labels=228)


def transition():
    read,encode=prior.read,prior.encode
    qualification=read(ROOT/QUAL)
    require(qualification["java_tests"]==dict(tests=4,errors=0,failures=0,skipped=0),"Java regression evidence differs")
    for name,digest in qualification["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,"Validated source differs: "+name)
    for key in ("joint-human","joint-mouse"):
        x=qualification["profiles"][key]
        require(x["spots"]==384 and x["labels_compared"]==384*(6 if key=="joint-human" else 3)
                and x["maximum_harmony_difference"]<1e-10,"Joint comparison incomplete")
    for key in ("subspot-script","subspot-paper"):
        x=qualification["profiles"][key]
        require(x["spots"]==96 and x["predictions_compared"]==5184 and x["subspots"]==576
                and max(x[k] for k in ("spot_pc_difference","subspot_pc_difference","coordinate_difference","expression_difference"))<1e-10,
                "Subspot comparison incomplete")
    require(qualification["classic_visium"]==qualification["profiles"]["subspot-script"],"Fresh installation or classic input differs")
    require(qualification["module_means"]["score_rows"]==768 and qualification["fresh_install_verified"],"Missing qualification")
    before={k:subprocess.check_output(["git","cat-file","blob",BASE+":"+k],cwd=ROOT) for k in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous population differs")
    tool=next(x for x in tools if x["id"]=="bayesspace")
    provider=next(x for x in registry if x["id"]==tool["id"])
    source=read(ROOT/tool["source_role_qualification"])
    source["study_scripts"]=DIR+"STUDY-SOURCES.json"
    roles=source["papers"]
    require(set(roles)==set(SCOPES) and tool["implementation_status"]=="missing","Previous BayesSpace records differ")
    provider.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=NOTE)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,
                workflow_qualification=QUAL,implementation_scope=NOTE,source_role_qualification=SOURCE,
                paper_role_coverage=SCOPES,validation_note="Four direct upstream profiles and one native sample-weighting comparison used public human cortex counts. Full retrospective study execution remains open.")
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles: continue
        role=roles[pid]
        role.update(use_summary=USE[pid],scope=SCOPES[pid])
        use=next(x for x in paper["tools"] if x["tool_id"]==tool["id"])
        review=next(x for x in ledger["reviews"] if x["tool_id"]==tool["id"] and x["pmcid"]==paper["pmcid"])
        require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==role["primary"]["paragraph_sha256"],"Review anchor differs")
        for obj in (use,review):obj.update(use_summary=USE[pid],implementation_scope_note=SCOPES[pid],study_code_evidence=source["study_scripts"])
    counts=Counter(x["implementation_status"] for x in tools)
    summary.update(current_effective_registry=REGISTRY,bayesspace_qualification=QUAL,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(upstream=177,scoped=219,including_existing_adapters=219+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"New population differs")
    after={k:encode(v) for k,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    alert=("BayesSpace spatial clustering and subspot expression",NOTICE,NOTE,ACTION,"bayesspace.md","bayesspace-notice","visium-matrix-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles)],None,alert))
    sums=checksums(before[SUMS])
    for k,v in after.items():
        if k.startswith(DATA+"/"):sums[Path(k).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+k+eol for k,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
