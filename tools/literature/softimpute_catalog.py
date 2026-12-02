"""Publish the source-qualified ALS workflows and native SVD within one SoftImpute family."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import autocomplete_catalog as prior
from autocomplete.source_roles import collect
from ascat_catalog import checksums
from catalog_count_invariants import validate
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="37fab74cb291439e78b003518092d505890a8dd0"
FOLDER="docs/literature/softimpute/"
QUAL,SOURCE,REGISTRY=[FOLDER+n+".json" for n in ("QUALIFICATION","SOURCE-ROLES","REGISTRY")]
ENTRY="src/main/java/org/jlinalg/cli/SoftImputeCli.java"
NOTE="The original depression-study ALS wrapper, fivefold and tenfold observed-cell tuning, fixed-penalty R fits, and native Java soft-thresholded SVD are available."
ACTION="Read WARNINGS.md. The study wrapper exports standardized phenotypes. Check the scale, upstream rank warnings and held-out cell counts before association testing. Skip R fits if the dependency cannot be installed."
NOTICE="250 papers · 217 validated tool families (41 native, 176 upstream) · 2,359 reviewed uses · 407 pending uses · 224 missing labels"
SCOPES={
"P115":"The published ALS wrapper, adaptive penalty path, standardized latent factors and outer copy or random masks were compared on public simulated traits. The private 217-trait matrix, factor interpretation and GWAS remain open.",
"P118":"Fivefold penalty tuning and the reported fixed lambda of 108 are supported. The study did not give the complete grid or fold assignments. The comparison used public simulated participants.",
"P147":"Tenfold observed-cell mean squared error tuning was compared with direct R fits. The cited repository contains PRS analyses. The LTPI study’s original fold assignments, penalties and EHR cohorts remain unavailable here.",
}
read,encode=prior.read,prior.encode


def totals():
    return dict(prior.totals(),scoped_families=217,upstream=176,missing_labels=224)


def source_roles(previous):
    import copy
    source=copy.deepcopy(previous)
    for key,scope in SCOPES.items():
        source["papers"][key]["scope"]=scope
    source["software_sources"]={
        "R_release":"https://cran.r-project.org/package=softImpute","release":"1.4-3",
        "mdd_study":"https://github.com/andywdahl/mdd-impute/tree/ade2a977ffc27aa0257b68c6470f0a4efe8a0d7d/run_softimpute",
        "ltpi_cited_repository":"https://github.com/caina89/MDDImpute/tree/840cbd68b2d03d958d3308a910191f9ad8e59712",
        "mdd_source_sha256":{
            "setup_data.R":"f5c0ebb3f830882730c7a5da74b78742828c45d8c691e3541c9b33e703bf2a2a",
            "setup_misc.R":"c764adab89930f7a3a70d929bbaaae6082a2e58e9de5f794d0d10962497f0fd2",
            "run.R":"ea21fde79492bd586c63c6e6fee3461578fa34ef593184d520f8287966b04ea5",
            "final.R":"9ae4092ce91f5e6619262851148f76faf134bbc38ff22a58b8f2f98c8639f375",
            "my_softImpute.R":"958f8728841d886581c7852e48a526b4323e3f39058605f31e0155049a04c775"}}
    return source


def transition():
    q=read(ROOT/QUAL);cases=q["comparisons"]
    require(q["java_regression"]==dict(tests=2,failures=0,errors=0,skipped=0),"Java regression differs")
    require(cases["mdd"]["penalties"]==100 and cases["cv5"]["folds"]==5 and cases["cv10"]["folds"]==10,"Missing study comparisons")
    require(cases["copy"]["outer_hidden"]>0 and cases["random"]["outer_hidden"]>0,"Masks untested")
    require(cases["larger-panel-svd"]["cells"]==75000 and len(q["negative_controls"])==11,"Incomplete validation")
    for name,digest in q["source_sha256_lf"].items():
        require(hashlib.sha256((ROOT/name).read_bytes().replace(b"\r\n",b"\n")).hexdigest()==digest,name)
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior catalog changed")
    old=read(ROOT/prior.FOLDER/"SOFTIMPUTE-SOURCE-ROLES.json")
    source=source_roles(old)
    roles=source["papers"]
    t=next(t for t in tools if t["id"]=="softimpute")
    provider=next(p for p in registry if p["id"]==t["id"])
    assert t["implementation_status"]=="missing" and sorted(roles)==t["papers"]
    provider.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=NOTE)
    t.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,workflow_qualification=QUAL,
             implementation_scope=NOTE,source_role_qualification=SOURCE,paper_role_coverage=SCOPES,
             validation_note="The 100-penalty study fit, two outer masking experiments and fivefold and tenfold held-out comparisons matched original R software. The native SVD was independently compared on the public panel.")
    for pid,r in roles.items():
        paper=next(p for p in papers if p["paper_id"]==pid)
        u=next(v for v in paper["tools"] if v["tool_id"]==t["id"])
        review=next(v for v in ledger["reviews"] if v["pmcid"]==paper["pmcid"] and v["tool_id"]==t["id"])
        assert u["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==r["primary"]["paragraph_sha256"]
        u["implementation_scope_note"]=review["implementation_scope_note"]=r["scope"]
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,softimpute_qualification=QUAL,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(upstream=176,scoped=217,including_existing_adapters=217+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Catalog counts changed")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    notice=("SoftImpute phenotype matrix completion",NOTICE,NOTE,ACTION,"softimpute.md","softimpute-notice","autocomplete-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(t,roles)],None,notice))
    sums=checksums(before[SUMS])
    for n,v in after.items():
        if n.startswith(DATA+"/"):sums[Path(n).name]=hashlib.sha256(v).hexdigest()
    eol="\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS]="".join(v+"  "+n+eol for n,v in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path);p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    if a.xml_cache:
        audited=collect(a.xml_cache)
        require(audited["softimpute"]==read(ROOT/prior.FOLDER/"SOFTIMPUTE-SOURCE-ROLES.json"),"Original 250-paper census changed")
    require(not a.apply or a.xml_cache,"Source XML cache required to apply")
    before,after=transition()
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),indent=2))
