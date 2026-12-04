"""Publish the CAUSE 1.2.0 integration and independently reviewed study uses."""
import argparse
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

import illumina_study_catalog as prior
from catalog_count_invariants import validate
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "bca530e069564c9f7fa14a69102ec3e748af3e8b"
DIR = "docs/literature/cause-studies/"
SOURCE, QUAL, REGISTRY = (DIR + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY = "src/main/java/org/jlinalg/cli/CauseMrCli.java"
GUIDE = "cause-mr.md"
NOTE = "CAUSE 1.2.0 nuisance estimation and Bayesian sharing/causal model fitting, with native LD clumping, paired ELPD checks and directional replay of reported results."
ACTION = "Use matched alleles and a direction-specific clumped SNP set or matched LD panel. Install CAUSE 1.2.0 with loo 2.4.1 for new fits. Correlated pleiotropy can limit interpretation."


def totals():
    return dict(prior.totals(), reviewed_uses=2590, pending_uses=205, scoped_families=249, upstream=200, missing_labels=204)


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    source = read(ROOT/SOURCE)
    prior.verify_roles(papers,cache,source,patterns={"cause":re.compile(r"\bCAUSE\b|[Cc]ausal [Aa]nalysis [Uu]sing [Ss]ummary [Ee]ffect")})
    roles = source["roles"]["cause"]
    q = read(ROOT/QUAL)
    require(q["runtime"]["cause"]=="1.2.0" and q["runtime"]["loo"]=="2.4.1","Runtime versions differ")
    for case,count,priors,variants in [("forward",1000000,{"10"},1215),("reverse",101835,{"2","10","100"},831),
                                       ("panel",101835,{"10"},13)]:
        result=q["runs"][case]
        require(result["nuisance"]==count and result["fits"].keys()==priors,"Nuisance or prior comparison missing")
        for fit in result["fits"].values():
            require(fit["model_variants"]==variants and fit["full_marginal_and_joint_grids_compared"] and
                    fit["maximum_elpd_difference"]<1e-6 and fit["maximum_variant_difference"]<1e-6 and
                    fit["maximum_posterior_summary_difference"]<1e-6,"Posterior or ELPD discrepancy")
    require(q["studies"]["P088"]["comparisons"]==6 and q["studies"]["P131"]["comparisons"]==18 and
            q["studies"]["P088"]["max_p_absolute_difference"]<1e-12 and q["studies"]["P131"]["max_z_absolute_difference"]<1e-10,
            "Published table comparison failed")
    require(q["controls"]=={"invalid_input_exit":2,"missing_runtime_exit":3,"original_warning_prominent":True},"Failure controls missing")
    refs=read(ROOT/DIR/"REFERENCE-GCS.json")["bundle"]
    require(refs["full_generation_readback"] and len(refs["members"])==5,"Reference recovery missing")
    tool=next(t for t in tools if t["id"]=="cause")
    provider=next(t for t in registry if t["id"]=="cause")
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and set(tool["papers"])==roles.keys(),"Prior CAUSE coverage differs")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,
                validation_note="Five original-package comparisons on public GWAS data, native LD selection versus PLINK, and replay of 24 released study model contrasts.",
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    rendered=prior.review_uses(papers,ledger,"cause",roles,SOURCE)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,cause_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=249,native=49,upstream=200,including_existing_adapters=249+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("CAUSE model comparison in two human GWAS studies",
            "250 papers · 249 validated tool families (49 native, 200 upstream) · 2,590 reviewed observations · 205 pending observations · 204 missing labels",
            NOTE,ACTION,GUIDE,"cause-study-notice","illumina-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,rendered)],None,notice))
    prior.update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
