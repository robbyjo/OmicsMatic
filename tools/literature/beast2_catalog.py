"""Publish the independently qualified BEAST 2 stochastic inference adapter within the frozen paper cohort."""
import argparse
from collections import Counter
import json
from pathlib import Path

import cibersortx_catalog as prior
from beast2.source_roles import audit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "71926d9ddaf505deb2d7599d57dab7ca0c991a7a"
SCIENCE = "9f421052da24d4fc19d6efc612584185164e3d88"
DIR = "docs/literature/beast2/"
SOURCE, SCOPE, REGISTRY = [DIR+f for f in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
NOTICE, GUIDE = "beast2-notice", "literature/beast2/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/Beast2Cli.java"
COMMANDS = ["beast2 run-original"]
METHODS = {
    "P002":"The published Methods cite BEAST. This catalog entry records that bibliographic attribution.",
    "P041":"Inferred human mitochondrial phylogenies with BEAST 2.6.0. The original Methods name the release and Supplementary Note 7 describes the analysis.",
}
NOTES = {
    "P002":"Bibliographic method attribution only. No study data or workflow were replayed.",
    "P041":"The Methods identify BEAST 2.6.0 for mitochondrial inference. The historical inputs and posterior are unavailable for public replay. Four previously checked clade-age readings come from the published figure.",
}
DETAIL = ("BEAST 2 performs Bayesian phylogenetic inference by MCMC. The adapter runs a trusted local BEAST 2.6.0 or 2.6.7 release on a supplied XML analysis "
          "and retains its traces and sampled trees. Independent public primate controls include the original release’s relaxed-clock and skyline examples.")
ACTION = ("Use the declared release and record the seed. SKIP3 identifies a missing input or compatible runtime. "
          "FAIL2 identifies an invalid configuration or failed execution. Review the sampled trace before interpreting estimates.")
PRIORITY = ("**Next source-review opportunity is Tracer 1.7.** P041 Supplementary Note 7 explicitly credits it for chain diagnostics. "
            "A first check can compare effective sample sizes and posterior summaries from its original release against the public primate logs used here. "
            "Tracer has no standalone label in the current inventory; establish its supplementary source record before adding credit. "
            "Higher-frequency pending tools include MaxQuant (six papers), Guppy (five), DRAGEN (four) and BCL Convert, Harmony imaging and MSFragger (three each). "
            "Full validation of those workflows requires the corresponding vendor distribution, instrument platform or study files. "
            "At the recent pace of roughly 21 families per active day, the 221 remaining labels represent about 11 further active days if access and difficulty stay comparable. "
            "[Tracer documentation](https://beast.community/tracer) · [P041 Supplementary Note 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf#page=25)")
raw_git, sha = prior.raw_git, prior.sha
EVIDENCE = ["BUILD.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","REFERENCES.json","PRIMATE-COMPARISON.json","PRIMATE-REFERENCES.json","SOURCE-ROLES.json"]


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    old = prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,upstream=old["upstream"]+1,missing_labels=old["missing_labels"]-1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for fmt,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        old=fmt.format(prior.totals()[key])
        require(intro.count(old)==1,"Prior handover count changed")
        intro=intro.replace(old,fmt.format(totals()[key]))
    prev=prior.REGISTRY.removeprefix("docs/literature/")
    require(prev in intro and sections.count(prior.PRIORITY)==1,"Prior handover changed")
    intro=intro.replace(prev,REGISTRY.removeprefix("docs/literature/"))
    detail=(DETAIL+" Across two additional public primate models, all 196,043 scalar trace values matched direct BEAST 2.6.0, and all 60 estimates from two seeds fell within the original regression tolerances. "
            "[Guide](beast2/README.md) · [CLI](beast2/ADAPTER.md) · [Tutorial comparison](beast2/ORIGINAL.md) · [Primate models](beast2/PRIMATE.md)")
    notes="\n".join("- **"+pid+"** "+note for pid,note in NOTES.items())
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def paper_uses(papers,ledger,record):
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in METHODS: continue
        src=record["reviewed_roles"][pid]
        require(paper["pmcid"]==src["pmcid"] and paper["xml_sha256"]==src["xml_sha256"],"Source identity differs")
        rows=[r for r in paper["tools"] if r["tool_id"]=="beast2"]
        reviews=[r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="beast2"]
        require(len(rows)==len(reviews)==1 and all(r["evidence_paragraph_sha256"]==src["anchor_sha256"] for r in rows+reviews),"Method locator differs")
        for row in rows+reviews:
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],source_role_qualification=dict(record=SOURCE,role=src["role"]))
            if pid=="P002":
                row.update(analysis_role="Bibliographic method attribution",evidence_section="Methods (bibliographic citation)",
                           evidence_locator="https://pmc.ncbi.nlm.nih.gov/articles/"+src["pmcid"]+"/")
                for key in ("version_reported","version_reported_near_name"):
                    if key in row: row[key]=None
            else:
                row["analysis_role"]="Human mitochondrial phylogenetic inference"
        rows[0]["tool"]="BEAST 2"


def qualify():
    build=read("BUILD.json")
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and set(build["packaged_commands"])=={"run-original"},"Packaged release differs")
    for name,check in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==check,"Immutable source differs: "+name)
    original,diag,refs=read("ORIGINAL-COMPARISON.json"),read("ORIGINAL-DIAGNOSTICS.json"),read("REFERENCES.json")
    require(original["status"]=="PASS" and diag["status"]=="PASS" and refs["status"]=="PASS","Incomplete BEAST 2 public controls")
    require(original["jar_sha256"]==diag["producer_sha256"]==build["jar_sha256"],"Scientifically tested producer differs")
    diagnoses=diag["cases"]
    require(len(diagnoses)>=7 and {r["exit_code"] for r in diagnoses}=={2,3} and
            all(r["diagnostic_verified"] and r["scientific_outputs"]==0 for r in diagnoses),
            "Missing prerequisites or failed analyses produced an invalid result")
    compressed=diag["compressed_primate_control"]
    require(compressed["all_scalar_and_tree_samples_exact"] and compressed["direct_and_packaged_state_nodes_exact"] and
            compressed["checkpoint_state_nodes"]==15 and compressed["last_logged_state"]==2000 and compressed["final_checkpoint"]==2051 and
            len(diagnoses)==9 and sum(r["exit_code"]==3 for r in diagnoses)==4,"Observed release diagnostics or gzipped control differ")
    source=original["source"]
    require(source["taxa"]==12 and source["sites"]==898 and source["chain_length"]==1000000,"Independent primate alignment or chain length differs")
    runs=original["cases"]
    require(set(runs)=={"2.6.0","2.6.7"} and all(set(by_seed)=={"73040","73041"} for by_seed in runs.values()),"Two-release, two-seed coverage required")
    for release,by_seed in runs.items():
        for seed,r in by_seed.items():
            require(r["trace_rows"]==5001 and r["trace_fields"]==25 and r["tree_rows"]==1001 and
                    r["retained_trace_rows"]==4501 and r["retained_tree_rows"]==901 and r["trace_values_equal"] and
                    r["tree_bytes_equal"] and r["sampled_tree_labels_equal"] and r["trace_file_bytes_equal"] and r["state_file_bytes_equal"] and
                    r["final_state_variables_equal"] and r["matched_trace_values"]==125025 and r["independent_R"]["binary_edges"]==22022,"Original posterior mismatch in "+release+" seed "+seed)
    require(refs["new_original_objects"]==5 and refs["existing_original_objects"]==9 and len(refs["objects"])==14 and refs["original_bytes"]==33031052 and
            all(obj["full_generation_readback_verified"] for obj in refs["objects"]),"Incomplete original source recovery")
    primate=read("PRIMATE-COMPARISON.json")
    pr=read("PRIMATE-REFERENCES.json")
    require(primate["release"]=="2.6.0" and primate["jar_sha256"]==build["jar_sha256"] and pr["status"]=="PASS" and all(x["full_generation_readback_verified"] for x in pr["objects"]),"Primate release regression or references are incomplete")
    expected={"testBSPNoClock":(16,170017),"testUCRelaxedClockLogNormal":(14,26026)}
    require(set(primate["cases"])==set(expected),"Primate regression case set changed")
    for name,(parameters,trace_values) in expected.items():
        case=primate["cases"][name]
        require(len(case["taxa"])==6 and case["sites"]==768 and case["final_state"]==10000000 and case["expected_parameters"]==parameters and case["all_packaged_trace_values_identical"] and
                case["packaged_trace_values_compared"]==trace_values and set(case["direct_runs"])=={"128","129"} and
                all(x["estimates_within_source_tolerance"]==parameters and x["effective_sizes_above_100"]==parameters for x in case["direct_runs"].values()),
                "Primate release regression differed in "+name)
    evidence={}
    for filename in EVIDENCE:
        published=raw_git(SCIENCE,DIR+filename)
        require(json.loads(published)==read(filename),"Published scientific evidence differs: "+filename)
        evidence[filename]=sha(published)
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence,public_commands=COMMANDS,native_commands=[],upstream_commands=COMMANDS)


def transition(cache):
    base={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(base[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache)
    require(record==read("SOURCE-ROLES.json") and set(record["reviewed_roles"])==set(METHODS),"Paper audit differs")
    scope=qualify()
    item,=[r for r in inventory if r["id"]=="beast2"]
    provider,=[r for r in registry if r["id"]=="beast2"]
    require(item["papers"]==list(METHODS) and item["implementation_status"]==provider["current_coverage"]=="missing","Baseline coverage differs")
    paper_uses(papers,ledger,record)
    status="upstream-adapter-validated"
    provider.update(name="BEAST 2",current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=[],upstream_commands=COMMANDS,public_CLI_available=True,global_CLI_dispatch_available=True,
                current_qualification=SCOPE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals(); statuses=Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY,beast2_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],upstream=n["upstream"],including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    checks=reconcile_named_coverage(inventory,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,"New census differs")
    for current,name,key in [(inventory,META[1],"id"),(registry,prior.REGISTRY,"id"),(ledger["reviews"],META[7],"tool_id")]:
        old=json.loads(base[name])
        if name==META[7]: old=old["reviews"]
        require([r for r in old if r[key]!="beast2"]==[r for r in current if r[key]!="beast2"],"Unrelated record changed: "+name)
    def unrelated(items):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="beast2"]) for p in items]
    require(unrelated(papers)==unrelated(json.loads(base[META[0]])),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",reviewed_papers=list(METHODS),new_observations=0,
                 study_method_only=["P041"],bibliographic_method_attribution_only=["P002"],historical_fits_replayed=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(base[HANDOVER])
    counts=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("BEAST 2 Bayesian phylogenetic inference",counts,DETAIL+" "+" ".join(NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(base,META,papers,inventory,summary,[(item,METHODS)],"BEAST",notice))
    update_checksums(base,after)
    return base,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    missing=[f for f in EVIDENCE if not (ROOT/DIR/f).is_file()]
    if missing: parser.exit(3,"SKIP3. Finish qualification for "+", ".join(missing)+"\n")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
