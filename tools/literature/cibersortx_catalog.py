"""Publish the source-reviewed CIBERSORTx operations under the existing cibersort family ID."""
import argparse
from collections import Counter
import json
from pathlib import Path

import ggtree_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from cibersortx.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "ab89376594c37960e6a7fc2cbe8ea24b9af3a7de"
SCIENCE = "4e84b49a6c8e8c0460ce76147616d49995904583"
DIR = "docs/literature/cibersortx/"
SOURCE, SCOPE, REGISTRY = [DIR+f for f in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
NOTICE, GUIDE = "cibersortx-notice", "literature/cibersortx/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/CibersortxCli.java"
NATIVE = ["cibersortx fractions", "cibersortx prepare-reference", "cibersortx summarize-fractions"]
LICENSED = ["cibersortx signature-original", "cibersortx fractions-original"]
COMMANDS = NATIVE + LICENSED
METHODS = {
    "P046":"Estimated relative cell fractions in sorted human cortical RNA libraries with a matched single-cell reference, B-mode correction and 100 permutations.",
    "P148":"Estimated relative abundances of 22 immune cell populations in colorectal tumors using LM22 with B-mode batch correction enabled and quantile normalization disabled. Retained mixtures with fit P < 0.05.",
}
NOTES = {
    "P046":"All 112 displayed fractions were checked in 14 cortical mixtures. The 14 deposited RSEM files agreed with tximport for counts and TPM. Two eight-class reference preparations reflect different labels in the Methods (iN) and figure (AC). The trained historical signature is unavailable.",
    "P148":"The 121 displayed mixtures yielded 5,324 figure-derived abundances across relative and absolute scales. Five Wilcoxon P-values reconstructed from the figure markers agree at the reported precision with two-sided tests, although the caption specifies one-sided tests. Per-mixture fit P-values and exact original fractions were unavailable.",
}
DETAIL = ("CIBERSORTx estimates cell-type abundances in bulk human gene expression. The Java workflow prepares a labelled single-cell reference, "
          "fits relative fractions from a supplied signature without batch correction, and applies optional quality filters and group comparisons to reported abundances. "
          "Licensed signature fitting and B-mode inference have separate adapter commands. Fresh licensed execution was skipped.")
LICENSE_SETUP = ("To run signature-original or fractions-original, supply your own Stanford CIBERSORTx license and a licensed local Fractions image. "
                 "Set your personal CIBERSORTX_EMAIL and CIBERSORTX_TOKEN in a private environment or credential manager. "
                 "The native Java commands run without Stanford credentials.")
ACTION = (LICENSE_SETUP + " Use unlogged nonnegative expression and a matching signature. Native fitting uses zero permutations and reports the original uncomputed P-value sentinel 9999. "
          "The strict P < 0.05 filter requires a computed fit P-value. SKIP3 identifies a missing prerequisite. FAIL2 identifies an input or execution error.")
PRIORITY = ("**Next multi-paper opportunity is BEAST 2.** P041 names BEAST 2.6.0 for human mitochondrial inference, and P002 names 2.6.7. "
            "The TreeAnnotator work already restored both releases. A short original MCMC run on public primate mitochondrial data can test the sampler separately "
            "from tree summarization. P041’s governed historical inputs and P002’s reported application remain source records. "
            "Tracer 1.7 is a follow-up for P041 chain diagnostics. Higher-frequency pending tools include MaxQuant (six papers), Guppy (five), "
            "DRAGEN (four), and BCL Convert, Harmony imaging and MSFragger (three each), which need their corresponding vendor runtime, platform or archive. "
            "At the recent pace of roughly 21 families per active day, 222 remaining labels represent about 11 further active days if access and difficulty stay comparable. "
            "[BEAST 2 study releases](treeannotator/README.md) · [P041 Supplementary Note 7](https://pmc-oa-opendata.s3.amazonaws.com/PMC10733150.1/41586_2023_6831_MOESM1_ESM.pdf#page=25)")
raw_git, sha = prior.raw_git, prior.sha
EVIDENCE = ["BUILD.json","INFERENCE-COMPARISON.json","INFERENCE-REFERENCES.json","NATIVE-COMPARISON.json","NATIVE-REFERENCES.json",
            "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","STUDY-COMPARISON.json","STUDY-REFERENCES.json","SOURCE-ROLES.json"]


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    old=prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,native=old["native"]+1,missing_labels=old["missing_labels"]-1)


def refresh_product_notices(outputs):
    """Apply current license and execution wording to product views restored from older catalog snapshots."""
    legacy = b"CIBERSORTx bulk deconvolution in P046 and P148 remains pending."
    current = b"The public CIBERSORTx analyses for P046 and P148 were checked. Fresh licensed B-mode runs were skipped."
    intro = b"Use unlogged nonnegative expression and a matching signature."
    replacement = LICENSE_SETUP.encode() + b" " + intro
    for name in [*META[3:7], *META[8:], META[1], HANDOVER, SCOPE]:
        if name in outputs:
            # The scientific values and each view's formatting are already verified by its generator.
            data = outputs[name].replace(legacy, current).replace(b"P046 and P148 also used CIBERSORTx for bulk deconvolution.", current)
            outputs[name] = data.replace(replacement, intro).replace(intro, replacement)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for fmt,key in [("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")]:
        old=fmt.format(prior.totals()[key])
        require(intro.count(old)==1, "Prior handover count changed")
        intro=intro.replace(old,fmt.format(totals()[key]))
    prev=prior.REGISTRY.removeprefix("docs/literature/")
    require(prev in intro and sections.count(prior.PRIORITY)==1,"Historical handover changed")
    intro=intro.replace(prev,REGISTRY.removeprefix("docs/literature/"))
    detail=DETAIL+" [Commands](cibersortx/README.md) · [Paper comparisons](cibersortx/PAPERS.md)"
    notes="\n".join("- **"+pid+"** "+note for pid,note in NOTES.items())
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def qualify():
    build=read("BUILD.json")
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and
            set(build["packaged_commands"])=={v.split()[1] for v in COMMANDS},"Incomplete packaged verification")
    require(build["total_tests"] == sum(build["unit_and_regression_test_counts"].values()) and build["total_tests"] >= 12,"Incomplete regression evidence")
    for name,check in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==check,"Immutable source differs: "+name)
    inference, native, original, study=[read(f) for f in ["INFERENCE-COMPARISON.json","NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json"]]
    require(inference["status"]==native["status"]==study["status"]=="PASS" and original["status"].startswith("PASS"),"Unqualified science")
    require(all(r["jar_sha256"]==build["jar_sha256"] for r in (inference,native,study)) and
            original["producer_sha256"]==build["jar_sha256"],"Scientific producer differs")
    cases=inference["cases"]
    require(set(cases)=={"pbmc","pbmc_qn","breast","pure"} and cases["pbmc"]["original_CIBERSORTx_result"]["maximum_absolute_error"]<1e-6 and
            cases["breast"]["samples"]==100 and cases["pure"]["largest_fraction_is_source_type"]==cases["pure"]["samples"] and
            all(r["all_selected_nu_equal_R"] and r["R_comparison"]["maximum_absolute_error"]<1e-5 for r in cases.values()),
            "Source inference or independent human benchmark differs")
    c=native["cortex_reference"]; b=native["human_whole_blood"]
    require(c["expression_fields"]==21381240 and c["all_ordered_symbols_and_source_value_text_equal"] and c["all_source_cell_joins_and_expression_sums_equal"] and
            b["mixtures"]==29 and b["cell_types"]==22 and b["comparisons"]["Affected"]["published_tests"]==22 and
            b["comparisons"]["Category"]["published_rows"]==132 and b["comparisons"]["Affected"]["published_rows"]==44 and
            b["comparisons"]["Affected"]["max_p_error"]<1e-12,"Native reference or whole-blood qualification differs")
    require(original["licensed_engine_executions"]==0 and original["licensed_original_status"].startswith("SKIP3") and
            original["uncomputed_permutation_filter"]=={"sentinel":9999,"excluded":8,"retained":0} and
            set(r["original_abundances_exact"] for r in original["published_results"])=={24,3000},"Original result or licensed scope differs")
    s=study["submitted_summaries"]
    require(study["P046"]["printed_values"]==112 and study["P046"]["printed_values_all_equal"] and study["P046_bulk"]["files"]==14 and
            study["P046_bulk"]["all_tximport_counts_and_tpm_exact"] and s["P046"]["fractions_equal"]==112 and
            s["P148_relative"]["fractions_equal"]==s["P148_absolute"]["fractions_equal"]==2662 and
            all(not row["mixture_fit_p_supplied"] for row in s.values()) and
            sum(row["ordered_source_expression_tokens_exact"] for row in study["reference_comparisons"].values())==302010015 and
            not study["historical_signature_matrix_available"],"Study coverage or access differs")
    for f in ("NATIVE-REFERENCES.json","INFERENCE-REFERENCES.json"):
        refs=read(f)
        require(refs["status"]=="PASS" and refs["objects"] and all(obj["full_generation_readback_verified"] for obj in refs["objects"]),"Reference readback incomplete: "+f)
    refs=read("STUDY-REFERENCES.json")
    require(refs["status"]=="PASS" and refs["all_full_generations_verified"] and refs["original_reusable_objects"]==len(refs["files"])==8 and
            refs["gcs_bytes"]==sum(obj["bytes"] for obj in refs["files"].values())==115691564 and
            all(obj["generation"] and obj["full_generation_readback_verified"] for obj in refs["files"].values()),"Study reference readback incomplete")
    evidence = {}
    for filename in EVIDENCE:
        published = raw_git(SCIENCE,DIR+filename)
        require(json.loads(published)==read(filename),"Published evidence differs: "+filename)
        evidence[filename] = sha(published)
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence,public_commands=COMMANDS,
                native_commands=NATIVE,upstream_commands=LICENSED,licensed_engine_executions=0)


def paper_uses(papers,ledger,record):
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in METHODS: continue
        src=record["applied_papers"][pid]
        require(paper["pmcid"]==src["pmcid"] and paper["xml_sha256"]==src["xml_sha256"],"Source identity differs")
        rows=[r for r in paper["tools"] if r["tool_id"]=="cibersort"]
        reviews=[r for r in ledger["reviews"] if r["pmcid"]==paper["pmcid"] and r["tool_id"]=="cibersort"]
        require(len(rows)==len(reviews)==1 and all(r["evidence_paragraph_sha256"]==src["method_text_sha256"] for r in rows+reviews),"Original method hash differs")
        for row in rows+reviews:
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],
                       source_role_qualification=dict(record=SOURCE,role="applied",reported_name="CIBERSORTx"))
        rows[0]["tool"]="CIBERSORTx"


def transition(cache):
    base={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(base[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache)
    require(record==read("SOURCE-ROLES.json") and set(record["applied_papers"])==set(METHODS),"Paper audit differs")
    scope=qualify()
    item,=[r for r in inventory if r["id"]=="cibersort"]
    provider,=[r for r in registry if r["id"]=="cibersort"]
    require(item["papers"]==list(METHODS) and item["implementation_status"]==provider["current_coverage"]=="missing","Baseline coverage differs")
    paper_uses(papers,ledger,record)
    status="native-subset-validated"
    provider.update(name="CIBERSORTx",current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=LICENSED,public_CLI_available=True,global_CLI_dispatch_available=True,
                current_qualification=SCOPE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals(); statuses=Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY,cibersortx_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    checks=reconcile_named_coverage(inventory,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,"New census differs")
    for current,name,key in [(inventory,META[1],"id"),(registry,prior.REGISTRY,"id"),(ledger["reviews"],META[7],"tool_id")]:
        old=json.loads(base[name])
        if name==META[7]: old=old["reviews"]
        require([r for r in old if r[key]!="cibersort"]==[r for r in current if r[key]!="cibersort"],"Unrelated record changed: "+name)
    def unrelated(items):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="cibersort"]) for p in items]
    require(unrelated(papers)==unrelated(json.loads(base[META[0]])),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=list(METHODS),new_observations=0,
                 quantitatively_checked_papers=list(METHODS),historical_fits_replayed=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(base[HANDOVER])
    counts=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("CIBERSORTx cell-type fractions",counts,DETAIL+" "+" ".join(NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(base,META,papers,inventory,summary,[(item,METHODS)],"CIBERSORT",notice))
    refresh_product_notices(after)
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
