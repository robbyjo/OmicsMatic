"""Admit P177's trans-ethnic Mendelian randomization estimator and study instrument selection."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000,sys.getrecursionlimit()))
import apex_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views,require,update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
raw_git,sha,encode,frozen=prior.raw_git,prior.sha,prior.encode,prior.frozen
BASE="960572663c97f11afe12bec0f3e2ec173b4b136a"
PACKAGE="2714e76ecdd94514aa3d5cf575a149442906d312"
STUDY="8cdbe35fd95c3dec6dd1599f0aa59c4f27b9ada6"
INITIAL_JAR="3f48b157e392fb11f722959b83aab3ab1ed2059236d9f93e970ee4d445fee523"
JAR="b31baa4e2b631dceb6cc08f55506514b67e0c6b901b578827b98bede11137970"
TOOL="temr";PAPER="P177";DIR="docs/literature/temr/";GUIDE="literature/temr/NATIVE.md"
REGISTRY,SCOPE,SOURCE=(DIR+p for p in ("REGISTRY.json","CATALOG-SCOPE.json","SOURCE-ROLES.json"))
NOTICE="temr-notice"
ENTRY="src/main/java/org/jlinalg/cli/TemrCli.java"
STATUS="native-subset-validated"
NATIVE=["temr fit","temr select-instruments"]
UPSTREAM=["temr fit-original"]
COMMANDS=NATIVE+UPSTREAM
ROLE_PIN="b930ecf60f60092698f5d80156185354b6d51eb644d7d9f4ed2b989b8a45e7ae"
DETAIL=("Native Java ranks exposure associations by P177's "
        "sum of unsigned normal quantiles before target-specific LD clumping. The conditional estimator supports the published equations "
        "and the original 0.1.0 package convention. Its adapter runs the original R optimizer.")
NOTE=("The authors applied TEMR to GWAS summary data for 16 biomarkers and five diseases in three target populations, using European GWAS as auxiliary data. "
      "The paper and original package use different ratio scales and different Egger-correction coefficients.")
ACTION=("Harmonize the SNP grid, alleles, and trait units across all populations. Explicitly choose paper or package-0.1.0. "
        "Provide the target LD panel, genome build and clumping window for selection. Review founder calls and allele counts in reference-qc.tsv, especially where target LD is uninformative. Inspect WARNINGS.md for an undefined Egger test, rho "
        "rounding or rank deficiency, original optimizer failure or a literal zero P-value. Restore missing data or the original R installation for "
        "SKIP3. Correct inconsistent inputs for FAIL2 and rerun in a new directory.")
RESULTS="All 29,950 measured exposure ranks agreed with R and all six target LD selections matched PLINK 1.9. At 10 Mb, 1,000 of 1,334 EAS leads were monomorphic in the reference founders. On nine harmonized human-data panels, all 27 paper-equation target estimates matched independent R within 4.30e-14 for beta. The authors' final SNP lists for their reported biomarker analyses remain unavailable."


def totals():
    n=prior.totals()
    return dict(n,scoped_families=n["scoped_families"]+1,native=n["native"]+1,missing_labels=n["missing_labels"]-1)


def handover(raw):
    sections=raw.decode().split("\n\n")
    for old,new in (("**402 tool families**","**403 tool families**"),("152 native","153 native"),
                    ("173 missing labels","172 missing labels"),("apex/REGISTRY.json","temr/REGISTRY.json")):
        require(sections[1].count(old)==1,"Handover census changed")
        sections[1]=sections[1].replace(old,new)
    i,=[i for i,b in enumerate(sections) if b.startswith("**Next human GWAS priority is TEMR")]
    tail=sections.pop(i).split("MaxQuant (six papers)",1)[1]
    next_item=("**Next source review covers four previously unregistered tools.** The 250-paper screen with targeted author code identifies 37 paper-specific ggplot2 operations and four package lists, "
               "three MendelianRandomization operations, and one package-list use each for ieugwasr and plinkbinr. [Companion tool audit](temr/COMPANION-TOOLS.md). Check study roles, present functionality and prerequisites before "
               "adding paper observations or implementation credit. MaxQuant (six papers)"+tail)
    i,=[i for i,b in enumerate(sections) if b.startswith("**Estimated time for the remaining 173")]
    sections[i]=sections[i].replace("173","172").replace("161 occur in one paper","160 occur in one paper").replace("1.7–5.8","1.7–5.7")
    new=[DETAIL+" [Native commands](temr/NATIVE.md) · [Original tool](temr/ORIGINAL.md)",
         RESULTS+" [Study evidence](temr/PAPERS.md) · [Conditional regression checks](temr/NATIVE-S9-FINAL.json) · [Human GWAS and founder checks](temr/MCHC-BENCHMARK.md)",ACTION,next_item]
    return "\n\n".join(sections[:2]+new+sections[2:]).encode()


def qualify_package():
    raw=frozen(PACKAGE,DIR+"BUILD.json");b=json.loads(raw)
    require(b["status"]=="PASS" and b["jar_sha256"]==JAR and b["java_release"]==17 and not b["hosted_actions_used"] and
            b["public_commands"]==COMMANDS and b["total_tests"]==29 and len(b["packaged_entry_checks"])==18
            and b["previous_qualification"]["jar_sha256"]==INITIAL_JAR and b["previous_qualification"]["commit"]=="288d0cec590217e8c6437b786cade2f7e512624f","Package qualification changed")
    for name,value in b["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,name).replace(b"\r\n",b"\n"))==value,"Tested source differs: "+name)
    return dict(evidence_commit=PACKAGE,evidence_sha256={"BUILD.json":sha(raw)},package_sha256=JAR,public_commands=COMMANDS,
                native_commands=NATIVE,upstream_commands=UPSTREAM)


def qualify_study():
    hashes={}
    def report(name):
        raw=raw_git(STUDY,DIR+name);hashes[name]=sha(raw)
        return json.loads(raw) if name.endswith(".json") else raw
    for name in ("NATIVE.md","ORIGINAL.md","PAPERS.md","PREPARATION.md","COMPANION-TOOLS.md","S9-UNRESOLVED.tsv","STUDY-PAGE-SOURCES.json"):
        report(name)
    role=report("SOURCE-ROLES.json")
    require(role["screened"]==250 and role["direct"]==[PAPER] and role["papers"][PAPER]["primary"]["sha256"]==ROLE_PIN,
            "Study source role changed")
    paper=report("STUDY-COMPARISON.json")
    require(paper["S9"]["distinct_pairs"]==79 and paper["S9"]["n_instruments_range"]==[3,462]
            and paper["S9"]["missing_from_16_by_5"]==[["Basophil count","Type 2 diabetes"]] and paper["OR_checks_matching"]==17,
            "Study comparisons changed")
    require(report("STUDY-REFERENCES.json")["complete_exact_generation_readback"],"Publisher references lack full readback")
    prior_s9=report("NATIVE-S9.json");ref=report("NATIVE-S9-FINAL.json")
    require(prior_s9["jar_sha256"]==INITIAL_JAR and ref["data_sha256"]==prior_s9["data_sha256"],"S9 source controls changed")
    require(ref["jar_sha256"]==JAR and ref["workbook_sha256"]==paper["workbook_sha256"] and ref["target_results"]==474
            and ref["native_vs_independent_R"]["status_counts"]=={"regular":420,"rounding_unresolved":54}
            and ref["native_vs_independent_R"]["maximum_abs_error_over_one_plus_abs_reference"]<1e-10
            and ref["regular_source_comparisons"]==210 and ref["max_abs_beta_difference_vs_source"]<1e-8
            and ref["original_direct_status"]["returned_on_rounding_unresolved"]==6 and ref["original_direct_status"]["error"]==21,
            "Conditional regression or source numerical checks changed")
    for name in ("ORIGINAL-QUALIFICATION.json","ORIGINAL-R432-QUALIFICATION.json"):
        r=report(name)
        require(r["jar_sha256"]==INITIAL_JAR and r["successful_direct_and_packaged_cases"]==9 and
                r["original_errors_reproduced"]==4 and r["numeric_fields_compared_in_rds_and_tsv"]==348 and r["maximum_scaled_error"]==0,
                "Original source validation changed: "+name)
    r=report("NATIVE-ORIGINAL-FINAL.json")
    require(r["jar_sha256"]==JAR and r["regression_fields_compared"]==300 and r["regression_max_scaled_difference"]<1e-10,
            "Native/original single-population comparisons changed")
    companion=report("COMPANION-TOOLS.json")
    require(companion["paper_count"]==250 and set(companion["summary"])=={"ggplot2","MendelianRandomization","plinkbinr","ieugwasr"},
            "Companion package review changed")
    real=report("MCHC-FINAL-QUALIFICATION.json")
    require(real["status"]=="PASS" and real["jar_sha256"]==JAR and len(real["fits"])==9 and len(real["selections"])==6 and
            all(s["full_founder_counts_equal"] for s in real["selections"]) and
            sorted((s["panel"],s["retained"],s["monomorphic"]) for s in real["selections"] if s["window_kb"]==10000)==
            [("AFR",414,27),("AMR",186,2),("EAS",1334,1000)],"Final measured founder/genotype qualification changed")
    fit=report("MCHC-FIT-COMPARISON.json")
    controls=fit["selection_controls"]["controls"]
    require(fit["jar_sha256"]["corrected"]==JAR and fit["published_study"]["reported_n_SNP"]==4 and len(controls)==6
            and all(r["rank_order_equal"] and r["ranked"]==29950 and r["plink19_exact_set"] for r in controls)
            and fit["phases"]["corrected"]["paper"]["reported"]==27
            and fit["phases"]["corrected"]["paper"]["max_absolute_delta_beta"]<5e-14
            and fit["phases"]["corrected"]["package-0.1.0"]["reported"]==27
            and sha(report("MCHC-FIT-TARGETS.tsv"))==fit["tsv_sha256"],"Real GWAS comparison changed")
    require(report("MCHC-REFERENCES.json")["complete_exact_generation_readback"],"Real public GWAS inputs lack readback")
    for name in ("MCHC-BENCHMARK.md","MCHC-INSTRUMENT-COMPARISON.json","MCHC-RELEASE-COMPARISON.json",
                 "MCHC-LD-PANELS.json","MCHC-NEALE-EXPOSURE.json","MCHC-PAN-EXPOSURE.json","STUDY-PAGE-COMPARISON.json"):
        report(name)
    return dict(evidence_commit=STUDY,evidence_sha256=hashes,package_sha256=JAR),role


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Prior census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scope=qualify_package();scope["study_evidence"],source=qualify_study()
    audit=runpy.run_path(str(ROOT/"tools/literature/temr/study_roles.py"))["screen"]
    require(audit(cache)==source,"Whole-corpus source audit differs")
    paper,=[r for r in papers if r["paper_id"]==PAPER]
    item,=[r for r in tools if r["id"]==TOOL]
    provider,=[r for r in registry if r["id"]==TOOL]
    require(item["papers"]==[PAPER] and item["implementation_status"]==provider["current_coverage"]=="missing","Starting coverage differs")
    use,=[r for r in paper["tools"] if r["tool_id"]==TOOL]
    review,=[r for r in ledger["reviews"] if r["tool_id"]==TOOL and r["pmcid"]==paper["pmcid"]]
    primary=source["papers"][PAPER]["primary"]
    require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==primary["sha256"]==ROLE_PIN and primary["index"]==24,
            "P177 methods passage differs")
    for row in (use,review):
        row.update(implementation_scope_note=NOTE,source_role_qualification=dict(record=SOURCE,source_role=NOTE,article_reported_release=None))
    for row in (provider,item):row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,global_CLI_dispatch_available=True,current_documentation="docs/"+GUIDE,
                source_role_qualification=SOURCE,source_roles_reviewed=1,paper_role_coverage={PAPER:NOTE},
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    freq=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(freq=={1:160,2:6,3:3,4:1,5:1,6:1},"Missing tool frequency changed")
    summary.update(current_effective_registry=REGISTRY,temr_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                             including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Updated catalog or registry census differs")
    for rows,key,path in ((tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])):
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([r for r in rows if r[key]!=TOOL]==[r for r in old if r[key]!=TOOL],"Unrelated catalog row changed")
    def unrelated(records):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!=TOOL]) for p in records]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper data changed")
    scope.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=[PAPER],
                 paper_role_paths={PAPER:[]},new_observations=0,missing_labels_by_paper_count=freq,
                 implementation_scope=DETAIL,required_actions=ACTION,paper_notes={PAPER:NOTE},
                 covered_families=[TOOL],qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("Trans-ethnic Mendelian randomization of biomarkers and disease",census,DETAIL+" "+RESULTS,ACTION,GUIDE,NOTICE,prior.NOTICE)
    methods={PAPER:{"use_summary":use["use_summary"],"primary":dict(primary,paragraph_index=primary["index"])}}
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,methods)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
