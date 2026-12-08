"""Publish and verify hapROH 0.70 coverage in the fixed 250-paper methods catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import readv2_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "3f3ed7af808a4715a42b568d8e969da2a82b7c83"
SCIENCE = "fa9bc2ab92f62500acc8116283af53586f8b1830"
DIR = "docs/literature/haproh/"
GUIDE = "literature/haproh/README.md"
SCOPE, REGISTRY, SOURCE = [DIR+f for f in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
ENTRY = "src/main/java/org/jlinalg/cli/HaprohCli.java"
NOTICE = "haproh-notice"
NATIVE = ["haproh infer","haproh segments","haproh summarize","haproh population-size"]
UPSTREAM = ["haproh original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
METHODS = {
    "P025": "Detected runs of homozygosity in low- and high-coverage early modern human genomes at 1240k sites, compared length classes and estimated recent effective population size from the Ranis ROH spectrum.",
    "P071": "Called ROH in 171 ancient individuals at 29,000 or more covered SNPs, classified calls by four length ranges, plotted observed and expected ROH and designated results above 400,000 covered SNPs as high confidence."
}
NOTES = {
    "P025": "Supplementary Fig. 7.6 reports observed and expected lengths. Supplementary Table 8.2 gives diploid Ne of 299.7 (241.9–374.0) at 4–20 cM. Table 8.1 reports pairwise IBD. The alternate Edmond genotypes recovered one of eight digitized observed classes within the 2 cM figure-reading tolerance; the largest difference was 26.55 cM.",
    "P071": "Supplementary Table 14 reports individual coverage, ROH statistics and four observed length classes, with the 400,000-SNP confidence threshold. Across five prespecified genomes, the greater-than-50-SNPs/cM setting reproduced all 45 published counts, maxima and cumulative lengths at the table’s precision."
}
DETAIL = ("Native Java infers autosomal ROH, calls intervals from posterior probabilities, summarizes segment counts and lengths, plots observed and expected ROH, "
          "and fits diploid effective population size. The adapter runs the unchanged hapROH 0.70 Python/C implementation.")
OVERVIEW = ("The southern Levant vignette includes nine individuals. Applying the authors’ density threshold of 50 SNPs/cM recovered 38 segments totaling 748.01 cM, with five people having zero calls. "
            "Excluding the individual with 50 cM or more of ROH longer than 20 cM reproduced the published eight-person diploid Ne estimate of 5,284 (95% interval 2,856–11,543).")
ACTION = ("Use autosomal genotypes, matched reference haplotypes, a genetic map in Morgans and GRCh37 physical coordinates. Include each successfully analyzed zero-call individual when summarizing or fitting Ne. "
          "Restore missing inputs or configure the hapROH 0.70 Python runtime for SKIP3. For FAIL2, check WARNINGS.md, allele orientation, file ordering and map units before retrying in a fresh directory. "
          "HapCon's male X-chromosome contamination model remains a separate pending tool.")
NEXT = ("**Next executable priority is leeHom (P025 and P071).** Both studies merged paired human reads before alignment. The source program supplies a 50,000-read Altai Neanderthal benchmark and reference reconstruction for checking adapters, overlaps and quality scores. "
        "[P025](https://doi.org/10.1038/s41586-024-08420-x) · [P071](https://doi.org/10.1038/s41586-025-09799-x) · [leeHom source and human benchmark](https://github.com/grenaud/leeHom) · [Method](https://doi.org/10.1093/nar/gku699)")
FOLLOW = ("**ANGSD is the next two-paper human genetics candidate.** P002 and P071 estimated nuclear contamination on the male X chromosome. The source, allele-frequency resources and original analysis need separate validation. "
          "[ANGSD](https://github.com/ANGSD/angsd) · [Contamination method](https://doi.org/10.1093/bioinformatics/btz660)")

def totals():
    old = prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)

def handover(previous):
    title, intro, *sections = previous.decode().split("\n\n")
    for left,right in [("**383 tool families**","**384 tool families**"),("135 native Java","136 native Java"),
                       ("191 missing labels","190 missing labels"),("readv2/REGISTRY.json","haproh/REGISTRY.json")]:
        require(intro.count(left)==1,"Prior coverage sentence differs: "+left)
        intro=intro.replace(left,right)
    current, = [s for s in sections if s.startswith("**Next executable priority is hapROH")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 191")]
    # 190/(132/2) = 2.88 weeks; 190/103 = 1.84; 190/30 = 6.33; 190/((258-205)/2) = 7.17.
    eta = old_eta.replace("191","190").replace("1.9–6.4","1.8–6.3").replace("10 occur in two papers","nine occur in two papers")
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Historical ETA links changed")
    queue=[s for s in sections if s.startswith(("**Also queued for human GWAS","**Other candidates.","**Higher-use vendor"))]
    other=[s for s in sections if s not in [current,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](haproh/README.md)",OVERVIEW+" [Independent method comparison](haproh/METHOD.md)",
                       " ".join(NOTES.values())+" [Paper comparisons](haproh/PAPERS.md)",ACTION,NEXT,FOLLOW,*queue,eta,*other]).encode()

def source_audit(cache):
    scan=runpy.run_path(str(ROOT/"tools/literature/haproh/study_roles.py"))["audit"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()) and scan["status"]=="PASS"
            and scan["screened"]==250 and scan["direct"]==list(METHODS) and scan["method_citation_only"]==["P078"],
            "Full primary-source audit or citation-only P078 differs")
    return scan

def qualify():
    paths=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(path[len(DIR):] for path in paths if path.endswith((".json",".md",".tsv")) and "CLEANUP" not in path)
    needed={"README.md","METHOD.md","METHOD-COMPARISON.json","METHOD-RETENTION.json","METHOD-REFERENCES.json","PACKAGE.json",
            "ORIGINAL-COMPARISON.json","ORIGINAL-SOURCE.json","ORIGINAL-RETENTION.json","PAPERS.md","SOURCE-ROLES.json",
            "NATIVE-RESULTS.json","STUDY-P025-TARGETS.json","STUDY-P071-TARGETS.json","STUDY-REFERENCES.json"}
    require(needed.issubset(names),"Missing frozen results "+str(needed.difference(names)))
    hashes,reports={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        require(raw.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Frozen evidence differs: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):reports[name]=json.loads(raw)
    model=reports["METHOD-COMPARISON.json"]
    jar=model["runner_sha256"]
    require(model["status"]=="PASS" and {k:v["n_markers"] for k,v in model["chromosomes"].items()}==
            {"standard":19815,"low-memory":19815,"full-reference":19815,"no-reported-tract":9859} and
            all(len(v["profiles"])==3 and all(p["max_abs_difference"]==0 for p in v["profiles"].values()) for v in model["chromosomes"].values()),
            "Original and native chromosome intervals differ")
    require(model["cohorts"]["source-wrapper"]["retained_segments"]==38 and
            model["cohorts"]["source-wrapper"]["zero_after_filter"]==5 and model["deposited_summary_max_abs_difference"]<1e-12
            and model["cohorts"]["source-core"]["retained_segments"]==34 and model["cohorts"]["high-density"]["retained_segments"]==5,
            "The published cohort, density contrast, or zero-call subjects differ")
    require(all(v["n_individuals"]==8 and v["grid_points"]==1000 and v["source_and_native_grid_optima_and_limits_match"]
                and v["max_abs_loglikelihood_difference"]<1e-10 for v in model["population_ranges"].values()) and
            set(model["population_ranges"])=={"8","12","16","20"} and abs(model["population_ranges"]["20"]["point"]-5284.379856)<1e-6,
            "The population-size vignette differs")
    plot=model["plotted_expectations"]
    require(plot["rows"]==32 and plot["scenarios"]==8 and plot["pdf_pages"]==1 and plot["max_abs_difference_cM"]<1e-10
            and min(plot["pixels_by_source_class_color"].values())>500,"Scientific plot validation differs")
    require(reports["METHOD-REFERENCES.json"]["complete_generation_readback"] and reports["METHOD-RETENTION.json"]["all_members_fully_read"]
            and reports["ORIGINAL-RETENTION.json"]["full_readback"],"Measured outputs or recoverable references are missing")
    require(reports["ORIGINAL-SOURCE.json"]["sdist_sha256"]=="731b187de1e1c302d1fb606d9ce8f7cac495d9bfcd6a515fd34f175665622673" and
            reports["ORIGINAL-COMPARISON.json"]["status"]=="PASS" and set(reports["ORIGINAL-COMPARISON.json"]["cases"])==
            {"seeded","seeded-lowmem","unseeded","vignette","two-autosomes"},"Original hapROH release or five measured cases differ")
    require(reports["STUDY-P071-TARGETS.json"]["selected_individuals"]==171 and reports["STUDY-P025-TARGETS.json"]["selected_individuals"]==2,
            "Deposited primary study target cohorts differ")
    primary=reports["STUDY-PRIMARY.json"]
    control=[v["comparison"]["50"] for v in primary["P071_control_replays"]]
    alternate=[v["comparison"]["50"] for v in primary["P025_Edmond_replays"]]
    require(primary["P071_S14"]["all"]["individuals"]==171 and len(control)==5 and
            all(v["equal_counts"]==4 and v["max_abs_sum_cm"]==v["abs_max_roh_cm"]==0 for v in control),
            "P071 original-genome reproduction differs")
    require(len(alternate)==2 and sum(v["within_2cm"] for v in alternate)==1 and
            abs(max(v["max_abs_bin_cm"] for v in alternate)-26.550397)<1e-5,"P025 alternate genotype provenance differs")
    # Also confirm the full package and empirical study comparisons before publication.
    build=reports["PACKAGE.json"]
    native=reports["NATIVE-RESULTS.json"]["comparisons"]
    require(build["status"]=="PASS" and build["final_jar_sha256"]==jar
            and build["all_final_archive_members_compared_individually"] and build["changed_member"]==["org/jlinalg/plot/HaprohPlot.class"]
            and build["focused_local_tests"]["org.jlinalg.cli.HaprohSegmentsTest"]==6 and not build["github_actions_used"],
            "Qualified package and plotting-only change differ")
    earlier=build["scientific_comparison_jar_sha256"]
    require(all(x["jar_sha256"]==earlier for x in native.values()) and reports["ORIGINAL-COMPARISON.json"]["final_jar_sha256"]==earlier
            and reports["ORIGINAL-FINAL-SMOKE.json"]["final_package_sha256"]==jar and reports["ORIGINAL-FINAL-SMOKE.json"]["measured_markers"]==19815
            and reports["METHOD-RETENTION.json"]["initial_jar_sha256"]==earlier and reports["METHOD-RETENTION.json"]["final_jar_sha256"]==jar,
            "Original, native or measured release hashes differ")
    require(native["bench-vignette"]["reference_samples"]==2504
            and set(native["study-emissions"]["results"])=={"diploid","readcounts"}
            and all(native[p]["markers"]==native[p]["identical_saved_values"]>0 for p in ("study-P025","study-P071"))
            and reports["NATIVE-RETENTION.json"]["full_readback"],"Native HMM empirical qualification differs")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=source_audit(cache)
    record=qualify()
    item,=[x for x in tools if x["id"]=="haproh"]
    provider,=[x for x in registry if x["id"]=="haproh"]
    require(item["papers"]==list(METHODS) and item["implementation_status"]==provider["current_coverage"]=="missing","Prior coverage differs")
    source_proof=json.loads(raw_git(BASE,"docs/literature/readv2/ADDITIONAL-ROLES.json"))["families"]["haproh"]["papers"]
    for pid,role in METHODS.items():
        paper,=[p for p in papers if p["paper_id"]==pid]
        event,=[r for r in paper["tools"] if r["tool_id"]=="haproh"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="haproh" and r["pmcid"]==paper["pmcid"]]
        source=source_proof[pid]
        require(event["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"] and
                source["doi"]==paper["doi"] and source["pmcid"]==paper["pmcid"],"Historical source locator differs for "+pid)
        for row in [event,review]:
            row.update(use_summary=role,implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                        initial_record="docs/literature/readv2/ADDITIONAL-ROLES.json",qualified_releases=["0.70"])
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    frequencies=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(frequencies=={1:174,2:9,3:3,4:1,5:1,6:2},"Missing label frequency distribution differs")
    summary.update(current_effective_registry=REGISTRY,haproh_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path])
        old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="haproh"]==[x for x in rows if x[key]!="haproh"],"Unrelated row changed in "+path)
    def unrelated(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="haproh"]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=list(METHODS),
                 new_observations=0,missing_labels_by_paper_count=frequencies,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 covered_families=["haproh"],qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(o) for p,o in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    study=" ".join(pid+" "+note for pid,note in NOTES.items())
    notice=("hapROH intervals, length classes and population size",census,DETAIL+" "+OVERVIEW+" "+study,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
