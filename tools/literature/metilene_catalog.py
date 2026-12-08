"""Publish the source-reviewed P174 metilene family and regenerate its catalog views."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import methyldackel_catalog as prior
import bwameth_catalog as added
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "e7e07c58c065cce3b29a9553e46f9115483ae8df"
SCIENCE = "0458279421b0669a40be9b6203598c4c8db21ad7"
DIR = "docs/literature/metilene/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/metilene/README.md", "src/main/java/org/jlinalg/cli/MetileneCli.java"
NOTICE = "metilene-notice"
NATIVE = ["metilene "+verb for verb in ("prepare","filter","region-stats","cpg-stats")]
UPSTREAM = ["metilene original-"+verb for verb in ("discover","regions","cpg")]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P174"]
METHODS = {"P174":"Called differentially methylated regions in blood from KDM2A variant carriers and controls, then applied stricter adjusted P and methylation-difference cutoffs to define the signature."}
NOTES = {"P174":"The article reports 817 discovery regions and releases 598 signature regions with group means and adjusted P values. The study does not specify a metilene version or release the original sample-by-CpG matrix."}
DETAIL = ("metilene tests for differential methylation in two groups. Native Java prepares matrices from sorted bedGraphs, "
          "tests predefined regions and individual CpGs, and filters signed region calls. The original adapter runs the 0.2-8 binary for discovery, predefined regions and individual CpGs.")
OVERVIEW = ("P174 retained 598 regions, 585 with higher methylation in cases and 13 with lower methylation. "
            "In B cells and monocytes from three matched healthy donors, 269 of 1,934 chromosome 21 candidates met the signature cutoffs at depth ≥5, compared with one at depth ≥31. "
            "The original Perl post-filter on separate measured colorectal tumor and normal samples retained 22 of 314 discovered regions, 25 of 613 predefined regions, and zero of 11,150 individual CpGs under its default ten-CpG minimum.")
ACTION = ("Use sorted nonoverlapping bedGraphs and declare fraction, percent or count units. Matrix positions use union segment ends. Divide the Table S8 percentage-point differences and group means by 100. "
          "P174 discovery uses q < 0.05 and absolute difference ≥ 0.10. Signature selection uses q < 0.01 and absolute difference > 0.10. Both require at least ten CpGs and positive length. Supply integer BED coordinates. The historical parser can misread scientific notation. "
          "Pin the original executable by checksum. Two 0.2-8 builds gave 314 versus 185 discovery regions on the same human panel. Native tests require complete fractions or explicit --missing drop-site. Inspect the number of excluded sites. "
          "Check coverage before comparing adjusted P values. On a 598-target blood panel the original emitted a row for an empty interval. Java used 597 covered intervals for multiplicity correction, so q values differ despite matching raw statistics. At higher depth the original emitted zero rows while Java found 15 covered intervals. Inspect WARNINGS.md for missing or malformed inputs and empty results. SKIP3 identifies an unavailable prerequisite. FAIL2 identifies an invalid or unsuccessful analysis.")
PRIOR_NOTICE = prior.CURRENT_NOTICE
CURRENT_NOTICE = ("Of the seven newly identified tools, seaborn, BayesDel, VEST4, MethylDackel and metilene now have validated operations in the toolbox. "
                  "The remaining two are Image Studio/Lite (six papers) and MutPred2 (one).")
NEXT = ("**Next executable priority is DELLY (P042).** The breast cancer study called somatic structural variants and filtered the calls on tumor and normal read support, mapping quality and a panel of normals. "
        "The original BSD-licensed caller and independent public matched tumor/normal benchmarks support direct validation. "
        "Bionano Solve and Bionano Access each occur in P082 and P225. The historical runtimes and applicable terms still need verification. "
        "Image Studio/Lite occurs in six papers and its current edition requires registration. "
        "[P042](https://doi.org/10.1038/s41586-025-09812-3) · [DELLY](https://github.com/dellytools/delly) · "
        "[Human tumor/normal validation data](https://pmc.ncbi.nlm.nih.gov/articles/PMC12636593/) · [Bionano public data](https://bionano.com/public-datasets/)")

def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    before,after=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")]:
        old=template.format(before[key]);require(intro.count(old)==1,"Unexpected previous handover count")
        intro=intro.replace(old,template.format(after[key]))
    intro=intro.replace("methyldackel/REGISTRY.json","metilene/REGISTRY.json")
    headline=[f"**{after['scoped_families']} tool families**",f"{after['native']} native Java families",
              f"{after['upstream']} upstream integrations",f"{after['missing_labels']} missing labels","[Effective registry](metilene/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is metilene")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 204 ")]
    eta=old_eta
    for old,new in [("remaining 204 named tools","remaining 203 named tools"),("fixed list of 204 in about 3.1","fixed list of 203 in about 3.1"),
                    ("Of the 204 outstanding labels on December 8, 191","Of the 203 outstanding labels on December 8, 190")]:
        require(eta.count(old)==1,"Unexpected dated ETA marker: "+old);eta=eta.replace(old,new)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s.replace(PRIOR_NOTICE,CURRENT_NOTICE) for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](metilene/README.md)",OVERVIEW+" "+NOTES["P174"]+" [Study validation](metilene/PAPERS.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","BUILD.json","NATIVE.md","NATIVE-STATS.md","PAPERS.md","SOURCE-ROLES.json","NATIVE-COMPARISON.json",
              "NATIVE-RETENTION.json","NATIVE-SOURCES.json","NATIVE-SCALES.json","NATIVE-FINAL.json","NATIVE-STATS.json","ORIGINAL-COMPARISON.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json",
              "ORIGINAL-RETENTION.json","STUDY-P174.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json"}
    require(required.issubset(names),"Missing scientific evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        local=(ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Scientific evidence differs from frozen commit: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"): reports[name]=json.loads(raw)
    build=reports["BUILD.json"];jar=build["jar_sha256"]
    require(build["tests_passed"]==len(build["tests"]) and build["tests_passed"]==17 and len(build["packaged_class_sha256"])==18,"Missing tested operations")
    replay=reports["NATIVE-FINAL.json"]
    initial=replay["initial_jar_sha256"]
    require(replay["jar_sha256"]==jar and initial!=jar and len(replay["identical_native_class_entries"])==5 and replay["dispatcher_byte_identical_after_restoring_original_help_text"]
            and replay["table_byte_identity_count"]==28 and all(replay["full_original_script_and_R_replays"].values()),"Missing final native artifact replay")
    for name,r in reports.items():
        expected=initial if name in {"NATIVE-COMPARISON.json","NATIVE-SCALES.json","NATIVE-RETENTION.json","STUDY-ADAPTER-GUARD.json"} else jar
        if r.get("jar_sha256") is not None: require(r["jar_sha256"]==expected,"Packaged artifact mismatch: "+name)
    roles=reports["SOURCE-ROLES.json"];article=roles["source_roles"]["P174"]
    require(roles["articles"]==250 and list(roles["source_roles"])==PAPERS and [p["index"] for p in article["passages"]]==[19]
            and article["method_references"]==["bib30"],"Paper source role differs")
    prep=reports["NATIVE-COMPARISON.json"]["prepare"];calls=reports["NATIVE-COMPARISON.json"]["filter"]
    require(prep["sparse_human"]["sites_or_union_intervals"]==8000 and prep["complete_human"]["sites_or_union_intervals"]==1500
            and prep["interval_boundaries"]["sites_or_union_intervals"]>0,"Preparation comparisons differ")
    require([(calls[k+"-default"]["compared"],calls[k+"-default"]["retained"]) for k in ("discover","regions","cpg")]==[(314,22),(613,25),(11150,0)]
            and len(calls)==6 and all(x["original_wrapper_exit"]==0 for x in calls.values()),"Original filter profiles differ")
    scales=reports["NATIVE-SCALES.json"]
    require(scales["observed_sites"]==2000 and set(scales["profiles"])=={"counts","percent"}
            and all(x["finite_rates"]==10565 and x["matching_NA"]==1435 and x["maximum_absolute_difference"]<8e-15 for x in scales["profiles"].values())
            and scales["diagnostics"]["native_ambiguous_contig"]==2 and scales["diagnostics"]["absent_track"]==3, "Count, percentage or source identifier checks differ")
    require(calls["regions-default"]["source_calls_sha256"]=="2199c3cc0215be3bebeb347b73047725eb8477d654750caa939f0805798d8801","Regional comparison used the preliminary invalid BED")
    require(reports["NATIVE-RETENTION.json"]["complete_private_readback"] and reports["NATIVE-RETENTION.json"]["scientific_files_verified"]==32,"Native scientific retention incomplete")
    reported=reports["STUDY-P174.json"]
    require((reported["initial_significant_regions_reported"],reported["selected_region_rows"],reported["unreleased_difference"],reported["higher"],reported["lower"])==(817,598,219,585,13)
            and reported["all_initial_rule_pass"]==reported["all_strict_rule_pass"]==598 and reported["printed_MWU_zeros"]==2,"P174 public selection differs")
    healthy=reports["STUDY-ATLAS.json"]["profiles"]
    require((healthy["chr21-depth5"]["rows"],healthy["chr21-depth5"]["passes_signature"],healthy["chr21-depth31"]["passes_signature"])==(1934,269,1)
            and sum(x["rows"] for x in healthy.values())==2350,"Independent healthy blood scope differs")
    pairing=reports["STUDY-PAIRING.json"]
    require(pairing["healthy_individuals"]==3 and pairing["matched_specimens_per_individual"]==2 and pairing["mixed_strict_counts"]==[0,2,4],
            "Independent cohort pairing differs")
    refs=reports["STUDY-REFERENCES.json"]["public_reusable_references"]
    require(len(refs)==6 and all(x["complete_generation_readback"] for x in refs),"Scientific reference restoration incomplete")
    stats=reports["NATIVE-STATS.json"]
    require(stats["status"]=="verified" and all(r["jar_sha256"]==jar for r in stats["profiles"].values())
            and stats["preliminary_artifact_all_science_tables_unchanged"] and stats["members_reread"]==119,"Fixed-region or CpG statistics incomplete")
    c=stats["independent_coverage_checks"];low=c["depth5-independent.json"];high=c["depth31-independent.json"]
    require((low["bed_intervals"],low["covered_intervals"],low["original"]["reported"],low["native"]["reported"])==(598,597,598,597)
            and (high["covered_intervals"],high["original"]["reported"],high["native"]["reported"])==(15,0,4),"Original region eligibility divergence lost")
    original=reports["ORIGINAL-COMPARISON.json"];direct=reports["ORIGINAL-DIRECT.json"];runtime=reports["ORIGINAL-RUNTIME.json"]
    require(runtime["qualified_release"]=="0.2-8" and original["status"]=="PASS" and len(original["source_profiles"])==12
            and all(p["all_ten_columns_and_multiplicities_match"] for p in original["source_profiles"].values()),"Original engine comparisons incomplete")
    require(direct["source_profiles"]["discover-default"]["rows"]==314 and direct["independent_bioconda_comparison"]["discover-default"]["bioconda_rows"]==185
            and not direct["independent_bioconda_comparison"]["discover-default"]["exact_row_multiset"],"Cross-build discrepancy lost")
    require(reports["ORIGINAL-INPUT-CONTROLS.json"]["status"]=="INVALID_INPUT_RETAINED" and reports["ORIGINAL-GALAXY.json"]["matrix_loci"]==10698,
            "Source-coordinate or independent cross-version control missing")
    original_refs=reports["ORIGINAL-REFERENCES.json"]["open_source_references"];original_files=reports["ORIGINAL-RETENTION.json"]
    require(len(original_refs)==3 and all(r["full_generation_verified"] for r in original_refs) and original_files["release_jar_sha256"]==jar
            and original_files["all_members_verified"]==37,"Original releases and measured products incomplete")
    guard=reports["STUDY-ADAPTER-GUARD.json"]
    require(guard["status"]=="HISTORICAL_GUARDED_FAILURE" and all(v["exit"]==2 and v["absent_contig_intervals"]==241 for v in guard["profiles"].values()),"Historical sparse BED failure missing")
    study=reports["STUDY-PACKAGE.json"]["profiles"];retained=reports["STUDY-PRIVATE-RETENTION.json"]
    require(len(study)==10 and all(study[k]["all_eight_output_fields_equal"] and study[k]["selected_rows"]==598 for k in ("S8-p174","S8-p174-discovery"))
            and all(v["original_unmodified_row_identity"] for k,v in study.items() if k not in ("S8-p174","S8-p174-discovery"))
            and study["S8-depth31-S8-as-bed"]["no_result_warning_verified"] and study["S8-depth31-S8-as-bed"]["absent_contig_warning_verified"],
            "Final S8 or healthy donor study profiles differ")
    require(retained["complete_private_readback"] and retained["scientific_files_verified"]==235 and retained["scientific_bytes_verified"]==78096787,
            "Study scientific retention incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=build["implementation_commit"],
                jar_sha256=jar,jar_bytes=build["jar_bytes"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    old_roles=added.roles.audit(cache)
    require(old_roles==json.loads((ROOT/added.ADDITIONS).read_bytes()),"New P174 tool baseline corpus evidence differs")
    source_audit=runpy.run_path(str(ROOT/'tools/literature/metilene/study_roles.py'))['scan'](cache)
    require(source_audit==json.loads((ROOT/SOURCE).read_bytes()),'metilene corpus re-audit differs')
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="metilene"]
    provider,=[x for x in registry if x["id"]=="metilene"]
    require(item["papers"]==PAPERS and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"]
        source=old_roles["applications"]["metilene"][pid]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="metilene"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="metilene" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"],"Source locator changed: "+pid)
        require(entry["evidence_paragraph_sha256"] in {x["sha256"] for x in source_audit["source_roles"][pid]["passages"]},"Primary article passage absent from source audit: "+pid)
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                    article_evidence=added.ADDITIONS,reported_version=source["version"],
                    role=METHODS[pid],references=source_audit["source_roles"][pid]["method_references"],workflow_version=None,comparison_version="0.2-8")
    for row in (item,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==190,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,metilene_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="metilene"]==[x for x in rows if x[key]!="metilene"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="metilene"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("metilene differential methylation",census,DETAIL+" "+OVERVIEW+" "+NOTES["P174"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"metilene",notice))
    for path in [*META[3:7],*META[8:]]:
        require(after[path].count(PRIOR_NOTICE.encode())==1,"Previous BWA-meth role notice changed")
        after[path]=after[path].replace(PRIOR_NOTICE.encode(),CURRENT_NOTICE.encode())
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
