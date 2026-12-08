"""Publish the source-reviewed P174 MethylDackel family and regenerate its catalog views."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import vest4_catalog as prior
import bwameth_catalog as added
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "07daf39a12b4e9801e8e2c1b8265a1ca1c2df950"
SCIENCE = "f43a27800e713003e047f71fd4964b35ee6186f3"
DIR = "docs/literature/methyldackel/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/methyldackel/README.md", "src/main/java/org/jlinalg/cli/MethylDackelCli.java"
NOTICE = "methyldackel-notice"
NATIVE = ["methyldackel "+verb for verb in ("merge-context","regions","per-read")]
UPSTREAM = ["methyldackel original-"+verb for verb in ("extract","mbias","merge-context","per-read")]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P174"]
METHODS = {"P174":"Extracted single-CpG methylation from deduplicated human blood alignments and ran positional methylation-bias diagnostics. The authors used calls above 30× for regional methylation heatmaps."}
NOTES = {"P174":"The workflow pins MethylDackel 0.5.2, and invokes extract and mbias. The paper releases 598 selected regions and group summaries. Participant-level reads, processed counts and the exact regional averaging formula were unavailable."}
DETAIL = ("MethylDackel measures methylation from bisulfite alignments. The original adapter runs extraction, methylation-bias diagnostics, strand merging and per-read CpG summaries. "
          "Native Java combines strand counts, calculates three regional rate summaries, and audits per-read CpG fractions.")
OVERVIEW = ("P174 used extract and mbias on deduplicated alignments. Applying the native rate calculation to independent healthy white-blood-cell data yielded 4,784 checked region rows across eight profiles. "
            "The 598 selected regions include 585 with higher methylation and 13 with lower methylation in cases.")
ACTION = ("Supply assembly-matched indexed FASTA and coordinate-sorted indexed alignments for extraction. Use single-base counts for strand merging. "
          "The original standalone merger can return zero after emitting a partial file on an unknown contig. Match contig names to the FASTA. The 0.5.2 per-read path can evaluate the base after a low-quality base without retesting its quality. Use strict mode to test each aligned base and compare both modes when it matters. Pass decimal flag masks to the original commands. Version 0.5.2 treats hexadecimal masks such as 0xD00 as zero. A strict depth above 30× uses --min-depth 31. "
          "Read-pooled and site-averaged fractions use different denominators. Missing coverage produces NA. "
          "SKIP3 identifies missing inputs or software. FAIL2 identifies an invalid or unsuccessful run. Follow WARNINGS.md before retrying.")
PRIOR_NOTICE = prior.CURRENT_NOTICE
CURRENT_NOTICE = ("Of the seven newly identified tools, seaborn, BayesDel, VEST4 and MethylDackel now have validated operations in the toolbox. "
                  "Three remain pending: Image Studio/Lite (six papers), metilene and MutPred2 (one each).")
NEXT = ("**Next executable priority is metilene (P174).** The authors used it to detect differentially methylated regions. "
        "The original GPLv2 source and benchmarks are public, and the toolbox can prepare its human methylation inputs. "
        "The published P174 region table supports comparison of aggregate results; an independent public cohort is needed for a new group comparison. "
        "Bionano Solve and Bionano Access each occur in P082 and P225. Their historical runtimes and applicable terms still need verification. Image Studio/Lite occurs in six papers and its current edition requires registration. "
        "[metilene source and terms](https://legacy.bioinf.uni-leipzig.de/Software/metilene/) · [Benchmark inputs](https://legacy.bioinf.uni-leipzig.de/Software/metilene/Downloads/) · "
        "[Bionano public data](https://bionano.com/public-datasets/) · [Image Studio](https://www.licorbio.com/image-studio-lite)")

def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    before,after=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")]:
        old=template.format(before[key]);require(intro.count(old)==1,"Previous handover count differs")
        intro=intro.replace(old,template.format(after[key]))
    title=title.replace("2026-12-07","2026-12-08")
    intro=intro.replace("vest4/REGISTRY.json","methyldackel/REGISTRY.json")
    headline=[f"**{after['scoped_families']} tool families**",f"{after['native']} native Java families",
              f"{after['upstream']} upstream integrations",f"{after['missing_labels']} missing labels","[Effective registry](methyldackel/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry reference differ from inventory")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is MethylDackel")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 205 ")]
    eta=old_eta
    for old,new in [("remaining 205 named tools","remaining 204 named tools"),("fixed list of 205 in about 3.1","fixed list of 204 in about 3.1"),
                    ("258 to 234 to 205, equivalent","258 to 234 to 205 by December 7, equivalent"),
                    ("Of the 205 outstanding labels, 192","Of the 204 outstanding labels on December 8, 191")]:
        require(eta.count(old)==1,"Unexpected ETA marker: "+old)
        eta=eta.replace(old,new)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s.replace(PRIOR_NOTICE,CURRENT_NOTICE) for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](methyldackel/README.md)",OVERVIEW+" "+NOTES["P174"]+" [Study validation](methyldackel/PAPERS.md)",
                          ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","BUILD.json","NATIVE.md","PAPERS.md","SOURCE-ROLES.json","NATIVE-COMPARISON.json","NATIVE-SOURCES.json","NATIVE-INTEGRATED.json",
              "NATIVE-RETENTION.json","PER-READ-COMPARISON.json","PER-READ-RETENTION.json","ORIGINAL-DIRECT.json","ORIGINAL-INDEPENDENT.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-INPUTS.json","ORIGINAL.md","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json",
              "STUDY-P174.json","STUDY-INDEX.json","STUDY-ATLAS-PROFILES.json","STUDY-BIGWIG.json","STUDY-REGIONS.json","STUDY-PACKAGE.json",
              "STUDY-REFERENCES.json","STUDY-RETENTION-PUBLIC.json"}
    require(required.issubset(names),"Missing source evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        local=(ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Evidence differs from frozen science: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"): reports[name]=json.loads(raw)
    build=reports["BUILD.json"];jar=build["jar_sha256"]
    require(build["tests_passed"]==len(build["tests"])==11 and len(build["packaged_entry_sha256"])>=8,"Missing tested operations")
    for name,r in reports.items():
        for k in ("jar_sha256","source_jar_sha256"):
            if k in r: require(r[k]==jar,"Packaged artifact mismatch: "+name)
    roles=reports["SOURCE-ROLES.json"]
    require(roles["articles"]==250 and list(roles["source_roles"])==PAPERS and
            [p["index"] for p in roles["source_roles"]["P174"]["passages"]]==[19,20,44] and
            roles["source_roles"]["P174"]["linked_workflow_version"]=="0.5.2","P174 application or attribution differs")
    native=reports["NATIVE-COMPARISON.json"];merges=native["merge_profiles"];regions=native["regional_profiles"]
    require(len(merges)==8 and sum(v["output_rows"] for v in merges.values())==205980 and
            sum(v["identical_bytes"] for v in merges.values())==6141418 and
            {k for k,v in merges.items() if v["source_order_warning"]}=={"chr1-mixed","chr21-mixed"},"Original strand-merge calls differ")
    require(len(regions)==12 and sum(v["bed_intervals"] for v in regions.values())==156 and
            sum(v["empty_regions"] for v in regions.values())==94 and sum(v["finite_rates"] for v in regions.values())==186 and
            max(v["max_absolute_difference"] for v in regions.values())<1e-15,"Native regional analysis differs")
    require(sum(v["identical_rows"] for v in reports["NATIVE-INTEGRATED.json"]["profiles"].values())==102990,"Integrated extract and native standalone merge differ")
    bad=reports["NATIVE-SOURCES.json"]["unknown_chromosome_control"]
    require(bad["upstream_exit_code"]==0 and bad["partial_rows"]==1 and native["diagnostics"]["unknown_contig"]==2 and
            native["diagnostics"]["no_partial_results"],"Original zero-exit partial-file guard missing")
    per=reports["PER-READ-COMPARISON.json"]["profiles"]
    require(len(per)==7 and all(v[m]["byte_identical"] for v in per.values() for m in ("source","strict")) and
            per["chr21-phred25"]["source_vs_strict_rows_differing"]==176,"Source and corrected per-read profiles differ")
    engine=reports["ORIGINAL-RUNTIME.json"];direct=reports["ORIGINAL-DIRECT.json"];original=reports["ORIGINAL-COMPARISON.json"]
    require(engine["commit"]=="8d1a77e2200807e4f8306fd89f70b2367d5789f1" and engine["all_original_assertions_passed"] and
            direct["htslib"]=="1.11" and direct["version"]=="0.5.2" and len(direct["profiles"])==21,"Original environment or coverage differs")
    require(original["status"]=="PASS" and len(original["profiles"])==21 and original["diagnostics"]["source_exit_zero_on_unknown_contig"]=={"exit":0,"nonheader_output_rows":1} and
            all(original["diagnostics"]["require-flags-"+mask]["prominent_warning"] for mask in ("0xD00","3328")),"Original packaged workflow or warning missing")
    indep=reports["ORIGINAL-INDEPENDENT.json"]
    require(indep["records"]["input_records"]==512 and indep["records"]["eligible_records"]==342 and
            sum(v["methylated"]+v["unmethylated"] for v in indep["counts"].values())==8537,"Independent original count check differs")
    require(all(x["complete_generation_readback"] for x in reports["ORIGINAL-REFERENCES.json"]["reference_objects"]) and
            reports["NATIVE-RETENTION.json"]["full_member_readback"] and reports["PER-READ-RETENTION.json"]["all_members_reread"],"Measured source or retention verification incomplete")
    p174=reports["STUDY-P174.json"];study=reports["STUDY-PACKAGE.json"];index=reports["STUDY-INDEX.json"]
    require((p174["source_rows"],p174["case_higher"],p174["case_lower"],p174["discovery_regions_absent_from_selected_release"])==(598,585,13,219)
            and p174["median_signed_percentage_point_difference"]==16.1722355 and index["regional_unique_CpG_sites"]==15986,"P174 source scope changed")
    require(len(study["profiles"])==8 and study["compared_region_rows"]==4784 and study["integer_count_cells"]==23920 and
            study["matched_missing_rate_cells"]==3471 and study["finite_rate_cells"]==10881,"Healthy white-blood-cell source comparisons differ")
    require(reports["ORIGINAL-RETENTION.json"]["every_member_fully_reread"] and reports["ORIGINAL-RETENTION.json"]["complete_source_and_packaged_outputs_identical"],"Original numerical results not verified")
    study_refs=reports["STUDY-REFERENCES.json"]["public_reusable_references"]
    require(len(study_refs)==4 and all(v["complete_generation_readback"] for v in study_refs),"Independent public study references incomplete")
    retained=reports["STUDY-RETENTION-PUBLIC.json"]
    require(retained["complete_private_readback"] and retained["scientific_files_verified"]==50 and retained["scientific_bytes_verified"]==3035355,
            "Study calculations missing full scientific readback")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=build["implementation_commit"],
                jar_sha256=jar,jar_bytes=build["jar_bytes"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)




def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    old_roles=added.roles.audit(cache)
    require(old_roles==json.loads((ROOT/added.ADDITIONS).read_bytes()),"New P174 tool baseline corpus evidence differs")
    source_audit=runpy.run_path(str(ROOT/'tools/literature/methyldackel/study_roles.py'))['check'](cache)
    require(source_audit==json.loads((ROOT/SOURCE).read_bytes()),'MethylDackel corpus re-audit differs')
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="methyldackel"]
    provider,=[x for x in registry if x["id"]=="methyldackel"]
    require(item["papers"]==PAPERS and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"]
        source=old_roles["applications"]["methyldackel"][pid]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="methyldackel"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="methyldackel" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"],"Source locator changed: "+pid)
        require(entry["evidence_paragraph_sha256"] in {x["sha256"] for x in source_audit["source_roles"][pid]["passages"]},"Primary article passage absent from source audit: "+pid)
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                    article_evidence=added.ADDITIONS,reported_version=source["version"],
                    role=METHODS[pid],references=source_audit["source_roles"][pid]["references"],workflow_version=source_audit["source_roles"][pid]["linked_workflow_version"])
    for row in (item,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==191,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,methyldackel_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="methyldackel"]==[x for x in rows if x[key]!="methyldackel"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="methyldackel"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("MethylDackel counts, bias and regional methylation",census,DETAIL+" "+OVERVIEW+" "+NOTES["P174"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"MethylDackel",notice))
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
