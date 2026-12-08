"""Qualify Numbat original single-cell clone inference and native numerical operations."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import reviewer_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "1abba0eb1660ac54e8674ef0604b88efc4f3d02b"
SCIENCE = "c490bbc9a0b07572a139e505572fae68078a55f4"
DIR = "docs/literature/numbat/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/numbat/README.md", "src/main/java/org/jlinalg/cli/NumbatCli.java"
NOTICE = "numbat-notice"
NATIVE = ["numbat "+op for op in ("allele-bulk","allele-hmm","allele-segment","joint-posterior","clone-posterior","clone-composition","compare-calls")]
UPSTREAM = ["numbat original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P117"]
METHODS = {"P117":"Used Numbat to infer copy-number clones from expression and allelic evidence in one adult adrenal donor and mapped the clone assignments to two cell embeddings."}
NOTES = {"P117":"P117 reports Numbat 2.6. Its release history has no matching version, and its notebook loads an already fitted object. All 48 printed class counts and 44 defined fractions reproduced. The atlas independently confirmed the 24 cluster denominators, with 1,193 cells in the general embedding and 511 in the focused subset. The donor's original phased inputs and per-cell clone assignments were unavailable."}
DETAIL = "Numbat infers copy-number changes and clones from single-cell RNA measurements. The original 1.4.2 workflow performs complete fits. Seven native commands cover phased pseudobulk, allele phase and segmentation, joint genotype and clone probabilities, cluster composition and genomic concordance."
OVERVIEW = "The two-iteration genome-wide ATC2 fit reproduced 20 original tables and eight figures for 173 cells and five clones. Across 50 profiles, native genomic concordance matched Numbat and GenomicRanges for 1,804 base counts, 1,130 finite rates and 223 undefined rates. The method publication's five paired myeloma WGS and RNA tracks gave figure-derived pooled precision 0.996 and recall 0.959 at about 0.93 Mb per pixel. The archived notebook stores precision 0.992 and 0.983 for the same displayed expression. Both outputs give recall 0.954."
ACTION = "Supply one specimen's integer counts, diploid expression reference and phased alleles with matching barcodes, chromosome labels and genome build. Inspect fit-status.tsv and the final iteration. An original R baseline fallback warning means the fit used a different expression baseline; check the reported normalization and sensitivity. A no_final_fit outcome can follow loss of all CNVs or clones. Retain that outcome and investigate the original threshold warnings. A joint probability sum can exceed one by a few parts in a trillion from floating-point accumulation. Inspect the recorded tolerance and preserve the underlying values. Retain in-memory priors or full-precision source objects when comparing exact posteriors. Reloading a very small prior from the original TSV changed amplification log evidence by 3.223 in 173 cells at segment 10a while classifications stayed the same. Keep empty-cluster fractions undefined and include Other cells in known denominators. Compare one specimen per interval table using inclusive coordinates and an appropriate gap mask. Whole-genome overlap and targeted marker agreement answer different questions. SKIP3 identifies unavailable inputs or runtime. FAIL2 identifies invalid data or an analysis failure."
NEXT = ("**Next executable priority is sccomp (P228).** The authors compared single-nucleus cell composition across three control and three Smith–Magenis syndrome cortical organoid lines. The GPL-3 Bioconductor package is publicly available, and GEO provides the original study's human count matrices. Keep donor-level replication when testing changes in proportions. SPRINTER has public processed data but grants a personal academic noncommercial license. "
        "[P228](https://doi.org/10.1016/j.ajhg.2025.07.020) · [sccomp package](https://bioconductor.org/packages/sccomp/) · [Human single-nucleus data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE295166) · [SPRINTER license](https://github.com/zaccaria-lab/SPRINTER/blob/main/LICENSE)")

def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]); require(intro.count(was)==1,"Unrecognized previous handover census")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("reviewer/REGISTRY.json","numbat/REGISTRY.json")
    headline=["**369 tool families**","127 native Java families","242 upstream integrations","196 missing labels","3,010 cataloged paper–tool observations","[Effective registry](numbat/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Handover census and effective registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is Numbat")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 197 ")]
    eta=old_eta
    for a,b in [("remaining 197 named tools","remaining 196 named tools"),("fixed list of 197 in about 3.0","fixed list of 196 in about 3.0"),
                ("Of the 197 outstanding labels on December 8, 184","Of the 196 outstanding labels on December 8, 183"),
                ("1.9–6.6 weeks","1.9–6.5 weeks")]:
        require(eta.count(a)==1,"Unexpected dated ETA marker: "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](numbat/README.md) · [Original fitting](numbat/ORIGINAL.md)",OVERVIEW+" "+NOTES["P117"]+" [Study](numbat/PAPERS.md) · [Matched DNA comparisons](numbat/REVIEW.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","BUILD-NUMERICAL.json","BUILD-WARNINGS.json","REVIEW-FINAL.json","REVIEW-RELEASE.json","SOURCE-ROLES.json",
              "NATIVE-COMPARISON.json","NATIVE-RETENTION.json","NATIVE-FULL-ITERATION.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","STUDY-PACKAGE.json",
              "STUDY-FIGURE.json","STUDY-ATLAS.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json",
              "REVIEW-REFERENCES.json","REVIEW-RETENTION.json","REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json"}
    require(required.issubset(names),"Missing scientific evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Current scientific record differs from freeze: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];jar=build["jar_sha256"];code=build["implementation_commit"]
    initial=reports["BUILD-NUMERICAL.json"]["jar_sha256"]
    middle_record=reports["BUILD-WARNINGS.json"];middle=middle_record["jar_sha256"]
    require(middle_record["previous_jar_sha256"]==initial and middle_record["native_class_and_worker_equivalence"]=="PASS" and middle_record["changed_wrapper_classes"] and len({initial,middle,jar})==3,"Warning-aware package linkage differs")
    require(build["previous_jar_sha256"]==middle and build["native_class_equivalence"]=="PASS" and not build["changed_wrapper_classes"] and build["changed_resources"]==["org/jlinalg/numbat/run.R"] and len(build["identical_input_setup_and_run_numbat_call_sha256"])==64,"Final post-fit R guard linkage differs")
    for receipt,wanted in (("REVIEW-FINAL.json",middle),("REVIEW-RELEASE.json",jar)):
        confirmed=reports[receipt]
        require(confirmed["status"]=="PASS" and confirmed["jar_sha256"]==wanted and confirmed["original_comparison_jar_sha256"]==initial and confirmed["identical_scientific_tables"]==100 and confirmed["profiles"]==50,"Direct scientific replay differs")
    require(build["status"]=="PASS" and build["tests_passed"]>=15 and build["jar_bytes"]>0,"Packaged build missing")
    for stem,wanted in build["source_sha256"].items():
        f="src/main/java/org/jlinalg/cli/"+stem+".java"
        require(sha(raw_git(code,f))==wanted and (ROOT/f).read_bytes().replace(b"\r\n",b"\n")==raw_git(code,f).replace(b"\r\n",b"\n"),"Changed implemented source: "+f)
    final_original=reports["ORIGINAL-PUBLICATION.json"]
    require(final_original["status"]=="PASS" and final_original["primary_scientific_jar_sha256"]==initial and final_original["publication_jar_sha256"] in {jar,middle} and len(final_original["profiles"])>=2 and reports["ORIGINAL-FINAL-DIAGNOSTICS.json"]["jar_sha256"] in {jar,middle} and reports["ORIGINAL-FINAL-DIAGNOSTICS.json"]["status"]=="PASS","Final original runtime or warning coverage differs")
    production=reports["ORIGINAL-NUMERICAL-RELEASE.json"]
    require(production["status"]=="PASS" and production["warning_release_jar_sha256"]==middle and production["publication_jar_sha256"]==jar and production["unchanged_java_classes"]==24 and len(production["profiles"])==3 and reports["ORIGINAL-QUALIFIED-DIAGNOSTICS.json"]["jar_sha256"]==jar,"Final upstream posterior postcheck differs")
    native_replay=reports["NATIVE-FINAL-BUILD.json"]
    require(native_replay["status"]=="PASS" and native_replay["final_jar_sha256"] in {jar,middle} and native_replay["earlier_jar_sha256"]==initial and native_replay["byte_identical_tsv_count"]==12,"Final computational replay differs")
    roles=reports["SOURCE-ROLES.json"];role=roles["source_roles"]["P117"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and set(roles["source_roles"])=={"P117"} and
            [p["index"] for p in role["passages"]]==[66] and role["method_references"]==["CR68"],"Corpus audit differs")
    q=reports["REVIEW-COMPARISON.json"];p=reports["REVIEW-PUBLISHED.json"];c=reports["REVIEW-RETENTION.json"]
    require(q["status"]==p["status"]==c["status"]=="PASS" and q["jar_sha256"]==initial and
            q["profiles"]==50 and q["comparisons"]==dict(integers=1804,finite_rates=1130,nonfinite_rates=223) and q["max_abs_rate_difference"]<1e-14 and
            p["samples"]==5 and p["genome_tracks"]==25 and p["molecular_marker_observations_per_method"]==45 and
            q["NCI_N87"]["loss_is_most_frequent_state_bins"]==535 and q["NCI_N87"]["loss_fraction_above_half_bins"]==530 and
            c["all_members_fully_reread"] and c["scientific_files"]>140 and len(reports["REVIEW-REFERENCES.json"]["references"])==3 and
            all(row["complete_readback"] for row in reports["REVIEW-REFERENCES.json"]["references"]),"Method-study comparison or custody differs")
    for label,wanted in (("STUDY-FINAL-PACKAGE.json",middle),("STUDY-RELEASE-PACKAGE.json",jar)):
        sr=reports[label]
        require(sr["status"]=="PASS" and sr["previous_jar_sha256"]==initial and sr["final_jar_sha256"]==wanted and sr["byte_identical_tables"]>0,"Study release replay differs")
    n=reports["NATIVE-COMPARISON.json"];s=reports["STUDY-PACKAGE.json"]["comparisons"]["certified"]
    require(n["passed"] and n["jar_sha256"]==initial and n["reference_version"]=="1.4.2" and len(n["checks"])>=10 and
            (s["cluster_rows"],s["original_class_counts_matched"],s["finite_original_r_fraction_comparisons"])==(24,48,44) and
            reports["STUDY-FIGURE.json"]["all_24_cluster_sizes_verified"] and reports["STUDY-PRIVATE-RETENTION.json"]["all_private_members_read_back"] and
            reports["NATIVE-RETENTION.json"]["full_member_readback"],"Native study or original compute coverage differs")
    full=reports["NATIVE-FULL-ITERATION.json"]
    require(full["status"]=="PASS_WITH_SOURCE_SERIALIZATION_DISCREPANCY" and full["jar_sha256"]==initial and full["joint_rows"]==3806 and full["affected_log_evidence_rows"]==173,"Full original iteration or precision warning differs")
    for f in ["STUDY-PACKAGE.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json"]:
        require(reports[f]["jar_sha256"] in {jar,middle,initial} and reports[f]["status"].startswith("PASS"),"Package science differs: "+f)
    original=reports["ORIGINAL-COMPARISON.json"];full=next(r for r in original["profiles"] if r["profile"]=="full")
    require(original["final_full_jar_sha256"]==jar and len(original["profiles"])==3 and full["packaged_jar_sha256"]==jar and
            (full["cells"],full["clone_groups"],full["cell_segment_posteriors"],full["tables"],full["plots"])==(173,5,3979,20,8) and original["prior_full_replay"]["upstream_completed"] and
            reports["ORIGINAL-RETENTION.json"]["publication_jar_sha256"]==jar and reports["ORIGINAL-RETENTION.json"]["fully_reread_members"]==143,"Original full-genome fit or custody differs")
    for f in ["ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json"]:
        require(reports[f]["status"].startswith("PASS"),"Missing custody qualification: "+f)
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/numbat/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"Numbat corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="numbat"]
    provider,=[x for x in registry if x["id"]=="numbat"]
    require(item["papers"]==["P117"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc=source["passages"][0]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="numbat"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="numbat" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P117 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],reported_version="2.6",comparison_version="1.4.2")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==183,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,numbat_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="numbat"]==[x for x in rows if x[key]!="numbat"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="numbat"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("Numbat single-cell copy-number and clone inference",census,DETAIL+" "+OVERVIEW+" "+NOTES["P117"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"Numbat",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
