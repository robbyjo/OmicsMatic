"""Qualify popV source workflows and native Cell Ontology and fitted classifier operations."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import sccomp_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "f694838e524b1fb11845ada990001edda36847bd"
SCIENCE = "f3a01a5dc44b16caeb886c2f4a69488d92109f9f"
DIR = "docs/literature/popv/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/popv/README.md", "src/main/java/org/jlinalg/cli/PopvCli.java"
NOTICE = "popv-notice"
NATIVE = ["popv "+op for op in ("consensus","ontology-vote","ontology-parent","evaluate-ontology","predict-svm","predict-forest")]
UPSTREAM = ["popv original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P093"]
METHODS = {"P093":"Mapped query cell types to a labeled reference with eight predictors. Compared majority voting with ontology-aware OnClass aggregation and used agreement across methods to flag uncertain annotations."}
NOTES = {"P093":"The P093 environment specifies popV 0.2.2. Its annotation notebook imports a checkout labeled 0.3.2. The paper’s comparisons include reference-guided cell annotation, ontology-aware and ordinary consensus, and evaluation against manual labels."}
DETAIL = "popV transfers cell-type labels from a reference and reports agreement across predictors. The original command invokes the 0.2.2 workflow, which completed all eight classifiers on a mouse cortex-to-hippocampus comparison. Six native operations cover majority and ontology voting, agreement with manual annotations and scoring exported SVM and random-forest models."
OVERVIEW = "Three Tabula Muris Senis mouse deposits supplied 2,349 held-out cells and 25,839 cell-by-method comparisons. The models were trained with 0.6.0. The unmodified 0.2.2 evaluator checked the labels, including 214 equal names outside the historical graph and 135 unresolved pairs."
ACTION = "Match genes, expression scaling and fitted model features before prediction. For fast plain annotation, specify supported --methods and omit OnClass. Use retrain or inference for ontology-aware OnClass. Inspect methods.tsv for completed methods and query-status.tsv for filtered cells. Preserve original method names and missing predictions. Treat predictor agreement as a vote count. Review low agreement. Where tied ontology ancestors depend on Python set iteration, supply --ancestor-order exported by the original environment with the same hash seed. Match Cell Ontology names and version exactly. Direct parent and child calls both have fine distance zero in 0.2.2. Equal names outside the graph receive an exact label. Unequal unknowns require an explicit decision to keep unresolved rows. SKIP3 identifies missing prerequisites and FAIL2 identifies invalid or failed analysis."
NEXT = "**Next executable priority is SpaGE (P009).** The mouse brain-aging study used 15 principal vectors to predict missing clock genes, then clipped negative predictions. Its TISSUE analysis also used SpaGE as one predictor. The original MIT software and five source benchmark pairings of public mouse spatial and single-cell datasets support direct held-out-gene validation. [P009](https://doi.org/10.1038/s41586-024-08334-8) · [Original code](https://github.com/tabdelaal/SpaGE) · [Benchmark matrices](https://doi.org/10.5281/zenodo.3967291)"

def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels"),("{:,} cataloged paper–tool observations","observations")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("sccomp/REGISTRY.json","popv/REGISTRY.json")
    headline=["**371 tool families**","127 native Java families","244 upstream integrations","194 missing labels","3,011 cataloged paper–tool observations","[Effective registry](popv/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is popV")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 195 ")]
    eta=old_eta
    for a,b in [("remaining 195 named tools","remaining 194 named tools"),("fixed list of 195 in about 3.0","fixed list of 194 in about 2.9"),("Of the 195 outstanding labels on December 8, 182","Of the 194 outstanding labels on December 8, 181"),("7.4 weeks if the net pace","7.3 weeks if the net pace")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](popv/README.md)",OVERVIEW+" "+NOTES["P093"]+" [Study validation](popv/PAPERS.md) · [Mouse software comparison](popv/REVIEW.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-COMPARISON.json","REVIEW-RELEASE.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "NATIVE-COMPARISON.json","NATIVE-REFERENCES.json","NATIVE-RETENTION.json","NATIVE-FOLD-RETENTION.json","NOTEBOOK-CLASSIFIERS.json","STUDY-SOURCES.json","STUDY-REFERENCES.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json",
              "ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-PUBLICATION.json","ORIGINAL-PUBLICATION-DIAGNOSTICS.json","STUDY-PRIVATE-RETENTION.json"}
    require(required.issubset(names),"Missing frozen software or public mouse evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];code=build["implementation_commit"];jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["tests_passed"]>=20 and build["jar_bytes"]>0,"Packaged build missing")
    for stem,wanted in build["source_sha256"].items():
        path="src/main/java/org/jlinalg/cli/"+stem+".java"
        b=raw_git(code,path)
        require(sha(b)==wanted and (ROOT/path).read_bytes().replace(b"\r\n",b"\n")==b.replace(b"\r\n",b"\n"),"Changed source: "+path)
    roles=reports["SOURCE-ROLES.json"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and list(roles["source_roles"])==PAPERS,"Incomplete fixed corpus audit")
    for name in required:
        if name.endswith(".json"):
            expected_status="verified" if name in {"NATIVE-RETENTION.json","NATIVE-FOLD-RETENTION.json"} else "PASS"
            require(reports[name]["status"]==expected_status,"Scientific admission failed: "+name)
    require(reports["NATIVE-RETENTION.json"]["full_member_readback"] and reports["STUDY-PRIVATE-RETENTION.json"]["full_member_sha256_readback"]
            and len(reports["STUDY-REFERENCES.json"]["objects"])==7,"Public reference or private evidence verification incomplete")
    study=reports["STUDY-SOURCES.json"]
    require(study["reproducibility_environment_popv"]=="0.2.2" and study["notebook_gitlink_package_version"]=="0.3.2"
            and study["code_deposit_pyproject_version"]=="0.4.2" and study["three_voting_functions_ast_identical_between_wheel_and_gitlink"]
            and study["subject_level_or_new_human_results_exported"] is False,"Paper software lineage or publication scope differs")
    numeric=reports["NATIVE-COMPARISON.json"];notebook=reports["NOTEBOOK-CLASSIFIERS.json"]
    require(numeric["jar_sha256"]==notebook["jar_sha256"]==jar and numeric["taxon"]==notebook["taxon"]=="Mus musculus"
            and len(numeric["cases"])==24 and set(notebook["cases"])=={"notebook-svm","notebook-rf","reduced-folds-svm"},
            "Native classifier or voting comparison missing")
    estimates=[case for case in numeric["cases"].values() if "score_values" in case]
    require(sum(x["rows"] for x in numeric["cases"].values() if "rows" in x)==11321 and len(estimates)==9
            and sum(x["exact_labels"] for x in estimates)==4266
            and sum(x["score_values"] for x in estimates)==16076
            and all(x["max_probability_error"] <= x["absolute_tolerance"] for x in estimates),
            "Released SVM and forest scores did not pass source qualification")
    replay=reports["ORIGINAL-PUBLICATION.json"]; release_diag=reports["ORIGINAL-PUBLICATION-DIAGNOSTICS.json"]
    require(replay["mouse_profiles_rerun"]==7 and len(replay["all_eight_default_results"])==8
            and replay["original_comparison_jar_sha256"]==reports["ORIGINAL-COMPARISON.json"]["jar_sha256"]
            and replay["all_compared_to_direct_upstream"] and sum(replay["identical_scientific_tables"].values())==28
            and release_diag["jar_sha256"]==jar and len(release_diag["controls"])==9,"Corrected original replay missing")
    original=reports["ORIGINAL-COMPARISON.json"];diagnostics=reports["ORIGINAL-DIAGNOSTICS.json"]
    require(original["jar_sha256"]==diagnostics["jar_sha256"]==reports["REVIEW-COMPARISON.json"]["jar_sha256"]
            and reports["ORIGINAL-PUBLICATION.json"]["jar_sha256"]==jar and original["species"]=="Mus musculus"
            and {"all","classical","seven","fast","ontology","inference","plain-default"}.issubset(original["profiles"])
            and len(original["profiles"]["all"]["completed_methods"])==8 and original["profiles"]["all"]["skipped_methods"]==[]
            and original["profiles"]["plain-default"]["skipped_methods"]==["onclass"]
            and diagnostics["controls"]["fast-onclass"]["prominent_diagnostic"],"Historical modes or warning evidence missing")
    r=reports["REVIEW-COMPARISON.json"];ref=reports["REVIEW-REFERENCES.json"];ret=reports["REVIEW-RETENTION.json"]
    release=reports["REVIEW-RELEASE.json"]
    require(release["jar_sha256"]==jar and release["previous_jar_sha256"]==r["jar_sha256"] and release["identical_scientific_tables"]==4
            and release["profiles"]==r["profiles"],"Final release mouse ontology replay incomplete")
    require(r["status"]=="PASS" and r["version"]=="0.2.2" and r["model_release"]=="0.6.0"
            and r["rows"]==25839 and set(r["organ_metrics"])=={"Spleen","Bone_Marrow","Lung"}
            and r["profiles"]["all"]["all_three_measurements_equal"] and r["profiles"]["strict-unknown"]["actionable_unknown_diagnostic"],
            "Measured mouse ontology comparisons incomplete")
    require(ref["status"]=="PASS" and len(ref["objects"])==15 and all(f["full_readback"] for f in ref["objects"])
            and ret["status"]=="PASS" and ret["all_members_fully_reread"],"Source or scientific readback incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/popv/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"Popv corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="popv"]
    provider,=[x for x in registry if x["id"]=="popv"]
    require(item["papers"]==["P093"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc,=[q for q in source["passages"] if q["index"]==31]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="popv"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="popv" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P093 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],reported_version="0.2.2",comparison_version="0.2.2")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==181,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,popv_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="popv"]==[x for x in rows if x[key]!="popv"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="popv"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("popV cell-type annotation and ontology evaluation",census,DETAIL+" "+OVERVIEW+" "+NOTES["P093"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"popV",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
