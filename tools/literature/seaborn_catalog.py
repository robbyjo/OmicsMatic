"""Publish the source-reviewed six-paper seaborn family and regenerate its catalog views."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import bwameth_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "458c1f1d4fd781c053577be7fc4a1b795a1bdf02"
SCIENCE = "fdca882b2d7d84d0ca072ff459b9994f716f8697"
DIR = "docs/literature/seaborn/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/seaborn/README.md", "src/main/java/org/jlinalg/cli/SeabornCli.java"
NOTICE = "seaborn-notice"
NATIVE = ["seaborn "+verb for verb in ("scatterplot","regplot","kdeplot","qqplot","heatmap","clustermap")]
UPSTREAM = ["seaborn original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P009","P014","P072","P157","P174","P250"]
METHODS = {
    "P009":"Used regression plots with 95% confidence intervals for cell-type proportions against age and kernel-density plots for age predictions.",
    "P014":"Used seaborn for PCA scatter plots and hierarchically clustered heatmaps of metabolomics measurements.",
    "P072":"Attributed QQ and forest plots jointly to seaborn 0.11.2 and Matplotlib 3.5.1. Released notebooks also use seaborn relplot for principal component scores.",
    "P157":"Reported seaborn 0.11.1. Released eQTL and pQTL analyses call seaborn for heatmaps and kernel-density ridgeline plots.",
    "P174":"Used seaborn.clustermap to visualize regional methylation across cases and controls.",
    "P250":"Reported seaborn 0.12.2 in the Python analysis environment."
}
NOTES = {
    "P009":"Age–cell-type correlations and the bounds printed in the study agree for all 18 comparisons. The numerical plot output exposes fitted lines, bootstrap bands and density grids.",
    "P014":"The heatmaps were checked on 24 archaeological sites using the 25 printed S10 feature labels and two sensitivity panels. All 25 printed labels fall outside the reconstructed top 100 by raw variance. The figure’s exact normalization and clustering options remain undocumented.",
    "P072":"A public GWAS supplied 8,938,152 association rows for an independent QQ check. The command plots supplied quantiles and an identity line. Published cohort-level forest plots also credit Matplotlib.",
    "P157":"The 25 Fig. S13 count cells sum to 150,585. All 25 column percentages agree to the printed precision. Native heatmaps display the supplied color matrix; the study comparison separately audits printed cell annotations.",
    "P174":"The released table has case and control means for each of 598 regions. The published dendrogram has four predicted loss-of-function carriers, nine missense carriers and 16 controls. The two main branches contain eight and 21 participants. Their individual regional values were unavailable.",
    "P250":"The paper names the package and version. The archived first-party code contains no seaborn plotting call. A separate source-data plot checks the operation without attributing the paper’s figure to seaborn."
}
DETAIL = ("Seaborn plots labelled measurements, fitted regression lines, kernel densities and clustered matrices. "
          "Native Java exports the displayed coordinates or matrix and the row and column linkage trees. "
          "The original Python adapter supports the documented upstream plot operations.")
OVERVIEW = ("P009 uses regression lines and kernel densities for brain aging. P014 uses PCA and clustered heatmaps of metabolites from archaeological sites. "
            "P072 reports joint seaborn/Matplotlib visualization of GWAS results. P157’s released code identifies heatmaps and density plots. "
            "P174 used a methylation clustermap. P250 reported the package version without attributing a figure panel to it.")
ACTION = ("Check missing values, scaling axes and input labels before clustering. Constant profiles can produce undefined scaled values or distances. "
          "Keep the random seed and bootstrap count with regression intervals. QQ plots need quantiles on the intended scale. "
          "P174's public case and control means cannot recover individual methylation profiles. SKIP3 identifies a missing input or runtime. "
          "FAIL2 identifies invalid data, options or an unsuccessful run. Review WARNINGS.md before interpreting a plot.")
PRIOR_NOTICE = "Seven newly named tools remain pending: seaborn and Image Studio/Lite (six papers each), BayesDel and VEST4 (two each), and MethylDackel, metilene and MutPred2 (one each)."
CURRENT_NOTICE = ("Of the seven newly identified tools, seaborn now has validated operations in the toolbox. Six remain pending: Image Studio/Lite (six papers), "
                  "BayesDel and VEST4 (two each), and MethylDackel, metilene and MutPred2 (one each).")
NEXT = ("**Next priority is BayesDel score annotation (P103 and P174).** Both papers used missense prediction scores. "
        "The developer provides version 1.0 precomputed GRCh37 scores for research, and UCSC provides eight alternate-allele tracks with and without allele frequency for an independent check. "
        "The next operation should match assembly, alleles and score model, then validate the reported comparisons. These checks qualify retrieval of published scores; training or replaying the full predictor would require separate evidence. "
        "Research registration is optional. Commercial use requires a licensing arrangement. Image Studio/Lite has six uses; the current vendor edition requires a registration form and the historical Lite release has separate availability. "
        "[Original scores](https://bjfenglab.org/BayesDel.html) · [Research terms](https://bjfenglab.org/) · [UCSC tracks](https://hgdownload.soe.ucsc.edu/gbdb/hg19/bayesDel/) · [Image Studio](https://www.licorbio.com/image-studio-lite)")


def totals():
    old=prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    before,after=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")]:
        old=template.format(before[key])
        require(intro.count(old)==1,"Previous handover count differs")
        intro=intro.replace(old,template.format(after[key]))
    intro=intro.replace("bwa-meth/REGISTRY.json","seaborn/REGISTRY.json")
    old_next,=[s for s in sections if s.startswith("**Next priority is seaborn")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 208 ")]
    eta=old_eta
    for old,new in [("remaining 208 named tools","remaining 207 named tools"),("fixed list of 208 in about 3.2","fixed list of 207 in about 3.1"),
                    ("234 to 208, equivalent to 8.3","234 to 207, equivalent to 8.1"),("Of the 208 outstanding","Of the 207 outstanding")]:
        require(eta.count(old)==1,"Unexpected ETA marker: "+old)
        eta=eta.replace(old,new)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s.replace(PRIOR_NOTICE,CURRENT_NOTICE) for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](seaborn/README.md)",OVERVIEW+" "+NOTES["P174"]+" [Six paper roles](seaborn/PAPERS.md)",
                      ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","BUILD.json","HEATMAP.md","NATIVE-XY.md","ORIGINAL.md","PAPERS.md","SOURCE-ROLES.json",
              "NATIVE-XY-COMPARISON.json","HEATMAP-COMPARISON.json","HEATMAP-RETENTION.json","ORIGINAL-COMPARISON.json",
              "ORIGINAL-SOURCE.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json",
              "STUDY-FIGURES.json","STUDY-SOURCES.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","NATIVE-XY-RETENTION.json"}
    require(required.issubset(names),"Missing source evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        local=(ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Evidence differs from frozen science: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"): reports[name]=json.loads(raw)
    build=reports["BUILD.json"]; jar=build["jar_sha256"]
    require(build["tests_passed"]==len(build["test_names"])==14 and len(build["packaged_entry_sha256"])==20,"Incomplete package")
    for name,r in reports.items():
        if "jar_sha256" in r: require(r["jar_sha256"]==jar,"Artifact mismatch: "+name)
        if "status" in r: require(r["status"]=="PASS","Unqualified scientific evidence: "+name)
    o=reports["ORIGINAL-COMPARISON.json"]
    require((o["identical_pngs"],len(o["comparisons"]),o["numeric_values"],o["max_absolute_error"],len(o["diagnostics"]))==(39,39,34179,0,8),"Original parity differs")
    require(set(reports["ORIGINAL-RUNTIME.json"]["release_dependency_versions"])=={"0.11.1","0.11.2","0.12.2"},"Unexpected upstream releases")
    require(len(reports["ORIGINAL-REFERENCES.json"]["objects"])==5 and reports["ORIGINAL-RETENTION.json"]["full_member_sha256_readback"] and reports["ORIGINAL-RETENTION.json"]["members"]==216,"Partial original retention")
    h=reports["HEATMAP-COMPARISON.json"]; p=h["profiles"]
    require(len(p)==23 and not h["errors"] and p["source25-clustermap"]["cells"]==600 and p["cluster"]["cells"]==1196 and
            sum(i["cells"] for i in p.values())==15550 and sum(i["row"]["merges"]+i["col"]["merges"] for i in p.values())==2622 and
            all(i["max_rgb_channel_delta"]==0 and i["max_matrix_abs"]<2e-15 for i in p.values()),"Heatmap comparisons differ")
    require(reports["HEATMAP-RETENTION.json"]["private_files"]==210 and reports["HEATMAP-RETENTION.json"]["full_member_readback"] and
            len(reports["NATIVE-XY-COMPARISON.json"]["profiles"])==7,"Missing native plot evidence")
    require(set(reports["SOURCE-ROLES.json"]["source_roles"])==set(PAPERS) and set(PAPERS).issubset(reports["STUDY-FIGURES.json"])
            and reports["STUDY-PACKAGE.json"]["jar_sha256"]==jar,"Six-paper role or study package mismatch")
    study=reports["STUDY-PACKAGE.json"]
    require(study["P072"]["native_and_original_0_11_2"] and study["P072"]["max_abs_error"]<1e-14 and
            all(x["matrix_cells"]==25 and x["original_annotations"]==25 and x["max_color_channel_error"]==0 and
                not x["raw_text_overlay_native"] for x in study["P157"].values()),"QQ results or P157 annotation scope differs")
    require(reports["NATIVE-XY-RETENTION.json"]["all_members_reread"] and reports["NATIVE-XY-RETENTION.json"]["members"]==29,
            "Native coordinate readback incomplete")
    refs=reports["STUDY-REFERENCES.json"]["references"]
    require(len(refs)==18 and sum(x["bytes"] for x in refs)==531746668 and all(x["complete_generation_readback"] for x in refs),
            "Study public reference readbacks incomplete")
    require(reports["STUDY-PRIVATE-RETENTION.json"]["second_full_readback"],"Private study products not fully reread")
    figure=reports["STUDY-FIGURES.json"]
    methyl=figure["P174"]
    require((methyl["variant_carriers"],methyl["control_samples"],methyl["loss_of_function_samples"],methyl["missense_samples"])==(13,16,4,9) and
            methyl["dendrogram_branch_leaf_counts"]==[8,21],"P174 participant or branch composition differs")
    require(figure["P009"]["displayed_agreements"]==[18,18,18] and figure["P014"]["points_within_3_pixels"]==24 and figure["P014"]["S10_overlap_with_raw_top_100"]==0 and
            figure["P072"]["association_rows"]==8938152 and figure["P157"]["raw_total"]==150585 and
            figure["P157"]["percent_cells_matching_printed_precision"]==25 and figure["P174"]["regions"]==598 and
            (figure["P250"]["total_workbooks"],figure["P250"]["total_figure_tabs"])==(5,26),"Released figure reconciliation differs")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=build["implementation_commit"],
                jar_sha256=jar,jar_bytes=build["jar_bytes"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    old_roles=prior.roles.audit(cache)
    require(old_roles==json.loads((ROOT/prior.ADDITIONS).read_bytes()),"Six-role baseline corpus evidence differs")
    source_audit=runpy.run_path(str(ROOT/'tools/literature/seaborn/study_roles.py'))['run'](cache)
    require(source_audit==json.loads((ROOT/SOURCE).read_bytes()),'Seaborn corpus re-audit differs')
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="seaborn"]
    provider,=[x for x in registry if x["id"]=="seaborn"]
    require(item["papers"]==PAPERS and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"]
        source=old_roles["applications"]["seaborn"][pid]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="seaborn"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="seaborn" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"],"Source locator changed: "+pid)
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                    article_evidence=prior.ADDITIONS,reported_version=source["version"],
                    role=source_audit["source_roles"][pid]["role"],references=source_audit["source_roles"][pid]["references"])
    for row in (item,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==192,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,seaborn_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="seaborn"]==[x for x in rows if x[key]!="seaborn"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="seaborn"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("Seaborn statistical plots and clustered heatmaps",census,DETAIL+" "+OVERVIEW+" "+NOTES["P174"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"seaborn",notice))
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
