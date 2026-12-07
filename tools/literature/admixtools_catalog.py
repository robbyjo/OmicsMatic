"""Publish the original ADMIXTOOLS program family and four independently reviewed human study applications."""
import argparse
from collections import Counter
import json
from pathlib import Path

import haplogrep2_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from admixtools.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "d6dc63cb573719ca011fbae0430a281532108d21"
SCIENCE = "95cdc3da9f6dd34372f8ad5091142e98b8d59ccb"
DIR = "docs/literature/admixtools/"
SOURCE, SCOPE, REGISTRY = [DIR+f for f in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
NOTICE, GUIDE = "admixtools-notice", "literature/admixtools/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/AdmixToolsCli.java"
COMMANDS = ["admixtools "+c+"-original" for c in ("qpdstat","qp3pop","qpadm","qpwave","qpgraph")]
STATUS = "upstream-adapter-validated"
METHODS = {
    "P025": "Estimated allele sharing and fitted admixture graphs for Ranis and Zlatý kůň using the original qp programs.",
    "P041": "Computed outgroup f3 and other allele-sharing statistics among Australian communities with ADMIXTOOLS 5.1.",
    "P071": "Estimated outgroup f3, D statistics and admixture proportions, and fitted population graphs with the original qp programs.",
    "P180": "Computed D statistics using qpDstat from ADMIXTOOLS 7.0.1 with a stated minimum of 35,000 SNPs and an absolute Z threshold of 3.",
}
NOTES = {
    "P025": "The Reporting Summary identifies 5.1 program versions. On 28 published comparisons the full public deposit agreed with all 28 Z signs and 24 significance decisions. No Z matched at printed precision.",
    "P041": "Extended Data Fig. 8 publishes aggregate comparisons. Both figure sources agree on the classifications of 15 f4 Z scores, 30 directed f3 Z scores and six adjusted rank-test P values. The underlying genotypes are governed under NCI TE53.",
    "P071": "Four program-version strings match the 2017-06-12 source. The paper separately used ADMIXTOOLS2 findGraphs in R. All 60 published Z signs and significance decisions matched with 14 Mbuti.DG outgroup individuals. No Z matched at printed precision.",
    "P180": "Ten published workbooks contain 4,067 D values compatible with the reported pattern counts at joint print precision. For 411 eligible S14 rows, two genotype selections agreed with 388 and 394 published significance decisions. The authors used the separate R implementation for their modeling.",
}
DETAIL = ("ADMIXTOOLS computes population allele-sharing statistics and fits admixture models. "
          "Five original-program adapters run qpDstat (D or f4), qp3Pop, qpAdm, qpWave and qpGraph "
          "using the 2017-06-12 source or releases 5.1 and 7.0.1.")
ACTION = ("Record group order, marker selection, outgroups, program release and jackknife settings when comparing estimates. "
          "Inspect SNP counts for unsupported comparisons. SKIP3 reports missing prerequisites. FAIL2 reports invalid inputs or an unsuccessful run.")
PRIORITY = ("**Next source-review opportunity is ADMIXTOOLS2.** P071 paragraph 36 identifies the R findGraphs workflow, and P180 paragraph 19 "
            "attributes graph, mixture and rank analyses to the R package. The complete public P071 and P180 statistics tables offer comparisons "
            "for the open implementation. P025 lists version 2.0.0 separately without tying it to a specific computation. "
            "Higher-frequency pending tools include MaxQuant (six papers), Guppy (five) and DRAGEN (four), each with distinct original runtime requirements. "
            "[ADMIXTOOLS2](https://uqrmaie1.github.io/admixtools/) · [P071](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/) · "
            "[P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/)")
raw_git, sha = prior.raw_git, prior.sha
EVIDENCE = ["BUILD.json", "ADAPTER-DIAGNOSTICS.json", "ORIGINAL-COMPARISON.json", "REFERENCES.json", "P025-COMPARISON.json",
            "P041-PUBLISHED-FIGURE.json", "P071-COMPARISON.json", "P180-COMPARISON.json", "STUDY-REFERENCES.json",
            "AADR-REFERENCES.json", "SOURCE-ROLES.json", "SUPPLEMENT-SCREEN.json"]


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    old=prior.totals()
    return dict(old,named_labels=old["named_labels"]+1,provider_definitions=old["provider_definitions"]+1,
                observations=old["observations"]+len(METHODS),reviewed_uses=old["reviewed_uses"]+len(METHODS),
                upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for fmt,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),
                    ("{:,} cataloged paper–tool observations","observations"),("{} named tools","named_labels")]:
        previous=fmt.format(prior.totals()[key])
        require(intro.count(previous)==1,"Previous handover census changed")
        intro=intro.replace(previous,fmt.format(totals()[key]))
    old=prior.REGISTRY.removeprefix("docs/literature/")
    require(old in intro and sections.count(prior.PRIORITY)==1,"Previous catalog handover changed")
    intro=intro.replace(old,REGISTRY.removeprefix("docs/literature/"))
    detail=DETAIL+" [Guide](admixtools/README.md) · [Paper comparisons](admixtools/PAPERS.md) · [Source audit](admixtools/SOURCE-ROLES.json)"
    notes="\n".join("- **"+pid+"** "+note for pid,note in NOTES.items())
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def paper_uses(papers,ledger,record):
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in METHODS: continue
        src=record["applied"][pid]
        require(src["pmcid"]==paper["pmcid"] and src["xml_sha256"]==paper["xml_sha256"], "Article identity differs")
        idx={"P025":36,"P041":68,"P071":32,"P180":13}[pid]
        anchor=next(r for r in src["anchors"] if r["paragraph_index"]==idx)
        entry=dict(tool_id="admixtools",use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],
                   analysis_role="Human population allele-sharing statistics and admixture models",
                   source_role_qualification=dict(record=SOURCE,role="original-program-analysis"),
                   usage_context="analysis-method-description",evidence_section=anchor["section"],evidence_paragraph_index=idx,
                   evidence_paragraph_sha256=anchor["sha256"],evidence_selection="individually-reviewed-paragraph",
                   matched_text={"P025":"ADMIXTOOLS","P041":"ADMIXTOOLS","P071":"AdmixTools","P180":"ADMIXTOOLS"}[pid],
                   evidence_locator="https://pmc.ncbi.nlm.nih.gov/articles/"+paper["pmcid"]+"/#"+src["reference"])
        version=src["explicit_package_release"]
        position=next((i for i,r in enumerate(paper["tools"]) if r["tool_id"]>"admixtools"),len(paper["tools"]))
        paper["tools"].insert(position,dict(entry,tool="ADMIXTOOLS",review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                                            version_reported_near_name=version))
        ledger["reviews"].append(dict(entry,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=version))


def verify_controls():
    build = read("BUILD.json")
    jar = build["jar_sha256"]
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and build["total_tests"]==8 and
            {"admixtools "+c for c in build["packaged_commands"]}==set(COMMANDS), "Qualified build scope differs")
    for name, digest in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==digest, "Source revision differs: "+name)
    diag = read("ADAPTER-DIAGNOSTICS.json")
    require(diag["producer_sha256"]==jar and diag["all_inputs_unchanged"] and len(diag["genuine_controls"])==3 and
            all(r["all_values_and_population_order_equal"] for r in diag["genuine_controls"]) and
            sum(r["all_reported_fields"] for r in diag["genuine_controls"])==74, "Original adapter controls differ")
    require(len(diag["diagnostics"])==12 and all(r["observed_exit"]==r["expected_exit"] for r in diag["diagnostics"]) and
            len(diag["sparse_snp_controls"])==6 and all(r["packaged_exit"]==r["expected_exit"] for r in diag["sparse_snp_controls"]),
            "Diagnostic and sparse marker outcomes differ")
    original = read("ORIGINAL-COMPARISON.json")
    releases = {"2017-06-12","5.1","7.0.1"}
    require(original["jar_sha256"]==jar and original["status"]=="PASS" and original["case_count"]==18 and
            set(original["cases"])==releases, "Original three-release benchmark differs")
    for group in original["cases"].values():
        require(set(group)=={"d","f4","f3","adm","wave","graph"} and
                all(r["all_scientific_rows_equal"] for r in group.values()) and group["graph"]["fitted_graph_file_byte_identical"],
                "Original results differ")
    hist = list(original["patterson_2012_table5"].values())
    require(all(r["direct_vs_package_29_complete_triplet_rows_exact"] for r in hist) and
            sum(r["same_sign"] for r in hist)==58 and sum(r["same_below_minus_four"] for r in hist)==53 and
            original["patterson_supplement_table8"]["all_53_population_sizes_equal"], "Original article benchmark differs")
    ranis = read("P025-COMPARISON.json")
    require(ranis["jar_sha256"]==jar and set(ranis["runs"])=={"full_deposit","overlap_1240k"} and
            all(r["statistics"]["rows"]==28 and r["statistics"]["equal_at_published_precision"]==0 for r in ranis["runs"].values())
            and ranis["runs"]["full_deposit"]["statistics"]["same_sign"]==28,"Ranis published comparison differs")
    figures = read("P041-PUBLISHED-FIGURE.json")["independent_sources"]
    require(len(figures)==2 and all(r["a_adjusted_rank_test"]=={"matched":6,"significant":4} and
            r["b_pairwise_F4_Z"]=={"matched":15,"significant":5} and r["c_directed_F3_Z"]=={"matched":30,"significant":2} for r in figures),
            "P041 aggregate printed comparisons differ")
    shimao = read("P071-COMPARISON.json")
    require(shimao["jar_sha256"]==jar, "Shimao study producer differs")
    for key, signs, decisions in (("aadr_mbuti_dg_14",60,60),("sgdp_mbuti_3",59,58)):
        run=shimao["runs"][key]
        stats=run["statistics"]
        require(stats["rows"]==len(run["comparisons"])==60 and stats["same_sign"]==signs and
                stats["same_abs_z_above_3"]==decisions, "Shimao published matched quartet results differ")
    require(shimao["runs"]["aadr_mbuti_dg_14"]["statistics"]["equal_at_published_precision"]==0,
            "Shimao historical precision scope differs")
    armenian = read("P180-COMPARISON.json")
    table = armenian["published"]
    require(armenian["status"]=="PASS" and armenian["jar_sha256"]==jar and table["rows"]==4067 and
            table["worksheets"]==14 and table["d_stat_workbooks"]==10 and table["all_D_compatible_with_joint_print_precision"] and
            table["classified_as_significant"]==618 and table["below_paper_35000_snp_cutoff"]==16 and
            armenian["array_reference"]["exact_S1_ID_joins"]==23 and len(armenian["figshare_sources"]["objects"])==5,
            "P180 printed or deposited source comparisons differ")
    for key, decisions, signs in (("deposited-vcf",394,348),("aadr-transversions",388,356)):
        r=armenian["s14"][key]
        require(r["results_rows"]==411 and r["direct_packaged_complete_scientific_records_equal"] and
                r["publisher_agreement"]["absolute_Z_over_3"]==decisions and r["publisher_agreement"]["D_sign"]==signs and
                r["publisher_agreement"]["SNP_count"]==0, "P180 matched public quartet comparisons differ")
    for file, count in (("REFERENCES.json",9),("STUDY-REFERENCES.json",19),("AADR-REFERENCES.json",22)):
        obj=read(file)
        rows=list(obj["files"].values()) if "files" in obj else obj["objects"]
        expected_status="PASS_CREATE_ONLY_REFERENCE_BUNDLE_AND_FULL_EXACT_GENERATION_READBACK" if file=="REFERENCES.json" else "PASS"
        require(obj["status"]==expected_status and len(rows)==count and all(r["generation"] and r["full_generation_readback_verified"] for r in rows),
                "Complete original source generation verification differs: "+file)
    scan=read("SUPPLEMENT-SCREEN.json")
    require(scan["pages"]==513 and scan["optical_pages"]==28 and len(scan["documents"])==17,"Supplement screen differs")
    return build


def qualify():
    build=verify_controls()
    evidence={}
    for f in EVIDENCE:
        blob=raw_git(SCIENCE,DIR+f)
        require(json.loads(blob)==read(f),"Published scientific evidence differs: "+f)
        evidence[f]=sha(blob)
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence,public_commands=COMMANDS,native_commands=[],upstream_commands=COMMANDS)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache)
    require(record==read("SOURCE-ROLES.json") and set(record["applied"])==set(METHODS),"Original article or supplement roles differ")
    scope=qualify()
    require(all(r["id"]!="admixtools" for r in [*inventory,*registry]),"ADMIXTOOLS already in the baseline")
    paper_uses(papers,ledger,record)
    provider=dict(id="admixtools",name="ADMIXTOOLS",pattern=r"(?i:(?<![a-z0-9_])admix[\s_-]*tools(?![a-z0-9_]|[\s_-]*v?(?:ersion\s*)?2\b))",
                  role="Human population allele-sharing statistics and admixture models",current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    registry.append(provider)
    item=dict(provider,papers=sorted(METHODS),paper_count=len(METHODS),implementation_status=STATUS,implementation_source=ENTRY,
              implementation_scope=DETAIL,validation_note=ACTION,public_commands=COMMANDS,native_commands=[],upstream_commands=COMMANDS,
              public_CLI_available=True,global_CLI_dispatch_available=True,current_qualification=SCOPE,source_role_qualification=SOURCE,
              paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    inventory.append(item)
    n=totals()
    counts=Counter(r["implementation_status"] for r in inventory)
    observed=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,admixtools_scope=SCOPE,implementation_status_counts=dict(counts),
                   paper_tool_observations=observed,distinct_named_tools=len(inventory),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=observed-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],upstream=n["upstream"],
                                               including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checks=reconcile_named_coverage(inventory,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,
            "Catalog/registry/ledger census differs")
    old_reviews=json.loads(before[META[7]])["reviews"]
    for current,old,key in [(inventory,json.loads(before[META[1]]),"id"),(registry,json.loads(before[prior.REGISTRY]),"id"),
                            (ledger["reviews"],old_reviews,"tool_id")]:
        require(old==[r for r in current if r[key]!="admixtools"],"Unrelated catalog record changed")
    stripped=[dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="admixtools"]) for p in papers]
    require(stripped==json.loads(before[META[0]]),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="unlisted",reviewed_papers=sorted(METHODS),
                 new_observations=len(METHODS),biological_studies=sorted(METHODS),indirect_source_roles=record["indirect"],
                 implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    note=DETAIL+" "+" ".join(pid+" — "+notes for pid,notes in NOTES.items())
    notice=("ADMIXTOOLS population statistics and admixture models",census,note,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    missing=[f for f in EVIDENCE if not (ROOT/DIR/f).is_file()]
    if missing:parser.exit(3,"SKIP3. Complete qualification for "+", ".join(missing)+"\n")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
