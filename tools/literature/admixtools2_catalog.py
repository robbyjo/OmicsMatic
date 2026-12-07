"""Publish the R ADMIXTOOLS2 package and its two documented study applications."""
import argparse
from collections import Counter
import json
from pathlib import Path

import admixtools_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from admixtools2.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "bc54165ce3d99403741239a31f53b9612ad73c9e"
SCIENCE = "81f56e6e5a39f9a890633d2086df6c5fb7b3dae3"
DIR = "docs/literature/admixtools2/"
SOURCE, SCOPE, REGISTRY = [DIR+f for f in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
NOTICE, GUIDE = "admixtools2-notice", "literature/admixtools2/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/AdmixTools2Cli.java"
NATIVE = ["admixtools2 graph-constraints"]
UPSTREAM = ["admixtools2 "+op+"-original" for op in ("f2","qpadm","qpwave","qpgraph","find-graphs","compare-graphs")]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
METHODS = {
    "P071": "Searched for population admixture graphs in R with findGraphs, using both constrained and unconstrained searches.",
    "P180": "Used ADMIXTOOLS2 to search and fit admixture graphs, fit two-source qpAdm models and assess source distinguishability with qpWave.",
}
NOTES = {
    "P071": "All 4,536 candidate graphs matched between direct R and packaged execution across 13 independently seeded searches. Twenty-one candidates violated the published population bounds. Refitting all four printed topologies gave different scores from the paper. The historical version and seeds are unspecified.",
    "P180": "All 36 deposited Armenian whole genomes joined to the published sample table. The two reconstructions estimate 77.1% and 72.0% Iron Age Levantine ancestry by qpAdm, compared with the printed 60%. On the published fixed graph the corresponding estimates were 50.4% and 46.0%, compared with 45%.",
}
DETAIL = ("ADMIXTOOLS2 fits population admixture models using allele-frequency statistics. "
          "Native Java checks admixture-event bounds for the populations in a graph. Six original R operations "
          "compute blocked f2, run qpAdm and qpWave, fit a specified graph, search topologies and compare two graphs by paired bootstrap. "
          "The verified release tag v2.0.1 installs R package version 2.0.0.")
ACTION = ("Record the genotype panel, population membership, common or quartet-specific SNP selection, graph constraints and random seed. "
          "P025 lists the R package without identifying an analysis. The original C ADMIXTOOLS programs have their own catalog entry. "
          "SKIP3 reports missing inputs or runtime. FAIL2 reports invalid inputs or unsuccessful analysis.")
PRIORITY = ("**Next source-review opportunity is fineSTRUCTURE.** P041 paragraph 74 names version 4.0.1 and P180 paragraph 17 names version 4.1.1. "
            "The Armenian study provides public genotypes and a published coancestry panel. The authors distribute the linked CHROMOPAINTER and fineSTRUCTURE sources for academic use. "
            "P041 has published figures and governed participant genotypes. P175 discusses an earlier study’s analysis. "
            "Higher-frequency open items include MaxQuant (six papers), Guppy (five) and DRAGEN (four), with distinct original runtime requirements. "
            "[fineSTRUCTURE](https://github.com/danjlawson/finestructure4) · "
            "[P041](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/) · [P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/)")
raw_git, sha = prior.raw_git, prior.sha
EVIDENCE = ["BUILD.json","ADAPTER-DIAGNOSTICS.json","ORIGINAL-COMPARISON.json","REFERENCES.json",
            "NATIVE-GRAPH-COMPARISON.json","SHIMAO-COMPARISON.json","P180-COMPARISON.json","P180-REFERENCES.json","P025-ROLE.json","SOURCE-ROLES.json"]


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    old=prior.totals()
    return dict(old,named_labels=old["named_labels"]+1,provider_definitions=old["provider_definitions"]+1,
                observations=old["observations"]+len(METHODS),reviewed_uses=old["reviewed_uses"]+len(METHODS),
                native=old["native"]+1,scoped_families=old["scoped_families"]+1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    require(title=="# Omics toolbox handover, 2026-12-06","Previous handover title changed")
    title="# Omics toolbox handover, 2026-12-07"
    for fmt,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),
                    ("{:,} cataloged paper–tool observations","observations"),("{} named tools","named_labels")]:
        previous=fmt.format(prior.totals()[key])
        require(intro.count(previous)==1,"Previous handover census changed")
        intro=intro.replace(previous,fmt.format(totals()[key]))
    old=prior.REGISTRY.removeprefix("docs/literature/")
    require(old in intro and sections.count(prior.PRIORITY)==1,"Previous catalog handover changed")
    intro=intro.replace(old,REGISTRY.removeprefix("docs/literature/"))
    detail=DETAIL+" [Guide](admixtools2/README.md) · [Paper comparisons](admixtools2/PAPERS.md) · [Source audit](admixtools2/SOURCE-ROLES.json)"
    notes="\n".join("- **"+pid+"** "+note for pid,note in NOTES.items())
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def paper_uses(papers,ledger,record):
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in METHODS:
            continue
        anchor=record["applied"][pid]
        require(anchor["pmcid"]==paper["pmcid"] and anchor["xml_sha256"]==paper["xml_sha256"], "Article identity differs")
        entry=dict(tool_id="admixtools2",use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],
                   analysis_role="Population mixture modeling and admixture graph search",
                   source_role_qualification=dict(record=SOURCE,role="R-package-method-application"),
                   usage_context="analysis-method-description",evidence_section=anchor["section"],evidence_paragraph_index=anchor["paragraph_index"],
                   evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_selection="individually-reviewed-paragraph",
                   matched_text=anchor["matched_text"],evidence_locator="https://pmc.ncbi.nlm.nih.gov/articles/"+paper["pmcid"]+"/#"+anchor["citation"])
        version=anchor["reported_package_version"]
        position=next((i for i,r in enumerate(paper["tools"]) if r["tool_id"]>"admixtools2"),len(paper["tools"]))
        paper["tools"].insert(position,dict(entry,tool="ADMIXTOOLS2",review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                                            version_reported_near_name=version))
        ledger["reviews"].append(dict(entry,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=version))


def verify_controls():
    build=read("BUILD.json")
    jar=build["jar_sha256"]
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and build["total_tests"]==10 and
            {"admixtools2 "+c for c in build["packaged_commands"]}==set(COMMANDS), "Qualified release scope differs")
    for name, digest in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==digest, "Source revision differs: "+name)
    diag=read("ADAPTER-DIAGNOSTICS.json")
    require(diag["producer_sha256"]==jar and len(diag["genuine_controls"])==8 and all(r["exit"]==0 for r in diag["genuine_controls"].values()),
            "Genuine original calls differ")
    require(sorted(r["exit"] for r in diag["diagnostics"].values())==[2,2,2,2,3,3,3] and
            all(r["scientific_products"]==0 for r in diag["diagnostics"].values()), "Output/diagnostic behavior differs")
    nums=diag["numeric_comparisons"]
    require(nums["f2"]["shape"]==[7,7,692] and all(v["identical"] for k,v in nums.items() if k!="shared_vs_quartet_specific") and
            nums["shared_vs_quartet_specific"]["original_weights_differ"], "Allele-frequency and model controls differ")
    original=read("ORIGINAL-COMPARISON.json")
    require(original["status"]=="PASS" and original["jar_sha256"]==jar and
            set(original["cases"])=={"f2","qpadm","qpwave","qpgraph","find-graphs","compare-graphs"} and
            all(row["maximum_absolute_error"]==0 for row in original["cases"].values()) and
            original["cases"]["f2"]["block_array_values"]==11360 and original["published_vignette"]["matched_at_published_precision"]==27,
            "Original empirical benchmark differs")
    ref=read("REFERENCES.json")
    refs=list(ref["files"].values())
    require(len(refs)==15 and sum(r["bytes"] for r in refs)==66306103 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in refs+[ref["reused_reference"]]), "Source readbacks differ")
    arm=read("P180-COMPARISON.json")
    require(arm["jar_sha256"]==jar and arm["status"]=="PASS" and arm["direct_and_packaged_stage_count"]==28 and
            arm["full_field_totals"]==dict(f2_values=563324,model_objects=16,fitted_edges=426,f3_rows=322,f4_rows=8722) and
            len(arm["cases"])==12 and all(r["block_array_exact"] and all(m["full_original_result_identical"] and m["printed_table_values_exact"]
            for m in r["models"].values()) for r in arm["cases"].values()), "Armenian block arrays, models or tables differ")
    require(arm["pdf_geometry"]["same_ordered_branch_set"] and arm["pdf_geometry"]["figure5_A"]["edges"]==36 and
            all(r["native_matches_original"] for r in arm["native_graph_controls"].values()), "Published Armenian topology controls differ")
    for key,expect in [("adm-HO-pooled",0.77144967),("adm-SGDP-pooled",0.72042316)]:
        model=arm["cases"][key]["models"]["adm"]
        require(model["weights"][0]["left"]=="Lebanon_IA" and abs(model["weights"][0]["weight"]-expect)<1e-8 and
                model["published"]==[0.6,0.4], "Published qpAdm source order differs")
    armref=read("P180-REFERENCES.json")
    require(len(armref["new_originals"])==1 and len(armref["reused_publisher_objects"])==3 and
            all(r["generation"] and r["full_generation_readback_verified"] for r in armref["new_originals"]+armref["reused_publisher_objects"]) and
            armref["AADR_source_objects"]==22 and armref["AADR_readback_bytes"]==6143139587, "Armenian paper or genotype references differ")
    listed=read("P025-ROLE.json")
    require(listed["classification"]=="listed-only" and listed["reported_r_version"]=="2.0.0" and listed["applied_r_operations"]==[], "P025 attribution changed")
    shimao=read("SHIMAO-COMPARISON.json")
    native=read("NATIVE-GRAPH-COMPARISON.json")
    require(shimao.get("status","PASS")=="PASS" and shimao["jar_sha256"]==jar and shimao["f2_identical"] and
            shimao["f2_dimensions"]==[10,10,711] and len(shimao["searches"])==13 and
            sum(r["candidates"] for r in shimao["searches"])==4536 and
            sum(r["candidates"]-r["eligible"] for r in shimao["searches"])==21 and len(shimao["fixed_topology_fits"])==4 and
            all(r["candidate_hashes_scores_fitted_edges_and_topologies_identical"] for r in shimao["searches"]) and
            all(r["direct_and_packaged_identical"] for r in shimao["fixed_topology_fits"]),
            "Shimao study reference, stochastic search or producer differs")
    require(native.get("status","PASS")=="PASS" and native["jar_sha256"]==jar and
            native["all_compared_leaf_depths_and_overall_decisions_exact"] and
            native["unique_qualification_cases"]==225 and native["unique_leaf_depths_compared"]==1627 and
            [native[k]["graphs"] for k in ("source_examples","original_figures","independent_searches","windows_figure_subset")]==[206,6,13,6],
            "Native original graph and repeated cross-platform results differ")
    return build


def qualify():
    build=verify_controls()
    evidence={}
    for f in EVIDENCE:
        blob=raw_git(SCIENCE,DIR+f)
        require(json.loads(blob)==read(f),"Published scientific evidence differs: "+f)
        evidence[f]=sha(blob)
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache)
    require(record==read("SOURCE-ROLES.json") and set(record["applied"])==set(METHODS),"Original article or supplement roles differ")
    scope=qualify()
    require(all(r["id"]!="admixtools2" for r in [*inventory,*registry]),"ADMIXTOOLS2 already in the baseline")
    paper_uses(papers,ledger,record)
    provider=dict(id="admixtools2",name="ADMIXTOOLS2",pattern=r"(?i:(?<![a-z0-9_])admix[\s_-]*tools[\s_-]*2(?![a-z0-9_]))",
                  role="Population mixture modeling and admixture graph search",current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    registry.append(provider)
    item=dict(provider,papers=sorted(METHODS),paper_count=len(METHODS),implementation_status=STATUS,implementation_source=ENTRY,
              implementation_scope=DETAIL,validation_note=ACTION,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
              public_CLI_available=True,global_CLI_dispatch_available=True,current_qualification=SCOPE,source_role_qualification=SOURCE,
              paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    inventory.append(item)
    n=totals()
    counts=Counter(r["implementation_status"] for r in inventory)
    observed=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,admixtools2_scope=SCOPE,implementation_status_counts=dict(counts),
                   paper_tool_observations=observed,distinct_named_tools=len(inventory),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=observed-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],
                                               including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checks=reconcile_named_coverage(inventory,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,
            "Catalog/registry/ledger census differs")
    old_reviews=json.loads(before[META[7]])["reviews"]
    for current,old,key in [(inventory,json.loads(before[META[1]]),"id"),(registry,json.loads(before[prior.REGISTRY]),"id"),
                            (ledger["reviews"],old_reviews,"tool_id")]:
        require(old==[r for r in current if r[key]!="admixtools2"],"Unrelated catalog record changed")
    stripped=[dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="admixtools2"]) for p in papers]
    require(stripped==json.loads(before[META[0]]),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="unlisted",reviewed_papers=sorted(METHODS),
                 new_observations=len(METHODS),biological_studies=sorted(METHODS),listed_only=record["listed_only"],other_source_roles=record["other_roles"],
                 implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    note=DETAIL+" "+" ".join(pid+" — "+notes for pid,notes in NOTES.items())
    notice=("ADMIXTOOLS2 population models and graph searches",census,note,ACTION,GUIDE,NOTICE,prior.NOTICE)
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
