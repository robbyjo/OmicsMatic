"""Publish three independently distributed population-analysis programs and six reviewed study uses."""
import argparse
from collections import Counter
import json
from pathlib import Path

import admixtools2_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from finestructure.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE="7731a27856e392d8b1d2b1bf7ad05c13da7f0b51"
SCIENCE="e141a69ce7eaae0195b4a5e4e08a6bb902e97826"
DIR="docs/literature/finestructure/"
SOURCE, SCOPE, REGISTRY=[DIR+n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,NOTICE="literature/finestructure/README.md","finestructure-notice"
ENTRY="src/main/java/org/jlinalg/cli/FineStructureCli.java"
raw_git,sha=prior.raw_git,prior.sha

FAMILIES={
    "finestructure":dict(name="fineSTRUCTURE",pattern=r"(?i:(?<![a-z0-9_])fine[\s_-]*structure(?![a-z_]))",
        role="Posterior population clustering, copying and tree composition",native=["coincidence","copying-matrix","clade-counts"],
        original=["mcmc-original","tree-original","extract-original"],detail="Native Java summarizes posterior co-assignment, relative copying and population composition on published trees. The original 0.0.2 release fits a population chain and tree and extracts saved results.",
        methods={"P041":"Used fineSTRUCTURE 4.0.1 to infer population clusters and compare their geographic distribution.",
                 "P180":"Used fineSTRUCTURE 4.1.1 on a combined coancestry matrix to infer a hierarchical population tree."}),
    "chromopainter":dict(name="ChromoPainter",pattern=r"(?i:(?<![a-z0-9_])chromo(?:some)?[\s_-]*painter(?:v?2)?(?![a-z_]))",
        role="Linked haplotype painting",native=[],original=["paint-original"],
        detail="Standalone ChromoPainter v2 paints phased diploid haplotypes against other cohort members, with either estimated or supplied recombination and mutation parameters.",
        methods={"P041":"Ran CHROMOPAINTER with the reported default settings to obtain per-chromosome coancestry matrices. The supplement leaves the painter version unspecified.",
                 "P180":"Estimated recombination and mutation parameters with CHROMOPAINTER version 2 on four chromosomes and used the averages for all-against-all genome-wide painting."}),
    "chromocombine":dict(name="ChromoCombine",pattern=r"(?i:(?<![a-z0-9_])chromo[\s_-]*combine(?![a-z_]))",
        role="Combination and calibration of chromosome-painting outputs",native=["calibration-factor"],original=["combine-original"],
        detail="ChromoCombine 0.0.4 combines published-format painting matrices and calculates the correction factor for clustering. The native Java calibration command independently calculates this factor from the original regional input matrices.",
        methods={"P041":"Used chromocombine to combine the per-chromosome coancestry matrices before fineSTRUCTURE analysis. The supplement gives no standalone release.",
                 "P180":"Used ChromoCombine to combine chromosome-specific paintings before analysis of genome-wide haplotype similarity. The paper gives no standalone release."})}
METHODS=FAMILIES["finestructure"]["methods"]
NOTES={
    "P041":"All 45 displayed tree clades and 74 positive population counts agree with the open Extended Data Fig. 4A. The Tiwi clade contains exactly 34 people. The study genomes remain governed under the NCIG Governance Framework in NCI project TE53.",
    "P180":"The 86 labels in Fig. S10 identify 915 of the reported 926 people. The clade containing all 36 Armenians also contains five other individuals. On chromosome 22, the original painter used 12,423 sites in all 36 available Armenian genomes and native calibration reproduced the original combined correction factor of 0.394169633. Four-autosome fixed-parameter painting is in progress."}
DETAIL="fineSTRUCTURE, ChromoPainter and ChromoCombine are three independently distributed programs used by P041 and P180. The native and upstream commands share the finestructure CLI. Each named program receives one family credit."
ACTION="For a new painting run, record the phase and map inputs, donor roster, runtime and parameter estimates. Check the raw regional matrices when estimating the correction factor. P041 reports fineSTRUCTURE 4.0.1 and P180 reports 4.1.1. These two historical executions are unverified. SKIP3 identifies missing inputs or runtimes and FAIL2 identifies invalid requests or unsuccessful analyses."
PRIORITY=("**Next source-review opportunity is dRep.** Both P037 and P054 explicitly report dRep 2.6.2. "
          "The Danish environmental atlas supplies dereplication cluster identifiers for a comparison restricted to published data and vetted environmental inputs. "
          "The open original implementation offers a route to direct checks of clusters and representative selection. "
          "MaxQuant (six papers), Guppy (five), DRAGEN (four) and MSFragger (three) remain higher-frequency named gaps with separate runtime requirements. "
          "These three new named programs leave the previous 221 missing labels unchanged. A validated dRep implementation would reduce that backlog, of which 206 labels occur in one paper. SHAPEIT already covers all ten source-reviewed applications. "
          "[dRep source](https://github.com/MrOlm/drep) · [P037](https://pmc.ncbi.nlm.nih.gov/articles/PMC10764277/) · [P054](https://pmc.ncbi.nlm.nih.gov/articles/PMC12823411/)")
EVIDENCE=["BUILD.json","ADAPTER-DIAGNOSTICS.json","NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json",
    "ORIGINAL-CHROMOPAINTER-REFERENCES.json","ORIGINAL-CHROMOPAINTER-DEFAULT.json","COMBINE-COMPARISON.json","SOURCE-ROLES.json","STUDY-REFERENCES.json",
    "P180-LABELS.json","P180-PHASE.json","ORIGINAL-DEPOSITED-PAINT.json","STUDY-COMPARISON.json"]


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def totals():
    n=prior.totals()
    uses=sum(len(v["methods"]) for v in FAMILIES.values())
    return dict(n,named_labels=n["named_labels"]+3,provider_definitions=n["provider_definitions"]+3,
        observations=n["observations"]+uses,reviewed_uses=n["reviewed_uses"]+uses,native=n["native"]+2,
        upstream=n["upstream"]+1,scoped_families=n["scoped_families"]+3)


def handover(raw, notes=NOTES):
    title,intro,*sections=raw.decode().split("\n\n")
    require(title=="# Omics toolbox handover, 2026-12-07","Baseline handover differs")
    for fmt,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),
                    ("{} upstream integrations","upstream"),("{:,} cataloged paper–tool observations","observations"),("{} named tools","named_labels")]:
        old=fmt.format(prior.totals()[key])
        require(intro.count(old)==1,"Baseline handover census differs: "+old)
        intro=intro.replace(old,fmt.format(totals()[key]))
    intro=intro.replace(prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))
    require(sections.count(prior.PRIORITY)==1,"Previous candidate description differs")
    return "\n\n".join([title,intro,DETAIL+" [Commands](finestructure/README.md) · [Paper checks](finestructure/PAPERS.md)",
        "\n".join("- **"+pid+"** "+v for pid,v in notes.items()),ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def paper_uses(papers,ledger,record,notes=NOTES):
    for tid,group in FAMILIES.items():
        sources=record["applied"] if tid=="finestructure" else record["other_applied_programs"][tid]
        for paper in papers:
            pid=paper["paper_id"]
            if pid not in sources:continue
            a=sources[pid]
            require(a["pmcid"]==paper["pmcid"] and a["xml_sha256"]==paper["xml_sha256"],"Paper identity differs")
            entry=dict(tool_id=tid,use_summary=group["methods"][pid],implementation_scope_note=notes[pid],analysis_role=group["role"],
                source_role_qualification=dict(record=SOURCE,role="applied"),usage_context="analysis-method-description",evidence_section=a["section"],
                matched_text=a["matched_text"])
            if a.get("source_kind")=="supplementary-pdf":
                pdf=a["evidence_pdf"]
                entry.update(evidence_source_kind="supplementary-pdf",evidence_pdf=pdf,evidence_source_url=pdf["source_url"],
                    evidence_locator=pdf["source_url"]+"#page=12",evidence_selection="individually-reviewed-supplementary-PDF-page")
            else:
                entry.update(evidence_paragraph_index=a["paragraph_index"],evidence_paragraph_sha256=a["paragraph_sha256"],
                    evidence_selection="individually-reviewed-paragraph",evidence_locator="https://pmc.ncbi.nlm.nih.gov/articles/"+a["pmcid"]+"/#"+a["citation"])
            position=next((i for i,r in enumerate(paper["tools"]) if r["tool_id"]>tid),len(paper["tools"]))
            paper["tools"].insert(position,dict(entry,tool=group["name"],review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                    version_reported_near_name=a["reported_version"]))
            ledger["reviews"].append(dict(entry,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=a["reported_version"]))


def qualify():
    build=read("BUILD.json");jar=build["jar_sha256"]
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and build["total_tests"]>=21 and
            set(build["packaged_commands"])=={k for g in FAMILIES.values() for k in g["native"]+g["original"]},"Package scope differs")
    for name,h in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==h,"Build source differs: "+name)
    study=read("STUDY-COMPARISON.json");require(study["jar_sha256"]==jar and study["status"]=="PASS","Figure producer differs")
    for pid,n,counts,total,focus in [("P041",45,74,78,34),("P180",171,676,915,41)]:
        qc=study[pid]["native"]
        require(qc["native_nodes_compared"]==n and qc["native_positive_population_counts_compared"]==counts and
            qc["summary"]["individuals"]==total and qc["summary"]["focus_clade_individuals"]==focus and
            qc["native_leaf_partitions_exact"] and qc["native_all_clade_counts_exact"] and qc["focus_exact"],"Printed figure differs: "+pid)
    native=read("NATIVE-COMPARISON.json")
    require(native["jar_sha256"]==jar and native["platform_summary_identical"] and native["status"]=="PASS" and
        native["published_example"]["historical_csv_coincidence"]["max_absolute_error"]==0 and
        native["published_example"]["historical_csv_relative_copying"]["matching_at_six_significant_digits"]==1,"Original saved result comparison differs")
    orig=read("ORIGINAL-COMPARISON.json");part=orig["direct_versus_packaged"]
    require(orig["status"]=="PASS" and orig["jar_sha256"]==jar and part["whole_historical_schedule"]["iterations"]==1001 and
        part["whole_historical_schedule"]["ordered_iteration_fields_identical"]==12012 and part["bounded_tree"]["tree_tips"]==140 and
        part["bounded_tree"]["complete_newick_exact"],"Released original inference differs")
    label=read("P180-LABELS.json");require(label["all_terminal_count_vectors_exact"] and label["terminal_rows"]==86 and
        label["workbook"]["WGS_all_four_group_totals_match_figure"],"Published group counts differ")
    phase=read("P180-PHASE.json");require(phase["samples"]==36 and phase["allele_matched_sites"]==12423 and phase["genotype_comparison"]["exact_genotypes"]==447228,"Actual phase check differs")
    refs=read("STUDY-REFERENCES.json")
    require(len(refs["new_public_objects"])==6 and len(refs["previously_pinned_publisher_files"])==7 and
        all(v["generation"] and v["full_generation_readback_verified"] for v in refs["new_public_objects"]+refs["previously_pinned_publisher_files"]),"Study original generation differs")
    combine=read("COMBINE-COMPARISON.json")
    require(combine["status"]=="PASS" and combine["jar_sha256"]==jar and combine["original_version"]=="ChromoCombine 0.0.4" and
        any(r["status"]=="PASS" and "P180" in r["data"] for r in combine["cases"]),"Real chromosome calibration differs")
    paint=read("ORIGINAL-CHROMOPAINTER-DEFAULT.json");default=paint["cases"]["default"]
    require(paint["jar_sha256"]==jar and paint["status"]=="PASS" and default["recipients"]==20 and default["donor_groups"]==93 and
        default["all_em_bytes_equal"] and len(default["matrices"])==6,"Complete original ChromoPainter result differs")
    donated=read("ORIGINAL-DEPOSITED-PAINT.json")
    require(donated["status"]=="PASS" and donated["published"]["donor_states"]==2724400,"Released copying paths differ")
    diag=read("ADAPTER-DIAGNOSTICS.json");require(diag["producer_sha256"]==jar and diag["status"]=="PASS" and
        len(diag["cases"])==14 and diag["input_checksums_stable"] and any(r["case"]=="alternate-compiler-pinned-source" and r["exit"]==0 and r["donors"]==36 for r in diag["cases"]),"Diagnostic cases differ")
    evidence={}
    for f in EVIDENCE:
        b=raw_git(SCIENCE,DIR+f);require(json.loads(b)==read(f),"Published science differs: "+f);evidence[f]=sha(b)
    return dict(jar_sha256=jar,jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],evidence_sha256=evidence)


def transition(cache,supplement, *, notes=NOTES, followup=None):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Baseline differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache,supplement)
    require(record==read("SOURCE-ROLES.json") and set(record["applied"])==set(NOTES) and set(record["other_roles"])=={"P175"},"Corpus or supplement attribution differs")
    scope=qualify()
    if followup:scope["subsequent_study_validation"]=followup
    paper_uses(papers,ledger,record,notes);groups=[]
    for tid,g in FAMILIES.items():
        require(all(v["id"]!=tid for v in registry+inventory),"Existing named family "+tid)
        native=["finestructure "+k for k in g["native"]];up=["finestructure "+k for k in g["original"]]
        status="native-subset-validated" if native else "upstream-adapter-validated"
        provider=dict(id=tid,name=g["name"],pattern=g["pattern"],role=g["role"],current_coverage=status,existing_source=ENTRY,coverage_note=g["detail"])
        registry.append(provider)
        item=dict(provider,papers=sorted(g["methods"]),paper_count=len(g["methods"]),implementation_status=status,implementation_source=ENTRY,
            implementation_scope=g["detail"],validation_note=ACTION,public_commands=native+up,native_commands=native,upstream_commands=up,
            public_CLI_available=True,global_CLI_dispatch_available=True,current_qualification=SCOPE,source_role_qualification=SOURCE,
            paper_role_coverage=notes,current_documentation="docs/"+GUIDE,new_scoped_integration_credit=1,new_native_family_credit=int(bool(native)),new_upstream_family_credit=int(not native))
        inventory.append(item);groups.append((item,g["methods"]))
    n=totals();counts=Counter(r["implementation_status"] for r in inventory);observed=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,finestructure_scope=SCOPE,implementation_status_counts=dict(counts),paper_tool_observations=observed,
        distinct_named_tools=len(inventory),reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=observed-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],upstream=n["upstream"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checks=reconcile_named_coverage(inventory,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,"Post-migration counts differ")
    for cur,old,key in [(inventory,json.loads(before[META[1]]),"id"),(registry,json.loads(before[prior.REGISTRY]),"id"),(ledger["reviews"],json.loads(before[META[7]])["reviews"],"tool_id")]:
        require(old==[r for r in cur if r[key] not in FAMILIES],"Unrelated record changed")
    require([dict(p,tools=[r for r in p["tools"] if r["tool_id"] not in FAMILIES]) for p in papers]==json.loads(before[META[0]]),"Unrelated paper use changed")
    scope.update(counts=n,previous_catalog=BASE,reviewed_programs={item["id"]:dict(papers=item["papers"],status=item["current_coverage"],
        native_commands=item["native_commands"],upstream_commands=item["upstream_commands"]) for item,_ in groups},new_observations=6,other_source_roles=record["other_roles"],
        paper_notes=notes,qualified_family_credit=3,new_native_family_credit=2,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER],notes)
    census=f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families ({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels'
    notice=("fineSTRUCTURE, ChromoPainter and ChromoCombine",census,DETAIL+" "+" ".join(pid+" — "+v for pid,v in notes.items()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,groups,None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--p041-supplement",type=Path,required=True)
    p.add_argument("--apply",action="store_true");a=p.parse_args()
    pending=[f for f in EVIDENCE if not (ROOT/DIR/f).exists()]
    if pending:p.exit(3,"SKIP3. Complete scientific evidence for "+", ".join(pending)+"\n")
    before,after=transition(a.xml_cache,a.p041_supplement);update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
