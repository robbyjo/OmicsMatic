"""Add the independently verified HaploGrep 2 human mitochondrial classifier to the fixed collection."""
import argparse
from collections import Counter
import json
from pathlib import Path

import tracer_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from haplogrep2.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "6b83f2697f7463985a732c7337763f15f71436fb"
SCIENCE = "4b70eec2cf4e487ab58bdbbd85ce6bec67bd0ecf"
DIR = "docs/literature/haplogrep2/"
SOURCE, SCOPE, REGISTRY = [DIR+f for f in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
NOTICE, GUIDE = "haplogrep2-notice", "literature/haplogrep2/README.md"
ENTRY = "src/main/java/org/jlinalg/cli/HaploGrepCli.java"
COMMANDS = ["haplogrep classify-original"]
STATUS = "upstream-adapter-validated"
METHODS = {
    "P002":"The Methods cite HaploGrep and its 2016 software article (CR82). This entry records the bibliographic attribution.",
    "P041":"Assigned human mitochondrial lineages using HaploGrep2, as reported in Supplementary Note 7.",
    "P045":"Inferred mitochondrial haplogroups using HaploGrep with PhyloTree Build 17. The Reporting Summary specifies v2.1.16 and the tree release of 18 February 2016.",
    "P071":"Called mitochondrial haplogroups for each individual using HaploGrep2 with PhyloTree Build 17. The authors also checked assignments by a separate method.",
    "P180":"Assigned mitochondrial haplogroups using HaploGrep2 and reported individual assignments in Supplementary Table S1.",
}
NOTES = {
    "P002":"Bibliographic attribution only, original software citation CR82.",
    "P041":"Supplementary Note 7 credits HaploGrep2. Historical sequence data and calls are governed under NCI TE53.",
    "P045":"The Reporting Summary identifies v2.1.16 and PhyloTree Build 17. Six recoverable indexed alignments reproduced six of the 28 published assignments under both independent consensus settings.",
    "P071":"The Methods and Reporting Summary identify HaploGrep2 and the Methods specify Build 17. Table S1 has 206 assignments and one missing marker. Of 204 unambiguously linked samples, 184 labels matched releases 2.1.16 and 2.1.25, and 185 matched 2.4.0.",
    "P180":"Table S1 includes 34 new and two previously published assignments. Both external comparator genomes matched both published labels across all three releases and two consensus settings. The two public VCFs and BIM lack mitochondrial loci for checking the 34 new assignments.",
}
DETAIL = ("HaploGrep 2 assigns mitochondrial haplogroups to human profiles. The adapter runs the original 2.1.16, 2.1.25 or 2.4.0 classifier "
          "on HSD, FASTA or VCF input and preserves the selected engine’s report.")
ACTION = ("Record the classifier release, phylogenetic tree build and reference convention when comparing assignments. "
          "Read the release-specific column definitions. In 2.1.16, Overall_Rank is a quality score. "
          "SKIP3 identifies a missing prerequisite. FAIL2 identifies unusable input or an unsuccessful analysis.")
PRIORITY = ("**Next source-review opportunity is the original ADMIXTOOLS package.** P025 used qpDstat and qpGraph (paragraphs 36–37), P041 used v5.1 for outgroup f3 (paragraph 68), "
            "P071 used the package for f3/D and qpAdm (paragraphs 32–33), and P180 used qpDstat from release 7.0.1 (paragraph 13). "
            "Start with public genotype data and published f-statistic estimates. P071 and P180 also name ADMIXTOOLS2 for parts of their graph analyses. "
            "Track that implementation separately. Higher-frequency pending tools still include MaxQuant (six papers), Guppy (five), DRAGEN (four), "
            "and BCL Convert, Harmony imaging and MSFragger (three each). At the previous rate of about 21 families per active day, 221 missing labels would take about 11 active days if access and complexity stayed comparable. "
            "[Original ADMIXTOOLS](https://github.com/DReichLab/AdmixTools) · [P025](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839475/) · "
            "[P041](https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/) · [P071](https://pmc.ncbi.nlm.nih.gov/articles/PMC12711557/) · [P180](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739871/)")
raw_git, sha = prior.raw_git, prior.sha
EVIDENCE = ["BUILD.json","ORIGINAL-COMPARISON.json","ADAPTER-DIAGNOSTICS.json","REFERENCES.json",
            "ORIGINAL-PUBLISHED-DATA.json","STUDY-SOURCES.json","STUDY-COMPARISON.json","ARMENIAN-DEPOSIT.json","ARMENIAN-STUDY.json",
            "SOURCE-ROLES.json","SUPPLEMENT-SCREEN.json","STUDY-WORKBOOK-REFERENCES.json"]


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
    detail=DETAIL+" [Guide](haplogrep2/README.md) · [Paper comparisons](haplogrep2/PAPERS.md) · [Source roles and published sample tables](haplogrep2/SOURCE-ROLES.json)"
    notes="\n".join("- **"+pid+"** "+note for pid,note in NOTES.items())
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def paper_uses(papers,ledger,record):
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in METHODS: continue
        src=record["reviewed_roles"][pid]
        require(src["pmcid"]==paper["pmcid"] and src["xml_sha256"]==paper["xml_sha256"],"Article identity differs")
        entry=dict(tool_id="haplogrep2",use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],
                   source_role_qualification=dict(record=SOURCE,role=src["role"]),usage_context="analysis-method-description")
        if src["source_kind"]=="supplementary-pdf":
            pdf=src["evidence_pdf"]
            entry.update(analysis_role="Human mitochondrial haplogroup assignment",evidence_source_kind="supplementary-pdf",
                         evidence_pdf=pdf,evidence_source_url=pdf["source_url"],evidence_locator=pdf["source_url"]+"#page=25",
                         evidence_section=src["section"],evidence_selection="individually-reviewed-supplementary-PDF-page")
        else:
            anchor=src["reference_id"]
            entry.update(analysis_role="Bibliographic method attribution" if pid=="P002" else "Human mitochondrial haplogroup assignment",
                         evidence_section=src["section"],evidence_paragraph_index=src["primary_index"],evidence_paragraph_sha256=src["paragraph_sha256"],
                         evidence_selection="individually-reviewed-paragraph",matched_text=("Haplogrep" if pid=="P045" else "HaploGrep" if pid=="P002" else "HaploGrep2"),
                         evidence_locator="https://pmc.ncbi.nlm.nih.gov/articles/"+paper["pmcid"]+"/#"+anchor)
            if "reporting_summary" in src:
                extra=src["reporting_summary"]
                entry["source_role_qualification"]["supporting_locator"]=extra["source_url"]+"#page="+str(extra["physical_page"])
        version=src.get("reported_version")
        # Preserve the order of older reviewed records, including manually appended tools.
        position=next((i for i,r in enumerate(paper["tools"]) if r["tool_id"]>"haplogrep2"),len(paper["tools"]))
        paper["tools"].insert(position,dict(entry,tool="HaploGrep 2",review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                                            version_reported_near_name=version))
        ledger["reviews"].append(dict(entry,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=version))


def verify_controls():
    build=read("BUILD.json")
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and set(build["packaged_commands"])==set(COMMANDS),
            "Qualified release or command differs")
    for name,digest in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==digest,"Source revision differs: "+name)
    diag=read("ADAPTER-DIAGNOSTICS.json")
    require(diag["producer_sha256"]==build["jar_sha256"] and diag["all_reports_byte_identical"] and
            diag["all_original_inputs_and_engines_unchanged"],"Original adapter controls differ")
    require(len(diag["positive"])==8 and {r["release"] for r in diag["positive"]}=={"2.1.16","2.1.25","2.4.0"} and
            all(r["complete_report_identical"] for r in diag["positive"]),"Three-release original reports differ")
    require(len(diag["diagnostics"])==14 and all(r["exit_code"] in (2,3) and r["scientific_reports"]==0 and
            r["diagnostic_verified"] for r in diag["diagnostics"]),"Original diagnostic behavior differs")
    original=read("ORIGINAL-COMPARISON.json")
    require(original["status"]=="PASS" and original["jar_sha256"]==build["jar_sha256"] and
            set(original["releases"])=={"2.1.16","2.1.25","2.4.0"}, "Complete original comparison is incomplete")
    for release,control in original["releases"].items():
        cases=control["cases"]
        for name,expected in (("phase1_build15",1074),("phase1_build17",1074),("build17_reference_profiles",5435)):
            require(cases[name]["rows"]==expected and cases[name]["ordered_report_bytes_equal"], "Genuine source profiles differ in "+name)
        for name,case in cases.items():
            if case.get("original_console_rejected_option"):
                require(release=="2.1.16" and case["native_exit_code"]==2 and case["no_fabricated_rows"], "Unsupported options require a diagnostic")
            else:
                require(case["ordered_report_bytes_equal"] and case["table_fields_equal"],"Full classifier output differs: "+name)
    reports=[r for v in original["releases"].values() for r in v["cases"].values() if r.get("ordered_report_bytes_equal")]
    require(len(reports)==29 and sum(r["rows"] for r in reports)==29225 and
            sum(r["rows"]*len(r["fields"]) for r in reports)==136420, "Complete direct release comparisons differ")
    external=read("ORIGINAL-PUBLISHED-DATA.json")
    require(external["status"]=="PASS" and external["official_and_example_decompressed_byte_identical"],"Independent original archives differ")
    require(set(external["supplemented_builds"])=={"16","17"} and set(external["independent_cohort"])=={"15","17"} and
            all(r["shared_sample_identifiers"]==772 for r in external["independent_cohort"].values()),"Method-paper or independent cohort coverage differs")
    for tree,first,ties,quality in (("16",80,79,19),("17",67,None,9)):
        result=external["supplemented_builds"][tree]
        metrics=result["paper_metric_comparisons"].values()
        require(sum(r["first_is_published_candidate"] for r in metrics)==first and
                (ties is None or sum(r["all_tied_candidates_exact"] for r in metrics)==ties) and
                result["paper_qualities_within_printed_rounding"]==quality, "Published reference metrics differ on tree "+tree)
    for tree,exact in (("15",454),("17",336)):
        result=external["independent_cohort"][tree]["shared_by_comparison"]
        require(result["exact_literal"]==exact and result["publication_explicit_no_call"]==101 and sum(result.values())==772,
                "Independent human study comparability differs on tree "+tree)
    inputs=read("REFERENCES.json")
    require(inputs["status"]=="PASS" and len(inputs["objects"])==19 and inputs["original_bytes"]==25265189 and all(r["full_generation_readback_verified"] and r["generation"] for r in inputs["objects"]),
            "Original software and published source recovery is incomplete")
    study_sources=read("STUDY-SOURCES.json")
    sequences=study_sources["P071"]["sources"]
    alignments=study_sources["P045"]["inputs"]
    require(len({r["accession"] for r in sequences})==len(sequences)==205 and
            Counter(r["source"] for r in sequences)=={"GenBase":33,"GWH":172} and
            all(r["bytes"] and r["length"] and r["sha256"] and r["normalized_sequence_sha256"] for r in sequences),
            "Public Shimao mitochondrial sequence set differs")
    require(len(alignments)==6 and all(r["archive_bam_md5"] and r["archive_index_md5"] and r["archive_bam_bytes"] and r["index_bytes"] for r in alignments)
            and study_sources["P045"]["mitochondrial_reads_from_selected_libraries"]==994971,
            "Six original southern African indexed alignment sources differ")
    study=read("STUDY-COMPARISON.json")
    require(study["status"]=="PASS" and study["producer_sha256"]==build["jar_sha256"],"The study comparison used a different producer")
    south=study["P045"]
    require(south["study_rows"]==28 and south["public_indexed_bams"]==6 and set(south["comparisons"])=={"primary","sensitivity"} and
            all(x["agreement"]["compared"]==x["agreement"]["exact"]==6 and x["direct_and_packaged_byte_identical"] for x in south["comparisons"].values()),
            "P045 published versus independently reconstructed calls differ")
    china=study["P071"]
    require(china["study_rows"]==207 and china["study_rows_with_reported_call"]==206 and china["accessions"]==205 and
            china["unambiguous_matches"]==204 and china["unmatched_current_rows"]==3,
            "P071 released sequence/worksheet linkage differs")
    for release,expected in (("2.1.16",184),("2.1.25",184),("2.4.0",185)):
        compare=china["comparisons"][release]
        require(compare["direct_and_packaged_byte_identical"] and compare["classification_rows"]==205 and
                compare["study"]["compared"]==204 and compare["study"]["exact"]==expected and
                compare["Xue_2022_source_table"]["compared"]==172 and compare["Xue_2022_source_table"]["exact"]==162,
                "P071 or independent earlier publication comparison differs for "+release)
    armenia=read("ARMENIAN-DEPOSIT.json")
    require(len(armenia["files"])==3 and all(r["mitochondrial_loci"]==0 for r in armenia["files"]),
            "P180 Figshare availability statement differs from complete VCF and BIM coordinate checks")
    comparators=read("ARMENIAN-STUDY.json")
    require(comparators["producer_sha256"]==build["jar_sha256"] and comparators["newly_sequenced"]==34 and
            comparators["published_wgs_rows"]==36 and comparators["public_wgs_comparators_reanalysed"]==2 and
            len(comparators["comparisons"])==6 and all(r["subjects"]==r["exact_label_matches"]==2 and r["direct_packaged_identical"]
            for r in comparators["comparisons"]), "Previously published P180 genomes or study provenance differ")
    refs=read("STUDY-WORKBOOK-REFERENCES.json")
    require(refs["status"]=="PASS" and len(refs["objects"])==7 and refs["bytes"]==14893683 and
            all(obj["full_generation_readback_verified"] and obj["generation"] for obj in refs["objects"]),
            "Published workbook and supplement generations require full readback")
    scan=read("SUPPLEMENT-SCREEN.json")
    require(scan["pages"]==444 and scan["optical_pages"]==24 and len(scan["documents"])==14,"Public supplement scope differs")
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


def transition(cache,sources):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Prior catalog differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache,sources)
    require(record==read("SOURCE-ROLES.json") and set(record["reviewed_roles"])==set(METHODS),"Original article or supplement roles differ")
    scope=qualify()
    require(all(r["id"]!="haplogrep2" for r in [*inventory,*registry]),"HaploGrep 2 already in the baseline")
    paper_uses(papers,ledger,record)
    provider=dict(id="haplogrep2",name="HaploGrep 2",pattern=r"(?i:(?<![a-z0-9_])haplo[\s_-]*grep(?:[\s_-]*2)?(?![a-z_]|[\s_-]*v?(?:ersion\s*)?3\b))",
                  role="Human mitochondrial haplogroup classification",current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    registry.append(provider)
    item=dict(provider,papers=sorted(METHODS),paper_count=len(METHODS),implementation_status=STATUS,implementation_source=ENTRY,
              implementation_scope=DETAIL,validation_note=ACTION,public_commands=COMMANDS,native_commands=[],upstream_commands=COMMANDS,
              public_CLI_available=True,global_CLI_dispatch_available=True,current_qualification=SCOPE,source_role_qualification=SOURCE,
              paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    inventory.append(item)
    n=totals()
    counts=Counter(r["implementation_status"] for r in inventory)
    observed=sum(len(p["tools"]) for p in papers)
    summary.update(current_effective_registry=REGISTRY,haplogrep2_scope=SCOPE,implementation_status_counts=dict(counts),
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
        require(old==[r for r in current if r[key]!="haplogrep2"],"Unrelated catalog record changed")
    stripped=[dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="haplogrep2"]) for p in papers]
    require(stripped==json.loads(before[META[0]]),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="unlisted",reviewed_papers=sorted(METHODS),
                 new_observations=len(METHODS),biological_studies=record["biological_studies"],bibliographic_method_attribution_only=["P002"],
                 implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    note=DETAIL+" "+" ".join(pid+" — "+notes for pid,notes in NOTES.items())
    notice=("HaploGrep 2 human mitochondrial haplogroup classification",census,note,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,METHODS)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--study-sources",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    missing=[f for f in EVIDENCE if not (ROOT/DIR/f).is_file()]
    if missing:parser.exit(3,"SKIP3. Complete qualification for "+", ".join(missing)+"\n")
    before,after=transition(args.xml_cache,args.study_sources)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
