"""Admit the source-qualified Cartesian ggplot2 family against a fixed predecessor."""
import argparse
from collections import Counter
import hashlib
import json

import temr_companions_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
BASE = "3a52d5aa2fc927e32bdc8b3b8faa846fe291e314"
PACKAGE = "2333b822b5800e08ef420f5e22822c347d3b56f9"
FIRST_PACKAGE = "880c7cd53355ed1b67fc928f18eec73be90434c3"
FIRST_STUDY = "477bab542aa2a2302f6166b4da6a6e5c6d03b626"
STUDY = "6a2756f36246cc5ddf308ad3f1cc4ae714a474dd"
DIR = "docs/literature/ggplot2/"
REGISTRY, SCOPE, ROLES = (DIR+n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "STUDY-ROLES.json"))
TOOL = "ggplot2"
ENTRY = "src/main/java/org/jlinalg/cli/Ggplot2Cli.java"
NATIVE, UPSTREAM = ["ggplot2 render"], ["ggplot2 render-original"]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
DETAIL = ("Native Java renders Cartesian point, line, step, tile, box, violin and density layers. "
          "The separate adapter runs original ggplot2, including supported multilayer figures. Both routes count as one scoped family.")
COUNTS = ("Of 37 studies with visualization roles, 19 have a recognizable geometry in the reviewed evidence and 18 describe visualization "
          "more broadly. Four additional papers only list the package. P220 cites survminer.")
QUALIFIED = ("The published study checks cover selected retinal tiles, cancer-genome points and profiles, splicing-QTL stacked counts and schizophrenia CNV boxplots. "
             "One precision–recall plot uses simulations.")
ACTION = ("Preserve source factor levels, axis transformations, groups and versions. Check WARNINGS.md, layer.tsv, outliers.tsv and panels.tsv "
          "for omitted data or changed geometry. If a required R/ggplot2 installation is missing (SKIP3), supply its paths or install where permitted. "
          "Correct invalid inputs or mappings (FAIL2) and rerun in a new directory.")
GUIDE, NOTICE = "literature/ggplot2/NATIVE.md", "ggplot2-notice"


def totals():
    n = previous.totals()
    return dict(n, scoped_families=n["scoped_families"]+1, native=n["native"]+1, missing_labels=n["missing_labels"]-1)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def handover(raw):
    blocks = raw.decode().split("\n\n")
    for old,new in [("**403 tool families**","**404 tool families**"),("153 native","154 native"),
                    ("176 missing labels","175 missing labels"),("temr/COMPANION-REGISTRY.json","ggplot2/REGISTRY.json")]:
        require(blocks[1].count(old)==1, "Unexpected handover census")
        blocks[1] = blocks[1].replace(old,new)
    q, = [i for i,s in enumerate(blocks) if s.startswith("**Next implementation priority is ggplot2.")]
    tail = blocks[q].split("MaxQuant (six papers)",1)[1]
    blocks[q] = ("**Next implementation priority is MendelianRandomization.** Three studies document uses, including the correlated-instrument "
                 "analysis in P239 and the P177 simulation comparator. Establish operations for the single package declarations "
                 "of plinkbinr and ieugwasr. [Companion roles](temr/COMPANION-TOOLS.md). MaxQuant (six papers)"+tail)
    eta, = [i for i,s in enumerate(blocks) if s.startswith("**Estimated time for the remaining 176")]
    blocks[eta] = blocks[eta].replace("176","175").replace("1.7–5.9","1.7–5.8")
    new = [DETAIL+" "+COUNTS+" [Commands](ggplot2/NATIVE.md) · [Paper roles](ggplot2/PAPERS.md)",
           QUALIFIED+" The retina comparison uses six human rows of a larger species panel. Released cancer-profile distances are in kbp despite "
           "a bp axis label. P073 public workbook counts differ from the printed points in all 19 cell types. P114 printed P-values agree with rank-sum tests while its caption names a t-test. [Measured figures](ggplot2/PAPERS.md) · "
           "[Published count and boxplot checks](ggplot2/PUBLIC-FIGURES.md)", ACTION+" [Original runtime](ggplot2/ORIGINAL.md)"]
    return "\n\n".join(blocks[:2]+new+blocks[2:]).encode()


def evidence(package, study, preview):
    build_raw = previous.raw_git(package, DIR+"BUILD.json")
    build = json.loads(build_raw)
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and build["java_release"]==17 and
            set(build["public_commands"])==set(PUBLIC) and build["total_tests"]>=11, "Package checks changed")
    for path,h in build["source_sha256_lf"].items():
        require(sha(previous.raw_git(package,path).replace(b"\r\n",b"\n"))==h,"Packaged source differs: "+path)
    hashes = {}
    def report(name):
        raw=(ROOT/DIR/name).read_bytes() if preview else previous.raw_git(study,DIR+name)
        hashes[name]=sha(raw)
        return json.loads(raw) if name.endswith(".json") else raw
    roles = report("STUDY-ROLES.json")
    require((roles["direct_visualization"],roles["named_without_plot"],roles["citation_only_uncredited"],
             roles["papers_with_explicit_geometry_in_this_review"],roles["direct_visualization_without_specific_geometry"])
            ==(37,4,1,19,18), "Source census changed")
    refs=report("STUDY-REFERENCES.json")
    require(refs["complete_exact_generation_readback"] and len(refs["members"])==5,"Figure data lack verified copies")
    for name in ("PAPERS.md","PUBLIC-FIGURES.md","PUBLIC-FIGURE-COMPARISON.json","PUBLIC-FIGURE-READBACK.json","NATIVE.md","ORIGINAL.md"):
        report(name)
    if not preview:
        source=report("PUBLIC-FIGURE-COMPARISON.json")
        q=source["P073"]
        require((q["distinct_workbook_cell_genes"],q["supplement_total"],q["figure_total"])==(11480,10717,12154),
                "P073 source/count comparison changed")
        for name in ("PUBLIC-FIGURES-FINAL-342.json","PUBLIC-FIGURES-FINAL-403.json"):
            ref=report(name)
            require(ref["status"]=="PASS" and ref["jar_sha256"]==build["jar_sha256"] and len(ref["comparisons"])==6,
                    "Published clinical figure checks differ: "+name)
            c=ref["comparisons"]
            for mode,n_rows in (("p073-figure-compound",107),("p073-workbook-compound",106)):
                require(c[mode]["secondary_axis"]["ticks"]==6 and c[mode]["palette_rows_compared"]==n_rows,
                        "Final P073 axis or mapped fills differ")
        numeric_fields=0
        for name in ("FINAL-ORIGINAL-342.json","FINAL-ORIGINAL-403.json","FINAL-ORIGINAL-WINDOWS.json"):
            r=report(name)
            require(r["jar_sha256"]==build["jar_sha256"] and r["cases_passed"]==16 and r["source_rows"]==1384,
                    "Final original package qualification changed")
            numeric_fields+=sum(t["fields"] for case in r["cases"].values() for t in case["tables"])
        require(numeric_fields==249365,"Final original named field count differs")
        diagnostics=report("FINAL-ORIGINAL-DIAGNOSTICS.json")
        require(diagnostics["jar_sha256"]==build["jar_sha256"] and len(diagnostics["cases"])==12,"Failure and skip cases differ")
        prior_build=json.loads(previous.raw_git(FIRST_PACKAGE,DIR+"BUILD.json"))
        historical=report("STUDY-FIGURES.json")
        require(historical["jar_sha256"]==prior_build["jar_sha256"] and hashes["STUDY-FIGURES.json"]==
                sha(previous.raw_git(FIRST_STUDY,DIR+"STUDY-FIGURES.json")),"Historical figure checks changed")
        for name in ("ORIGINAL-342.json","ORIGINAL-403.json","ORIGINAL-WINDOWS.json"):
            ref=report(name)
            require(ref["cases_passed"]==14 and ref["source_rows"]==1384 and ref["jar_sha256"]==prior_build["jar_sha256"],
                    "Upstream release checks differ: "+name)
        for name in ("ORIGINAL-DIAGNOSTICS.json","ORIGINAL-REFERENCE.json","ORIGINAL-INSTALLATION.json",
                     "PUBLIC-FIGURE-REFERENCES.json","P073-PLOTTED-COUNTS.tsv","P114-PLOTTED-HINGES.tsv","P114-TEST-COMPARISON.tsv"):
            report(name)
        fit=report("STUDY-FIGURES-FINAL.json")
        require(fit["previous_jar_sha256"]==prior_build["jar_sha256"] and
                (fit["raw_log1p"]["source_workbook_rows"],fit["raw_log1p"]["x_zero"],fit["raw_log1p"]["y_zero"])==(1015,79,81)
                and fit["harmonized_tsv_sha256"]==historical["harmonized_tsv_sha256"],"Raw-count release check changed")
        dom=report("STUDY-LOG1P-DOMAIN.json")
        require(dom["jar_sha256"]==build["jar_sha256"] and set(dom["runs"])=={"3.4.2","4.0.3"},"Transform domain controls differ")
        native=report("NATIVE-COMPARISON.json")
        require(native["jar_sha256"]==build["jar_sha256"] and native["status"]=="PASS" and len(native["cases"])==20,
                "Native numerical controls changed")
        cases=native["cases"].values()
        require(sum(x["rows"] for x in cases)==6480 and sum(x["compared_numeric_and_palette_fields"] for x in cases)==51158 and
                sum(x["compared_ordered_outliers"] for x in cases)==8 and max(x["maximum_scaled_error"] for x in cases)<2e-14,
                "Native numerical coverage changed")
        import csv
        pixels=list(csv.DictReader(report("NATIVE-RASTER.tsv").decode().splitlines(),delimiter="\t"))
        require(len(pixels)==20 and sum(int(x["visible_locations"]) for x in pixels)==644 and
                all(x["visible_locations"]==x["expected_locations"] for x in pixels),"Expected chart marks are absent")
        require(fit["status"]=="PASS" and fit["jar_sha256"]==build["jar_sha256"] and set(fit["releases"])=={"3.4.2","4.0.3"},
                "Final package condition changed")
        for v,rec in fit["releases"].items():
            for engine,length in (("render",5),("render-original",6)):
                require(len(rec[engine])==length and rec[engine]["p064-2a"]["rows"]==240 and
                        rec[engine]["p129-1c"]["rows"]==1015 and rec[engine]["p129-2c"]["rows"]==400,
                        "Studied plot counts differ for "+v+"/"+engine)
    return dict(evidence_commit=package,evidence_sha256={"BUILD.json":sha(build_raw)},package_sha256=build["jar_sha256"],
                study_evidence=dict(evidence_commit=study,evidence_sha256=hashes),public_commands=PUBLIC,
                native_commands=NATIVE,upstream_commands=UPSTREAM), roles


def transition(package, study, preview=False):
    require(preview or (package and study and all(len(s)==40 for s in (package,study))),"Supply immutable package and study commits")
    before={p:previous.raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Incorrect predecessor counts")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scope,roles=evidence(package,study,preview)
    item, = [x for x in tools if x["id"]==TOOL]
    provider, = [x for x in registry if x["id"]==TOOL]
    observed={r["paper"]:r for r in roles["rows"] if r["source_disposition"]!="another_package_citation_only"}
    require(set(item["papers"])==set(observed) and len(observed)==41 and item["implementation_status"]==
            provider["current_coverage"]=="missing","Predecessor ggplot2 census changed")
    methods={}
    notes={}
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in observed:
            continue
        use, = [x for x in paper["tools"] if x["tool_id"]==TOOL]
        review, = [x for x in ledger["reviews"] if x["pmcid"]==paper["pmcid"] and x["tool_id"]==TOOL]
        row=observed[pid]
        require(row["catalog_evidence_sha256"]==review["evidence_paragraph_sha256"]==use["evidence_paragraph_sha256"],
                "Primary source mismatch for "+pid)
        if row["source_disposition"]=="package_list_only":
            note="Package declaration; the authors identify no specific ggplot2 figure for execution credit."
        elif pid in ("P064","P129"):
            note="Selected author-sourced plot layers qualified. See the study comparison for source rows, transformations and limits."
        elif pid=="P073":
            note="Fig. 3a stacked proportions and count overlay checked. Workbook, supplementary table and plotted sGene totals differ."
        elif pid=="P114":
            note="CNV boxplot hinges checked. Both printed P-values agree with a rank-sum test although the caption names a t-test; the authors’ testing command is unresolved."
        else:
            note="Source-attributed visualization; a matching numerical study-figure comparison is pending."
        notes[pid]=note
        for target in (use,review):
            target.update(implementation_scope_note=note)
            target["source_role_qualification"].update(geometry_review=ROLES,source_geometry=row["geometry"])
        methods[pid]={"use_summary":use["use_summary"],"primary":{"section":use["evidence_section"]}}
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                validation_note=ACTION,study_validation_note=QUALIFIED,current_documentation="docs/"+GUIDE,public_commands=PUBLIC,
                native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,public_CLI_available=True,
                project_adapter_available=True,global_CLI_dispatch_available=True,source_role_qualification=ROLES,
                source_roles_reviewed=41,paper_role_coverage=notes,new_scoped_integration_credit=1,
                new_native_family_credit=1,new_upstream_family_credit=0)
    counts=Counter(t["implementation_status"] for t in tools)
    n=totals()
    summary.update(current_effective_registry=REGISTRY,ggplot2_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                                including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    correction=reconcile_named_coverage(tools,registry)
    require(not any(correction["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Final census changed")
    original_papers=json.loads(before[META[0]])
    original_tools=json.loads(before[META[1]])
    original_reviews=json.loads(before[META[7]])["reviews"]
    original_registry=json.loads(before[previous.REGISTRY])
    for rows,old,key in [(tools,original_tools,"id"),(registry,original_registry,"id"),(ledger["reviews"],original_reviews,"tool_id")]:
        require([r for r in rows if r[key]!=TOOL]==[r for r in old if r[key]!=TOOL],"Unrelated tool or observation changed")
    def strip_ggplot2(rows):
        return [dict(r,tools=[u for u in r["tools"] if u["tool_id"]!=TOOL]) for r in rows]
    require(strip_ggplot2(papers)==strip_ggplot2(original_papers),"Unrelated paper content changed")
    require(next(r for r in papers if r["paper_id"]=="P181")==next(r for r in original_papers if r["paper_id"]=="P181"),
            "P181 must remain intact")
    scope.update(first_package_commit=FIRST_PACKAGE,first_study_commit=FIRST_STUDY,counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=sorted(observed),
                 new_observations=0,direct_visualizations=37,identified_geometry=19,other_visualizations=18,
                 package_declarations=4,citation_only_uncredited=["P220"],paper_notes=notes,implementation_scope=DETAIL,
                 required_actions=ACTION,covered_families=[TOOL],qualified_family_credit=1,new_native_family_credit=1,
                 new_upstream_family_credit=0,missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after={p:previous.encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    headline="250 papers · 600 named tools · 404 validated families (154 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 175 missing labels"
    notice=("ggplot2 graphics for human omics and GWAS figures",headline,DETAIL+" "+COUNTS+" "+QUALIFIED,ACTION,GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,methods)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--package",default=PACKAGE)
    p.add_argument("--study",default=STUDY)
    group=p.add_mutually_exclusive_group()
    group.add_argument("--preview",action="store_true",help="Check the transition in memory before publication")
    group.add_argument("--plan",action="store_true",help="Check the frozen evidence transition in memory")
    group.add_argument("--apply",action="store_true")
    a=p.parse_args()
    before,after=transition(a.package,a.study,a.preview)
    if not a.preview and not a.plan:
        update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
