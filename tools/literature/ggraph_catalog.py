"""Qualify ggraph 2.1.0 geometry and its applied roles in the fixed 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import snpad_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from ggraph.study_sources import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="66134e0f659bdc4d1fae42705a646d0a934f115c"
DIR="docs/literature/ggraph/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/ggraph/WORKFLOW.md","src/main/java/org/jlinalg/cli/GgraphCli.java"
TOOL,NOTICE="ggraph","ggraph-notice"
NATIVE=["ggraph "+op for op in ("layout","edge-paths","gradient","style-regulatory")]
UPSTREAM=["ggraph render-original"]
COMMANDS=NATIVE+UPSTREAM
EVIDENCE=["PAPERS-SOURCE-ROLES.json","BUILD.json","NATIVE-COMPARISON.json","ORIGINAL-RUNTIME.json",
          "ORIGINAL-conda-linux-64.tsv","ORIGINAL-DIAGNOSTICS.json","AESTHETIC-COMPARISON.json",
          "ORIGINAL-REFERENCES.json","ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json","STUDY-RASTER-REPEAT.json","STUDY-REFERENCES.json"]
DETAIL=("Native Java computes ordered linear and seeded Fruchterman–Reingold layouts, directed Bézier arcs and straight links. "
        "It interpolates colour scales and assembles the liver regulatory-network attributes. "
        "The original ggraph 2.1.0 renderer produces figures and plot-layer data from ordered graph tables.")
ACTION=("Keep the vertex order used for linear arcs. Supply a seed for reproducible force-directed coordinates and use explicit "
        "attraction weights only when used by the source. P100 uses regulatory importance for edge width. "
        "Use the original R renderer for device-space caps, arrowheads and repelled labels. SKIP3 identifies a missing input or runtime. "
        "For FAIL2 inspect graph endpoints, aesthetic columns and the original R diagnostic, then use a fresh output directory.")
METHODS={
    "P032":("Drew five directed networks among differentially expressed human T-cell genes using a linear layout and curved edges.","Directed human T-cell network visualization"),
    "P100":("Drew the human liver regulatory network using a Fruchterman–Reingold layout and links with widths mapped to regulatory importance.","Human liver regulatory-network visualization")}
PAPER_NOTES={"P032":"All five Figure 3b/c and 4d arc panels matched the direct R rasters on the workbook inputs. The 45 printed node centres agreed with the linear positions within 0.0058 PDF point. Source widths include missing and infinite values.",
             "P100":"The released Figure 4d workbook gives 325 directed links across 197 vertices. The published vector graphic contains 450 links and 313 vertices. Starting from the printed endpoints, all 45,000 path points agreed within 0.01 PDF point. The notebook omits the historical layout seed. Fixed-seed renders differ in repelled text placement, while all 2,250,000 pixels of the node and edge marks agree when text is omitted."}
PRIORITY=("**Prioritize Stereo-seq Analysis Workflow for human spatial transcriptomics next.** P094 used SAW to map, count and segment human facial tissue. "
          "P117 names SAW 7.0.0 for adrenal tissue and used GRCh38 tissue and cell-bin GEFs. Start with the released workflow and the authors’ mouse kidney control on 7.0.1. "
          "Check chip masks, staining inputs and exact 7.0.0 runtime availability before claiming a paper-level replay. "
          "[P094](https://doi.org/10.1038/s41588-026-02748-y) · [P117](https://doi.org/10.1038/s41588-026-02737-1) · [SAW v7.0 source and controls](https://github.com/STOmics/SAW/tree/v7.0)")


def raw_git(commit,path):
    return subprocess.check_output(["git","cat-file","blob",commit+":"+path],cwd=ROOT)


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def totals():
    old=prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,native=old["native"]+1,missing_labels=old["missing_labels"]-1)


def source_record(cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(raw_git(BASE,META[0])))
    record=audit(cache)
    require(record==read("PAPERS-SOURCE-ROLES.json") and record["articles_checked"]==250
            and set(record["applied"])==set(METHODS) and all(v["version"]=="2.1.0" for v in record["applied"].values()),
            "Require both original ggraph roles and complete corpus verification")
    return record


def check_build():
    b=read("BUILD.json")
    require(b["status"]=="PASS" and not b["hosted_actions_used"] and b["tested_implementation_commit"]=="cef14749f92afcf5c4512234070b70e4f2b30868"
            and b["jar_sha256"]=="d0ba185688eac3ea027c44bf8de052fb0b4393ad51aa897968aa4f45d03d19aa" and b["jar_bytes"]==251101691,
            "Require a local production package with its full digest")
    require(set(b["packaged_commands"])=={x.split()[1] for x in COMMANDS},"All five normal operations must be packaged")
    tests=b["unit_and_regression_test_counts"]
    require(tests["org.jlinalg.cli.GgraphNativeTest"]>=4 and tests["org.jlinalg.cli.GgraphWorkflowTest"]==4 and len(b["verified_packaged_entries"])==14 and len(b["windows_checks"])==7,
            "Missing focused native or command regressions")
    commit=b["tested_implementation_commit"]
    java=["GgraphNative","GgraphNativeLayout","GgraphNativePaths","GgraphGradient","GgraphRegulatory","GgraphOriginal","GgraphCli","JLinAlgCli"]
    entries=b["verified_packaged_entries"]
    resources=[k for k in entries if k.startswith("org/jlinalg/ggraph/")]
    names=["src/main/java/org/jlinalg/cli/"+k+".java" for k in java]+["src/main/resources/"+k for k in resources]
    names+=["src/test/java/org/jlinalg/cli/"+k.rsplit(".",1)[-1]+".java" for k in tests]
    hashes={k:sha(raw_git(commit,k)) for k in names}
    require(resources and all("org/jlinalg/cli/"+k+".class" in entries for k in java)
            and all(entries[r]==hashes["src/main/resources/"+r] for r in resources),"Package content differs from its immutable source")
    return b,hashes


def check_native(producer):
    r=read("NATIVE-COMPARISON.json")
    require(r["jar_sha256"]==producer and r["status"]=="PASS" and (r["ggraph_version"],r["igraph_version"])==("2.1.0","2.0.3"),
            "Native graph checks must use the original release and production artifact")
    counts={"highschool-arc":(70,506,50600),"highschool-fr":(70,506,50600),"weighted-fr":(5,8,91),
            "folded-arc":(5,8,138),"link0":(5,8,16)}
    require(set(r["cases"])==set(counts),"Missing native geometry control")
    for case,values in counts.items():
        record=r["cases"][case]
        require(tuple(record[k]["rows"] for k in ("nodes","edges","paths"))==values and
                all(e["all_fields_within_tolerance"] and e["max_abs_error"]<=1e-10 for e in record.values()),
                "Native geometry differs in "+case)
    require(r["cases"]["highschool-arc"]["controls"]["rows"]==2024,"Check all original cubic control points")
    return {case:{name:row["rows"] for name,row in checks.items()} for case,checks in r["cases"].items()}


def qualify():
    b,hashes=check_build()
    producer=b["jar_sha256"]
    native=check_native(producer)
    r=read("ORIGINAL-COMPARISON.json")
    require(r["status"]=="PASS" and r["jar_sha256"]==producer,"Original program or figure comparison failed")
    expected={"linear_arc","linear_arc_assay","fr_links","manual_links","manual_arcs","basic_linear_arcs","basic_fr_links","basic_manual_links"}
    require(set(r["cases"])==expected,"Missing original ggraph render profile")
    for name,case in r["cases"].items():
        require(case["direct_exit"]==case["packaged_exit"]==0 and case["figure"]["different_pixels"]==0
                and all(d["equal"] for d in case["tables"].values()),"Incomplete original layer or rendered data in "+name)
    pixels=sum(c["figure"]["pixels"] for c in r["cases"].values())
    fields=sum(t["cells"] for c in r["cases"].values() for t in c["tables"].values())
    require(pixels==3428352 and fields==4465120,"Original figure dimensions or layer fields changed")
    runtime=read("ORIGINAL-RUNTIME.json")
    require(runtime["status"]=="PASS" and runtime["cran_version"]=="2.1.0" and runtime["locked_packages"]==144
            and runtime["new_prefix_restored_and_inventories_equal"] and runtime["installed_fixture_identical_to_original_cran_rda_in_both_prefixes"]
            and runtime["fixture_sha256"]==r["fixture_sha256"] and runtime["lock_sha256"]==sha((ROOT/DIR/runtime["lock_name"]).read_bytes()),
            "Require restored original R package inventory and released graph data")
    original_refs=read("ORIGINAL-REFERENCES.json")
    obj,=original_refs["objects"]
    require(obj["full_generation_readback_verified"] and obj["generation"] and obj["bytes"]==3172456 and
            obj["sha256"]==runtime["source_sha256"]=="686fdb22dc4f613273fb755ec42399a208b4d10348eecd1a217afd4612245c1f",
            "Original ggraph package and its reference restore differ")
    d=read("ORIGINAL-DIAGNOSTICS.json")
    failed,missing=(d["cases"][k] for k in ("literal_ggraph_graphics_error","missing_selected_runtime"))
    require(d["status"]=="PASS" and d["jar_sha256"]==producer and failed["same_upstream_colour_error"]
            and (failed["direct_exit"],failed["packaged_exit"],missing["packaged_exit"])==(1,2,3)
            and all(c["diagnostic_present"] and c["scientific_products"]==0 for c in (failed,missing)),
            "Render failure or missing runtime diagnostic changed")
    aes=read("AESTHETIC-COMPARISON.json")
    style=aes["regulatory_case"]
    require(aes["status"]=="PASS" and aes["jar_sha256"]==producer and all(c["matched"]==c["rows"] for c in aes["colour_cases"])
            and sum(c["matched"] for c in aes["colour_cases"])==40045 and (style["ordered_nodes"],style["edges"])==(33,44)
            and style["all_categorical_aesthetics_equal"] and style["labels_equal"],"Colour scale or tied regulatory styling changed")
    refs=read("STUDY-REFERENCES.json")
    sourced=[*refs["original_graph_sources"],*refs["original_paper_pdfs"]]
    require(refs["status"]=="PASS" and len(sourced)==8 and all(x["full_generation_readback_verified"] and x["generation"] and len(x["sha256"])==64 for x in sourced),
            "Require the complete immutable articles and graphs")
    study=read("STUDY-COMPARISON.json")
    require(study["status"]=="PASS" and study["jar_sha256"]==producer and len(study["panels"])==6,
            "Require all six actual graph panels")
    panels={p["panel"]:p for p in study["panels"]}
    inputs={"P032-fig3-panel1":(12,22,1600),"P032-fig3-panel2":(9,20,1400),
            "P032-fig4-panel1":(8,13,1200),"P032-fig4-panel2":(8,14,1200),"P032-fig4-panel3":(8,14,1200),
            "P100-fig4d":(197,325,32500)}
    require(set(panels)==set(inputs),"Missing a paper-specific graph")
    for name,(vertices,edges,path_rows) in inputs.items():
        panel=panels[name]
        require(panel["passed"] and (panel["nodes"],panel["edges"])==(vertices,edges) and panel["layout"]["passed"]
                and panel["layout"]["source_rows"]==vertices and panel["native_paths"]["source_rows"]==path_rows
                and panel["native_paths"]["passed"] and panel["native_paths_on_original_coordinates"]["passed"]
                and all(c["passed"] for c in panel["original_layers"].values()) and panel["png"]["both_nonblank"],
                "Original rendered layers or native geometry disagree: "+name)
        if name.startswith("P032"):
            require(panel["png"]["pixel_identical"] and panel["native_gradient"]["passed"],"A P032 raster or gradient changed")
    printed=study["published_figures"]
    require(sum(p["published_marker_centres"] for p in printed["P032"])==45 and
            all(p["all_node_fills_match"] and p["max_axis_registration_error_points"]<.0058 for p in printed["P032"]),
            "Check all 45 printed P032 node fills and positions")
    liver=printed["P100"]
    require((liver["printed_vertices"],liver["printed_edges"],liver["worksheet_vertices"],liver["worksheet_edges"])==(313,450,197,325)
            and liver["published_source_outdegrees"]==[50]*9 and not liver["historical_layout_seed_recovered"]
            and liver["max_endpoint_to_circle_centre_points"]<.00337 and panels["P100-fig4d"]["native_vertex_styles"]["passed"]
            and panels["P100-fig4d"]["native_ranked_edges"]["passed"],"Omitted P100 vector/workbook or seed discrepancy")
    replay=study["p100_published_path_replay"]
    require(replay["path_points"]==45000 and replay["ordered_edge_and_point_identifiers_exact"] and replay["over_tolerance"]==0
            and replay["passed"] and replay["tolerance_pdf_points"]==.01,"Verify all 45,000 printed P100 path coordinates")
    repeat=read("STUDY-RASTER-REPEAT.json")
    require(repeat["passed"] and repeat["jar_sha256"]==producer and repeat["max_time_seconds"]==.5
            and len(repeat["fixed_seed_pairs"])==6 and all(c["all_four_source_layer_tables_equal"] and c["pixels_different"]>0
            for c in repeat["fixed_seed_pairs"].values()),"Check fixed-seed label repulsion in original and packaged R")
    marks=repeat["node_and_edge_marks_with_text_omitted"]
    require(marks["width"]*marks["height"]==2250000 and marks["both_nonblank"] and marks["pixels_different"]==0,
            "Paper figure marks must agree independently of repelled text")
    require(all((ROOT/DIR/k).is_file() for k in ("PAPERS.md","NATIVE.md","WORKFLOW.md")),"Missing qualification guides")
    return dict(jar_sha256=producer,jar_bytes=b["jar_bytes"],source_commit=b["tested_implementation_commit"],source_sha256=hashes,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,native_controls=native,
                original_figures=len(r["cases"]),paper_graphs=inputs,p100_printed_geometry=replay,original_fields=fields,original_pixels=pixels,verified_colour_outcomes=40045,study_reference_bytes=sum(x["bytes"] for x in sourced),
                evidence_sha256={k:sha((ROOT/DIR/k).read_bytes()) for k in EVIDENCE})



def handover(raw):
    heading,intro,*sections=raw.decode().split("\n\n")
    for template,key in (("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")):
        old=template.format(prior.totals()[key])
        require(intro.count(old)==1,"Previous census differs")
        intro=intro.replace(old,template.format(totals()[key]))
    registry=prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(registry)==1 and sections.count(prior.PRIORITY)==1,"Previous handover differs")
    intro=intro.replace(registry,REGISTRY.removeprefix("docs/literature/"))
    note=" ".join([DETAIL,*PAPER_NOTES.values(),ACTION,"[Commands](ggraph/WORKFLOW.md) · [Study evidence](ggraph/PAPERS.md)"])
    return "\n\n".join([heading,intro,note,PRIORITY,*[s for s in sections if s!=prior.PRIORITY]]).encode()


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,inventory,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Previous census differs")
    roles=source_record(cache)["applied"]
    gate=qualify()
    item,=[x for x in inventory if x["id"]==TOOL]
    provider,=[x for x in registry if x["id"]==TOOL]
    require(item["papers"]==sorted(roles) and provider["current_coverage"]==item["implementation_status"]=="missing",
            "ggraph already credited or previous paper set changed")
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles:
            continue
        role=roles[pid]
        observed,=[r for r in paper["tools"] if r["tool_id"]==TOOL]
        reviewed,=[r for r in ledger["reviews"] if r["tool_id"]==TOOL and r["pmcid"]==paper["pmcid"]]
        for row in (observed,reviewed):
            anchors={e["sha256"] for e in role["anchors"]}|{role["author_source"]["paragraph_sha256"]}
            require(row["evidence_paragraph_sha256"] in anchors,"Previous paper anchor missing")
            evidence=dict(record=SOURCE,original_comparison=DIR+"ORIGINAL-COMPARISON.json",study_comparison=DIR+"STUDY-COMPARISON.json")
            if "source_role_qualification" in row:
                evidence["previous_source_review"]=row["source_role_qualification"]
            row.update(use_summary=METHODS[pid][0],analysis_role=METHODS[pid][1],implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=evidence)
    status="native-subset-validated"
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,public_CLI_available=True,global_CLI_dispatch_available=True,
                current_qualification=SCOPE,source_role_qualification=SOURCE,current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    statuses=Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY,ggraph_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],
                                               including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    reconciled=reconcile_named_coverage(inventory,registry)
    require(not any(reconciled["provider_fields_corrected"].values()) and validate(papers,inventory,summary,ledger,registry)==n,"New census differs")
    for rows,path,key in ((inventory,META[1],"id"),(registry,prior.REGISTRY,"id"),(ledger["reviews"],META[7],"tool_id")):
        old=json.loads(before[path])
        if path==META[7]:
            old=old["reviews"]
        require([r for r in rows if r[key]!=TOOL]==[r for r in old if r[key]!=TOOL],"Unrelated catalog record changed: "+path)
    def unrelated(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!=TOOL]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper record changed")
    gate.update(counts=n,previous_catalog=BASE,source_role_record=SOURCE,previous_status="missing",new_native_family_credit=1,
                new_upstream_family_credit=0,qualified_family_credit=1,new_observations=0,status=status,
                implementation_scope=DETAIL,required_actions=ACTION,paper_notes=PAPER_NOTES)
    after={k:encode(v) for k,v in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,inventory,summary,ledger,gate,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    counts=(f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
            f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice=("ggraph network geometry and original figures",counts,DETAIL+" "+" ".join(PAPER_NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,roles)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--stage",choices=["source","qualified"],default="qualified")
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    if args.stage=="source":
        source_record(args.xml_cache)
        print("Verified 250 original articles and two ggraph 2.1.0 methods.")
    else:
        needed=[*EVIDENCE,"PAPERS.md"]
        absent=[f for f in needed if not (ROOT/DIR/f).is_file()]
        if absent:
            parser.exit(3,"SKIP3. Missing ggraph verification: "+", ".join(absent)+"\n")
        before,after=transition(args.xml_cache)
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        print(json.dumps(totals(),sort_keys=True))
