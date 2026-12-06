"""Qualify AmpliconArchitect against original human amplicon analyses and the fixed paper corpus."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import hdp_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="35c78447bc0c902186f52f0cceee0f0dabb88cc6"
DIR="docs/literature/ampliconarchitect/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/ampliconarchitect/WORKFLOW.md","src/main/java/org/jlinalg/cli/AmpliconArchitectCli.java"
TOOL,NOTICE="ampliconarchitect","ampliconarchitect-notice"
NATIVE=["ampliconarchitect "+x for x in ("inspect","junction-overlap","fit-flow","endpoint-bins","compare-overlap")]
UPSTREAM=["ampliconarchitect "+x for x in ("run-original","fit-flow-original")]
COMMANDS=NATIVE+UPSTREAM
REVISION="c3350be450bd24bbd34891428be1dce1c78a059b"
PRODUCER="f31bdc3388caa994bd31a9ed2778bedf5d2f8ede478e8b36d2cd5ed75b400350"
EVIDENCE=["PAPERS-SOURCE-ROLES.json","BUILD.json","NATIVE-COMPARISON.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json",
          "ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json","STUDY-REFERENCES.json"]
DETAIL=("Native Java reads oriented breakpoint graphs and copy-weighted walks, fits copy-number flow, counts repeat hits at junction endpoints, "
        "summarizes endpoint recurrence by interval and compares overlap proportions. The original v1.6.r2 adapter reconstructs human tumour amplicons "
        "from indexed alignments, seed intervals and a matched reference. The four original modes reproduced all 37 scientific text outputs. On the GBM39 control, the deposited v1.3.r6 and new v1.6.r2 graphs have three shared discordant junctions and three shared ordered walks. The two reconstructions have four and five walks in total.")
ACTION=("Use the graph and cycles from one reconstruction, match all reference assemblies, and supply the same repeat definition and endpoint convention "
        "when comparing rates. Preserve each source step and repeated segment. EcDNA classification needs independent classifier evidence. "
        "SKIP3 reports a missing input or runtime, including the historical solver when unavailable. FAIL2 identifies input, fit or original-runtime failures.")
METHODS={
    "P011":("Used previously reconstructed human tumour amplicons from Amplicon Repository. The authors applied separate AmpliconClassifier labels and tested "
            "rearrangement junction overlap with TA repeats in their matched reference assembly.","Repeat overlap at human tumour amplicon junctions"),
    "P042":("Ran AmpliconArchitect v1.2 to reconstruct focal amplifications and characterize ecDNA in a breast cancer whole-genome cohort.",
            "Breakpoint reconstruction and ecDNA assessment in breast tumour genomes"),
}
PAPER_NOTES={
    "P011":"The two published example amplicons reproduce 8 and 23 discordant junctions and one repeat-overlapping junction each. The ecDNA versus pooled other classes gives the reported P = 0.000892. The pediatric archive contains 17,075 SV rows, with 9,116 unambiguously assigned to one named class. "
           "The historical primary-sample whitelist and exact endpoint window are unavailable.",
    "P042":"P042 reported 387 ecDNA-positive tumours among 1,364 genomes. The 10 released example junctions give zero in all ten example intervals and 20 endpoint counts across 16 of 619 genome tiles, matching the authors’ R code. The full cohort alignments are controlled and the historical v1.2 solver requires licensed MOSEK.",
}
PRIORITY=("**Prioritize the CRUK Cambridge Institute ampliconseq workflow next.** P056 used VarDict, background-noise filters and overlapping targets to call mouse mutations. "
          "P165 used the workflow as an independent check on replicate calls in mouse colitis. Qualify the study-specific pipeline version, position-specific background model and replicate/overlap filters "
          "on published mouse calls and a separate public human NA12878 reference panel. Existing standalone VarDict coverage leaves these workflow steps pending. MaxQuant remains skipped pending a licensed archive. "
          "[P056](https://doi.org/10.1038/s41586-025-09762-w) · [P165](https://doi.org/10.1038/s41588-026-02673-0) · "
          "[Original workflow](https://github.com/crukci-bioinformatics/ampliconseq) · [Public NA12878 panel](https://doi.org/10.1186/s13073-018-0611-9)")


def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)


def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def totals():
    n=prior.totals()
    return dict(n,scoped_families=n["scoped_families"]+1,native=n["native"]+1,missing_labels=n["missing_labels"]-1)


def source_record(cache):
    from ampliconarchitect.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    r=audit(cache)
    require(r==read("PAPERS-SOURCE-ROLES.json") and r["articles_checked"]==250 and set(r["applied"])==set(METHODS),
            "Original AmpliconArchitect roles must reproduce from all 250 frozen articles")
    return r




def check_build():
    b=read("BUILD.json")
    commit="82d3809e736a133e04747a46b6263de057547d8b"
    require(b["status"]=="PASS" and b["jar_sha256"]==PRODUCER and b["jar_bytes"]==250955336
            and b["tested_implementation_commit"]==commit and not b["hosted_actions_used"],"Wrong scientific producer or publication method")
    tests=b["unit_and_regression_test_counts"]
    require(tests=={"org.jlinalg.cli.AmpliconArchitectNativeTest":4,"org.jlinalg.cli.AmpliconArchitectWorkflowTest":8,"org.jlinalg.cli.AmpliconFlowSupportTest":1}
            and len(b["windows_packaged_checks"])==6,"Missing native, adapter or packaged analytic-model controls")
    analytic=b["manufactured_model_comparisons"]
    require({k:r["edges"] for k,r in analytic.items()}=={"analytic":2,"20":79,"120":479} and all(r["max_absolute_copy_error"]<3.34e-6 for r in analytic.values()) and "45" in b["feasible_support_oracle"],"Missing independent support and boundary-optimum checks")
    classes=b["verified_packaged_entries"]
    java=("AmpliconArchitectCli","AmpliconArchitectNative","AmpliconArchitectNativeOverlap","AmpliconArchitectNativeWalks",
          "AmpliconArchitectOriginal","AmpliconFlow","AmpliconFlowFit","AmpliconFlowSupport","AmpliconStudy","JLinAlgCli")
    files=["src/main/java/org/jlinalg/cli/"+k+".java" for k in java]
    files+=["src/test/java/"+k.replace(".","/")+".java" for k in tests]
    resources=["org/jlinalg/ampliconarchitect/"+k for k in ("original.py","release.json","release12.json")]
    files+=["src/main/resources/"+name for name in resources]
    hashes={k:sha(subprocess.check_output(["git","cat-file","blob",commit+":"+k],cwd=ROOT)) for k in files}
    require(len(classes)==21 and all("org/jlinalg/cli/"+k+".class" in classes for k in java) and
            all(classes[k]==hashes["src/main/resources/"+k] for k in resources),"Unverified Java classes or source-locked original drivers")
    return dict(b,source_commit=commit,source_sha256=hashes)


def check_native():
    d=read("NATIVE-COMPARISON.json")
    cases=d["cases"]
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and d["original_source_commit"]==REVISION and
            len(cases)==7 and Counter(x["assembly"] for x in cases)=={"GRCh38":3,"hg19":4} and
            all(x["all_native_table_fields_equal"] and x["archived_summary_fields_equal"]==5 for x in cases),
            "Complete GBM39 per-assembly graph, cycle, source and summary checks missing")
    for key,count in {"sequence_edges":39,"adjacencies":71,"source_rows":32,"walks":14,"open":12,"ordered_steps":48}.items():
        require(sum(r[key] for r in cases)==count,"Wrong original amplicon totals for "+key)
    overlaps=[r["repeat_overlap"] for r in cases if r["assembly"]=="GRCh38"]
    require(d["bedtools_version"]=="bedtools v2.31.1" and d["repeat_records"]==85759 and d["boundary_endpoint_counts"]==[2,1,0,0,1,1]
            and sum(x["rows"] for x in overlaps)==3 and all(x["ordered_endpoint_counts_exact"] for x in overlaps),
            "Missing authentic positive/boundary and complete annotation checks")
    return {"verified_reconstructions":7,"sequence_edges":39,"adjacencies":71,"source_rows":32,"walks":14,
            "ordered_steps":48,"archived_summary_fields":35,"repeat_bed_entries":85759,"bedtools":d["bedtools_version"]}


def check_runtime():
    r=read("ORIGINAL-RUNTIME.json")
    require(r["status"]=="PASS" and r["revision"]==r["modern_source"]["revision"]==REVISION and r["release"]=="1.6.r2"
            and r["solver"]=="Clarabel" and r["modern_source"]["source_sha256"]["LICENSE"]=="b78169bbed7e3c900c91bea1ccbe969dff04882b15cb9e8c4684e2e586ccd7fb"
            and r["historical_paper_release"].startswith("1.2") and r["legacy_python"]=="2.7.15" and not r["legacy_mosek_module_present"],
            "Source revision, solver, licensed historical dependency or original terms changed")
    return {"revision":r["revision"],"release":r["release"],"solver":r["solver"],"legacy_python":r["legacy_python"],
            "license_sha256":r["modern_source"]["source_sha256"]["LICENSE"],"legacy_mosek_module_present":False}


def reference_checks(name):
    d=read(name)
    files=d["objects"]
    require(d["status"]=="PASS" and len({x["uri"] for x in files})==len(files) and
            all(str(x["generation"]).isdigit() and x["bytes"]>0 and len(x["sha256"])==64 and x["full_generation_readback_verified"] for x in files),
            "Reference generation, size, checksum, or full readback is absent in "+name)
    if name=="ORIGINAL-REFERENCES.json":
        require(len(files)==1 and files[0]["bytes"]==4605680909 and files[0]["generation"]=="1796572388608975","Original GRCh38 reference differs")
    else:
        require(len(files)==4 and sum(x["bytes"] for x in files)==221900189 and len(d["publisher_sources"])==6,"Study generations or separately retrievable public sources differ")
    return dict(objects=len(files),verified_bytes=sum(x["bytes"] for x in files))


def qualify():
    build=check_build()
    controls=check_native()
    original=check_original()
    study=check_study()
    require(all((ROOT/DIR/name).is_file() for name in ("PAPERS.md","WORKFLOW.md","NATIVE.md")),"Missing original, native or paper guide")
    return {"jar_sha256":PRODUCER,"jar_bytes":build["jar_bytes"],"source_commit":build["source_commit"],"source_sha256":build["source_sha256"],
            "public_commands":COMMANDS,"native_commands":NATIVE,"upstream_commands":UPSTREAM,
            "original_source_commit":REVISION,"native_controls":controls,"original_scientific_controls":original,"study_aggregate_validation":study,
            "original_runtime":check_runtime(),"original_references":reference_checks("ORIGINAL-REFERENCES.json"),
            "study_references":reference_checks("STUDY-REFERENCES.json"),"evidence_sha256":{n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE}}


def check_study():
    d=read("STUDY-COMPARISON.json")
    p,q=d["P011"],d["P042"]
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and d["packaged_commands_passed"]==7,
            "Both paper reconstructions and the source-backed cohort operations must have an identified producer")
    counts={k:(r["overlap"],r["total"]) for k,r in p["published_counts"].items()}
    require(counts=={"BFB":(23,5134),"Complex-non-cyclic":(84,28422),"Linear":(56,18040),"ecDNA":(134,28682)} and
            abs(p["packaged_chisquare"]-p["original_R_chisquare"])<1e-10 and abs(p["packaged_p"]-p["original_R_p"])<1e-12 and
            round(p["original_R_p"],6)==p["reported_p"]==.000892,"P011 reported classes, denominators or original corrected proportion test differ")
    panels=p["panels"]
    require(set(panels)=={"h","i"} and all(r["graph_and_cycles_exact"] and r["bedtools_all_ends_equal"] and r["sequence_records"]>0
            and r["walks"]>0 and r["signed_walk_steps"]>0 and r["tested_discordant_junctions"]>0 and r["plotted_source_match"]["source_plot_found"] for r in panels.values()),
            "P011 source figure reconstructions and exact endpoint joins must be checked")
    for k,expected in {"h":(25,42,9,38,8),"i":(60,99,12,97,23)}.items():
        r=panels[k]
        require(tuple(r[v] for v in ("sequence_records","breakpoint_records","walks","signed_walk_steps","tested_discordant_junctions"))==expected and r["overlap_either_end"]==1 and r["coordinate_pairs_in_both"]==expected[-1],"Independent author reconstruction totals differ")
    pc=p["pediatric_control"]
    require(pc["all_SV_rows"]==17075 and pc["SV_summary_files"]==1145 and pc["included_unambiguous_named_class_rows"]==9116,
            "The public pediatric check must state its actual cohort sizes and selection")
    require(q["released_edges"]==q["tumours"]==10 and (q["cohort_positive_reported"],q["cohort_total_reported"])==(387,1364) and
            q["full_gene_or_cohort_labels_released"] is False,"The released P042 example and unavailable historical full cohort must stay separate")
    require(set(q["packaged_tiling"])=={"example","all"} and all(r["all_rows_match"] and r["rows"]==q["author_R_oracles"][k]["tiles"]
            for k,r in q["packaged_tiling"].items()) and q["packaged_tiling"]["example"]["rows"]==10 and q["packaged_tiling"]["all"]["rows"]==619,
            "P042 published endpoint counts and tile order differ")
    require(q["author_R_oracles"]=={"example":{"tiles":10,"positive_tiles":0,"summed_endpoint_counts":0},"all":{"tiles":619,"positive_tiles":16,"summed_endpoint_counts":20}},"P042 example or genome-wide endpoint tally differs")
    require({k:(r["printed_ecDNA"],r["printed_total"]) for k,r in q["figure4c"].items()}==
            {"ERBB2":(121,255),"FGFR1":(52,107),"ZNF703":(64,124),"CCND1":(45,108)}, "Figure 4c gene counts changed")
    return {"P011":p,"P042":q}


def check_original():
    r=read("ORIGINAL-COMPARISON.json")
    require(r["status"]=="PASS" and r["jar_sha256"]==PRODUCER and r["historical_1_2_exit"]==3,
            "The scientific original runtime results and historical prerequisite must be independently verified")
    modes=r["modes"]
    require(set(modes)=={"FULL","BPGRAPH","CYCLES","SVVIEW"} and all(x["status"]=="PASS" and x["direct_exit"]==x["packaged_exit"]==0
            and x["all_tables_byte_identical"] and x["all_figures_equal"] and x["amplicons"]>=1 for x in modes.values()),
            "The complete public sample must reach the tested upstream output stages")
    require(modes["FULL"]["source_optimizer_fits"]>0 and modes["FULL"]["graph_file_rows"]>0 and
            modes["FULL"]["cycle_records"]>0 and modes["FULL"]["pngs_pixel_compared"]>0 and modes["FULL"]["pdfs_compared_excluding_creation_date"]>0,
            "True original full reconstruction must include positive graph, walk and figure outputs")
    aln=r["alignment"]
    require(r["original_commit"]==REVISION and r["original_release"]=="1.6.r2" and (aln["alignment_records"],aln["mapped_records"])==(23636793,17715587) and sum(x["complete_scientific_tables"] for x in modes.values())==37 and modes["FULL"]["complete_text_rows"]==151,"Incomplete published read, text output or source checks")
    older=r["historical_release_control"]
    require((older["deposited_cycle_records"],older["new_cycle_records"],older["shared_literal_oriented_coordinate_walks"])==(4,5,3) and older["shared_exact_coordinate_graph_records"]["discordant"]==3,"Historical GBM39 reconstruction differences must remain visible")
    for name in ("official_models","biological_models"):
        cases=r[name]
        require(len(cases)==3 and all(x["sequence_edges"] and x["junction_edges"] and x["constraints"] for x in cases),
                "Require complete, independently exported original flow equations")
        for x in cases:
            for op in ("fit-flow","fit-flow-original"):
                result=x[op]
                require(result["exit"]==0 and result["copies_checked"]==x["sequence_edges"]+x["junction_edges"] and
                        result["relative_objective_difference"]<=2e-5 and result["maximum_scaled_copy_difference"]<.003,
                        "The numerical copy estimates and objective must satisfy original-comparison tolerances")
            require(x["fit-flow-original"]["all_copies_identical"],"The original solver must reproduce the reference copy estimates")
    return {"alignment":r["alignment"],"modes":modes,"official_models":r["official_models"],"biological_models":r["biological_models"],
            "historical_v1_2_exit":r["historical_1_2_exit"],"historical_reconstruction":older}




def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize AmpliconArchitect next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + " ".join(PAPER_NOTES.values()) + " " + ACTION + " [Commands](ampliconarchitect/WORKFLOW.md) · [Study evidence](ampliconarchitect/PAPERS.md)"
    return "\n\n".join([heading, intro, note, PRIORITY, *(s for s in sections if not s.startswith(old_priority))]).encode()


def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    roles = source_record(cache)["applied"]
    gate = qualify()
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing",
            "Prior AmpliconArchitect labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] in {e["sha256"] for e in role["paragraphs"]}, "Original methods anchor changed")
            qualification = dict(record=SOURCE, original_comparison=DIR + "ORIGINAL-COMPARISON.json", study_comparison=DIR + "STUDY-COMPARISON.json")
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(use_summary=METHODS[pid][0], analysis_role=METHODS[pid][1], implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, ampliconarchitect_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                                including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    reconciled = reconcile_named_coverage(inventory, registry)
    require(not any(reconciled["provider_fields_corrected"].values()) and validate(papers, inventory, summary, ledger, registry) == n,
            "Coverage reconciliation or new census differs")
    for rows, name, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([r for r in rows if r[key] != TOOL] == [r for r in old if r[key] != TOOL], "Unrelated catalog row changed: " + name)
    def without_tool(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_tool(papers) == without_tool(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("AmpliconArchitect human tumour reconstruction", counts, DETAIL + " " + " ".join(PAPER_NOTES.values()), ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--stage", choices=["source", "qualified"], default="qualified")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    needed = ["PAPERS-SOURCE-ROLES.json"] if args.stage == "source" else [*EVIDENCE, "PAPERS.md"]
    absent = [n for n in needed if not (ROOT / DIR / n).is_file()]
    if absent:
        parser.exit(3, "SKIP3. Missing public AmpliconArchitect evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 fixed sources and both applied AmpliconArchitect roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
