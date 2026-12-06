"""Qualify MAPS on the fixed 250-paper review cohort and update the documented implementation scope."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import gtex_pipeline_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="7fe035c6e061e7f920334db876409df4e78e3200"
DIR="docs/literature/maps/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/maps/WORKFLOW.md","src/main/java/org/jlinalg/cli/MapsCli.java"
NOTICE,TOOL="maps-contact-notice","maps-contact"
NATIVE=["maps "+s for s in ("prepare","call-peaks","format-peaks")]
UPSTREAM=["maps "+s for s in ("prepare-original","fit-call-original","format-peaks-original")]
COMMANDS=NATIVE+UPSTREAM
EVIDENCE=["SOURCE-ROLES.json","BUILD.json","RUNTIME.json","REFERENCES.json","RELATIVE-INPUT.json","ORIGINAL-COMPARISON.json",
          "ORIGINAL-EDGES.json","ORIGINAL-PREPARE-EDGE.json","ORIGINAL-FIVE-KB.json","ORIGINAL-EXPLICIT-FILTER.json","STUDY-REFERENCES.json","STUDY-COMPARISON.json"]
PRODUCER="44879de402287e304c5136dd0d5a767c04377ca14321e350e8fcf10de6aa71ce"
SOURCE_COMMIT="7abb4923f60096698f9f346b273b5398399bebe2"
UPSTREAM_COMMIT="0dfac91b74f465f49b130ef3007de1857d62ba66"
DETAIL=("Native Java prepares AND and XOR model tables from chromosome-specific PLAC-seq contact files, genomic features "
        "and one-dimensional enrichment peaks. It filters fitted contacts, groups nearby bin pairs, classifies peak clusters "
        "and writes BEDPE interactions with cluster summits. The original programs support both preparation and peak formatting, "
        "and fit positive Poisson or negative binomial regressions separately for each chromosome and anchor class.")
ACTION=("Supply chromosome-matched long BEDPE and short BED reads, anchor peaks, genomic features and a common bin size. "
        "SKIP3 lists a missing file or original runtime; install Python/pandas or R with VGAM, MASS and data.table for the indicated "
        "stage. FAIL2 reports an invalid table or a model or clustering failure. If zero contacts clear the fitted thresholds, "
        "inspect source counts and assay coverage. Use a new output directory to retry.")
METHODS={
    "P003":("Called H3K4me3 PLAC-seq loops at 10-kb resolution with default MAPS settings for H1 embryonic stem cells and "
            "foreskin fibroblasts; the study combined these calls with a separate 5-kb ChiaSig-Peakachu analysis.",
            "H3K4me3 PLAC-seq loop calling at 10 kb"),
    "P046":("Called H3K4me3 PLAC-seq contacts at 2-kb resolution within 2 Mb using the authors’ common anchor set "
            "and chromosome-specific Poisson models for AND and XOR interactions.",
            "Cell-class-specific H3K4me3 PLAC-seq contacts at 2 kb"),
}
PAPER_NOTES={
    "P003":"The published six-column MAPS tables omit fitted statistics. A separate chromosome-21 fit recovered 283 of 290 published HFFc6 contacts and produced 569 additional calls. The 19-input union reproduced both published multi-platform tables.",
    "P046":"The four published browser tracks recover 555,898 loop coordinates and their scores. The historical caller refit requires controlled reads, the matching 2-kb covariates and the original sampling procedure."
}
STUDY_NOTE=(PAPER_NOTES["P003"]+" "+PAPER_NOTES["P046"]+" The reconstructed 10-kb mouse reference returns all 54 "
            "archived interactions, with the same order and peak labels. Several fitted probability and expectation fields "
            "differ from the archived fit tables; see the original comparison for per-field counts.")
PRIORITY=("**Prioritize NanoSeq somatic variant calling next.** P036 used NanoSeq 3.5.5 for normal tissues after cancer treatment. "
          "P111 called substitutions and indels in normal oesophagus with matched muscle as the germline control. Start with the "
          "version 3.5.5 paired normal and duplex BAMs, reference, four test commands and published variant and site-table controls. "
          "Then check each study’s reported filters and accessible products. Original patient-level inputs may require controlled access. "
          "MaxQuant remains skipped pending a licensed archive. "
          "[P036](https://doi.org/10.1038/s41586-025-09792-4) · [P111](https://doi.org/10.1038/s41588-026-02738-0) · "
          "[NanoSeq source and controls](https://github.com/cancerit/NanoSeq/tree/fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7/test)")

def sha(data):
    return hashlib.sha256(data).hexdigest()

def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)

def read(name):
    return json.loads((ROOT/DIR/name).read_bytes())

def totals():
    n=prior.totals()
    return dict(n,scoped_families=n["scoped_families"]+1,native=n["native"]+1,missing_labels=n["missing_labels"]-1)

def source_record(cache):
    from maps.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    source=audit(cache)
    require(source==read("SOURCE-ROLES.json") and source["frozen_catalog_commit"]==BASE and source["articles_checked"]==250
            and set(source["applied"])==set(METHODS) and not source["contextual"]
            and source["reference_matches"]=={"P003":["CR148"], "P046":["CR87"]}
            and {p:[r["index"] for r in data["paragraphs"]] for p,data in source["applied"].items()}=={"P003":[89],"P046":[37]},
            "The complete fixed-corpus MAPS source role audit must reproduce both applied roles and the two tool references")
    return source

SCRIPTS = {
    "MAPS.py":"566d5347caa453b8b745eb847eb972a6467a96ffcc5c13bd9c892a4d85f92ec1",
    "make_maps_runfile.py":"6fa3206042032fe4a9194acb6b11c8cc2a636dedf494fdca34f7cf8b22e7cd49",
    "MAPS_regression_and_peak_caller.r":"85e66cc34fc4e06891495c8bb60cbaaad4ecb6e2fbf3cc2caa72ef99e68578c6",
    "MAPS_peak_formatting.r":"15e582f09133f1c9edd86b0252bbb908aeeffc2392799cc91b8b13c111998ac1"
}

def check_build(b):
    require(b["status"]=="PASS" and not b["github_actions_used"] and b["upstream_script_sha256"]==SCRIPTS
            and b["source_commit"]==SOURCE_COMMIT and b["upstream_commit"]==UPSTREAM_COMMIT
            and b["jar_sha256"]==b["linux_transfer_sha256"]==PRODUCER and b["jar_bytes"]==250594346,
            "The actual packaged code must carry the four versioned upstream programs")
    minimum={"MapsCliTest":2,"MapsPeaksTest":3,"MapsPrepareTest":2}
    require(all(b["tests"]["org.jlinalg.cli."+name]>=count for name,count in minimum.items()),
            "Missing native or CLI regression checks")
    cases={k:row["exit_code"] for k,row in b["packaged_cases"].items()}
    require(all(cases.get(k)==v for k,v in {"prepare-native":0,"prepare-original":0,"fitted-native":0,"format-native":0,"format-original":0,"missing-r":3,
            "missing-python":3,"missing-fit-r":3,"missing-input":3,"unusable-input":2,"no-significant-contacts":0}.items()),
            "Packaged commands must distinguish successful, empty, failed, and skipped operations")
    paths=["src/main/java/org/jlinalg/cli/"+n+".java" for n in ("JLinAlgCli","MapsCli","MapsInputs","MapsPrepare","MapsPeaks","MapsOriginal")]
    paths+=["src/main/resources/org/jlinalg/omics/maps/"+n for n in SCRIPTS]
    paths+=["src/test/java/org/jlinalg/cli/"+n+".java" for n in minimum]
    paths+=[".gitattributes",DIR+"WORKFLOW.md","src/main/resources/META-INF/licenses/maps.txt","tools/literature/maps/qualify_package.py","tools/literature/maps/check_relative_input.py"]
    hashes={p:sha(subprocess.check_output(["git","cat-file","blob",b["source_commit"]+":"+p],cwd=ROOT)) for p in paths}
    require(hashes==b["sources"] and all(hashes["src/main/resources/org/jlinalg/omics/maps/"+n]==v for n,v in SCRIPTS.items()),
            "The tested executable ships different original scripts")
    relative=read("RELATIVE-INPUT.json")
    old=relative["earlier_producer"]
    require(relative["jar_sha256"]==PRODUCER and relative["status"]=="PASS" and relative["same_bedpe_bytes"] and relative["input_unchanged"]
            and old["status"]=="SUPERSEDED" and old["regular_input_exit"]==0 and old["relative_symlink_exit"]==2 and not old["partial_bedpe_found"],
            "Staging relative symlinks must preserve the original file and complete formatted BEDPE")
    return hashes

def check_runtime():
    d=read("RUNTIME.json")
    require(d["status"]=="PASS" and d["source_revision"]==UPSTREAM_COMMIT and d["source_license"]=="GPL-3.0"
            and d["author_regression_caller_identical_executable_lines"] and d["dataset_revision"]=="21222de72b30457365af378a84e27a9b05f86e36"
            and d["python_packages"]=={"python":"3.9.7","numpy":"1.21.4","pandas":"1.3.4"}
            and d["r_packages"]=={"R":"4.6.2","VGAM":"1.1-14","MASS":"7.3-65","data.table":"1.18.99"},
            "Original MAPS source, scientific dependencies and example inputs changed")
    alt=d["source_archive_released_data_table"]
    require(alt["version"]=="1.18.6.1" and all(x["bytes_identical"] for x in alt["formatting"].values()) and
            {k:v["rows"] for k,v in alt["formatting"].items()}=={"pospoisson":54,"negbinom-chr1-5":13,"filtered-autosomes":54},
            "The restorable CRAN formatter must reproduce all three source BEDPEs")
    return {"original_version":d["source_revision"],"example_revision":d["dataset_revision"],"python":d["python_packages"],
            "r":d["r_packages"],"released_data_table_comparator":alt["version"]}

def reference_summary():
    from yak_catalog import verify_references
    ref=read("REFERENCES.json")
    require(ref["status"]=="PASS" and ref["source_file_count"]==len(ref["source_files"])==133 and len(ref["objects"])==1
            and ref["objects"][0]["sha256"]=="43d25050443dcfee5538a0a352b79770b65c070c7735dae1855184486bafc517",
            "Missing archived mouse inputs, expected original MAPS results or source identities")
    verify_references(ref["objects"])
    return {"original_files":133,"reference_bytes":ref["objects"][0]["bytes"],"reference_generation":ref["objects"][0]["generation"]}

def checked_table(table,rows,columns):
    require((table["rows"],table["columns"])==(rows,columns) and table["ordered_rows_checked"]
            and not table["out_of_tolerance_by_column"],"Changed original field values, table shape or row order")

def checked_sets(sets,files,rows,columns):
    tables=sets["table_comparisons"]
    require(sets["files"]==len(tables)==files and sets["rows"]==sum(t["rows"] for t in tables)==rows,
            "Missing a model table or one of its rows")
    for t in tables:
        checked_table(t,t["rows"],columns)

def check_original():
    data=read("ORIGINAL-COMPARISON.json")
    edges=read("ORIGINAL-EDGES.json")
    require(all(r["status"]=="PASS" and r["jar_sha256"]==PRODUCER for r in (data,edges)),
            "The normal-entry software and boundary controls must use the final package")
    for profile in ("adapter","native","historical"):
        v=data["preparation"][profile]
        checked_sets(v,40,12885,20)
        if profile!="historical":
            require(v["qc_byte_identical"],"MAPS AND/XOR/NOT quality-control counts differ")
    models={"pospoisson":(40,10468,58,54), "negbinom-chr1-5":(10,3550,14,13), "filtered-autosomes":(38,10309,58,54)}
    for name,(files,rows,npeaks,bedpe) in models.items():
        m=data["models"][name]
        checked_sets(m["fits"],files,rows,28)
        for op in ("adapter","native"):
            for key,dims in {"peaks":(npeaks,33),"summary":(1,21),"bedpe":(bedpe,14)}.items():
                checked_table(m[op][key],*dims)
        for op in ("format-peaks","format-peaks-original"):
            checked_table(m["format"][op],bedpe,14)
    h=data["historical"]
    for key,dims in {"test_set1.10k.2.peaks":(58,33),"summary.test_set1.10k.txt":(1,21),"test_set1.10k.2.sig3Dinteractions.bedpe":(54,14)}.items():
        checked_table(h[key],*dims)
    hist=h["fits"]
    diffs=Counter()
    require((hist["files"],hist["rows"])==(40,10468),"Unexpected historical fit-table population")
    for t in hist["table_comparisons"]:
        require(t["ordered_rows_checked"] and t["columns"]==28,"Historical fitted rows differ in identity")
        diffs.update(t["out_of_tolerance_by_column"])
    require(dict(diffs)=={"fdr":6585,"expected2":6562,"ratio2":6562,"p_val_reg2":6558,"p_bonferroni":6558,"expected":6554,"p_val":6552}
            and h["earlier_bedpe"]=={"earlier":47,"later":54,"shared_anchors":0,"earlier_only":47,"later_only":54},
            "Preserve the historical differences outside the matched 10-kb final call set")
    require(set(data["diagnostics"])=={"full_negbinom","filter_with_X"} and all(d["upstream_exit"]==1 and d["packaged_exit"]==2
            and d["prominent_warning"] for d in data["diagnostics"].values()),"Expected historical fit failures must remain visible")
    e=edges["cases"]
    for name,n in {"unique_knee":7,"tied_knee":6,"all_zero_probability":3}.items():
        r=e[name]
        require(r["original_exit"]==r["native_exit"]==0 and r["candidates"]==n,"Changed original peak edge behavior")
        for key,dim in (("peaks",33),("summary",21),("bedpe",14)):
            checked_table(r[key],r[key]["rows"],dim)
    require((e["only_singletons"]["original_exit"],e["only_singletons"]["native_exit"])==(1,2) and
            e["zero_candidates"]["original_exit"]==e["zero_candidates"]["native_exit"]==0,"Conflated empty/singleton-only outcomes")
    prep_edge=read("ORIGINAL-PREPARE-EDGE.json")
    five=read("ORIGINAL-FIVE-KB.json")
    require(all(r["status"]=="PASS" and r["jar_sha256"]==PRODUCER for r in (prep_edge,five)) and
            prep_edge["raw_pairs"]==7 and prep_edge["direct_counted_bins"]=={"and_records":[[20000,80000,2]], "xor_records":[[10000,80000,2],[20000,70000,1]]},
            "The source-specific first-peak overlap removal and five-kilobase references must be checked")
    for op in ("adapter","native"):
        checked_table(prep_edge["comparisons"][op]["and"],1,20)
        checked_table(prep_edge["comparisons"][op]["xor"],2,20)
        checked_table(five[op],37,14)
    require(five["original_exits"]==[0,0,0] and (five["prepare_files"],five["prepare_rows"])==(40,11402) and
            five["published"]=={"earlier_rows":47,"current_rows":37,"shared_anchors":37,"earlier_only":10,"current_only":0,
                                "shared_with_equal_count":0,"shared_with_equal_class":30,"shared_with_equal_summit":35},
            "Do not conflate the earlier and later archived mouse experiments, even at matched bin widths")
    from yak_catalog import verify_references
    verify_references([five["source_feature"]])
    return {"prepared_rows":12885,"same_resolution_earlier_5kb_BEDPE":five["published"],"fitted_model_files":{key:val[0] for key,val in models.items()},
            "fitted_rows":{key:val[1] for key,val in models.items()},"final_interaction_rows":{key:val[3] for key,val in models.items()},
            "archived_final_10kb_interactions":54,"historical_fitted_fields_above_tolerance":dict(diffs),
            "earlier_5kb_BEDPE":h["earlier_bedpe"],"retained_original_failures":data["diagnostics"]}

def paper_summary():
    data=read("STUDY-COMPARISON.json")
    require(data["jar_sha256"]==PRODUCER and data["status"]=="PASS","The actual paper comparisons must match the qualified package")
    p,glia=data["P003"], data["P046"]
    require(p["source_MAPS_version_reported"] is False and p["historical_study_refit"] is False and
            p["published_MAPS_inputs"]=={"H1":32302,"HFF":22855},"P003 reports coordinate files and a bounded reanalysis")
    for cell,n,count in (("H1",141365,62135),("HFF",146140,49597)):
        u=p["hybrid_union"][cell]
        require(u["source_components"]==19 and u["published_union_rows"]==u["regenerated_union_rows"]==u["overlap_rows"]==n
                and u["published_union_with_PLACseq"]==u["regenerated_union_with_PLACseq"]==count
                and u["author_only_rows"]==u["regenerated_only_rows"]==0,"Changed historical multi-platform union")
    chrom=p["chromosome_control"]
    require(chrom["status"]=="PASS" and chrom["jar_sha256"]==PRODUCER and len(chrom["command_exits"])==8
            and not any(chrom["command_exits"].values()) and p["source_range"]["complete_chromosome_pairs"]==1328383
            and (chrom["chromosome"],chrom["staged_as"],chrom["range"],chrom["bin_size"])==("chr21","chr1",1000000,10000)
            and (chrom["published_chr21_loop_coordinates"],chrom["independent_chr21_loop_coordinates"],chrom["exactly_shared_coordinates"],
                 chrom["only_in_publication"],chrom["only_in_reanalysis"])==(290,852,283,7,569),"Preserve the P003 chr21 control and its measured differences")
    for tables in chrom["native_vs_original_preparation"].values():
        require(len(tables)==2 and sum(t["rows"] for t in tables.values())==74808,"Missing study-prepared AND/XOR rows")
        for t in tables.values():checked_table(t,t["rows"],20)
    fits=chrom["complete_fitted_tables"]
    require(len(fits)==2 and sum(t["rows"] for t in fits.values())==73665,"Missing full study chromosome fits")
    for t in fits.values():checked_table(t,t["rows"],28)
    for t in chrom["candidate_peak_tables"].values():checked_table(t,998,33)
    for t in chrom["adjacent_1Mb_chr21_replay"].values():checked_table(t,852,14)
    settings=glia["author_settings"]
    require(settings["model"]=="pospoisson" and (settings["bin_size"],settings["range_bp"],settings["negative_log10_fdr"])==(2000,2000000,2)
            and settings["exact_five_invocations_match_official_wrapper"] and settings["hu_ijuric_active_regression_lines_identical"]
            and settings["exact_historical_checkout_known"] is False and glia["original_output_access"]["historical_complete_refit"] is False
            and glia["original_anchor_peaks"]==glia["paper_anchor_peaks"]==24167 and glia["original_anchor_2kb_bins"]==glia["paper_anchor_2kb_bins"]==47412,
            "Unverified glial model invocation, anchor population or historical fit claim")
    totals={"vRG":136389,"oRG":144089,"OPC":140297,"MG":135123}
    require(glia["all_four_published_counts_equal"] and glia["reported_interaction_counts"]==totals,
            "The four original glial call counts must reproduce")
    for cell,count in totals.items():
        a=glia["published_arcs"][cell]
        require(a["paper_loops"]==a["reciprocal_arc_pairs"]==a["scores_consistent_with_fdr_below_0_01"]==count
                and a["browser_records"]==2*count and a["difference_from_paper_count"]==0 and not a["interaction_sets"].get("NOT",0)
                and a["interaction_sets"]["AND"]+a["interaction_sets"]["XOR"]==count,
                "Inconsistent reciprocal coordinates, anchor classes or scores in a glial track")
    require(sum(totals.values())-sum(a["finite_scores"] for a in glia["published_arcs"].values())==23,
            "Preserve the 23 positive-infinite historical browser scores")
    return {"P003":{"published_MAPS_pairs":p["published_MAPS_inputs"],"published_unions":{"H1":141365,"HFF":146140},
                   "complete_chr21_contacts":1328383,"chromosome_only_calls":852,"historical_chr21_calls":290,
                   "shared":283,"historical_only":7,"reanalysis_only":569,"historical_full_study_replayed":False},
            "P046":{"published_interactions":totals,"exactly_recovered_interactions":555898,"peak_intervals":24167,
                    "anchor_bins":47412,"positive_infinite_browser_scores":23,"historical_original_refit":False}}

def qualify():
    b=read("BUILD.json")
    hashes=check_build(b)
    runtime=check_runtime()
    reference=reference_summary()
    original=check_original()
    explicit=read("ORIGINAL-EXPLICIT-FILTER.json")
    require(explicit["jar_sha256"]==PRODUCER and explicit["status"]=="PASS" and explicit["checked_files"]==43 and explicit["fitted_tables"]==40
            and explicit["bedpe_rows"]==54 and explicit["warning_present"] and explicit["adapter_identical"]
            and explicit["byte_identical_filtered_six_arg_and_unfiltered"],"The original program ignores the filter with six arguments")
    papers=paper_summary()
    study_refs=read("STUDY-REFERENCES.json")
    from yak_catalog import verify_references
    verify_references(study_refs["objects"])
    require(study_refs["status"]=="PASS" and len(study_refs["objects"])==67 and study_refs["total_bytes"]==sum(r["bytes"] for r in study_refs["objects"])==147318206
            and all((ROOT/DIR/n).is_file() for n in ("ORIGINAL.md","PAPERS.md","WORKFLOW.md")),
            "Missing authentic study reference restoration or command/qualification documentation")
    return {"jar_sha256":PRODUCER,"jar_bytes":b["jar_bytes"],"source_commit":SOURCE_COMMIT,"source_sha256":hashes,
            "public_commands":COMMANDS,"native_commands":NATIVE,"upstream_commands":UPSTREAM,"original_runtime":runtime,
            "original_references":reference,"original_scopes":original,"paper_comparisons":papers,
            "study_reference_objects":len(study_refs["objects"]),"study_reference_bytes":study_refs["total_bytes"],
            "evidence_sha256":{n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE}}


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize MAPS loop calling next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + STUDY_NOTE + " " + ACTION + " [Commands](maps/WORKFLOW.md) · [Study evidence](maps/PAPERS.md)"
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
            "Prior MAPS labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] in {p["sha256"] for p in role["paragraphs"]}, "Original methods anchor changed")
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
    summary.update(current_effective_registry=REGISTRY, maps_contact_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_maps(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_maps(papers) == without_maps(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("MAPS contact preparation, regression and peak calling", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--stage", choices=["source", "qualified"], default="qualified")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    needed = ["SOURCE-ROLES.json"] if args.stage == "source" else [*EVIDENCE, "PAPERS.md"]
    absent = [n for n in needed if not (ROOT / DIR / n).is_file()]
    if absent:
        parser.exit(3, "SKIP3. Missing public MAPS evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 sources and two applied MAPS contact-calling workflows.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
