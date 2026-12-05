"""Publish the SnapATAC2 integration against the fixed 250-paper cohort."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import xml.etree.ElementTree as ET

import seak_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from cellex_sources import PATTERNS
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "1822650e9038031dac88aa98a2de3949bcd809f4"
DIR = "docs/literature/snapatac2/"
REGISTRY, SOURCE = DIR+"REGISTRY.json", DIR+"SOURCE-ROLES.json"
GUIDE = "literature/snapatac2/WORKFLOW.md"
NOTICE = "snapatac2-accessibility-notice"
ENTRY = "src/main/java/org/jlinalg/cli/SnapAtac2Native.java"
SCOPE = ("Java computes per-cell QC and sparse tiling for SnapATAC2 1.99.99.3 and 2.4.0. Both original releases run QC. "
         "The 2.4.0 workflows also convert paired alignments, score doublets, compute gene activity and run spectral graph clustering.")
USES = {
    "P043": ("The authors converted paired alignments to fragments, filtered nuclei at 1,000 fragments and TSSe 10, "
             "and ran modified Scrublet on selected 500-bp tiles with expected doublet rate 0.08. The paper describes a score cutoff of 0.5. The removal script "
             "thresholds doublet probability at >0.5. They used weighted spectral embedding, nearest neighbors and "
             "iterative Leiden clustering, and computed gene activity from promoter and gene-body accessibility."),
    "P099": ("The authors used SnapATAC2 1.99.99.3 to preprocess mouse EasySci-ATAC and report discarding cells with "
             "fewer than 1,500 fragments and TSSe below 2. They describe a separate iterative clustering procedure for doublets and "
             "scJoint for RNA-informed cell labeling.")
}


def totals():
    old=prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,native=old["native"]+1,missing_labels=old["missing_labels"]-1)


def baseline(path):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+path],cwd=ROOT)


def roles(papers, cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    prev=json.loads(baseline("docs/literature/cellex/SOURCE-ROLES.json"))["roles"]["snapatac2"]
    require(set(prev)==set(USES),"SnapATAC2 paper set changed")
    out={}
    pattern=PATTERNS["snapatac2"]
    for paper in papers:
        raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest()==paper["xml_sha256"],"Frozen full text changed")
        named=[]
        for row in paragraphs(ET.fromstring(raw)):
            match=pattern.search(row["match_text"])
            if match:
                named.append(dict(paragraph_index=row["paragraph_index"],section=row["section"],matched_text=match[0],
                                  paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        pid=paper["paper_id"]
        require(named==prev.get(pid,{}).get("named_paragraphs",[]),"Named contexts changed for "+pid)
        if not named:
            continue
        primary,=[v for v in named if v["paragraph_index"]=={"P043":32,"P099":44}[pid]]
        original=prev[pid]
        out[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=paper["xml_sha256"],named_paragraphs=named,
                      primary=primary,role=original["role"],use_summary=USES[pid],version_reported=original["version_reported"],
                      qualified_edition="2.4.0" if pid=="P043" else "1.99.99.3")
    return out


def receipts():
    def load(name):
        return json.loads((ROOT/DIR/(name+".json")).read_bytes())
    b,up,advanced=load("BUILD"),load("ORIGINAL-PACKAGED"),load("PIPELINE-COMPARISON")
    jar=b["jar_sha256"]
    require(len(jar)==64 and b["skipped"]==0 and up["jar_sha256"]==advanced["jar_sha256"]==jar,"Package identity differs")
    require(up["bridge_sha256"]==b["packaged_resources_sha256"]["org/jlinalg/omics/snapatac2/workflow.py"] and
            set(b["help_commands"])=={"fragments","qc","qc-native","doublets","cluster","gene-activity"},"Packaged workflows differ")
    require(advanced["status"]=="passed" and advanced["fragment_statistics_equal"] and advanced["fragments_rows_compared"]==108
            and advanced["gene_activity"]["maximum_count_error"]==0 and advanced["cluster"]["maximum_graph_distance_error"]<1e-8
            and all(r["adjusted_rand"]==1 for r in advanced["cluster"]["resolutions"]),"Incomplete original pipeline comparisons")
    editions=("1.99.99.3","2.4.0")
    native=load("NATIVE-COMPARISON")
    require(native["status"]=="passed" and native["jar_sha256"]==jar and load("ORIGINAL-RECOVERY")["jar_sha256"]==jar,
            "Wrong native or failure-recovery build")
    for edition in editions:
        for kind in ("public_pbmc","encoding_edges"):
            case=native["cases"][kind][edition]
            require(case["keep_or_order_differences"]==case["tile_value_differences"]==case["tile_axis_differences"]==0
                    and case["barcode_length_count_differences"]==0 and
                    all(v["max_absolute_difference"]==0 for v in case["qc_numeric"].values()),"Native/source discrepancy")
        case=native["cases"]["public_pbmc"][edition]
        require(case["input_barcodes"]==180 and case["retained_barcodes"]==177 and case["tile_shape_entries"]==88130601,
                "Observed matrix or barcode axes changed")
        for setting in ("mixed","either","paper","empty"):
            d=up["comparisons"][edition+"-"+setting]
            require(d["cells"]==180 and d["cells_unequal"]==d["insertion_matrix"]["unequal_entries"]==0,"Original QC differs")
        require(up["comparisons"][edition+"-empty"]["kept"]==0,"Missing zero-cells control")
        require(load("ORIGINAL-ANNOTATION")[edition]["comparison"]["exact_all_enrichment_values"],"Annotation format check differs")
    require(native["external_sort"]["duplicated_source_fragment_rows"]==237614 and native["external_sort"]["tile_values_equal"],
            "Disk spill comparison missing")
    for metric in ("score","probability"):
        d=up["comparisons"]["doublets-"+metric]
        require(d["unequal_calls"]==0 and d["complete_tile_matrix"]["unequal_entries"]==0 and d["original_ordered_singlet_ids_match"],
                "Original doublet assignment differs")
    require(up["threshold_boundary"]["singlet"]==[False,False,True,True,False,False],"Invalid undefined or boundary assignment")
    require((ROOT/DIR/"STUDIES.md").is_file(),"Missing study evidence and interpretation guide")
    study=load("STUDIES-COMPARISON")
    require(study["qualified_jar_sha256"]==jar and study["original_snapatac2_version"]=="2.4.0","Study build differs")
    atlas=study["p043_source"]
    require(atlas["common_barcodes"]==atlas["atlas_sample_rows"]==atlas["retained_nuclei"]==11316
            and atlas["max_common_fragment_count_difference"]==0 and atlas["max_common_tsse_difference"]<1e-10,
            "Atlas library and published metadata differ")
    require(study["p043_gene_activity"]==dict(cells=11316,features=55291,nonzero_entries=36166069),
            "Missing full released-library gene comparison")
    graph=study["p043_within_sample_clustering"]
    require(graph["selected_tiles"]==2023171 and graph["common_neighbor_edges"]==51200
            and graph["spectral_components"]==18 and graph["maximum_neighbor_distance_difference"]<1e-7
            and all(v["partition_adjusted_rand"]==1 for v in graph["resolutions"]),"Incomplete brain graph comparison")
    doublets=study["p043_postfilter_doublets"]
    require(doublets["direct_vs_packaged_call_disagreements"]==0 and len(doublets["direct_positive_calls_in_three_repeats"])==3
            and "earlier_jar_doublet_check" in study,"Missing original repeat or assignment comparison")
    mouse=study["p099_source"]
    require(mouse["annotated_nuclei"]==mouse["nuclei_with_sum_equal_to_published_reads_in_peaks"]==376309
            and mouse["coordinate_entries"]==756374708 and mouse["maximum_count_sum_difference"]==0,
            "Missing or inconsistent EasySci deposited peak counts")
    return jar


def transition(cache):
    jar=receipts()
    before={n:baseline(n) for n in [*META,SUMS,prior.REGISTRY,HANDOVER]}
    keys=[*META[:3],META[7]]
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*keys,prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"SEAK predecessor census differs")
    sources=roles(papers,cache)
    item,=[t for t in tools if t["id"]=="snapatac2"]
    definition,=[t for t in registry if t["id"]=="snapatac2"]
    require(definition["current_coverage"]==item["implementation_status"]=="missing" and set(item["papers"])==set(sources),
            "Prior SnapATAC2 definition or roles differ")
    definition.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=SCOPE)
    item.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,
                implementation_scope=SCOPE,validation_note="Check the matched releases, study inputs and limits in the workflow guide.",
                current_documentation="docs/"+GUIDE,current_qualification=DIR+"NATIVE-COMPARISON.json",source_role_qualification=SOURCE,
                original_component_qualification=DIR+"ORIGINAL-PACKAGED.json",study_qualification=DIR+"STUDIES-COMPARISON.json",
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=1,
                new_upstream_family_credit=0,original_component_family_credit=0,
                original_component_commands=["snapatac2 "+op for op in ("fragments","qc","doublets","gene-activity","cluster")])
    for paper in papers:
        if paper["paper_id"] not in sources:
            continue
        src=sources[paper["paper_id"]]
        obs,=[o for o in paper["tools"] if o["tool_id"]=="snapatac2"]
        rev,=[r for r in ledger["reviews"] if r["tool_id"]=="snapatac2" and r["pmcid"]==paper["pmcid"]]
        for obj in (obs,rev):
            require(obj["evidence_paragraph_sha256"]==src["primary"]["paragraph_sha256"],"Primary source changed")
            obj.update(use_summary=src["use_summary"],analysis_role=src["role"],implementation_scope_note=SCOPE,
                       current_implementation_qualification=DIR+"BUILD.json",
                       source_role_qualification=dict(record=SOURCE,attribution="study methods and named author code" if paper["paper_id"]=="P043" else "study methods"))
    expected=totals()
    status=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,implementation_status_counts=dict(status),snapatac2_qualification=DIR+"BUILD.json")
    summary["integration_family_counts"].update(scoped=expected["scoped_families"],native=expected["native"],
                                              including_existing_adapters=expected["scoped_families"]+status["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==expected,"Updated SnapATAC2 census differs")
    after={n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,tools,summary,ledger,registry])}
    after[SOURCE]=encode(dict(checked_papers=len(papers),jar_sha256=jar,roles=sources,
                  atlas_code="https://github.com/beyondpie/CEMBA_wmb_snATAC/tree/8d090924b7a75ef6bf12f6a6ee396092d9437559",
                  edition_note="The atlas source specifies at most 2.4.0. EasySci expressly reports 1.99.99.3."))
    notice=("SnapATAC2 chromatin accessibility",f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} "
        f"validated families ({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
        f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
        SCOPE,"Use the correct edition and reference build. The atlas paper describes a score threshold. Its removal script uses doublet probability. A post-filtered matrix cannot reconstruct discarded barcodes.",
        GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,sources)],None,notice))
    hand=before[HANDOVER].decode()
    for old,new in (("**286 tool families**","**287 tool families**"),("63 native Java families","64 native Java families"),
                    ("205 missing labels","204 missing labels"),("](seak/REGISTRY.json)","](snapatac2/REGISTRY.json)")):
        require(hand.count(old)==1,"Unexpected handover totals")
        hand=hand.replace(old,new)
    old,=[s for s in hand.split("\n\n") if s.startswith("SnapATAC2 is next.")]
    hand=hand.replace(old,"SnapATAC2 now supports both paper-era QC editions and the atlas fragment, doublet, gene activity and clustering operations. "
                      "Check whether a released matrix contains all cells or only retained nuclei before interpreting a rerun. "
                      "CELLECT in P192 is the next GWAS enrichment priority. Compare the three adipose cohorts against Table S1. "
                      "[SnapATAC2 commands](snapatac2/WORKFLOW.md) · [Study evidence](snapatac2/STUDIES.md)")
    after[HANDOVER]=hand.encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
