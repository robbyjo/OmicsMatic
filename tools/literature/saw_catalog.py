"""Qualify SAW spatial expression and its applied roles in the fixed 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import ggraph_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from saw.study_sources import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="c371465f4fa05e79906f75c39bf62fa7fadaefb3"
DIR="docs/literature/saw/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/saw/README.md","src/main/java/org/jlinalg/cli/SawCli.java"
TOOL,NOTICE="stereo-saw","saw-notice"
NATIVE=["saw bin-expression","saw cell-summary"]
UPSTREAM=["saw "+op+"-original" for op in ("map-count","count","bin","segment","cells","tissue","register")]
COMMANDS=NATIVE+UPSTREAM
NATIVE_PRODUCER="9a21e1bab94db2f140bf03726b07c04118a0986281430108729808a02314c72d"
STUDY_PRODUCER="23015c89c83a48574fecf22d723bf163f7422f6c3987ff0b283c08a5e8eff6df"
EVIDENCE=["PAPERS-SOURCE-ROLES.json","BUILD.json","NATIVE-COMPARISON.json","NATIVE-PUBLISHED.json","CELLBIN-CONTROLS.json","PRODUCER-COMPARISON.json","STUDY-TILE.json",
          "ORIGINAL-RUNTIME.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-REFERENCES.json","ORIGINAL-COMPARISON.json",
          "STUDY-COMPARISON.json","STUDY-REFERENCES.json"]
DETAIL=("Native Java quantifies square-bin gene, molecule and exon counts from GEM or bin1 GEF and summarizes cell expression from GEF or H5AD. "
        "The original 7.0.1 Linux tools provide single-lane PE+Q40 mapping and counting, tissue quantification, image registration, segmentation and cell assignment. A 200,000-read-pair mouse kidney control matched all 138,690 mapped alignments, and the full 26,460 × 26,460 registered image and mask matched the original.")
ACTION=("Bin local expression coordinates on the original grid. Add the recorded chip offsets when joining positions to chip-space barcode read counts, and use masks, registered images and assemblies from the same section. "
        "P117 reports 7.0.0. The official registry supplied 7.0.1 for comparison. For multiple lanes, perform deduplication jointly before counting under the original workflow. SKIP3 identifies missing source files or runtime. "
        "For FAIL2, check component diagnostics and the declared input matrix type before retrying in a fresh output directory.")
METHODS={"P094":("Mapped reads, counted molecules and segmented human craniofacial Stereo-seq tissue.","Spatial gene quantification and human facial tissue segmentation"),
         "P117":("Processed human adrenal Stereo-seq against GRCh38 with SAW 7.0.0 and supplied tissue and adjusted cell-bin expression for downstream analyses.","Human adrenal spatial expression quantification")}
PAPER_NOTES={"P094":"The C01939A4 section supplied 32,841,794 positive entries at bin50. Count reconstruction and rebinning can be checked at that resolution. The public Dryad record lists the finer GEFs, but its data stream was unavailable during validation. Historical raw reads require EGA access.",
             "P117":"The GRCh38 study released three human adrenal tissue GEMs containing 311,944,347 bin1 rows and 449,170,140 UMIs. They yield 212,370,650 gene/bin40 entries and 268,597 occupied bins. Native summaries cover 373,961 adjusted cells. Independent checks against the published atlas use 225,177 shared cells. On the 7.0.1 image tile, six of 276 historical interior centres matched exactly and none matched both centre and UMI count. Historical FASTQs require controlled access and the study did not deposit its binary cell masks."}
PRIORITY=("**Prioritize the WashU Epigenome Browser for human contact maps and chromatin states next.** P089 displayed lymphoma Hi-C maps. "
          "P126 inspected GRCh38 chromatin-state intervals at type 2 diabetes variants. Validate the original interaction and annotation tracks at published loci, "
          "including genomic build, Hi-C normalization, bin width and any liftover. "
          "[P089](https://doi.org/10.1038/s41588-023-01561-1) · [P126](https://doi.org/10.1038/s41588-024-01947-9) · [Original browser track formats](https://epigenome.readthedocs.io/en/latest/tracks.html)")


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
            and set(record["applied"])==set(METHODS) and record["applied"]["P117"]["version_reported"]=="7.0.0"
            and record["applied"]["P094"]["version_reported"] is None and record["bibliography"]=={"P094":"CR88","P117":"CR48"},
            "Require both original SAW roles and complete corpus verification")
    return record


def check_build():
    build=read("BUILD.json")
    commit=build["tested_implementation_commit"]
    tests=build["unit_and_regression_test_counts"]
    entries=build["verified_packaged_entries"]
    require(build["status"]=="PASS" and not build["hosted_actions_used"] and
            commit=="bb58b59731d08d3a75d61eecf58b44aeec90886e" and
            build["jar_sha256"]=="9f543bc7416fbd45734f05e25a1fc491fc24d607f2cb552acbbe7300dcc97e0c"
            and build["jar_bytes"]==251160688 and sum(tests.values())==14 and len(build["windows_checks"])==6 and
            set(build["packaged_commands"])=={c.split()[1] for c in COMMANDS},"Local build or source pin differs")
    java=("JLinAlgCli","SawCellSummary","SawCgefCells","SawCli","SawH5adCells","SawNative","SawNativeBins","SawNativeGef","SawOriginal")
    resources=[r for r in entries if r.startswith("org/jlinalg/saw/")]
    require(len(resources)==3 and all("org/jlinalg/cli/"+c+".class" in entries for c in java),"Missing scientific package member")
    paths=["src/main/java/org/jlinalg/cli/"+c+".java" for c in java]+["src/main/resources/"+r for r in resources]
    paths+=["src/test/java/org/jlinalg/cli/"+k.rsplit(".",1)[-1]+".java" for k in tests]
    paths+=["src/test/resources/saw/bin1-tiny.gef"]
    hashes={p:sha(raw_git(commit,p)) for p in paths}
    require(all(hashes["src/main/resources/"+r]==entries[r] for r in resources),"Source and packaged workers differ")
    return build,hashes


def check_native(producer,cell_producer):
    reference=read("NATIVE-COMPARISON.json")
    published=read("NATIVE-PUBLISHED.json")
    require(all(x["status"]=="PASS" and x["jar_sha256"]==producer for x in (reference,published)),
            "Require the same production artifact in the original and published controls")
    select=reference["sample_selection"]
    require((select["retained_rows"], select["retained_genes"], select["mid"], select["exon"])==(255716,12950,352644,339339),
            "Original public kidney region has changed")
    counts={"kidney":{1:(255716,127873),40:(163697,169),100:(101144,36)},"edge":{1:(1505,1502),2:(1503,1500),100:(4,1)},
            "no-exon":{2:(3,3)},"overflow":{100:(1011,1001)}}
    require(len(reference["cases"])==16,"Original GEF/GEM control count differs")
    for name,cases in counts.items():
        for width,expected in cases.items():
            for extension in ("gem","gef"):
                row=reference["cases"][f"{name}-{extension}-bin{width}"]
                require((row["expression_rows"],row["whole_bins"])==expected and row["all_gene_bin_keys_and_counts_exact"] and
                        row["all_whole_bin_keys_and_counts_exact"] and (width!=100 or row["gene_stats_float32_and_totals_exact"]),
                        "Original stored counts or ordered bin100 statistics differ")
    require(published["published_writer"]==[0,8,6] and published["full_source_bin1_rows"]==94112237 and
            published["region_bin1_rows"]==157358 and published["region_source_mids"]==217186,"Verify the independent published kidney")
    for width,rows,bins in (("50",91354,64),("100",60416,16)):
        record=published["cases"][width]
        require(record["expression_all_keys_and_values_equal"] and record["whole_all_keys_and_values_equal"] and
                (record["gene_bin_rows_in_region"],record["occupied_bins"])==(rows,bins),"Deposited bin counts changed")
    cell=read("CELLBIN-CONTROLS.json")
    require(cell["jar_sha256"]==cell_producer and len(cell["comparisons"])==2 and [(c["cells_compared"],c["genes_compared"],c["positive_cell_gene_pairs"],c["umi_count"])
            for c in cell["comparisons"]]==[(110646,26220,27926335,50226213),(110976,26220,48278875,92852388)] and
            all(c["coordinate_mismatches"]==c["count_mismatches"]==0 for c in cell["comparisons"]),"Original paired cell matrices differ")
    return {"original_bin_cases":len(reference["cases"]),"published_kidney_gene_bins":151770,
            "kidney_cell_and_adjusted_umi":[c["umi_count"] for c in cell["comparisons"]]}


def checked_objects(name):
    refs=read(name)
    records=refs["objects"]
    require(refs["status"]=="PASS" and records and all(x["full_generation_readback_verified"] and x["generation"]
            and len(x["sha256"])==64 and x["bytes"]>0 for x in records),"Complete immutable readback missing from "+name)
    return records


def qualify_studies(producer):
    r=read("STUDY-COMPARISON.json")
    require(r["status"]=="PASS" and r["jar_sha256"]==producer and r["original_runtime"]=="SAW 07.0.1",
            "Study scientific controls must identify their actual runtime and producer")
    face,adrenal=r["P094"],r["P117"]
    def check_tissue(direct,packaged,native):
        require(direct["passed"] and packaged["passed"] and len(native)==2 and all(n["passed"] and not n["source_only"] and
                not n["native_only"] and not any(n["different_values"].values()) and n["native_rows"]==n["unique_keys"] for n in native),
                "Check original and independently calculated sparse expression and spatial totals")
    check_tissue(face["original_gef"],face["packaged_gef"],face["native_tissue"])
    require(face["face_inversion"]["retained_nonzero"]==32841794 and face["source_tissue_oracle"]["bin_size"]==50 and
            not face["original_subbin_available"] and not face["historical_raw_mapping_replayed"] and not face["historical_segmentation_replayed"],
            "Retain P094's original coarse spatial resolution and unavailable sub-bin input")
    ids=["GSM8874476","GSM8874477","GSM8874478"]
    require([x["accession"] for x in adrenal["tissue_cases"]]==ids and len(adrenal["cell_cases"])==3 and
            adrenal["historical_saw_version"]=="7.0.0" and not adrenal["historical_raw_mapping_replayed"] and
            not adrenal["historical_binary_mask_available"],"Verify all three genuine P117 deposits and the historical scope")
    for case in adrenal["tissue_cases"]:
        check_tissue(case["original_gef"],case["packaged_gef"],case["native"])
        require(case["source"]["bin_size"]==40,"Check the reported tissue bin size")
    totals=adrenal["totals"]
    require(tuple(totals[k] for k in ("source_rows","occupied_gene_bins","occupied_bins","umi","cells","atlas_cells"))==
            (311944347,212370650,268597,449170140,373961,225177),"P117 whole slide denominators changed")
    for c in adrenal["cell_cases"]:
        atlas=c["independent_atlas"]
        require(c["native"]["passed"] and not atlas["different_counts"] and
                atlas["coordinates_matching_packed_cell_ids"]==atlas["atlas_cells"],"Complete adrenal count or centroid mismatch")
    require(adrenal["cell_cases"][-1]["native"]["complete_sparse_export"]["passed"] and
            adrenal["registered_image"]["packaged_vs_original"]["exact"],"Verify the exported sparse cell matrix and registered image")
    references=checked_objects("STUDY-REFERENCES.json")
    require(len(references)==9 and sum(x["bytes"] for x in references)==3988250885,"Study reference set changed")
    return dict(P094_retained_count_entries=face["face_inversion"]["retained_nonzero"],P117=totals,
                study_reference_objects=len(references),historical_raw_mapping_replayed=False)


def check_runtime(producer):
    image="35f7f6ce297763bc82a2422efdc06085a3fbc5b21a4fe8aac01cd5b877ccbddf"
    runtime=read("ORIGINAL-RUNTIME.json")
    require(runtime["status"]=="PASS" and runtime["official_image"]=="stomics/saw" and runtime["tag"]=="07.0.1" and
            runtime["image_manifest_sha256"]==image and runtime["registry"]["07.0.0"]["http"]==404 and
            runtime["source"]["7.0.0"]["commit"]=="4650ea1b173818e2abfd8606c37f8c5edabcca16" and
            runtime["source"]["7.0.1"]["commit"]=="d4a00285c787f9ddd558cf2145a53eb7ed99a38e","Release or 7.0.0 availability changed")
    d=read("ORIGINAL-DIAGNOSTICS.json")
    require(d["status"]=="PASS" and d["jar_sha256"] in {producer,"4ab8521955698a75acce2f8f62932c91df5793e4d758e1fad60b2346ac38a408"} and
            all(d["cases"][k]["exit"]==3 and not d["cases"][k]["scientific_outputs"] for k in ("unavailable-runtime","unavailable-historic")) and
            d["cases"]["native-512-correction-failure"]["exit"]==2 and not d["cases"]["native-512-correction-failure"]["scientific_outputs"] and
            d["cases"]["unadjusted-recovery"]["scientific_outputs"]==["cellbin.gef"],"Upstream missing-runtime and genuine correction diagnostics")
    return image


def check_producers_and_tile(build):
    prior_hash=STUDY_PRODUCER
    tile_hash=NATIVE_PRODUCER
    producer=build["jar_sha256"]
    packages={p["sha256"]:p["entries"] for p in read("PRODUCER-COMPARISON.json")["packages"].values()}
    require({producer,prior_hash,tile_hash}<=set(packages),"Bind every actual scientific producer")
    native_names={k for k in build["verified_packaged_entries"] if any(n in k for n in
                  ("SawNative","SawCellSummary","SawCgefCells","SawH5adCells"))}
    require(native_names and all(packages[prior_hash][k]==packages[tile_hash][k]==packages[producer][k]==build["verified_packaged_entries"][k]
            for k in native_names),"Native bin and cell class bytes differ")
    tile=read("STUDY-TILE.json")
    require(tile["status"]=="PASS" and tile["jar_sha256"]==tile_hash and tile["direct_adjust_exit"]==tile["packaged_adjust_exit"]==0 and
            tile["rows"]==413048 and tile["umi"]==594043 and all(tile[k]["all_dataset_values_exact"] and len(tile[k]["direct_and_packaged_datasets"])==12
            and tile[k]["native_summary"]["passed"] and tile[k]["native_summary"]["complete_sparse_export"]["passed"] for k in ("unadjusted","adjusted")) and
            tile["adjusted"]["historical_interior_cells"]==276 and tile["adjusted"]["historical_exact_centre_matches"]==6 and
            tile["adjusted"]["historical_exact_centre_and_umi"]==0,"Distinguish the actual tile calculation from historical cell agreement")
    return dict(whole_study_jar=prior_hash,tile_jar=tile_hash,native_class_entries_compared=len(native_names))


def qualify_original(producer):
    image=check_runtime(producer)
    r=read("ORIGINAL-COMPARISON.json")
    require(r["status"]=="PASS" and r["jar_sha256"]==producer,"Original qualification must identify the actual tested package")
    required={"map","count","bin","segment","cells","tissue-masked","tissue-expression","tissue-dnb","registration"}
    require(required==set(r["cases"]),"Require mapper, quantifier, binning, segmenter, cell allocation and all tissue input routes")
    operations={}
    for key in sorted(required):
        c=r["cases"][key]
        require(c["status"]=="PASS" and c["direct_exit"]==c["packaged_exit"]==0 and c["image_manifest_sha256"]==image and c["products"]
                and all(stage["exit"]==0 for stage in c["original_stages"].values()),"Source stage failed in "+key)
        operations[key]={"actual_jar_sha256":c["jar_sha256"]}
        for name,v in c["products"].items():
            if key=="registration":
                if name.endswith(".ipr"):
                    require(v["compared_attributes_and_datasets"]==184 and v["differing_fields"]==[],"Registered IPR fields differ")
                else:
                    require(v["shape"][:2]==[26460,26460] and v["differing_channel_values"]==v["maximum_absolute_difference"]==0
                            and v["channel_values"]>0,"Full registered image or mask differs")
            elif "all_scientific_fields_equal" in v:
                require(v["all_scientific_fields_equal"],"STAR field differs")
            else:
                require(v[{"bam":"all_alignment_fields_and_tags_equal","hdf":"all_keyed_dataset_values_equal",
                           "table":"all_rows_equal_including_multiplicity","tiff":"all_pixels_equal"}[v["kind"]]],"Original product differs: "+name)
            operations[key][name]=v.get("kind","Registered image or IPR" if key=="registration" else "STAR metrics")
    lane=r["original_lane_cid"]
    mapped=r["cases"]["map"]["products"]
    dnb=r["original_matched_DNB_input"]
    require(lane["total_reads"]==200000 and mapped["mapped.bam"]["records"]==mapped["annotated.bam"]["records"]==138690 and
            dnb["original_gef_min"]==[509,719] and dnb["whole_lane_occupied_expression_sites"]==
            dnb["whole_lane_expression_sites_in_original_dnb_counts"]==95269,"Verify the source lane and chip coordinate axis")
    refs=checked_objects("ORIGINAL-REFERENCES.json")
    require({read("NATIVE-COMPARISON.json")["sample_selection"]["source_sha256"],read("NATIVE-PUBLISHED.json")["source_sha256"]}<=
            {x["sha256"] for x in refs},"Verify both genuine mouse-kidney BGEFs can be restored")
    return dict(source_operations=operations,immutable_references=len(refs),mouse_lane_read_pairs=200000,mouse_mapped_bam_records=138690)


def qualify():
    b,hashes=check_build()
    producer=b["jar_sha256"]
    native=check_native(NATIVE_PRODUCER,producer)
    original=qualify_original(producer)
    lineage=check_producers_and_tile(b)
    studies=qualify_studies(lineage["whole_study_jar"])
    return dict(jar_sha256=producer,jar_bytes=b["jar_bytes"],source_commit=b["tested_implementation_commit"],source_sha256=hashes,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,native_controls=native,
                original_controls=original,study_controls=studies,actual_study_producers=lineage,native_bin_science_jar=NATIVE_PRODUCER,evidence_sha256={f:sha((ROOT/DIR/f).read_bytes()) for f in EVIDENCE})


def handover(raw):
    heading,intro,*sections=raw.decode().split("\n\n")
    for template,key in (("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")):
        old=template.format(prior.totals()[key])
        require(intro.count(old)==1,"Previous census differs")
        intro=intro.replace(old,template.format(totals()[key]))
    registry=prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(registry)==1 and sections.count(prior.PRIORITY)==1,"Previous handover differs")
    intro=intro.replace(registry,REGISTRY.removeprefix("docs/literature/"))
    note=" ".join([DETAIL,*PAPER_NOTES.values(),ACTION,"[Commands](saw/README.md) · [Study evidence](saw/PAPERS.md)"])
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
            "SAW already credited or previous paper set changed")
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles:
            continue
        role=roles[pid]
        observed,=[r for r in paper["tools"] if r["tool_id"]==TOOL]
        reviewed,=[r for r in ledger["reviews"] if r["tool_id"]==TOOL and r["pmcid"]==paper["pmcid"]]
        for row in (observed,reviewed):
            anchors={role["paragraph_sha256"]}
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
    summary.update(current_effective_registry=REGISTRY,saw_scope=SCOPE,implementation_status_counts=dict(statuses))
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
    notice=("SAW spatial expression and original workflow",counts,DETAIL+" "+" ".join(PAPER_NOTES.values()),ACTION,GUIDE,NOTICE,prior.NOTICE)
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
        print("Verified 250 original articles and two SAW methods.")
    else:
        needed=[*EVIDENCE,"PAPERS.md"]
        absent=[f for f in needed if not (ROOT/DIR/f).is_file()]
        if absent:
            parser.exit(3,"SKIP3. Missing SAW verification: "+", ".join(absent)+"\n")
        before,after=transition(args.xml_cache)
        update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
        print(json.dumps(totals(),sort_keys=True))
