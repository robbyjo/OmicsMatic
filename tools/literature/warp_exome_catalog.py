"""Reproduce WARP's methods audit, validated native and original scope, and frozen catalog transition."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess
import zipfile

import nanoseq_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="5c2fb1190208417cc741facb62a5b65cdf7dd56d"
DIR="docs/literature/warp-exome/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/warp-exome/WORKFLOW.md","src/main/java/org/jlinalg/cli/WarpExomeCli.java"
NOTICE,TOOL="warp-exome-notice","exome-germline-single-sample"
NATIVE=["warp-exome "+s for s in ("contamination-resources","contamination","scatter")]
UPSTREAM=["warp-exome validate-original","warp-exome run-original"]
COMMANDS=NATIVE+UPSTREAM
RELEASES={"3.0.0":"02febb52a10c859918760a38b15fac6f7ef3eeea","3.0.4":"6d22b41e75a0486f5d15a183d40e5ba1053de33e"}
EVIDENCE=["PAPERS-SOURCE-ROLES.json","SOURCES.json","BUILD.json","NATIVE-EDGES.json","ORIGINAL-ACCESS.json","ORIGINAL-RUNTIME.json",
          "ORIGINAL-REFERENCES.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","STUDY-COMPARISON.json","STUDY-TASKS.json","STUDY-REFERENCES.json"]
DETAIL=("Native Java subsets VerifyBamID resources by capture target, calculates WARP's adjusted contamination estimate from a fitted selfSM file, "
        "and scatters calling intervals using the Broad exome workflow's Picard balancing mode. The original adapter validates and runs "
        "release-specific WDL with WOMtool and Cromwell. On a public NA12878 exome, the aligned-BAM comparison covers 257 chromosome 20 intervals.")
ACTION=("Supply an assembly-matched interval list and positional BED, UD and mu from one VerifyBamID reference, or a single-sample selfSM. "
        "The historical target-conversion command omits entire intervals starting at coordinate 1. The original workflow requires its "
        "declared assets and a compatible execution backend. Chromosome 20 alone failed the original default VerifyBamID marker check. Supply sufficient genome-wide marker coverage for contamination inference. SKIP3 identifies missing inputs or software. Correct a reported FAIL2 "
        "and retry in a fresh output directory.")
METHODS={
    "P168":("Used Broad WARP Exome Germline Single Sample 3.0.0 to preprocess hg38 ALT-aware exomes and generate per-person CRAM and gVCF files. "
            "The study excluded chrY and MT and called chrX as diploid in both sexes before separate cohort genotyping and association testing.",
            "Single-sample germline exome processing before protein QTL analysis"),
    "P230":("Used Broad WARP Exome Germline Single Sample 3.0.4 to process hg38-aligned exome reads in blood trios, followed by independent "
            "Sanger confirmation of de novo HDAC3 substitutions.","Germline exome processing in proband–parent trios"),
}
PAPER_NOTES={
    "P168":"All 418 reported exonic alleles map inside the public calling intervals. Original and native reference subsetting selects 19 markers at the exonic sites and 16 at the imputed sites. The supplement gives 1,097 rows with at least three peptides and the paper reports 1,026. Rebuilding the participants' original CRAMs, gVCFs or contamination estimates requires controlled study inputs.",
    "P230":"Six HDAC3 substitutions match the genomic and transcript references and their translated amino acids. None overlaps the 100,000-site contamination reference. Published Sanger panels show two probands and four parents. The six reported variants have no deposited participant-level gVCFs for replay.",
}
STUDY_NOTE=" ".join(PAPER_NOTES.values())
PRIORITY=("**Prioritize IntOGen next.** P042 ran the 2023 driver-gene pipeline on breast-cancer somatic variants. "
          "P169 used the colorectal cohorts of the 1 February 2020 driver-gene resource. Start with release-specific cohort and driver-table "
          "retrieval for P169 and the authors' original test workflow for P042. Check method-specific and combined driver significance against the "
          "released tables before counting any inference stage. MaxQuant remains skipped pending a licensed archive. "
          "[P042](https://doi.org/10.1038/s41586-025-09812-3) · [P169](https://doi.org/10.1038/s41588-024-01900-w) · "
          "[Pipeline and test cohort](https://github.com/bbglab/intogen-plus) · [Release-specific driver tables](https://www.intogen.org/download)")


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
    from warp_exome.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    source=audit(cache)
    expected={"P168":(40,"3.0.0"),"P230":(6,"3.0.4")}
    require(source==read("PAPERS-SOURCE-ROLES.json") and source["articles_checked"]==250
            and {p:(r["paragraph_index"],r["version"]) for p,r in source["applied"].items()}==expected
            and source["reference_name_matches"]=={"P168":["CR76"]},"Both applied WARP versions must reproduce from all source XMLs")
    return source


def release_sources():
    src=read("SOURCES.json")
    require(set(src)==set(RELEASES),"WARP source releases changed")
    resource=ROOT/"src/main/resources/org/jlinalg/omics/warp-exome"
    result={}
    for version,commit in RELEASES.items():
        record=src[version]
        archive=resource/(version+".zip")
        require(record["commit"]==commit and record["release"]==version and record["license"]=="BSD-3-Clause"
                and sha(archive.read_bytes())==record["archive_sha256"],"Published release archive or license changed")
        with zipfile.ZipFile(archive) as z:
            require({n:sha(z.read(n)) for n in z.namelist()}==record["files"]
                    and record["entry"] in record["files"] and "tasks/broad/BamProcessing.wdl" in record["files"]
                    and "tasks/broad/Utilities.wdl" in record["files"],"Missing or changed original WDL dependency in "+version)
        result[version]={"commit":commit,"entry":record["entry"],"archive_sha256":record["archive_sha256"],
                         "source_files":len(record["files"]),"license":record["license"]}
    return result


STUDY_PRODUCER="413a8f601310ef9ef60459fa82080e805241f29f6046857d289f209a08c65fc5"
PRODUCER="eaa11cbb8c31f98d832e0e7ce800b4698964d7f5df739a386f136bebdd4ec6b8"


SOURCE_COMMIT="907836ba8830dba389a749fac3c45e7814bf8fc8"


def check_build():
    b=read("BUILD.json")
    tests={"org.jlinalg.cli.WarpExomeCliTest":5,"org.jlinalg.cli.WarpExomeNativeTest":6}
    modules=["Cli","Data","Native","NativeScatter","Original","Source"]
    require(b["status"]=="PASS" and b["jar_sha256"]==PRODUCER and b["jar_bytes"]==250774907
            and b["source_commit"]==SOURCE_COMMIT and b["local_tests"]==tests and len(b["tested_jar_class_sha256"])==12
            and all("org/jlinalg/cli/WarpExome"+m+".class" in b["tested_jar_class_sha256"] for m in modules),
            "Missing actual built public classes, focused tests or final JAR identity")
    source_prefix="src/main/resources/org/jlinalg/omics/warp-exome/"
    source_files=[ENTRY.replace("WarpExomeCli","WarpExome"+m) for m in modules]+["src/main/java/org/jlinalg/cli/JLinAlgCli.java"]
    source_files+=["src/test/java/"+k.replace(".","/")+".java" for k in tests]
    source_files+=[DIR+s for s in ("NATIVE.md","WORKFLOW.md","SOURCES.json")]
    source_files+=["tools/literature/warp_exome/"+s for s in ("bundle_source.py","entry_contracts.py","qualify_package.py")]
    resources={v+".zip" for v in RELEASES}|{v+"/"+s for v in RELEASES for s in ("check-contamination.wdl","contracts.json",
                "contamination-resources.wdl","haplotype-caller.wdl","merge-vcfs.wdl","scatter.wdl")}
    source_files+=[source_prefix+k for k in sorted(resources)]
    require(set(b["source_sha256"])==set(source_files) and b["source_sha256"]=={k:sha(subprocess.check_output(
            ["git","cat-file","blob",SOURCE_COMMIT+":"+k],cwd=ROOT)) for k in source_files} and
            b["packaged_resource_sha256"]=={k:b["source_sha256"][source_prefix+k] for k in resources},
            "Source, dependency bundle, task adapter, test, guide or retrieval hashes disagree with the build commit")
    successes=["adjusted-contamination","target-scatter","synchronized-site-subset"]
    skips=["missing-engine-validate-original","missing-engine-run-original","missing-intervals"]
    errors=["unknown-release","invalid-likelihood","single-shard-wdl-output"]
    expected={k:{"status":status,"exit_code":exit_code} for labels,status,exit_code in
              ((successes,"completed",0),(skips,"skipped",3),(errors,"failed",2)) for k in labels}
    require(b["packaged_cases"]==expected,"Missing successful, skipped or scientific failure controls")
    previous=b["previous_package"]
    require(previous["jar_sha256"]==STUDY_PRODUCER and previous["source_commit"]=="68d72af3bb5cd1ed8372df8a16e9f3dcde967aed"
            and previous["qualification_commit"]=="16eb268e758a7a7e20aa9074efa32204fdc08c08"
            and previous["study_task_commit"]=="51e7131d6f4613651b2e1697e621e86fbadb6b1d","Historical study producer identity changed")
    old=json.loads(subprocess.check_output(["git","cat-file","blob",previous["qualification_commit"]+":"+DIR+"BUILD.json"],cwd=ROOT))
    changed={k for k,v in b["packaged_resource_sha256"].items() if old["packaged_resource_sha256"].get(k)!=v}
    require(old["jar_sha256"]==STUDY_PRODUCER and old["tested_jar_class_sha256"]==b["tested_jar_class_sha256"]
            and changed=={v+"/contracts.json" for v in RELEASES} and set(previous["changed_feature_jar_resources"])==changed
            and previous["unchanged_scientific_class_files"]==12 and previous["unchanged_release_source_zips"]==2
            and previous["unchanged_original_task_wrappers"]==10,"Scientific class, original source or wrapper changed across the study and final producers")
    return b


def native_edges():
    d=read("NATIVE-EDGES.json")
    require(d["status"]=="PASS" and d["producer_sha256"]==PRODUCER and d["wdl_release_commands_identical"]==list(RELEASES)
            and d["picard_sha256"]=="224b2928f7c8c27902bf4107c2bebe002f85bf99fcad5552b8ec0af6bb5ed429"
            and d["bedtools_sha256"]=="0d7e8a17efed2a2d608f1afa1ea44029cc6a4516277e803aa380cad24c7bd294",
            "Native edge controls require both authentic release resources and the exact qualified JAR")
    scatter=d["scatter"]
    for name,sizes in (("overflow",[17,12,7]),("indivisible",[95]),("empty",[])):
        r=scatter[name]
        require(r["original_exit"]==r["native_exit"]==0 and r["all_paths_dictionary_and_rows_equal"] and r["covered_bases"]==sizes
                and r["files"]==len(sizes),"Original WARP banding, overflow balance or tail behavior changed")
    r=d["resources"]["touching-and-duplicates"]
    require(r["original_exit"]==r["native_exit"]==0 and len(r["files_byte_identical"])==4 and
            r["source_site_overlap_counts"]==[0,0,2,3,1,0,0] and d["contamination"]["above-one"]["matched_contamination"]==1.2,
            "Resource multiplicity, first-base target omission or contamination scaling changed")
    require(all(r["native_exit"]==2 and r["original_exit"]==1 for r in (scatter["single-request"],d["resources"]["zero-overlaps"]))
            and all(v["native_exit"]==2 and v["original_scalar_output_available"] is False
                    for k,v in d["contamination"].items() if k!="above-one"),"A failed original case erroneously yielded a native product")
    return {"scatter_cases":len(scatter),"contamination_cases":len(d["contamination"]),"resource_cases":len(d["resources"])}


def paper_comparisons():
    d=read("STUDY-COMPARISON.json")
    p,q=d["P168"],d["P230"]
    require(d["status"]=="PASS" and (p["associations"],p["distinct_reported_loci"],p["protein_groups"],p["beta_absolute_gt_1"])
            ==(1217,1016,978,94) and p["published_three_or_more_supporting_peptides"]==1026
            and p["table_three_or_more_supporting_peptides"]==1097 and p["study_CRAM_gVCF_replay"].startswith("SKIP"),
            "P168 source, cohort and supporting-peptide discrepancy must remain explicit")
    for k,n,ids,cohort in (("exonic",483,418,"1418"),("imputed",734,598,"1413")):
        r=p["by_type"][k]
        require(r["rows"]==n and r["distinct_variant_ids"]==ids and r["individuals"]=={cohort:n} and
                r["no_matching_reference"]==0,"Loss of P168 association partition or genome-coordinate checks")
    require(q["reported_heterozygous_de_novo"]==q["transcript_and_genomic_reference_matches"]==q["translated_missense_matches"]==6
            and q["matching_Sanger_parent_sequences"]==4 and q["matching_Sanger_proband_basecodes"]==2
            and q["historical_trio_read_replay"].startswith("SKIP"),"P230 translated alleles and published pedigree source comparisons must remain scoped")
    o=d["released_coordinate_overlap"]
    require(o["P168-exonic"]=={"calling":{"fully_contained":418},"evaluation":{"fully_contained":281,"absent":137}}
            and o["P230"]=={"calling":{"fully_contained":6},"evaluation":{"fully_contained":6}}
            and o["P168-imputed"]["calling"]=={"absent":477,"fully_contained":117},"The independently sourced coordinate comparisons changed")
    return {"P168":{"associations":1217,"distinct_variant_ids":1016,"protein_groups":978,"exonic_rows":483,"imputed_rows":734,
                    "supporting_peptides":{"table":1097,"paper":1026},"original_study_replay":p["study_CRAM_gVCF_replay"]},
            "P230":{"genomic_and_transcript_alleles":6,"translated_amino_acids":6,"published_Sanger_parent_sequences":4,
                    "published_Sanger_proband_basecodes":2,"original_study_replay":q["historical_trio_read_replay"]},
            "public_reference_interval_overlaps":o}


def study_tasks():
    d=read("STUDY-TASKS.json")
    keyed={(r["group"],r["operation"]):r for r in d["controls"]}
    require(d["status"]=="PASS" and d["jar_sha256"]==STUDY_PRODUCER and len(keyed)==len(d["controls"])==6,
            "Both source task operations must run for all three published coordinate sets")
    counts={}
    for name,version,intervals,shards,markers in (("P168-exonic","3.0.0",418,29,19),
            ("P168-imputed","3.0.0",594,46,16),("P230","3.0.4",6,6,0)):
        sc=keyed[name,"scatter"]
        subset=keyed[name,"contamination-resources"]
        require(sc["release"]==subset["release"]==version and subset["target_intervals"]==sc["target_intervals"]==intervals
                and sc["native_exit"]==sc["cromwell_exit"]==sc["task_return_code"]==0 and sc["shards"]==shards
                and sc["all_ordered_intervals_and_dictionary_headers_identical"] and sc["sharded_interval_records"]==intervals
                and subset["evaluated_sites"]==100000 and subset["overlapping_sites"]==markers,
                "WARP version, coordinate list, all original scatter records or reference loci differ")
        if markers:
            require(subset["complete_source_site_counts_identical"] and subset["complete_selected_BED_UD_mu_byte_identical"]
                    and subset["cromwell_exit"]==subset["native_exit"]==0,"An original selected reference triplet changed")
        else:
            require(subset["outcome"]=="expected_empty_selection" and subset["native_exit"]==2 and subset["cromwell_exit"]==1
                    and subset["partial_native_products"] is False,"Missing original no-match failure on P230 loci")
        counts[name]={"release":version,"source_locus_spans":intervals,"scatter_shards":shards,
                      "verify_bam_id_reference_sites":markers,"subset_outcome":subset["outcome"]}
    return counts


def study_references():
    r=read("STUDY-REFERENCES.json")
    verify_objects(r["objects"])
    require(r["status"]=="PASS" and len(r["objects"])==11 and sum(v["bytes"] for v in r["objects"])==r["total_bytes"]==22645060,
            "Missing full readback for a public study input")
    return {"objects":len(r["objects"]),"bytes":r["total_bytes"]}


def verify_objects(objects):
    seen=set()
    for v in objects:
        identity=v["uri"]+"#"+str(v["generation"])
        require(identity not in seen and v["uri"].startswith("gs://") and str(v["generation"]).isdigit() and v["bytes"]>0
                and len(v["sha256"])==64 and all(c in "0123456789abcdef" for c in v["sha256"])
                and v["full_generation_readback_verified"] is True and identity in v["restore"],
                "Missing immutable generation, complete checksum readback or restoration command")
        seen.add(identity)


def original_qualification():
    d=read("ORIGINAL-COMPARISON.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER,"Missing final genuine original workflow comparisons")
    operations={"scatter","contamination-resources","haplotype-caller","check-contamination-all","bam-to-gvcf","merge-vcfs"}
    keyed={(r["release"],r["entry"]):r for r in d["controls"]}
    require(len(keyed)==len(d["controls"])==12 and set(keyed)=={(v,k) for v in RELEASES for k in operations},
            "Both release-specific Cromwell branches must cover the same six original operations")
    result={}
    for v in RELEASES:
        for k in operations:
            r=keyed[v,k]
            require(r["direct_status"]==r["packaged_status"]=="Succeeded" and r["task_trace"] and
                    all(t["status"]=="Done" and t["exit"]==0 for t in r["task_trace"]),"An actual direct or packaged WDL call did not complete")
        s,subset,fit=[keyed[v,n] for n in ("scatter","contamination-resources","check-contamination-all")]
        require(s["shards"]==50 and s["all_shard_records_and_dictionaries_equal"] and s["interval_bases"]>s["intervals"]>0
                and subset["all_source_and_native_bytes_equal"] and subset["total_queried_sites"]==100000
                and len(subset["complete_retained_row_counts"])==3 and set(subset["complete_retained_row_counts"].values())=={10094},
                "Matching all 50 Broad exome scatter outputs or 100,000-site BED/UD/mu subsetting failed")
        require(fit["nonzero_likelihoods"] and fit["selfsm_columns"]==19 and fit["direct_and_packaged_selfsm_bytes_identical"]
                and fit["adjusted_direct_vs_native_absolute_difference"]==0
                and fit["adjusted_direct_vs_packaged_absolute_difference"]==0,
                "Missing successful original whole-exome VerifyBamID and source-adjusted native estimate")
        caller=keyed[v,"haplotype-caller"]
        b2g=keyed[v,"bam-to-gvcf"]
        require(all(keyed[v,k]["all_indexed_vcf_records_equal"] and keyed[v,k]["vcf_records"]>0 for k in
                ("haplotype-caller","bam-to-gvcf","merge-vcfs")) and caller["vcf_records"]==10658
                and b2g["vcf_records"]==3848 and keyed[v,"merge-vcfs"]["vcf_records"]==10658
                and caller["empty_bamout_placeholder"] and len(b2g["matching_picard_metric_table_lines"])==2
                and all(n>1 for n in b2g["matching_picard_metric_table_lines"].values()),
                "Original indexed gVCF records, merged/reblocked outputs or Picard metric tables differ")
        giab=caller["giab"]
        require((giab["truth_nonreference_genotypes"],giab["observed_nonreference_genotypes"],giab["common_position_reference"],
                 giab["same_unphased_genotype"],giab["discordant_unphased_genotype"])==(328,219,194,186,8),
                "The independent genotype benchmark must preserve the original discrepancies at shared genotype keys")
        result[v]={"called_from_aligned_exome":True,"original_entries_compared":sorted(operations),"bam_to_gvcf_task_trace":b2g["task_trace"],
                  "scatter_shards":s["shards"],"scatter_interval_bases":s["interval_bases"],"reference_source_sites":100000,
                  "sites_retained":10094,"selfsm_byte_identical":fit["direct_and_packaged_selfsm_bytes_identical"],
                  "adjusted_contamination_absolute_difference":fit["adjusted_direct_vs_packaged_absolute_difference"],
                  "native_adjustment_absolute_difference":fit["adjusted_direct_vs_native_absolute_difference"],
                  "indexed_gVCF_record_counts":{k:keyed[v,k]["vcf_records"] for k in ("haplotype-caller","bam-to-gvcf","merge-vcfs")},
                  "independent_genotypes":giab,"full_unmapped_bam_workflow_replayed":False}
    return result


def original_diagnostics():
    d=read("ORIGINAL-DIAGNOSTICS.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and set(d["releases"])==set(RELEASES),
            "Missing original input type validation or failed sparse-marker controls")
    out={}
    for version,r in d["releases"].items():
        sparse=r["sparse_panel_case"]
        counts=sparse["counts"]
        require(r["validated_original_root"] and r["root_validation_warnings"]==0 and r["validated_haplotype_caller"]
                and r["root_template_input_fields"]>10 and r["caller_template_input_fields"]>0 and
                sparse["direct_status"]==sparse["packaged_status"]=="Failed" and sparse["original_task_exit"]==1
                and sparse["adapter_exit"]==2 and sparse["warnings_file"] and "Insufficient Available markers" in sparse["diagnostic"]
                and counts["reference_sites"]>counts["shared_sites"]>=counts["after_sanity_check"]>0,
                "The sparse VerifyBamID scientific failure or original root-input/schema check changed")
        out[version]={"validated_original_root":True,"input_fields":r["root_template_input_fields"],
                      "verified_sparse_panel_failure":sparse}
    return out


def original_environment():
    from warp_exome.original_images import IMAGES
    runtime,access,refs=[read("ORIGINAL-"+k+".json") for k in ("RUNTIME","ACCESS","REFERENCES")]
    reports=runtime["linux_images"]
    require(runtime["status"]=="PASS" and runtime["source_revisions"]==RELEASES and str(runtime["engine_version"])=="85"
            and set(runtime["engines"])=={"cromwell-85.jar","womtool-85.jar"} and
            {r["image"]:r["manifest_sha256"] for r in reports}=={"us.gcr.io/"+repo+":"+tag:digest for repo,tag,digest in IMAGES.values()}
            and all(sum(layer["bytes"] for layer in r["layers"])==r["compressed_bytes"]>0 for r in reports),
            "Original Cromwell/WOMtool, release-specific VerifyBamID or Broad container data changed")
    require(access["status"]=="VERIFIED" and access["published_test_replay"]=="SKIPPED" and
            access["public_objects"]==sum(r["status"]==200 for r in access["objects"])==21 and
            access["unavailable_objects"]==sum(r["status"]==401 for r in access["objects"])==9 and len(access["release_inputs"])==4,
            "The access-restricted Broad test inputs must stay distinct from the independent public exome")
    verify_objects(refs["objects"])
    names={r["uri"].rsplit("/",1)[1] for r in refs["objects"]}
    require(refs["status"]=="PASS" and len(names)==14
            and {"warp-3.0.0.tar.gz","warp-3.0.4.tar.gz","HG001_GRCh38_1_22_v4.2.1_benchmark.bed",
                 "HG001_GRCh38_1_22_v4.2.1_benchmark.vcf.gz","Homo_sapiens_assembly38.fasta",
                 "exome_calling_regions.v1.interval_list","exome_evaluation_regions.v1.interval_list"}<=names,
            "Expected immutable releases, GIAB, original reference panels and exome test inputs")
    return {"engine":runtime["engine_version"],"original_image_manifests":{r["image"]:r["manifest_sha256"] for r in reports},
            "published_test_access":{"public_objects":21,"unavailable_objects":9,"replay":access["published_test_replay"],"action":access["action"]},
            "public_reference_objects":len(refs["objects"]),"public_reference_bytes":sum(r["bytes"] for r in refs["objects"])}


def qualify():
    build=check_build()
    releases=release_sources()
    edges=native_edges()
    study=paper_comparisons()
    tasks=study_tasks()
    refs=study_references()
    direct=original_qualification()
    require(all((ROOT/DIR/n).is_file() for n in ("PAPERS.md","WORKFLOW.md","NATIVE.md")),
            "Missing source, command or article qualification guide")
    return {"jar_sha256":PRODUCER,"jar_bytes":build["jar_bytes"],"source_commit":SOURCE_COMMIT,
            "source_sha256":build["source_sha256"],"public_commands":COMMANDS,"native_commands":NATIVE,"upstream_commands":UPSTREAM,
            "released_workflows":releases,"original_environment":original_environment(),"original_comparisons":direct,"native_edge_comparisons":edges,"original_diagnostics":original_diagnostics(),
            "study_aggregate_validation":study,"published_coordinate_tasks_producer_sha256":STUDY_PRODUCER,"published_coordinate_task_comparisons":tasks,"study_references":refs,
            "evidence_sha256":{name:sha((ROOT/DIR/name).read_bytes()) for name in EVIDENCE}}


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize Broad WARP Exome Germline Single Sample next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " Independently, 186 of 194 shared genotype keys matched the GIAB benchmark under literal allele matching. " + STUDY_NOTE + " " + ACTION + " [Commands](warp-exome/WORKFLOW.md) · [Study evidence](warp-exome/PAPERS.md)"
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
            "Prior WARP labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] == role["paragraph_sha256"], "Original methods anchor changed")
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
    summary.update(current_effective_registry=REGISTRY, warp_exome_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_warp(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_warp(papers) == without_warp(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("Broad WARP single-sample germline exomes", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public WARP evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 fixed sources and both applied WARP roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
