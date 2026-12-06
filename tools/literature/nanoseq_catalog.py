"""Recheck NanoSeq's original software, its two paper roles, and the fixed-cohort implementation census."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import maps_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="87fca6fd5f324f14222d1e3e0aad7ce9e2be781e"
DIR="docs/literature/nanoseq/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/nanoseq/WORKFLOW.md","src/main/java/org/jlinalg/cli/NanoSeqCli.java"
NOTICE,TOOL="nanoseq-notice","nanoseq"
NATIVE=["nanoseq "+s for s in ("collect-calls","burden","efficiency")]
UPSTREAM=["nanoseq "+s+"-original" for s in ("tag-bundles","sample-bundles","site-table","call-substitutions","call-indels","run")]
COMMANDS=NATIVE+UPSTREAM
EVIDENCE=["PAPERS-SOURCE-ROLES.json","BUILD.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-COMPARISON.json","ORIGINAL-WORKFLOW.json","ORIGINAL-BRANCHES.json","ORIGINAL-CONTEXTS.json","STUDY-REFERENCES.json","STUDY-COMPARISON.json"]
UPSTREAM_COMMIT="fc6f91e1d438bcb38c80dc9a65cfdf9689d21db7"
DETAIL=("NanoSeq 3.5.5 runs the original whole-library driver or individual stages to tag and sample duplex read bundles, prepare a reference-backed site table and call "
        "somatic substitutions and indels against a matched control. Native Java collects caller partitions, computes observed "
        "and trinucleotide-corrected mutation burden with Poisson intervals, builds unique-site SBS96 profiles, and calculates "
        "duplex sequencing efficiency and duplicate rate from matched merged and deduplicated alignments.")
ACTION=("Supply a matched normal and duplex alignment, matching reference and indexes, and the source filters for the intended stage. "
        "For native burden, use the variant rows, trinucleotide opportunities and masking counts from the same collection. "
        "Keep job count and partition order fixed when comparing corrected burdens because NanoSeq 3.5.5 can change its correction "
        "after sharding even with identical mutations and opportunities. Zero unmasked variants leave the corrected confidence interval "
        "undefined. Read the detailed tables and the VCF "
        "for counts because the original summary can mislabel empty or repeated outcomes. SKIP3 lists missing inputs or software. "
        "FAIL2 records a data or process error. Resolve the reported cause and retry in a new output directory.")
METHODS={
    "P036":("Used cancerit/NanoSeq 3.5.5 to call somatic substitutions and indels in normal tissue following cancer treatment, "
            "using another NanoSeq or whole-genome sample from the same participant as a germline comparator. The validation "
            "compared corrected mutation counts and substitution spectra with a second duplex assay and assessed sequencing efficiency.",
            "Somatic mutation calling and validation in normal tissue"),
    "P111":("Called somatic substitutions and indels in normal oesophageal epithelium after cancer treatment using duplex "
            "reads and matched muscle controls. The authors retained PASS calls, checked contamination and studied mutational burden and signatures.",
            "Duplex somatic variant calling in normal oesophageal tissue"),
}
PAPER_NOTES={
    "P036":"The notebook compares corrected counts to the other assay. Its printed correlation is 0.88, while the prose reports 0.87. Digitized SBS96 cross-assay cosine similarity is 0.904 for kidney and 0.967 for blood. Individual caller observations and opportunities require controlled input.",
    "P111":"Both Figure 1 burden panels agree with the published summaries for all 69 study participants. One age-linked indel value and the 30 mean signature percentages differ under the reported reconstruction. The 31 external controls are separate. Original matched alignments require controlled access.",
}
STUDY_NOTE=" ".join(PAPER_NOTES.values())
PRIORITY=("**Prioritize Broad WARP Exome Germline Single Sample next.** P168 used v3.0.0 to produce single-sample gVCF and CRAM "
          "files on hg38 with ALT contigs. It excluded chrY and MT and used diploid calls on chrX. P230 used v3.0.4 on blood trios before "
          "independent Sanger confirmation of HDAC3 variants. Start with the release-specific WDL, reference intervals, and a public "
          "NA12878 exome control (D5327.NA12878.json) against Genome in a Bottle high-confidence regions. Reuse the existing GATK, Picard and SAMtools executables where their versions match. "
          "MaxQuant remains skipped pending a licensed archive. "
          "[P168](https://doi.org/10.1038/s41588-026-02697-6) · [P230](https://doi.org/10.1016/j.ajhg.2024.06.015) · "
          "[v3.0.0 scientific controls](https://github.com/broadinstitute/warp/tree/02febb52a10c859918760a38b15fac6f7ef3eeea/pipelines/broad/dna_seq/germline/single_sample/exome/test_inputs/Scientific) · "
          "[v3.0.4 WDL](https://github.com/broadinstitute/warp/blob/6d22b41e75a0486f5d15a183d40e5ba1053de33e/pipelines/broad/dna_seq/germline/single_sample/exome/ExomeGermlineSingleSample.wdl)")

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
    from nanoseq.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    source=audit(cache)
    require(source==read("PAPERS-SOURCE-ROLES.json") and source["articles_checked"]==250
            and set(source["applied"])==set(METHODS) and source["reference_name_matches"]=={}
            and source["primary_method_citation"]=={"P036":"CR16","P111":"CR17"}
            and {p:[r["index"] for r in v["paragraphs"]] for p,v in source["applied"].items()}
            =={"P036":[5,51,53,62],"P111":[6,15,24,40,42,68,75]},
            "The fixed-corpus NanoSeq audit must reproduce both applied uses and their source paragraphs")
    return source

PRODUCER="019d71e2a078fa8ab591e0ae1ab3ca5be8feab46da04efd70368c0fda3540e5c"
SOURCE_COMMIT="9795cfcc2408949f520eaf769f2afbc293982787"

def check_build():
    b=read("BUILD.json")
    require(b["status"]=="PASS" and b["jar_sha256"]==PRODUCER and b["jar_bytes"]==250650481
            and b["source_commit"]==SOURCE_COMMIT and b["previous_regional_package"]["commands"]==8
            and b["previous_regional_package"]["jar_sha256"]=="edbba1fb5e0fb35a586f85664c77cd81f902bcec39f61a20ee1a7036cd3d4317","The NanoSeq results require the verified scientific producer")
    modules=["Cli","Collect","Efficiency","Native","Original","Pipeline"]
    tests={"NanoSeqCliTest":4,"NanoSeqEfficiencyTest":3,"NanoSeqNativeTest":4,"NanoSeqPipelineTest":2}
    require(b["local_tests"]=={"org.jlinalg.cli."+k:v for k,v in tests.items()} and len(b["tested_jar_class_hashes"])==13
            and all("org/jlinalg/cli/NanoSeq"+s+".class" in b["tested_jar_class_hashes"] for s in modules),
            "Missing focused tests or compiled normal-entry classes")
    source=["src/main/java/org/jlinalg/cli/NanoSeq"+s+".java" for s in modules]
    source+=["src/test/java/org/jlinalg/cli/"+s+".java" for s in tests]
    source+=["src/main/java/org/jlinalg/cli/JLinAlgCli.java",DIR+"NATIVE.md",DIR+"WORKFLOW.md","tools/literature/nanoseq/qualify_package.py"]
    require(b["source_sha256"]=={p:sha(subprocess.check_output(["git","cat-file","blob",SOURCE_COMMIT+":"+p],cwd=ROOT)) for p in source},
            "A tested implementation, guide, or regression differs from its published source")
    outcomes={"released-collector":0,"released-zero-burden":0,"constructed-positive-burden":0,"interrupted-partition":2,"bad-option":2,
              **{s:3 for s in ("missing-substitution-runtime","missing-workflow-input","missing-site-input","missing-indel-input","missing-tag-input","missing-sample-input","missing-efficiency-input")}}
    require({k:v["exit_code"] for k,v in b["packaged_cases"].items()}==outcomes
            and b["packaged_cases"]["released-zero-burden"]["status"]=="completed-with-warnings"
            and b["released_collection_rows"]=={"variants":0,"mismatches":1,"pyrvsmask":40,"callvsqpos":454,"burdens":2,"coverage":1,"readbundles":18},
            "The released negative, successful positive, and skip/error controls must remain distinct")
    return b

def software_references():
    from yak_catalog import verify_references
    r=read("ORIGINAL-REFERENCES.json")
    verify_references(r["objects"])
    require(r["status"]=="PASS" and r["source_revision"]==UPSTREAM_COMMIT and len(r["sources"])==10
            and len(r["original_test_members"])==19 and len(r["objects"])==1
            and r["objects"][0]["sha256"]=="676158cc3638d682a68a348581b19f0fca99c32d133d48bddcc907bdf52d944e"
            and r["original_test_members"]["test/variant.control"]["sha256"]==read("BUILD.json")["released_caller_sha256"],
            "Missing released caller/alignments, dependency sources or immutable GCS restoration")
    return {"upstream_and_dependency_archives":len(r["sources"]), "original_fixture_files":19,
            "bytes":r["objects"][0]["bytes"],"generation":r["objects"][0]["generation"]}

def runtime():
    r=read("ORIGINAL-RUNTIME.json")
    order=["dsa","variantcaller","bamaddreadbundles","randomreadinbundle"]
    require(r["status"]=="PASS" and r["source_version"]=="3.5.5" and r["source_revision"]==UPSTREAM_COMMIT
            and r["source_license"]=="AGPL-3.0" and r["python_driver_embedded_version"]=="3.5.4"
            and all(r["original_tests"][s]=={"fixture_driver":"test/run"+str(i),"exit":0,"expected_output_comparison":True}
                    for i,s in enumerate(order,1))
            and all(s in r["binaries_and_scripts"] for s in [*order,"indelCaller_step1.pl","indelCaller_step2.pl","indelCaller_step3.R","efficiency_nanoseq.pl","nanoseq_results_plotter.R"]),
            "Missing original scientific stages or authentic tagged controls")
    return {k:r[k] for k in ("source_version","source_revision","python_driver_embedded_version","source_license","original_tests")}

def original():
    d=read("ORIGINAL-COMPARISON.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and d["source_version"]=="3.5.5"
            and set(d["cases"])=={"genuine","constructed"},"Release controls must run all native/original commands on the qualified JAR")
    checked={}
    for key,counts in (("genuine",0),("constructed",7)):
        case=d["cases"][key]
        require(all(v["exit"]==0 for v in case["status"].values()) and set(case["status"])=={"site","sub","indel","collect","burden"}
                and case["sites"]["complete_rows_equal"] and case["sites"]["same_sequence"] and case["sites"]["rows"]>0
                and case["variants"]["complete_rows_equal"] and case["variants"]["same_sequence"]
                and case["coverage"]["complete_rows_equal"] and case["coverage"]["same_sequence"],
                "Incomplete site matrix, coverage, substitution or terminal status comparison")
        loci=int(counts>0)
        indels=case["indels"]
        require(all(r["complete_rows_equal"] for r in indels.values()) and set(indels)=={"candidates","calls","filtered"}
                and indels["filtered"]["pass"]==counts and indels["filtered"]["unique_alleles"]==loci
                and indels["filtered"]["tabix_region_all_records_equal"] and case["variants"]["unique_substitution_loci"]==loci,
                "Raw, filtered and region-query indel controls or unique substitution counts changed")
        collection=case["collection"]
        require(set(collection)=={s+".csv" for s in ("variants","mismatches","pyrvsmask","callvsqpos","burdens","coverage","readbundles")}
                and all(r["complete_rows_equal"] and r["same_sequence"] for r in collection.values())
                and collection["variants.csv"]["data_rows"]==counts,
                "Missing source CSV, read-bundle multiplicity, or ordered partition data")
        tables={"mut_burden.tsv":(2,10),"obs_burdens.pre_vs_post_masking.tsv":(2,10)}
        if counts:
            tables.update({"trint_counts_and_ratio2genome.tsv":(32,64),"trint_subs_obs_corrected.tsv":(96,192)})
        require(set(case["burden"])==set(tables) and all(r["all_labels_and_values_equal"] and
                (r["rows"],r["numeric_fields"])==tables[n] for n,r in case["burden"].items())
                and case["observed_burden"]["events"]==counts, "Source Poisson limits, mask status, rates or SBS96 profiles differ")
        if not counts:
            require(case["corrected_burden"]["lower"] is None and case["corrected_burden"]["upper"] is None
                    and all(v["warnings_file"] for k,v in case["status"].items() if k!="site"),
                    "An authentic empty call or undefined corrected interval must remain visible")
        checked[key]={"site_rows":case["sites"]["rows"],"caller_rows":case["variants"]["rows"],"coverage_rows":case["coverage"]["rows"],
                      "substitution_observations":counts,"unique_substitutions":loci,"passing_indel_records":indels["filtered"]["pass"],
                      "unique_passing_indels":indels["filtered"]["unique_alleles"],"native_profile_rows":sum(v[0] for v in tables.values())}
    require(set(d["bundle_bams"])=={"tagged","sampled"} and all(r["complete_rows_equal"] and r["same_sequence"]
            and r["alignment_records"]>0 for r in d["bundle_bams"].values()),"Missing complete source read-bundle BAM comparisons")
    eff=d["efficiency"]
    require(set(eff)=={"efficiency","panel"} and all(r["all_stable_metrics_equal"] and r["bundles"]["complete_rows_equal"]
            and set(r["original_only"])=={"GC_BOTH","GC_SINGLE","PDF"} for r in eff.values())
            and {"EFFICIENCY","DUPLICATE_RATE","TOTAL_RBS","OK_RBS(2+2)"}<=set(eff["efficiency"]["stable_metrics"])
            and "ON+NEAR_FRACTION" in eff["panel"]["stable_metrics"],"Missing either native original-efficiency comparison")
    return dict(cases=checked,read_bundle_bams={k:v["alignment_records"] for k,v in d["bundle_bams"].items()},
                native_efficiency=eff["efficiency"]["stable_metrics"],original_only_efficiency=eff["efficiency"]["original_only"])

def paper_comparisons():
    d=read("STUDY-COMPARISON.json")
    require(d["status"]=="PASS" and set(METHODS)<=set(d),"Missing public independent paper comparisons")
    p=d["P036"]; e=d["P111"]
    require(p["software_version"]=="3.5.5" and p["study_samples"]==27 and p["historical_refit"] is False
            and p["targeted_variant_table_rows"]==175469 and (p["headline_targeted_samples"],p["headline_patients"])==(168,22),
            "The NanoSeq validation subset and the larger independent targeted assay must remain distinct")
    b=p["burden"]; s=p["spectra"]
    require((b["prose_r"],b["prose_p"],b["printed_panel_C_r"],b["printed_panel_C_p"])==(.87,2.7e-6,.88,1.4e-6)
            and b["exact_point_table_available"] is False and "muts" in b["axes"] and s["raw_NanoSeq_96_channels_available"] is False
            and set(s["comparisons"])=={"blood","kidney"} and all(v["channels"]==96 and v["targeted_SNVs_VAF_below_0_005"]>0
            and v["targeted_table_vs_notebook"]>.995 and v["NanoSeq_notebook_vs_published_plot"]>.995 for v in s["comparisons"].values()),
            "Preserve the panel/prose discrepancy, the plotted axes, and the independent targeted SBS96 reconstruction")
    require((e["enrolled"],e["retained"],e["external_controls"],e["source_table_rows"])==(70,69,31,69)
            and e["historical_refit"] is False and e["software_version"] is None,
            "The retained cohort, external comparator and unspecified historical program version must remain distinct")
    comparisons=e["comparisons"]
    required={"Fig1d","Fig1f","ED1d","ED1g","ED1e_plus_ED1f_vs_total_indel","ED1h_indel_SBS_ratio",
              "ED3_de_novo_signatures","ED4_deconvolved_signatures","Fig1e_group_mean_signature_percent"}
    require(set(comparisons)==required and all(v["values"]>0 and 0<=v["within_tolerance"]<=v["values"] for v in comparisons.values()),
            "Missing a published variant-burden, age, signature or study-wide source-data comparison")
    require(all(comparisons[k]["values"]==comparisons[k]["within_tolerance"] for k in required-{"ED1g","Fig1e_group_mean_signature_percent"})
            and (comparisons["ED1g"]["values"],comparisons["ED1g"]["within_tolerance"],comparisons["ED1g"]["age"]["exact"])==(69,68,69)
            and (comparisons["Fig1e_group_mean_signature_percent"]["values"],comparisons["Fig1e_group_mean_signature_percent"]["within_tolerance"])==(30,0)
            and 4.93<comparisons["Fig1e_group_mean_signature_percent"]["max_abs_difference"]<4.95,
            "Preserve the discordant age-linked indel value and published signature-proportion differences")
    return {"P036":{"NanoSeq_validation_samples":27,"targeted_assay_table_rows":175469,
                    "prose_pearson_r":b["prose_r"],"printed_pearson_r":b["printed_panel_C_r"],
                    "spectra":{k:{"channels":v["channels"],"plotted_cross_assay_cosine":v["cross_assay_from_published_plot"]}
                               for k,v in s["comparisons"].items()},"historical_refit":False},
            "P111":{"enrolled":70,"retained":69,"external_controls":31,"source_comparisons":{k:{"values":v["values"],
                    "within_tolerance":v["within_tolerance"]} for k,v in comparisons.items()},"historical_refit":False}}

def whole_pipeline():
    d=read("ORIGINAL-WORKFLOW.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and d["source_version"]=="3.5.5"
            and set(d["cases"])=={"genuine","constructed"},"The complete original driver must use the final package")
    figures=0
    for key,n in (("genuine",0),("constructed",7)):
        r=d["cases"][key]
        require(list(r["stages"])==["cov","part","dsa","var","indel","post"] and all(v["original_exit"]==0
                and v["packaged_settings_equal"] for v in r["stages"].values()),"Original workflow stages or their settings differ")
        alleles=r["manifest_allele_counts"]
        require(all(alleles[f]==n for f in ("substitution_vcf_records","pass_substitution_observations","indel_vcf_records","pass_indel_observations"))
                and all(alleles[f]==int(n>0) for f in ("distinct_substitution_alleles","distinct_pass_substitution_alleles","distinct_indel_alleles","distinct_pass_indel_alleles")),
                "Observed VCF rows and distinct passing alleles must remain distinguishable")
        products=r["products"]
        require(r["substitution_observations"]==r["passing_indel_observations"]==n and r["distinct_substitution_loci"]==int(n>0)
                and (r["output_files"],r["unmasked_opportunities"])==((29,2333) if key=="genuine" else (36,2319)) and (n>0 or r["warnings_file"])
                and all(products[f]["tabix_region_all_records_equal"] and products[f]["pass"]==n
                        for f in ("results.muts.vcf.gz","results.indel.vcf.gz")),
                "Original full-library variant calls, opportunities, index access or empty warnings differ")
        for f,comp in products.items():
            if f.endswith(".pdf"):
                require(comp["all_pixels_identical_at_96dpi"] and len(comp["page_sha256"])==comp["pages"]>0,
                        "Original complete-driver report image changed")
                figures+=1
            else:
                require(comp["complete_rows_equal"],"Complete original product differs: "+f)
        require({"variants.csv","burdens.csv","pyrvsmask.csv","results.mut_burden.tsv","summary.txt"}<=set(products)
                and r["output_files"]>=len(products)>0,"Missing original complete-driver scientific result")
    require(figures>0 and "empty" in d["warning"] and "unique" in d["warning"],"Missing original summary caveat or PDF parity")
    return {k:{"stages":list(r["stages"]),"scientific_files":r["output_files"],"substitution_observations":r["substitution_observations"],
               "passing_indel_observations":r["passing_indel_observations"],"unmasked_opportunities":r["unmasked_opportunities"],
               "pdf_figures":sum(n.endswith(".pdf") for n in r["products"])} for k,r in d["cases"].items()}


def branch_qualification():
    d=read("ORIGINAL-BRANCHES.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and set(d["cases"])=={"both","indels","substitutions"},
            "Missing original branch or partition-specific validation")
    for name,(jobs,files) in {"substitutions":(1,27),"indels":(1,2),"both":(2,36)}.items():
        branch=d["cases"][name]
        stages=branch["stages"]
        require(branch["original_exit"]==branch["packaged_exit"]==0 and branch["call_types"]==name and
                (branch["jobs"],branch["threads"],branch["output_files"])==(jobs,jobs,files)
                and ("var" in stages)==(name!="indels") and ("indel" in stages)==(name!="substitutions")
                and all(v["original_exit"]==0 and v["packaged_settings_equal"] for v in stages.values())
                and branch["warnings_file"],"Missing caller-specific products, original settings, empty-result or sharding warning")
        for f,v in branch["products"].items():
            require(v["all_pixels_identical_at_96dpi"] if f.endswith(".pdf") else v["complete_rows_equal"],
                    "A selected-caller or repartitioned product differs from its matched direct original")
    two=d["cases"]["both"]
    diff=d["original_partition_effect"]
    require(two["warning"]["file_present"] and two["warning"]["mentions_partition_or_shard"] and two["warning"]["console_mentions_partition_or_shard"]
            and two["substitution_observations"]==two["passing_indel_observations"]==7 and two["unmasked_opportunities"]==2319
            and diff["keyed_unmasked_context_counts_identical"] and diff["context_keys"]==32
            and diff["first_occurrence_order_identical"] is False and diff["observed_estimate_and_confidence_bounds_identical"]
            and abs(diff["one_job_corrected_count"]-3.68496377941515)<1e-11 and abs(diff["two_jobs_corrected_count"]-4.6756639578579)<1e-11,
            "Sharding preserves uncorrected calls but changes the original positional genomic correction")
    return {"selected_callers":list(d["cases"]),"multiple_jobs_checked":2,"original_partition_effect":diff}


def reference_contexts():
    d=read("ORIGINAL-CONTEXTS.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER and d["source_total"]==2861326455
            and d["all_four_original_default_tables_byte_identical"] and len(d["tables"])==4
            and all(v["all_labels_and_values_equal"] for v in d["tables"].values()),
            "The explicit genome context input must recover all source R and native default tables")
    return {"genomic_background_total":d["source_total"],"matched_files":len(d["tables"])}


def qualify():
    build=check_build()
    scientific=original()
    pipeline=whole_pipeline()
    branches=branch_qualification()
    study=paper_comparisons()
    from yak_catalog import verify_references
    refs=read("STUDY-REFERENCES.json")
    verify_references(refs["objects"])
    require(refs["status"]=="PASS" and len(refs["objects"])==15 and sum(r["bytes"] for r in refs["objects"])==refs["total_bytes"]==48909730
            and all((ROOT/DIR/n).is_file() for n in ("NATIVE.md","WORKFLOW.md","PAPERS.md")),
            "Missing original paper data restoration or native implementation, CLI and validation guide")
    return {"jar_sha256":PRODUCER,"jar_bytes":build["jar_bytes"],"source_commit":SOURCE_COMMIT,"source_sha256":build["source_sha256"],
            "public_commands":COMMANDS,"native_commands":NATIVE,"upstream_commands":UPSTREAM,"original_runtime":runtime(),
            "original_references":software_references(),"original_scopes":scientific,"whole_library_original":pipeline,"caller_branches":branches,"explicit_genomic_contexts":reference_contexts(),
            "paper_comparisons":study,"study_reference_objects":len(refs["objects"]),"study_reference_bytes":refs["total_bytes"],
            "evidence_sha256":{n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE}}


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize NanoSeq somatic variant calling next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + STUDY_NOTE + " " + ACTION + " [Commands](nanoseq/WORKFLOW.md) · [Study evidence](nanoseq/PAPERS.md)"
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
            "Prior NanoSeq labels or family count changed")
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
    summary.update(current_effective_registry=REGISTRY, nanoseq_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_nanoseq(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_nanoseq(papers) == without_nanoseq(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("NanoSeq somatic mutation calling, burden and duplex efficiency", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public NanoSeq evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 fixed sources and both applied NanoSeq roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
