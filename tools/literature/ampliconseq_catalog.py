"""Qualify the CRUK-CI targeted sequencing workflow and the fixed paper corpus."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import ampliconarchitect_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
BASE="43729daf331b0fc8bb2ac17a5c1da2582dffbc53"
DIR="docs/literature/ampliconseq/"
SOURCE,SCOPE,REGISTRY=[DIR+s for s in ("PAPERS-SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
GUIDE,ENTRY="literature/ampliconseq/WORKFLOW.md","src/main/java/org/jlinalg/cli/AmpliconSeqCli.java"
TOOL,NOTICE="ampliconseq-crukci","ampliconseq-crukci-notice"
NATIVE=["ampliconseq "+x for x in ("group-targets","pileup-fractions","apply-noise","replicate-confidence")]
UPSTREAM=["ampliconseq "+x for x in ("run-original","fit-noise-original")]
COMMANDS=NATIVE+UPSTREAM
REVISION="48e81e68c12eac2e161b5fda80a6fbfed77eb709"
PRODUCER="a4e61d6b936a6385649e21e5d88ef65eaefd43bf275c8021c55ba38ac81ec910"
STUDY_PRODUCER="afba0013f9dcd555f55284c7b3de875df0cc06830285a8d18fe0f7e9c9d82776"
STUDY_IMPLEMENTATION="af158b5c9ed678545e4f824c4bbbd5348e19ee94"
RECHECK_PRODUCER="3b8b38ddd1fe917bec4a09e2c93b64a34daf78f1fcb7d8c9fa0422799e1a7ec3"
IMPLEMENTATION="5493de8b85628998477496842b353d19d5a8d86e"
EVIDENCE=["PAPERS-SOURCE-ROLES.json","BUILD.json","PANEL-COMPARISON.json","NATIVE-COMPARISON.json",
          "ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-INDEX-EVIDENCE.json","ORIGINAL-NOISE.json","ORIGINAL-COMPARISON.json",
          "STUDY-COMPARISON.json","STUDY-GROUPING-RECHECK.json","STUDY-REFERENCES.json"]
DETAIL=("Native Java groups overlapping amplicons, joins per-library base counts, applies fitted position and library noise thresholds, "
        "and assigns replicate confidence. The pinned CRUK-CI release 1.0 provides the original Nextflow workflow and the R beta-noise estimator. The original VarDict route completed 264 tasks on the 377-target human panel. HaplotypeCaller and Mutect2 each completed 60 tasks on eight targets in four capped libraries. In 12 complete human reference libraries, all 1,520 position-noise flags, 5,858 library-noise flags and 3,627 confidence labels matched the original.")
ACTION=("Use a panel and reference from the same assembly, and place a matching BAI or CSI beside each coordinate-sorted BAM. Preserve the two studies’ distinct minimum allele fractions and their separate downstream filters. "
        "Release 1.0 reads caller depth as text when assigning confidence. SKIP3 identifies missing inputs or runtimes. FAIL2 reports invalid data or an original program failure.")
METHODS={
    "P056":("Used VarDict within ampliconseq on paired GRCm39-aligned reads with a 1% minimum allele fraction; filtered calls by read and overlapping amplicon support.",
            "Targeted mutation calling in mouse intestine"),
    "P165":("Used ampliconseq with a 0.01% minimum allele fraction and position-specific noise thresholds as an independent check on replicate-based calls.",
            "Targeted sequencing confirmation in mouse colitis"),
}
PAPER_NOTES={
    "P056":"The released 1,122 variant allele fractions have a mean of 0.07766, matching the printed 0.078. All nine checked sites in five libraries have at least eight alternate fragments, and three pooled fragment fractions fall below the paper’s 1% threshold. The historical primer intervals and workflow version were unavailable.",
    "P165":"All 844 published calls carry PASS. Of those, 813 exceed the reported site threshold, five are below and 26 have no threshold. Each of six sites checked against deposited reads has support from at least two distinct assays. The complete historical per-library inputs remain unavailable.",
}
PRIORITY=("**Prioritize snpAD for ancient human genome genotyping next.** P025 used v0.3.11 to estimate substitution errors and genotype frequencies and to call two high-coverage ancient genomes. "
          "P045 used chromosome-wise diploid calls with downstream mappability, depth and quality filters. The Vindija archive supplies alignments, published calls and masks for an independent chromosome-level check. "
          "The software URL in the original publication currently fails TLS certificate verification; validate the source archive, release and terms before starting the integration. MaxQuant remains skipped pending a licensed archive. "
          "[P025](https://doi.org/10.1038/s41586-024-08420-x) · [P045](https://doi.org/10.1038/s41586-025-09811-4) · "
          "[Original method](https://doi.org/10.1093/bioinformatics/bty507) · [Vindija reference](https://cdna.eva.mpg.de/neandertal/Vindija/)")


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
    from ampliconseq.study_sources import audit
    verify_fixed_cohort(ROOT,ROOT/DATA,json.loads(baseline(META[0])))
    r=audit(cache)
    require(r==read("PAPERS-SOURCE-ROLES.json") and r["articles_checked"]==250 and set(r["applied"])==set(METHODS),
            "Original CRUK-CI ampliconseq roles must reproduce from all 250 frozen articles")
    return r




def check_native(producer):
    r=read("NATIVE-COMPARISON.json")
    require(r["status"]=="PASS" and r["jar_sha256"]==producer and r["source_commit"]==REVISION and r["release"]=="1.0",
            "Pinned native and original R comparisons required")
    from ampliconseq.native_compare import SOURCES
    require(set(r["cases"])=={"discriminating","observed","observed_whole_libraries"} and r["source_sha256"]==SOURCES,
            "Both observed human-reference and source-boundary controls must be present")
    checks={"pileup_fractions","apply_noise","replicate_confidence"}
    for name,result in r["cases"].items():
        require(set(result)==checks,"Incomplete native stage comparison")
        for stage in checks:
            d=result[stage]
            require(d["ordered_keys_and_fields_equal"] and d["rows"]>0 and d["columns"]>0 and d["maximum_absolute_error"]<=1e-15 and
                    d["numeric_cells"]+d["text_or_missing_cells"]==d["rows"]*d["columns"],"Incomplete source comparison: "+name+" "+stage)
        require(result["replicate_confidence"]["all_wide_labels_equal"] and result["pileup_fractions"]["matched_calls"]>0,
                "Matched pileup alleles and full-summary confidence labels must agree")
    observed=r["cases"]["observed"]
    require((observed["pileup_fractions"]["rows"],observed["pileup_fractions"]["matched_calls"],
             observed["apply_noise"]["rows"],observed["apply_noise"]["position_noise_rows"],
             observed["apply_noise"]["library_noise_rows"],observed["replicate_confidence"]["rows"])==
            (6596,6392,6596,0,2284,3298) and observed["replicate_confidence"]["confidence_classes"]==
            {"high":9,"medium":493,"low":2796},"Complete four-library human control changed")
    full=r["cases"]["observed_whole_libraries"]
    require((full["pileup_fractions"]["rows"],full["pileup_fractions"]["matched_calls"],
             full["apply_noise"]["rows"],full["apply_noise"]["position_noise_rows"],full["apply_noise"]["library_noise_rows"],
             full["replicate_confidence"]["rows"])==(10881,10260,10881,1520,5858,3627) and
            full["replicate_confidence"]["confidence_classes"]=={"high":14,"medium":847,"low":2766},
            "Complete release estimates and genuine position/replicate decisions must agree in all 12 human control libraries")
    edge=r["cases"]["discriminating"]
    require(tuple(edge[k]["rows"] for k in ("pileup_fractions","apply_noise","replicate_confidence"))==(11,19,8)
            and (edge["apply_noise"]["position_noise_rows"],edge["apply_noise"]["library_noise_rows"])==(6,2)
            and edge["replicate_confidence"]["confidence_classes"]=={"low":3,"medium":1,"high":3,"undefined":1},
            "Repeated keys, equal thresholds, missing observations or text-depth R comparisons changed")
    text=r["quoted_tab_output"]
    require(text["native_preserves_embedded_tab_in_one_quoted_field"] and text["surrounding_space_trimmed_in_both"]
            and text["original_columns"]==text["native_columns"]==10 and text["literal_original_row_fields"]==11,
            "Readr whitespace or the ragged original row must be explicitly accounted for")
    p=read("PANEL-COMPARISON.json")
    require(p["jar_sha256"]==producer and p["status"]=="PASS" and p["upstream_release"]=="1.0" and
            (p["panel_amplicons"],p["chromosomes"],p["groups"],p["fully_matched_tables"],p["byte_identical_tables"])==(377,14,6,13,13),
            "The complete public 377-target panel must reproduce the original R assignments and all BED files")
    return {"tables":r["cases"],"embedded_tab":text,"panel":p}


def check_build():
    b=read("BUILD.json")
    require(b["status"]=="PASS" and b["hosted_actions_used"] is False and b["jar_bytes"]==251001263 and b["jar_sha256"]==PRODUCER,
            "Require an identified, locally built producer")
    commit=b["tested_implementation_commit"]
    require(commit==IMPLEMENTATION and len(b["windows_checks"])==6 and set(b["packaged_commands"])=={x.split()[1] for x in COMMANDS},
            "Require immutable implementation and all declared entry points")
    tests=b["unit_and_regression_test_counts"]
    require(tests=={"org.jlinalg.cli.AmpliconSeqNativeTest":4,"org.jlinalg.cli.AmpliconSeqWorkflowTest":4},
            "Native and workflow focused regression controls changed")
    java=["AmpliconSeqCli","AmpliconSeqNative","AmpliconSeqNativeFractions","AmpliconSeqOriginal","AmpliconSeqPanel","JLinAlgCli"]
    resource=["org/jlinalg/ampliconseq/"+r for r in ("original.py","release.json")]
    names=["src/main/java/org/jlinalg/cli/"+s+".java" for s in java]
    names+=["src/test/java/"+s.replace(".","/")+".java" for s in tests]
    names+=["src/main/resources/"+s for s in resource]
    hashes={name:sha(subprocess.check_output(["git","cat-file","blob",commit+":"+name],cwd=ROOT)) for name in names}
    for name in ("AmpliconSeqPanel","AmpliconSeqNative","AmpliconSeqNativeFractions"):
        path="src/main/java/org/jlinalg/cli/"+name+".java"
        require(hashes[path]==sha(subprocess.check_output(["git","cat-file","blob",STUDY_IMPLEMENTATION+":"+path],cwd=ROOT)),
                "The originally tested native method differs between the observed paper and final producer")
    entries=b["verified_packaged_entries"]
    require(len(entries)==17 and all("org/jlinalg/cli/"+cl+".class" in entries for cl in java)
            and all(entries[r]==hashes["src/main/resources/"+r] for r in resource),"Original method resources or compiled classes differ")
    native_classes={p:h for p,h in entries.items() if p.startswith(("org/jlinalg/cli/AmpliconSeqNative","org/jlinalg/cli/AmpliconSeqPanel"))}
    expected={STUDY_PRODUCER:"18f9f5fe795317a9382f716c60c236ff93a93e21",RECHECK_PRODUCER:"d3a24e1813f013fd19ec2165257d50ad45a62ce3"}
    require({v["jar_sha256"]:v["receipt_commit"] for v in b["previous_producers"]}==expected and
            all(v["native_entries_byte_identical"] for v in b["previous_producers"]),"Missing historical producer or native-byte proof")
    for producer,publication in expected.items():
        earlier=json.loads(subprocess.check_output(["git","cat-file","blob",publication+":"+DIR+"BUILD.json"],cwd=ROOT))
        require(earlier["jar_sha256"]==producer and native_classes=={p:h for p,h in earlier["verified_packaged_entries"].items()
                if p.startswith(("org/jlinalg/cli/AmpliconSeqNative","org/jlinalg/cli/AmpliconSeqPanel"))},
                "Compiled native scientific classes must be identical across study and final artifacts")
    return dict(b,source_sha256=hashes)


def check_study():
    r=read("STUDY-COMPARISON.json")
    require(r["status"]=="PASS" and r["jar_sha256"]==STUDY_PRODUCER,
            "Both study validations must identify the independently tested packaged artifact")
    a,b=r["P056"],r["P165"]
    require((a["amplicon_runs"],a["selected_sequencing_runs"],a["checked_sites"])==(450,5,9) and
            (a["reported_vafs"]["rows"],a["reported_vafs"]["unique_samples"],a["reported_vafs"]["printed_mean"])==(1122,394,.078),
            "Published distribution or matched library/site counts differ in P056")
    rc=a["read_comparison"]
    require(rc["sites_with_at_least_five_alt_fragments"]==9 and rc["all_per_read_bases_match_samtools"] and
            rc["original_vaf_compared_sites"]==0 and rc["sites_assigned_to_two_published_designs"] is None,
            "P056 independent fragment support and missing historical primer/site-level inputs must remain visible")
    require((b["amplicon_runs"],b["unique_call_rows"],b["distinct_sample_ids"],b["unique_grcm39_reference_alleles_verified"])==(231,844,202,799) and
            b["published_site_threshold_comparison"]=={"above":813,"below":5,"missing":26} and
            b["published_filters"]=={"PASS":844} and b["all_baf_at_least_paper_cutoff"],
            "Complete P165 calls, available thresholds, original tags and reference alleles must be checked")
    require(b["design"]["exact_contiguous_mm39_lifts"]==1095 and set(b["grouping"])=={"Inflammation_1","Inflammation_2","all-panels"} and
            all(x["matched_files"]==17 and x["complete_ordered_bytes_equal"] for x in b["grouping"].values()),
            "Published mouse primer panels must be reconciled to the assembly and tested against the original R grouping tables")
    c=b["read_comparison"]
    require(c["libraries"]==4 and c["total_read_pairs"]==1530779 and c["exact_unique_complete_primer_pair_assignments"]==1223740 and
            c["sites_supporting_two_or_more_distinct_assays"]==c["examined_sites"]==6 and
            c["max_absolute_difference_from_original_baf"]<.0033 and not b["additional_whole_genome_attempt"]["secondary_genomewide_results_admitted"],
            "P165 complete primer comparisons and unreproduced full-cohort steps must be identified")
    again=read("STUDY-GROUPING-RECHECK.json")
    require(again["status"]=="PASS" and (again["corrected_producer"]["sha256"],again["corrected_producer"]["bytes"])==(RECHECK_PRODUCER,251000952) and
            again["previous_producer"]["sha256"]==STUDY_PRODUCER and
            again["previous_producer"]["comparison_sha256"]==sha((ROOT/DIR/"STUDY-COMPARISON.json").read_bytes()) and
            again["normal_cli_exits"]==[0,0,0] and again["comparisons"]["original_R_to_corrected_complete_files"]==51 and
            again["comparisons"]["previous_package_to_corrected_complete_files"]==51 and again["comparisons"]["byte_differences"]==0 and
            all(x["complete_ordered_bytes_equal"] and x["all_bed_coordinates_verified"] and x["matched_files"]==17
                for x in again["panels"].values()), "Must verify all 51 original and earlier mouse panel outputs on the final producer")
    return {"P056":a,"P165":b,"study_producer":STUDY_PRODUCER,"final_grouping_recheck":again}


def check_original():
    r=read("ORIGINAL-COMPARISON.json")
    require(r["status"]=="PASS" and r["jar_sha256"]==PRODUCER and r["release"]=="1.0" and r["commit"]==REVISION and
            r["minimum_allele_fraction"]==.01 and r["vep_annotation"] is False,"The observed public control must use release-matched callers")
    a=r["alignment"]
    require((a["libraries"],a["total_records"],a["mapped_records"],a["reference_contigs"])==(12,44205414,43987858,86),
            "Original GRCh37 matched biological reads and their complete preparation must be verified")
    cases=r["cases"]
    require(set(cases)=={"vardict","haplotypecaller","mutect2"},"All three original caller choices must be named with actual tested scope")
    for k,c in cases.items():
        libraries=12 if k=="vardict" else 4
        require(c["status"]=="PASS" and c["direct_exit"]==c["packaged_exit"]==0 and
                c["direct_tasks"]==c["packaged_tasks"] and c["direct_tasks"]>0 and c["all_task_exits_zero"] and
                c["task_name_multiplicities_equal"] and c["all_table_rows_equal"] and
                c["all_vcf_records_equal"] and c["all_vcf_declaration_headers_equal"] and c["vcf_files"]==libraries and
                c["packaged_libraries"]==libraries and c["vep_disabled_warning"] and
                not c["figure_mismatches"] and c["qc_report"]["html_structure_equal"] and c["scientific_files"]>0,
                "The genuine source and packaged graphs must be fully checked for "+k)
    require([(cases[k]["packaged_tasks"],cases[k]["scientific_files"],cases[k]["amplicons"],cases[k]["source_input_reads_complete"])
             for k in ("vardict","haplotypecaller","mutect2")]==[(264,35,377,True),(60,27,8,False),(60,27,8,False)] and
            (cases["vardict"]["variant_records"],cases["vardict"]["variant_summary_rows"],cases["vardict"]["pileup_rows"])==(4307,3627,346356),
            "Exact original full VarDict outputs and the bounded nondefault caller scopes must remain distinct")
    n=read("ORIGINAL-NOISE.json")
    require(n["status"]=="PASS" and n["jar_sha256"]==PRODUCER and n["complete_libraries"]==12 and n["custom_amplicons"]==8
            and n["bounded_pileup_rows"]>0 and set(n["cases"])=={"default_full_candidate_restricted","custom_eight_source_amplicons"},
            "Genuine original noise estimation must cover both the complete and controlled subset configurations")
    for name,v in n["cases"].items():
        require(v["status"]=="PASS" and v["direct_exit"]==v["packaged_exit"]==0 and
                all(v[t]["all_keys_and_text_values_equal"] for t in ("position","library")),
                "Incomplete fitted threshold comparisons for "+name)
    require(n["bounded_pileup_rows"]==7440 and [(x["position"]["defined_values"],x["library"]["defined_values"]) for x in
            (n["cases"]["default_full_candidate_restricted"],n["cases"]["custom_eight_source_amplicons"])]==[(635,115),(707,128)],
            "Ensure both true site and library estimates were exercised")
    idx=read("ORIGINAL-INDEX-EVIDENCE.json")
    require(idx["status"]=="SOURCE_BEHAVIOR_CONFIRMED" and idx["producer_sha256"]==RECHECK_PRODUCER and
            idx["source_failed_extraction_tasks"]==4 and idx["source_failed_extraction_process_exit_codes"]==["0"] and
            idx["workflow_returned_nonzero_on_missing_expected_bam"] and idx["adapter_exit_code"]==2,
            "Must preserve the original missing-index extractor false-success and the resulting graph failure")
    return {"human_input":r["human_input"],"alignment":a,"cases":cases,"standalone_noise":n["cases"],"index_evidence":idx}


def check_runtime():
    r=read("ORIGINAL-RUNTIME.json")
    require(r["status"]=="PASS" and r["commit"]==REVISION and r["release"]=="1.0" and r["license"]=="MIT" and
            r["nextflow"]=="25.10.0" and r["image"]["manifest_sha256"]=="e16be549da80bf369330521adff640cb01d7ed7a3190f5f0898aeaf8fd35585d"
            and len(r["packages"])>400,"Require the actual source, Nextflow engine, original image and package inventory")
    d=read("ORIGINAL-DIAGNOSTICS.json")
    require(d["status"]=="PASS" and d["jar_sha256"]==PRODUCER,"Mismatch in the true original diagnostic producer")
    cases=d["cases"]
    require(cases["non_estimable"]=={"original_exit":0,"packaged_exit":0,"all_headers_equal":True,
                                     "source_header_only_tables":2,"visible_warning":True} and
            cases["invalid_fit"]=={"original_exit":1,"packaged_exit":2} and
            cases["missing_r"]["packaged_exit"]==cases["missing_vep"]["packaged_exit"]==3 and
            cases["missing_vep"]["action_names_release_cache"],"Missing original no-fit and genuine prerequisite controls")
    alias=cases["aliased_input"]
    require((alias["packaged_exit"],alias["source_tasks_completed"],alias["genuine_extraction_tasks"],alias["input_alias_digests_verified"])
            ==(0,60,12,13) and set(alias["source_index_naming_forms"])=={"stem.bai","name.bam.bai","stem.csi","name.bam.csi"} and
            cases["missing_bam_index"]=={"packaged_exit":3,"action_to_restore_or_build_index":True} and
            cases["forced_timeout"]["packaged_exit"]==2 and cases["forced_timeout"]["owned_process_exited"] and
            not cases["forced_timeout"]["temporary_files_or_links_published"],"Missing genuine alias, index or timeout evidence")
    return {"release":r["release"],"revision":r["commit"],"license":r["license"],"nextflow":r["nextflow"],
            "oci_manifest_sha256":r["image"]["manifest_sha256"],"diagnostics":cases}


def reference_checks(name):
    d=read(name)
    rows=d["objects"]
    require(d["status"]=="PASS" and len({r["uri"] for r in rows})==len(rows)>0
            and all(r["bytes"]>0 and str(r["generation"]).isdigit() and len(r["sha256"])==64
                    and r["full_generation_readback_verified"] for r in rows),
            "Require generation-specific full checksum verification in "+name)
    size=sum(r["bytes"] for r in rows)
    if name=="ORIGINAL-REFERENCES.json":
        require((len(rows),size)==(5,4385861144),"Original GRCh37 sequence, index or 377-target panel changed")
    if name=="STUDY-REFERENCES.json":
        require((len(rows),size,len(d["publisher_sources"]),len(d["read_mates"]))==(5,873959333,7,18)
                and d["gcs_bytes"]==size,"Study public references and independently retrievable study-source counts changed")
    return {"objects":len(rows),"verified_bytes":size}


def qualify():
    build=check_build()
    native=check_native(PRODUCER)
    original=check_original()
    study=check_study()
    require(all((ROOT/DIR/n).is_file() for n in ("NATIVE.md","PAPERS.md","WORKFLOW.md")),"Missing study or command guide")
    return {"jar_sha256":PRODUCER,"jar_bytes":build["jar_bytes"],"source_commit":build["tested_implementation_commit"],
            "source_sha256":build["source_sha256"],"original_source_commit":REVISION,
            "public_commands":COMMANDS,"native_commands":NATIVE,"upstream_commands":UPSTREAM,"native_controls":native,
            "original_scientific_controls":original,"study_aggregate_validation":study,
            "original_runtime":check_runtime(),"original_references":reference_checks("ORIGINAL-REFERENCES.json"),
            "study_references":reference_checks("STUDY-REFERENCES.json"),
            "evidence_sha256":{n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE}}


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize the CRUK Cambridge Institute ampliconseq workflow next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + " ".join(PAPER_NOTES.values()) + " " + ACTION + " [Commands](ampliconseq/WORKFLOW.md) · [Study evidence](ampliconseq/PAPERS.md)"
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
            "Prior Ampliconseq labels or family count changed")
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
    summary.update(current_effective_registry=REGISTRY, ampliconseq_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    notice = ("CRUK-CI ampliconseq targeted variant calling", counts, DETAIL + " " + " ".join(PAPER_NOTES.values()), ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public Ampliconseq evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 fixed sources and both applied Ampliconseq roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
