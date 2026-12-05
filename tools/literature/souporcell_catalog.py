"""Qualify one Souporcell family for donor clustering and cross-well candidate scoring."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import cellex_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "44148b408f86c08308fcd4a4c7033bfe7b7f61e6"
DIR = "docs/literature/souporcell/"
QUAL, REGISTRY = DIR+"ASSIGN-PACKAGED.json", DIR+"REGISTRY.json"
SOURCE = "docs/literature/vireo/SOURCE-ROLES.json"
HANDOVER = previous.HANDOVER
NOTICE = "souporcell-donor-matching-notice"
GUIDE = "literature/souporcell/WORKFLOW.md"
SCOPE = ("Count alleles at supplied sites in an aligned, barcode-tagged BAM with original VarTrix. Run original Souporcell 2.5 genotype clustering and troublet singlet/doublet calling from paired allele-count "
         "matrices and barcodes. Native Java ranks cross-well cluster candidates from two completed run directories. "
         "De novo variant calling, remapping and consensus-genotype inference remain outside these commands.")
PAPER_SCOPES = {
    "P008": "Original genotype clustering and cell assignment are available from supplied allele counts. "
            "The paper reports per-library demultiplexing and gives no Souporcell edition or cross-well matching step.",
    "P032": "Original clustering and native cross-well candidate ranking are available. The paper names output VCFs. "
            "The original matching command additionally consumes row-ordered cluster calls and paired allele-count matrices. "
            "These per-well inputs were absent from the five public author archives.",
}


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, upstream=old["upstream"]+1,
                missing_labels=old["missing_labels"]-1)


def read(name):
    return json.loads((ROOT/name).read_bytes())


def verify_receipts():
    archive=read(DIR+"P032-ARCHIVE.json")
    member=archive["verified_members"]["perturbseq_analysis_pipeline_final/meta_data/all_cells_donor_demux_out.csv"]
    require(len(archive["archives"]) == 5 and member["bytes"] == 32481414
            and member["member_sha256"] == "04a0b74c9cfcedac05e462febf7261ebed14dc58508b6e7f68621ac8445420fb",
            "Original P032 donor assignment archive differs")
    build = read(DIR+"BUILD.json")
    jar = build["jar_sha256"]
    require(len(jar) == 64 and build["status"] == "passed" and build["skipped_tests"] == 0
            and build["targeted_tests_passed"] == {"org.jlinalg.cli.SouporcellAssignTest":4,"org.jlinalg.cli.SouporcellCountTest":3,
                                                  "org.jlinalg.cli.SouporcellMatchTest":6}
            and build["normal_entry_help"] == dict.fromkeys(("assign","count","match"),True), "Incomplete tested Souporcell package")
    assign = read(QUAL)
    require(assign["jar_sha256"] == jar and assign["input"]["variant_rows"] == 3784
            and assign["input"]["barcode_columns"] == 952 and assign["control_settings"]["donors"] == 4,
            "Original genotype-assignment control differs")
    require(assign["tables"].keys() == {"clusters.tsv","clusters_tmp.tsv"} and all(
        t["normal_cli_byte_identical"] and t["independent_repeat_byte_identical"] for t in assign["tables"].values()),
        "Original or packaged cell assignments differ")
    for name,expected in (("missing-runtime",3),("mispaired",2)):
        issue=assign["negative_controls"][name]
        require(issue["exit"] == expected and issue["warnings_file"] and issue["results_withheld"], "Assignment failure control differs")
    require(all(t["data_rows"] == 952 for t in assign["tables"].values())
            and sum(assign["status_counts"].values()) == 952, "Partial original cell assignment")
    calls=assign["call_comparison"]
    require(calls["matched_barcodes_and_assignments"] == 952 and calls["discrepancies"] == 0, "Packaged donor calls differ")
    separate=assign["independent_classification_comparison"]
    require(separate["common_barcodes"] == 952 and separate["matching_donor_on_both_singlets_after_optimal_label_permutation"] == 813
            and separate["both_singlets"] == 822, "Missing independent Vireo comparison")
    count=read(DIR+"COUNT-PACKAGED.json")
    require(count["jar_sha256"] == jar and count["vartrix_sha256"] == "a1e4f5e1dc5937d0b09bfcdcac3970d76a13f9e6beac5fdf10c78f1d6e517417"
            and count["cases"].keys() == {"mapq30_umi","mapq0_umi","mapq0_reads"}, "Incomplete VarTrix runtime comparison")
    for mode,result in count["cases"].items():
        require(result["data_loci"] == 4 and result["barcodes"] == 20 and result["matched_files"] == 4
                and result["all_outputs_byte_identical_to_original"] and (mode == "mapq30_umi" or result["expected_official_matrices_match"]),
                "Incomplete original VarTrix count control: " + mode)
    zero=count["zero_coverage_control"]
    require(zero["original_dimensions"] == [4,1,0] and zero["retained_both_empty_matrices"] and zero["actionable_CB_UB_warning"],
            "Empty supplied-site count control differs")
    match = read(DIR+"MATCH-PACKAGED.json")
    require(match["jar_sha256"] == jar and match["original_commit"] == "12f2cfd5c6ddb97eb4fecbcd8e00340b2fe5b37e"
            and match["original_script_sha256"] == "c8d47d946584bf3259c5f95b017d99d358d8afa1db2ad3dfcbf5140f7cb5ea56",
            "Mismatched candidate package or release")
    require(match["status"] == "passed" and len(match["empirical"]) == 2, "Incomplete paired original comparison")
    for logical in match["empirical"].values():
        require(logical["matched_loci"] == 3784 and logical["reported_rows"] == 8 and logical["ordered_candidate_axes_equal"]
                and logical["known_top_four_cluster_pairs_recovered"] == 4 and logical["maximum_absolute_loss_difference"] <= 1e-12,
                "Public allele count comparison differs")
    changed=match["changed_input"]
    require(changed["jar_sha256"] == jar and changed["exit"] == 2 and changed["both_hash_snapshots_present"] and changed["scientific_results_absent"], "Changed input was not caught")
    cases = match["controls"]
    require(len(cases) == 13 and sum(r.get("packaged_exit") in (2,3) and r["original_failed"] and r["scientific_results_absent"] and r["warning_record_present"]
                                    for r in cases.values() if "packaged_exit" in r) == 4,
            "Expected successful and rejected release matcher inputs")
    require(cases["missing-second-vcf"]["packaged_exit"] == 3 and cases["matrix-coordinates"]["packaged_exit"] == 2, "Incorrect missing and invalid input codes")
    for case in cases.values():
        if "packaged_exit" not in case:
            require(case["ordered_candidate_axes_equal"] and case["maximum_absolute_loss_difference"] <= 1e-12,
                    "Matcher order or loss differs")


def review(papers,ledger,tool,cache):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    source = read(SOURCE)["roles"]["souporcell"]
    require(set(tool["papers"]) == source.keys() == PAPER_SCOPES.keys(), "Souporcell study membership differs")
    pattern = re.compile(tool["pattern"],re.I)
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Frozen paper changed: "+pid)
        anchors = []
        for row in paragraphs(ET.fromstring(raw)):
            match = pattern.search(row["match_text"])
            if match:
                anchors.append(dict(paragraph_index=row["paragraph_index"],section=row["section"], matched_text=match[0],
                                    paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
        spec = source.get(pid,{})
        require(anchors == spec.get("paragraphs",[]), "Original Souporcell named contexts differ: "+pid)
        if not anchors:
            continue
        use, = [u for u in paper["tools"] if u["tool_id"]=="souporcell"]
        prior, = [u for u in ledger["reviews"] if u["pmcid"]==paper["pmcid"] and u["tool_id"]=="souporcell"]
        require(spec["edition"] is None and use["use_summary"] == prior["use_summary"] == spec["use_summary"]
                and use["evidence_paragraph_sha256"] == prior["evidence_paragraph_sha256"] == spec["primary"]["paragraph_sha256"],
                "Original study attribution changed")
        for record in (use,prior):
            record["implementation_scope_note"] = PAPER_SCOPES[pid]
            record["current_implementation_qualification"] = QUAL
        rendered[pid] = spec
    require(rendered.keys() == PAPER_SCOPES.keys(), "Incomplete study review")
    return rendered


def transition(cache):
    verify_receipts()
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE+":"+n], cwd=ROOT)
              for n in [*META,SUMS,previous.REGISTRY,HANDOVER]}
    keys = [*META[:3], META[7]]
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*keys,previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == previous.totals(), "CELLEX predecessor differs")
    tool, = [t for t in tools if t["id"] == "souporcell"]
    definition, = [t for t in registry if t["id"] == "souporcell"]
    require(definition["current_coverage"] == tool["implementation_status"] == "missing", "Already integrated")
    rendered = review(papers,ledger,tool,cache)
    entry = "src/main/java/org/jlinalg/cli/SouporcellCli.java"
    definition.update(current_coverage="upstream-adapter-validated", existing_source=entry, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_scope=SCOPE,
                implementation_source=entry, current_documentation="docs/"+GUIDE, current_qualification=QUAL,
                count_qualification=DIR+"COUNT-PACKAGED.json", native_component_command="souporcell match",native_component_source="src/main/java/org/jlinalg/cli/SouporcellMatch.java",
                native_component_qualification=DIR+"MATCH-PACKAGED.json",native_component_papers=["P032"],native_component_family_credit=0,
                source_role_qualification=SOURCE,paper_role_coverage=PAPER_SCOPES,public_CLI_available=True,global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1,new_upstream_family_credit=1,new_native_family_credit=0,
                validation_note="Original and packaged cell-assignment outputs match on 952 barcodes. Ranked cross-run losses were checked against the original helper on disjoint portions of the same public benchmark.")
    expected=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,souporcell_qualification=QUAL,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], upstream=expected["upstream"],
            including_existing_adapters=expected["scoped_families"]+counts["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry) == expected, "Updated Souporcell totals differ")
    after = {n:encode(v) for n,v in zip([*keys,REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("Donor clustering and cross-well matching with Souporcell",
            f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
            f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
            f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
            SCOPE,"For clustering, supply paired count matrices, cell barcodes and the pinned runtime. For cross-well ranking, use two complete "
            "run directories and inspect allele identity, coverage, repeated cluster labels and tied losses before assigning donors.", GUIDE,NOTICE,previous.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,rendered)],None,notice))
    guide=before[HANDOVER].decode()
    changes=[("**282 tool families**","**283 tool families**"),("221 upstream integrations","222 upstream integrations"),
             ("203 missing labels","202 missing labels"),("[Effective registry](cellex/REGISTRY.json)","[Effective registry](souporcell/REGISTRY.json)"),
             ("The higher-priority cross-study target is Souporcell. P008 and P032 used it to separate pooled cells by donor genotype. P032 also matched donor VCFs across wells. "
              "Start with the upstream four-donor benchmark, then verify the separate cross-well matching step. [Original Demuxlet benchmark](https://github.com/wheaton5/souporcell#practicetesting-data-set-demuxlet-paper-data)",
              "Souporcell 2.5 supports genotype clustering and doublet calls from allele-count matrices. The VarTrix stage counts supplied sites in an aligned BAM. The public four-donor Vireo example supplied 952 barcodes for the original comparison. "
              "The native cross-well matcher requires both wells’ locus VCFs, singlet assignments and paired count matrices. P032’s archives contain final donor calls and omit those per-well inputs. "
              "At the default 10/10 thresholds, the low-coverage blood panel yielded just 3 singlet calls among 384 cells. None of 32 constructed cross-donor mixtures was called a doublet. "
              "[Commands and prerequisites](souporcell/WORKFLOW.md) · [Cross-well qualification and limits](souporcell/MATCH.md) · [Study evidence and released donor table](souporcell/STUDIES.md) · [Human benchmark](souporcell/HUMAN-BENCHMARK.md)\n\n"
              "The next cross-study priority is scCODA 0.1.9 for sample-by-cell-type counts. Begin with the authors’ benchmark and check P046’s two separate Condition contrasts against its released code. "
              "Those model calls leave the reference at its default. The reference settings appear only in comments. P225 omits the software version, model design and reference cell type. "
              "[scCODA benchmark](https://doi.org/10.5281/zenodo.6473255) · [P046 model calls](https://github.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/blob/353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig3/scRNA-seq/scCODA.py#L60-L78) · [P225 Methods](https://doi.org/10.1016/j.ajhg.2024.07.002)")]
    for old,new in changes:
        require(guide.count(old)==1,"Handover baseline changed: "+old)
        guide=guide.replace(old,new)
    after[HANDOVER]=guide.encode()
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
