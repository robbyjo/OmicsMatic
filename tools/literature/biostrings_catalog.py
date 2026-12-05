"""Publish the three source-reviewed Biostrings uses and their native qualification."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import gviz_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "f3cd0ed9ef8fdd11a7a1daad06a87add93acba75"
DIR = "docs/literature/biostrings/"
REGISTRY, SOURCE = DIR+"REGISTRY.json", DIR+"SOURCE-ROLES.json"
NOTICE = "biostrings-native-exon-motif-peptide-notice"
ENTRY = "src/main/java/org/jlinalg/cli/BiostringsCli.java"
SCOPE = "Native exon base counts and MosCoverY GC calculation, matrix reverse complementation and all exact ungapped peptide locations on supplied proteins."
ACTION = ("Preserve the original inclusive exon endpoints and matrix label order. A zero canonical-base denominator yields NaN. "
          "For peptide analyses use the assigned protein isoforms and inspect multiple and unmatched rows. "
          "P097 does not report its historical alignment function or scoring settings.")
NOTES = {
    "P013": "The Java matrix operation preserves dimension labels and reverses the positional score array. Motif counting, smoothing and plotting belong to separate packages.",
    "P097": "The native fixed, ungapped operation retains all exact placements on each assigned protein. The authors report Biostrings 2.60.2 without identifying the alignment call or scoring parameters.",
    "P216": "Native subsequence counts use the authors’ closed endpoints, canonical-base denominator, and R-compatible GC rounding. Subsequent MatchIt control selection is separate."
}


def baseline(name):
    return subprocess.check_output(["git","cat-file","blob",BASE+":"+name],cwd=ROOT)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, native=old["native"]+1,
                missing_labels=old["missing_labels"]-1)


def receipts():
    names = ["BUILD", "EXON-CONTROLS", "P013-COMPARISON", "P097-COMPARISON", "P216-COMPARISON"]
    files = {n:(ROOT/DIR/(n+".json")).read_bytes() for n in names}
    reports = {n:json.loads(b) for n,b in files.items()}
    b = reports["BUILD"]
    jar = b["jar_sha256"]
    require(re.fullmatch("[0-9a-f]{64}",jar) and all(v["jar_sha256"] == jar for v in reports.values()),
            "Qualification reports require one packaged executable")
    require(b["failures"] == b["skipped"] == 0 and sum(b["passing_tests"].values()) == 16
            and len(b["controls"]) == 10,"Incomplete normal CLI and regression controls")
    require(all(digest((ROOT/k).read_bytes()) == h for k,h in b["sha256_sources"].items()),
            "Public entry point or tested source has changed")
    exon = reports["EXON-CONTROLS"]
    require(exon["exact_comparison"] and exon["ordered_ranges"] == 21123 and exon["no_canonical_base"] == 26,
            "Exon fraction / R text-reader comparison incomplete")
    peptide,study = reports["P097-COMPARISON"],reports["P216-COMPARISON"]
    require(peptide["reported_biostrings_version"]=="2.60.2" and not peptide["historical_function_or_scores_documented"]
            and peptide["comparison"]==dict(identical_ordered_tsv_bytes=True,query_target_pairs=196,tsv_data_rows=199)
            and peptide["st11"]["named_peptides"]["exact_set_agreement"]==164
            and peptide["st11"]["ref_alt_comparison_rows"]["observed_elsewhere"]==3,"Peptide or isoform comparison differs")
    deposited=study["original"]["published_reference_design"]
    require(study["all_native_fields_match_original"] and study["all_recomputed_deposited_values_match"]
            and study["total_rows"]==114959 and len(study["fields"])==13 and deposited["published_design_rows"]==46169
            and deposited["published_chrY_rows"]==184 and deposited["rounded_GC_disagreements"]==0
            and deposited["unrounded_chrY_GC_disagreements"]==0,"Original MosCoverY comparison differs")
    require(all(not any(v["original_R_binary64_disagreements"].values()) and
                all(col["different_elements"]==0 for col in v["R_read_delim_diagnostics"].values())
                for v in study["comparisons"].values()), "GC text or binary readback differs")
    motif=reports["P013-COMPARISON"]
    require(motif["paper_matrix_count"]==motif["exact_duplicate_matrices_in_second_repository"]==14
            and motif["paper_ordered_numeric_cells"]==352 and motif["ordered_numeric_cells"]==221
            and motif["secondary_original"]["matrices_with_identical_input_and_output"]==24
            and all(v["ordered_values_and_labels_byte_exact"] for v in [*motif["cases"].values(),*motif["paper_matrices"].values()]),
            "Paper or independent matrix comparison differs")
    for name,key,count in (("P013-REFERENCE-GCS","public_reference_files",19),
                           ("P097-REFERENCES","public_reference_files",4),
                           ("P216-REFERENCES-GCS","original_public_files",10)):
        data=(ROOT/DIR/(name+".json")).read_bytes()
        refs=json.loads(data)[key]
        entries=refs.values() if isinstance(refs,dict) else refs
        require(len(refs)==count and all(q["full_generation_readback_verified"] and str(q["generation"]).isdigit()
                and q["bytes"]>0 and re.fullmatch("[0-9a-f]{64}",q["sha256"]) and q["restore"]
                for q in entries), "Public reference recovery incomplete: "+name)
        files[name]=data
    return jar, {k:digest(v) for k,v in files.items()}


def source_audit(cache,papers):
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    role_files = ["docs/literature/nucleosome-study/SOURCE-ROLES.json", "docs/literature/mosdepth/SOURCE-ROLES.json"]
    records = {}
    for f in role_files:
        for pid,r in json.loads(baseline(f))["roles"]["biostrings"].items():
            require(pid not in records, "Duplicate frozen source role")
            records[pid] = (f,r)
    require(set(records) == set(NOTES), "Unexpected study-role population")
    named, roles = [], {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        require(digest(raw) == paper["xml_sha256"], "Frozen study changed: "+pid)
        xml = ET.fromstring(raw)
        if re.search(r"\bBiostrings\b",words(xml),re.I):
            named.append(pid)
        if pid not in records:
            continue
        f,record = records[pid]
        use, = [t for t in paper["tools"] if t["tool_id"]=="biostrings"]
        evidence = {p["paragraph_index"]:p for p in paragraphs(xml)}
        anchor = evidence[use["evidence_paragraph_index"]]
        require(digest(anchor["text"].encode()) == use["evidence_paragraph_sha256"]
                and use["use_summary"] == record["use_summary"], "Source role changed: "+pid)
        roles[pid] = dict(primary=dict(paragraph_index=use["evidence_paragraph_index"],
                                      paragraph_sha256=use["evidence_paragraph_sha256"],section=use["evidence_section"]),
                          use_summary=use["use_summary"],historical_version=record["version_reported"],
                          prior_record=f, paper_specific_coverage=NOTES[pid],
                          study_qualification=DIR+pid+"-COMPARISON.json")
    require(set(named) <= set(NOTES) and {"P013","P097"} <= set(named),"Unexpected literal Biostrings occurrence")
    return dict(verified_frozen_articles=len(papers),literal_full_document_matches=named,
                roles={"biostrings":roles},release_code_evidence_for_P216=records["P216"][1]["source"])


def handover(previous):
    title,header,body=previous.decode().split("\n\n",2)
    old,new=prior.totals(),totals()
    for fmt,key in (("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} missing labels","missing_labels")):
        term=fmt.format(old[key]); require(header.count(term)==1,"Predecessor handover count differs")
        header=header.replace(term,fmt.format(new[key]))
    header=header.replace(prior.REGISTRY.removeprefix("docs/literature/"),REGISTRY.removeprefix("docs/literature/"))
    note=("Biostrings now has native commands for exon GC, reverse-complement motif matrices and exact peptide placement. "
          "P216’s original deposit supplies exon GC values, and P097’s supplementary table supplies peptide locations on protein isoforms. "
          "The P097 historical alignment settings remain unspecified. "
          "[Commands and recovery](biostrings/WORKFLOW.md) · [Paper-specific evidence](biostrings/SOURCE-ROLES.json)")
    return "\n\n".join((title,header,note,body)).encode()


def transition(cache):
    before={k:baseline(k) for k in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    keys=[*META[:3],META[7]]
    papers,inventory,summary,ledger,registry=[json.loads(before[k]) for k in [*keys,prior.REGISTRY]]
    require(validate(papers,inventory,summary,ledger,registry)==prior.totals(),"Baseline catalog census differs")
    jar, evidence = receipts()
    audit=source_audit(cache,papers)
    audit.update(qualified_jar_sha256=jar, technical_receipts_sha256=evidence)
    item,=[r for r in inventory if r["id"]=="biostrings"]
    definition,=[r for r in registry if r["id"]=="biostrings"]
    require(item["implementation_status"]==definition["current_coverage"]=="missing" and set(item["papers"])==set(NOTES),
            "Biostrings predecessor or membership differs")
    status="native-subset-validated"
    definition.update(current_coverage=status,existing_source=ENTRY,coverage_note=SCOPE)
    item.update(definition,implementation_status=status,implementation_source=ENTRY,implementation_scope=SCOPE,
                validation_note=ACTION,source_role_qualification=SOURCE,current_documentation=DIR+"WORKFLOW.md",
                current_qualification=DIR+"BUILD.json",public_CLI_available=True,global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in NOTES:continue
        obs,=[t for t in paper["tools"] if t["tool_id"]=="biostrings"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="biostrings" and r["doi"]==paper["doi"]]
        require(obs["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"],"Unmatched review record")
        for record in (obs,review):
            record.update(implementation_scope_note=NOTES[pid],current_implementation_qualification=DIR+pid+"-COMPARISON.json")
    counts=totals()
    statuses=Counter(t["implementation_status"] for t in inventory)
    summary.update(implementation_status_counts=dict(statuses),current_effective_registry=REGISTRY,
                   biostrings_source_roles=SOURCE,biostrings_qualification=DIR+"BUILD.json")
    summary["integration_family_counts"].update(native=counts["native"],scoped=counts["scoped_families"],
        including_existing_adapters=counts["scoped_families"]+statuses["existing-adapter"])
    require(validate(papers,inventory,summary,ledger,registry)==counts,"Final catalog census differs")
    after={k:encode(v) for k,v in zip([*keys,REGISTRY],[papers,inventory,summary,ledger,registry])}
    after[SOURCE]=encode(audit)
    desc=(f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
          f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
          f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice=("Native Biostrings sequence and motif operations",desc,SCOPE,ACTION,"literature/biostrings/WORKFLOW.md",NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,inventory,summary,[(item,audit["roles"]["biostrings"])],None,notice))
    after[HANDOVER]=handover(before[HANDOVER])
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    previous,current=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,previous,current,args.apply)
    print(json.dumps(totals(),sort_keys=True))
