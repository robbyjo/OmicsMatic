"""Validate Bionano comparisons from immutable Git objects before publishing a status change."""
import hashlib
import json
import re
from dragen_catalog import raw_git
from paper_role_publication import require

BASE = "docs/literature/bionano-optical-mapping/"


def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}",commit or "") is not None,"Supply a complete scientific commit")
    files={}
    def blob(path):
        b=raw_git(commit,path)
        require(bool(b),"Missing optical-mapping evidence "+path)
        files[path]=hashlib.sha256(b).hexdigest()
        return b
    def read(name):return json.loads(blob(BASE+name+".json"))
    run=read("PACKAGED-VALIDATION"); comparison=read("COPY-NUMBER-VCF-VALIDATION"); smap=read("SMAP-VALIDATION")
    jar=run["jar_sha256"]
    require(comparison["jar_sha256"]==smap["jar_sha256"]==jar and comparison["status"]==smap["status"]=="PASS","Packaged comparisons differ")
    require(set(run["help"])=={"cnv-review","smap-review","normalize-coverage","smap-to-vcf"} and run["missing_status"]["exit_code"]==3,"Missing packaged commands")
    require(set(run["tests"])=={"org.jlinalg.cli.BionanoCopyNumberTest","org.jlinalg.cli.BionanoSmapReviewTest"}
            and all(x["tests"]>0 and not any(x[k] for k in ("errors","failures","skipped")) for x in run["tests"].values()),"Regression failure")
    for case in comparison["cnv"].values():
        require(case["matched_call_records"]==166 and case["observed_label_sites"]==574052 and case["matched_label_assignments"]==34355
                and case["matched_finite_interval_means"]==498,"CNV evidence differs")
    solve37=comparison["solve37_calls"]
    require({k:v["matched_call_records"] for k,v in solve37.items()}=={"S21-7D":128,"S21-6D":120,"S21-11D":143}
            and all(v["observed_label_sites"]==571843 for v in solve37.values()),"Solve 3.7 segment tables changed")
    cov=comparison["coverage"]
    require(cov["sites"]==571843 and len(cov["controls_sha256"])==2 and cov["defined_normalized_depths"]>500000 and
            cov["defined_normalized_depths"]+cov["undefined_normalized_depths"]==cov["sites"],"Normalization changed")
    require(cov["deposited_comparison"]["matched_finite_sites"]>500000 and cov["deposited_comparison"]["mean_absolute_depth_difference"]>0,
            "Missing technical-panel versus deposited-coverage comparison")
    v=comparison["conversion"]; orig=read("ORIGINAL-CONVERSION")
    require(v["all_direct_lines_except_date_matched"] and v["direct_records"]==8091 and v["deposited_records"]==8093 and
            v["exact_shared_records"]==orig["comparison"]["identical_ten_column_records"]==8063 and v["upstream_warning_lines"]==5141 and
            v["deposited_reference"]!=v["packaged_reference"],"Original converter validation changed")
    require(len(smap["cases"])==11 and smap["total_row_comparisons"]==26840 and
            smap["checked_original_cells"]==819091 and smap["checked_derived_cells"]==241560,"SMAP comparisons changed")
    selected=smap["hg008_access_selection"]
    require(selected["input_rows"]==1778 and selected["selected_rows"]==105 and selected["exact_file_bytes_match"] and
            selected["original_sha256"]==selected["packaged_sha256"]=="ca3f02f775b02316a5a8e90440d983f654609f97680a3a31b687954706975294",
            "Original Access selection differs")
    require(smap["source_paper_raw_replays"]==smap["original_proprietary_solve_or_access_executions"]==0 and
            not smap["substituted_mask"]["p225_original_mask_used"],"Source study scope changed")
    study=read("STUDY-RESULTS"); require(study["status"]=="PASS" and study["P082"]["assay_roster"]["optical_genome_mapping_marked"]==3 and
            study["P225"]["optical_subset"]==2 and not study["P082"]["independent_optical_call_count_available"],"Study evidence changed")
    refs=read("ORIGINAL-REFERENCES"); srefs=read("SMAP-REFERENCES"); pref=read("STUDY-REFERENCES")
    require(refs["gcs"]["full_generation_readback"] and refs["source_files"]==29 and srefs["gcs"]["full_generation_readback"] and
            srefs["source_files"] and pref["full_generation_readback"] and len(pref["objects"])==8,"Public references lack complete readback")
    read("ORIGINAL-LABELS");read("STUDY-INPUTS")
    for f in ("README.md","PAPERS.md","SMAP.md","ORIGINAL.md"):blob(BASE+f)
    for f in ("qualify","verify_coverage","verify_cnv","smap_verify","study_evidence","original_compare","original_label_audit"):
        blob("tools/literature/bionano-optical-mapping/"+f+".py")
    for f in ("BionanoCli","BionanoCoverage","BionanoCnvReview","BionanoVcf","BionanoTable","BionanoSmapReview","BionanoSmapEvidence"):
        blob("src/main/java/org/jlinalg/cli/"+f+".java")
    solve=("Java normalizes molecule depth against a supplied control panel and summarizes original copy-number calls and label evidence. "
           "It matched independent calculations for 571,843 human label sites and 557 original calls, including 391 from Solve 3.7. The original converter adapter matched all "
           "8,091 directly generated VCF records. The deposited VCF has 8,093 records and 8,063 exact matches.")
    access=("Java reviews annotated structural variants, control frequencies and optional mask evidence. The zero-control selection "
            "reproduced the original 105-row HG008 file byte for byte from 1,778 high-confidence calls. Historical manual curation remains unverified.")
    return dict(scientific_commit=commit,files_sha256=files,packaged_jar_sha256=jar,qualified_scopes={"bionano-solve":solve,"bionano-access":access},
                summary=solve+" "+access,paper_scopes={
                    "bionano-solve":{
                        "P082":"Native control-depth normalization and copy-number review were tested on independent human profiles. Replay of the paper's rare-variant alignments, consensus maps and fractional CN calls was skipped.",
                        "P225":"Native coverage and call review were tested on public references. Historical 3.6.1 rare-variant calling and haplotype assembly require the original molecules, software and controls."},
                    "bionano-access":{
                        "P082":"The authors list Access 1.7.1. They specify no Access filtering operation. Independent Access exports qualify the family at the operation level.",
                        "P225":"The native profile records available mask, control frequency and event confidence evidence. Cutoff equality, ambiguous event categories and human curation remain explicit. The original call tables, mask and curation decisions were unavailable."}})
