"""Check the immutable scientific commit used to update the BCL Convert family."""
import hashlib
import json
import re

from dragen_catalog import raw_git
from paper_role_publication import require

FOLDER="docs/literature/bcl-convert/"

def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}",commit or "") is not None,"Supply a full immutable scientific commit")
    files={}
    def read(path):
        content=raw_git(commit,path)
        require(bool(content),"Empty input: "+path)
        files[path]=hashlib.sha256(content).hexdigest()
        return content
    def record(name):
        return json.loads(read(FOLDER+name+".json"))
    package=record("PACKAGED-VALIDATION")
    jar=package["jar_sha256"]
    classes=package["tests"]
    required_tests=["BclConvertDemultiplexTest","BclConvertOriginalTest","BclConvertReportTest","BclFastqCliTest","BclLaneInputTest"]
    for name in required_tests:
        r=classes["org.jlinalg.cli."+name]
        require(r["tests"]>0 and r["skipped"]==r["failures"]==r["errors"]==0,"Tests did not pass: "+name)
    require(set(package["command_help"])=={"demultiplex","convert-original","report"},"Missing CLI entry point")
    reports=record("REPORT-VALIDATION")
    refs=record("ORIGINAL-REFERENCES")
    require(refs["gcs"]["full_generation_readback_verified"] and len(refs["files"])==9,"Report fixture restoration failed")
    require(reports["jar_sha256"]==jar and len(reports["cases"])==7,"Expected seven original-format report fixtures")
    pins={r["path"]:r["sha256"] for r in refs["files"]}
    for path,r in reports["cases"].items():
        require(r["input_sha256"]==pins[path] and r["source_rows_verified"]>0 and r["summary_rows_verified"]>0,"Report mismatch: "+path)
    require(sum(r["source_rows_verified"] for r in reports["cases"].values())==462
            and reports["cases"]["3.9.3/Demultiplex_Stats.csv"]["run_pf_reads"]==11558990434,"Original PF yield mismatch")
    for path in ["src/main/java/org/jlinalg/cli/BclConvert"+s+".java" for s in ("Cli","Demultiplex","Report","Original")]:
        read(path)
    read("tools/literature/bcl-convert/verify_reports.py")
    read("tools/literature/bcl_convert/native_comparison.py")
    read("tools/literature/bcl-convert/published_reads.py")
    read("tools/literature/bcl-convert/qualify_original_adapter.py")
    read(FOLDER+"PAPERS.md")
    native=record("NATIVE-VALIDATION")
    study=record("STUDY-PACKAGED")
    original=record("ORIGINAL-ADAPTER")
    # Pins below also protect scientifically separate validations (paper read
    # prefixes, demultiplexing reference comparisons, private CLI protocol).
    require(native["jar_sha256"]==study["jar_sha256"]==original["jar_sha256"]==jar,"JAR differs across comparisons")
    require(original["vendor_software_invoked"] is False and original["vendor_software_downloaded"] is False
            and original["genuine_basecall_conversion"]=="skipped","Original conversion cannot be credited")
    require(study["packaged_qc"]=="PASS" and study["total_paired_records"]==512
            and set(study["studies"])=={"P029","P051","P158"},"Study FASTQ prefix comparison changed")
    require(native["status"]=="PASS" and native["actual_miseq_passing_clusters"]==617038 and
            len(native["full_record_comparisons"])==5,"Native demultiplexing qualification changed")
    comparisons=native["vendor_comparisons"]
    require({v for v,result in comparisons.items() if result["matches_native_uncompressed_md5"]}=={"4.2.7","4.3.6","4.3.13"}
            and not comparisons["4.0.3"]["matches_native_uncompressed_md5"],"Unexpected vendor fingerprint comparison")
    study_refs=record("STUDY-REFERENCES")
    require(study_refs["full_generation_readback"] and len(study_refs["objects"])==23,"Expected 23 restored study source objects")
    native_refs=record("NATIVE-REFERENCES")
    require(native_refs["status"]=="PASS" and len(native_refs["objects"])==4 and native_refs["verified_bytes"]==10038,
            "Native reference snapshots were not verified")
    for item in native_refs["objects"]:
        require(item["sha256"]==comparisons[item["version"]]["snapshot_sha256"] and item["generation"],
                "Snapshot reference differs from the scientific comparison")
    read(FOLDER+"NATIVE.md")
    return dict(scientific_commit=commit,files_sha256=files,packaged_jar_sha256=jar,test_classes=required_tests,
                public_report_files=7,public_report_rows=462,
                qualified_scope=QUALIFIED_SCOPE,study_scopes=STUDY_SCOPES)

QUALIFIED_SCOPE=("Native Java demultiplexes supported per-tile BCL and NextSeq 500/550 lane-BCL reads with explicit index "
                 "orientation, cycle masks and barcode mismatch allowances. The 617,038-read MiSeq output matched published fingerprints for 4.2.7, 4.3.6 and 4.3.13. The 4.0.3 fingerprint differed. It also summarizes seven public BCL Convert "
                 "report fixtures from 462 original lane/sample/index rows. The three studies' original instrument conversions "
                 "were skipped. NextSeq 2000 conversion remains unqualified.")
STUDY_SCOPES={
    "P029":"Deposited yeast RNA read pairs were inspected. The publication reports paired 59-base sequencing.",
    "P051":"Archived mouse transcriptome and sample-tag read pairs were checked separately. Cellular sample-tag assignment was downstream.",
    "P158":"Archived mouse ChIP read pairs were inspected. The original 3.9.3 run settings and processing order remain unresolved."
}
