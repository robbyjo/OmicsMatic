"""Gate the DRAGEN family on independent mapper, post-call and study comparisons at an immutable Git commit."""
import hashlib
import json
import re
import subprocess

from dragen_catalog import BASE, DIR, ENTRY, NATIVE, PAPERS, ROOT, UPSTREAM
from scdist_evidence import blobs, sha, valid_sha

TOOLS = "tools/literature/dragen/"
ARCHIVE = "e76f7755adc6e0bcc292784ea03aac9cf8397dbcb946b0b0e35b285ed8cf5371"
MEMBERS = {
    "NA12878.bam": "f378dd1f41f642d5214a294a4a1c67aa8ffb3657f02be13d9f20f5d665e78be2",
    "b37-20-21.fa.gz": "fd30f8fab9d4081e0fe150b310cb5f74d0d05b5aa0230e328dc51ddf0b0caf2f",
}
WORKBOOKS = {
    "P208.xlsx": "7c0a5542bd357eb13f6dec114d0b33b0a0bc790b1a00a927d0997afeb3de468c",
    "P222.xlsx": "efeab51a8bc95d8391ed9d94ead52320ce7640ebe6f66da735c180e595d0add1",
}
RECEIPTS = ("PACKAGED-VALIDATION", "TRIO-VALIDATION", "STUDY-INPUTS", "STUDY-RESULTS", "STUDY-REFERENCES",
            "STUDY-PACKAGED", "STUDY-ARCHIVE", "ORIGINAL-ENVIRONMENT", "ORIGINAL-REFERENCES", "ORIGINAL-ALIGNMENT")
CLASSES = ("DragenTrioCandidates", "DragenReleasedVariants", "DragenDragmap", "DragenOriginal")


def need(check, item):
    if not check:
        raise ValueError("Incomplete DRAGEN evidence: " + item)


def check_references(records):
    sources = {s["name"]:s for s in records["STUDY-INPUTS"]}
    prefix = "gs://fhs-data/joehanes/omicsmatic/references/"
    references = records["STUDY-REFERENCES"]
    objects = references["objects"]
    need(references["status"] == "PASS" and len(sources) == len(objects) == 9 and
         {r["name"] for r in objects} == sources.keys(), "all nine original study sources")
    need(all(sources[k]["sha256"] == h for k,h in WORKBOOKS.items()), "original workbook bytes")
    for row in objects:
        source = sources[row["name"]]
        ref = row["uri"] + "#" + str(row["generation"])
        need(row["uri"].startswith(prefix) and str(row["generation"]).isdigit() and ref in row["restore"] and
             row["full_generation_readback"] is True and row["sha256"] == source["sha256"] and valid_sha(source["sha256"])
             and row["bytes"] == source["bytes"] > 0 and row["source"] == source["source"] and
             row["crc32c_base64"] and row["md5_base64"], "complete generation readback for " + row["name"])
    study_bytes = sum(s["bytes"] for s in sources.values())
    need(study_bytes == records["STUDY-RESULTS"]["source_bytes_verified"] == 2044717, "complete original study bytes")
    ref = records["ORIGINAL-REFERENCES"]
    need(ref["sha256"] == ARCHIVE and ref["bytes"] == 29382223 and ref["full_readback_during_dragmap_validation"] is True
         and ref["uri"].startswith(prefix) and (ref["uri"] + "#" + str(ref["generation"])) in ref["restore"] and
         {n:v["sha256"] for n,v in ref["selected_members"].items()} == MEMBERS, "original mapping archive and members")
    return {"study_objects":len(objects), "study_bytes":study_bytes, "reused_mapping_archive_bytes":ref["bytes"]}


def check_source_roles(records):
    study = records["STUDY-RESULTS"]
    need(set(study["roles"]) == PAPERS.keys(), "all four published roles")
    for pid, (_,doi,xml,paragraph,_,_,edition) in PAPERS.items():
        role = study["roles"][pid]
        need((role["doi"],role["xml_sha256"],role["reviewed_version"]) == (doi,xml,edition) and
             paragraph in [r["sha256"] for r in role["named_paragraphs"]], "reviewed original source for " + pid)
    need(study["P029"]["feature_rows"] == 7127 and study["P029"]["samples"] == 15 and
         study["P029"]["published_count_sum"] == 185175095, "published yeast count matrix")
    need(study["P073"]["utf8_files_searched"] == 72 and study["P073"]["files_containing_literal_name_case_insensitive"]["dragen"] == 0
         and study["P073"]["donor_level_inputs_accessed"] is False, "P073 collective attribution")
    need(study["released_trio_qc_fields"] == {"P208":[], "P222":[]} and
         study["P222_N383S_inheritance"] == {"de novo":4, "unknown - suspect de novo":1}, "missing trio QC and qualified inheritance")
    expected = {"p208-primary":(0.001,1101,1098,998,1101,0),
                "p208-strict":(0.0001,1101,1098,998,908,36),
                "p222-primary":(0.005,73,49,1,73,0)}
    for name, (limit,n,sites,genes,below,at) in expected.items():
        result = study["source_summaries"][name]
        row, = (r for r in result["summaries"] if r["group_type"] == "all")
        need(result["strict_threshold"] == limit and (row["observations"],row["distinct_sites"],row["distinct_genes"],
             row["below_cutoff"],row["at_cutoff"]) == (n,sites,genes,below,at), "original worksheet: " + name)


def check_alignment(records, jar):
    report, environment = records["ORIGINAL-ALIGNMENT"], records["ORIGINAL-ENVIRONMENT"]
    binary = environment["map_provider"]
    need(binary["tag"] == binary["version"] == "1.3.0" and binary["commit"] == "2e0ec6856bf88f869e89283b650ada53bac75d80"
         and binary["tracked_source_clean"] is True and report["mapper_sha256"] == binary["binary_sha256"]
         and valid_sha(report["mapper_sha256"]) and report["jar_sha256"] == jar and report["input_archive_sha256"] == ARCHIVE
         and report["input_sha256"]["NA12878.bam"] == MEMBERS["NA12878.bam"], "packaged mapper on the original human data")
    need(environment["path_executables"]["dragen"] is None and not any(environment["standard_vendor_paths"].values())
         and environment["xilinx_pci_vendor_devices"] == [], "recorded unavailability of private DRAGEN")
    payloads = report["matching_index_payloads"]
    need(set(payloads) == {"reference.bin","ref_index.bin","hash_table.cmp","repeat_mask.bin","str_table.bin"} and
         all(valid_sha(v) for v in payloads.values()), "five matched index payloads")
    measurements = {}
    for mode, (primary,mapped) in {"paired":(1238,1216),"single":(272,265)}.items():
        case = report["cases"][mode]
        summary, stats = case["summary"], case["samtools"]
        need(valid_sha(case["normalized_sam_sha256"]) and summary["primary_reads"] == stats["primary"] == primary and
             summary["primary_mapped"] == stats["primary mapped"] == mapped and
             case["rows"] == primary + summary["secondary_supplementary"], "direct, wrapped and samtools comparison: " + mode)
        metrics = case["companion"]["alignment.mapping_metrics.csv"]
        need(metrics["matched_scientific_rows"] == (47 if mode == "paired" else 43)
             and all(valid_sha(metrics[k]) for k in ["original_sha256","packaged_sha256"]),
             "all scientific mapping metrics: " + mode)
        if mode == "paired":
            insert = case["companion"]["alignment.insert-stats.tab"]
            need(insert["original_sha256"] == insert["packaged_sha256"] and valid_sha(insert["original_sha256"]),
                 "paired-insert distribution")
        measurements[mode] = {"primary":primary, "primary_mapped":mapped, "normalized_sam_sha256":case["normalized_sam_sha256"]}
    return measurements

def check_packaged(records):
    build = records["PACKAGED-VALIDATION"]
    jar = build["packaged_jar_sha256"]
    need(valid_sha(jar), "identifiable packaged JAR")
    commands = [s.split(" ", 1)[1] for s in NATIVE + UPSTREAM]
    need(set(build["command_help"]) == set(commands) and all(x is True for x in build["command_help"].values()),
         "all six packaged CLI entry points")
    suites = build["tests"]
    expected = {"DragenOriginal":7, "DragenReleasedVariants":3, "DragenTrioCandidates":3, "DragenDragmap":3}
    for name, minimum in expected.items():
        case = suites["org.jlinalg.cli." + name + "Test"]
        need(case["tests"] >= minimum and case["failures"] == case["errors"] == case["skipped"] == 0, name)
    need(build["private_runtime_absent"] == {op:{"status":"skipped","exit_code":3} for op in
         ["align-call-original","joint-trio-original"]}, "both licensed operations skipped")
    trio = records["TRIO-VALIDATION"]
    need(trio["packaged_jar_sha256"] == jar and valid_sha(trio["manual_page_sha256"]) and
         trio["manual_example"] == "1:16355525 G>A" and trio["manual_example_child_dq"] == "0.6737" and
         trio["threshold_panel_rows"] == 480 and set(trio["profiles"]) == {"p208","p222"}, "actual DRAGEN example and both profiles")
    for p, passes, exclusions in [("p208",2,6), ("p222",6,2)]:
        need(trio["profiles"][p] == {"CANDIDATE":passes, "FREQUENCY_EXCLUDED":exclusions, "QC_FAILED":460,
             "QC_UNASSESSED":10,"FREQUENCY_UNASSESSED":2}, "exact assessed and unassessed QC boundaries: " + p)
    study = records["STUDY-PACKAGED"]
    need(study["jar_sha256"] == jar and study["status"] == "PASS" and study["source_sha256"] == WORKBOOKS and
         study["source_observations_across_runs"] == 2275 and study["numeric_summary_values_across_runs"] == 210,
         "all three original workbook projections")
    for profile, rows, groups in [("p208-primary",1101,8),("p208-strict",1101,8),("p222-primary",73,5)]:
        case = study["three_run_comparisons"][profile]
        hashes = study["product_sha256"][profile]
        need((case["source_rows"],case["matched_summary_rows"],case["numeric_summary_values"]) == (rows,groups,groups*10)
             and set(hashes) == {"rows.tsv","summary.tsv"} and all(valid_sha(h) for h in hashes.values()),
             "all workbook rows and products: " + profile)
    return jar, sum(case["tests"] for case in suites.values())


def verify_evidence(study):
    need(isinstance(study, str) and re.fullmatch("[0-9a-f]{40}", study), "supply --study with a full immutable Git commit")
    subprocess.run(["git","merge-base","--is-ancestor",BASE,study], cwd=ROOT, check=True)
    paths = [DIR + name + ".json" for name in RECEIPTS]
    paths.extend(DIR + name for name in ["README.md","TRIO.md","PAPERS.md","ORIGINAL.md","verify_trio.py"])
    paths.extend(TOOLS + name for name in ["study.py","study_references.py","dragmap_reference.py"])
    paths.extend(ENTRY.replace("DragenCli.java", c + ".java") for c in (*CLASSES,"JLinAlgCli","DragenCli"))
    paths.extend("src/test/java/org/jlinalg/cli/" + name + "Test.java" for name in CLASSES)
    data, _ = blobs(study, paths)
    records = {name:json.loads(data[DIR + name + ".json"]) for name in RECEIPTS}
    jar, tests = check_packaged(records)
    archive = records["STUDY-ARCHIVE"]
    expected = {profile + "/" + filename:value for profile, products in records["STUDY-PACKAGED"]["product_sha256"].items()
                for filename, value in products.items()}
    expected["study-packaged.json"] = sha(data[DIR + "STUDY-PACKAGED.json"])
    need(archive["status"] == "PASS" and archive["jar_sha256"] == jar and archive["bytes"] == 40528
         and valid_sha(archive["sha256"]) and archive["member_sha256"] == expected, "all seven retained study outputs")
    check_source_roles(records)
    references = check_references(records)
    mapping = check_alignment(records, jar)
    hashes = {name:sha(content) for name,content in sorted(data.items())}
    evidence_sha256 = hashlib.sha256("".join(f"{v}  {k}\n" for k,v in hashes.items()).encode()).hexdigest()
    return dict(study_commit=study, tested_jar_sha256=jar, tests=tests, artifact_sha256=hashes,
                evidence_set_sha256=evidence_sha256, original_mapper_comparison=mapping, workbook_observations=1174,
                workbook_row_visits=2275, workbook_numeric_summary_values=210, trio_threshold_controls_per_profile=480,
                published_vendor_pedigree_examples=1, skipped_original_commands=["align-call-original","joint-trio-original"],
                generation_verified_references=references)
