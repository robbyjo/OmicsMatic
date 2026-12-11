"""Require the tested FragPipe package, public study results and original runtime comparisons in immutable Git."""
import hashlib
import json
import re
import subprocess

from scdist_evidence import blobs, sha, valid_sha
from fragpipe_catalog import BASE, ENTRY, NATIVE, PAPERS, ROOT, UPSTREAM

DOC = "docs/literature/fragpipe/"
TOOLS = "tools/literature/fragpipe/"
P133_REPORT = "494c490166b3f0ef884a9214ea481f99f7a5d387b6dcb2e037ac6089ea93dfbe"
MZML = "711ac14b666f14817c208bd4d39b738e96ac827574c4639d8f8f6eebbfde9c83"
REPRINT = {"reprint.spc.tsv": (6118, "3edf94088307947f80ac40e5220adcc83ce85d3c2d7b0341a251b54414f8e5f6"),
           "reprint.int.tsv": (5816, "adc62e7457a9a52a5d815b101b23552ae4097b5df8bede3eb7467a0191deafef")}
INHERITED = ["docs/literature/msfragger/REFERENCE-GCS.json", "docs/literature/metaboanalyst-proteomics/REFERENCE-GCS.json"]
MEASURES = {"intensity", "maxlfq", "spectral-count", "unique-spectral-count", "total-spectral-count"}
CMDS = set(NATIVE + UPSTREAM)


def need(condition, item):
    if not condition:
        raise ValueError("Incomplete FragPipe evidence: " + item)


def ancestor(first, last):
    subprocess.run(["git", "merge-base", "--is-ancestor", first, last], cwd=ROOT, check=True)


def check_build(study, build):
    source = build["source_commit"]
    need(build["status"] == "PASS" and valid_sha(build["jar_sha256"]) and build["jar_bytes"] > 0, "tested distribution")
    production = {ENTRY, *(ENTRY.replace("FragPipeCli", name) for name in
                           ["JLinAlgCli", "FragPipeOriginal", "FragPipeProteinMatrix", "FragPipeCentroid", "FragPipeReprint"])}
    tests = build["junit"]
    minimum = {"org.jlinalg.cli.FragPipe" + name + "Test": count
               for name, count in (("ProteinMatrix",6),("Original",4),("Reprint",3),("Centroid",3))}
    need(minimum.keys() <= tests.keys() and all(tests[k]["tests"] >= v for k,v in minimum.items()), "native and original test suites")
    needed = production | {"src/test/java/" + name.replace(".", "/") + ".java" for name in tests}
    need(needed <= set(build["source_files"]), "producing sources and test suites")
    compiled, _ = blobs(source, build["source_files"])
    consumed, _ = blobs(study, build["source_files"])
    need(compiled == consumed, "sources have changed since the tested build")
    ancestor(BASE, source)
    ancestor(source, study)
    need(all(r["tests"] > 0 and r["failures"] == r["errors"] == r["skipped"] == 0 for r in tests.values()) and
         build["total_tests"] == sum(r["tests"] for r in tests.values()), "all reported local tests")
    help_data = build["packaged_help"]
    need({"fragpipe " + cmd for cmd in help_data} == CMDS and all(item["exit"] == item["with_global_flags_exit"] == 0 and valid_sha(item["help_sha256"])
         for item in help_data.values()), "all five packaged public entry points")
    return build["jar_sha256"]


def check_matrices(jar, study, matrix):
    for pid, (pmc, doi, xml, paragraph, idx, section, edition) in PAPERS.items():
        item = study["methods"][pid]
        need((item["doi"], item["version"], item["paragraph_sha256"], item["xml_sha256"]) ==
             (doi, edition, paragraph, xml), "study sources for " + pid)
    need(study["P027"]["protein_rows"] == study["P027"]["accessions"] == 2041, "P027 accession table")
    need(study["P027"]["selected_counts"]["ZC3H14"]["3xHA-CAAP1"] == 76, "P027 source counts")
    panel = study["P133"]["report"]
    need(study["inputs"]["combined_protein.tsv"]["sha256"] == matrix["report_sha256"] == P133_REPORT and
         panel["groups"] == panel["distinct_protein_keys"] == matrix["protein_groups"] == 3857 and
         panel["indistinguishable_protein_groups"] == 60, "complete P133 report")
    need(study["P133"]["deposit"]["database_contents"]["fasta_headers"] == 0 and
         study["inputs"]["2023-04-10-decoys-uniprot_hum_proteome.fasta"]["sha256"] ==
         "237d5c0d23923b5ee8e57b1a2528d82f203be63f1b628b7d802bb1c8a1c50034", "deposited FASTA contents")
    need("skipped" in study["upstream_search"].lower() and matrix["status"] == "PASS" and matrix["jar_sha256"] == jar,
         "study versus packaged execution boundary")
    need(matrix["runs"] == panel["sample_column_order"] == ["10","11","12","7","8","9"] and
         set(matrix["measures"]) == set(panel["measures"]) == MEASURES and matrix["group_annotation_sha256"] ==
         panel["annotations"]["sha256"], "all five matrices and row annotations")
    for name, source in panel["measures"].items():
        actual = matrix["measures"][name]
        need(actual["matrix_sha256"] == source["sha256"] and valid_sha(source["sha256"]) and
             actual["matched_cells"] == source["cells"] == 3857 * 6, "measured values: " + name)
        if name.endswith("count"):
            need(actual["matched_combined_counts"] == 3857 and source["combined_count_mismatches"] == 0,
                 "integer count sums: " + name)
    need(matrix["total_matched_cells"] == 115710 and matrix["total_matched_combined_counts"] == 11571, "P133 total comparisons")


def check_reprint(jar, data):
    need(data["status"] == "PASS" and data["jar_sha256"] == jar and data["search_rerun"] is False and
         data["accession"] == "PXD083610" and data["all_zero_intensity_groups_omitted"] == 302, "REPRINT release")
    need(set(data["versions"]) == {"FragPipe version 22.0", "IonQuant version 1.10.27", "Philosopher version 5.1.1"}
         and set(data["reports"]) == set(REPRINT), "exporting versions and products")
    for name, (count, digest) in REPRINT.items():
        item = data["reports"][name]
        need(item["source_sha256"] == item["java_sha256"] == digest and item["protein_groups"] == count and
             item["experiments"] == 14 and item["matched_numeric_cells"] == count * 14 and item["matched_bytes"] > 0,
             "deposited bytes: " + name)


def check_centroid(jar, report):
    need(report["jar_sha256"] == jar and valid_sha(report["wrapper_sha256"]) and valid_sha(report["reader_sha256"]), "QC runtime")
    cases = {r["input"]: r for r in report["cases"]}
    expected = {"tiny.pwiz.1.1.mzML": "upstream_pass", "flag-centroid.mzXML": "upstream_pass",
                "flag-profile.mzXML": "profile_detected", "spacing-coarse.mzXML": "upstream_pass",
                "spacing-dense.mzXML": "profile_detected", "remove-low.mzXML": "upstream_pass", "single.mzXML": "upstream_pass"}
    need(cases.keys() >= expected.keys() and cases["tiny.pwiz.1.1.mzML"]["input_sha256"] == MZML, "public and boundary spectrum inputs")
    for name, status in expected.items():
        case = cases[name]
        need(case["adapter_exit"] == 0 and case["original_status"] == case["status"] == status and
             int(case["original_exit"]) == (0 if status == "upstream_pass" else 1) and int(case["scan_elements"]) > 0,
             "direct versus packaged centroid outcome: " + name)
    return len(expected)


def check_headless(jar, all_records):
    observed = {}
    for item in all_records:
        if not isinstance(item, dict) or item.get("jar_sha256") != jar or "launcher_sha256" not in item:
            continue
        edition = str(item["version"])
        if edition not in {"18.0", "24.0"}:
            continue
        cases = item["cases"]
        need(valid_sha(item["launcher_sha256"]) and item["example_sha256"] == MZML and
             {case["mode"] for case in cases} == {"run-original","dry-run-original"}, "direct headless cases " + edition)
        for case in cases:
            need(case["original_exit"] == 1 and case["original_protein_reports"] == 0 and case["adapter_exit"] == 3 and
                 case["adapter_status"] == "skipped" and "msfragger" in case["dependency_diagnostic"].lower() and
                 valid_sha(case["direct_log_sha256"]) and valid_sha(case["adapter_warning_sha256"]), "matched skip " + edition)
        observed[edition] = len(cases)
    need(set(observed) == {"18.0", "24.0"}, "both installed editions")
    return observed


def check_references(records, original, metabo):
    pinned = {}
    for label in ("ORIGINAL-REFERENCES", "STUDY-REFERENCES", "REPRINT-REFERENCES"):
        objects = records[label]["objects"]
        group = {}
        for r in objects:
            uri = r["uri"] + "#" + str(r["generation"])
            need(uri not in pinned and r["name"] not in group and r["uri"].startswith("gs://fhs-data/joehanes/omicsmatic/references/")
                 and str(r["generation"]).isdigit() and r["bytes"] > 0 and valid_sha(r["sha256"]) and
                 bool(r["crc32c"]) and bool(r["md5"]) and uri in r["restore"] and
                 (r.get("full_generation_readback") is True or r.get("full_readback_verified") is True), "reference " + uri)
            pinned[uri] = r["bytes"]
            group[r["name"]] = r["sha256"]
        if label == "REPRINT-REFERENCES":
            need(group.keys() == {"combined_protein.tsv","experiment_annotation.tsv","reprint.int.tsv","reprint.spc.tsv",
                                  "fragpipe.workflow","log_2025-01-07_15-58-23.txt"} and
                 all(group[k] == digest for k, (_,digest) in REPRINT.items()), "REPRINT comparison inputs")
        if label == "STUDY-REFERENCES":
            source = records["STUDY-RESULTS"]["inputs"]
            zen = records["STUDY-ZENODO"]
            need(group.keys() == {"P027.xml","P133.xml","pride-files.json","PXD066297_community_annotated.sdrf.tsv",
                                  "submission.px_1","2023-04-10-decoys-uniprot_hum_proteome.fasta","masspec_post_process_sgPTGES3.tar"}
                 and group["masspec_post_process_sgPTGES3.tar"] == zen["archive_sha256"] and
                 all(group[k] == source[k]["sha256"] for k in group.keys() & source.keys()), "study reference inputs")
        if label == "ORIGINAL-REFERENCES":
            need(group == {"tiny.pwiz.1.1.mzML": MZML,
                           "P02768.fasta": "a5176a6db2f87e6b4408dd50f6719cfb5acda37ef44d703a792b0a190cf455b6"}, "centroid and search controls")
    p027, = (r for r in original["objects"] if r["study"] == "P027")
    repeated = [("p027.xlsx", p027, "full_generation_readback_verified"),
                *((k, metabo[k], "verified_full_readback") for k in ["p133.xlsx", "combined_protein.tsv"])]
    for name, item, checked in repeated:
        uri = item["uri"] + "#" + str(item["generation"])
        source = records["STUDY-RESULTS"]["inputs"][name]
        need(item[checked] and uri not in pinned and uri in item["restore"] and str(item["generation"]).isdigit() and
             item["bytes"] == source["bytes"] and item["sha256"] == source["sha256"], "reused public input " + name)
        pinned[uri] = item["bytes"]
    return {"objects": len(pinned), "bytes": sum(pinned.values()), "reused_existing_generations": len(repeated)}


def verify_evidence(study):
    need(isinstance(study, str) and re.fullmatch("[0-9a-f]{40}", study), "supply --study with a full immutable Git commit")
    ancestor(BASE, study)
    names = subprocess.check_output(["git","ls-tree","-r","--name-only",study,"--",DOC,TOOLS],cwd=ROOT).decode().splitlines()
    required = {DOC + name for name in ["BUILD.json","MATRIX-QUALIFICATION.json","REPRINT-QUALIFICATION.json",
                "STUDY-RESULTS.json","STUDY-ZENODO.json","P133-REPRINT.json","ORIGINAL-LINUX.json","ORIGINAL-CENTROID.json",
                "ORIGINAL-HEADLESS.json","PAPERS.md","README.md","ORIGINAL.md"]}
    required.update(DOC + name + ".json" for name in ("STUDY-REFERENCES", "REPRINT-REFERENCES", "ORIGINAL-REFERENCES"))
    required.update(TOOLS + name for name in ["reprint_study.py","study.py","verify_packaged_matrices.py","study_zenodo.py",
                                             "centroid_reference.py","headless_reference.py"])
    need(required <= set(names), "missing: " + ", ".join(sorted(required - set(names))))
    paths = [name for name in names if name.endswith((".md",".json",".py")) and not name.endswith(("REGISTRY.json","CATALOG-SCOPE.json"))]
    data, _ = blobs(study, paths + INHERITED)
    records = {p[len(DOC):-5]:json.loads(b) for p, b in data.items() if p.startswith(DOC) and p.endswith(".json")}
    jar = check_build(study, records["BUILD"])
    check_matrices(jar, records["STUDY-RESULTS"], records["MATRIX-QUALIFICATION"])
    check_reprint(jar, records["REPRINT-QUALIFICATION"])
    applied = records["P133-REPRINT"]
    need(applied["jar_sha256"] == jar and applied["status"] == "PASS" and applied["accession"] == "PXD066297"
         and applied["source_sha256"] == P133_REPORT and applied["secondary_annotation_sha256"] ==
         records["STUDY-RESULTS"]["inputs"]["PXD066297_community_annotated.sdrf.tsv"]["sha256"],
         "P133 REPRINT data and secondary condition annotation")
    for name, count in [("reprint.spc.tsv", 3857), ("reprint.int.tsv", 3742)]:
        item = applied["reports"][name]
        need(item["rows"] == count and item["matched_numeric_cells"] == count * 6 and valid_sha(item["sha256"]),
             "independent projection of P133 " + name)
    qc, = (r for r in records.values() if isinstance(r,dict) and "wrapper_sha256" in r and "reader_sha256" in r and r.get("jar_sha256") == jar)
    centroid_cases = check_centroid(jar, qc)
    need(records["ORIGINAL-HEADLESS"]["study_search"] == "skipped", "historical searches remain skipped")
    headless = check_headless(jar, records["ORIGINAL-HEADLESS"]["editions"])
    linux = records["ORIGINAL-LINUX"]
    need(linux["runtime"] == "FragPipe 18.0" and linux["help_exit"] in (0, 1) and len(linux["cases"]) == 2 and
         {r["mode"] for r in linux["cases"]} == {"run-original", "dry-run-original"} and
         all(r["exit"] == 1 and r["missing_MSFragger"] and r["protein_reports"] == 0 and valid_sha(r["log_sha256"])
             for r in linux["cases"]), "original historical Linux skip diagnostics")
    references = check_references(records, *(json.loads(data[path]) for path in INHERITED))
    hashes = {k:sha(v) for k,v in data.items()}
    digest = hashlib.sha256("".join(f"{v}  {k}\n" for k,v in sorted(hashes.items())).encode()).hexdigest()
    return dict(study_commit=study, artifact_sha256=hashes, evidence_set_sha256=digest,
                source_commit=records["BUILD"]["source_commit"], tested_jar_sha256=jar,
                tests=records["BUILD"]["total_tests"], P133_matched_cells=115710,
                P133_matched_combined_counts=11571, PXD083610_matched_protein_rows={"spectral_counts":6118,"intensities":5816},
                centroid_comparison_cases=centroid_cases, skipped_original_headless_cases_by_edition=headless,
                generation_verified_references=references)
