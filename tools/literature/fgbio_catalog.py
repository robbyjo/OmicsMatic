"""Review fgbio across the frozen 250 papers and publish only verified operations."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import omnipath_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "b3cc7b6cd7c2f2e3df786df8e9ec7dafe506a1c5"
DIR = "docs/literature/fgbio/"
SOURCE, SCOPE, REGISTRY = [DIR + name for name in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
TOOL = "fgbio"
GUIDE = "literature/fgbio/WORKFLOW.md"
NOTICE = "fgbio-umi-families-notice"
ENTRY = "src/main/java/org/jlinalg/cli/FgbioCli.java"
PATTERN = re.compile(r"\b(?:fg[ -]?bio|fulcrum genomics|fastqtobam|groupreadsbyumi|callduplexconsensusreads|"
                     r"callmolecularconsensusreads|filterconsensusreads|collectduplexseqmetrics|zipperbams?|clipbam)(?=\b|\d)", re.I)
ANCHORS = {"P036": {54: "40f0ddf2f78f202430b1a08848488c4d7da6a11a270256a7a70863cb3232b7c7",
                    55: "0d504680db5acb03a605605beb81d9631092aca8f4963b76b729f02c75a805e5"},
           "P137": {45: "7ec371fd9586c0904f830e9c506556138ac11a00f295557bd961d4169e4541a8",
                    46: "55160f8279ddf5e2ef508908f21ba1022f2e5adf9b071f9ae50bb61f2a2adefa"}}
USES = {
    "P036": "In its duplex sequencing pipeline, the study used fgbio 2.2.1 to extract UMIs, combine aligned and unaligned records, group paired UMIs, call and filter duplex consensus reads, and hard-clip read ends. The archived pipeline also measures duplex family sizes.",
    "P137": "For the targeted FFPE panel, fgbio 1.3.0 converted three FASTQ streams to unaligned BAM and grouped aligned templates by UMI adjacency with one mismatch and minimum mapping quality 30. The authors then called single-strand molecular consensus reads and filtered them."
}
ROLES = {"P036": "Duplex UMI consensus processing and family metrics", "P137": "UMI adjacency grouping and molecular consensus"}
SETTINGS = {
    "P036": {"version": "2.2.1", "study_assay": "human normal tissue and blood duplex sequencing",
             "paper_commands": ["FastqToBam", "ZipperBam", "GroupReadsByUmi", "CallDuplexConsensusReads", "FilterConsensusReads", "ClipBam"],
             "author_pipeline_spelling": "ZipperBams", "author_pipeline_additional_command": "CollectDuplexSeqMetrics --duplex-umi-counts",
             "group": {"strategy": "paired", "edits": 1, "min_map_q": 10, "family_size_histogram": True},
             "caller": {"min_reads": [4, 2, 2], "pre_umi_phred": 45, "post_umi_phred": 40, "min_input_base_quality": 20,
                        "max_reads_per_strand_in_code": 1000000},
             "filter": {"min_reads": [4, 2, 2], "max_read_error_rate": 0.025, "max_base_error_rate": 0.05,
                        "min_mean_base_quality": 50, "min_base_quality": 60, "max_no_call_fraction": 0.2, "require_single_strand_agreement": True},
             "clip": {"mode": "Hard", "clip_overlapping_reads": True, "five_prime_R1": 7, "five_prime_R2": 7},
             "external_processing": ["BWA-MEM 0.7.17 alignment", "samtools 1.19.2 template sorting", "alignment score filtering", "variant calling"]},
    "P137": {"version": "1.3.0", "study_assay": "targeted sequencing of human FFPE colorectal samples",
             "paper_commands": ["FastqToBam", "GroupReadsByUmi", "CallMolecularConsensusReads", "FilterConsensusReads"],
             "group": {"strategy": "adjacency", "edits": 1, "min_map_q": 30}, "fastq_streams": 3,
             "fastq_read_structures_reported": False, "molecular_caller_min_reads_explicitly_reported": False,
             "filter": {"min_contributing_reads": 2, "min_base_quality": 30, "max_read_error_rate": 0.05,
                        "max_base_error_rate": 0.1, "max_no_call_fraction": 0.2},
             "external_processing": ["Picard 2.20.3 SamToFastq and MergeBamAlignment", "BWA-MEM 0.7.17", "Mutect2 and Platypus"]}
}


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def source_record(cache, apply=False):
    cohort = json.loads(baseline(META[0]))
    verify_fixed_cohort(ROOT, ROOT / DATA, cohort)
    roles = {}
    for paper in cohort:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(prior.sha(raw) == paper["xml_sha256"], "Full text changed: " + paper["paper_id"])
        xml = ET.fromstring(raw)
        matches = [r for r in paragraphs(xml) if PATTERN.search(r["text"])]
        require(not any(PATTERN.search("".join(r.itertext())) for r in xml.findall(".//ref-list/ref")), "Review additional cited software source")
        if not matches:
            continue
        pid = paper["paper_id"]
        require(pid in ANCHORS, "Additional study role needs review: " + pid)
        require({r["paragraph_index"]: prior.sha(r["text"].encode()) for r in matches} == ANCHORS[pid], "Paper methods changed: " + pid)
        old, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        first = matches[0]["paragraph_index"]
        require(old["evidence_paragraph_index"] == first and old["evidence_paragraph_sha256"] == ANCHORS[pid][first] and
                old["version_reported_near_name"] == SETTINGS[pid]["version"], "Prior article/role version differs")
        roles[pid] = {"paper_doi": paper["doi"], "pmcid": paper["pmcid"], "xml_sha256": paper["xml_sha256"],
                      "primary": {"section": old["evidence_section"], "locator": old["evidence_locator"]},
                      "paragraphs": [{"index": r["paragraph_index"], "sha256": ANCHORS[pid][r["paragraph_index"]],
                                      "source_names": sorted(set(PATTERN.findall(r["text"])))} for r in matches],
                      "use_summary": USES[pid], "analysis_role": ROLES[pid], **SETTINGS[pid]}
    require(roles.keys() == ANCHORS.keys(), "Study roster changed")
    record = {"source_catalog": BASE, "articles_checked": len(cohort), "distinct_paper_tool_uses": len(roles), "roles": roles,
              "body_and_reference_name_search": PATTERN.pattern, "reference_only_articles": [],
              "study_source_audit": DIR + "STUDY-SOURCES.json"}
    contents = encode(record)
    path = ROOT / SOURCE
    if apply and not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("xb") as stream:
            stream.write(contents)
    require(path.is_file() and path.read_bytes() == contents, "Saved role record differs")
    return record


def totals():
    n = prior.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1, missing_labels=n["missing_labels"] - 1)


EVIDENCE = ["BUILD.json", "ORIGINAL-COMPARISON.json", "NATIVE-STRESS.json", "DEPENDENCY-CONTROLS.json", "SOURCE-ROLES.json", "STUDY-SOURCES.json"]
DETAIL = ("Native Java groups aligned, UMI-tagged templates by fgbio 1.3.0 adjacency and reports the family-size histogram. "
          "The paper profiles run the original tools for FASTQ conversion, UMI grouping, molecular or duplex consensus, "
          "and consensus filtering. The duplex profile also transfers alignment tags, clips reads and measures duplex families.")
ACTION = ("SKIP3 identifies missing inputs or a missing fgbio runtime. Supply the pinned JAR and the files named in WARNINGS.md, "
          "then rerun in a new directory. For FAIL2, correct the reported input, profile or parameter. Check warnings for empty "
          "output after filtering. ZipperBams requires the matching reference dictionary. If duplex QC returns numeric tables "
          "without plots, check Rscript, ggplot2 and scales. For P137, supply the three FASTQ read structures and the molecular caller’s minimum read count. "
          "The paper specifies the minimum of two for filtering. Both studies’ original sequences require authorization. "
          "P137’s release describes UMI-resolved BAMs. Obtain suitable pre-group inputs and family assignments to verify the historical grouping.")
PAPER_NOTES = {
    "P137": "The Java adjacency operation was compared with original fgbio 1.3.0. The original-tool profile also covers FASTQ conversion, grouping, molecular consensus and filtering. The three read structures and caller minimum are unspecified in the article. The paper’s pre-group records and corresponding molecular IDs were unavailable.",
    "P036": "The original 2.2.1 profile covers UMI extraction, alignment-tag transfer, paired grouping, duplex consensus calling and filtering, hard clipping and duplex metrics. The authors’ module and defaults identify these operations. The study FASTQs are controlled, and its historical mapping reference and cohort results require separate verification."
}
PRIORITY = ("**Implement KIN next.** P025 and P071 used KIN to infer kinship in low-coverage ancient human genomes. "
            "Start with the upstream GPL-3 example and compare all classified pairs with the original KIN run and its "
            "independently supplied pedigree. Then compare P071’s reported close relationships on available study inputs. "
            "P042 and P089 also used GISTIC. Its v2.0.23 source has an MIT license and a separate standalone distribution agreement. "
            "MaxQuant (6 papers) remains skipped pending a licensed archive. Guppy (5) needs a basecaller and raw signal, "
            "DRAGEN (4) needs a licensed platform and compatible inputs, and ColabFold (4) needs the matching prediction "
            "backend and a comparable original result. "
            "[KIN example and pedigree](https://github.com/DivyaratanPopli/Kinship_Inference/tree/730066c8d5da174692c5fc66b7a276147e3a705f/KIN_toy_example) · "
            "[P025](https://doi.org/10.1038/s41586-024-08420-x) · [P071](https://doi.org/10.1038/s41586-025-09799-x) · "
            "[GISTIC standalone terms](https://github.com/broadinstitute/gistic2/blob/1c7026d74327ea0a450ebf4a3cb5d119976be2cb/support/LICENSE.txt)")


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing predecessor catalog count")
        intro = intro.replace(old, template.format(totals()[key]))
    previous_registry = prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(previous_registry) == 1 and sum(s.startswith("**Implement fgbio next.**") for s in sections) == 1,
            "Previous registry or priority section changed")
    intro = intro.replace(previous_registry, REGISTRY.removeprefix("docs/literature/"))
    sections = [s for s in sections if not s.startswith("**Implement fgbio next.**")]
    note = DETAIL + " " + ACTION + " [Commands and validation](fgbio/WORKFLOW.md)"
    return "\n\n".join([heading, intro, note, PRIORITY, *sections]).encode()


def transition(cache, gate):
    before = {k: baseline(k) for k in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Prior coverage counts changed")
    source = source_record(cache)
    roles = source["roles"]
    item, = [row for row in inventory if row["id"] == TOOL]
    provider, = [row for row in registry if row["id"] == TOOL]
    status = "native-subset-validated"
    n = totals()
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing",
            "Previous implementation status or paper list changed")
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] == roles[pid]["paragraphs"][0]["sha256"], "Original method locator changed")
            qualification = {"record": SOURCE, "additional_methods_paragraph": roles[pid]["paragraphs"][1]["index"],
                             "original_software_comparison": DIR + "ORIGINAL-COMPARISON.json", "original_study_input_access": DIR + "STUDY-SOURCES.json"}
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(use_summary=USES[pid], analysis_role=ROLES[pid], implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=gate["public_commands"], public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY, fgbio_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                                including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    reconciled = reconcile_named_coverage(inventory, registry)
    require(not any(reconciled["provider_fields_corrected"].values()) and validate(papers, inventory, summary, ledger, registry) == n,
            "Coverage reconciliation or new census differs")
    for rows, name, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([r for r in rows if r[key] != TOOL] == [r for r in old if r[key] != TOOL], "Unrelated catalog rows changed: " + name)
    def omit_fgbio(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(omit_fgbio(papers) == omit_fgbio(json.loads(before[META[0]])), "Unrelated study records changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1,
                new_observations=0, status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("fgbio molecular families and consensus reads", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


PINS = {"P036": "bb875e9a9218b841f39bdd007492b56be25b4d112ef7c22311c554b7b60fcd2c",
        "P137": "f35f0287848516d6ac40eb248cccba9fc39c516aa1cfa05e71a86e67bb3dfd42"}


def read(name):
    return json.loads((ROOT / DIR / name).read_bytes())


def check_build(build, stress):
    require(build["status"] == "PASS" and build["jar_bytes"] > 0 and re.fullmatch("[0-9a-f]{64}", build["jar_sha256"]),
            "Missing verified executable build identity")
    sources = build["sources"]
    require(all(path in sources for path in (ENTRY, "src/main/java/org/jlinalg/cli/JLinAlgCli.java",
                "src/main/java/org/jlinalg/cli/FgbioAdjacency.java", "src/main/java/org/jlinalg/cli/FgbioAdjacencyCli.java")) and
            all(prior.sha((ROOT / path).read_bytes()) == expected for path, expected in sources.items()), "Release source revision changed")
    require(len(build["focused_junit"]) == 2 and sum(len(x) for x in build["focused_junit"].values()) >= 12,
            "Missing original-tool adapter or native adjacency regression tests")
    expected = {"umbrella help": 0, "native help": 0, "native full tagged input": 0, "native destination exists": 2,
                "missing native input": 3, "missing external jar": 3, "invalid paper profile": 2}
    require(all(build["windows_packaged_cases"][k]["exit"] == v for k, v in expected.items()), "Missing packaged error or success checks")
    require(stress["status"] == "PASS" and stress["native_jar_sha256"] == build["jar_sha256"] and stress["fgbio_jar_sha256"] == PINS["P137"] and
            stress["records_compared"] == 102347 and stress["metrics_rows"] == 12 and stress["edits"] == 1 and stress["min_map_q"] == 30 and
            all(re.fullmatch("[0-9a-f]{64}", stress[v]) for v in ("ordered_alignment_sha256", "histogram_sha256", "input_sha256")),
            "Large external-sort and competing-root original comparison changed")


def check_study_access():
    data = read("STUDY-SOURCES.json")
    ffpe, duplex = data["P137"]["ffpe_panel"], data["P036"]["dataset"]
    require(ffpe["access"] == duplex["access"] == "controlled" and ffpe["file_counts"] == {"bam": 94} and
            duplex["file_counts"] == {"fastq.gz": 891} and ffpe["accession"] == "EGAD50000001650" and duplex["accession"] == "EGAD00001015726",
            "Review historical study file access")
    processed = data["P137"]["public_downstream_data"]
    require(processed["folders"] == 17 and processed["files"] == 1496 and not processed["potential_sequence_files"] and
            not processed["files_with_umi_or_molecule_in_name"] and not processed["archives"] and processed["gzip_inner_suffixes"] == {".bed": 901},
            "Review newly accessible study inputs or potential per-molecule expected outputs")
    require(data["P036"]["pipeline_commit"] == "e7bbb9e48c41ddec2a87db557f1d937bfd6d5042" and
            len(data["P036"]["author_pipeline"]) == 3, "Original pipeline source differs")


def qualify():
    build, stress = read("BUILD.json"), read("NATIVE-STRESS.json")
    check_build(build, stress)
    check_study_access()
    dependency = read("DEPENDENCY-CONTROLS.json")
    require(dependency["status"] == "PASS" and dependency["fgbio_jar"]["sha256"] == PINS["P036"] and
            dependency["omicsmatic_jar"]["sha256"] == build["jar_sha256"], "Dependency controls used a different release")
    dep = {v["case"]: (v["original_exit"], v["packaged_exit"]) for v in dependency["cases"]}
    expected_deps = {x + "-" + command: (1, 3) if command == "ZipperBams" and x != "dict" else (0, 0)
                     for x in ("none", "fai", "dict") for command in ("ZipperBams", "FilterConsensusReads", "ClipBam")}
    require(dep == dict(expected_deps, noR=(0, 0)), "Reference dictionary, FASTA index or R absence control changed")
    original = read("ORIGINAL-COMPARISON.json")
    require(original["status"] == "PASS" and original["jar_sha256"] == build["jar_sha256"] and original["original_jar_sha256"] == PINS,
            "Scientific controls must bind to both specified original tools and the final released package")
    chains = {"P036-designed", "P036-observed", "P137-simplex", "P137-observed"}
    require({c["label"] for c in original["controls"]} == chains and len(original["controls"]) == len(chains), "Missing stage chains")
    verified = {}
    for c in original["controls"]:
        pid = c["profile"]
        require(pid == c["label"][:4] and ("SRR6109255" in c["source"]) == c["label"].endswith("-observed"),
                "Original control source classification changed")
        expected = ["reads", "raw-zip", "group", "called", "consensus-zip", "filtered"] + (["clipped"] if pid == "P036" else [])
        require(c["grouped_histogram_equal"] and [s["label"] for s in c["stages"]] == expected, "Incomplete sequence of stage outputs")
        for s in c["stages"]:
            require(s["records"] > 0 and s["all_record_fields_equal"] and s["record_order_equal"] and s["all_header_fields_except_program_command_lines_equal"] and
                    s["stage_is_packaged"] is (pid == "P036" or s["label"] not in ("raw-zip", "consensus-zip")),
                    "Unverified alignment output or incorrectly credited P137 bridge stage")
            if "index" in s:
                require(s["index"]["windows"] > 0 and s["index"]["all_occupied_16kb_windows_and_leading_window_equal"], "Unverified BAM index")
        if pid == "P036":
            require(len(c["metrics"]["tables"]) == 5 and all(t["bytes_equal"] and t["rows"] > 0 for t in c["metrics"]["tables"]) and
                    len(c["metrics"]["pdf_pages"]) == 8 and all(pg["pixels_equal"] for pg in c["metrics"]["pdf_pages"]), "Incomplete duplex family metrics")
        verified[c["label"]] = {s["label"]: s["records"] for s in c["stages"] if s["stage_is_packaged"]}
    native = original["native_controls"]
    require({v["label"] for v in native} == {"fixture-p137", "direct-P137-simplex", "direct-P137-observed", "empty", "filtered"} and
            len(native) == 5 and all(v["grouped_histogram_equal"] and v["record_order_equal"] and v["all_record_fields_equal"] for v in native),
            "Missing complete original/native SAM fields or family counts")
    fixture, = [v for v in native if v["label"] == "fixture-p137"]
    expected = original["tagged_upstream_group_tests"]
    require(fixture["records"] == 537 and fixture["molecular_ids"] == 11 and expected["release"] == "1.3.0" and
            expected["expectation_sets_checked"] >= 3 and expected["tied_shared_child_checked"] and expected["packaged_original"]["all_record_fields_equal"],
            "Original authors’ independently specified grouping expectations changed")
    require((ROOT / ("docs/" + GUIDE)).is_file() and (ROOT / DIR / "STUDY-ACCESS.md").is_file(), "Study-access instructions or command guide missing")
    return {"jar_sha256": build["jar_sha256"], "jar_bytes": build["jar_bytes"], "direct_original_jar_sha256": PINS,
            "public_commands": ["fgbio " + x for x in ("group-native", "fastq-to-bam", "group", "zipper", "call-molecular", "call-duplex",
                                                      "filter-consensus", "clip", "duplex-metrics")],
            "matched_record_counts_by_profile_and_stage": verified, "native_external_sort_records": stress["records_compared"],
            "observed_public_control": "SRR6109255, independent sequencing control from a different study",
            "historical_studies": {"P036": "SKIPPED, controlled reads", "P137": "SKIPPED, controlled UMI-resolved BAMs"},
            "evidence_sha256": {n: prior.sha((ROOT / DIR / n).read_bytes()) for n in EVIDENCE}}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--stage", choices=["source", "qualified"], required=True)
    p.add_argument("--apply", action="store_true")
    args = p.parse_args()
    if args.stage == "source":
        s = source_record(args.xml_cache, args.apply)
        print(f"{s['articles_checked']} articles verified; {s['distinct_paper_tool_uses']} reviewed study roles.")
    else:
        missing = [n for n in EVIDENCE if not (ROOT / DIR / n).is_file()]
        if missing:
            p.exit(3, "SKIP3. Missing actual comparison records: " + ", ".join(missing) + ". Rerun after validation.\n")
        before, after = transition(args.xml_cache, qualify())
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
