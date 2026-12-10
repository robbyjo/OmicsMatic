"""Apply the Bowtie 1 source audit and reference/mapping qualification to the frozen catalog."""
import argparse
from collections import Counter
import hashlib
import json

import ataqv_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "36379645d5476f92cdd8329fc2771fe50f903c5f"
STUDY = "5374f57b7c297f86b20d30c6a625f3fdc549306e"
TOOL = "bowtie1"
DIR = "docs/literature/bowtie1/"
REGISTRY, SCOPE, ROLES = (DIR + name for name in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/Bowtie1Cli.java"
GUIDE, NOTICE = "literature/bowtie1/PAPERS.md", "bowtie1-notice"
NATIVE = ["bowtie1 inspect"]
UPSTREAM = ["bowtie1 build-original", "bowtie1 align-original", "bowtie1 inspect-original", "bowtie1 ribo-align"]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
DETAIL = ("Java reads reference names, lengths and FASTA from small and large Bowtie 1 nucleotide indexes. "
          "The alignment commands use the original Bowtie engine, including the two-stage rRNA and "
          "transcript workflow. These operations earn one family credit.")
NOTES = {"P001": "Bowtie 1.3.1 removed rRNA reads and aligned the retained reads to the study's longest "
                 "WBcel235 coding transcript per gene with 21-nucleotide flanks.",
         "P124": "Bowtie 1.0.0 aligned trimmed ATAC-seq reads to hg38 with -v 2 --best --strata -m 1. "
                 "A separate Bowtie 2 alignment used gRNA library indexes for the guide-count analysis."}
ACTION = ("Supply the correct index basename, assembly, read orientation and version. Inspect the rRNA "
          "and transcript indexes separately. P001 did not release the original rRNA index or depletion "
          "settings; record the replacement reference and mismatch limit. Suppressed multimappers and unaligned reads have distinct "
          "outcomes. SKIP3 identifies a missing runtime, input or unavailable downstream step; FAIL2 "
          "identifies an incompatible format or failed execution. Read WARNINGS.md before using the output.")
HASHES = {"P001": "df3d72bc2d6e44af77f188c72cd7596bbd36b4b82ef9f6c48136b516b9454bbd",
          "P124": "9da5cf123f884f9c7a732f03d64e8a75cbd3ae28a3b3cda287b5eed08f511941"}
BOWTIE2_P124 = "bd3d000148ce9590a715a7b72ed16a55df463ee50e475c3b6de7b5c53519f435"


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1, observations=old["observations"] + 3,
                reviewed_uses=old["reviewed_uses"] + 3)


def handover(raw, qualification):
    blocks = raw.decode().split("\n\n")
    for old, new in [("**409 tool families**", "**410 tool families**"), ("159 native", "160 native"),
                     ("3,072 cataloged", "3,075 cataloged"), ("170 missing labels", "169 missing labels"),
                     ("ataqv/REGISTRY.json", "bowtie1/REGISTRY.json")]:
        require(old in blocks[1], "Predecessor handover changed at " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    i = next(i for i, block in enumerate(blocks) if block.startswith("**Next feasible priority is Bowtie"))
    gated = blocks[i][blocks[i].index("BCLConvert (three studies)"):]
    blocks[i] = ("**Next feasible RNA-seq priority is dupRadar (P182).** The authors used dupRadar with "
                 "Picard for duplication QC. Use a public duplicate-marked alignment and matched gene "
                 "annotation to qualify the per-gene duplication-versus-expression analysis. The study's "
                 "original alignments are controlled. [Reviewed paper role](isotwas/STUDY-ROLES.md). " + gated)
    new = [DETAIL + " [Commands and paper roles](bowtie1/PAPERS.md)",
           qualification + " [Ribo-seq comparison](bowtie1/RIBO-ALIGN.md) · [ATAC-seq control](bowtie1/HISTORICAL.md)",
           ACTION + " [Inspect indexes](bowtie1/NATIVE.md) · [Original commands](bowtie1/ORIGINAL.md)"]
    return "\n\n".join(blocks[:2] + new + blocks[2:]).encode()


def update_role(paper, ledger, source):
    pid = paper["paper_id"]
    loc = source["primary"]
    require(source["doi"] == paper["doi"] and source["pmcid"] == paper["pmcid"] and
            loc["sha256"] == HASHES[pid], "Paper or source locator changed: " + pid)
    uses = [r for r in paper["tools"] if r["tool_id"] == TOOL]
    reviews = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
    if pid == "P001":
        use, = uses
        review, = reviews
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == loc["sha256"],
                "P001 prior observation differs")
    else:
        require(not uses and not reviews, "P124 Bowtie 1 already present")
        two, = [r for r in paper["tools"] if r["tool_id"] == "bowtie2"]
        require(two["evidence_paragraph_index"] == 46 and two["evidence_paragraph_sha256"] == BOWTIE2_P124,
                "P124 Bowtie 2 guide analysis changed")
        common = dict(tool_id=TOOL, analysis_role="Short-read alignment of ATAC-seq reads to hg38",
                      matched_text=loc["matched_text"], evidence_section=loc["section"],
                      evidence_paragraph_index=loc["paragraph_index"], evidence_paragraph_sha256=loc["sha256"],
                      evidence_locator=paper["fulltext_url"]+" (section: "+loc["section"]+")")
        use = dict(common, tool="Bowtie 1", extraction_score=15, usage_context="analysis-method-description",
                   review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                   version_reported_near_name=source["version"], evidence_selection="individually-reviewed-paragraph")
        review = dict(common, pmcid=paper["pmcid"], doi=paper["doi"], version_reported=source["version"])
        paper["tools"].append(use)
        ledger["reviews"].append(review)
    for row in (use, review):
        row.update(use_summary=source["role"], implementation_scope_note=NOTES[pid])
        row["source_role_qualification"] = dict(record=ROLES, reported_version=source["version"],
                                                method_references=source["method_references"])
    return dict(use_summary=source["role"], primary=loc)



def extend_bowtie2(papers, tools, ledger, roles):
    """Attach two reviewed paper uses to the existing Bowtie 2 evidence and credit."""
    item, = [r for r in tools if r["id"] == "bowtie2"]
    prior_papers = set(item["papers"])
    require(len(prior_papers) == item["paper_count"] == 33 and
            item["implementation_status"] == "upstream-adapter-validated" and not prior_papers & roles.keys(),
            "Bowtie 2 attribution or tested implementation changed")
    view = {}
    for paper in (p for p in papers if p["paper_id"] in roles):
        pid = paper["paper_id"]
        role = roles[pid]
        loc = role["primary"]
        require(paper["xml_sha256"] == role["xml_sha256"] and paper["doi"] == role["doi"] and
                paper["pmcid"] == role["pmcid"], "Wrong frozen Bowtie 2 source: " + pid)
        require(not any(r["tool_id"] == "bowtie2" for r in paper["tools"]) and
                not any(r["tool_id"] == "bowtie2" and r["pmcid"] == paper["pmcid"] for r in ledger["reviews"]),
                "Duplicate Bowtie 2 role: " + pid)
        common = dict(tool_id="bowtie2", analysis_role="Short-read alignment", use_summary=role["role"],
                      matched_text=loc["matched_text"], evidence_section=loc["section"],
                      evidence_paragraph_index=loc["paragraph_index"], evidence_paragraph_sha256=loc["sha256"],
                      evidence_locator=paper["fulltext_url"]+" (section: "+loc["section"]+")",
                      implementation_scope_note="Paper attribution only. This review did not replay this study's alignment.",
                      source_role_qualification=dict(record=DIR+"BOWTIE2-ROLES.json", reported_edition=role["version"],
                                                     attribution="study text"))
        paper["tools"].append(dict(common, tool="Bowtie 2", extraction_score=15, usage_context="analysis-method-description",
                           review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                           evidence_selection="individually-reviewed-paragraph", version_reported_near_name=role["version"]))
        ledger["reviews"].append(dict(common, pmcid=paper["pmcid"], doi=paper["doi"], version_reported=role["version"]))
        view[pid] = dict(use_summary=role["role"], primary=loc)
    item["papers"] = sorted(prior_papers | roles.keys())
    item["paper_count"] = len(item["papers"])
    item["additional_source_role_qualifications"] = {pid:DIR+"BOWTIE2-ROLES.json" for pid in roles}
    return item, view


def transition(study):
    before = {path: raw_git(BASE, path) for path in [*META, SUMS, HANDOVER, previous.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[path]) for path in
                                               [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Invalid predecessor census")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    scope, roles, other_roles = evidence(study)
    tool, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(tool["papers"] == ["P001"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Bowtie 1 coverage or paper census changed")
    paper_notes = {p["paper_id"]:update_role(p, ledger, roles["papers"][p["paper_id"]])
                   for p in papers if p["paper_id"] in NOTES}
    bowtie2, bowtie2_view = extend_bowtie2(papers, tools, ledger, other_roles["papers"])
    for row in (tool, provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, study_validation_note=scope["study_qualification"], current_documentation="docs/"+GUIDE,
                public_commands=PUBLIC, native_commands=NATIVE, upstream_commands=UPSTREAM, current_qualification=SCOPE,
                public_CLI_available=True, project_adapter_available=True, global_CLI_dispatch_available=True,
                source_role_qualification=ROLES, source_roles_reviewed=2, paper_role_coverage=NOTES,
                papers=sorted(NOTES), paper_count=2,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n, counts = totals(), Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, bowtie1_scope=SCOPE, implementation_status_counts=dict(counts),
                   paper_tool_observations=n["observations"], reviewed_tool_uses=n["reviewed_uses"])
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
            including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    correction = reconcile_named_coverage(tools, registry)
    require(not any(correction["provider_fields_corrected"].values()) and
            validate(papers, tools, summary, ledger, registry) == n, "Invalid catalog transition")
    old_tools = json.loads(before[META[1]])
    old_bowtie2, = [t for t in old_tools if t["id"] == "bowtie2"]
    bowtie2_changed = {"papers","paper_count","additional_source_role_qualifications"}
    require({k:v for k,v in bowtie2.items() if k not in bowtie2_changed} ==
            {k:v for k,v in old_bowtie2.items() if k not in bowtie2_changed}, "Bowtie 2 implementation changed")
    require([t for t in tools if t["id"] not in {TOOL,"bowtie2"}] ==
            [t for t in old_tools if t["id"] not in {TOOL,"bowtie2"}], "Unrelated tool changed")
    require([t for t in registry if t["id"] != TOOL] ==
            [t for t in json.loads(before[previous.REGISTRY]) if t["id"] != TOOL], "Unrelated provider changed")
    new_bowtie2_pmcids = {r["pmcid"] for r in other_roles["papers"].values()}
    def excluded(row, pmcid):
        return row["tool_id"] == TOOL or (row["tool_id"] == "bowtie2" and pmcid in new_bowtie2_pmcids)
    def other(rows):
        return [dict(p, tools=[r for r in p["tools"] if not excluded(r, p["pmcid"])]) for p in rows]
    require(other(papers) == other(json.loads(before[META[0]])), "Unrelated paper or Bowtie 2 observation changed")
    require([r for r in ledger["reviews"] if not excluded(r,r["pmcid"])] ==
            [r for r in json.loads(before[META[7]])["reviews"] if r["tool_id"] != TOOL], "Unrelated review changed")
    require(len(set(bowtie2["papers"]) & set(tool["papers"])) == 1 and
            set(bowtie2["papers"]) | set(tool["papers"]) == set(roles["all_canonical_bowtie_family_mentions"]),
            "Direct Bowtie family paper set differs from the 36-paper source disambiguation")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=sorted(NOTES),
                 new_observations=3, newly_reviewed_paper_uses=[["P124", TOOL], ["P050","bowtie2"], ["P102","bowtie2"]],
                 direct_uses=2, paper_notes=NOTES, newly_reviewed_existing_family_uses={"bowtie2":sorted(bowtie2_view)},
                 bowtie2_source_role_addendum=DIR+"BOWTIE2-ROLES.json", new_bowtie2_family_credit=0,
                 implementation_scope=DETAIL, required_actions=ACTION, covered_families=[TOOL], qualified_family_credit=1,
                 new_native_family_credit=1, new_upstream_family_credit=0,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"] == "missing"))
    after = {p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY], [papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER] = handover(before[HANDOVER], scope["study_qualification"])
    headline = "250 papers · 600 named tools · 410 validated families (160 native, 250 upstream) · 3,075 reviewed observations · 0 pending · 169 missing labels"
    notice = ("Bowtie 1 reference inspection and short-read alignment", headline, DETAIL+" "+scope["study_qualification"],
              ACTION, GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool,paper_notes),(bowtie2,bowtie2_view)], None, notice))
    update_checksums(before, after)
    return before, after


def evidence(study):
    require(study and len(study) == 40, "Supply the immutable package and scientific evidence commit")
    hashes = {}
    def document(name):
        data = raw_git(study, DIR + name)
        hashes[name] = hashlib.sha256(data).hexdigest()
        return json.loads(data) if name.endswith(".json") else data

    build = document("BUILD.json")
    jar = build["jar_sha256"]
    require(len(jar) == 64 and build["status"] == "PASS", "Final CLI build unverified")
    for name, expected in build["source_sha256_lf"].items():
        require(hashlib.sha256(raw_git(study, name).replace(b"\r\n", b"\n")).hexdigest() == expected,
                "Packaged source differs: " + name)
    roles = document("SOURCE-ROLES.json")
    require(roles["status"] == "PASS" and roles["frozen_papers"] == 250 and
            roles["direct_uses"] == 2 and set(roles["papers"]) == set(NOTES) and
            len(roles["all_canonical_bowtie_family_mentions"]) == 36 and
            "P102" in roles["original_method_citation_exclusions"], "Frozen Bowtie source census differs")
    for pid, version in [("P001", "1.3.1"), ("P124", "1.0.0")]:
        require(roles["papers"][pid]["version"] == version and
                roles["papers"][pid]["primary"]["sha256"] == HASHES[pid], "Role or release changed: " + pid)
    other_roles = document("BOWTIE2-ROLES.json")
    other_hashes = {"P050":"7c82ee1cdcd75de24dc88a845a82d71b4343a5d28abfa3fbfe76d9a1852c88fa",
                    "P102":"408b1e04e340147969fc92507e3b9a5c419f0e1ba08a5d068fac763d7c1affc3"}
    require(other_roles["status"] == "PASS" and other_roles["new_bowtie2_source_observations"] == 2 and
            {p:v["primary"]["sha256"] for p,v in other_roles["papers"].items()} == other_hashes and
            all(v["validation"] == "Bibliographic attribution only." for v in other_roles["papers"].values()),
            "Additional Bowtie 2 evidence or scope changed")
    native = document("NATIVE-COMPARISON.json")
    inputs = native["inputs"]
    require(native["status"] == "PASS" and native["jar_sha256"] == jar and
            native["upstream_revision"] == "73821b466021616d0773539ec06867c968b677e9" and
            native["exact_output_comparisons"] == len(native["comparisons"]) == 26 and
            all(len(row["common_sha256"]) == 64 and row["bytes"] for row in native["comparisons"]),
            "Incomplete native inspection proof")
    for label, refs, bases in [("p001-transcripts-small", 20145, 25698117),
                               ("p001-transcripts-large", 20145, 25698117), ("p001-rrna-small", 22, 10674)]:
        require(inputs[label]["references"] == refs and inputs[label]["bases"] == bases and
                {r["format"] for r in native["comparisons"] if r["case"] == label} == {"names","summary","fasta"},
                "Reference or operation changed: " + label)
    require(native["edge_cases"]["truncated_records"]["status"] == 2 and
            native["edge_cases"]["missing_member"]["status"] == 3 and
            native["edge_cases"]["singleton_only_runs"]["native_warning"],
            "Native warnings or recovery unverified")
    original = document("ORIGINAL-QUALIFICATION.json")
    pipe = document("PIPELINE-COMPARISON.json")
    historical = document("HISTORICAL-COMPARISON.json")
    study_results = document("STUDY-COMPARISON.json")
    refs = document("STUDY-REFERENCES.json")
    trim = document("STUDY-TRIMMING.json")
    codons = document("STUDY-CODONS.json")
    for manifest in ("ORIGINAL-REFERENCES.json", "HISTORICAL-REFERENCES.json"):
        archived = document(manifest)["objects"]
        require(archived and all(r["bytes"] > 0 and str(r["generation"]).isdigit() and
                len(r["sha256"]) == 64 and r["complete_generation_readback"] for r in archived),
                "Incomplete exact-version reference: " + manifest)
    installer = document("ORIGINAL-INSTALLER.json")
    historical_installer = document("ORIGINAL-HISTORICAL-INSTALLER.json")
    require(installer["version"] == "1.3.1" and installer["installed_system_check"]["exit"] == 0 and
            installer["private_official_restore"]["complete_archive_and_payload_verified"] and
            historical_installer["status"] == "PASS" and historical_installer["jar_sha256"] == jar,
            "Version-matched Bowtie runtime restoration unverified")
    for name in ("NATIVE.md", "ORIGINAL.md", "PAPERS.md", "RIBO-ALIGN.md", "HISTORICAL.md", "STUDY-SOURCES.json"):
        document(name)
    original_cases = {r["case"]:r for r in original["alignments"]}
    failures = {r["case"]:r["exit"] for r in original["negative_controls"]}
    require(original["jar_sha256"] == jar and original["version"] == "1.3.1" and
            {r["case"] for r in original["build_inspect"]} == {"worm", "small", "large"} and
            all(r["index_bytes_equal"] and r["inspect_bytes_equal"] for r in original["build_inspect"]) and
            set(original_cases) == {"measured-v2","low-vs-high-quality","all-fasta","suppress-in-un",
                                    "sample-over","paired","empty-fastq"} and
            [original_cases["measured-v2"][k] for k in ("processed","unaligned","suppressed","reported_templates")]
            == [20000,4925,9971,5104] and failures == {"missing-index":3,"partial-index":2,"incompatible-modes":2,
            "truncated-fastq":2,"unequal-mates":2,"version-mismatch":3} and
            not any(r["partial_scientific_outputs"] for r in original["negative_controls"]),
            "Authentic Bowtie package, read counts or diagnostic controls incomplete")
    pipeline_cases = {r["case"]: r for r in pipe["cases"]}
    require(pipe["jar_sha256"] == jar and pipe["status"] == "PASS" and
            set(pipeline_cases) == {"mixed", "all_rrna", "zero_input", "no_unique"} and
            all(r["sorted_sam_and_side_reads_match"] and r["bam_records_match"] for r in pipeline_cases.values()) and
            pipe["expected_skip"]["exit_code"] == 3 and not pipe["expected_skip"]["partial_results"],
            "Paired rRNA/transcript workflow or second-stage missing-reference handling incomplete")
    require(historical["jar_sha256"] == jar and historical["status"] == "PASS" and
            historical["bowtie_version"] == "1.0.0" and historical["study_flags"] == ["-v","2","--best","--strata","-m","1"] and
            historical["all_ordered_sam_records_exact"] and historical["ordered_sam_rows"] == 2298 and
            historical["identical_inspect_files"] == 3 and historical["identical_paired_side_fastqs"] == 4,
            "The P124 1.0.0 alignment flags or the independent historical control changed")
    require(refs["status"] == "PASS" and len(refs["objects"]) == 2 and
            all(r["complete_generation_readback"] and r["bytes"] > 0 and len(r["sha256"]) == 64 and
                r["exact_object"].split("#")[-1].isdigit() for r in refs["objects"]),
            "Complete P001 archive generation readback required")
    sensitivity = document("STUDY-SENSITIVITY.json")
    require(sensitivity["status"] == "PASS" and sensitivity["jar_sha256"] == jar and
            [r["rrna_mismatches"] for r in sensitivity["cases"]] == [0,1,2,3] and
            all(r["all_direct_packaged_rrna_records_equal"] for r in sensitivity["cases"]),
            "Mismatch sensitivity does not preserve all four original rRNA assignments")
    require(study_results["jar_sha256"] == jar and trim["status"] == codons["status"] == "PASS" and
            trim["run"] == codons["archive_run"] == "SRR28617935" and
            trim["source_records"] == codons["all_run_records"] == 41341666 and trim["posttrim_records"] == 38129384 and
            codons["biological_comparison_complete_sample"] is False,
            "Measured lane, trimming or biological-comparison limits differ")
    bam = document("STUDY-BAM-HANDOFF.json")
    require(bam["status"] == "PASS" and bam["jar_sha256"] == jar and len(bam["package_BAM_sha256"]) == 64 and
            bam["selected_lengths_nt"] == [27,28,29,30,31], "Measured BAM handoff changed")
    read_counts = study_results["complete_counts"]
    streams = study_results["compared_read_streams"]
    require(study_results["status"] == "PASS" and study_results["complete_sequencing_lane"] == trim["run"] and
            read_counts == dict(input_reads=38129384, rrna_aligned=29369024, after_rrna=8760360,
                                transcript_unique_best=4804455, transcript_multiple_best=636050,
                                transcript_unaligned=3319855) and set(streams) == {"rRNA_alignments","depleted_FASTQ",
                                "unique_transcript_alignments","suppressed_FASTQ","unmapped_FASTQ","unique_transcript_BAM"} and
            all(r["matching_by_input_read_ID"] and r["records"] > 0 for r in streams.values()),
            "Complete lane alignment, filtering or BAM comparison changed")
    qualification = ("P001 used the 1.3.1 engine for two successive worm ribosome-profiling alignments. "
                     "The packaged and direct Bowtie runs matched across 38,129,384 trimmed reads in one full lane, "
                     "including 4,804,455 unique best transcript alignments. The sample also has a second lane. "
                     "Native and original readers recovered the full 20,145-transcript reference. "
                     "P124 used 1.0.0 for ATAC-seq. Its flags were exercised separately on public hg38 "
                     "chromosome 22. The gRNA analysis in that paper used Bowtie 2. "
                     "Two additional Bowtie 2 paper attributions, P050 and P102, extend its source roster "
                     "to 35 papers without an additional execution claim or family credit.")
    return dict(evidence_commit=study, evidence_sha256=hashes, package_sha256=jar, public_commands=PUBLIC,
                native_commands=NATIVE, upstream_commands=UPSTREAM, study_qualification=qualification), roles, other_roles


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", default=STUDY, help="Published study and package evidence commit")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--plan", action="store_true", help="Calculate the transition in memory")
    modes.add_argument("--apply", action="store_true", help="Write the reviewed artifacts and checksums")
    args = parser.parse_args()
    before, after = transition(args.study)
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
