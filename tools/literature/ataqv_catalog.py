"""Refresh the frozen 250-paper catalog from the verified ataqv package and study comparisons."""
import argparse
from collections import Counter
import hashlib
import json

import fithichip_catalog as previous
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.HANDOVER
raw_git, encode = previous.raw_git, previous.encode
BASE = "f129eade8d95874e64653678ec414fe177ff6857"
STUDY = "52790ae0fd01827c9da1672ba0d6b61fc43b54dd"
TOOL = "ataqv"
DIR = "docs/literature/ataqv/"
REGISTRY, SCOPE, ROLES = (DIR + name for name in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ENTRY = "src/main/java/org/jlinalg/cli/AtaqvCli.java"
GUIDE, NOTICE = "literature/ataqv/PAPERS.md", "ataqv-notice"
NATIVE = ["ataqv metrics"]
UPSTREAM = ["ataqv qc-original", "ataqv report-original"]
PUBLIC = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
DETAIL = ("Java calculates ataqv 1.0.0 alignment, fragment, MAPQ, peak and TSS metrics. The original "
          "adapters generate the full metrics JSON and interactive reports from original metrics inputs.")
NOTE = ("P187 reported ataqv 1.0.0 for transcription start site enrichment and the percentage of reads "
        "overlapping peaks in donor-by-cell-type pseudobulk liver snATAC-seq alignments.")
ACTION = ("Match the BAM, peaks, exclusions and TSS to the same assembly. Use an indexed BAM for TSS, "
          "set the read group or pool explicitly, and report the HQAA denominator. Overlapping peaks can "
          "count an alignment more than once. TSS enrichment with a zero normalization denominator is "
          "unreportable. Restore the 1.0.0 runtime for SKIP3 or correct the indicated input for FAIL2.")


def totals():
    n = previous.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1,
                missing_labels=n["missing_labels"] - 1)


def handover(raw, qualification):
    blocks = raw.decode().split("\n\n")
    blocks[0] = "# Omics toolbox handover, 2026-12-10"
    for old, new in [("**408 tool families**","**409 tool families**"),("158 native","159 native"),
                     ("171 missing labels","170 missing labels"),("fithichip/REGISTRY.json","ataqv/REGISTRY.json")]:
        require(old in blocks[1], "Predecessor handover changed at " + old)
        blocks[1] = blocks[1].replace(old, new, 1)
    i = next(i for i, text in enumerate(blocks) if text.startswith("**Next accessible ATAC-seq priority is ataqv"))
    tail = blocks[i].index("BCLConvert (three studies)")
    blocks[i] = ("**Next feasible priority is Bowtie 1.3.1 (P001).** The authors used Bowtie to remove ribosomal "
                 "RNA reads and align retained reads to WBcel235 transcript isoforms. Qualify the version-1 aligner "
                 "with the documented reference sequences and options. "
                 "[Nature study](https://doi.org/10.1038/s41586-025-10058-2). " + blocks[i][tail:])
    info = [DETAIL + " [Commands and study comparison](ataqv/PAPERS.md)",
            qualification + " [Public inputs and comparison limits](ataqv/PAPERS.md)",
            ACTION + " [Metric definitions](ataqv/NATIVE.md)"]
    return "\n\n".join(blocks[:2] + info + blocks[2:]).encode()


def transition(study):
    paths = [*META, SUMS, HANDOVER, previous.REGISTRY]
    before = {path: raw_git(BASE, path) for path in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[path]) for path in
                                               [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Invalid predecessor census")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    scope, qualification = evidence(study)
    tool, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    paper, = [p for p in papers if p["paper_id"] == "P187"]
    use, = [u for u in paper["tools"] if u["tool_id"] == TOOL]
    review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
    require(tool["papers"] == ["P187"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "ataqv coverage or paper census changed")
    require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] ==
            "0074612cc7a74564dbf53627ccae7292e6898d80a8b2e4160be83765d942b3de", "P187 source paragraph changed")
    for target in (use, review):
        target["implementation_scope_note"] = NOTE
        target.setdefault("source_role_qualification", {}).update(method_review=ROLES, source_method=use["analysis_role"])
    for row in (tool, provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    tool.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, study_validation_note=qualification, current_documentation="docs/"+GUIDE,
                public_commands=PUBLIC, native_commands=NATIVE, upstream_commands=UPSTREAM, current_qualification=SCOPE,
                public_CLI_available=True, project_adapter_available=True, global_CLI_dispatch_available=True,
                source_role_qualification=ROLES, source_roles_reviewed=1, paper_role_coverage={"P187":NOTE},
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n, counts = totals(), Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, ataqv_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
            including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    correction = reconcile_named_coverage(tools, registry)
    require(not any(correction["provider_fields_corrected"].values()) and
            validate(papers, tools, summary, ledger, registry)==n, "Invalid catalog transition")
    for rows, old, field in [(tools,json.loads(before[META[1]]),"id"),
                             (registry,json.loads(before[previous.REGISTRY]),"id"),
                             (ledger["reviews"],json.loads(before[META[7]])["reviews"],"tool_id")]:
        require([r for r in rows if r[field] != TOOL] == [r for r in old if r[field] != TOOL], "Unrelated record changed")
    prior_papers = json.loads(before[META[0]])
    require([r for r in papers if r["paper_id"] != "P187"] == [r for r in prior_papers if r["paper_id"] != "P187"],
            "Unrelated paper changed")
    prior = next(r for r in prior_papers if r["paper_id"] == "P187")
    require(dict(paper,tools=[u for u in paper["tools"] if u["tool_id"] != TOOL]) ==
            dict(prior,tools=[u for u in prior["tools"] if u["tool_id"] != TOOL]), "Unrelated P187 field changed")
    scope.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=["P187"],
                 new_observations=0, direct_uses=1, paper_notes={"P187":NOTE}, implementation_scope=DETAIL,
                 required_actions=ACTION, covered_families=[TOOL], qualified_family_credit=1,
                 new_native_family_credit=1,new_upstream_family_credit=0,
                 missing_labels_by_paper_count=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing"))
    after = {p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY], [papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER] = handover(before[HANDOVER], qualification)
    headline = "250 papers · 600 named tools · 409 validated families (159 native, 250 upstream) · 3,072 reviewed observations · 0 pending · 170 missing labels"
    notice = ("ataqv for pseudobulk ATAC-seq quality control",headline,DETAIL+" "+qualification,ACTION,GUIDE,NOTICE,previous.NOTICE)
    methods = {"P187":{"use_summary":use["use_summary"],"primary":{"section":use["evidence_section"]}}}
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,methods)],None,notice))
    update_checksums(before, after)
    return before, after


def evidence(study):
    require(study and len(study) == 40, "Supply the immutable published package and scientific evidence commit")
    hashes = {}
    def document(name):
        content = raw_git(study, DIR + name)
        hashes[name] = hashlib.sha256(content).hexdigest()
        return json.loads(content) if name.endswith(".json") else content

    build = document("BUILD.json")
    jar = build["jar_sha256"]
    require(len(jar) == 64 and build["status"] == "PASS", "Final native and original package is unverified")
    for name, expected in build["source_sha256_lf"].items():
        require(hashlib.sha256(raw_git(study,name).replace(b"\r\n",b"\n")).hexdigest() == expected,
                "Packaged source differs: " + name)
    roles = document("SOURCE-ROLES.json")
    role = roles["papers"]["P187"]
    source = "0c9571f6fd50cb31482c90e407e6f0b95843b028"
    require(roles["frozen_papers"] == 250 and roles["direct_uses"] == 1 and set(roles["papers"]) == {"P187"}
            and role["pmcid"] == "PMC12805840" and role["doi"] == "10.1016/j.ajhg.2025.11.009"
            and role["primary"]["sha256"] == "0074612cc7a74564dbf53627ccae7292e6898d80a8b2e4160be83765d942b3de",
            "P187 attribution changed")
    native = document("NATIVE-COMPARISON.json")
    cases = native["results"]
    require(native["status"]=="PASS" and native["jar_sha256"]==jar and native["upstream_commit"]==source and
            set(cases)=={"pooled","groups","single","plain","discriminating"},"Native BAM qualification is incomplete")
    counts = {k:sum(c["distributions"][k]["ordered_rows"] for c in cases.values())
              for k in ("peaks","mapq_counts","fragment_length_counts")}
    require(counts=={"peaks":128332,"mapq_counts":157,"fragment_length_counts":6006} and
            sum(c["scalar_comparisons"] for c in cases.values())==288 and
            sum(v["checked_values"] for c in cases.values() for v in c["distributions"].values())==403328 and
            all(c["largest_scalar_absolute_error"]<1e-11 for c in cases.values()) and
            [cases["pooled"]["per_group"]["primary"][k] for k in ("total_reads","hqaa","hqaa_in_peaks")]==[1040,400,115] and
            sorted(v["hqaa_in_peaks"] for v in cases["groups"]["per_group"].values())==[23,92],
            "Ordered distributions, fraction or read-group results changed")
    original_refs=document("ORIGINAL-REFERENCES.json")
    require(original_refs["source_revision"]==source and all(str(r["generation"]).isdigit() and r["bytes"]>0 and
            len(r["sha256"])==64 and r["full_generation_readback"] for r in original_refs["objects"]),
            "Original reference generation is unverified")
    for name in ("NATIVE.md","ORIGINAL.md","TSS.md","PAPERS.md","STUDY-SOURCES.json","ORIGINAL-INSTALLER.json"):
        document(name)
    tss = document("TSS-COMPARISON.json")
    tss_cases = {r["case"]:r for r in tss["cases"]}
    require(tss["jar_sha256"]==jar and tss["source_version"]=="1.0.0" and
            set(tss_cases)=={"plus","minus","repeated","mixed_groups","before_origin","origin","early",
                             "zero_flank","no_autosomal_sites","mixed_missing_contig","human_groups","human_pooled"} and
            tss_cases["human_groups"]["groups"]==2 and tss_cases["human_pooled"]["profile_positions"]==2001 and
            max(r["maximum_absolute_difference"] for r in tss_cases.values())<1e-12,
            "TSS strand, normalization or human profile control failed")
    original = document("ORIGINAL-QUALIFICATION.json")
    results = {row["case"]:row["groups"] for row in original["qc"]}
    failures = {x["case"]:x["exit"] for x in original["negative_controls"]}
    require(original["release"]=="1.0.0" and original["source_revision"]==source and
            original["package_sha256"]==jar and set(results)=={"pooled","groups","single","plain"} and
            all(x["all_original_metric_fields_equal"] and x["top_level_metric_fields"]==62
                for groups in results.values() for x in groups) and
            original["mkarv"]["compared_files"]==25 and len(original["mkarv"]["qualified_libraries"])==3 and
            failures=={"short-TSS-window":2,"absent-runtime":3,"missing-index":3,"wrong-report-schema":2,
                       "duplicate-report-name":2,"unsafe-report-name":2} and
            not any(r["partial_science_products"] for r in original["negative_controls"]) and
            original["no_eligible_intervals"]["derived_tss_enrichment"]=="NA",
            "Original package, viewer or user-recovery control failed")
    refs = document("STUDY-REFERENCES.json")
    annotations = document("STUDY-METADATA.json")
    require(refs["status"]=="PASS" and refs["complete_generation_readback"] and
            len(refs["members"])==10 and len(refs["whole_genome_bwa_reference"])==6 and
            refs["sha256"]=="4deac78596f93bf99c6127a461ca13c007670c04f2664be01ea5e3136875f154" and
            len(annotations["public_table_S1_sha256"])==64,
            "Study annotation generations or source supplement changed")
    redacted = document("STUDY-COMPARISON.json")
    checks = redacted["software_checks"]
    require(redacted["status"] == "PASS" and redacted["jar_sha256"] == jar and
            isinstance(checks, dict) and len(checks) == 5 and all(v == "PASS" for v in checks.values()) and
            redacted["historical_pseudobulk_ataqv_values_reproduced"] is False,
            "Approved host-local software verification is incomplete")
    qualification = ("The native and original operations passed the host-local P187 software comparison. "
                     "The authors reported pseudobulk TSS enrichment and read overlap with peaks. "
                     "Their historical pseudobulk QC values could not be reproduced from the public release. "
                     "Separate checks use the software authors’ public human BAM controls.")
    scope = dict(evidence_commit=study, evidence_sha256=hashes, package_sha256=jar, public_commands=PUBLIC,
                 native_commands=NATIVE, upstream_commands=UPSTREAM, source_versions=[source],
                 study_qualification=qualification)
    return scope, qualification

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
