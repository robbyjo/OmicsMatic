"""Expose two nf-core entry points, then qualify them against real direct/packaged workflow controls."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import pycistopic_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "23965a356f00959b54f8230436cf0483805d90ad"
DIR = "docs/literature/nfcore-epigenomics121-oci/"
P169 = "docs/literature/nfcore-p169/"
REGISTRY, SOURCE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
ENTRY = "src/main/java/org/jlinalg/cli/NfcoreToolsCli.java"
GUIDE = "literature/nfcore-p169/EGA-DATASETS.md"
WORKFLOW = "literature/nfcore-epigenomics121-oci/WORKFLOW.md"
NOTICE = "nfcore-epigenomics121-notice"
PRIOR_ROLES = "docs/literature/nfcore-reviewed-source-audit/ROLES.json"
PIPELINES = {
    "chipseq": ("NfcoreChipseqToolsCli", "0f487ed76dc947793ab48527d8d3025f5f3060a5"),
    "atacseq": ("NfcoreAtacseq121Cli", "1b3a832db5a53c92c2c89a4d6d79455e860461ad"),
}
COMMANDS = ["nfcore-tools " + name.upper() + "-1.2.1" for name in PIPELINES]
PIDS = ["P002", "P027", "P032", "P050", "P169", "P228"]
SCOPE = ("OmicsMatic runs the original nf-core/chipseq and nf-core/atacseq 1.2.1 workflows through "
         "release-specific commands and verifies their returned results.")
PENDING = ("The source and both release-specific commands are available. The two complete original-versus-packaged "
           "peak comparisons must pass before the catalog awards a validated family.")
PASSED = ("Direct and packaged runs matched for broad single-end ChIP and broad paired-end ATAC on the declared "
          "controls. The family credit covers these two releases and layouts.")
ACTION = ("Use the documented matching workflow, Linux runtime, library layout and reference. A P169 peak replay "
          "requires controlled EGA reads, the corresponding author BEDs, and a verified assembly and file mapping. "
          "The other five nf-core study entries retain their own requirements.")


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def totals(qualified=True):
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"] + int(qualified),
                upstream=old["upstream"] + int(qualified), missing_labels=old["missing_labels"] - int(qualified))


def read(path):
    return json.loads((ROOT / path).read_bytes())


def audit(cache, papers, inventory, ledger):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    census = read("docs/literature/nfcore-reviewed-source-audit/CENSUS.json")
    item, = [t for t in inventory if t["id"] == "nfcore"]
    require(item["papers"] == PIDS and sorted(item["paper_role_qualification"]) == PIDS,
            "The six previously reviewed nf-core roles changed")
    existing = {r["paper_id"]: r for r in read(PRIOR_ROLES)["roles"]}
    require(item["paper_role_qualification"] == existing, "Previous paper-specific source review differs")
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(prior.digest(raw) == paper["xml_sha256"] == census["sources"][pid]["sha256"],
                "Frozen primary article changed: " + pid)
        if pid not in PIDS:
            continue
        observation, = [x for x in paper["tools"] if x["tool_id"] == "nfcore"]
        review, = [x for x in ledger["reviews"] if x["tool_id"] == "nfcore" and x["pmcid"] == paper["pmcid"]]
        body = {p["paragraph_index"]: p for p in paragraphs(ET.fromstring(raw))}
        anchor = body[observation["evidence_paragraph_index"]]
        require(prior.digest(anchor["text"].encode()) == observation["evidence_paragraph_sha256"]
                == review["evidence_paragraph_sha256"], "Frozen observation changed: " + pid)
    router = (ROOT / ENTRY).read_text(encoding="utf-8")
    for name, (class_name, _) in PIPELINES.items():
        require(f'case "{name.upper()}-1.2.1" -> {class_name}.run(' in router
                and (ROOT / ENTRY).with_name(class_name + ".java").is_file(), "Missing dispatch: " + name)
    return {
        "source_review": PRIOR_ROLES, "verified_frozen_articles": len(papers),
        "inherited_study_roles": PIDS, "review_ledger_rows_added_or_removed": 0,
        "dispatch": ENTRY, "public_commands": COMMANDS,
        "implementation_sources": {n: str(Path(ENTRY).with_name(c + ".java").as_posix()) for n, (c, _) in PIPELINES.items()},
        "study": {"paper_id": "P169", "reference_source": P169 + "EGA-DATASETS.json",
                  "public_annotations": P169 + "PUBLISHED-ANNOTATIONS.json",
                  "genome_wide_historical_study_replayed": False, "historical_study_action": ACTION},
    }


def checked_tasks(side):
    tasks = side["tasks"]
    require(tasks and side["all_tasks_exited_zero_and_completed"] is True
            and not side["unsuccessful_tasks"] and side["tasks_completed"] == len(tasks)
            and side["tasks_failed"] == side["exit_code"] == 0, "Incomplete task trace")
    require(all(x["name"].strip() and x["status"] == "COMPLETED" and str(x["exit"]) == "0" for x in tasks),
            "A named original workflow task did not complete successfully")
    return Counter(row["name"] for row in tasks)


def check_design_task_names(direct, packaged, pipeline):
    original_name = f"CHECK_DESIGN ({pipeline}.csv)"
    staged_name = "CHECK_DESIGN (design.csv)"
    counts = []
    logical_tags = []
    for run, expected in ((direct, original_name), (packaged, staged_name)):
        names = checked_tasks(run)
        require(names.pop(expected, 0) == 1 and not any(name.startswith("CHECK_DESIGN") for name in names),
                "Expected exactly one release-specific CHECK_DESIGN task: " + pipeline)
        for task in run["tasks"]:
            if task["name"] == expected:
                logical_tags.append(task["logical_name"])
            else:
                require(task["logical_name"] == task["name"], "Unrelated task display name was normalized")
        counts.append(names)
    require(counts[0] == counts[1] and logical_tags == ["CHECK_DESIGN", "CHECK_DESIGN"],
            "Other task names, task multiplicities or the mapped CHECK_DESIGN task differ")
    return {"direct_task": original_name, "packaged_task": staged_name, "logical_task": logical_tags[0],
            "other_verbatim_task_labels": sum(counts[0].values())}


def checked_counts(control):
    files = control["files"]["feature_counts"]
    compare = control["comparison"]
    require(compare["all_feature_counts_rows_equal"] is True and compare["feature_counts_files"] == len(files) > 0
            and len({f["path"] for f in files}) == len(files), "Missing or duplicated featureCounts outputs")
    for row in files:
        require(row["path"] and row["direct_rows"] == row["packaged_rows"] > 0 and row["all_rows_equal"] is True
                and row["direct_only_rows"] == row["packaged_only_rows"] == 0
                and all(re.fullmatch(r"[0-9a-f]{64}", row[k]) for k in ("direct_sha256", "packaged_sha256")),
                "Missing, empty or different complete featureCounts table")
    require(sum(f["direct_rows"] for f in files) == compare["feature_counts_rows"],
            "featureCounts row total differs from its individual files")


def checked_attempts(packaged):
    runs, engines = packaged["attempts"], packaged["engine_attempts"]
    require(runs and len(engines) == len(runs) and runs[-1]["exit_code"] == 0
            and packaged["producer_verify_exit_code"] == 0 and packaged["all_engine_attempts_admitted"] is True,
            "Final packaged command and producer-side portable verification must succeed")
    required = checked_tasks(packaged)
    completed = Counter()
    history = []
    for i, (run, engine) in enumerate(zip(runs, engines), 1):
        require(run["attempt"] == engine["attempt"] == i and run["mode"] == ("fresh" if i == 1 else "resume"),
                "Missing or reordered workflow attempt")
        if run["exit_code"] != 0:
            require(i < len(runs) and re.fullmatch(r"[0-9a-f]{64}", run["failure_record_sha256"]),
                    "Missing original failed attempt evidence")
        tasks = engine["tasks"]
        require(engine["matched_complete_task_set"] is True and engine["all_cached_tasks_match_previously_completed"] is True
                and not engine["unmatched_cached_tasks"] and not engine["invalid_tasks"]
                and Counter(t["name"] for t in tasks) == required, "Engine attempt lost or added named tasks")
        cached, fresh = Counter(), Counter()
        for t in tasks:
            require(str(t["exit"]) == "0" and t["status"] in {"COMPLETED", "CACHED"}
                    and re.fullmatch(r"[0-9a-f]{2}/[0-9a-f]{6,64}", t["hash"]), "Invalid engine trace task")
            destination = fresh if t["status"] == "COMPLETED" else cached
            destination[t["name"], t["hash"]] += 1
        require(not (cached - completed), "A resumed cached task lacks a prior matching name, hash, and successful exit")
        observed = Counter(t["status"] for t in tasks)
        require(observed == Counter(engine["status_counts"]), "Engine task status counts differ")
        completed |= fresh
        history.append({"attempt": i, "mode": run["mode"], "outer_exit_code": run["exit_code"],
                        "task_status_counts": dict(observed)})
    return history


def qualify():
    build = read(DIR + "BUILD.json")
    jar = build["jar_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", jar) and build["jar_bytes"] > 0, "Invalid packaged JAR identity")
    require(all(x["tests"] > 0 and x["failures"] == x["errors"] == x["skipped"] == 0
                for x in build["junit"].values()) and len(build["junit"]) >= 3, "Build test gate failed")
    for source, h in build["sha256_source"].items():
        require(prior.digest((ROOT / source).read_bytes()) == h, "Build source drift: " + source)
    canaries = {"samtools 1.10", "bedtools v2.29.2", "macs2 2.2.7.1", "PSOCK 2/2"}
    receipts = [DIR + "BUILD.json", DIR + "ORIGINAL-COMPARISON.json", P169 + "PREPARER-CONTROLS.json"]
    for name, (cls, commit) in PIPELINES.items():
        runtime_name = "src/main/resources/org/jlinalg/omics/nfcore-epigenomics121-oci/" + name + "-runtime.json"
        runtime = read(runtime_name)
        resource = runtime_name.removeprefix("src/main/resources/")
        require(prior.digest((ROOT / runtime_name).read_bytes()) == build["sha256_packaged_resources"][resource]
                and runtime["pipeline"] == "nf-core/" + name and runtime["version"] == "1.2.1"
                and runtime["source_commit"] == commit and len(runtime["layers"]) > 0
                and runtime["inventory"]["entries"] > 0 and canaries <= set(runtime["scientific_canary"]),
                "Runtime identity or scientific checks differ: " + name)
        require("org/jlinalg/cli/" + cls + ".class" in build["sha256_packaged_class"], "Missing packaged " + cls)
        prep = read(P169 + "PREPARER-CONTROLS.json")[name]
        require(all(prep[k] is True for k in ("original_workflow_verified", "complete_input_files_verified",
                    "task_shell_and_profiles_matched")) and prep["workflow_execution"] is False,
                "Missing typed preparation coverage: " + name)
        receipts.append(runtime_name)
    original = read(DIR + "ORIGINAL-COMPARISON.json")
    require(original["passed"] is True and not original["errors"], "Overall original-workflow comparison failed")
    require(original["jar"]["bytes"] == build["jar_bytes"] and original["jar"]["sha256"] == jar,
            "Direct/packaged JAR identity differs")
    required = {"chipseq": "single", "atacseq": "paired"}
    admitted = {}
    for c in original["controls"]:
        name = c["pipeline"].removeprefix("nf-core/")
        if name not in required or c["peak_mode"] != "broad":
            continue
        require(name not in admitted and c["version"] == "1.2.1" and c["layout"] == required[name],
                "Ambiguous broad workflow control: " + name)
        direct, package, compare = c["direct"], c["packaged"], c["comparison"]
        design_task = check_design_task_names(direct, package, name)
        mapping = c["design_mapping"]
        sheet_counts = {"chipseq": (6, 6), "atacseq": (4, 8)}
        require((mapping["rows"], mapping["fastq_files"]) == sheet_counts[name]
                and mapping["direct_tag"] == design_task["direct_task"] and mapping["packaged_tag"] == design_task["packaged_task"]
                and mapping["logical_name"] == "CHECK_DESIGN" and mapping["all_fields_and_fastq_bytes_equal"] is True
                and all(re.fullmatch(r"[0-9a-f]{64}", mapping[k]) for k in ("direct_sheet_sha256", "packaged_sheet_sha256")),
                "The staged task tag must refer to identical experimental metadata and FASTQ contents: " + name)
        require(compare["raw_task_names_statuses_exits_equal"] is False
                and compare["all_task_names_statuses_exits_equal"] is True, "Unexpected trace name comparison: " + name)
        require(package["verify_exit_code"] == 0, "Portable result verification failed: " + name)
        checked_counts(c)
        history = checked_attempts(package)
        jars = c["packaged_jars"]
        for role in ("producer", "verifier"):
            require(re.fullmatch(r"[0-9a-f]{64}", jars[role]["sha256"]) and jars[role]["bytes"] > 0,
                    "Missing runtime JAR identity: " + role)
        require(jars["verifier"]["sha256"] == jar and jars["verifier"]["bytes"] == build["jar_bytes"],
                "Portable result was not verified with the current JAR: " + name)
        require(all(compare[k] > 0 for k in ("peak_files", "peak_rows", "consensus_files", "consensus_rows"))
                and compare["all_peak_rows_equal"] is True and compare["all_consensus_rows_equal"] is True,
                "Missing or different returned peak/consensus rows: " + name)
        admitted[name] = {"version": c["version"], "layout": c["layout"], "peak_mode": c["peak_mode"],
                          "tasks_completed": direct["tasks_completed"], "design_task": design_task,
                          "comparison": compare, "packaged_jars": jars, "packaged_attempts": history}
    require(set(admitted) == set(required), "Both distinct scoped original workflow controls are required")
    return {"qualified_jar_sha256": jar, "controls": admitted,
            "qualification_receipt_sha256": {r: prior.digest((ROOT / r).read_bytes()) for r in receipts}}


def handover(before, counts, qualified):
    heading, intro, rest = before.decode().split("\n\n", 2)
    for phrase, field in (("**{} tool families**", "scoped_families"), ("{} upstream integrations", "upstream"),
                          ("{} missing labels", "missing_labels")):
        old = phrase.format(prior.totals()[field])
        require(intro.count(old) == 1, "Missing baseline handover count: " + old)
        intro = intro.replace(old, phrase.format(counts[field]))
    old = prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(old) == 1, "Unexpected baseline registry in handover")
    intro = intro.replace(old, REGISTRY.removeprefix("docs/literature/"))
    if qualified:
        intro += " · [Named-tool implementation inventory](omics-2023-2026/tool-inventory.json)"
    reference = WORKFLOW.removeprefix("literature/") if qualified else "nfcore-epigenomics121-oci/CATALOG-SCOPE.json"
    note = SCOPE + " " + (PASSED if qualified else PENDING) + " [Commands and scope](" + reference + ")"
    require("supplementary-tool-roles/QUEUE.json" in rest, "Supplementary role queue missing from the handover")
    if qualified:
        previous = "The three roles await implementation qualification and catalog integration."
        require(rest.count(previous) == 1, "Missing prior Intervene queue note")
        rest = rest.replace(previous, "Prioritize these three uses next by implementing Intervene's Venn and UpSet "
                            "operations and comparing them with the open upstream CLI on published peak sets, "
                            "starting with P046's released open-chromatin peaks.")
    return "\n\n".join((heading, intro, note, rest)).encode()


def transition(cache, qualified):
    before = {p: baseline(p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    fields = [*META[:3], META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[p]) for p in [*fields, prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census differs")
    scope = audit(cache, papers, inventory, ledger)
    if qualified:
        scope.update(qualify())
        scope["earlier_independent_controls"] = {
            "nf-core/hic 2.1.0": "docs/literature/nfcore-hic210-conda/QUALIFICATION.json",
            "nf-core/rnasplice 1.0.4": "docs/literature/nfcore-rnasplice104-validation/QUALIFICATION.json",
        }
        require(all((ROOT / p).is_file() for p in [*scope["earlier_independent_controls"].values(), "docs/" + WORKFLOW]),
                "Documented workflows or previous qualification receipts missing")
    counts = totals(qualified)
    scope.update(qualified_family_credit=int(qualified), current_status="qualified" if qualified else "source-visible",
                 counts=counts)
    status = "upstream-adapter-validated" if qualified else "missing"
    detail = SCOPE + " " + (PASSED if qualified else PENDING)
    item, = [x for x in inventory if x["id"] == "nfcore"]
    definition, = [x for x in registry if x["id"] == "nfcore"]
    require(item["implementation_status"] == definition["current_coverage"] == "missing", "Predecessor label differs")
    definition.update(current_coverage=status, existing_source=ENTRY, coverage_note=detail)
    item.update(definition, implementation_status=status, implementation_source=ENTRY, implementation_scope=detail,
                implementation_sources=scope["implementation_sources"], validation_note=ACTION,
                current_documentation=("docs/" + WORKFLOW if qualified else SOURCE),
                current_qualification=DIR + "ORIGINAL-COMPARISON.json" if qualified else None,
                public_CLI_available=True, global_CLI_dispatch_available=True, public_commands=COMMANDS,
                new_scoped_integration_credit=int(qualified), new_native_family_credit=0,
                new_upstream_family_credit=int(qualified))
    if qualified:
        from catalog_current_coverage import reconcile_named_coverage
        scope["named_coverage_reconciliation"] = reconcile_named_coverage(inventory, registry)
    statuses = Counter(x["implementation_status"] for x in inventory)
    summary.update(current_effective_registry=REGISTRY, nfcore_epigenomics_scope=SOURCE,
                   implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=counts["scoped_families"], upstream=counts["upstream"],
            including_existing_adapters=counts["scoped_families"] + statuses["existing-adapter"])
    require(validate(papers, inventory, summary, ledger, registry) == counts, "Unexpected resulting catalog counts")
    after = {META[1]: encode(inventory), META[2]: encode(summary), REGISTRY: encode(registry), SOURCE: encode(scope)}
    summary_text = (f"250 papers · 571 named tools · {counts['scoped_families']} validated families "
                    f"(71 native, {counts['upstream']} upstream) · 2,964 of 2,964 uses reviewed · "
                    f"{counts['missing_labels']} missing labels")
    notice = ("nf-core 1.2.1 ChIP-seq and ATAC-seq", summary_text, detail, ACTION,
              WORKFLOW if qualified else GUIDE, NOTICE, prior.NOTICE)
    groups = [(item, item["paper_role_qualification"])]
    after.update(publish_review_views(before, META, papers, inventory, summary, groups, None, notice))
    after[HANDOVER] = handover(before[HANDOVER], counts, qualified)
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--stage", choices=["source", "qualified"], required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    final = args.stage == "qualified"
    if final and not (ROOT / DIR / "ORIGINAL-COMPARISON.json").is_file():
        parser.exit(3, "SKIPPED: Complete direct and packaged ChIP and ATAC comparisons are pending. "
                    "Retain the source-only status, complete both controls, and rerun --stage qualified.\n")
    previous, current = transition(args.xml_cache, final)
    if final:
        _, partial = transition(args.xml_cache, False)
        for path, value in partial.items():
            if (ROOT / path).is_file() and (ROOT / path).read_bytes() == value:
                previous[path] = value
    update_outputs(ROOT, DATA, SUMS, previous, current, args.apply)
    print(json.dumps(totals(final), sort_keys=True))
