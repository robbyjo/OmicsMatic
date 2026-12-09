"""Qualify the GERMLINE2 v1.0 identity-by-descent caller in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import matchit_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
frozen = prior.frozen
BASE = "fe00a938d54944c01548592d90642988841ca5f0"
PACKAGE = "88d62b819a7fb84262047fcfb30320401e0ae39c"
STUDY = "ed42df94cac9e637bdf939c51ee340d8a2f0c2be"
TOOL = "germline2"
DIR = "docs/literature/" + TOOL + "/"
SCRIPTS = "tools/literature/" + TOOL + "/"
GUIDE = "literature/" + TOOL + "/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
NOTICE = "germline2-notice"
ENTRY = "src/main/java/org/jlinalg/cli/Germline2Cli.java"
NATIVE = [TOOL + " call"]
UPSTREAM = [TOOL + " original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
IDS = ["P078"]
METHOD_DIGEST = "65edb6690f68e550390918924928311a3d973fbbfe4ae04f9394a6ace79dbb75"
TAG = "502d2bde29a0f747ecee86d667cfa24c423043a1"
DETAIL = ("Native Java calls identity-by-descent segments from phased human genotypes with the GERMLINE2 v1.0 "
          "64-marker word algorithm in diploid and haplotype modes. The original adapter runs the tagged C++ caller "
          "and decodes its optional binary output with the original parser.")
ACTION = ("Supply sorted, single-chromosome Oxford HAPS, its sample file and a matching genetic map. Review the "
          "warning for incomplete terminal words and unsigned end-of-chromosome gap counts before summarizing segments. "
          "For SKIP3, restore the indicated inputs or configure the named executable. For FAIL2, correct the reported "
          "input format, map order or threshold and retry in a fresh output directory.")
RESULTS = ("The published example produced 72,699 calls. All seven output fields matched the C++ release across "
           "297,940 calls in six parameter settings. On the P078 authors' released Hazleton examples, Java, the original "
           "adapter and the direct executable agreed in 20 settings. At 4 cM with one allowed gap they found 20 and "
           "54 calls on chromosome 3, and 24 and 9 on chromosome 20, using the target panel and high-INFO panel, "
           "respectively. Counts include within-person calls. The authors reported zero inter-individual GERMLINE2 "
           "calls in their separate Afanasievo comparison. Its per-run settings and phased inputs were unavailable "
           "for an exact replay.")
NOTES = {"P078": "Supplementary Note 10 benchmarks GERMLINE2 v1.0 in four downsampled Afanasievo individuals "
         "with 134 reference IBD segments. The separate classic GERMLINE comparator used version 1.5.3."}


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    pieces = previous.decode().split("\n\n")
    for old, new in (("**391 tool families**", "**392 tool families**"), ("143 native Java", "144 native Java"),
                     ("183 missing labels", "182 missing labels"), ("matchit/REGISTRY.json", TOOL + "/REGISTRY.json")):
        require(pieces[1].count(old) == 1, "Previous handover census differs")
        pieces[1] = pieces[1].replace(old, new)
    queue, = [p for p in pieces if p.startswith("**Next human genetics priority is GERMLINE2 (P078).**")]
    pieces.remove(queue)
    eta, = [p for p in pieces if p.startswith("**Estimated time for the remaining 183")]
    pieces[pieces.index(eta)] = eta.replace("183", "182").replace("171 occur in one paper", "170 occur in one paper")
    next_tool = ("**Next human genetics priority is classic GERMLINE (P078).** The study also tested version 1.5.3. "
                 "Review its mismatch and extension settings against its own source and benchmark evidence. "
                 "[P078](https://doi.org/10.1038/s41588-023-01582-w)")
    intro = [DETAIL + " [Commands](" + TOOL + "/README.md)", RESULTS + " [Study evidence](" + TOOL + "/PAPERS.md)", ACTION, next_tool]
    return "\n\n".join(pieces[:2] + intro + pieces[2:]).encode()


def qualify_package():
    evidence = {}
    def report(name):
        data = frozen(PACKAGE, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data
    build = report("BUILD.json")
    report("NATIVE.md")
    require(build["status"] == "PASS" and not build["hosted_actions_used"] and build["total_tests"] == 13
            and build["focused_tests"] == {"org.jlinalg.cli.Germline2NativeTest": 9,
                                          "org.jlinalg.cli.Germline2OriginalTest": 4}
            and build["jar_sha256"] == "bd826531dedc27a6e16c6cae33f63169e33f1434062ae9a113bf3c05028c1d6f"
            and build["public_commands"] == COMMANDS, "Packaged commands, digest or regression results differ")
    for path, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE, path).replace(b"\r\n", b"\n")) == digest, "Tested source differs: " + path)
    return dict(evidence_commit=PACKAGE, evidence_sha256=evidence, package_sha256=build["jar_sha256"],
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM)


def qualify_study(jar):
    evidence = {}

    def report(name):
        data = frozen(STUDY, DIR + name)
        evidence[name] = sha(data)
        return json.loads(data) if name.endswith(".json") else data

    for name in ("PAPERS.md", "ORIGINAL.md", "CEU.md", "README.md"):
        report(name)
    roles = report("SOURCE-ROLES.json")
    require(roles["status"] == "PASS" and roles["screened"] == 250
            and roles["broad_full_text_hits"] == roles["direct"] == IDS, "Full-corpus source screen differs")
    original_refs = report("ORIGINAL-REFERENCES.json")
    require(original_refs["commit"] == TAG and original_refs["release"] == "v1.0" and original_refs["objects"]
            and all(row["full_generation_readback"] and int(row["generation"]) > 0 and row["bytes"] > 0
                    and len(row["sha256"]) == 64 for row in original_refs["objects"].values()),
            "Tagged original reference readback differs")
    original = report("ORIGINAL-COMPARISON.json")
    require(original["status"] == "PASS" and original["jar_sha256"] == jar and original["release"] == "v1.0"
            and original["published_diploid_bytes_equal"] and original["all_native_profiles_match"]
            and original["reference_sha256"] == {k: v["sha256"] for k, v in original_refs["objects"].items()},
            "Original program, fixture or native comparison differs")
    counts = {"diploid": 72699, "haploid": 65638, "strict": 18285, "frequency": 87262,
              "dynamic": 54056, "none": 0, "binary": 72699, "hapbinary": 65638}
    require(set(original["profiles"]) == set(counts), "Original comparison profiles differ")
    for name, result in original["profiles"].items():
        require(result["rows"] == result["named_rows_verified"] == counts[name], "Release call count differs for " + name)
        if name in {"binary", "hapbinary"}:
            require(set(result["equal_direct_bytes"]) == {"segments.match", "segments.bmatch", "segments.bsid", "segments.bmid"}
                    and result["text_coordinates_and_pairs_equal"] == counts[name]
                    and result["max_binary_text_cm_difference"] < 0.006, "Original binary parser comparison differs")
        else:
            diff = result["native"]
            require(diff["rows"] == counts[name] and diff["missing"] == diff["extra"] == 0
                    and diff["cm_outside_six_significant_digit_tolerance"] == diff["maximum_absolute_cm_difference"] == 0,
                    "Native caller differs from original for " + name)
    truth = original["truth_overlap"]
    require(truth["raw_truth_rows"] == 97235 and set(truth["thresholds"]) == {"TP", "FP"}
            and all(set(metrics) == {str(i) for i in range(1, 11)} and
                    all(abs(v["mean"] - v["published_script_mean"]) < 1e-6 for v in metrics.values())
                    for metrics in truth["thresholds"].values()), "Tagged simulation truth overlap differs")
    ceu = report("CEU-COMPARISON.json")
    require(ceu["status"] == "PASS" and ceu["jar_sha256"] == jar and ceu["upstream_g2_sha256"] == original["g2_sha256"]
            and ceu["inputs"]["markers"] == 20115 and ceu["inputs"]["profiles"]["observed"]["individuals"] == 99
            and len(ceu["profiles"]) == 16, "Human chromosome 22 dataset or runtime differs")
    for engine in ("native", "original"):
        require(sum(row[engine]["segments"] for row in ceu["profiles"].values()) == 9498,
                "CEU complete call count differs for " + engine)
        for mode, expected in {"diploid-0": 1573, "diploid-1": 3936, "haploid-0": 1577, "haploid-1": 2329}.items():
            require(ceu["profiles"]["observed-" + mode][engine]["segments"] == expected, "Observed CEU profile differs")
            for scenario in ("copied", "switch64", "switch32"):
                coverage = ceu["profiles"][scenario + "-" + mode][engine]["known_tract_coverage"]["8"]
                recovered = scenario == "copied" or (scenario == "switch64" and mode != "haploid-0")
                require(abs(coverage["fraction_of_known_tract"] - int(recovered)) < 1e-10,
                        "Phase-switch recovery differs for " + scenario + " " + mode)
    inputs = report("STUDY-INPUTS.json")
    require(len(set(inputs["samples"])) == 6 and {k: v["markers"] for k, v in inputs["profiles"].items()} ==
            {"chr3-target": 76636, "chr20-target": 28714, "chr3-high-info": 102890, "chr20-high-info": 4737},
            "Released Hazleton example sensitivity inputs differ")
    study = report("STUDY-COMPARISON.json")
    require(study["status"] == "PASS" and study["jar_sha256"] == jar and study["g2_sha256"] == original["g2_sha256"]
            and study["input_manifest_sha256"] == evidence["STUDY-INPUTS.json"] and study["executions"] == 60,
            "Ancient examples or packaged callers differ")
    settings = ["default", "four-cM", "four-cM-no-gap", "four-cM-two-gaps", "four-cM-haploid"]
    expected = {"chr3-target": [210, 20, 0, 41, 0], "chr3-high-info": [324, 54, 8, 57, 3],
                "chr20-target": [108, 24, 0, 32, 0], "chr20-high-info": [23, 9, 2, 12, 2]}
    runs = {(row["profile"], row["setting"]): row for row in study["runs"]}
    require(len(runs) == len(study["runs"]) == 20, "Ancient study profile count differs")
    for profile, counts in expected.items():
        for setting, count in zip(settings, counts):
            row = runs[profile, setting]
            require(row["counts"] == dict.fromkeys(("call", "original", "direct"), count)
                    and row["all_seven_fields_equal_as_multisets"] == dict.fromkeys(("call", "original", "direct"), True)
                    and not row["discrepancies"] and row["within_person_calls"] + row["between_person_calls"] == count,
                    "Ancient study output fields, multiplicity or counts differ for " + profile + " " + setting)
    published = study["zenodo_published_release"]
    require(published["all_rows"] == 952655 and published["hazleton_pair_rows_all_chromosomes"] == 65
            and published["afanasievo_pair_rows_all_chromosomes"] == 5 and len(study["extended_data_figure_2_sheets"]) == 8,
            "Published ancIBD comparison inventory differs")
    refs = report("STUDY-REFERENCES.json")
    require(refs["paper"] == "P078" and len(refs["objects"]) == 10
            and len({row["local_name"] for row in refs["objects"]}) == 10
            and all(row["full_generation_readback_verified"] and int(row["generation"]) > 0 and row["bytes"] > 0
                    and len(row["sha256"]) == 64 for row in refs["objects"]), "Study reference readback differs")
    return dict(evidence_commit=STUDY, evidence_sha256=evidence, package_sha256=jar), roles


def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record = qualify_package()
    record["study_evidence"], roles = qualify_study(record["package_sha256"])
    audit = runpy.run_path(str(ROOT / "tools/literature/germline2/source_roles.py"))["audit"]
    require(audit(cache) == roles, "Full text role review differs from the published source audit")
    role = roles["papers"]["P078"]
    require(role["primary"]["sha256"] == METHOD_DIGEST and role["reported_version"] == "1.0"
            and role["classic_comparator"]["label"] == "germline-ibd" and role["classic_comparator"]["version"] == "1.5.3"
            and role["truth_segments"] == 134 and role["per_run_germline2_arguments"] is None
            and role["per_replicate_germline2_calls"] is None, "Paper attribution differs")
    item, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(item["papers"] == IDS and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior GERMLINE2 coverage differs")
    classic, = [t for t in tools if t["id"] == "germline-ibd"]
    require(classic["implementation_status"] == "missing" and "P078" in classic["papers"],
            "Classic GERMLINE attribution or coverage differs")
    methods = {}
    for pid in IDS:
        paper, = [p for p in papers if p["paper_id"] == pid]
        use, = [t for t in paper["tools"] if t["tool_id"] == TOOL]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        source = roles["papers"][pid]
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == source["primary"]["sha256"],
                "Reviewed passage differs for " + pid)
        for row in (use, review):
            previous = row.get("source_role_qualification", {})
            require(previous.get("record") == "docs/literature/ancibd/SOURCE-ROLES.json", "Prior source attribution differs")
            row.update(implementation_scope_note=NOTES[pid], source_role_qualification=dict(
                previous, record=SOURCE, previous_record=previous["record"], reported_version=source["reported_version"],
                source_release=source["reported_version"], source_commit=TAG, classic_comparator=source["classic_comparator"]))
        methods[pid] = {"use_summary": use["use_summary"], "primary": source["primary"]}
    for row in (provider, item):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    item["previous_source_role_qualification"] = item["source_role_qualification"]
    item.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM,
                current_qualification=SCOPE, public_CLI_available=True, project_adapter_available=True,
                canonical_adapter_available=True, global_CLI_dispatch_available=True, current_documentation="docs/" + GUIDE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, new_scoped_integration_credit=1,
                new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    frequencies = Counter(len(t["papers"]) for t in tools if t["implementation_status"] == "missing")
    require(frequencies == {1:170, 2:6, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, germline2_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"], upstream=n["upstream"], scoped=n["scoped_families"],
                                               including_existing_adapters=n["scoped_families"] + counts["existing-adapter"])
    checked = reconcile_named_coverage(tools, registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers, tools, summary, ledger, registry) == n,
            "Updated census differs")
    for rows, key, path in [(tools, "id", META[1]), (registry, "id", prior.REGISTRY), (ledger["reviews"], "tool_id", META[7])]:
        old = json.loads(before[path])
        rows_before = old["reviews"] if path == META[7] else old
        require([r for r in rows if r[key] != TOOL] == [r for r in rows_before if r[key] != TOOL], "Unrelated catalog row changed")
    def unrelated(rows):
        return [dict(p, tools=[t for t in p["tools"] if t["tool_id"] != TOOL]) for p in rows]
    require(unrelated(papers) == unrelated(json.loads(before[META[0]])), "Unrelated paper evidence changed")
    record.update(counts=n, previous_catalog=BASE, status=STATUS, previous_status="missing", applied_papers=IDS,
                  new_observations=0, missing_labels_by_paper_count=frequencies, implementation_scope=DETAIL,
                  required_actions=ACTION, paper_notes=NOTES, covered_families=[TOOL], qualified_family_credit=1,
                  new_native_family_credit=1, new_upstream_family_credit=0)
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, tools, summary, ledger, record, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    census = (f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
              f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice = ("GERMLINE2 identity-by-descent segment calls", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, [(item, methods)], None, notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), sort_keys=True))
