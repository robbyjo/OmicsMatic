"""Publish validated Image Studio band measurements in the fixed paper catalog."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import angsd_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "0d8c99d5de586cd414f08aeffbb33ca3e9651a08"
SCIENCE = "faa428949723563e57f92ca453698f72807b8634"
TOOL = "image-studio"
DIR = "docs/literature/image-studio/"
GUIDE = "literature/image-studio/README.md"
REGISTRY, SCOPE, SOURCE = (DIR + n for n in ("REGISTRY.json", "CATALOG-SCOPE.json", "SOURCE-ROLES.json"))
ORIGINAL_ROLES = "docs/literature/bwa-meth/ADDITIONAL-ROLES.json"
NOTICE = "image-studio-notice"
ENTRY = "src/main/java/org/jlinalg/cli/ImageStudioCli.java"
COMMANDS = ["image-studio acquisition", "image-studio measure", "image-studio normalize"]
STATUS = "native-subset-validated"
IDS = ["P001", "P018", "P020", "P057", "P144", "P174"]
DETAIL = "Native Java measures saved Image Studio Shapes from their acquisition TIFFs, measures specified rectangle or labeled regions in grayscale channels, and normalizes exported Western band signals by a singleton reference band in each lane."
ACTION = "For SKIP3, restore the requested acquisition or input file. For a fitted lane background, supply the signal table exported by Image Studio. For FAIL2, check region coordinates, image dimensions, channel names and pixel encoding. Missing or multiple reference bands leave the lane’s normalization undefined. Use the original acquisition for quantitative detector units."
RESULTS = "All 49 fields from seven saved manufacturer shapes agreed within the vendor’s numerical precision. Thirty-two published Western Bands table rows were checked, including nine undefined marker rows. Independent calculations matched 767 numerical fields across 93 band measurements on five published renderings of three human-cell study panels. These measurements use analyst-selected regions and display intensities."
NOTES = {
    "P001": "The paper reports gel-band measurement and loading-control normalization. A matching raw image, region definitions and loading-control signals are needed to reproduce its values.",
    "P018": "The authors report normalization using background-lane fluorescence, actin within each blot, and a membrane-specific control group. They do not identify the exact background algorithm. The native command can normalize exported signals; the final group comparison depends on the paper’s membrane assignments.",
    "P020": "The paper reports Odyssey CLx scanning and visualization with Image Studio Lite 5.2.5. The native commands read saved images and signals. Acquiring another scan requires the instrument and its software.",
    "P057": "The article reports Image Studio Lite 5.2 for gel-band quantification. The catalog records the software role; its individual measurements have not been reproduced.",
    "P144": "The paper reports immunoblot analysis. An independent check uses manually specified regions on a published figure image. The original detector pixels, analysis regions and background settings are needed to reproduce the authors’ measurements.",
    "P174": "The explicit Image Studio attribution is in the Drosophila methods. The human-cell figure measurements are independent display-image checks from the same paper. The authors’ original calibration, regions and background settings were unavailable."
}


def totals():
    old = prior.totals()
    return dict(old, native=old["native"] + 1, scoped_families=old["scoped_families"] + 1,
                missing_labels=old["missing_labels"] - 1)


def handover(previous):
    pieces = previous.decode().split("\n\n")
    pieces[0] = "# Omics toolbox handover, 2026-12-09"
    for old, new in (("**386 tool families**", "**387 tool families**"), ("138 native Java", "139 native Java"),
                     ("188 missing labels", "187 missing labels"), ("angsd/REGISTRY.json", "image-studio/REGISTRY.json")):
        require(pieces[1].count(old) == 1, "Prior handover count differs: " + old)
        pieces[1] = pieces[1].replace(old, new)
    old_next, = [s for s in pieces if s.startswith("**Next native priority is Image Studio")]
    new_next, = [s for s in pieces if s.startswith("**Next genetics-specific priority is ContamMix")]
    pieces.remove(old_next)
    pieces.remove(new_next)
    eta, = [s for s in pieces if s.startswith("**Estimated time for the remaining 188")]
    pieces[pieces.index(eta)] = eta.replace("188", "187").replace("on December 8", "on December 9")
    intro = [DETAIL + " [Commands](image-studio/README.md)", RESULTS + " [Study roles and comparisons](image-studio/PAPERS.md)",
             ACTION, new_next]
    return "\n\n".join(pieces[:2] + intro + pieces[2:]).encode()


def verify_roles(papers, roles, cache):
    initial = json.loads(raw_git(BASE, ORIGINAL_ROLES))["applications"][TOOL]
    require(roles["status"] == "PASS" and roles["screened"] == len(papers) == 250
            and roles["direct"] == IDS and sorted(roles["papers"]) == sorted(initial) == IDS, "Paper screening differs")
    for paper in papers:
        pid = paper["paper_id"]
        contents = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(sha(contents) == paper["xml_sha256"], "Fixed article XML differs: " + pid)
        if pid in initial:
            src = roles["papers"][pid]
            require(src["doi"] == paper["doi"] and src["pmcid"] == paper["pmcid"] and src["xml_sha256"] == paper["xml_sha256"]
                    and src["primary"]["sha256"] == initial[pid]["primary"]["sha256"], "Paper or method passage differs: " + pid)


def qualify():
    directory = ROOT / DIR
    evidence = {}
    for name in ["BUILD.json","PAPERS.md","README.md","SOURCE-ROLES.json","STUDY-PIXELS.json","STUDY-REFERENCES.json","STUDY-RETENTION.json","STUDY.md","VENDOR-COMPARISON.json","VENDOR-NORMALIZATION.tsv","VENDOR-REFERENCES.json","VENDOR.md"]:
        frozen = raw_git(SCIENCE, DIR + name)
        local = (directory / name).read_bytes()
        require(frozen.replace(b"\r\n", b"\n") == local.replace(b"\r\n", b"\n"), "Frozen Image Studio evidence differs: " + name)
        evidence[name] = sha(frozen)
    def report(name):
        return json.loads(raw_git(SCIENCE, DIR + name))
    build, vendor, study = report("BUILD.json"), report("VENDOR-COMPARISON.json"), report("STUDY-PIXELS.json")
    jar = vendor["jar_sha256"]
    require(vendor["status"] == study["status"] == build["status"] == "PASS" and jar == study["package_sha256"]
            and jar == build["jar_sha256"], "Qualified executable identities differ")
    require(vendor["manufacturer_shapes"] == 7 and vendor["raw_measurement"]["archived_fields"] == 49
            and vendor["saved_acquisition_equal_to_explicit_measure"], "Native saved Shapes comparison differs")
    require(build["total_tests"] == 10 and not build["hosted_actions_used"] and set(build["packaged_entry_points"]) == set(COMMANDS),
            "Packaged commands or tests differ")
    for path, digest in build["source_sha256_lf"].items():
        require(sha(raw_git(SCIENCE, path).replace(b"\r\n", b"\n")) == digest, "Tested source differs: " + path)
    norm = vendor["normalization"]
    require(norm["rows"] == 32 and norm["finite_bands"] == 23 and norm["undefined_marker_bands"] == 9
            and norm["rounded_display_values_compatible"] == 46 and norm["undefined_display_values_matched"] == 18,
            "Saved vendor Western Bands comparison differs")
    require(len(study["cases"]) == 5 and sum(x["bands"] for x in study["cases"].values()) == 93 and
            sum(x["numerical_fields_matched"] for x in study["cases"].values()) == 767, "Published image comparisons differ")
    for name, count in (("VENDOR-REFERENCES.json", 3), ("STUDY-REFERENCES.json", 5)):
        refs = report(name)["objects"]
        require(len(refs) == count and all(o["complete_generation_readback"] and o["generation"] and o["bytes"] > 0
                                          and len(o["sha256"]) == 64 for o in refs), "Incomplete reference readback: " + name)
    archived = report("STUDY-RETENTION.json")
    require(archived["complete_member_readback"] and archived["member_count"] > 0 and len(archived["archive_sha256"]) == 64,
            "Study measurements lack a verified recovery record")
    return dict(evidence_commit=SCIENCE, evidence_sha256=evidence, package_sha256=jar, public_commands=COMMANDS,
                native_commands=COMMANDS, upstream_commands=[]), report("SOURCE-ROLES.json")



def transition(cache):
    before = {p: raw_git(BASE, p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Starting catalog census differs")
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    record, roles = qualify()
    import runpy
    audit = runpy.run_path(str(ROOT / "tools/literature/image_studio/source_roles.py"))["audit"]
    require(audit(cache) == roles, "Full text role review differs from the published source audit")
    verify_roles(papers, roles, cache)
    item, = [t for t in tools if t["id"] == TOOL]
    provider, = [t for t in registry if t["id"] == TOOL]
    require(item["papers"] == IDS and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior Image Studio coverage differs")
    methods = {}
    for pid in IDS:
        paper, = [p for p in papers if p["paper_id"] == pid]
        use, = [t for t in paper["tools"] if t["tool_id"] == TOOL]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        source = roles["papers"][pid]
        require(use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"] == source["primary"]["sha256"],
                "Reviewed passage differs for " + pid)
        for row in (use, review):
            row.update(implementation_scope_note=NOTES[pid], source_role_qualification=dict(
                row["source_role_qualification"], record=SOURCE, initial_record=ORIGINAL_ROLES))
        methods[pid] = {"use_summary": use["use_summary"], "primary": source["primary"]}
    for row in (provider, item):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=DETAIL,
                validation_note=ACTION, public_commands=COMMANDS, native_commands=COMMANDS, upstream_commands=[],
                current_qualification=SCOPE, public_CLI_available=True, project_adapter_available=True,
                canonical_adapter_available=True, global_CLI_dispatch_available=True, current_documentation="docs/" + GUIDE,
                source_role_qualification=SOURCE, paper_role_coverage=NOTES, new_scoped_integration_credit=1,
                new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    frequencies = Counter(len(t["papers"]) for t in tools if t["implementation_status"] == "missing")
    require(frequencies == {1:174, 2:7, 3:3, 4:1, 5:1, 6:1}, "Missing tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY, image_studio_scope=SCOPE, implementation_status_counts=dict(counts))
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
    notice = ("Image Studio band measurement and normalization", census, DETAIL + " " + RESULTS, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
