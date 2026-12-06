"""Publish the qualified plotsr family against the fixed 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import kin_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs
from plotsr.study_sources import audit


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "d93178b2bf2279d5e445d53826af3dc3044284cc"
ORIGINAL = "ce7641710f2f76ee6c09e1502a796a17b583f06f"
SOURCE_COMMIT = "7811d80db391c4ba9b31ec53bdbe322bf6b0534f"
PRODUCER = "09ae09e82055fc93c2708f6d716756e7150a014952bc41f0b3a8f00e05059b44"
DIR = "docs/literature/plotsr/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
GUIDE, ENTRY, NOTICE = "literature/plotsr/WORKFLOW.md", "src/main/java/org/jlinalg/cli/PlotsrCli.java", "plotsr-synteny-notice"
TOOL = "plotsr"
COMMANDS = ["plotsr inspect", "plotsr draw", "plotsr render"]
EVIDENCE = ["BUILD.json", "SOURCE-ROLES.json", "RUNTIME.json", "REFERENCES.json", "ORIGINAL-FIGURES.json",
            "ORIGINAL-BLOCKS.json", "ORIGINAL-WINDOWS.json", "ORIGINAL-WINDOWS-PACKAGED.json", "ORIGINAL-DIAGNOSTICS.json", "STUDY-COMPARISON.json", "STUDY-REFERENCES.json"]
DETAIL = ("Native Java reads ordered SyRI or BEDPE comparisons, reports chromosome homology and selected structural "
          "blocks, and draws a chromosome-and-ribbon SVG. The render command runs original plotsr 1.0.0 for figures "
          "with the upstream marker, track, styling and region options.")
ACTION = ("Supply the structural calls and matched genome sizes or FASTAs in adjacent-genome order. Inspect WARNINGS.md "
          "and the input names for SKIP3. Install the pinned Python environment to use render. For FAIL2, check chromosome "
          "identifiers, coordinate bounds, assembly order and upstream logs. Retry in a fresh output directory. "
          "The original R5 recipe on Windows produced a 2,125 × 2,609 regional PNG. The shipped example is 2,595 × 1,726, "
          "so its exact figure settings remain unresolved.")
PAPER_NOTES = {
    "P066": "P066 does not report its plotsr version. The V25 comparison regenerated 18 selected blocks. The published panel showed 12, with one uniquely matching block at the stated figure-reading tolerance. The workbook supplies independently checkable event totals across 45 strata. The historical multi-genome figure remains unresolved.",
    "P109": "For one grape haplotype pair, plotsr 1.0.0 and OmicsMatic agreed on all selected blocks from chromosomes 1 and 19. Chromosome 1 had four regenerated blocks and three printed blocks. Eleven of 12 matched endpoints fell within the figure-reading tolerance. The historical 28-assembly figure remains unresolved."
}
PRIORITY = ("**Prioritize GISTIC copy-number results next.** P042 used GISTIC 2.0.23 for recurrent breast-tumor "
            "amplifications and deletions. P089 used GISTIC 2.0 to identify focal copy-number changes in transformed "
            "lymphoma. Start by checking the peak coordinates, amplification/deletion classes, q-values and genes in an "
            "independent Broad breast cancer analysis of 1,080 tumors, which reports 28 significant focal amplifications and 42 focal deletions. Then compare the available study loci and figures. The repository "
            "has a root MIT license, and the MATLAB entrypoint directs users to a separate LICENSE.txt. The standalone "
            "agreement requires registration for single-user internal research and includes indemnification. Resolve "
            "the applicable terms before running that distribution or porting its source. Keep the public table comparator "
            "and full GISTIC significance calculation separately identified. MaxQuant remains skipped pending a licensed archive. "
            "[P042](https://doi.org/10.1038/s41586-025-09812-3) · [P089](https://doi.org/10.1038/s41588-023-01561-1) · "
            "[Broad breast cancer analysis](https://gdac.broadinstitute.org/runs/analyses__2016_01_28/reports/cancer/BRCA/CopyNumber_Gistic2/nozzle.html) · "
            "[File definitions](https://broadinstitute.github.io/gistic2/) · "
            "[Release license](https://github.com/broadinstitute/gistic2/blob/1c7026d74327ea0a450ebf4a3cb5d119976be2cb/LICENSE) · "
            "[MATLAB entrypoint](https://github.com/broadinstitute/gistic2/blob/1c7026d74327ea0a450ebf4a3cb5d119976be2cb/source/gp_gistic2_from_seg.m) · "
            "[Standalone agreement](https://github.com/broadinstitute/gistic2/blob/1c7026d74327ea0a450ebf4a3cb5d119976be2cb/support/LICENSE.txt)")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def read(name):
    return json.loads((ROOT / DIR / name).read_bytes())


def totals():
    n = prior.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1, missing_labels=n["missing_labels"] - 1)


def source_record(cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, json.loads(baseline(META[0])))
    source = audit(cache)
    require(source == read("SOURCE-ROLES.json") and source["articles_checked"] == 250 and
            set(source["roles"]) == {"P066", "P109"} and not source["reference_only_articles"] and
            source["roles"]["P066"]["version_reported"] is None and source["roles"]["P109"]["version_reported"] == "1.0.0",
            "Frozen article set, applied methods or reported versions changed")
    return source


def check_build(build):
    require(build["status"] == "PASS" and build["jar_bytes"] == 250299511 and build["jar_sha256"] == PRODUCER, "Missing verified producer")
    sources = build["sources"]
    expected = {ENTRY, "src/main/resources/org/jlinalg/omics/plotsr/render.py",
                "src/main/java/org/jlinalg/cli/JLinAlgCli.java", "src/main/java/org/jlinalg/cli/PlotsrBlocks.java",
                "src/main/java/org/jlinalg/cli/PlotsrGenomes.java", "src/main/java/org/jlinalg/cli/PlotsrRegion.java",
                "src/main/java/org/jlinalg/cli/PlotsrInspectCli.java", "src/test/java/org/jlinalg/cli/PlotsrCliTest.java"}
    require(expected <= set(sources) and all(sha(subprocess.check_output(["git", "cat-file", "blob", SOURCE_COMMIT + ":" + path],
            cwd=ROOT)) == digest for path, digest in sources.items()), "Qualified plotsr source snapshot changed")
    tests = build["focused_junit"]
    require({k.rsplit(".", 1)[-1] for k in tests} == {"PlotsrBlocksTest", "PlotsrCliTest"} and sum(map(len, tests.values())) == 11, "Native and original-command tests are incomplete")
    cases = {k: row["exit"] for k, row in build["windows_packaged_cases"].items()}
    expected = {"root-help": 0, "inspect-help": 0, "draw-help": 0, "render-help": 0, "native-bedpe": 0,
                "native-region": 0, "native-interchromosomal": 0, "upstream-python-unavailable": 3,
                "unknown-stage": 2, "malformed-annotation": 2, "refuse-second-publication": 2}
    require(all(cases.get(k) == v for k, v in expected.items()) and build["native_interchromosomal_svg_blocks"] > 0,
            "Missing packaged scientific, failure, or skip controls")


def check_references():
    record = read("REFERENCES.json")
    require(record["status"] == "PASS" and record["release"] == "v1.0.0" and record["commit"] == ORIGINAL,
            "Original reference release changed")
    original, = record["objects"]
    require(original["bytes"] == 75478217 and original["sha256"] == "c702f979157a2f5e15eb36764b936fcbd3a936c7f1d7e527466f603a4af4ca0d"
            and original["full_generation_readback_verified"] and original["uri"] + "#" + original["generation"] in original["restore"],
            "Original source and 17 example data files lack a verified restorable generation")
    names = {r["name"] for r in record["original_example_members"]}
    require(len(names) == 17 and {"plotsr.sh", "genomes.txt", "tracks.txt", "col_ler.syri.bedpe",
            "ampril_col0_chr3_6600000_10000000.png"} <= names, "Reference example set changed")


def check_shipped_figure():
    record = read("ORIGINAL-WINDOWS.json")
    require(record["status"] == "PASS" and record["original_commit"] == ORIGINAL and record["original_version"] == "1.0.0"
            and record["runtime"]["matplotlib"] == "3.3.4" and record["publisher_png"]["dimensions"] == [2595, 1726]
            and record["direct_original_png"]["dimensions"] == [2125, 2609] and not record["same_dimensions"]
            and not record["exact_pixels_equal"], "Review the direct original R5 versus shipped-figure discrepancy")
    actual = read("ORIGINAL-WINDOWS-PACKAGED.json")
    require(actual["status"] == "PASS" and actual["original_commit"] == ORIGINAL and actual["jar_sha256"] == PRODUCER
            and actual["direct_original_png"] == record["direct_original_png"] and actual["packaged_vs_direct_full_rgb_equal"]
            and actual["packaged_vs_direct_mismatching_pixels"] == 0 and actual["packaged_vs_direct_compared_pixels"] == 5544125
            and actual["packaged_warning_present"], "Packaged R5 differs from the literal original Windows render")


def check_runtime():
    r = read("RUNTIME.json")
    require(r["status"] == "PASS" and r["commit"] == ORIGINAL and r["upstream_version"] == "1.0.0" and
            r["pip_check_passed"] and r["backend"].lower() == "agg" and len(r["authentic_sources_sha256"]) == 5 and
            r["authentic_sources_sha256"]["scripts/func.py"] == "3a68f58b4817a70da7063722bc9e512f123c747046326653c97d41b4ebbd6ec1"
            and r["authentic_sources_sha256"]["scripts/plotsr.py"] == "21d40ea5ea6c4e6b4f95d723f328447a9f339621557d4c4f130eaee4de89045e" and
            r["conda_lock_sha256"] == sha((ROOT / DIR / "conda-linux-64.txt").read_bytes()), "Original runtime or lock differs")
    return r


def check_blocks(record):
    expected = {"whole", "vertical", "itx", "itx-vertical", "chromosomes", "ordered", "nosyn", "noinv",
                "notr-nodup", "minsize", "region", "reverse-region", "region-rtr", "ribbon", "bedpe", "bedpe-itx"}
    require(record["status"] == "PASS" and record["commit"] == ORIGINAL and record["jar_sha256"] == PRODUCER and
            expected <= set(record["cases"]), "Missing original coordinate and native geometry controls")
    missed, vertices = {}, 0
    for name, case in record["cases"].items():
        for mode in ("draw", "inspect"):
            run = case[mode]
            require(run["complete_ordered_tables_equal"] and run["block_columns"] == 10 and
                    run["blocks"] >= 0 and run["homolog_rows"] > 0 and run["class_count_rows"] > 0,
                    f"Native {mode} versus original coordinates/homology/classes changed in {name}")
        require(case["draw"]["blocks"] == case["inspect"]["blocks"], "Inspect/draw used different coordinates")
        if case["original_draw_status"] == "PASS":
            geom = case["draw"]["geometry"]
            require(geom["axes"] > 0 and geom["vertices_checked"] == 8 * geom["ribbons"] and
                    max(geom["max_axis_error_svg_units"], geom["max_vertex_error_svg_units"]) <= geom["tolerance_svg_units"],
                    "Native SVG differs from original geometric paths: " + name)
            vertices += geom["vertices_checked"]
        else:
            require(case.get("original_draw_error") and "geometry" not in case["draw"], "Original drawing failure lost")
            missed[name] = case["original_draw_error"]
    require(vertices > 0, "No original-to-native ribbon vertices compared")
    return {"cases": len(record["cases"]), "ribbon_vertices_compared": vertices, "original_drawing_failures": missed}


def check_figures(record):
    expected = {"R" + str(i): "pdf" for i in range(1, 11)}
    expected.update({"readme": "png", "region-png": "png", "region-svg": "svg"})
    require(record["status"] == "PASS" and record["commit"] == ORIGINAL and record["jar_sha256"] == PRODUCER and
            set(expected) == set(record["cases"]) and "DejaVu Sans" in record["style"],
            "Complete original rendering suite, documented font choice or release differs")
    for name, format_name in expected.items():
        f = record["cases"][name]
        require(f["format"] == format_name and f["original_exit"] == f["packaged_exit"] == 0 and
                f["pixel_count"] == f["width"] * f["height"] > 0 and f["full_raster_equal"] and
                f["mismatched_pixels"] == 0 and f["success_warning_present"], "Unmatched or incomplete figure: " + name)
    return {"full_rasters_compared": len(expected), "pixels_compared": sum(f["pixel_count"] for f in record["cases"].values()),
            "linux_style": record["style"]}


def check_diagnostics(record):
    require(record["status"] == "PASS" and record["jar_sha256"] == PRODUCER, "Diagnostic producer changed")
    cases = record["cases"]
    expected = {"invalid-order": (0, 2, False), "missing-chromosome": (1, 2, False), "warning-valid": (0, 0, True),
                "missing-runtime": (None, 3, False)}
    require(set(cases) == set(expected) | {"literal-linux-font"}, "Original plotting diagnostics changed")
    for name, (original, packaged, figure) in expected.items():
        r = cases[name]
        require(r.get("direct_exit") == original and r["packaged_exit"] == packaged and r["packaged_figure"] is figure and
                r["packaged_warning_file"], "Missing user action or invalid figure: " + name)
    font = cases["literal-linux-font"]
    require(font["direct_exit"] != 0 and font["packaged_exit"] == 2 and not font["packaged_figure"] and font["packaged_warning_file"],
            "Unavailable original font changed")


def check_studies(record):
    require(record["status"] == "PASS" and record["jar_sha256"] == PRODUCER and
            set(record["studies"]) == {"P066", "P109"}, "Both study comparisons need a qualified producer")
    expected = {"P066": {"V25": (320895, 18)}, "P109": {"chr1": (70007, 4), "chr19": (92543, 10)}}
    checked = {}
    for pid, study in record["studies"].items():
        require(not study["historical_full_figure_reproduced"] and
                set(study["chromosomes"]) == set(expected[pid]), "Study or historical figure scope changed")
        chromosomes = {}
        for chrom, c in study["chromosomes"].items():
            require(c["status"] == "PASS" and c["jar_sha256"] == PRODUCER and
                    c["exit_codes"] == {"direct": 0, "render": 0, "inspect": 0, "draw": 0} and
                    (c["syri_table_rows"], c["blocks"]) == expected[pid][chrom] and
                    c["blocks"] == sum(c["type_counts"].values()) and c["minimum_bp"] == 10000 and
                    c["direct_and_packaged_pixels_exact"] and c["complete_original_blocks_exact"] and
                    c["homolog_lengths_and_groups_exact"] and c["native_svg_block_coordinate_labels_exact"],
                    "Incomplete coordinate or figure comparison for " + pid + " " + chrom)
            chromosomes[chrom] = {"syri_rows": c["syri_table_rows"], "selected_blocks": c["blocks"],
                                  "minimum_bp": c["minimum_bp"]}
        f = study["published_figure"]
        historical = {"printed_blocks": sum(f["published_types"].values()),
                      "regenerated_blocks": sum(f["reconstructed_types"].values()),
                      "matched_blocks": f["matched_blocks"],
                      "endpoints_compared": f["coordinate_endpoints_compared"],
                      "endpoints_within_tolerance": f["endpoints_within_tolerance"],
                      "tolerance_bp": f["physical_tolerance_bp"]}
        expected_figure = (12, 18, 1, 4, 4, 42096) if pid == "P066" else (3, 4, 3, 12, 11, 10098)
        require(tuple(historical.values()) == expected_figure and
                f["unpaired_figure_blocks"] == historical["printed_blocks"] - f["matched_blocks"] and
                f["unpaired_native_blocks"] == historical["regenerated_blocks"] - f["matched_blocks"],
                "Published-panel discrepancy changed for " + pid)
        checked[pid] = {"chromosomes": chromosomes, "published_panel": historical,
                        "historical_full_figure_reproduced": False}
    table = record["studies"]["P066"]["released_event_table"]
    require(table["event_rows"] == 64852 and table["species_type_strata"] == 45 and
            table["all_autosomal_count_strata_exact"] and table["all_larger_than_10kb_strata_exact"] and
            table["coordinate_derived_10kb_strata_exact"] == 41, "Published bat workbook comparison changed")
    checked["P066"]["released_workbook"] = {k: table[k] for k in ("event_rows", "species_type_strata",
                                              "all_larger_than_10kb_strata_exact", "coordinate_derived_10kb_strata_exact")}
    return checked


def qualify():
    build = read("BUILD.json")
    check_build(build)
    check_runtime()
    check_references()
    check_shipped_figure()
    geometry = check_blocks(read("ORIGINAL-BLOCKS.json"))
    images = check_figures(read("ORIGINAL-FIGURES.json"))
    check_diagnostics(read("ORIGINAL-DIAGNOSTICS.json"))
    studies = check_studies(read("STUDY-COMPARISON.json"))
    references = read("STUDY-REFERENCES.json")
    require(references["status"] == "PASS" and references["new_objects"] and
            all(r["full_generation_readback_verified"] and r["bytes"] > 0 and
                r["uri"] + "#" + r["generation"] in r["restore"] for r in references["new_objects"]) and
            len(references["restored_existing_grape_references"]) == 4, "Missing independently recoverable study references")
    require(all((ROOT / DIR / name).is_file() for name in ("WORKFLOW.md", "PAPERS.md")), "Command or study guide missing")
    return dict(jar_sha256=PRODUCER, jar_bytes=build["jar_bytes"], source_commit=SOURCE_COMMIT, upstream_commit=ORIGINAL,
                public_commands=COMMANDS, native_commands=COMMANDS[:2], upstream_commands=COMMANDS[2:],
                original_geometry=geometry, original_figures=images, study_comparisons=studies,
                evidence_sha256={n: sha((ROOT / DIR / n).read_bytes()) for n in EVIDENCE})


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(registry) == 1 and sum(s.startswith("**Implement plotsr next.**") for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = (DETAIL + " " + ACTION + " The bat V25 comparison regenerated 18 blocks against 12 in the published panel. "
            "The grape chromosome 1 comparison regenerated four blocks against three in print. "
            "[Commands](plotsr/WORKFLOW.md) · [Study evidence](plotsr/PAPERS.md)")
    return "\n\n".join([heading, intro, note, PRIORITY, *(s for s in sections if not s.startswith("**Implement plotsr next.**"))]).encode()

def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    roles = source_record(cache)["roles"]
    gate = qualify()
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing",
            "Prior plotsr labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] == role["paragraphs"][0]["sha256"], "Original methods anchor changed")
            qualification = dict(record=SOURCE, original_figure_comparison=DIR + "ORIGINAL-FIGURES.json",
                                 original_block_comparison=DIR + "ORIGINAL-BLOCKS.json", study_comparison=DIR + "STUDY-COMPARISON.json")
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(use_summary=role["use_summary"], analysis_role=role["analysis_role"], implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, plotsr_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                                including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    reconciled = reconcile_named_coverage(inventory, registry)
    require(not any(reconciled["provider_fields_corrected"].values()) and validate(papers, inventory, summary, ledger, registry) == n,
            "Coverage reconciliation or new census differs")
    for rows, name, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([r for r in rows if r[key] != TOOL] == [r for r in old if r[key] != TOOL], "Unrelated catalog row changed: " + name)
    def without_plotsr(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_plotsr(papers) == without_plotsr(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("plotsr synteny and structural rearrangements", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--stage", choices=["source", "qualified"], default="qualified")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    needed = ["SOURCE-ROLES.json"] if args.stage == "source" else [*EVIDENCE, "PAPERS.md"]
    absent = [n for n in needed if not (ROOT / DIR / n).is_file()]
    if absent:
        parser.exit(3, "SKIP3. Missing public plotsr evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 sources and two applied plotsr roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
