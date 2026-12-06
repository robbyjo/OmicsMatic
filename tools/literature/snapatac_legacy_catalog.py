"""Qualify native and original legacy SnapATAC workflows on their two uses in the fixed 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import gistic_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs
from snapatac_legacy.study_sources import check

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "8cd6bbac5b76f68474a7b1d342da7429f8528323"
ORIGINAL_REVISION = "249f163482c6e4032233ae8dc46a911741de781a"
DIR = "docs/literature/snapatac-legacy/"
SOURCE, SCOPE, REGISTRY = [DIR + s for s in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
GUIDE, ENTRY = "literature/snapatac-legacy/WORKFLOW.md", "src/main/java/org/jlinalg/cli/SnapAtacCli.java"
NOTICE, TOOL = "legacy-snapatac-notice", "snapatac"
NATIVE = ["snapatac " + s for s in ("binarize", "jaccard", "links", "links-pairs")]
UPSTREAM = ["snapatac " + s for s in ("extract", "diffusion", "links-r")]
COMMANDS = NATIVE + UPSTREAM
ORIGINAL = ["ORIGINAL-DEMO.json", "ORIGINAL-CORTEX.json", "ORIGINAL-PAIRED.json", "LINKS-CONTROLS.json"]
EVIDENCE = ["BUILD.json", "RUNTIME.json", "REFERENCES.json", "SOURCE-ROLES.json", "STUDY-REFERENCES.json", "STUDY-COMPARISON.json", *ORIGINAL]
DETAIL = ("Native Java binarizes accessibility matrices, filters cells and bins, computes Jaccard similarities and fits "
          "window-based or preselected gene–peak associations. Original SnapATAC 1.0.0 extracts stored matrices and computes "
          "diffusion coordinates, landmark projections, nearest neighbors, UMAP and window-based gene–peak fits.")
ACTION = ("SKIP3 identifies absent input or R dependencies. Supply Rscript with SnapATAC 1.0.0 for original commands. "
          "For FAIL2, check cell IDs, genomic windows, retained peaks and model estimability before retrying in a new directory. "
          "The original model can fail on a singleton interval or undefined slope. The P153 uniform analysis used a distinct two-sided test.")
PAPER_NOTES = {
    "P043": "P043 used legacy SnapATAC for the global UMAP with 5-kb accessibility bins. A complete 6,737-cell library matched direct SnapATAC for every graph and embedding value. The original whole-atlas coordinates and settings were unavailable. Iterative 500-bp analysis belongs to SnapATAC2.",
    "P153": "SnapATAC 1.0.0 fitted window-based links. The authors’ separate uniform analysis used preselected pairs and retained both signs of the Wald test. The 1,000-cell chromosome-22 validation matched 29,445 window-based and 97,305 explicit fits. The 7,821-cell historical input matrix remained unavailable. The K562 Xu default notebook retains singleton dimensions."
}
PRIORITY = ("**Prioritize Yak parental k-mer analysis next.** P164 used trioeval to estimate switch and Hamming errors. "
            "P235 built parental k-mer databases for haplotype-resolved assembly. Pin the open-source release, verify parental "
            "counts and membership on a released trio, then compare per-contig assignments and aggregate error numerators and denominators "
            "to the original tool. MaxQuant remains skipped pending a licensed archive. "
            "[P164](https://doi.org/10.1038/s41588-025-02367-z) · [P235](https://doi.org/10.1016/j.ajhg.2024.06.007) · "
            "[Original Yak](https://github.com/lh3/yak) · [MIT license](https://github.com/lh3/yak/blob/master/LICENSE.txt)")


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
    s = check(cache)
    require(s == read("SOURCE-ROLES.json") and s["frozen_catalog_commit"] == BASE and s["articles_checked"] == 250 and
            set(s["legacy_applied"]) == {"P043", "P153"} and set(s["other_named_family"]) == {"P099"} and not s["reference_only"],
            "The two legacy uses and the separate SnapATAC2 source must reconcile against all 250 papers")
    return s


PRODUCER = "120da07538e96ab69a1e761a7ad9d26940b9220a986779901ff36276cb263357"
SOURCE_COMMIT = "5bc19478cb27bbec31c7c39f4c2ef2d38dbf5050"


def check_build():
    build = read("BUILD.json")
    require(build["status"] == "PASS" and build["source_commit"] == SOURCE_COMMIT and
            build["jar_sha256"] == PRODUCER and build["jar_bytes"] == 250425294, "Expected the final dependency-corrected producer")
    sources = build["sources"]
    code = "src/main/java/org/jlinalg/"
    test = "src/test/java/org/jlinalg/"
    expected = {code + "cli/" + name + ".java" for name in
                ("SnapAtacBins", "SnapAtacMatrix", "SnapAtacBinomial", "SnapAtacCli", "SnapAtacLinks", "JLinAlgCli")}
    expected.update({code + "mr/TwoSampleMrSmallQr.java", code + "regression/RSmallWeightedQr.java",
                     test + "mr/TwoSampleMrStatisticsTest.java", test + "cli/SnapAtacLinksTest.java", test + "cli/SnapAtacBinsTest.java",
                     "src/main/resources/org/jlinalg/omics/snapatac/legacy.R"})
    require(set(sources) == expected and all(sha(subprocess.check_output(["git", "cat-file", "blob", SOURCE_COMMIT + ":" + file],
            cwd=ROOT)) == digest for file, digest in sources.items()), "A tested producer source changed")
    require({k.split(".")[-1]: len(v) for k,v in build["focused_junit"].items()} ==
            {"SnapAtacBinsTest": 3, "SnapAtacLinksTest": 4, "TwoSampleMrStatisticsTest": 638}, "Native and shared numerical regressions changed")
    cases = {"command-help": 0, "binarize-counts": 0, "selected-jaccard": 0, "original-model": 0, "explicit-pairs-model": 0,
             "missing-runtime-extract": 3, "missing-runtime-diffusion": 3, "missing-runtime-links-r": 3, "missing-matrix": 3,
             "nonbinary-jaccard": 2, "single-original-candidate": 2}
    require({k:v["exit"] for k,v in build["windows_packaged_cases"].items()} == cases, "Missing packaged commands or diagnostics")
    return build


def check_original():
    runtime = read("RUNTIME.json")
    require(runtime["status"] == "PASS" and runtime["version"] == "1.0.0" and runtime["revision"] == ORIGINAL_REVISION and
            len(runtime["original_functions"]) == 13 and all(v["source_body_and_formals_identical"] for v in runtime["original_functions"].values())
            and runtime["conda_lock_sha256"] == sha((ROOT / DIR / "conda-linux-64.txt").read_bytes()), "Original software identity changed")
    reports = {}
    for mode in ("demo", "cortex", "paired"):
        record = read("ORIGINAL-" + mode.upper() + ".json")
        require(record["status"] == "PASS" and record["mode"] == mode and record["producer_sha256"] == PRODUCER
                and record["producer_bytes"] == 250425294, "Source-control producer mismatch for " + mode)
        reports[mode] = record["comparisons"]
    demo = reports["demo"]
    require(set(demo) == {"snap-bmat", "snap-pmat", "rdata-bmat", "rdata-pmat", "rds-bmat"} and
            all(v["all_spatial_and_cell_identifiers_equal"] and v["all_sparse_coordinates_and_values_equal"]
                and v["features"] and v["cells"] and v["stored"] for v in demo.values()), "Original SNAP extraction inputs differ")
    cortex = reports["cortex"]
    require(all(cortex[k]["all_sparse_coordinates_and_values_equal"] and cortex[k]["all_spatial_and_cell_identifiers_equal"]
                for k in ("extract", "binarize")) and {"jaccard-full", "jaccard-rectangular"} <= cortex.keys(),
            "Cortex bin or Jaccard comparisons are incomplete")
    require(cortex["extract"]["features"] == 546206 and cortex["extract"]["cells"] == 256
            and (cortex["binarize"]["features"], cortex["binarize"]["stored"], cortex["binarize"]["zeros"]) == (407210, 3140376, 446)
            and cortex["jaccard-full"]["similarity"]["values"] == 65536 and cortex["jaccard-rectangular"]["similarity"]["values"] == 8192,
            "The source matrices, explicit zeros, or full and rectangular Jaccard controls changed")
    for k in ("diffusion-full", "diffusion-extension"):
        c = cortex[k]
        require(c["knn_all_edges_equal"] and c["diffusion"]["values"] == 2048 and c["umap_coordinates"]["values"] == 512 and all(c[n]["values"] > 0 for n in
                ("diffusion", "eigenvalues", "regression", "knn_weights", "umap_coordinates", "umap_pair_distances")),
                "Missing genuine diffusion, projection, nearest-neighbor or embedding control")
    require(reports["paired"]["source"]["cells"] == 2711 and reports["paired"]["source"]["nonzero_accessibility"] == 39365,
            "The paired PBMC control must preserve all released cells in the tested windows")
    for k in ("links", "links-r"):
        a = reports["paired"][k]
        require(a["source_rows"] == 141 and a["genes"] == 2 and a["complete_key_order"] and
                all(a["fit"][field]["values"] == 141 for field in ("beta", "stde", "zvalue", "Pval", "logPval")),
                "The complete healthy PBMC output must match for " + k)
    extra = read("LINKS-CONTROLS.json")
    require(extra["status"] == "PASS" and extra["real_cells"] == 2711 and extra["jar_sha256"] == PRODUCER
            and len(extra["cases"]) == 14, "Missing independent model boundary controls")
    failures = {k for k,v in extra["cases"].items() if v["direct_exit"] != 0}
    require(failures == {"singleton-overlap-links", "singleton-retained-links", "empty-links", "constant-expression-links",
                         "constant-expression-links-pairs"} and all(v["exit"] == 2 for k in failures for v in extra["cases"][k]["implementations"].values()),
            "The source singleton, empty and aliased fit failures must remain visible")
    controls = ROOT / "tools/literature/snapatac_legacy"
    require(all(sha((controls / script).read_bytes()) == digest for script, digest in extra["scripts_sha256"].items())
            and set(extra["scripts_sha256"]) == {"links_controls.py", "links_oracle.R"}, "Independent controls source changed")
    for k in ("MS4A1-links", "MS4A1-links-pairs"):
        c = extra["cases"][k]
        require(c["original_rows"] == 38 and all(v["exit"] == 0 and v["values"] == 190 for v in c["implementations"].values()),
                "Missing independent full PBMC multiome model on " + k)
    return {"source_version": runtime["version"], "source_commit": ORIGINAL_REVISION, "extraction_comparisons": len(demo),
            "diffusion_modes": ["full", "extension"], "original_pbmc_links": 141, "independent_pbmc_links_per_model": 38,
            "additional_model_controls": 14, "expected_original_failures": sorted(failures)}


def check_study(record):
    require(record["status"] == "PASS" and record["jar_sha256"] == PRODUCER and record["original_SnapATAC_version"] == "1.0.0",
            "Incomplete paper comparison on the qualified producer")
    mouse, bench = record["P043"], record["P153"]
    m = mouse["preparation"]
    paper = mouse["paper_comparison"]
    require(m["whole_library"] and m["cells"] == m["metadata_cells_matched"] == 6737
            and m["chromosomes"] == 21 and m["source_insertion_entries"] == 36610674
            and m["occupied_cell_by_5000bp_bins"] == 17816347 and m["disagreeing_insertion_vs_500bp_binary_cell_bin_entries"] == 0
            and not m["deposited_per_cell_embedding_found_in_h5ad"], "Published mouse library and 5-kb bin reconstruction changed")
    tables = mouse["direct_vs_packaged"]["tables"]
    require(set(tables) == {"regression", "eigenvalues", "diffusion", "neighbors", "umap"} and
            all(v["all_fields_equal"] for v in tables.values()) and all(tables[k]["rows"] == 6737 for k in ("diffusion", "umap"))
            and paper["full_metadata_cells"] == 2355842 and paper["all_three_rounded_totals_match"]
            and not paper["whole_atlas_embedding_replayed"] and not paper["per_cell_global_figure_coordinates_available"],
            "Mouse atlas comparison or publication-specific limits changed")
    models = bench["direct_vs_packaged"]
    require(models["all_fields_within_tolerance"] and bench["preparation"]["chromosome"] == "chr22"
            and not bench["historical_filtered_7821_cell_input_matrix_available"], "K562 sample scope or fit results changed")
    rows = {}
    for method in ("links", "links-r", "links-pairs"):
        c = models[method]
        require(c["full_ordered_keys_equal"] and c["all_fields_within_tolerance"] and c["rows"] > 0 and c["admission"]["exit_code"] == 0
                and set(c["fields"]) == {"beta", "stde", "zvalue", "Pval", "logPval"} and all(v["different"] == 0 for v in c["fields"].values()),
                "Missing genuine raw versus fitted cell-line association comparison for " + method)
        rows[method] = c["rows"]
    historic = bench["historical_scores"]
    cross = historic["uniform_current_vs_default"]
    require((rows["links"], rows["links-pairs"], bench["preparation"]["cells"]) == (29445, 97305, 1000)
            and (historic["uniform_current"]["rows"], historic["uniform_historical"]["rows"], historic["default"]["rows"]) ==
            (3046227, 2914790, 996234) and cross["matching_keys"] == 867328 and
            all(v["matching"] == 867328 and v["different"] == 0 for v in cross["fields"].values()),
            "Published historical fit identities or shared-score concordance changed")
    require(rows["links"] == rows["links-r"] and set(bench["tutorial_vs_full_7821_cell_study"]) == {"links", "links-pairs"}
            and all(v["overlapping_keys"] > 0 for v in bench["tutorial_vs_full_7821_cell_study"].values()), "Missing paper comparison scope")
    return {"P043": {"whole_library_cells": m["cells"], "occupied_5kb_cell_bin_pairs": m["occupied_cell_by_5000bp_bins"],
                     "canonical_figure_totals_reconciled": True, "whole_atlas_embedding_replayed": False},
            "P153": {"regenerated_chromosome": "chr22", "cells": bench["preparation"]["cells"], "matched_fit_rows": rows,
                     "historical_filtered_matrix_available": False, "archived_model_keys_equal_after_signed_p_rule": 867328, "historical_score_comparisons": bench["tutorial_vs_full_7821_cell_study"]}}


def qualify():
    build = check_build()
    proof = check_original()
    study = check_study(read("STUDY-COMPARISON.json"))
    refs = read("REFERENCES.json")
    study_refs = read("STUDY-REFERENCES.json")
    require(refs["status"] == study_refs["status"] == "PASS" and refs["revision"] == ORIGINAL_REVISION,
            "Unverified original or study reference inputs")
    prior.verified_objects(refs["objects"], 7)
    prior.verified_objects(study_refs["files"], 13)
    require(all((ROOT / DIR / n).is_file() for n in ("WORKFLOW.md", "LINKS.md", "PAPERS.md", "ORIGINAL.md")), "Missing scientific guides")
    return dict(jar_sha256=PRODUCER, jar_bytes=build["jar_bytes"], source_commit=SOURCE_COMMIT,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, original_scopes=proof,
                paper_comparisons=study, evidence_sha256={n: sha((ROOT / DIR / n).read_bytes()) for n in EVIDENCE})


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize legacy SnapATAC next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " P043 validation covered one complete 6,737-nucleus library. P153 matched direct R on 29,445 window-based and 97,305 explicit-pair fits in a 1,000-cell chromosome-22 example. The original whole-atlas coordinates and 7,821-cell historical analysis matrix remained unavailable. " + ACTION + " [Commands](snapatac-legacy/WORKFLOW.md) · [Study evidence](snapatac-legacy/PAPERS.md)"
    return "\n\n".join([heading, intro, note, PRIORITY, *(s for s in sections if not s.startswith(old_priority))]).encode()


def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    roles = source_record(cache)["legacy_applied"]
    gate = qualify()
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing",
            "Prior snapatac labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] in {p["sha256"] for p in role["paragraphs"]}, "Original methods anchor changed")
            qualification = dict(record=SOURCE, original_comparisons=[DIR + n for n in ORIGINAL], study_comparison=DIR + "STUDY-COMPARISON.json")
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, snapatac_legacy_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_snapatac(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_snapatac(papers) == without_snapatac(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("Legacy SnapATAC accessibility and gene–peak associations", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public snapatac evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 sources and two legacy SnapATAC uses, one separately named SnapATAC2 application and all remaining sources.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
