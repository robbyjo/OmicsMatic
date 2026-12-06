"""Verify P153's recorded GWAS benchmark and qualify only the implemented native operations."""

import argparse
from collections import Counter
import csv
import gzip
import json
import math
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import intervene_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "d5bec5be17f9a185710034af908e63fbcb1caf96"
TOOL = "gwas-e2g-benchmarking"
DIR = "docs/literature/" + TOOL + "/"
GUIDE = "literature/" + TOOL + "/WORKFLOW.md"
ROLE, REGISTRY, SCOPE = (DIR + n for n in ("P153-SOURCE.json", "REGISTRY.json", "CATALOG-SCOPE.json"))
NOTICE = "gwas-e2g-benchmarking-notice"
ENTRY = "src/main/java/org/jlinalg/cli/GwasE2gBenchmarkCli.java"
REPOSITORY = "https://github.com/EngreitzLab/GWAS_E2G_benchmarking"
COMMIT = "c43bee694c6abfa1cf54477fc433ba8e370ded18"
ANALYSIS = "8096f6548b112f97f0f2eb739f25c6c9dbdba8b4"
ORIGINAL_ROLE = "docs/literature/sce2g/SOURCE-ROLES.json"
AGGREGATE = "docs/literature/sce2g/P153-AGGREGATE.json"
COMMANDS = ["gwas-e2g-benchmark " + op for op in ("overlap", "curve", "link", "baseline", "pool")]


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def read(path):
    return json.loads((ROOT / path).read_bytes())


def totals():
    previous = prior.totals()
    return dict(previous, scoped_families=previous["scoped_families"] + 1, native=previous["native"] + 1,
                missing_labels=previous["missing_labels"] - 1)


def audit(cache, papers):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    former = read(ORIGINAL_ROLE)
    role = former["roles"][TOOL]["P153"]
    pattern = re.compile(former["benchmark_search"], re.I)
    matches = []
    study = {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(prior.digest(raw) == paper["xml_sha256"], "Frozen primary article differs: " + paper["paper_id"])
        if not pattern.search(raw.decode("utf-8")):
            continue
        matches.append(paper["paper_id"])
        if paper["paper_id"] != "P153":
            continue
        doc = ET.fromstring(raw)
        body = {p["paragraph_index"]: p for p in paragraphs(doc)}
        anchors = [role["primary"], *role["supporting"]]
        for anchor in anchors:
            p = body[anchor["paragraph_index"]]
            require(prior.digest(p["text"].encode()) == anchor["paragraph_sha256"] and p["section"] == anchor["section"],
                    "P153 source paragraph changed")
        code = doc.find(role["version_source"]["xpath"])
        reference = doc.find(".//ref[@id='CR89']")
        require(code is not None and reference is not None and REPOSITORY in words(code)
                and prior.digest(words(code).encode()) == role["version_source"]["paragraph_sha256"]
                and "10.5281/zenodo.18320659" in words(reference), "Study's archived workflow citation differs")
        captions = {}
        for fid, checksum in (("Fig2", "2d8fc8286ec30dbb71b6083e4b955f0cf298532c93fd81e0535d829db7b05302"),
                              ("Fig11", "a48e379befa82c8e3d26a249c30f70ff6ab95fca3761dc566f8db7d8b6a67e72")):
            figure = doc.find(f".//fig[@id='{fid}']")
            text = " ".join(" ".join(figure.find("caption").itertext()).split())
            require(prior.digest(text.encode()) == checksum, "Study figure caption differs: " + fid)
            captions[figure.findtext("label")] = {"xml_id": fid, "caption_sha256": checksum}
        study = {"paper_id": "P153", "title": paper["title"], "doi": paper["doi"], "pmcid": paper["pmcid"],
                 "xml_sha256": paper["xml_sha256"], "primary_url": paper["fulltext_url"],
                 "reviewed_role": role, "figure_captions": captions}
    require(matches == ["P153"] and study, "Named-workflow census changed; review matching articles")
    extracted = read(AGGREGATE)
    require(prior.digest((ROOT / AGGREGATE).read_bytes()) == "2e1e0592a425b04e5d4da2c8bfcbfb79bb819324a6d904d6f6e0ce5648d23ff3",
            "Pre-existing independent evaluation changed")
    return {
        "frozen_catalog": BASE, "reviewed_articles": len(papers), "matching_xmls": matches, "study": study,
        "implementation_before_this_transition": "missing", "previous_review": ORIGINAL_ROLE,
        "software": {"name": "GWAS_E2G_benchmarking", "version": "1.0", "tag_commit": COMMIT,
                     "repository": REPOSITORY, "archive_doi": "10.5281/zenodo.18320659"},
        "analysis": {"version": "1.2", "repository": "https://github.com/anderssonlab/scE2G_analysis",
                     "commit": ANALYSIS, "archive_doi": "10.5281/zenodo.18320688"},
        "study_panels": {
            "Fig. 2g": "Recall and common-background enrichment of distal fine-mapped variants in matched blood cell types, across score thresholds and at the authors' operating points.",
            "Fig. 2h": "Credible-set–gene precision and recall using the two highest-ranked predicted target genes and a coding-supported evaluation set.",
            "Fig. 2i": "The same gene benchmark intersected with the two highest-ranked PoPS genes per credible set.",
            "Extended Data Fig. 6": "Additional coarse cell-type groups and cell-line comparisons. Panel a evaluates overlap for 14 blood traits and panel b evaluates gene linking for 11.",
            "Fig. 5d/Extended Data Fig. 9d": "A subsequent application used 40 cell types and 17 traits to interpret GWAS signals. This is a separate analysis from the matched blood benchmark."},
        "scientific_inputs": {
            "fine_mapping": "94 UK Biobank traits in the original workflow reference, filtered to distal noncoding variants with PIP strictly greater than 0.1.",
            "silver_standard": "Independent coding variants with PIP above 0.5 identify probable genes; independent noncoding credible sets for the same trait must be within 500 kb.",
            "figure2_blood": extracted["paper_text"], "table_S5": extracted["table_S5"]},
        "published_comparisons": {"prior_data_audit": AGGREGATE, "table_rows": extracted["archived_rows"],
                                  "source_files": extracted["references"],
                                  "multiome_reported_unadjusted_recall_percent": 24.2,
                                  "multiome_recall_from_released_linking_counts": extracted["models"]["scE2G_multiome"]["gene_linking"]["without_PoPS"]["reconstructed_recall"],
                                  "scope": "The deposited tables and article text have distinct denominators and Multiome recall values. Preserve both and report duplicate strata and residual differences."},
    }


def source_only(cache, apply):
    papers = json.loads(baseline(META[0]))
    role = encode(audit(cache, papers))
    path = ROOT / ROLE
    if apply and not path.exists():
        path.parent.mkdir(exist_ok=True)
        with path.open("xb") as handle:
            handle.write(role)
    require(path.is_file() and path.read_bytes() == role, "P153 source role differs from the frozen article audit")
    return json.loads(role)


def handover(raw, counts, detail, action):
    heading, intro, rest = raw.decode().split("\n\n", 2)
    require(heading == "# Omics toolbox handover, 2026-12-05", "Unexpected predecessor handover date")
    heading = "# Omics toolbox handover, 2026-12-06"
    for phrase, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = phrase.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing predecessor count: " + old)
        intro = intro.replace(old, phrase.format(counts[key]))
    old = prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(old) == 1, "Missing predecessor registry")
    intro = intro.replace(old, REGISTRY.removeprefix("docs/literature/"))
    old = ("P153’s separate GWAS_E2G_benchmarking v1.0 workflow remains an implementation priority. "
           "Start with the authors’ deposited blood-trait comparison tables and reconcile repeated strata before pooling. ")
    require(rest.count(old) == 1, "Existing P153 priority text changed")
    rest = rest.replace(old, "")
    summary = detail + " " + action + " [Commands and comparison](gwas-e2g-benchmarking/WORKFLOW.md)"
    priority = ("**Implement MapMyCells next.** P018 mapped mouse visual-cortex counts to Allen taxonomy CCN20230722. "
                "P158 used MapMyCells to annotate cells from gene activity. Pin the Allen mapper release, markers and "
                "reference statistics, then compare per-cell labels and confidence scores with the original hierarchical "
                "mapper on Allen’s public mouse H5AD example using the same seed. "
                "[P018](https://doi.org/10.1038/s41586-025-09770-w) · [P158](https://doi.org/10.1038/s41588-025-02368-y) · "
                "[Example data](https://brain-map.org/support/tutorials/step-by-step-guide-to-using-mapmycells) · "
                "[Reference files and original command](https://github.com/AllenInstitute/cell_type_mapper/blob/main/docs/input_data_files/running_online_taxonomies_locally.md)")
    return "\n\n".join((heading, intro, summary, priority, rest)).encode()


def transition(cache):
    before = {p: baseline(p) for p in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Previous catalog census differs")
    role = source_only(cache, False)["study"]["reviewed_role"]
    result = qualify()
    detail, action = result["implementation_scope"], result["required_actions"]
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == ["P153"] and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous study assignment or tool credit changed")
    paper, = [p for p in papers if p["paper_id"] == "P153"]
    obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
    review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL]
    for r in (obs, review):
        require(r["use_summary"] == role["use_summary"] and r["evidence_paragraph_sha256"] == role["primary"]["paragraph_sha256"],
                "The primary use recorded on the paper and ledger must agree")
        r.update(implementation_scope_note=detail + " " + action,
                 source_role_qualification={"record": ROLE, "attribution": "reviewed primary Methods and cited archived software",
                                            "operation": "GWAS variant enrichment and credible-set gene linking", "reported_edition": "1.0"})
    status = "native-subset-validated"
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=detail)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=detail,
                validation_note=action, source_role_qualification=ROLE, public_CLI_available=True,
                global_CLI_dispatch_available=True, public_commands=COMMANDS, current_documentation="docs/" + GUIDE,
                current_qualification=SCOPE, new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    counts = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, gwas_e2g_benchmarking_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=counts["scoped_families"], native=counts["native"],
                including_existing_adapters=counts["scoped_families"] + statuses["existing-adapter"])
    corrections = reconcile_named_coverage(inventory, registry)
    require(not any(corrections["provider_fields_corrected"].values()), "Unrelated named provider metadata would change")
    require(validate(papers, inventory, summary, ledger, registry) == counts, "Current catalog counts differ")
    for records, path, id_key in [(inventory, META[1], "id"), (registry, prior.REGISTRY, "id"),
                                 (ledger["reviews"], META[7], "tool_id")]:
        original = json.loads(before[path])
        if path == META[7]:
            original = original["reviews"]
        require([r for r in records if r[id_key] != TOOL] == [r for r in original if r[id_key] != TOOL],
                "Another tool or review was changed: " + path)
    original_papers = json.loads(before[META[0]])
    def without_this_observation(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in rows]
    require(without_this_observation(papers) == without_this_observation(original_papers), "Another paper observation changed")
    after = {n: encode(v) for n, v in zip([*META[:3], META[7], REGISTRY], [papers, inventory, summary, ledger, registry])}
    result.update(previous_catalog_commit=BASE, source_review=ROLE, paper_id="P153", previous_status="missing",
                  current_status=status, native_family_credit=1, new_study_observations=0, counts=counts)
    after[SCOPE] = encode(result)
    after[HANDOVER] = handover(before[HANDOVER], counts, detail, action)
    metrics = (f"250 papers · 572 named tools · {counts['scoped_families']} validated families "
               f"({counts['native']} native, {counts['upstream']} upstream) · 2,967 of 2,967 uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("GWAS benchmarking of enhancer–gene maps", metrics, detail, action, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, {"P153": role})], None, notice))
    update_checksums(before, after)
    return before, after


def qualify():
    build = read(DIR + "BUILD.json")
    original = read(DIR + "ORIGINAL-COMPARISON.json")
    original_pool = read(DIR + "ORIGINAL-POOLING.json")
    pooled = read(DIR + "P153-POOLED.json")
    runtime = read(DIR + "RUNTIME.json")
    require(build["jar_bytes"] > 0 and re.fullmatch(r"[0-9a-f]{64}", build["jar_sha256"]), "Invalid packaged JAR")
    require((ROOT / ENTRY).is_file() and (ROOT / "docs" / GUIDE).is_file(), "Missing public command or workflow guide")
    results = checked_comparisons(build, original, original_pool, pooled, runtime)
    results.update(
        implementation_scope=("Native Java takes the benchmark's variant–prediction intersections, silver-standard gene "
                              "table and matched strata as inputs. It computes variant enrichment and recall, score-threshold "
                              "curves, credible-set gene linking, PoPS and distance baselines, and pooled statistics."),
        required_actions=("Prepare intersections in a matching genome build and supply the original trait, biosample and "
                          "background denominators. The four published curve tables omit components needed for 193 of "
                          "2,012 pooled counts. Twelve adjusted probabilities also need the original test multiplicities. "
                          "The article and deposited table give different estimates for Multiome gene-link recall."),
        confidence_intervals={"source": REPOSITORY + "/blob/" + COMMIT + "/workflow/scripts/helpful_math.R",
                              "source_file_sha256": "74f3d5d375274cf750b02aca6e4c18cfd38448d7a2bf201a28a763275d812a6a",
                              "paper": "Figure 2h labels the precision and recall confidence intervals as Wilson score intervals.",
                              "implementation": "The released code centers bounds on the unadjusted estimate and uses (successes+2)/(total+4) in the standard error."},
        commands=COMMANDS, release_commit=COMMIT, comparison_jar={"sha256": build["jar_sha256"], "bytes": build["jar_bytes"]},
        qualification_receipt_sha256={n: prior.digest((ROOT / DIR / n).read_bytes()) for n in
                                     ("BUILD.json", "RUNTIME.json", "ORIGINAL-COMPARISON.json", "ORIGINAL-POOLING.json",
                                      "ORIGINAL-LIMITS.json", "P153-POOLED.json", "P153-POOL-DIFFERENCES.tsv")},
    )
    return results


def checked_comparisons(build, original, original_pool, pooled, runtime):
    scopes = check_published_curves(build, pooled)
    original_scopes = check_original(build, original)
    check_release_and_build(build, runtime)
    other_pool = check_original_pool(build, original_pool)
    limits = read(DIR + "ORIGINAL-LIMITS.json")
    require(limits["status"] == "PASS" and limits["jar_sha256"] == build["jar_sha256"]
            and {r["case"] for r in limits["cases"]} == {"link", "overlap", "curve", "curve_above_all"},
            "Original empty-input and empty-result controls differ")
    for r in limits["cases"]:
        if r["case"] == "curve_above_all":
            require(r["original"]["outcome"] == "PASS" and r["native_exit"] == 0 and r["native_result_rows"] == 0,
                    "Empty output threshold case changed")
        else:
            require(r["original"]["outcome"].startswith("FAIL") and r["native_exit"] == 2 and r["native_output_exists"] is False,
                    "Invalid empty evaluation inputs admitted")
    return {"original_output_comparisons": original_scopes, "released_pooled_curve_comparisons": scopes,
            "additional_original_pooling_comparisons": other_pool,
            "genome_wide_historical_variant_enrichment_replayed": False,
            "study_scope": "Whole-map PBMC B-cell gene linking and an independent chromosome-22 background control "
                           "exercise the two branches. The deposited curve tables retain only component and aggregate "
                           "rows that independently met the plotting filters after pooling.",
            "plot_filter_source": REPOSITORY + "/blob/" + COMMIT +
                 "/workflow/scripts/visualization/plot_enrichment_recall_curves.R#L95-L118"}


def check_original(build, report):
    require(report["status"] == "PASS" and report["workflow_release"] == "1.0" and report["workflow_commit"] == COMMIT
            and report["jar_sha256"] == build["jar_sha256"], "Original comparisons used a different release or JAR")
    runs = report["original_runs"]
    require(set(runs) == {"genome-linking", "chromosome22"} and all(
            r["original_exit"] == 0 and r["completed_steps"] == r["total_steps"] > 0 and re.fullmatch(r"[a-f0-9]{64}", r["log_sha256"])
            for r in runs.values()), "Original workflows require successful source logs and complete task counts")
    keysets = {"baseline": ["trait", "method"], "link": ["trait", "biosample", "group", "intersectPoPS"],
               "overlap": ["trait", "biosample"], "curve": ["trait", "biosample", "threshold"]}
    cases = {"genome-baseline": "baseline", "genome-link-pbmc_17_b": "link", "genome-link-all": "link",
             "chr22-fixed": "overlap", "chr22-curve": "curve"}
    text_columns = {"trait", "method", "biosample", "group", "biosampleGroup", "traitGroup", "intersectPoPS"}
    checked = {}
    for row in report["cases"]:
        name, mode = row["case"], row["operation"]
        require(cases.get(name) == mode and name not in checked and row["keys"] == keysets[mode],
                "Unexpected result class or duplicate original comparison")
        fields = set(row["fields"])
        core = {"precision", "recall", "nCredibleSetsTotal"} if mode in ("link", "baseline") else {
            "enrichment", "recall", "p_enr", "nVariantsTotal", "nCommonVariantsTotal"}
        n = row["source_rows"]
        require(row["passed"] is True and row["java_exit"] == 0 and row["column_names_and_order_equal"] is True
                and row["exact_key_set"] is True and n == row["packaged_rows"] > 0
                and core <= fields and len(fields) == len(row["fields"])
                and row["numeric_values_compared"] == n * len(fields - text_columns) > 0
                and not row["mismatch_counts"] and not row["mismatch_examples"]
                and all(re.fullmatch(r"[a-f0-9]{64}", row[k]) for k in ("original_table_sha256", "packaged_table_sha256")),
                "Missing, inconsistent or numerically different original output: " + name)
        checked[name] = {"operation": mode, "rows": n, "columns": len(fields), "numeric_values_compared": row["numeric_values_compared"]}
    require(cases.keys() == checked.keys(), "Missing required original result tables")
    return checked


def check_release_and_build(build, runtime):
    require(build["source_version"] == "GWAS_E2G_benchmarking v1.0" and build["source_commit"] == COMMIT,
            "The packaged command identifies a different source release")
    checks = {k: 0 for k in ("help", "version", "link", "baseline", "overlap", "curve", "pool")}
    checks.update(no_clobber=2, missing_input=3, malformed_input=2, invalid_option=2)
    require(all(build["packaged_checks"][k] == v for k, v in checks.items()), "An entry point or recovery case failed")
    tests = build["tests"]
    require(sum(v["tests"] for v in tests.values()) >= 9 and all(
            v["tests"] > 0 and v["errors"] == v["failures"] == v["skipped"] == 0 for v in tests.values()),
            "Focused scientific tests failed or skipped")
    classes = ["org/jlinalg/cli/" + cls for cls in ("JLinAlgCli", "GwasE2gBenchmarkCli", "GwasE2gMetrics",
               "GwasE2gOverlapCli", "GwasE2gPool", "GwasE2gTsv")] + ["org/jlinalg/gwas/GwasE2gGeneLinking"]
    for cls in classes:
        require(re.fullmatch(r"[a-f0-9]{64}", build["sha256_packaged_class"][cls + ".class"])
                and "src/main/java/" + cls + ".java" in build["sources"], "Missing packaged native code: " + cls)
    for path, checksum in build["sources"].items():
        require(prior.digest((ROOT / path).read_bytes()) == checksum, "Current source differs from build receipt: " + path)
    notice = "META-INF/licenses/gwas-e2g-benchmarking.txt"
    require(build["sha256_packaged_resources"][notice] == build["sources"]["src/main/resources/" + notice],
            "Packaged license attribution differs")
    require(runtime["status"] == "PASS" and runtime["release"] == "1.0" and runtime["commit"] == COMMIT
            and runtime["source_archive_sha256"] == "0058e3627dee74ac0485ba218a0765e4a12550c3b228dccd614c77dc4ede0366"
            and runtime["license"] == "MIT" and runtime["source_files"]["workflow/scripts/helpful_math.R"]
            == "74f3d5d375274cf750b02aca6e4c18cfd38448d7a2bf201a28a763275d812a6a"
            and runtime["source_files"]["workflow/scripts/visualization/plot_enrichment_recall_curves.R"]
            == "6f2f4ba6b674f62318faaaa8f70d0bbd21655fb4240837a079f84b9b6a160517", "Original software verification differs")
    software = runtime["software"]
    require(software["bedtools"] == "bedtools v2.31.1" and software["csvtk"] == "csvtk v0.31.0"
            and software["packages"]["snakemake"] == "7.32.4"
            and {"dplyr", "tidyr", "stringr", "data.table", "optparse", "plyr", "R.utils"} <= software["R_packages"].keys(),
            "Required original runtime packages or executable versions differ")


def check_original_pool(build, original_pool):
    expected = {"overlap": (50, 1), "link": (124, 2), "baseline": (62, 2), "curve": (1435, 49)}
    checked = {}
    require(original_pool["jar_sha256"] == build["jar_sha256"] and original_pool["status"] == "PASS"
            and original_pool["workflow_commit"] == COMMIT, "Pooling controls used a different packaged JAR or release")
    for r in original_pool["cases"]:
        mode = r["type"]
        require(mode in expected and mode not in checked and (r["input_rows"], r["source_rows"]) == expected[mode]
                and r["source_rows"] == r["packaged_rows"] and r["passed"] is True and not r["mismatch_counts"]
                and r["java_exit"] == r["original_exit"] == 0 and r["exact_key_set"] is True and r["numeric_values_compared"] > 0
                and not r["mismatch_examples"] and all(re.fullmatch(r"[a-f0-9]{64}", r[k]) for k in
                    ("input_sha256", "original_table_sha256", "packaged_table_sha256")),
                "Original pooling inputs, result keys or values differ: " + mode)
        checked[mode] = {"input_rows": r["input_rows"], "pooled_rows": r["source_rows"],
                         "original_column_order_preserved": r["original_column_order_same_as_packaged"]}
    require(checked.keys() == expected.keys(), "Incomplete original pooling coverage")
    return checked


def check_published_curves(build, report):
    """Expected populations come from a separate enumeration of the four published curve archives."""
    selections = {
        "Blood_matched": ("fine", 357332, "a00e92d05d1b075f85d79205a67ec27e4d705dd02a3a3db628ab3a2fbb2e651f", 5109, 401, 11),
        "Blood_all": ("coarse", 139032, "bc2dbc3d31629c5a47176e8830ad7386865255f09ecacc6e313e9afea2351901", 1097, 554, 14),
        "K562_GM12878_ovl": ("coarse", 124704, "0dd3ec32cb26e5e3c846803e3610dc2735ddb4104b70fcd002d86c94d5764046", 1009, 509, 13),
        "K562_GM12878_linking": ("coarse", 88905, "6931c75bd3b40051dc8891c03bc404bcbd760a0298dde011e48e7189e2f70fb2", 548, 548, 14),
    }
    fields = {"nVariantsOverlappingEnhancers", "nVariantsTotal", "nCommonVariantsOverlappingEnhancers", "nCommonVariantsTotal"}
    measures = {"recall", "enrichment", "SE_log_enr", "CI_enr_low", "CI_enr_high", "p_enr", "p_adjust_enr",
                "recall_adjust", "SE_recall", "CI_recall_low", "CI_recall_high"}
    recoverable = {"Blood_matched": (227, 174, 7), "Blood_all": (546, 8, 1),
                   "K562_GM12878_ovl": (498, 11, 2), "K562_GM12878_linking": (548, 0, 0)}
    jar = report.get("jar", {})
    require(jar.get("sha256", report.get("jar_sha256")) == build["jar_sha256"]
            and jar.get("bytes", report.get("jar_bytes")) == build["jar_bytes"]
            and report["paper"] == "P153" and report["doi"] == "10.1038/s41588-026-02695-8"
            and report["workflow_source_commit"] == COMMIT and report["study_source_commit"] == ANALYSIS
            and report["command"] == "gwas-e2g-benchmark pool --type curve" and report["counts_tolerance"] == "exact",
            "The P153 aggregate comparison comes from a different publication, source release or packaged JAR")
    checked = {}
    for selection in report["selections"]:
        key = selection["selection"]
        require(key in selections and key not in checked, "Unexpected or duplicated P153 curve selection")
        kind, size, checksum, components, pooled, methods = selections[key]
        counts_equal, counts_incomplete, only = recoverable[key]
        bonferroni = selection["only_adjusted_probability_needs_larger_family"]
        statistics_equal = selection["all_published_statistics_recovered_from_published_counts"]
        suffix = f"/{ANALYSIS}/3.Benchmarking/GWAS/{kind}_grained_analysis/enrichmentRecallCurves/{key}.values.tsv.gz"
        require(selection["source_url"].endswith(suffix) and selection["source_sha256"] == checksum and selection["source_bytes"] == size
                and selection["component_rows"] == components and selection["pooled_rows"] == pooled
                and len(set(selection["methods"])) == methods and set(selection["checked_fields"]) == fields | measures
                and selection["all_visible_counts_match_independent_sums"] is True and selection["pooled_only_keys"] == 0
                and selection["published_counts_recovered_from_visible_strata"] == counts_equal
                and selection["pooled_keys_with_different_component_counts"] == counts_incomplete and selection["component_only_keys"] == only
                and selection["visible_pool_keys"] == pooled + only
                and 0 <= selection["all_published_fields_recovered_from_visible_strata"] <= counts_equal
                and all(0 < x["published_methods"] < x["inferred_total_tests"] for x in selection["adjustment_families_at_affected_thresholds"].values())
                and statistics_equal + bonferroni == pooled and not selection["unexplained_differences"]
                and set(selection["max_abs_error_from_published_counts"]) == measures
                and all(math.isfinite(n) and n >= 0 for n in selection["max_abs_error_from_published_counts"].values()),
                "P153 publication row counts, fields or numerical reproduction differ: " + key)
        checked[key] = {"component_rows": components, "pooled_rows": pooled, "methods": methods,
                        "counts_recovered": counts_equal, "incomplete_visible_counts": counts_incomplete,
                        "component_only_keys": only, "statistics_recovered_from_published_counts": statistics_equal,
                        "larger_bonferroni_family_required": bonferroni}
    require(checked.keys() == selections.keys(), "Missing complete P153 publication curves")
    info = report["difference_table"]
    path = ROOT / DIR / "P153-POOL-DIFFERENCES.tsv"
    with path.open(encoding="utf-8", newline="") as stream:
        diff_counts = Counter(r["difference"] for r in csv.DictReader(stream, delimiter="\t"))
    require(sum(r["statistics_recovered_from_published_counts"] for r in checked.values()) == 2000
            and sum(r["larger_bonferroni_family_required"] for r in checked.values()) == 12
            and info["file"] == path.name and info["sha256"] == prior.digest(path.read_bytes()) and info["rows"] == sum(diff_counts.values())
            and diff_counts == {"published versus visible counts": 193, "component-only key": 10,
                                "Bonferroni family needs hidden methods": 12}, "Published discrepancy rows are missing or differ")
    return checked


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--stage", required=True, choices=("source", "qualified"))
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    if args.stage == "source":
        record = source_only(args.xml_cache, args.apply)
        print(f"Verified {record['reviewed_articles']} articles and the existing P153 source role.")
    else:
        pending = [n for n in ("BUILD.json", "ORIGINAL-COMPARISON.json", "ORIGINAL-POOLING.json", "RUNTIME.json", "P153-POOLED.json")
                   if not (ROOT / DIR / n).is_file()]
        if pending:
            parser.exit(3, "SKIPPED: Qualification needs " + ", ".join(pending) + ". Retain the existing catalog status until the comparisons pass.\n")
        previous, current = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, previous, current, args.apply)
        print(json.dumps(totals(), sort_keys=True))
