"""Qualify Broad GTEx RSEM aggregation and eQTL expression preparation against the fixed article corpus."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import yak_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "1dde61ab795712298f946f2fae25432092bd2228"
DIR = "docs/literature/gtex-pipeline/"
SOURCE, SCOPE, REGISTRY = [DIR + s for s in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
GUIDE, ENTRY = "literature/gtex-pipeline/WORKFLOW.md", "src/main/java/org/jlinalg/cli/GtexPipelineCli.java"
NOTICE, TOOL = "gtex-expression-notice", "gtex-pipeline"
NATIVE = ["gtex-pipeline aggregate-rsem", "gtex-pipeline prepare-expression"]
UPSTREAM = [s + "-original" for s in NATIVE]
COMMANDS = NATIVE + UPSTREAM
EVIDENCE = ["BUILD.json", "RUNTIME.json", "REFERENCES.json", "SOURCE-ROLES.json", "ORIGINAL-COMPARISON.json",
            "STUDY-REFERENCES.json", "STUDY-COMPARISON.json", "ORIGINAL-INITIAL.json", "ORIGINAL-FLOAT32.json", "ORIGINAL-NUMERICS.json", "LOG2-QUALIFICATION.json"]
DETAIL = ("Native Java aggregates RSEM gene or isoform abundance by sample and prepares eQTL expression phenotypes "
          "using Broad’s TPM and read-count thresholds, TMM or quantile normalization, row-wise inverse-normal scores and "
          "the transcription start sites of annotated transcripts. Outputs include tabular RSEM abundance, indexed BED phenotypes and Parquet. "
          "Both operations can also run the pinned original Broad scripts.")
ACTION = ("SKIP3 indicates a missing input, Python or a required upstream dependency. Supply matching expression files, a GTF and the "
          "sample-to-participant lookup. For original BED output install bgzip and tabix. For FAIL2 check gene and sample identifiers, "
          "column types and formats, then retry in a new output directory. Inspect empty or undefined phenotypes before QTL analysis. For genes at the same TSS, compare outputs by gene and coordinates or use prepare-expression-original to reproduce the tested Python ordering.")
METHODS = {
    "P157": ("Filtered low-expression whole-blood genes and used TMM normalization after study-specific sample QC. "
             "Adapted the separate splicing workflow by omitting GTEx WASP and z-score filters.",
             "Whole-blood eQTL expression preparation and modified sQTL processing"),
    "P182": ("Used the Broad aggregate_rsem_results.py script to combine gene-level RSEM expected counts from cartilage samples.",
             "Aggregation of gene-level RSEM counts in osteoarthritis cartilage")
}
PAPER_NOTES = {
    "P157": "The primary comparison checks 20,304 genes across 1,019 samples, with 20,248 TSSs supported by published cis results. Native ordering differs within two coincident TSS groups. Use gene and coordinate keys for comparison. The original normalized matrix was unavailable.",
    "P182": "The paper linked Broad’s gene-level aggregation script on its default branch. The original notebook exposes 120 expected counts from six genes and 20 samples; the complete RSEM sample results were unavailable."
}
STUDY_NOTE = ("P157’s public whole-blood counts and TPMs support a 20,304-gene comparison across 1,019 samples. Native ordering differs in two pairs of genes sharing a TSS; compare by gene and coordinates. "
              "P182 used the Broad RSEM count aggregation script on cartilage. Its public notebook shows 120 expected counts from six genes and 20 samples. "
              "The full historical cartilage input and historical normalized blood matrix remain unavailable.")
PRIORITY = ("**Prioritize MAPS loop calling next.** P003 used 10-kb bins and the default MAPS settings. P046 used H3K4me3 PLAC-seq at "
            "2-kb resolution with a 2-Mb range. Compare AND/XOR anchor classes, expected contacts, adjusted significance and clustered loop coordinates "
            "with the original caller on the published validation data, then compare against each available study call set at its reported resolution. "
            "The HuMingLab source is GPL-3.0. MaxQuant remains skipped pending a licensed archive. "
            "[P003](https://doi.org/10.1038/s41586-025-09890-3) · [P046](https://doi.org/10.1038/s41586-026-10987-6) · "
            "[MAPS source](https://github.com/HuMingLab/MAPS/tree/0dfac91b74f465f49b130ef3007de1857d62ba66) · "
            "[Original validation data](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE119663)")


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
    from gtex_pipeline.study_sources import audit
    verify_fixed_cohort(ROOT, ROOT / DATA, json.loads(baseline(META[0])))
    s = audit(cache)
    require(s == read("SOURCE-ROLES.json") and s["frozen_catalog_commit"] == BASE and s["articles_checked"] == 250
            and set(s["applied"]) == {"P157","P182"} and set(s["contextual"]) == {"P183"} and not s["reference_matches"],
            "Expected both applied Broad GTEx roles and the separate P183 annotation context")
    positions = {pid: [x["index"] for x in r["paragraphs"]] for pid,r in {**s["applied"], **s["contextual"]}.items()}
    require(positions == {"P157":[42,44,71,79], "P182":[12], "P183":[25]}, "Changed article paragraphs or role assignments")
    return s


SOURCE_COMMIT = "4c1e416fb6ba1ca172f13e447ce65621f6f31e30"
PRODUCER = "f952bb6e46866b6deb9f864cb2fa38333ab34bcdc558ee6c63e15335a3bc3ef9"
BROAD = "728ea22d24361cf659e10dd0ff71e2faecbeab03"
PYQTL = "4f731a0514df6704ba44834e33b80a38edbb2d48"
SCRIPTS = {"rnaseq/src/aggregate_rsem_results.py":"a457d4dd2b5d3e459902a0b27e7b4a0534ba6e540c778f373995cdf17e824e67",
           "qtl/src/eqtl_prepare_expression.py":"38ae4fadb2c1b10d8ea9ee0f878c77ff99e5efe0cc3d626ee6e5c082a22c3f65"}


def check_runtime():
    runtime = read("RUNTIME.json")
    require(runtime["status"] == "PASS" and runtime["broad_commit"] == BROAD and runtime["pyqtl_commit"] == PYQTL
            and runtime["broad_license"] == "BSD-3-Clause" and all(runtime["broad_files"][k] == v for k,v in SCRIPTS.items())
            and runtime["core_packages"] == dict(qtl="0.1.10",pandas="2.2.3",numpy="1.26.4",scipy="1.13.1",pyarrow="17.0.0",tables="3.10.1"),
            "Pinned original Broad scripts, pyQTL or numerical dependencies changed")
    require(runtime["linux_wheel_count"] == 44 and sha((ROOT/DIR/"requirements-linux-x86_64.txt").read_bytes()) == runtime["linux_wheel_lock_sha256"],
            "The tested Python environment cannot be reconstructed from the pinned hashes")
    return {"broad_commit":BROAD,"original_scripts":SCRIPTS,"pyqtl_commit":PYQTL,"python_packages":runtime["core_packages"]}


def original_comparison(record, producer):
    require(record["status"] == "PASS" and record["jar_sha256"] == producer and record["absolute_tolerance"] <= 2e-12,
            "Both normal entry points must pass against the original versions on this producer")
    historic = record["historical"]
    require((historic["rows"],historic["participants"],historic["values"],historic["equal_values"]) == (24807,73,1810911,1810911)
            and historic["ordered_axes_equal"] and historic["pass_values"], "The independent GTEx v8 release comparison failed")
    cases = {r["case"]:r for r in record["aggregates"]}
    expected = {"encode-"+tier+"-"+fmt for tier in ("genes","isoforms") for fmt in ("text","parquet")}
    require(set(cases) == expected and len(record["aggregates"]) == 4, "Missing original gene/isoform aggregation or format")
    for name,r in cases.items():
        require(len(r["files"]) == (3 if "-genes-" in name else 4),"Incomplete original abundance columns")
        for f in r["files"]:
            for method in ("adapter","native"):
                c=f[method]
                require(c["passed"] and c["rows"] > 1000 and (c["decompressed_byte_equal"] if r["format"]=="text"
                        else c["pass_values"] and c["max_abs_error"]==0 and c["pandas_index_equal"] and c["arrow_fields_equal"]
                        and c["pandas_dtypes_equal"] and c["equal_columns"] and c["annotations_equal"]),
                        "Changed original abundance table, index or numeric content")
    expressions = {r["case"]:r for r in record["expressions"]}
    require(set(expressions) == {"kidney-tmm","kidney-qn","kidney-tmm-parquet","kidney-qn-subset","kidney-tmm-subset"}
            and len(record["expressions"])==5,"Missing complete/selected original expression paths")
    for r in expressions.values():
        require(len(r["files"])==1, "Expected a complete phenotype table for each original run")
        for method in ("adapter","native"):
            c=r["files"][0][method]
            require(c["passed"] and c["ordered_tss_gene_sample_axes_equal"] and c["pass_values"] and c["rows"]>0 and c["values"]>0
                    and (c["complete_tabix_readback"] if r["format"]=="text" else c["pandas_index_equal"] and c["arrow_fields_equal"] and c["pandas_dtypes_equal"]),
                    "Original normalized phenotypes, coordinates, index or physical types differ")
    edges = record["edge_cases"]
    require(len(edges)>=10 and {r["expected_success"] for r in edges} == {True,False}
            and all(r[m]["passed"] for r in edges for m in ("adapter","native")), "Source edge cases or expected failures do not agree")
    rsem_edges = record["rsem_edge_cases"]
    require(len(rsem_edges)==7 and sum(r["original_exit"]==0 for r in rsem_edges)==4 and
            all(r[m]["passed"] for r in rsem_edges for m in ("adapter","native")), "RSEM grouping and index edge outcomes changed")
    return {"source_aggregation_cases":len(cases),"abundance_files_compared":sum(len(r["files"]) for r in cases.values()),
            "source_expression_cases":len(expressions),"expression_edge_cases":len(edges),"rsem_edge_cases":len(rsem_edges),"kidney_cortex":historic}


def check_build(build):
    require(build["status"] == "PASS" and build["upstream_commit"] == BROAD and build["github_actions_used"] is False
            and build["source_commit"] == SOURCE_COMMIT and build["jar_sha256"] == PRODUCER and build["jar_bytes"] == 250521676,
            "The Broad workflow needs local packaged validation")
    n = build["tests"]
    require(n["org.jlinalg.cli.GtexPrepareExpressionTest"]>=11 and n["org.jlinalg.cli.GtexAggregateTest"]>=5, "Missing native method regression tests")
    cases = {k:v["exit"] for k,v in build["windows_packaged_cases"].items()}
    expected = {"aggregate-native":0,"aggregate-parquet":0,"missing-aggregate-runtime":3,"missing-input-list":3,
                "duplicate-hdf-columns":2,"isoform-pct":0,"expression-tmm":0,"expression-qn":0,"expression-parquet":0,
                "empty-selection":0,"missing-preparation-runtime":3,"incomplete-mapping":2}
    require(all(cases.get(k)==v for k,v in expected.items()), "Missing a full normal-entry success, diagnostic or dependency outcome")
    source = build["source_commit"]
    base = "src/main/java/org/jlinalg/cli/"
    files = [base+n+".java" for n in ("GtexAggregate","GtexParquet","GtexPipelineCli","GtexPrepareExpression","GtexPrepMatrix","GtexPrepNormalization","GtexNumpyLog2","JLinAlgCli")]
    files.extend("src/main/resources/org/jlinalg/omics/gtex-pipeline/"+n.split("/")[-1] for n in SCRIPTS)
    files.extend("src/main/resources/META-INF/licenses/"+n+".txt" for n in ("gtex-pipeline","pyqtl","gtex-numpy-svml"))
    files.extend("src/test/java/org/jlinalg/cli/"+n+".java" for n in ("GtexPrepareExpressionTest","GtexAggregateTest"))
    files += ["tools/literature/gtex_pipeline/qualify_package.py","tools/literature/gtex_pipeline/verify_log2.py",DIR+"WORKFLOW.md"]
    hashes={f:sha(subprocess.check_output(["git","cat-file","blob",source+":"+f],cwd=ROOT)) for f in files}
    require(hashes == build["sources"] and build["linux_transfer_sha256"] == PRODUCER, "The published Git tree, build sources or remote JAR differ")
    for k,v in SCRIPTS.items():
        require(hashes["src/main/resources/org/jlinalg/omics/gtex-pipeline/"+k.split("/")[-1]] == v, "Packaged source differs from Broad")
    return hashes


def check_studies(record,producer):
    require(record["status"]=="PASS" and record["jar_sha256"]==producer, "Authentic paper inputs must run under the qualified JAR")
    p,h = record["P157"],record["P182"]
    primary = p["primary"]
    literal = p["literal_feature_labels"]
    require(primary["genes"]==20304 and primary["samples"]==1019 and literal["genes"]==20329 and literal["samples"]==1019
            and p["released_cis_rows"]==22415485 and p["historical_normalized_matrix_available"] is False,
            "Unexpected P157 cohort, input-label sensitivity or historical-phenotype claim")
    for result, prefix, pairs in ((primary, "", 2), (literal, "literal-", 5)):
        expected = result["genes"] * result["samples"]
        for command in ("prepare-expression", "prepare-expression-original"):
            row = result["runs"][prefix + command]
            require(row["sample_columns_equal"] and row["over_tolerance"] == 0 and row["values"] == expected
                    and row["max_absolute_difference"] <= row["tolerance"] <= 1e-10,
                    "Native and original P157 expression must agree at every gene, coordinate, occurrence and sample")
            groups = 0 if command.endswith("-original") else pairs
            order = row["order"]
            require(row["ordered_keys_equal"] == (groups == 0) and order["changed_positions"] == 2 * groups
                    and order["affected_tied_coordinate_groups"] == groups and order["all_mismatches_at_identical_chr_start_end"]
                    and order["affected_group_sizes"] == ({"2":groups} if groups else {}),
                    "Expected order differences only in documented pairs of genes at identical TSSs")
    earlier = {row["jar_sha256"]:row for row in record["earlier_producers"]}
    previous = earlier["5f30038b37488b27193308fb3a5f30af7709fe3bf7a2409255302e79c2016da4"]
    require(len(earlier) >= 2 and previous["primary_native"]["over_tolerance"] == previous["literal_native"]["over_tolerance"] == 2126,
            "Preserve the previous producer's whole-blood rank differences")
    oracle = primary["R_using_original_pyqtl_factors"]
    independent = primary["independent_R"]
    require(oracle["values"] == 20689776 and oracle["over_tolerance"] == 0 and oracle["max_absolute_difference"] <= oracle["tolerance"] <= 1e-10,
            "Independent R rank calculations using the pinned pyQTL factors must reproduce the direct workflow")
    require(independent["values"] == 20689776 and independent["over_tolerance"] == 185537
            and 0.0955 < independent["max_absolute_difference"] < 0.0956,
            "Preserve the observed sensitivity to independently estimated edgeR library factors")
    model = p["reported_coordinates"]
    require(model["common_genes"]==model["released_genes"]==model["exact_reported_chromosome_and_TSS"]==20248 and
            p["model_comparisons"]["collapse-only"]["exact_reported_chromosome_and_TSS"]==20248, "Gene model must recover all released cis TSSs")
    require((h["excerpt_genes"],h["excerpt_samples"],h["excerpt_values"])==(6,20,120) and h["all_source_rsem_files_available"] is False
            and set(h["excerpt_aggregation"])=={"original","aggregate-rsem","aggregate-rsem-original"}
            and all(r["all_displayed_counts_equal"] and r["text_byte_identical_to_direct"] for r in h["excerpt_aggregation"].values()),
            "Require all observed counts from the P182 notebook with explicit raw-input scope")
    cross = h["publication_crosscheck"]
    require(cross["unique_genes"]==16993 and cross["ordered_equal_cells"]==256275 and cross["table_rows"]==17085
            and cross["fields"]==15 and cross["cell_discrepancies"]==0,"Publisher and public portal downstream tables differ")
    return {"P157":{"participants":1019,"normalized_genes":20304,"independent_expression_values":oracle["values"],
                    "released_cis_results":p["released_cis_rows"],"recovered_gene_TSSs":20248,
                    "literal_label_sensitivity_rows":literal["genes"],"historical_normalized_matrix_available":False,
                    "native_order_primary":primary["runs"]["prepare-expression"]["order"],
                    "native_order_literal":literal["runs"]["literal-prepare-expression"]["order"],
                    "R_with_pyqtl_factors_maximum_absolute_difference":oracle["max_absolute_difference"],
                    "R_with_edgeR_factors_values_above_tolerance":independent["over_tolerance"],
                    "R_with_edgeR_factors_maximum_absolute_difference":independent["max_absolute_difference"]},
            "P182":{"notebook_abundances":120,"genes":6,"samples":20,"historical_all_rsem_files_available":False,
                    "independent_downstream_table_values":cross["ordered_equal_cells"],"downstream_unique_genes":cross["unique_genes"]}}



def qualify():
    b=read("BUILD.json")
    producer=b["jar_sha256"]
    sources=check_build(b)
    runtime=check_runtime()
    original=original_comparison(read("ORIGINAL-COMPARISON.json"),producer)
    floats = read("ORIGINAL-FLOAT32.json")
    require(floats["status"] == "PASS" and floats["jar_sha256"] == producer
            and floats["selection"]["matrix_genes"] == 56200 and floats["selection"]["historical_participants"] == 73,
            "Full original float32 input and same-producer checks are required")
    for operation in ("native", "adapter"):
        result = floats[operation]
        require(result["passed"] and (result["rows"], result["columns"], result["values"]) == (24807,77,1810911)
                and result["ordered_tss_gene_sample_axes_equal"] and result["pandas_index_equal"] and result["arrow_fields_equal"]
                and result["pandas_dtypes_equal"] and result["pass_values"] and result["same_nonfinite_locations"],
                "Original float32 Parquet output values, row order or dtypes changed")
    original["complete_float32_expression_values"] = floats["native"]["values"]
    log = read("LOG2-QUALIFICATION.json")
    require(log["status"] == "PASS" and log["jar_sha256"] == producer and log["numpy"] == "1.26.4"
            and log["cpu_dispatch"] == "AVX512_SKX" and log["binary64_values"] == 1446608 and log["binary32_values"] == 9638608
            and log["binary64_bit_mismatches"] == log["binary32_bit_mismatches"] == log["bit_mismatches"] == 0,
            "The packaged binary32 and binary64 logarithms must match their pinned NumPy implementations bit for bit")
    original["numpy_float_logarithms_compared"] = {"binary32":log["binary32_values"], "binary64":log["binary64_values"]}
    numerics = read("ORIGINAL-NUMERICS.json")
    require(numerics["status"] == "PASS" and numerics["operations"]["default"]["shape"] == [20329,1019]
            and numerics["operations"]["default"]["oracle_vs_qtl_max_abs"] == 0
            and numerics["libraries_with_different_original_mask_across_cpu_modes"] == 2,
            "The measured CPU-dispatch sensitivity of the original NumPy implementation must be preserved")
    studies=check_studies(read("STUDY-COMPARISON.json"),producer)
    refs=read("REFERENCES.json")
    sr=read("STUDY-REFERENCES.json")
    require(refs["status"]=="PASS" and len(refs["objects"])==11, "Expected all original software and matrix references")
    require(len(sr["objects"])==10 and sr["total_bytes"]==sum(r["bytes"] for r in sr["objects"])==1745537786,
            "Missing the source-specific reference generations or study recovery bytes")
    first=read("ORIGINAL-INITIAL.json")
    require(first["status"]=="SUPERSEDED" and first["producer_sha256"]!=producer and first["affected_genes"]==7 and
            first["values_different_above_2e_12"]==14, "Preserve the initial full-data discrepancy")
    for records in (refs["objects"], sr["objects"]):
        prior.verify_references(records)
    require(all((ROOT/DIR/n).is_file() for n in ("PAPERS.md","WORKFLOW.md")), "Missing scientific and command guidance")
    return dict(jar_sha256=producer,jar_bytes=b["jar_bytes"],source_commit=b["source_commit"],source_sha256=sources,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,original_runtime=runtime,
                original_scopes=original,paper_comparisons=studies,reference_objects=len(refs["objects"]),study_reference_objects=len(sr["objects"]),
                evidence_sha256={n:sha((ROOT/DIR/n).read_bytes()) for n in EVIDENCE})


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize the GTEx RNA-seq and QTL pipelines next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + STUDY_NOTE + " " + ACTION + " [Commands](gtex-pipeline/WORKFLOW.md) · [Study evidence](gtex-pipeline/PAPERS.md)"
    return "\n\n".join([heading, intro, note, PRIORITY, *(s for s in sections if not s.startswith(old_priority))]).encode()


def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    roles = source_record(cache)["applied"]
    gate = qualify()
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing",
            "Prior GTEx labels or family count changed")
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
            qualification = dict(record=SOURCE, original_comparison=DIR + "ORIGINAL-COMPARISON.json", study_comparison=DIR + "STUDY-COMPARISON.json")
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(use_summary=METHODS[pid][0], analysis_role=METHODS[pid][1], implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, native_commands=NATIVE, upstream_commands=UPSTREAM, public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, gtex_pipeline_scope=SCOPE, implementation_status_counts=dict(statuses))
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
    def without_gtex(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_gtex(papers) == without_gtex(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("GTEx expression aggregation and QTL phenotype preparation", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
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
        parser.exit(3, "SKIP3. Missing public GTEx evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 sources, two applied GTEx workflows and one annotation-context mention.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
