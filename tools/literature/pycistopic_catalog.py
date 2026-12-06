"""Audit pycisTopic study roles against the fixed 250-article corpus and update its qualified tool entry."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import cellprofiler_catalog as prior
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs, words
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "13121b5ac746c9190c6f274a61796565e703847f"
DIR = "docs/literature/pycistopic/"
SOURCE, REGISTRY = DIR + "SOURCE-ROLES.json", DIR + "REGISTRY.json"
NATIVE = "src/main/java/org/jlinalg/singlecell/TopicBinarization.java"
STATUS = "upstream-adapter-validated"
NOTICE = "pycistopic-accessibility-topics-notice"
PATTERN = re.compile(r"py[\s_-]*cis[\s_-]*topic", re.I)
ANCHORS = {"P008": (89, "685a26e0c55eabc0cf8d6338cb734c1c60a118959533dc71b3308c71e590b2cc"),
           "P094": (36, "675a8af666d1a78db1e76333c052aa2ad316fa17f8978b8d9c332f4f628d71f6")}
USES = {
    "P008": ("The authors pooled ATAC fragments by cell type, called pseudobulk MACS2 peaks in the pycisTopic workflow, "
             "constructed consensus peaks and fitted LDA models to accessibility. They evaluated the models, binarized "
             "region probabilities and combined the selected regions with differential accessibility results for motif analysis."),
    "P094": ("The authors fitted pycisTopic 2.0a0 models to facial-development ATAC metacells, binarized and annotated "
             "the topics by cell type, and used differential accessibility to identify candidate enhancers for SCENIC+."),
}

def digest(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, upstream=old["upstream"] + 1,
                missing_labels=old["missing_labels"] - 1)


def audit(cache, papers):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    matched = {}
    details = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(digest(raw) == paper["xml_sha256"], "Frozen XML changed for " + pid)
        article = ET.fromstring(raw)
        if not PATTERN.search(words(article)):
            continue
        hits = [p for p in paragraphs(article) if PATTERN.search(p["text"])]
        matched[pid] = [p["paragraph_index"] for p in hits]
        require(pid in ANCHORS and len(hits) == 1, "Unexpected study match for " + pid)
        evidence, = hits
        observation, = [t for t in paper["tools"] if t["tool_id"] == "pycistopic"]
        index, sha = ANCHORS[pid]
        require(evidence["paragraph_index"] == observation["evidence_paragraph_index"] == index
                and digest(evidence["text"].encode()) == observation["evidence_paragraph_sha256"] == sha,
                "Study attribution changed for " + pid)
        details[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                            primary=dict(paragraph_index=index, paragraph_sha256=sha, section=evidence["section"]),
                            version_reported_near_name=observation["version_reported_near_name"], use_summary=USES[pid])
    require(matched == {k: [v[0]] for k, v in ANCHORS.items()}, "pycisTopic study matches differ")
    return dict(verified_frozen_articles=len(papers), search_pattern=PATTERN.pattern,
                literal_full_document_and_body_matches=matched, roles={"pycistopic": details})


ENTRY = "src/main/java/org/jlinalg/cli/PyCisTopicCli.java"
COMMANDS = ["fit", "binarize", "binarize-upstream", "consensus"]
FITTING = DIR + "ORIGINAL-FITTING.json"
SCOPE = ("Fit candidate topic counts to a named sparse accessibility matrix with original pycisTopic 2.0a0 using "
         "MALLET or Ray/lda, inspect four model-selection statistics and export region and cell weights. Use "
         "native Java for Otsu, Yen, Li or top-rank binarization, or run original pycisTopic binarization and "
         "consensus peak calling with supplied peaks and genome references.")
ACTION = ("Supply matching peak coordinates, barcodes and model parameters. Install the documented Python runtime "
          "for original operations and MALLET for its backend. P008's historical full-cohort weights and "
          "P094's historical metacell fit inputs and weights are unavailable.")
SCOPES = {
    "P008": ("The two released tissue notebooks give candidate and selected topic counts and filtering settings. "
             "Detailed validation is retained on the authorized host. Historical full-cohort model weights were unavailable."),
    "P094": ("The article identifies version 2.0a0. The linked code and data records did not provide the original "
             "ordered metacell matrix, fitted topic weights, selected topic count or binarized memberships."),
}


def qualify_build(build, runtime):
    jar = build["jar_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", jar) and build["jar_bytes"] > 0, "Invalid packaged JAR")
    require(build["source_commit_pycistopic"] == runtime["pycistopic_commit"] == "dca4bb6bc03ae1fba651075334bb19324331e4e8"
            and runtime["pycistopic_version"] == "2.0a0" and runtime["mallet_version"] == "2.0.8"
            and runtime["python_distributions"]["lda"] == "3.0.0" and runtime["python_distributions"]["ray"] == "2.9.3"
            and build["runtime_distributed"] is False, "Original runtime provenance changed")
    require({ENTRY, NATIVE}.issubset(build["sha256_source"]), "Missing production source identity")
    for path, expected in build["sha256_source"].items():
        require(digest((ROOT / path).read_bytes()) == expected, "Source differs from packaged build: " + path)
    for name in ("cli/JLinAlgCli", "cli/PyCisTopicCli", "cli/PyCisTopicBinarizeCli",
                 "cli/PyCisTopicConsensusCli", "singlecell/TopicBinarization"):
        require("org/jlinalg/" + name + ".class" in build["sha256_packaged_class"], "Missing packaged class: " + name)
    scripts = {f"org/jlinalg/omics/pycistopic/{name}.py" for name in ("driver", "consensus")}
    require(set(build["sha256_packaged_resources"]) == scripts, "Packaged driver list changed")
    for name in scripts:
        require(build["sha256_source"]["src/main/resources/" + name] == build["sha256_packaged_resources"][name],
                "Packaged original driver differs: " + name)
    for suite, count in (("PyCisTopicCliTest", 6), ("PyCisTopicBinarizeCliTest", 4)):
        tests = build["junit"]["org.jlinalg.cli." + suite]
        require(tests["tests"] >= count and tests["errors"] == tests["failures"] == tests["skipped"] == 0,
                "Incomplete regression tests: " + suite)
    exits = {"command_help": 0, "missing_input": 3, "no_clobber": 2, "duplicate_topics": 2,
             "native_ntop_data": 0, "python_missing_package": 3, **{name + "_help": 0 for name in COMMANDS}}
    require(build["packaged_cli_exit_codes"] == exits, "Packaged CLI behavior differs")
    return jar


def qualify_originals(fit, native, upstream, consensus, jar):
    require(all(r["jar_sha256"] == jar for r in (fit, native, upstream, consensus)), "Original controls used a different JAR")
    require(set(fit["backends"]) == {"lda", "mallet"}, "Missing original fitting backend")
    expected = {"metrics": (2, 4), "region-2": (48, 2), "cell-2": (36, 2), "region-3": (48, 3), "cell-3": (36, 3)}
    for backend, row in fit["backends"].items():
        require(row["source_lineage_rows"] == row["input_regions"] == 50 and row["retained_regions"] == 48
                and row["cells"] == 36 and row["dropped_regions"] == ["chr1:900-950", "chr1:4900-4950"]
                and row["selected_topic_count"] == 3 and set(row["comparisons"]) == set(expected),
                "Backend dimensions or source lineage differ: " + backend)
        for stage, (rows, columns) in expected.items():
            result = row["comparisons"][stage]
            require(result["rows"] == rows and result["columns"] == columns and result["values"] == rows * columns
                    and result["max_abs_error"] == 0, "Original fit disagrees: " + backend + "/" + stage)
    cases = native["cases"]
    standard = {f"{axis}-{method}-{smooth}" for axis in ("region", "cell") for method in ("otsu", "yen", "li", "ntop")
                for smooth in (0, 1)}
    edges = {"ties-at-third-rank", "ntop-zero", "last-valid-rank", "otsu-11-bins", "yen-30-bins"}
    require(set(cases) == standard | edges and sum(r["matched_members"] for r in cases.values()) == 560,
            "Incomplete native membership comparison")
    for label, row in cases.items():
        require(len(row["topics"]) == 3 and sum(t["selected"] for t in row["topics"].values()) == row["matched_members"]
                and 0 <= row["max_score_error"] <= 1e-14 and 0 <= row["max_threshold_error"] <= 1e-14,
                "Native membership, scores or thresholds differ: " + label)
    cases = upstream["cases"]
    require(set(cases) == {"region-otsu", "region-yen", "region-ntop", "cell-li", "region-aucell", "cell-aucell"}
            and sum(r["matched_members"] for r in cases.values()) == 113
            and all(r["topics"] == 3 and r["max_score_error"] == 0 for r in cases.values()),
            "Incomplete original binarization comparison")
    require(consensus["group_peak_counts"] == [5, 5] and consensus["consensus_peaks"] == 5 and consensus["chromosomes"] == 2
            and consensus["all_columns_equal"] and consensus["blacklist_verified"] and consensus["input_files_preserved"],
            "Original consensus peaks differ")


def qualify_references(archive, lock):
    require(archive["status"] == "PASS_CREATE_ONLY_REFERENCE_BUNDLE_AND_FULL_EXACT_GENERATION_READBACK"
            and archive["bundle_prefix"] == lock["gcs_bundle_prefix"] and archive["metadata"] == lock["metadata"]
            and set(archive["files"]) == set(lock["files"])
            == {"hg38.chrom.sizes", "hg38-blacklist.v2.bed.gz", "hg38.chromAlias.txt", "p008.hg38.chrom.sizes"},
            "Genome reference bundle differs from lock")
    for filename, expected in lock["files"].items():
        entry = archive["files"][filename]
        require(all(entry[k] == expected[k] for k in ("source_url", "bytes", "sha256"))
                and entry["full_generation_readback_verified"]
                and entry["uri"] == archive["bundle_prefix"] + filename and entry["generation"].isdigit(),
                "Reference failed generation and checksum verification: " + filename)


def qualify():
    names = ("BUILD.json", "RUNTIME.json", "ORIGINAL-FITTING.json", "ORIGINAL-BINARIZATION.json",
             "ORIGINAL-UPSTREAM-BINARIZATION.json", "ORIGINAL-CONSENSUS.json", "P008-REFERENCE-GCS.json",
             "P008-REFERENCE-LOCK.json")
    blobs = {name: (ROOT / DIR / name).read_bytes() for name in names}
    build, runtime, fit, native, upstream, consensus, archive, lock = [json.loads(blobs[n]) for n in names]
    jar = qualify_build(build, runtime)
    qualify_originals(fit, native, upstream, consensus, jar)
    qualify_references(archive, lock)
    return jar, {name: digest(raw) for name, raw in blobs.items()}


def handover(raw, counts):
    title, summary, rest = raw.decode().split("\n\n", 2)
    for label, key in (("**{} tool families**", "scoped_families"), ("{} upstream integrations", "upstream"),
                       ("{} missing labels", "missing_labels")):
        old = label.format(prior.totals()[key])
        require(summary.count(old) == 1, "Predecessor count missing from handover: " + old)
        summary = summary.replace(old, label.format(counts[key]))
    old_registry = prior.REGISTRY.removeprefix("docs/literature/")
    require(summary.count(old_registry) == 1, "Predecessor registry missing from handover")
    summary = summary.replace(old_registry, REGISTRY.removeprefix("docs/literature/"))
    old_next = "For pycisTopic, start with the published human developmental chromatin-accessibility studies."
    blocks = rest.split("\n\n")
    require(sum(block.startswith(old_next) for block in blocks) == 1, "Missing predecessor pycisTopic queue entry")
    intro = ("pycisTopic supports model fitting, native and upstream binarization, and consensus peaks. The packaged "
             "commands were compared with original pycisTopic using both fitting backends, synthetic accessibility "
             "matrices and synthetic peaks. P008's detailed validation is retained on the authorized host. Its historical "
             "full-cohort weights and P094's original metacell fits were unavailable. [Commands and warnings](pycistopic/WORKFLOW.md) · "
             "[Study roles and public software comparisons](pycistopic/SOURCE-ROLES.json)")
    next_work = ("Prioritize the six nf-core uses. For P169, establish the published sample, cell-line and mark mapping "
                 "for nf-core/chipseq 1.2.1 and nf-core/atacseq 1.2.1, then compare the complete peak outputs from "
                 "matched colorectal cancer cell lines. This comparison is planned. [Study entries](omics-2023-2026/catalog.md)")
    return "\n\n".join([title, summary, intro, next_work, *(b for b in blocks if not b.startswith(old_next))]).encode()


def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    fields = [*META[:3], META[7]]
    papers, inventory, summary, ledger, registry = [json.loads(before[p]) for p in [*fields, prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census differs")
    source = audit(cache, papers)
    # Accept an existing source-only audit only when it reproduces from the frozen XML.
    if (ROOT / SOURCE).exists():
        before[SOURCE] = encode(source)
    jar, evidence = qualify()
    source.update(qualified_jar_sha256=jar, public_qualification_receipts_sha256=evidence)
    roles = source["roles"]["pycistopic"]
    for pid, role in roles.items():
        role.update(paper_specific_coverage=SCOPES[pid], historical_model_weights_available=False)
    roles["P008"].update(code_revision="6bf543f82433b792940b17acbe06b6acccdcf187",
                         code_url="https://github.com/ventolab/Human-ReproductiveTract-Development-Atlas/tree/6bf543f82433b792940b17acbe06b6acccdcf187",
                         archive_accession="E-MTAB-15479", notebook_candidate_counts=list(range(2, 51, 2)),
                         notebook_selected_topic_counts={"epithelium": 18, "mesenchyme": 24},
                         notebook_region_method="Otsu", notebook_cell_method="Li", notebook_cell_bins=100,
                         historical_whole_cohort_replayed=False)
    roles["P094"].update(code_doi="10.5281/zenodo.21825224", code_release="v1.0.1",
                         code_revision="ea1a5fcc81495d889c3d4252f62d658ce53df0b2",
                         code_url="https://github.com/AlekErickson/human_face_development/tree/ea1a5fcc81495d889c3d4252f62d658ce53df0b2",
                         data_doi="10.5061/dryad.7m0cfxq8t", dryad_version_id=443767, dryad_file_id=4779127,
                         code_inventory_files_verified=110, public_archive_scope="Sample-level feature matrices and fragments",
                         historical_topic_fit_replayed=False,
                         runtime_status="SKIPPED_MISSING_ORIGINAL_INPUTS")
    item, = [r for r in inventory if r["id"] == "pycistopic"]
    definition, = [r for r in registry if r["id"] == "pycistopic"]
    require(item["implementation_status"] == definition["current_coverage"] == "missing" and set(item["papers"]) == set(roles),
            "Predecessor pycisTopic coverage or source membership differs")
    definition.update(current_coverage=STATUS, existing_source=ENTRY, coverage_note=SCOPE)
    item.update(definition, implementation_status=STATUS, implementation_source=ENTRY, implementation_scope=SCOPE,
                validation_note=ACTION, source_role_qualification=SOURCE, current_documentation=DIR + "WORKFLOW.md",
                current_qualification=FITTING, public_CLI_available=True, global_CLI_dispatch_available=True,
                public_commands=["pycistopic " + command for command in COMMANDS], native_binarization_source=NATIVE,
                new_scoped_integration_credit=1, new_native_family_credit=0, new_upstream_family_credit=1)
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        observation, = [entry for entry in paper["tools"] if entry["tool_id"] == "pycistopic"]
        review, = [entry for entry in ledger["reviews"] if entry["tool_id"] == "pycistopic" and entry["doi"] == paper["doi"]]
        require(review["evidence_paragraph_sha256"] == observation["evidence_paragraph_sha256"] == ANCHORS[pid][1],
                "Ledger and article evidence differ: " + pid)
        for row in (observation, review):
            row.update(use_summary=USES[pid], implementation_scope_note=SCOPES[pid],
                       source_role_qualification=dict(record=SOURCE, attribution="individually reviewed primary study"),
                       historical_model_weights_available=False, current_implementation_qualification=SOURCE)
    counts = totals()
    statuses = Counter(entry["implementation_status"] for entry in inventory)
    summary.update(implementation_status_counts=dict(statuses), current_effective_registry=REGISTRY,
                   pycistopic_source_roles=SOURCE, pycistopic_qualification=FITTING)
    summary["integration_family_counts"].update(scoped=counts["scoped_families"], upstream=counts["upstream"],
        including_existing_adapters=counts["scoped_families"] + statuses["existing-adapter"])
    require(validate(papers, inventory, summary, ledger, registry) == counts, "Updated census differs")
    after = {p: encode(content) for p, content in zip([*fields, REGISTRY], [papers, inventory, summary, ledger, registry])}
    after[SOURCE] = encode(source)
    desc = (f"250 papers · {counts['named_labels']} named tools · {counts['scoped_families']} validated families "
            f"({counts['native']} native, {counts['upstream']} upstream) · {counts['reviewed_uses']:,} of "
            f"{counts['observations']:,} uses reviewed · {counts['missing_labels']} missing labels")
    notice = ("pycisTopic accessibility models and consensus peaks", desc, SCOPE, ACTION, "literature/pycistopic/WORKFLOW.md",
              NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    after[HANDOVER] = handover(before[HANDOVER], counts)
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    previous, current = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, previous, current, args.apply)
    print(json.dumps(totals(), sort_keys=True))
