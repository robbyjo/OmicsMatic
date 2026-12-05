"""Credit the tested native UCSC bigWigToWig operations in the frozen paper catalog."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import nucleosome_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import paragraphs, update_checksums
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "4baa0b3153549ebfca2d686476b00445ef78257c"
DIR = "docs/literature/bigwigtowig/"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "P013-RESULTS.json"
SOURCE = previous.SOURCE
TOOL = "ucsc-bigwigtowig"
SCOPE = ("Convert a local full-resolution BigWig v4 to UCSC WIG text in Java. Whole tracks and "
         "selected intervals retain the original bedGraph, variableStep or fixedStep representation.")
ACTION = ("Use the original normalized BigWig for a conversion comparison. Reproducing peak enrichment "
          "also requires the original peak intervals, BED conversion and density aggregation.")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, native=old["native"] + 1,
                missing_labels=old["missing_labels"] - 1)


def controls():
    study = read(ROOT / QUAL)
    benchmark = read(ROOT / "docs/literature/bigwig_original/ORIGINAL-VS-NATIVE.json")
    independent = read(ROOT / "docs/literature/bigwig_original/INDEPENDENT-SIGNALS.json")
    build = read(ROOT / (DIR + "NATIVE-BUILD.json"))
    track = read(ROOT / (DIR + "P013-REFERENCE-GCS.json"))["objects"][0]
    require(study["source_sha256"] == track["sha256"] and track["full_generation_readback_verified"]
            and track["generation"].isdecimal(), "Original signal track differs")
    require(build["passed_tests"] == 56 and study["jar_sha256"] == benchmark["native_jar_sha256"], "Build differs")
    require(benchmark["distinct_native_commands"] == 34 and benchmark["byte_identical_original_comparisons"] == 55,
            "Original conversion controls differ")
    require(independent["comparisons"]["heart"]["records_matching_all_four_fields"] == 722649, "Human track differs")
    census = study["census"]
    require(study["exact_three_way_text_match"] and set(study["output_sha256"].values()) == {census["sha256"]}
            and census["sections"] == 16028 and len(census["chromosomes"]) == 35
            and census["intervals"] == sum(r["intervals"] for r in census["chromosomes"].values()) == 43672117
            and census["bytes"] == 1380989016, "Whole study-track comparison differs")


def transition(cache):
    controls()
    before = {name: subprocess.check_output(["git", "show", BASE + ":" + name], cwd=ROOT)
              for name in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor differs")
    tool = next(t for t in tools if t["id"] == TOOL)
    definition = next(t for t in registry if t["id"] == TOOL)
    require(tool["papers"] == ["P013"] and tool["implementation_status"] == definition["current_coverage"] == "missing",
            "Converter was already credited or its papers changed")
    paper = next(p for p in papers if p["paper_id"] == "P013")
    record = read(ROOT / SOURCE)["roles"][TOOL]["P013"]
    raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
    require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Original paper differs")
    anchors = []
    for row in paragraphs(ET.fromstring(raw)):
        match = re.search(definition["pattern"], row["match_text"], re.I)
        if match:
            anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                matched_text=match[0], paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest()))
    require(anchors == record["named_paragraphs"], "Recorded primary paper passages differ")
    use = next(u for u in paper["tools"] if u["tool_id"] == TOOL)
    review = next(r for r in ledger["reviews"] if r["pmcid"] == paper["pmcid"] and r["tool_id"] == TOOL)
    primary = next(a for a in anchors if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
    require(review["evidence_paragraph_sha256"] == primary["paragraph_sha256"], "Paper review differs")
    note = "The native converter matched both UCSC editions for the complete public baseline MEF signal track."
    for row in (use, review):
        row.update(implementation_scope_note=note, additional_study_evidence=QUAL)
    entry = "src/main/java/org/jlinalg/cli/BigWigToWigCli.java"
    definition.update(current_coverage="native-subset-validated", existing_source=entry, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_scope=SCOPE,
                implementation_source=entry, current_documentation=DIR + "NATIVE.md", current_qualification=QUAL,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                public_CLI_available=True, global_CLI_dispatch_available=True, validation_note=note)
    counts = Counter(t["implementation_status"] for t in tools)
    expected = totals()
    summary.update(current_effective_registry=REGISTRY, bigwigtowig_qualification=QUAL, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
        upstream=expected["upstream"], including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated converter counts differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("Native BigWig to WIG conversion",
              f"{expected['papers']} papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} paper–tool observations reviewed · {expected['pending_uses']} pending · "
              f"{expected['missing_labels']} missing tool labels", note, ACTION,
              "literature/bigwigtowig/P013.md", "bigwigtowig-native-notice", previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary,
                 [(tool, {"P013": dict(record, primary=primary, scope=note)})], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
