"""Replay the upstream eCAVIAR qualification and its two distinct paper roles."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import muscat_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "3dd16013fdd75734ae854f2f9502b42bc98d06d5"
DIR = "docs/literature/ecaviar/"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "ORIGINAL-VS-PACKAGED.json"
SOURCE = "docs/literature/gwas-study-roles/SOURCE-ROLES.json"
SCOPE = ("Run original eCAVIAR for two traits with variant-aligned signed Z scores and LD matrices. "
         "The command preserves the original posterior, credible-set and CLPP files and reports "
         "indefinite LD and non-unit probability histograms.")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, upstream=old["upstream"] + 1,
                missing_labels=old["missing_labels"] - 1)


def verify_controls():
    record = read(ROOT / QUAL)
    runtime = read(ROOT / (DIR + "ORIGINAL-RUNTIME.json"))
    require(record["source_commit"] == runtime["source_commit"] == "135b58baffac92b5e9b45f8db78315a9b4d713bc"
            and record["executable_sha256"] == runtime["executable_sha256"], "Original runtime changed")
    cases = record["cases"]
    sizes = {"source-c2": 75, "source-c3": 75, "transformed-c2": 75, "positive-c2": 15}
    require(cases.keys() == sizes.keys(), "Qualification case membership differs")
    for name, count in sizes.items():
        case = cases[name]
        require(case["checked_variant_rows"] == count and case["originals_byte_identical"] == len(case["raw_outputs"]) == 9,
                "Original outputs differ in " + name)
    require(0.75 < cases["source-c2"]["histogram_sums"][0] < 0.76 and
            cases["source-c3"]["histogram_sums"][0] < 0.001, "Original LD warning changed")
    bad = record["deliberate_allele_mismatch"]
    require(bad["exit_code"] == 2 and not bad["scientific_results_emitted"], "Allele mismatch accepted")
    independent = read(ROOT / (DIR + "POSITIVE-LD-CONTROL.json"))
    require(independent["independently_agrees_at_printed_precision"] and independent["enumerated_configurations"] == 121
            and independent["max_abs_CLPP_error"] < 6e-9, "Independent causal enumeration differs")
    study = read(ROOT / (DIR + "P183-SOURCE.json"))
    require(study["maximum_causal_variants"] == 2 and study["minimum_intersecting_variants"] == 10
            and len(study["figure_s6_category_counts"]) == 4, "Brain study settings differ")


def transition(cache):
    verify_controls()
    before = {path: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)
              for path in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[path]) for path in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor differs")
    definition = next(t for t in registry if t["id"] == "ecaviar")
    tool = next(t for t in tools if t["id"] == "ecaviar")
    require(tool["implementation_status"] == definition["current_coverage"] == "missing"
            and tool["native_component_papers"] == ["P181"], "Existing eCAVIAR scope changed")
    source = read(ROOT / SOURCE)
    roles = source["roles"]["ecaviar"]
    verify_roles(papers, cache, dict(checked_papers=source["checked_papers"], roles={"ecaviar": roles}),
                 {"ecaviar": re.compile(definition["pattern"], re.I)})
    require(set(roles) == set(tool["papers"]) == {"P181", "P183"}, "Study membership differs")

    scope = dict(P181="The native coloc-clpp operation sums shared credible-set posterior products for this study.",
                 P183="The original eCAVIAR adapter supports two causal variants and aligned signed LD. "
                      "The study used hg19 variants, at least ten per locus, and 10,000 UK Biobank participants for LD. "
                      "A historical fit requires the original pair-specific inputs.")
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        use = next(v for v in paper["tools"] if v["tool_id"] == "ecaviar")
        review = next(v for v in ledger["reviews"] if v["pmcid"] == paper["pmcid"] and v["tool_id"] == "ecaviar")
        anchor = next(v for v in roles[pid]["named_paragraphs"] if v["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(review["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Review anchor changed")
        for row in (use, review):
            row["implementation_scope_note"] = scope[pid]
            if pid == "P183":
                row["additional_study_evidence"] = DIR + "P183-SOURCE.json"
        rendered[pid] = dict(roles[pid], primary=anchor, scope=scope[pid])

    entry = "src/main/java/org/jlinalg/cli/EcaviarCli.java"
    definition.update(current_coverage="upstream-adapter-validated", existing_source=entry, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=entry,
                current_documentation="docs/ecaviar.md", current_qualification=QUAL, implementation_scope=SCOPE,
                pending_original_software_papers=[], historical_replay_pending=["P183"], public_CLI_available=True,
                global_CLI_dispatch_available=True, new_scoped_integration_credit=1, new_upstream_family_credit=1,
                new_native_family_credit=0, validation_note="Four original program comparisons and independent enumeration on positive-definite LD.")
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, ecaviar_qualification=QUAL,
                   implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
        upstream=expected["upstream"], including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "eCAVIAR census differs")
    after = {p: encode(v) for p, v in zip([*keys, REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("Multicausal colocalization with eCAVIAR",
              f"{expected['papers']} papers · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} "
              f"reviewed observations · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              SCOPE, "Align effect alleles and signed LD. Inspect the original probability masses and LD warnings "
              "before interpreting a locus. Use the study's specific LD and trait pairs for a P183 replay.",
              "ecaviar.md", "ecaviar-multicausal-notice", "muscat-source-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    old, new = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
