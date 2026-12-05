"""Qualify original LAVA and its native hotspot summary as one family."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import ecaviar_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "643c81cdf8cb8851e912495eb0362f0a97b858d9"
DIR = "docs/literature/lava/"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "ORIGINAL-VS-PACKAGED.json"
SOURCE = previous.SOURCE
SCOPE = ("Estimate local SNP heritability and bivariate genetic correlations using LAVA 0.1.0 from "
         "signed GWAS statistics, reference genotypes, loci and sample overlap. The native hotspot "
         "command ranks supplied loci by the number of significant trait pairs.")


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"] + 1, upstream=old["upstream"] + 1,
                missing_labels=old["missing_labels"] - 1)


def verify_controls():
    result = read(ROOT / QUAL)
    vignette = read(ROOT / (DIR + "RELEASED-VIGNETTE.json"))
    study = read(ROOT / (DIR + "P035-HOTSPOTS.json"))
    require(result["version"] == vignette["version"] == "0.1.0" and
            result["commit"] == vignette["commit"] == "6f993a3ca3a3708e6237bd2835449282ee65b901",
            "LAVA source version differs")
    require(result["jar_sha256"] == study["jar_sha256"], "Original and hotspot commands came from different builds")
    require(set(result["modes"]) == {"all", "screened", "univariate"} and
            vignette["strict_pairs_retained"] == [["266", "neuro", "bmi"]], "Screening changed")
    tables = [v for mode in result["modes"].values() for v in mode["tables"].values()]
    require(len(tables) == 5 and all(t["byte_identical"] and t["direct_sha256"] == t["packaged_sha256"] for t in tables)
            and sum(t["elements_compared"] for t in tables) == 267, "Original comparison changed")
    require(sum(vignette["published_deterministic_values_equal"].values()) == 18, "Released vignette changed")
    require(study["native_results_match_independent_counts"] and len(study["tested_hotspots"]) == 10 and
            study["supplied_bivariate_rows"] == 76 and study["published_total_tests"] == 24273, "P035 hotspots changed")


def transition(cache):
    verify_controls()
    before = {name: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)
              for name in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[name]) for name in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor differs")
    definition = next(t for t in registry if t["id"] == "lava")
    tool = next(t for t in tools if t["id"] == "lava")
    require(tool["implementation_status"] == definition["current_coverage"] == "missing", "LAVA previously credited")
    source = read(ROOT / SOURCE)
    roles = source["roles"]["lava"]
    verify_roles(papers, cache, dict(checked_papers=source["checked_papers"], roles={"lava": roles}),
                 {"lava": re.compile(definition["pattern"], re.I)})
    require(roles["P199"]["review_disposition"] == "context-only", "Logica comparison changed")
    roles = {pid: role for pid, role in roles.items() if role["review_disposition"] != "context-only"}
    require(set(roles) == set(tool["papers"]) == {"P035", "P183"}, "Paper membership differs")
    scope = {"P035": "The original reported LAVA edition is integrated. The Java hotspot summary matched all ten "
                     "published hotspot tables. Completing the 24,273 original fits requires the study inputs.",
             "P183": "The command estimates the local correlations among three traits. The paper leaves the LAVA "
                     "edition unspecified. Recover the matching GWAS releases, locus and sample overlap for an exact fit."}
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        use = next(v for v in paper["tools"] if v["tool_id"] == "lava")
        review = next(v for v in ledger["reviews"] if v["pmcid"] == paper["pmcid"] and v["tool_id"] == "lava")
        anchor = next(v for v in roles[pid]["named_paragraphs"] if v["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(review["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Prior review differs")
        for v in (use, review):
            v["implementation_scope_note"] = scope[pid]
            v["additional_study_evidence"] = DIR + "P035-HOTSPOTS.json" if pid == "P035" else SOURCE
        rendered[pid] = dict(roles[pid], primary=anchor, scope=scope[pid])

    entry = "src/main/java/org/jlinalg/cli/LavaCli.java"
    definition.update(current_coverage="upstream-adapter-validated", existing_source=entry, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_scope=SCOPE,
                implementation_source=entry, current_documentation="docs/lava.md", current_qualification=QUAL,
                native_component_command="lava hotspots", native_component_source="src/main/java/org/jlinalg/cli/LavaHotspotsCli.java",
                native_component_qualification=DIR+"P035-HOTSPOTS.json", native_component_papers=["P035"], native_component_family_credit=0,
                public_CLI_available=True, global_CLI_dispatch_available=True,
                new_scoped_integration_credit=1, new_upstream_family_credit=1, new_native_family_credit=0,
                validation_note="Three original runtime modes and ten published psychiatric GWAS hotspot comparisons.")
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, lava_qualification=QUAL, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
        upstream=expected["upstream"], including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated LAVA census differs")
    after = {name: encode(value) for name, value in zip([*keys, REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("Local genetic correlation with LAVA",
              f"{expected['papers']} papers · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} "
              f"reviewed observations · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              SCOPE, "Use the study's LD, overlap matrix and phenotype-specific summary statistics. For a partial "
              "hotspot table use the study-wide test count and interpret ranks within the supplied rows.",
              "lava.md", "lava-local-correlation-notice", "ecaviar-multicausal-notice")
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
