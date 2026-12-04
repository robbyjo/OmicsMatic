"""Admit COMMOT after the packaged and independent full-section comparisons agree."""
import argparse
import hashlib
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import signature_and_fusion_roles_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "bf5f0361e7e256a87cc150a61916ed261bfc4273"
DIR = "docs/literature/commot/"
REGISTRY = DIR + "REGISTRY.json"
SOURCE = DIR + "SOURCE-ROLES.json"
QUAL = DIR + "FULL-SECTION.json"
ENTRY = "src/main/java/org/jlinalg/cli/CommotCli.java"
SCOPE = ("Original COMMOT 0.0.3 collective optimal transport on spatial AnnData with filtered human CellChat "
         "or explicit ligand–receptor tables, pathway transport, spot-level sent and received scores, and direction vectors.")
ACTION = ("Supply physical coordinates and the distance threshold in the same units. Original liver-section inputs "
          "require approved access, and that study did not specify the signaling radius.")


def totals():
    return dict(previous.totals(), scoped_families=268, upstream=214, missing_labels=193)


def transition(cache):
    paths = [*META, SUMS, previous.REGISTRY]
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT) for p in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Unexpected previous catalog")
    definition = next(t for t in registry if t["id"] == "commot")
    tool = next(t for t in tools if t["id"] == "commot")
    source = read(ROOT / SOURCE)
    verify_roles(papers, cache, source, patterns={"commot": re.compile(definition["pattern"], re.I)})
    roles = source["roles"]["commot"]
    require(set(roles) == set(tool["papers"]) == {"P094", "P100"} and tool["implementation_status"] == "missing",
            "Study roles or previous coverage changed")
    q = read(ROOT / QUAL)
    require(q["spots"] == 41442 and q["genes"] == 25417 and q["distance"] == 500 and
            q["modeled_interactions"] == 34 and q["compared_matrices"] == 43 and
            q["coordinates_agreed"] and q["nonzero_entries_compared"] > 0 and
            q["max_absolute_expression_difference"] == 0 and q["max_absolute_transport_difference"] < 1e-7 and
            q["max_absolute_marginal_difference"] < 1e-6, "Incomplete full-section comparison")
    fixture = read(ROOT / (DIR + "RELEASE-EXAMPLE.json"))
    require(fixture["documented_release_example_checked"] and fixture["compared_matrices"] == 4,
            "Missing upstream release example")
    refs = read(ROOT / (DIR + "REFERENCE-GCS.json"))
    require("C01939A4.h5ad" in refs and len(refs) >= 2 and all(
        x["full_generation_readback"] and x["generation"].isdigit() and len(x["sha256"]) == 64 for x in refs.values()),
        "Original section and derived outputs must have verified recovery locations")
    direction_file = ROOT / (DIR + "FULL-DIRECTIONS.json")
    directions = read(direction_file)
    archive = read(ROOT / (DIR + "FULL-DIRECTION-GCS.json"))
    members = archive["C01939A4-directions-k5.tar.gz"]["members"]
    checks = archive["complete_study_generation_checks"]
    require(directions["input_sha256"] == q["sha256"]["packaged_h5ad"] and
            directions["spots"] == q["spots"] and directions["k"] == 5 and
            directions["dimensions"] == 2 and directions["vector_components_compared"] == 1326144 and
            sorted(layer["selection"] for layer in directions["layers"]) == sorted(q["pathway_totals"]) and
            all(layer[side]["max_abs_upstream"] == layer[side]["max_abs_independent"] == 0
                for layer in directions["layers"] for side in ("sender", "receiver")),
            "Incomplete craniofacial direction comparison")
    require(members["directions/full-face-k5/results/directions.tsv"]["sha256"] == directions["directions_sha256"] and
            members["directions/full-face-k5.json"]["sha256"] == hashlib.sha256(direction_file.read_bytes()).hexdigest() and
            len(checks) == 4 and all(x["full_exact_generation_matches_local"] for x in checks.values()),
            "Incomplete recovery of full-section results")
    liver = read(ROOT / (DIR + "LIVER-MAPS.json"))
    require(liver["source"]["sheets_agree"] and liver["source"]["rows"] == 1406 and
            len(liver["comparisons"]) == 4 and all(
                r["max_absolute_transport_difference"] < 1e-7 and r["max_absolute_marginal_difference"] < 1e-6
                for r in liver["comparisons"]), "Incomplete independent liver sensitivity comparisons")
    vectors = read(ROOT / (DIR + "LIVER-DIRECTIONS.json"))
    require(sum(v["vector_components_compared"] for v in vectors.values()) == 11248 and
            all(layer[side]["max_abs_independent"] < 1e-7 and layer[side]["max_abs_upstream"] < 1e-7
                for v in vectors.values() for layer in v["layers"] for side in ("sender", "receiver")),
            "Incomplete liver direction verification")
    rendered = {}
    for p in papers:
        pid = p["paper_id"]
        if pid not in roles:
            continue
        r = roles[pid]
        use = next(u for u in p["tools"] if u["tool_id"] == "commot")
        saved = next(u for u in ledger["reviews"] if u["tool_id"] == "commot" and u["pmcid"] == p["pmcid"])
        anchor = next(a for a in r["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(saved["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Original citation anchor changed")
        for row in (use, saved):
            row.update(use_summary=r["use_summary"], implementation_scope_note=r["scope"],
                       source_role_qualification=dict(record=SOURCE, attribution=anchor["section"]),
                       version_reported_near_name=r["version_reported"])
        rendered[pid] = dict(r, primary=anchor)
    definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, source_roles_reviewed=2, source_role_qualification=SOURCE,
                current_qualification=QUAL, current_documentation="docs/commot.md", new_upstream_family_credit=1,
                new_native_family_credit=0, new_scoped_integration_credit=1,
                public_CLI_available=True, global_CLI_dispatch_available=True)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, commot_qualification=QUAL, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=268, native=54, upstream=214,
                                               including_existing_adapters=268+statuses["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Final catalog counts differ")
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("COMMOT spatial signaling in human tissue",
              "250 papers · 268 validated tool families (54 native, 214 upstream) · 2,710 reviewed observations · 112 pending observations · 193 missing labels",
              SCOPE, ACTION, "commot.md", "commot-notice", "arriba-aucell-cutadapt-roles")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    original, updated = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, original, updated, args.apply)
    print(json.dumps(totals(), indent=2))
