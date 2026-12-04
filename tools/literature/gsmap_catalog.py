"""Update the frozen 250-paper catalog with the qualified native gsMap aggregation."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess

import variant_annotation_studies_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "19c46abd6cc839d5a1d7e23def429a71e92da25e"
DIR = "docs/literature/gsmap/"
SOURCE = DIR + "SOURCE-ROLES.json"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "QUALIFICATION.json"
ENTRY = "src/main/java/org/jlinalg/cli/GsMapCauchyCli.java"
SCOPE = ("Native Java aggregation of matched per-spot spatial LDSC P values by annotation and section, "
         "with gsMap v1.73.8 outlier selection, Cauchy combination and unfiltered medians.")
ACTION = ("Use spot-level regression results and matching annotation identifiers for each section. "
          "The two surveyed studies published combined P values. Their original spot-level inputs "
          "and software versions are needed to replay their historical spatial regressions.")


def totals():
    return dict(previous.totals(), reviewed_uses=2683, pending_uses=139, scoped_families=266,
                native=54, missing_labels=195)


def transition(cache):
    before = {name: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)
              for name in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, inventory, summary, ledger = [json.loads(before[k]) for k in keys]
    registry = json.loads(before[previous.REGISTRY])
    require(validate(papers, inventory, summary, ledger, registry) == previous.totals(), "Prior catalog differs")
    definition = next(r for r in registry if r["id"] == "gsmap")
    tool = next(r for r in inventory if r["id"] == "gsmap")
    roles = read(ROOT / SOURCE)
    verify_roles(papers, cache, roles, patterns={"gsmap": re.compile(definition["pattern"], re.I)})
    require(set(roles["roles"]["gsmap"]) == set(tool["papers"]) == {"P123", "P131"} and
            tool["implementation_status"] == "missing", "Unexpected study roles or inventory")
    q = read(ROOT / QUAL)
    require(q["native_version_reference"] == "1.73.8" and q["real_developer_comparisons"] == 5 and
            q["all_end_to_end_controls_passed"] and q["original_failure_controls_passed"] == 8 and
            q["whole_spatial_ldsc_implemented"] is False, "Native qualification is incomplete")
    require(q["real_annotation_groups"] == 66 and q["real_compared_endpoints"] == 132 and
            all(hashlib.sha256((ROOT / DIR / name).read_bytes()).hexdigest() == digest
                for name, digest in q["evidence_sha256"].items()), "Study or reference evidence changed")
    results = read(ROOT / (DIR + "PAPER-RESULTS.json"))
    require(len(results["P123"]["comparisons"]) == 8 and results["P131"]["matched_numeric_cells"] == 140,
            "Published result cross-check missing")
    archive = read(ROOT / (DIR + "PAPER-REFERENCE-GCS.json"))
    require(archive["full_generation_readback"] and len(archive["sha256"]) == 64, "Published table archive missing")

    prior_count = len(ledger["reviews"])
    rendered = review_uses(papers, ledger, "gsmap", roles["roles"]["gsmap"], SOURCE)
    require(len(ledger["reviews"]) == prior_count+2, "Unexpected new reviews")
    definition.update(current_coverage="native-subset-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, current_qualification=QUAL, current_documentation="docs/gsmap.md",
                source_roles_reviewed=2, source_role_qualification=SOURCE, new_scoped_integration_credit=1,
                new_native_family_credit=1, new_upstream_family_credit=0, public_CLI_available=True,
                global_CLI_dispatch_available=True, whole_tool_qualified=False, whole_paper_reproduced=False)
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY, gsmap_qualification=QUAL, reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]),
                   implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=266, native=54, upstream=212,
                                               including_existing_adapters=266+statuses["existing-adapter"])
    require(validate(papers, inventory, summary, ledger, registry) == totals(), "Final catalog accounting differs")
    after = {name: encode(value) for name, value in zip([*keys, REGISTRY], [papers, inventory, summary, ledger, registry])}
    notice = ("Spatial GWAS Cauchy combination with gsMap",
              "250 papers · 266 validated tool families (54 native, 212 upstream) · 2,683 reviewed observations · 139 pending observations · 195 missing labels",
              SCOPE, ACTION, "gsmap.md", "gsmap-notice", "variant-annotation-notice")
    after.update(publish_review_views(before, META, papers, inventory, summary, [(tool, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    original, updated = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, original, updated, args.apply)
    print(json.dumps(totals(), indent=2))
