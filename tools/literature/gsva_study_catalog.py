"""Update GSVA's existing catalog entry after qualifying its historical and modern R interfaces."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

import corto_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "b414731de8d4255f966fddff6a8da87f0b4d4afd"
DIR = "docs/literature/gsva/"
REGISTRY = DIR + "REGISTRY.json"
ENTRY = "src/main/java/org/jlinalg/cli/GsvaScoreCli.java"
QUAL = DIR + "QUALIFICATION.json"
SCOPE = ("Native raw ssGSEA integrated-walk scores and upstream GSVA kernel-based pathway scores. "
         "The packaged R adapter supports the historical 1.40.1 gsva interface and the modern 2.6.15 gsvaParam interface.")


def totals():
    return previous.totals()


def transition(cache):
    names = [*META, SUMS, previous.REGISTRY]
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT) for n in names}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Unexpected prior inventory")
    census = read(ROOT / previous.SOURCE)
    verify_roles(papers, cache, census, previous.PATTERNS)
    roles = census["roles"]["gsva"]
    t = next(tool for tool in tools if tool["id"] == "gsva")
    d = next(tool for tool in registry if tool["id"] == "gsva")
    require(set(roles) == set(t["papers"]) == {"P020", "P032", "P087", "P165"}, "GSVA study membership differs")
    q = read(ROOT / QUAL)
    require(q["historical_and_modern_originals_verified"] and q["P032_source_scores_equal_to_nine_decimal_places"] == 12
            and q["P087_original_scores_compared"] == 134, "Missing real-data comparison")
    for name, digest in q["evidence_sha256"].items():
        require(hashlib.sha256((ROOT / DIR / name).read_bytes()).hexdigest() == digest, "Evidence changed: " + name)
    require(t["implementation_status"] == "native-subset-validated", "Existing Java coverage changed")
    extra = dict(upstream_implementation_source=ENTRY, upstream_qualification=QUAL,
                 upstream_documentation="docs/gsva-score.md", coverage_note=SCOPE)
    d.update(extra)
    t.update(extra, current_coverage=t["implementation_status"], existing_source=t["implementation_source"],
             current_qualification=QUAL, current_documentation="docs/gsva-score.md",
             implementation_scope=SCOPE, public_CLI_available=True, global_CLI_dispatch_available=True,
             new_scoped_integration_credit=0)
    rendered = {}
    for p in papers:
        pid = p["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        u = next(row for row in p["tools"] if row["tool_id"] == "gsva")
        audit = next(row for row in ledger["reviews"] if row["tool_id"] == "gsva" and row["pmcid"] == p["pmcid"])
        anchor = next(a for a in role["named_paragraphs"] if a["paragraph_sha256"] == u["evidence_paragraph_sha256"])
        require(audit["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Reviewed citation changed")
        for row in (u, audit):
            row["implementation_scope_note"] = q["study_scopes"][pid]
            row["additional_study_evidence"] = QUAL
        rendered[pid] = dict(role, primary=anchor)
    summary.update(current_effective_registry=REGISTRY, gsva_study_qualification=QUAL)
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Existing family was double counted")
    after = {n: encode(v) for n, v in zip([*META[:3], META[7], REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("GSVA pathway scoring in four expression studies",
              "250 papers · 269 validated tool families (55 native, 214 upstream) · 2,718 reviewed observations · 105 pending observations · 193 missing labels",
              "Historical GSVA reproduced 12 published T-cell scores to nine decimal places. The liver study used a different GSVA interface.",
              "Select the package version, expression scale and kernel used by the study. The liver heatmap omits its row-order file and numeric source table.",
              "gsva-studies.md", "gsva-study-notice", "corto-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(t, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", required=True, type=Path)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    old, new = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
