"""Register the exact-version inferCNV adapter and its experimentally checked operating scope."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import re
import subprocess

import cytoscape_roles_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "a3aa394be1cb51be5d4b761ce1b0db63e2c9f535"
DIR = "docs/literature/infercnv/"
REGISTRY = DIR + "REGISTRY.json"
SOURCE = DIR + "SOURCE-ROLES.json"
QUAL = DIR + "PACKAGE-CONTROLS.json"
ENTRY = "src/main/java/org/jlinalg/cli/InferCnvCli.java"
SCOPE = ("Original inferCNV 1.3.3 and 1.14.2 expression-derived copy-number profiles from annotated "
         "gene-by-cell counts, including named-reference and all-cell baselines, six-state HMM calls "
         "and version-compatible Bayesian filtering.")


def totals():
    prior = previous.totals()
    return dict(prior, scoped_families=prior["scoped_families"]+1, upstream=prior["upstream"]+1,
                missing_labels=prior["missing_labels"]-1)


def transition(cache):
    evidence = read(ROOT / QUAL)
    for path, digest in evidence["source_sha256"].items():
        require(hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == digest, "Evidence changed: " + path)
    fits = evidence["comparisons"]
    require(set(fits) == {"legacy-i6", "modern-i6", "all-cells", "continuous"}, "Missing control")
    for case, row in fits.items():
        require(row["values"] == 105504 and row["fitted_cells"] == 48 and row["max_abs_native_difference"] == 0
                and row["max_abs_export_difference"] < 1e-12, "Expression comparison failed for " + case)
        if case.endswith("-i6"):
            require(any("regions" in k and n > 0 for k,n in row["exact_prediction_tables"].items())
                    and any("genes" in k and n > 0 for k,n in row["exact_prediction_tables"].items()),
                    "Missing original HMM comparisons")
    require(fits["all-cells"]["reference_cells"] == 0 and fits["continuous"]["reference_cells"] == 24
            and evidence["historical_default_posterior"]["posterior_regions"] > 0
            and evidence["incompatible_runtime"]["preserved_region_rows"] > 0, "Missing runtime behavior")
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT)
              for p in [*META, SUMS, previous.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Unexpected prior catalog")
    tool = next(t for t in tools if t["id"] == "infercnv")
    definition = next(t for t in registry if t["id"] == "infercnv")
    require(tool["implementation_status"] == "missing" and set(tool["papers"]) == {"P039","P225"}, "Coverage changed")
    census = read(ROOT / SOURCE)
    verify_roles(papers, cache, census, {"infercnv": re.compile(definition["pattern"], re.I)})
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in tool["papers"]:
            continue
        role = census["roles"]["infercnv"][pid]
        use = next(x for x in paper["tools"] if x["tool_id"] == "infercnv")
        saved = next(x for x in ledger["reviews"] if x["tool_id"] == "infercnv" and x["pmcid"] == paper["pmcid"])
        anchor = next(a for a in role["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(saved["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Primary locator changed")
        for row in (use, saved):
            row["implementation_scope_note"] = evidence["study_scope"][pid]
            row["additional_study_evidence"] = QUAL
        rendered[pid] = dict(role, primary=anchor)
    definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, current_documentation="docs/infercnv.md", current_qualification=QUAL,
                validation_note="Original package controls and published-study endpoint evidence. See the study-specific limits.",
                new_upstream_family_credit=1, new_native_family_credit=0, new_scoped_integration_credit=1,
                public_CLI_available=True, global_CLI_dispatch_available=True)
    statuses = Counter(x["implementation_status"] for x in tools)
    current = totals()
    n = current["scoped_families"]
    summary.update(current_effective_registry=REGISTRY, infercnv_qualification=QUAL, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n, native=current["native"], upstream=current["upstream"],
                                               including_existing_adapters=n+statuses["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == current, "Counted an existing use or family twice")
    after = {p: encode(v) for p,v in zip([*META[:3], META[7], REGISTRY], [papers, tools, summary, ledger, registry])}
    counts = (f"{current['papers']} papers · {n} validated tool families ({current['native']} native, "
              f"{current['upstream']} upstream) · {current['reviewed_uses']:,} reviewed observations · "
              f"{current['pending_uses']} pending observations · {current['missing_labels']} missing labels")
    notice = ("Copy-number inference from nucleus expression", counts,
              "Two original package versions reproduced the fitted expression profiles and six-state calls of independent runs on public human tumour data.",
              "Choose the study's version and reference groups. Legacy Bayesian filtering needs a compatible R runtime.",
              "infercnv.md", "infercnv-implementation-notice", "cytoscape-roles-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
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
