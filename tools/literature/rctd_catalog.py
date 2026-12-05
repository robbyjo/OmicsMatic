"""Register the packaged standard spacexr workflow and preserve the modified P055 solver as open."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import gwas_study_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "cbb547d63c9c2d55bbfda0bae7d482a81f66c1c2"
DIR = "docs/literature/rctd/"
REGISTRY, SOURCE, QUAL = (DIR + s + ".json" for s in ("REGISTRY", "SOURCE-ROLES", "VIGNETTE-PACKAGED"))
ENTRY = "src/main/java/org/jlinalg/cli/RctdCli.java"
GUIDE = "docs/rctd.md"
SCOPE = ("Original spacexr 2.2.1 full-mode spatial cell-type weights and doublet-mode fitting, "
         "including classification, rejection and filtering. Accepts original RDS objects or labeled "
         "raw counts in TSV and Matrix Market formats.")
SCOPES = {
    "P055": "The mouse brain study changed the optimizer, candidate selection and confidence rules. The standard spacexr adapter does not reproduce that modified solver.",
    "P117": "The standard full and doublet modes have original-package controls. All 6,983 study Visium spots match the GEO UMI totals and gene counts. The public GEO single-cell reference has higher counts than the processed atlas. The paper also derives expected expression and iteratively refines high-resolution labels."
}


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, upstream=old["upstream"]+1,
                missing_labels=old["missing_labels"]-1)


def verify_controls():
    q = read(ROOT / QUAL)
    require(q["pass"] and q["version"] == "2.2.1" and set(q["modes"]) == {"full", "doublet"}, "Original modes differ")
    for mode in q["modes"].values():
        w = mode["comparisons"]["weights.tsv"]
        require(w["pass"] and w["axis_order_identical"] and (w["rows"], w["columns"]) == (71, 19)
                and w["max_numeric_absolute_difference"] < 1e-8, "Packaged and original weights differ")
    fitted = q["modes"]["doublet"]
    require(fitted["comparisons"]["classifications.tsv"]["exact_serialized_values_equal"] and
            fitted["comparisons"]["two-type-weights.tsv"]["exact_serialized_values_equal"] and
            fitted["status_counts"]["reject"] == 7, "Doublet result changed")
    visium = read(ROOT / (DIR + "ADRENAL-COUNT-AUDIT.json"))
    require(len(visium["reference"]) == 11 and sum(x["cells"] for x in visium["reference"].values()) == 60146
            and sum(x["exact_umi"] for x in visium["reference"].values()) == 0, "Reference scope changed")
    require(sum(x["cells"] for x in visium["visium"].values()) == 6983 and all(
        x["cells"] == x["exact_features"] == x["exact_umi"] for x in visium["visium"].values()), "Visium inputs changed")
    stereo = read(ROOT / (DIR + "ADRENAL-STEREO-COUNTS.json"))["independent_geo_comparison"]
    require(stereo["compared_entries_including_zeros"] == 1570623660 and stereo["differing_entries"] == 0,
            "Independent original segmented counts differ")


def transition(cache):
    verify_controls()
    paths = [*META, SUMS, previous.REGISTRY]
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT) for p in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*META[:3], META[7], previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Previous catalog differs")
    definition = next(t for t in registry if t["id"] == "rctd")
    tool = next(t for t in tools if t["id"] == "rctd")
    require(tool["implementation_status"] == definition["current_coverage"] == "missing", "RCTD already credited")
    source = read(ROOT / SOURCE)
    verify_roles(papers, cache, source, {"rctd": re.compile(definition["pattern"], re.I)})
    roles = source["roles"]["rctd"]
    require(set(roles) == set(tool["papers"]) == set(SCOPES), "Study membership changed")
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        use = next(u for u in paper["tools"] if u["tool_id"] == "rctd")
        review = next(u for u in ledger["reviews"] if u["tool_id"] == "rctd" and u["pmcid"] == paper["pmcid"])
        anchor = next(a for a in roles[pid]["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(anchor["paragraph_sha256"] == review["evidence_paragraph_sha256"], "Paper review locator differs")
        for row in (use, review):
            row.update(implementation_scope_note=SCOPES[pid], additional_study_evidence=DIR + (
                "ADRENAL-INPUTS.md" if pid == "P117" else "SOURCE-ROLES.json"))
        rendered[pid] = dict(roles[pid], primary=anchor)
    definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, current_documentation=GUIDE, current_qualification=QUAL,
                source_role_qualification=SOURCE, source_roles_reviewed=len(roles), public_CLI_available=True,
                global_CLI_dispatch_available=True, new_upstream_family_credit=1, new_native_family_credit=0,
                new_scoped_integration_credit=1)
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, rctd_standard_qualification=QUAL, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
                                              upstream=expected["upstream"], including_existing_adapters=
                                              expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "RCTD catalog totals differ")
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("Spatial RNA decomposition with RCTD",
              f"{expected['papers']} papers · {expected['scoped_families']} validated tool families "
              f"({expected['native']} native, {expected['upstream']} upstream) · "
              f"{expected['reviewed_uses']:,} reviewed observations · {expected['pending_uses']} pending observations · "
              f"{expected['missing_labels']} missing labels",
              SCOPE, "Inspect filtered spots and rejected classifications. The brain atlas used a modified solver. "
              "The adrenal reference's published molecular totals differ from the raw single-cell matrices.",
              "rctd.md", "rctd-standard-notice", "gwas-study-roles-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    old, new = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
