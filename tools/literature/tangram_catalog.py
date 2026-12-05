"""Register the original Tangram mapper and its native annotation projection as one upstream family."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import spatial_imputation_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "98ba0c24ac11bd65813119f8511690877154a23d"
DIR = "docs/literature/tangram/"
REGISTRY = DIR + "REGISTRY.json"
QUAL = DIR + "ORIGINAL-VS-PACKAGED.json"
SOURCE = previous.SOURCE
ENTRY = "src/main/java/org/jlinalg/cli/TangramCli.java"
NATIVE = "src/main/java/org/jlinalg/cli/TangramProjectionCommand.java"
SCOPE = ("Original Tangram 1.0.3 cell or cluster mapping, optional gene projection, "
         "and spatial annotation scores from supplied AnnData. Native Java also projects annotations "
         "from an existing mapping H5AD.")
SCOPES = {
    "P009": ("The supplied-cell and gene-panel command runs the reported Tangram 1.0.3 mapper. "
             "The control checks held-out mouse gene projection. The study's exact filters, folds, "
             "TISSUE uncertainty tests and SpaGE results require separate evidence."),
    "P094": ("The adapter implements the three notebooks' marker ranking, cluster mapping and label "
             "projection. It can run 500 epochs with RNA-count density. The paper leaves the Tangram "
             "edition unspecified. Comparing a section's original scores requires its exact reference "
             "cell selection, cleaned labels, expression representation and execution settings.")
}


def totals():
    old = previous.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, upstream=old["upstream"]+1,
                missing_labels=old["missing_labels"]-1)


def verify_controls():
    source = read(ROOT / (DIR + "SOURCE.json"))
    require(source["license"] == "BSD-3-Clause" and len(source["verified_members"]) == 8 and
            all(v["identical_after_lf"] for v in source["verified_members"].values()), "Released sources differ")
    record = read(ROOT / QUAL)
    require(record["jar_sha256"] == read(ROOT / (DIR + "JAVA-QUALIFICATION.json"))["jar_sha256"],
            "Packaged runtime changed")
    cluster = record["cluster_control"]
    require(cluster["reference"]["match_at_authors_three_decimal_tolerance"] and
            cluster["reference"]["rounded_training_cosines_agree"] and
            abs(cluster["reference"]["released_metric_auc"] - cluster["reference"]["original_expected_auc"]) < 1e-12,
            "Original released controls differ")
    for sample, counts in ((cluster, (177336, 2453148)), (record["cell_control"], (7680, 4000))):
        require(sample["runtime"]["tangram"] == "1.0.3", "Original mapper edition changed")
        for metric, size in zip(("mapping_probabilities", "projected_expression"), counts):
            score = sample[metric]
            require(score["values"] == size and score["max_absolute_error"] <= 1e-6, "Original comparison failed: " + metric)
        require(sample["annotation_scores"]["max_absolute_error"] <= 1e-6, "Original annotation scores differ")
    held = record["cell_control"]["held_out_expression"]
    require(held["values"] == 2000 and held["max_absolute_error"] <= 1e-6, "Held-out expression differs")
    rank = read(ROOT / (DIR + "RANK-PACKAGED.json"))
    require(rank["mapping"]["values"] == rank["scores"]["values"] == 720 and
            rank["scores"]["max_absolute_error"] <= 1e-6, "Ranked-marker comparison changed")
    for filename, count in [("NATIVE-CLUSTER", 177336), ("NATIVE-CONSTRAINED", 1024)]:
        x = read(ROOT / (DIR + filename + ".json"))["native"]
        require(x["matched_axes"] and x["values"] == x["numerically_exact_values"] == count, "Native projection differs")


def transition(cache):
    verify_controls()
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT)
              for p in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[p]) for p in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Predecessor differs")
    definition = next(t for t in registry if t["id"] == "tangram")
    tool = next(t for t in tools if t["id"] == "tangram")
    require(definition["current_coverage"] == tool["implementation_status"] == "missing", "Tangram already credited")
    source = read(ROOT / SOURCE)
    roles = source["roles"]["tangram"]
    verify_roles(papers, cache, dict(checked_papers=source["checked_papers"], roles={"tangram": roles}),
                 {"tangram": re.compile(definition["pattern"], re.I)})
    require(set(roles) == set(SCOPES) == set(tool["papers"]), "Study membership changed")
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        use = next(x for x in paper["tools"] if x["tool_id"] == "tangram")
        review = next(x for x in ledger["reviews"] if x["tool_id"] == "tangram" and x["pmcid"] == paper["pmcid"])
        anchor = next(a for a in roles[pid]["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require(review["evidence_paragraph_sha256"] == anchor["paragraph_sha256"], "Review source changed")
        for row in (use, review):
            row.update(implementation_scope_note=SCOPES[pid], additional_study_evidence=QUAL)
        rendered[pid] = dict(roles[pid], primary=anchor)
    definition.update(current_coverage="upstream-adapter-validated", existing_source=ENTRY, coverage_note=SCOPE)
    tool.update(definition, implementation_status=definition["current_coverage"], implementation_source=ENTRY,
                implementation_scope=SCOPE, current_documentation="docs/tangram.md", current_qualification=QUAL,
                native_projection_source=NATIVE, native_projection_qualification=DIR + "NATIVE-CLUSTER.json",
                source_role_qualification=SOURCE, source_roles_reviewed=2, public_CLI_available=True,
                global_CLI_dispatch_available=True, new_upstream_family_credit=1, new_native_family_credit=0,
                new_scoped_integration_credit=1)
    expected = totals()
    counts = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY, tangram_mapping_qualification=QUAL,
                   implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
            upstream=expected["upstream"], including_existing_adapters=expected["scoped_families"]+counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated Tangram totals differ")
    after = {p: encode(v) for p, v in zip([*keys, REGISTRY], [papers, tools, summary, ledger, registry])}
    notice = ("Spatial mapping with Tangram",
              f"{expected['papers']} papers · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · "
              f"{expected['reviewed_uses']:,} reviewed observations · {expected['pending_uses']} pending · "
              f"{expected['missing_labels']} missing labels",
              SCOPE, "Use section-matched references for the facial atlas. Replaying the mouse study's differential "
              "analysis also requires its reference cohorts, folds and downstream TISSUE tests.",
              "tangram.md", "tangram-mapping-notice", "spatial-imputation-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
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
