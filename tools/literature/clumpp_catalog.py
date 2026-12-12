"""Apply the source-anchored P180 CLUMPP qualification to the fixed 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import json
import math
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER, read_baseline, totals
from illumina_study_catalog import update_checksums
from numpy_p204_catalog import replace_once
from paper_role_publication import publish_review_views, require, update_outputs

BASE = "e9827e7e98edb6f4ac79721612c184c8306cc710"
DIR = "docs/literature/clumpp/"
SCOPE, REGISTRY = DIR + "CATALOG-SCOPE.json", DIR + "REGISTRY.json"
GUIDE = "literature/clumpp/NATIVE.md"
SOURCE = "src/main/java/org/jlinalg/cli/ClumppCli.java"
STATUS = "native-subset-validated"
XML = "da52d87762688261114ecbab2ed96ddd482f7cf2c6ec4b1360e0df9f2051eb8a"
ANCHOR = "62d9f1b1cfcafc09efadfebf831fd3aa5b41d3755bffe0f26e8ca8483ece52e4"
ROLE = "The authors used CLUMPP to combine cluster-membership coefficients from five ADMIXTURE runs at a given K."
METHOD = ("The Java command aligns replicate Q matrices and averages their aligned coefficients. It supports "
          "FullSearch, Greedy and LargeKGreedy, G and G-prime, run-order selection and population-size weighting. "
          "An adapter also runs the original executable. P180 does not specify the search, objective or run order.")
STUDY = ("Five fresh ADMIXTURE fits per K were aligned for 36 Armenian participants at K=2 through K=5. "
         "Native and original CLUMPP agreed on all 504 consensus coefficients for the fixed input order and for a search of all 120 orders. The public genotypes yielded 199,597 pruned variants, compared with 199,955 reported in the article. "
         "The authors’ original Q matrices were absent from the examined files. All aligned labels matched the original "
         "program on 59 public 1000 Genomes Q matrices with 2,426 rows each.")
ACTION = ("Supply replicate Q matrices from one K and the same individuals. Include sample identifiers to reconcile "
          "different row orders. Inspect the pairwise scores for runs with distinct solutions, and check the "
          "reported warnings for renormalized Q rows. For an undefined similarity, select a supported "
          "whole-matrix G-prime analysis. For SKIP3 supply the missing files or configured upstream executable. "
          "For FAIL2 correct the indicated matrix, sample IDs or search setting and use a fresh output directory.")


def evidence(commit):
    require(re.fullmatch(r"[a-f0-9]{40}", commit), "Supply an immutable science commit")
    names = ("PACKAGED-VALIDATION.json", "P180-RESULTS.json", "P180-FIGURE.json", "P180-REFERENCES.json",
             "1000G-RESULTS.json", "1000G-REFERENCE.json", "COLUMN-VALIDATION.json", "P180-PANEL.json", "ORIGINAL-VALIDATION.json")
    blobs = {name: raw_git(commit, DIR + name) for name in names}
    q = {name: json.loads(blob) for name, blob in blobs.items()}
    package, study = q[names[0]], q[names[1]]
    figure, reference, public, ref1000, columns, panel, upstream = (q[name] for name in names[2:])
    require(package["targeted_junit_tests"].get("org.jlinalg.genetics.ClumppAlignmentTest") == 6
            and package["targeted_junit_tests"].get("org.jlinalg.cli.ClumppCliTest", 0) >= 3,
            "Missing focused native or public-interface tests")
    jar = package["jar_sha256"]
    require(re.fullmatch(r"[a-f0-9]{64}", jar) and
            all(x["jar_sha256"] == jar for x in (study, public, columns, upstream)), "Compared packages differ")
    require(study["paper"] == "P180" and study["input_participants"] == 36 and study["pruned_variants"] == 199597
            and study["reported_variants"] == 199955 and set(study["runs"]) == {"2", "3", "4", "5"},
            "Armenian qualification scope differs")
    require(panel["input_participants"] == 36 and panel["pruned_variants"] == 199597 and panel["published_marker_count"] == 199955, "Input panel provenance differs")
    for k, fit in study["runs"].items():
        count = int(k)
        require(len(fit["replicates"]) == 5 and fit["metric"] == "g-prime", "Expected five independent Q matrices")
        all_orders = fit["all_orders"]
        require(all_orders["orders_examined"] == 120 and math.isfinite(all_orders["native"]["mean_g_prime"])
                and math.isfinite(all_orders["original"]["mean_g_prime"]),
                "Missing all-order public-study comparison")
        require(fit["matching_permutations"] and all_orders["matching_permutations"]
                and fit["maximum_consensus_difference"] == all_orders["maximum_consensus_difference"] == 0,
                "Armenian native and original label/consensus outputs differ")
        for engine in ("native", "original"):
            result = fit[engine]
            require((result["independently_checked_aligned_fields"], result["independently_checked_consensus_fields"],
                     result["independently_checked_pair_scores"]) == (5 * 36 * count, 36 * count, 10),
                    "P180 consensus, column or pairwise checks are incomplete")
    require(figure["group_sizes"] == {"Western": 11, "Central": 13, "Sasun": 5, "Eastern": 7}
            and len(reference["members"]) == 9 and reference["archive_sha256"] == reference["generation_pinned_readback_sha256"],
            "Armenian source inventory differs")
    require(len(ref1000["members"]) == 63 and ref1000["mapped_q_files"] == 56 and len(ref1000["additional_q_files"]) == 3,
            "1000 Genomes inventory differs")
    require(set(public["cases"]) == {*(f"mapped-k{k}" for k in range(2, 9)), "unmapped-k9", "exact-k2", "greedy-five-k3"},
            "Cross-cohort check is incomplete")
    cases = public["cases"]
    source_cases = [case for name, case in cases.items() if name.startswith(("mapped-", "unmapped-"))]
    require(sum(case["coefficient_values"] for case in source_cases) == 744782
            and sum(case["replicates"] for case in source_cases) == 59, "Replicate coefficient coverage differs")
    for name, case in cases.items():
        require(case["max_native_coefficient_error"] <= 1e-12 and case["max_native_pairwise_error"] <= 1e-12
                and case["individuals"] == 2426 and case["aligned_label_disagreements"] == 0,
                "Native consensus or pairwise validation failed: " + name)
    require(cases["exact-k2"]["exact_configurations"] == 128
            and abs(cases["exact-k2"]["independent_exact_score"] - cases["exact-k2"]["native_mean_similarity"]) < 1e-12,
            "Small-K exhaustive optimum differs")
    require(columns["original_executable_sha256"] == upstream["executable_sha256"]
            and len(upstream["comparisons"]) == 4 and len(upstream["packaged_controls"]) == 8,
            "Original release example or error controls differ")
    require(columns["matched_alignments"] == 430 and columns["matched_nonforced_column_choices"] == 3060
            and columns["maximum_absolute_H_or_H_prime_error"] <= 1e-12, "LargeKGreedy binary comparison differs")
    return dict(science_commit=commit, jar_sha256=jar,
                evidence_sha256={name: hashlib.sha256(blob).hexdigest() for name, blob in blobs.items()})


def transition(proof):
    before, papers, tools, summary, ledger, providers, registry, prior, notice = read_baseline(BASE)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    require(prior["scoped_families"] == 450 and prior["missing_labels"] == 134 and registry == "docs/literature/sprinter/REGISTRY.json",
            "Unexpected predecessor catalog")
    paper, = (p for p in papers if p["paper_id"] == "P180")
    require((paper["xml_sha256"], paper["doi"], paper["pmcid"]) == (XML, "10.1016/j.ajhg.2024.10.022", "PMC11739871"),
            "P180 source differs")
    use, = (u for u in paper["tools"] if u["tool_id"] == "clumpp")
    review, = (r for r in ledger["reviews"] if r["tool_id"] == "clumpp" and r["pmcid"] == paper["pmcid"])
    require(use["evidence_paragraph_index"] == 15 and review["doi"] == paper["doi"], "P180 source locator differs")
    for row in (use, review):
        require(row["evidence_paragraph_sha256"] == ANCHOR,
                "P180 CLUMPP methods paragraph differs")
        row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
        row["superseded_use_summary"] = row["use_summary"]
        row.update(use_summary=ROLE, implementation_scope_note=METHOD + " " + STUDY, clumpp_qualification=SCOPE)
    tool, = (t for t in tools if t["id"] == "clumpp")
    provider, = (p for p in providers if p["id"] == "clumpp")
    require(tool["papers"] == ["P180"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
            "Previous CLUMPP family credit differs")
    for row in (tool, provider):
        row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
    provider.update(current_coverage=STATUS, existing_source=SOURCE, coverage_note=METHOD)
    tool.update(provider, implementation_status=STATUS, implementation_source=SOURCE, implementation_scope=METHOD,
                native_commands=["clumpp align"], upstream_commands=["clumpp run-original"],
                public_commands=["clumpp align", "clumpp run-original"], current_qualification=SCOPE,
                current_documentation="docs/" + GUIDE, source_roles_reviewed=1, paper_role_coverage={"P180": ROLE},
                validation_note=ACTION, study_validation_note=STUDY, project_adapter_available=True,
                public_CLI_available=True, global_CLI_dispatch_available=True, native_workflow_available=True,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                full_study_workflows_reproduced=False)
    counts = Counter(t["implementation_status"] for t in tools)
    census = totals(prior)
    summary.update(current_effective_registry=REGISTRY, clumpp_scope=SCOPE, implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=census["native"], upstream=census["upstream"],
        scoped=census["scoped_families"], including_existing_adapters=census["scoped_families"] + counts["existing-adapter"])
    repairs = reconcile_named_coverage(tools, providers)["provider_fields_corrected"]
    require(not any(repairs.values()) and validate(papers, tools, summary, ledger, providers) == census,
            "New catalog counts or provider fields differ")
    scope = dict(proof, previous_catalog=BASE, applied_papers=["P180"], applied_labels=["clumpp"], counts=census,
                 source_anchor=dict(pmcid=paper["pmcid"], doi=paper["doi"], index=15, sha256=ANCHOR),
                 qualified_scope=METHOD, study=STUDY, required_actions=ACTION, new_article_observations=0,
                 new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0,
                 full_study_workflows_reproduced=False)
    values = papers, tools, summary, ledger, providers, scope
    after = {path: encode(value) for path, value in zip([*META[:3], META[7], REGISTRY, SCOPE], values)}
    blocks = before[HANDOVER].decode().split("\n\n")
    for old, new in (("**450 tool families**", "**451 tool families**"), ("190 native Java families", "191 native Java families"),
                     ("134 missing labels", "133 missing labels"), ("sprinter/REGISTRY.json", "clumpp/REGISTRY.json")):
        blocks[1] = replace_once(blocks[1], old, new)
    next_candidate = ("P062 used SysVI on Pearson-normalized highly variable genes in an Alzheimer’s disease "
                      "single-cell study. The authors report 100–200 training epochs for the combined clusters "
                      "and 5–30 for individual cell types. Check public inputs and training configuration for "
                      "this integration model. [P062 methods](https://doi.org/10.1038/s41586-026-10964-z)")
    next_index, = (i for i, block in enumerate(blocks) if block.startswith("**Next implementation priority.**"))
    blocks[next_index] = replace_once(blocks[next_index], "**Next implementation priority.** ",
                                      "**Next implementation priority.** " + next_candidate + " ")
    blocks[2:2] = [STUDY + " [P180 study comparison](clumpp/P180.md)",
                   ACTION + " [CLUMPP commands](clumpp/NATIVE.md)"]
    after[HANDOVER] = "\n\n".join(blocks).encode()
    priority = "docs/literature/IMPLEMENTATION_PRIORITY.md"
    before[priority] = raw_git(BASE, priority)
    after[priority] = replace_once(before[priority].decode(), "## December handover\n\n",
                                   "## December handover\n\n" + STUDY + " [P180 results](clumpp/P180.md)\n\n" + next_candidate + "\n\n").encode()
    headline = ("250 papers · 620 distinct names · 451 validated families (191 native, 260 upstream) · "
                "3,152 documented observations · 133 missing article-text labels")
    roles = {"P180": {"use_summary": ROLE, "primary": {"section": use["evidence_section"], "sha256": ANCHOR}}}
    banner = ("CLUMPP alignment of ancestry estimates", headline, STUDY + " " + METHOD, ACTION, GUIDE, "clumpp-notice", notice)
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, roles)], None, banner))
    marker = "(p.paper_id==='P079'&&t.tool_id==='sprinter')?'<p>'+esc(t.implementation_scope_note)"
    after[META[8]] = replace_once(after[META[8]].decode(), marker,
                                  marker.replace(")?'", ")||(p.paper_id==='P180'&&t.tool_id==='clumpp')?'")).encode()
    update_checksums(before, after)
    return before, after, census


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--science", required=True)
    group = parser.add_mutually_exclusive_group(required=True)
    for mode in ("plan", "apply", "check"):
        group.add_argument("--" + mode, action="store_true")
    args = parser.parse_args()
    old, new, counts = transition(evidence(args.science))
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(dict(science_commit=args.science, counts=counts, paths=sorted(new))))
