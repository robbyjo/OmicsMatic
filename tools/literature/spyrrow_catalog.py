"""Publish the P167 Spyrrow communication and iTALK database roles from immutable study evidence."""
import argparse
from collections import Counter
import hashlib
import json
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER, read_baseline
from illumina_study_catalog import update_checksums
from numpy_p204_catalog import replace_once
from paper_role_publication import publish_review_views, require, update_outputs


BASE = "fff9192790ef52e48d5b65bc00b44db7f0d94fe9"
DIR = "docs/literature/spyrrow/"
REGISTRY = DIR + "REGISTRY.json"
SCOPE = DIR + "CATALOG-SCOPE.json"
GUIDE = "literature/spyrrow/README.md"
HISTORY = "docs/literature/SPYRROW_COMMUNICATION_DEVELOPMENT.md"
DRAFT = "tools/literature/spyrrow-use-review-expansion.json"
CLI = "src/main/java/org/jlinalg/cli/SpyrrowCli.java"
COMMAND = "spyrrow communication"
STATUS = "native-subset-validated"
PMCID = "PMC12597830"
DOI = "10.1038/s41588-025-02353-5"
XML = "a82e0b2515908450887efb66565192b57b0c193f2ccde7217ade8d11e6f8e904"
COMMUNICATION = "e559e6007c9e6706b8413557c2479473cb7eaa8557da1615efcb330b34548f42"
PLOTTING = "adfa1ab7bea28bdef7fb2d6c7b1734976039dc70558261e83c6def93618e6edf"
ROLES = {
    "spyrrow": ("The authors used Spyrrow 0.1 commu.cn.call in Python 3.10.5 to score ligand–receptor activity "
                "between neighboring cells. They used plot_cell_patch for cell boundaries and plot_RNA_on_cell "
                "for selected transcript overlays. They plotted the communication results with ggplot2."),
    "italk": ("The authors combined iTALK human ligand–receptor interactions with CellChat and CellPhoneDB 2.0 "
              "into a 4,028-pair reference for scoring by Spyrrow 0.1.")
}
OPERATION = ("Native Java and the original Spyrrow 0.1 communication function score both directions of every "
             "neighbor pair and return the four ligand and receptor totals. The packaged command accepts a "
             "cell-expression matrix, matching coordinates in one coordinate system, a ligand–receptor reference "
             "and an explicit distance in those units. The native P167 graph option also scores each cell itself "
             "and includes the distance boundary, as in the deposited human lymphoma table.")
PENDING = ("The P167 plotting functions remain pending. Figure 2g uses cell boundaries and cell-type or niche "
           "labels. Figures 3f and 5j also require the individual RNA locations, target genes and selected cell "
           "states. Match the public GSE289194 polygons and transcript coordinates by slide, field of view and cell.")
ACTION = ("Run each spatial coordinate system separately and supply its units and distance threshold. Distinct cells "
          "at the same coordinates can pair. The source graph excludes self pairs and the distance boundary. "
          "For the deposited graph, use --graph p167 with the reported 200-pixel radius. "
          "Use exact expression and reference gene names and check skipped rows and nonfinite scores. To run the "
          "original function, supply the interpreter and dependencies in the guide. For SKIP3 restore the named "
          "input or runtime. The iTALK reference export requires base R. If Rscript is unavailable, install base R "
          "or supply its executable with --rscript. For FAIL2 correct the reported data or threshold and retry in a new directory.")


def qualification(commit):
    require(re.fullmatch(r"[0-9a-f]{40}", commit), "Supply an immutable Spyrrow science commit")
    path = DIR + "QUALIFICATION.json"
    payload = raw_git(commit, path)
    proof = json.loads(payload)
    require(proof.get("status") == "PASS" and re.fullmatch(r"[0-9a-f]{64}", proof.get("jar_sha256", "")),
            "Missing packaged Spyrrow qualification")
    for field in ("headline", "study_note", "database_note"):
        require(isinstance(proof.get(field), str) and proof[field].strip(), "Missing Spyrrow " + field)
    evidence = proof.get("evidence_sha256")
    require(isinstance(evidence, dict) and len(evidence) >= 3
            and any(n.endswith(".json") for n in evidence), "Missing study or runtime evidence")
    first_jar = "28bccfe289c308a55b1f55d83101ac95e239fecb02bdcd7bd2a490166a4b6cdf"
    require(proof["jar_sha256"] == "964d9f35db64d2f3d9c8c9e387609f70cfc18acab7f714cc7e1c94e02e4ce076",
            "Unexpected final P167 graph artifact")
    require("P167-RESULTS.json" in evidence, "Missing final native study comparison")
    fits = json.loads(raw_git(commit, DIR + "P167-RESULTS.json"))["comparisons"]
    native = fits["paper-panel"]
    require(native["jar_sha256"] == proof["jar_sha256"] and native["cases"] == 88
            and native["maximum_abs_difference"] == 0 and native["shared_columns"] == [2280]
            and (native["totals"]["shared"], native["totals"]["numeric_fields"], native["totals"]["mismatch_over_1e_12"])
                == (113990, 259897200, 0)
            and fits["paper-common"]["totals"]["mismatch_over_1e_12"] == 65966,
            "Final P167 comparison or retained common-panel discrepancies have changed")
    for name, digest in evidence.items():
        require(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", name) and name != "QUALIFICATION.json"
                and re.fullmatch(r"[0-9a-f]{64}", digest), "Invalid Spyrrow evidence member")
        member = raw_git(commit, DIR + name)
        require(hashlib.sha256(member).hexdigest() == digest, "Evidence changed: " + name)
        if name.endswith(".json"):
            row = json.loads(member)
            if isinstance(row, dict) and "jar_sha256" in row:
                expected = first_jar if name in {"LEGACY.json", "LOCAL.json", "ORIGINAL-CONTROLS.json"} else proof["jar_sha256"]
                require(row["jar_sha256"] == expected, "Packaged artifact differs in " + name)
    require({"ITALK-REFERENCE.json", "P167-INPUTS.json", "LOCAL-P167.json", "LEGACY-P167.json", "P167-PLOTTING-SOURCES.json"} <= evidence.keys(),
            "Missing study, final-build or original lookup evidence")
    inputs = json.loads(raw_git(commit, DIR + "P167-INPUTS.json"))
    graph = inputs["graph"]
    require((graph["paper_edges"], graph["paper_self_edges"], graph["published_boundary_edges"],
             graph["unique_slides_specimens"]) == (113990, 79364, 2, 88)
            and graph["inclusive_200_with_self"] == dict(computed=113990, shared=113990, computed_only=0, paper_only=0)
            and graph["strict_below_200_without_self"]["shared"] == 34624
            and inputs["interaction_mapping"]["mapped_pairs"] == inputs["interaction_mapping"]["archived_pairs"] == 728,
            "P167 reference mapping or graph reconstruction differs")
    italk = json.loads(raw_git(commit, DIR + "ITALK-REFERENCE.json"))
    require(italk["status"] == "PASS" and (italk["original_rows"], italk["original_fields"], italk["identical_cells"])
            == (2649, 6, 15894) and italk["source_revision"] == "6d9b3907f00004fcac9514d2726ad68d524a952b"
            and italk["missing_fields"]["Receptor.ApprovedSymbol"] == 17
            and (italk["complete_symbol_rows"], italk["distinct_complete_symbol_pairs"],
                 italk["matched_distinct_spyrrow_pairs"]) == (2632, 2575, 2572),
            "iTALK lookup did not verify the original six fields and complete symbol pairs")
    require(b"--italk-only" in raw_git(commit, "tools/literature/spyrrow_sources.py"), "Missing iTALK lookup entry")
    for name in ("README.md", "P167.md"):
        require(len(raw_git(commit, DIR + name)) > 100, "Missing public guide: " + name)
    return dict(proof, science_commit=commit, qualification_sha256=hashlib.sha256(payload).hexdigest())


def apply_paper_roles(base, papers, ledger, proof):
    paper, = (p for p in papers if p["paper_id"] == "P167")
    require((paper["doi"], paper["pmcid"], paper["xml_sha256"]) == (DOI, PMCID, XML), "P167 source changed")
    draft = json.loads(raw_git(base, DRAFT))
    evidence = draft["review"]["supporting_evidence"]
    require(draft["paper_id"] == "P167" and draft["xml_sha256"] == XML and draft["primary_paragraph"] == 27
            and draft["review"]["evidence_paragraph_sha256"] == COMMUNICATION and len(evidence) == 1
            and evidence[0]["paragraph_index"] == 29 and evidence[0]["paragraph_sha256"] == PLOTTING,
            "Source-bound plotting paragraph changed")
    scope_notes = {"spyrrow": proof["study_note"] + " " + PENDING, "italk": proof["database_note"]}
    roles = {}
    for label in ROLES:
        use, = (u for u in paper["tools"] if u["tool_id"] == label)
        review, = (r for r in ledger["reviews"] if r["pmcid"] == PMCID and r["tool_id"] == label)
        require(use["evidence_paragraph_index"] == 27 and use["evidence_paragraph_sha256"]
                == review["evidence_paragraph_sha256"] == COMMUNICATION and review["doi"] == DOI
                and use["use_summary"] == review["use_summary"], "Unmatched P167 review: " + label)
        for entry in (use, review):
            entry["superseded_use_summary"] = entry["use_summary"]
            entry["superseded_implementation_scope_note"] = entry["implementation_scope_note"]
            entry.update(use_summary=ROLES[label], implementation_scope_note=scope_notes[label],
                         spyrrow_qualification=SCOPE)
            if label == "spyrrow":
                require(entry["supporting_evidence"] == [], "Unexpected prior plotting paragraph")
                entry["usage_context"] = draft["review"]["usage_context"]
                entry["supporting_evidence"] = evidence
        roles[label] = {"P167": {"use_summary": ROLES[label], "primary": {"section": use["evidence_section"]}}}
    return roles


def handover(before, proof):
    blocks = before.decode().split("\n\n")
    for old, new in (("**449 tool families**", "**450 tool families**"), ("189 native Java families", "190 native Java families"),
                     ("136 missing labels", "134 missing labels"), ("sklearn-pls/REGISTRY.json", "spyrrow/REGISTRY.json")):
        blocks[1] = replace_once(blocks[1], old, new)
    priority, = (i for i, block in enumerate(blocks) if block.startswith("**Next implementation priority.**"))
    require("Spyrrow" in blocks[priority] and "P167" in blocks[priority], "Unexpected preceding priority")
    blocks[priority] = ("**Next implementation priority.** P079 used SPRINTER to infer clonal copy-number profiles "
                        "and assign S- and G2-phase cells from single-cell DNA sequencing. Start with the authors’ "
                        "public processed data and compare phase and clone assignments against their reported results. "
                        "Raw TRACERx and PEACE patient sequencing requires controlled access. "
                        "[Paper](https://doi.org/10.1038/s41588-024-01989-z) · "
                        "[Study software](https://github.com/zaccaria-lab/sprinter) · "
                        "[Processed study data](https://zenodo.org/records/13754279)")
    blocks.insert(2, proof["headline"] + " " + PENDING + " [Spyrrow results and deposited-data comparison](spyrrow/P167.md)")
    return "\n\n".join(blocks).encode()


def transition(base, proof):
    before, papers, tools, summary, ledger, providers, registry, prior, notice = read_baseline(base)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    require(registry == "docs/literature/sklearn-pls/REGISTRY.json" and notice == "sklearn-pls-notice",
            "Unexpected preceding catalog")
    expected = dict(papers=250, named_labels=608, reviewed_uses=3138, pending_uses=0,
                    native=189, upstream=260, scoped_families=449, missing_labels=136)
    require(all(prior[k] == v for k, v in expected.items()), "Unexpected preceding counts")
    extension = summary["released_code_extension"]
    require(extension["combined_distinct_tools"] == 620 and extension["combined_documented_observations"] == 3152,
            "Unexpected combined catalog")
    next_tool, = (t for t in tools if t["id"] == "sprinter")
    require(next_tool["papers"] == ["P079"] and next_tool["implementation_status"] == "missing",
            "Next human tumor study priority has changed")
    roles = apply_paper_roles(base, papers, ledger, proof)
    groups = []
    for label in ROLES:
        tool, = (t for t in tools if t["id"] == label)
        provider, = (t for t in providers if t["id"] == label)
        require(tool["papers"] == ["P167"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
                "Unexpected old coverage: " + label)
        scope = OPERATION + " " + PENDING if label == "spyrrow" else proof["database_note"]
        for row in (tool, provider):
            row.setdefault("superseded_coverage_notes", []).append(row["coverage_note"])
            row["coverage_note"] = scope
        tool.update(implementation_scope=scope, paper_role_coverage={"P167": ROLES[label]},
                    source_roles_reviewed=1, study_validation_note=proof["study_note"] if label == "spyrrow" else scope)
        if label == "spyrrow":
            provider.update(current_coverage=STATUS, existing_source=CLI)
            tool.update(current_coverage=STATUS, existing_source=CLI, implementation_status=STATUS,
                        implementation_source=CLI, current_qualification=SCOPE, current_documentation="docs/" + GUIDE,
                        native_commands=[COMMAND, COMMAND + " --graph p167"], upstream_commands=[COMMAND + " --python EXE"],
                        public_commands=[COMMAND], public_CLI_available=True, global_CLI_dispatch_available=True,
                        project_adapter_available=True, native_workflow_available=True, validation_note=ACTION,
                        tested_paper_operations={"P167":["commu.cn.call"]},
                        pending_paper_operations={"P167":["plot_cell_patch","plot_RNA_on_cell"]},
                        new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
        else:
            source = "tools/literature/spyrrow_sources.py"
            provider.update(current_coverage="existing-lookup", existing_source=source)
            tool.update(current_coverage="existing-lookup", existing_source=source,
                        implementation_status="existing-lookup", implementation_source=source,
                        lookup_commands=["python tools/literature/spyrrow_sources.py --italk-only --out NEW_DIR"],
                        current_documentation="docs/" + GUIDE, database_role_qualification=SCOPE,
                        standalone_package_qualified=False, new_scoped_integration_credit=0,
                        validation_note="The lookup exports all six fields of the 2,649-row 2019 human reference. "
                                        "P167 does not identify the exact iTALK data revision or report a standalone "
                                        "iTALK inference run.")
        groups.append((tool, roles[label]))
    counts = dict(prior, native=190, scoped_families=450, missing_labels=134)
    statuses = Counter(t["implementation_status"] for t in tools)
    require(statuses["existing-lookup"] == 6, "Expected one additional lookup and zero extra family credits")
    summary.update(current_effective_registry=REGISTRY, spyrrow_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(native=counts["native"], scoped=counts["scoped_families"],
            including_existing_adapters=counts["scoped_families"] + statuses["existing-adapter"])
    require(not any(reconcile_named_coverage(tools, providers)["provider_fields_corrected"].values())
            and validate(papers, tools, summary, ledger, providers) == counts, "Catalog counts or provider fields differ")
    scope = dict(status="verified", previous_catalog=base, counts=counts, prior_counts=prior, evidence=proof,
                 plotting_source_inventory=DIR + "P167-PLOTTING-SOURCES.json",
                 applied_papers=["P167"], applied_labels=["spyrrow","italk"], qualified_scope=OPERATION,
                 source_anchors=[{"index":27,"sha256":COMMUNICATION},{"index":29,"sha256":PLOTTING}],
                 database_contribution=proof["database_note"], pending_paper_operations=["plot_cell_patch","plot_RNA_on_cell"],
                 required_actions=ACTION, new_article_observations=0, new_lookup_labels=1, new_scoped_integration_credit=1,
                 new_native_family_credit=1, new_upstream_family_credit=0)
    docs = (papers, tools, summary, ledger, providers, scope)
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], REGISTRY, SCOPE], docs)}
    after[HANDOVER] = handover(before[HANDOVER], proof)
    before[HISTORY] = raw_git(base, HISTORY)
    after[HISTORY] = replace_once(before[HISTORY].decode(), "# Native Spyrrow communication component\n",
        "# Native Spyrrow communication component\n\n**Current release.** The packaged communication operation "
        "and P167 study comparison are now available. The validation below describes the earlier development "
        "component. [Current Spyrrow guide](spyrrow/README.md)\n").encode()
    census = ("250 papers · 620 distinct names · 450 validated families (190 native, 260 upstream) · "
              "3,152 documented observations · 134 missing article-text labels")
    banner = ("Spyrrow communication in human lymphoma", census, proof["headline"] + " " + PENDING, ACTION,
              GUIDE, "spyrrow-communication-notice", notice)
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, banner))
    marker = "(t.tool_id==='scikit-learn'&&['P014','P024'].includes(p.paper_id))?'<p>'+esc(t.implementation_scope_note)"
    updated = marker.replace(")?'", ")||(p.paper_id==='P167'&&['spyrrow','italk'].includes(t.tool_id))?'")
    after[META[8]] = replace_once(after[META[8]].decode(), marker, updated).encode()
    update_checksums(before, after)
    return before, after, scope


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default=BASE, help="Frozen catalog commit preceding the P167 implementation")
    parser.add_argument("--study", required=True, help="Immutable Spyrrow science commit")
    mode = parser.add_mutually_exclusive_group(required=True)
    for name in ("plan", "apply", "check"):
        mode.add_argument("--" + name, action="store_true")
    options = parser.parse_args()
    old, new, scope = transition(options.base, qualification(options.study))
    if not options.plan:
        update_outputs(ROOT, DATA, SUMS, old, new, options.apply)
    print(json.dumps(dict(commit=options.study, counts=scope["counts"], files=sorted(new))))
