"""Register source-reviewed graph operations for four studies and admit the validated igraph family."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import igraph_sources as sources
import msigdbr_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "55b9a35c181f7e1b3d0d9de07f83353cf3322b1d"
DIR = "docs/literature/igraph/"
REGISTRY = DIR + "REGISTRY.json"
SOURCE = DIR + "SOURCE-ROLES.json"
QUAL = DIR + "BUILD.json"
GUIDE = "literature/igraph/STUDY-ROLES.md"
NOTICE = "igraph-network-methods-notice"
HANDOVER = previous.HANDOVER
MISSING_SCOPE = {
    "ggraph": "The studies use ggraph to render networks. The original rendering operation awaits qualification.",
    "rann": "P051 uses RANN for spatial nearest-neighbor search. This search awaits qualification.",
    "influential": "P032 reports use in network visualization. The source does not specify a centrality statistic. The package awaits qualification.",
    "tidygraph": "P100 calls as_tbl_graph on an attributed igraph before plotting. A qualified tidygraph conversion awaits implementation.",
}
SCOPE = ("Construct and prune weighted bipartite graphs from incidence matrices, construct directed or undirected attributed "
         "graphs from supplied tables and calculate degree. The original R 2.1.1 Louvain stage accepts a supplied graph.")


def totals():
    old = previous.totals()
    return dict(old, observations=old["observations"] + 9, reviewed_uses=old["reviewed_uses"] + 9,
                named_labels=old["named_labels"] + 5, provider_definitions=old["provider_definitions"] + 5,
                missing_labels=old["missing_labels"] + 4, scoped_families=old["scoped_families"] + 1,
                native=old["native"] + 1)


def qualification():
    def read(name):
        return json.loads((ROOT / DIR / name).read_bytes())
    build = read("BUILD.json")
    jar = build["packaged_jar_sha256"]
    require(jar and build["targeted_tests"]["org.jlinalg.cli.IgraphConstructorsTest"]["tests"] >= 8 and
            all(t["errors"] == t["failures"] == t["skipped"] == 0 for t in build["targeted_tests"].values()), "Invalid packaged build")
    original = build["synthetic_original_controls"]
    require(set(original) == {"1.2.7", "2.0.3", "2.1.4"} and
            all(outcome == "three tables identical" for version in ("2.0.3", "2.1.4") for outcome in original[version]["cases"].values()),
            "Original constructor controls differ")
    p032 = read("P032-QUALIFICATION.json")
    require(p032["packaged_jar_sha256"] == jar and p032["comparison_igraph_version"] == "2.3.1"
            and p032["reported_igraph_version"] is None and len(p032["cases"]) == 5
            and sum(c["input_vertex_table"] for c in p032["cases"]) == 2
            and all(all(c[k] for k in ("all_edge_rows_and_attributes_identical", "all_vertex_rows_and_attributes_identical",
                                       "all_in_out_total_degrees_identical", "verified_bytewise")) for c in p032["cases"]),
            "P032 original and native directed graph comparison differs")
    require(p032["source_error_preserved"]["cached_error"] == "#NAME?", "Released workbook header changed")
    study = read("P055-P100-QUALIFICATION.json")
    louvain = read("LOUVAIN-CONTROLS.json")
    verify_study_controls(study, louvain, jar)


def verify_study_controls(study, louvain, jar):
    # Study-specific receipt fields are checked alongside the original software controls.
    require(study["native_jar_sha256"] == jar and study["status"] == "passed", "Study constructor build differs")
    require(set(study["studies"]) == {"P055", "P100"}, "Study scope differs")
    for pid, version, targets in (("P055", "1.2.7", {"inclusive", "strict"}), ("P100", "2.0.3", {"directed"})):
        record = study["studies"][pid]
        require(record["igraph"] == version and set(record["cases"]) == targets, "Release or boundary differs: " + pid)
        for result in record["cases"].values():
            require(all(result[k] == "passed" for k in ("ordered_edges_and_attributes", "ordered_vertices_and_attributes",
                    "all_vertex_degrees", "missing_value_positions")) and result["maximum_numeric_difference_in_ulps"] <= 1,
                    "Study table comparison differs: " + pid)
            if pid == "P055":
                require(result["published_red_label_membership"], "Published core membership differs")
    require(louvain["jar_sha256"] == jar and louvain["source_version"] == "2.1.1" and
            louvain["source_archive_sha256"] == "c4831c306e80c28b5851d8d4bc5b1827f04cea8b9d628e1b747d2783bc65d2d3",
            "Louvain build or source differs")
    success = {"karate", "weighted_auto", "weighted_none", "weighted_jaccard", "isolates"}
    failures = {"negative": 2, "missing_library": 3}
    cases = {c["case"]: c for c in louvain["cases"]}
    require(set(cases) == success | failures.keys() and len(cases) == len(louvain["cases"]), "Louvain control scope differs")
    for case in success:
        row = cases[case]
        require(row["exit"] == 0 and row["all_original_bytes_identical"] and row["membership_rows"] > 0 and row["summary_rows"] > 0,
                "Louvain control differs: " + case)
    for case, code in failures.items():
        row = cases[case]
        require(row["exit"] == code and row["warnings_present"] and row["result_absent"], "Louvain rejection differs: " + case)


def integrate(tid, definition, records):
    members = sorted(records)
    if tid == "igraph":
        return dict(definition, papers=members, paper_count=len(members), implementation_status="native-subset-validated",
                    implementation_scope=SCOPE, implementation_source=definition["existing_source"],
                    source_role_qualification=SOURCE, source_roles_reviewed=len(records), current_documentation="docs/" + GUIDE,
                    current_qualification=QUAL, original_component_command="igraph louvain",
                    original_component_qualification=DIR + "LOUVAIN-CONTROLS.json", original_component_family_credit=0,
                    public_CLI_available=True, global_CLI_dispatch_available=True, new_scoped_integration_credit=1,
                    new_native_family_credit=1, new_upstream_family_credit=0,
                    validation_note="Original graph constructors, three public study-table comparisons and independent original Louvain controls.")
    return dict(definition, papers=members, paper_count=len(members), implementation_status="missing",
                implementation_scope=MISSING_SCOPE[tid], implementation_source=None, source_role_qualification=SOURCE,
                source_roles_reviewed=len(records), validation_note=MISSING_SCOPE[tid])


def register(papers, ledger, tool, records):
    tid = tool["id"]
    prepared = {}
    locators = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in records:
            continue
        role = records[pid]
        anchor = role["primary"]
        require(role["review_disposition"] == "direct" and not any(v["tool_id"] == tid for v in paper["tools"]),
                "Duplicate or contextual paper observation")
        if anchor["evidence_source_kind"] == "primary-author-code":
            kind = "primary-author-code"
            locator = anchor["evidence_locator"] + ", lines " + str(anchor["line_start"]) + "–" + str(anchor["line_end"])
            anchors = [*role["named_paragraphs"], anchor]
            selection = "verified-original-author-code"
        else:
            kind = "primary-jats"
            locator = paper["fulltext_url"] + " (article body paragraph " + str(anchor["paragraph_index"]) + ")"
            anchors = role["named_paragraphs"]
            selection = "individually-reviewed-complete-named-context-census"
        locators[pid] = dict(evidence_source_kind=kind, evidence_locator=locator, evidence_selection=selection,
                             usage_context="published-graph-method")
        paper["tools"].append(dict(tool_id=tid, tool=tool["name"], evidence_paragraph_sha256=anchor["paragraph_sha256"],
                                   **locators[pid]))
        prepared[pid] = dict(role, named_paragraphs=anchors)
    rendered = review_uses(papers, ledger, tid, prepared, SOURCE)
    for p in papers:
        if p["paper_id"] not in records:
            continue
        use = next(u for u in p["tools"] if u["tool_id"] == tid)
        review = next(r for r in ledger["reviews"] if r["tool_id"] == tid and r["pmcid"] == p["pmcid"])
        for target in (use, review):
            target.update(locators[p["paper_id"]])
            target["source_role_qualification"] = dict(record=SOURCE, attribution=target["evidence_source_kind"], disposition="direct")
            if "author_code_anchor" in records[p["paper_id"]]:
                target["additional_study_evidence"] = sources.CODE_RECEIPT
    return rendered


def transition(cache):
    qualification()
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY, HANDOVER]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "msigdbr predecessor differs")
    source = sources.census(papers, cache)
    groups = []
    for tid, (name, pattern, role) in sources.DEFINITIONS.items():
        require(all(t["id"] != tid and t["name"].casefold() != name.casefold() for t in registry + tools), "Existing provider: " + tid)
        direct = {pid: r for pid, r in source["roles"][tid].items() if r["review_disposition"] == "direct"}
        definition = dict(id=tid, name=name, pattern=pattern, role=role,
            current_coverage="native-subset-validated" if tid == "igraph" else "missing",
            existing_source="src/main/java/org/jlinalg/cli/IgraphCli.java" if tid == "igraph" else None,
            coverage_note=SCOPE if tid == "igraph" else MISSING_SCOPE[tid])
        registry.append(definition)
        item = integrate(tid, definition, direct)
        tools.append(item)
        groups.append((item, register(papers, ledger, item, direct)))
    counts = Counter(t["implementation_status"] for t in tools)
    expected = totals()
    summary.update(current_effective_registry=REGISTRY, distinct_named_tools=len(tools), implementation_status_counts=dict(counts),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers), reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=expected["pending_uses"], igraph_qualification=QUAL, graph_method_roles=SOURCE)
    summary["integration_family_counts"].update(scoped=expected["scoped_families"], native=expected["native"],
                                               including_existing_adapters=expected["scoped_families"] + counts["existing-adapter"])
    require(validate(papers, tools, summary, ledger, registry) == expected, "Updated totals differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY, SOURCE], [papers, tools, summary, ledger, registry, source])}
    title = "Graph construction, community detection and network visualization"
    notice = (title,
              f"250 papers · {expected['named_labels']} named tools · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['reviewed_uses']:,} of "
              f"{expected['observations']:,} observations reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              "Native igraph construction and degree, together with the original Louvain stage, qualify one family. Four studies have direct igraph evidence. Four adjacent packages await validation.",
              "Use the source vertex order, directedness, edge attributes and cutoffs for the graph being analyzed. Louvain also requires the supplied graph, resolution and random state. See the study-specific replay limits.",
              GUIDE, NOTICE, previous.NOTICE)
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice, guide_label="Graph methods, study sources and verification"))
    handover = before[HANDOVER].decode()
    changes = [("**279 tool families**", "**280 tool families**"), ("58 native Java families", "59 native Java families"),
               ("2,862 paper–tool observations, 2,804", "2,871 paper–tool observations, 2,813"),
               ("501 named tools, including 201 missing labels", "506 named tools, including 205 missing labels"),
               ("[Effective registry](msigdbr/REGISTRY.json)", "[Effective registry](igraph/REGISTRY.json)"),
               ("Validate the igraph operations reported in P055, P100 and P051 against the available study inputs. [Next priority and replay limits](igraph/NEXT.md)",
                "The igraph commands cover graph construction, degree and Louvain on a supplied graph. Source reviews include four papers and distinguish graph construction from nearest-neighbor search and plotting. [Study roles](igraph/STUDY-ROLES.md) · [Graph comparisons](igraph/STUDIES.md) · [P032 directed graphs](igraph/P032.md) · [P051 reconstruction](igraph/P051.md)")]
    for old, new in changes:
        require(handover.count(old) == 1, "Handover baseline changed")
        handover = handover.replace(old, new)
    after[HANDOVER] = handover.encode()
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    old, new = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(totals(), indent=2))
