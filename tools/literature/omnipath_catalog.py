"""Audit OmniPath resource use in the fixed 250-paper cohort and qualify its bounded public commands."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import mapmycells_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "8e9b0a8a1f13037b0bcfdf0460d06200033db571"
TOOL = "omnipath"
DIR = "docs/literature/omnipath/"
SOURCE, SCOPE, REGISTRY = [DIR + f for f in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
GUIDE = "literature/omnipath/WORKFLOW.md"
NOTICE = "omnipath-interactions-notice"
ENTRY = "src/main/java/org/jlinalg/cli/OmniPathCli.java"
COMPARISONS = {"P010": "P010.json", "P169": "P169-COMPARISON.json"}
EVIDENCE = ["BUILD.json", *COMPARISONS.values(), "P010-SOURCES.json", "P010-DIAGNOSTICS.json", "DIRECTION-WARNING.json", "P169-FOLLOWUP-JAR.json",
            "P010-REFERENCES.json", "P010-RUNTIME.json", "P169-REFERENCES.json", "P169-QUERY-RESOLUTION.tsv"]
RELATED = {"dorothea", "oncoenrichr"}
NAME_RX = re.compile(r"\bomni[\s-]*path(?:db|r)?(?=\b|\d)", re.I)
API_RX = re.compile(r"\bpypath\b|import_intercell_network|intercell_network_from_", re.I)
RELATED_RX = re.compile(r"\b(?:do[ -]?ro[ -]?thea|onco[ -]?enrichr)(?=\b|\d)", re.I)
PAPER_RX = re.compile(r"omnipath|10\.1038/nmeth\.4077|10\.15252/msb\.20209923", re.I)
ANCHORS = {"P010": (96, "f9c422f4b10222c4d49f8c638b42bff23691fe2deee0963a0edccef563e75de9", "CR76"),
           "P169": (51, "23eafa4ba6db3f74dc7d7546cea631ce8377f3f22ede4e3be2431aacd14d8da9", "CR80")}
USES = {
    "P010": "The authors used Squidpy with OmniPath and CellPhoneDB to examine candidate ligand–receptor interactions at each time point. Their downstream temporal analysis used Spearman correlation and Bonferroni correction.",
    "P169": "The study used OmniPath and DoRothEA as sources of transcription-factor–target evidence for candidate colorectal cancer risk genes. The authors reported using oncoEnrichR v1.4.2.1 for the gene-list analysis."
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def read(path):
    return json.loads((ROOT / path).read_bytes())


def totals():
    previous = prior.totals()
    return dict(previous, scoped_families=previous["scoped_families"] + 1, native=previous["native"] + 1,
                missing_labels=previous["missing_labels"] - 1)


def audit(cache, cohort):
    verify_fixed_cohort(ROOT, ROOT / DATA, cohort)
    roles, cited, apis, related_mentions = {}, {}, {}, {}
    for paper in cohort:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(sha(raw) == paper["xml_sha256"], "Article source changed: " + pid)
        xml = ET.fromstring(raw)
        body = paragraphs(xml)
        mentions = [r for r in body if NAME_RX.search(r["text"])]
        other_hits = [r["paragraph_index"] for r in body if RELATED_RX.search(r["text"])]
        if other_hits:
            related_mentions[pid] = other_hits
        candidates = [r["paragraph_index"] for r in body if API_RX.search(r["text"])]
        references = sorted({r.get("id") for r in xml.findall(".//ref-list/ref") if PAPER_RX.search("".join(r.itertext()))})
        if candidates:
            apis[pid] = candidates
        if references:
            cited[pid] = references
        if not mentions:
            continue
        require(pid in ANCHORS and len(mentions) == 1, "Review additional text matches before admitting more uses")
        index, expected, ref = ANCHORS[pid]
        row = mentions[0]
        old, = [entry for entry in paper["tools"] if entry["tool_id"] == TOOL]
        require(old["evidence_paragraph_index"] == row["paragraph_index"] == index and
                sha(row["text"].encode()) == old["evidence_paragraph_sha256"] == expected and
                references == [ref], "Review changed named role or citation")
        if pid == "P010":
            require(all(w in row["text"] for w in ("Squidpy", "CellPhoneDB", "Spearman", "Bonferroni")),
                    "Review ligand–receptor source boundary")
            use = {"species_context": "mouse", "resource_context": "Squidpy ligand–receptor inference",
                   "primary_cited_resource_id": 76,
                   "downstream_operations": ["temporal Spearman correlation", "Bonferroni correction"],
                   "previous_scope": "docs/literature/SQUIDPY_WORKFLOWS.md"}
        else:
            context, = [r for r in body if r["paragraph_index"] == 50]
            require("oncoEnrichR" in context["text"] and "v1.4.2.1" in context["text"] and
                    sha(context["text"].encode()) == "28d71cf404534fc00e29007cb45e0002d11facd89a5cc7899c68ef79c20348ff" and
                    "DoRothEA" in row["text"] and "TCGA" in row["text"], "Review regulator-resource context")
            use = {"species_context": "human", "resource_context": "gene evidence in the oncoEnrichR analysis",
                   "reported_parent_package": "oncoEnrichR v1.4.2.1", "parent_method_paragraph": 50,
                   "parent_method_sha256": sha(context["text"].encode()), "primary_cited_resource_id": 80,
                   "evidence_sources": ["curated literature", "ChIP-seq", "binding-site motifs", "expression inference"],
                   "expression_contexts": ["TCGA tumors", "GTEx normal tissues"]}
        roles[pid] = {"paper_doi": paper["doi"], "pmcid": paper["pmcid"], "fulltext_url": paper["fulltext_url"],
                      "xml_sha256": paper["xml_sha256"], "section": row["section"], "paragraph_index": index,
                      "paragraph_sha256": expected, "use_summary": USES[pid],
                      "article_reported_OmniPath_software_version": None, "article_reported_database_release": None, **use}
    require(set(roles) == set(ANCHORS) and cited == {k: [v[2]] for k, v in ANCHORS.items()} and not apis and
            related_mentions == {"P169": [16, 50, 51]},
            "Additional references, text or API names require independent role review")
    other = {key: [(p["paper_id"], r) for p in cohort for r in p["tools"] if r["tool_id"] == key] for key in sorted(RELATED)}
    require(all(len(rows) == 1 and rows[0][0] == "P169" for rows in other.values()), "Review other studies' related roles")
    related = {}
    for key, rows in other.items():
        pid, row = rows[0]
        ix = 51 if key == "dorothea" else 50
        digest = roles[pid]["paragraph_sha256" if key == "dorothea" else "parent_method_sha256"]
        require(row["evidence_paragraph_index"] == ix and row["evidence_paragraph_sha256"] == digest,
                "Adjacent P169 role changed: " + key)
        related[key] = {"paper": pid, "paragraph_index": ix, "paragraph_sha256": digest, "separate_family_credit": 0}
    return {"articles_checked": len(cohort), "source_catalog": BASE, "distinct_paper_tool_uses": len(roles),
            "roles": roles, "resource_name_pattern": NAME_RX.pattern, "additional_client_name_or_API_matches": apis,
            "resource_citation_search": PAPER_RX.pattern, "reference_matches": cited,
            "related_name_search_all_articles": related_mentions, "related_P169_uses": related,
            "prior_cross_paper_review": "docs/literature/CELLPHONEDB_WORKFLOWS.md"}


def source_record(cache, apply):
    result = audit(cache, json.loads(baseline(META[0])))
    expected, path = encode(result), ROOT / SOURCE
    if apply and not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        with path.open("xb") as handle:
            handle.write(expected)
    require(path.is_file() and path.read_bytes() == expected, "Compact source record differs from the 250 primary articles")
    return result


def handover(raw, n, detail, action):
    heading, intro, body = raw.decode().split("\n\n", 2)
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"),
                          ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing predecessor count: " + old)
        intro = intro.replace(old, template.format(n[key]))
    previous_registry = prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(previous_registry) == 1, "Missing prior effective registry")
    intro = intro.replace(previous_registry, REGISTRY.removeprefix("docs/literature/"))
    blocks = body.split("\n\n")
    require(sum(s.startswith("**Implement OmniPath next.**") for s in blocks) == 1, "Missing prior OmniPath queue")
    blocks = [s for s in blocks if not s.startswith("**Implement OmniPath next.**")]
    priority = ("**Implement fgbio next.** Two studies pinned this MIT-licensed tool. Start with P137’s v1.3.0 "
                "one-edit adjacency grouping of UMI-tagged reads and minimum mapping quality 30. Compare the complete "
                "molecular groups with the original JAR and its published expected groups, then test P036’s v2.2.1 "
                "duplex pipeline with suitable reads. P036’s original reads require EGA access. MaxQuant (6 papers) "
                "remains skipped pending a licensed archive. Guppy (5) needs a basecaller and raw signal, DRAGEN (4) "
                "needs a licensed platform and compatible inputs, and ColabFold (4) needs its prediction backend and a "
                "comparable original result. [P137](https://doi.org/10.1038/s41588-025-02349-1) · "
                "[v1.3.0 grouping control](https://github.com/fulcrumgenomics/fgbio/blob/e172300a9423b3afccb4ef4f69a58e55ba10b4d4/src/test/scala/com/fulcrumgenomics/umi/GroupReadsByUmiTest.scala) · "
                "[P036](https://doi.org/10.1038/s41586-025-09792-4)")
    note = detail + " " + action + " [Commands and comparisons](omnipath/WORKFLOW.md)"
    return "\n\n".join([heading, intro, note, priority, *blocks]).encode()


def check_build(build):
    require(build["status"] == "PASS" and build["jar_bytes"] > 0 and re.fullmatch(r"[a-f0-9]{64}", build["jar_sha256"]),
            "Missing successful, identifiable packaged build")
    producers = build["qualified_producers"]
    require(len(producers) == 2 and len({row["jar_sha256"] for row in producers}) == 2 and
            producers[0]["source_commit"] == "8835dd53290e4e13258b7805576bda84191634ab" and
            (producers[-1]["jar_sha256"], producers[-1]["jar_bytes"]) == (build["jar_sha256"], build["jar_bytes"]),
            "Missing original scientific producer or the release with the direction warning")
    for path, expected in build["sources"].items():
        require(sha((ROOT / path).read_bytes()) == expected, "Packaged source revision differs: " + path)
    driver = "org/jlinalg/omics/omnipath/intercell.py"
    classes = ("OmniPathCli", "OmniPathLigrec", "OmniPathTfTargets", "OmniPathTable")
    require(all("org/jlinalg/cli/" + k + ".class" in build["packaged"] for k in classes) and
            build["packaged"][driver] == build["sources"]["src/main/resources/" + driver] and
            ENTRY in build["sources"] and "src/main/java/org/jlinalg/cli/JLinAlgCli.java" in build["sources"],
            "Missing public dispatch, native operations or original client driver")
    require(sum(t["tests"] for t in build["tests"].values()) >= 8 and
            all(not any(t[f] for f in ("skipped", "failures", "errors")) for t in build["tests"].values()),
            "Incomplete focused native command controls")
    required = {"global_help": 0, "native_min": 0, "native_all": 0, "native_tf_target": 0, "no_clobber": 2,
                "bad_complex_policy": 2, "missing_resource": 3, "missing_interpreter": 3, "missing_client_in_existing_python": 3}
    require(all(build["packaged_checks"].get(k) == v for k, v in required.items()),
            "Packaged normal results, failures or actionable skips changed")


def check_p010(r, build):
    require(r["status"] == "PASS" and r["jar_sha256"] == build["jar_sha256"] and
            r["original_squidpy"] == "1.6.1" and r["comparison_client"] == "omnipath 1.0.12",
            "P010 comparison used a different package, original client or Squidpy")
    m = r["matrix"]
    require((m["cells"], m["features"], m["stored_entries"]) == (1255473, 4432, 272853473), "Pooled study input changed")
    pins = {"academic": (None, "academic", 12210, 45, {"min": 1284, "all": 1293}),
            "cellphonedb": ("CellPhoneDB", "commercial", 483, 48, {"min": 24, "all": 26})}
    require(len(r["captures"]) == len(pins) and {c["name"] for c in r["captures"]} == pins.keys(), "Missing network comparison")
    groups = {}
    for c in r["captures"]:
        resource, lic, rows, cols, pairs = pins[c["name"]]
        net, providers = c["original_network"], c["providers"]
        require(c["license_request"] == lic and c["resource_filter"] == resource and c["packaged_network_bytes_equal"] and
                (net["rows"], net["columns"]) == (rows, cols) and net["bytes"] > 0, "Incomplete original network comparison")
        require(set(providers) == {"interactions", "transmitters", "receivers"} and
                all(p["rows"] > 0 and p["bytes"] > 0 and re.fullmatch("[0-9a-f]{64}", p["sha256"]) for p in providers.values()) and
                c["input_directed"] + c["input_undirected"] == providers["interactions"]["rows"], "Changed provider capture")
        require({x["complex_policy"]: x["pairs"] for x in c["controls"]} == pairs and len(c["controls"]) == len(pairs),
                "Incomplete native ligand–receptor controls")
        for x in c["controls"]:
            require(x["pair_order_equal"] and x["all_evidence_fields_equal"] and x["downstream_json_equal"] and
                    x["evidence_cells_checked"] == x["pairs"] * cols, "An ordered pair or original evidence field differs")
        groups[c["name"]] = {"resource_filter": resource, "license_request": lic, "network_rows": rows,
                             "columns": cols, "expressed_pairs_by_complex_policy": pairs}
    return groups


def check_p169(r, build):
    require(r["status"] == "PASS" and r["jar_sha256"] == build["jar_sha256"] and r["all_16_ordered_tables_exact"] and
            not r["complete_historical_figure_reproduced"], "P169 package, completeness or historical scope differs")
    runtime = r["runtime"]
    require(runtime["shipped_R_source_matches_tag"] and runtime["minimum_confidence"] == "D" and
            runtime["galaxy_wrapper_version"] == "1.4.2.1" and runtime["engine_version"] == "1.4.2" and
            runtime["toolshed_changeset"] == "023155e2e66c" and runtime["source_commit"] == "3a42581a7fdf90ff33d955b0b8135f71217412ec" and
            runtime["historically_matched_direct_runtime"]["R"] == "4.3.1" and runtime["all_direct_output_files_same_across_both_runtimes"] and
            re.fullmatch("[a-f0-9]{64}", runtime["oci_manifest_sha256"]),
            "Missing original oncoEnrichR wrapper, R source, database or confidence level")
    require(r["query_resolution_sha256"] == sha((ROOT / DIR / "P169-QUERY-RESOLUTION.tsv").read_bytes()),
            "Published query resolution differs from the original input ledger")
    counts = {}
    replay = read(DIR + "P169-FOLLOWUP-JAR.json")
    require(replay["status"] == "PASS" and replay["native_TF_class_byte_identical"] and replay["all_16_ordered_tables_exact"] and
            replay["normal_entrypoint_executions"] == 4 and len(replay["actual_scientific_tables_sha256"]) == 16 and
            replay["followup_jar_sha256"] == build["jar_sha256"] and replay["original_producer_sha256"] == build["qualified_producers"][0]["jar_sha256"] and
            replay["class_sha256"] == {k: v for k, v in build["packaged"].items() if "OmniPathTfTargets" in k},
            "Incomplete replay of the two collections and queries on the release artifact")
    for name, expected, resolved in (("figure4", 208, 205), ("figure4_and_supplementary_table6", 406, 379)):
        query = r["queries"][name]
        require(query["published_inputs"] == expected and query["resolved_symbols"] == resolved and
                set(query["collections"]) == {"global", "pancancer"}, "Figure/table queries or collections are incomplete")
        counts[name] = {}
        for collection, result in query["collections"].items():
            tables = result["tables"]
            replay_key = ("original-" if name == "figure4" else "original-union-") + collection
            require(set(tables) == {"tf-targets.tsv", "one-endpoint.tsv", "network-edges.tsv", "network-nodes.tsv"} and
                    all(v["ordered_exact"] is True and v["rows"] > 0 and v["fields"] > 0 for v in tables.values()) and
                    replay["rows_per_table"][replay_key] == {k: v["rows"] for k, v in tables.items()},
                    "P169 original report, one-endpoint associations or bounded display graph differs")
            require(result["execution"]["exit"] == 0 and result["execution"]["jar_sha256"] == build["jar_sha256"],
                    "P169 table producer was not verified")
            require(sum(result["queryset_overlap_counts"].values()) == tables["tf-targets.tsv"]["rows"],
                    "P169 overlap strata do not cover the complete output")
            panel = result["complete_both_endpoint_annotation"]
            require(0 <= panel["matching_published_node_labels"] <= panel["published_readable_node_labels"] and
                    0 <= panel["matching_selected_figure_edges"] <= panel["independently_read_figure_edge_directions_and_modes"] and
                    panel["published_readable_node_labels"] == len(panel["visible_labels_absent_from_candidate"]) +
                    panel["matching_published_node_labels"], "P169 figure comparison does not account for readable labels")
            counts[name][collection] = {"tables": {k: v["rows"] for k, v in tables.items()},
                                       "matched_visible_nodes": panel["matching_published_node_labels"],
                                       "visible_nodes": panel["published_readable_node_labels"],
                                       "checked_directed_edges": panel["independently_read_figure_edge_directions_and_modes"],
                                       "matched_directed_edges": panel["matching_selected_figure_edges"]}
    return counts


def check_directions(build, captures):
    r = read(DIR + "P010-DIAGNOSTICS.json")
    release = read(DIR + "DIRECTION-WARNING.json")
    require(r["status"] == release["status"] == "PASS" and r["jar_sha256"] == release["jar_sha256"] == build["jar_sha256"],
            "Missing release-specific direction diagnostics")
    require(set(release["cases"]) == {c["name"] for c in captures}, "Missing release-warning control")
    for capture in captures:
        w = release["cases"][capture["name"]]
        mixed = capture["input_directed"] > 0 and capture["input_undirected"] > 0
        require(w["directed_input_rows"] == capture["input_directed"] and w["undirected_input_rows"] == capture["input_undirected"] and
                w["output_byte_identical"] and w["original_network_sha256"] == capture["original_network"]["sha256"] and
                w["warnings_file_present"] is mixed and w["console_warning"] is mixed,
                "Direction diagnostics differ from the restored scientific input, output or user-facing warning")
    cases = r["cases"]
    for name, rows, returned in (("directed", 1982, 1648), ("undirected", 1064, 483), ("mixed", 3046, 483)):
        case = cases[name]
        require((case["exit"], case["input_rows"], case["returned_rows"]) == (0, rows, returned) and
                case["warnings_file_present"] is (name == "mixed") and case["console_warning"] is (name == "mixed"),
                "Original direction diagnostic changed: " + name)
    for name, exit_code in (("bad-direction", 2), ("missing-runtime", 3)):
        require(cases[name]["exit"] == exit_code and cases[name]["scientific_output_absent"],
                "Invalid requests must produce an actionable failure or skip")
    observed = cases["direction_check"]
    require(observed["mixed_returned_exactly_undirected_id_symbol_pairs"] and
            observed["directed_only_pairs_absent_from_mixed"] == 1644 and
            observed["directed_only_unique_id_symbol_pairs"] == 1648 and observed["undirected_only_unique_id_symbol_pairs"] == 483,
            "Mixed-direction warning does not reflect the actual identifier pairs")
    return observed


def check_sources():
    authors = read(DIR + "P010-SOURCES.json")
    require(authors["paper_doi"] == "10.1038/s41586-025-09873-4" and authors["analysis_commit"] == "ca4d6a5a840c2f429c34ee8373d52145c9c1da76" and
            "squidpy==1.6.1" in authors["declared_environment"]["matched_assay_dependency_pins"] and len(authors["notebooks"]) == 2,
            "Missing the two study notebooks or their declared analysis environment")
    runtime = read(DIR + "P010-RUNTIME.json")
    require(runtime["status"] == runtime["pip_check"] == "PASS" and runtime["comparison_python"] == "3.9.21" and
            runtime["comparison_versions"]["squidpy"] == "1.6.1" and runtime["comparison_versions"]["omnipath"] == "1.0.12" and
            runtime["deployment"]["client"] == "1.0.12" and all(s["installed_file_matches_original_wheel"] for s in
            runtime["package_wheels"].values()), "Unverified original Squidpy/OmniPath environment")
    for name, lock in runtime["locks"].items():
        require(sha((ROOT / DIR / name).read_bytes()) == lock["sha256"], "Runtime lock changed: " + name)
    p010 = read(DIR + "P010-REFERENCES.json")
    p169 = read(DIR + "P169-REFERENCES.json")
    require(p010["status"] == p169["status"] == "PASS" and len(p010["files"]) == 6 and len(p169["files"]) == 3,
            "Study input restoration records are incomplete")
    for files, flag in ((p010["files"], "full_generation_readback_verified"), (p169["files"].values(), "complete_generation_readback_verified")):
        for record in files:
            require(record[flag] and record["bytes"] > 0 and re.fullmatch("[0-9a-f]{64}", record["sha256"]) and
                    record["uri"] + "#" + str(record["generation"]) in record["restore"], "Missing generation-bound input restoration")


def qualify():
    build = read(DIR + "BUILD.json")
    check_build(build)
    check_sources()
    expression = read(DIR + COMPARISONS["P010"])
    p010 = check_p010(expression, build)
    mixed = check_directions(build, expression["captures"])
    p169 = check_p169(read(DIR + COMPARISONS["P169"]), build)
    paper_notes = {
        "P010": ("On the complete pooled mouse expression matrix, the packaged operations reproduced two original network "
                 "tables and the ordered pairs under Squidpy 1.6.1’s min and all complex policies. The original client "
                 "returned only the undirected pairs on mixed CellPhoneDB inputs. The comparisons used "
                 "dated reference captures, uppercased symbols and the original OmniPath 1.0.12 client. The paper’s "
                 "historical database, per-time-point inference and temporal statistics remain outside this qualification."),
        "P169": ("The native TF-target command matched all 16 original ordered tables for two public gene lists and the "
                 "global and pan-cancer collections. These include one-endpoint evidence and both-endpoint display networks. "
                 "The union’s pan-cancer set recovered 31 of 31 readable Supplementary Figure 7 labels and its global set recovered "
                 "49 of 50. Both contained extra candidates. The exact supplementary figure network, provider-specific attribution and "
                 "TF-activity scores would require separate evidence.")}
    detail = ("OmniPath now prepares expression-supported ligand–receptor pairs and source evidence for Squidpy, and "
              "reports transcription-factor–target evidence and graph tables from oncoEnrichR collections. Native Java "
              "implements both operations. The packaged original Python client also reconstructs intercellular networks "
              "from three captured resource responses.")
    action = ("Supply dated interaction and annotation snapshots with their resource licenses. SKIP3 identifies a missing "
              "input or runtime. For FAIL2, check required fields, policy and identifiers, then retry in a new directory. "
              "Check WARNINGS.md on successful mixed-direction runs. In the CellPhoneDB control the original client "
              "returned the same 483 pairs as the undirected-only input. Running directed rows separately recovered "
              "1,644 additional pairs. Split inputs by direction and inspect both outputs before interpreting coverage. "
              "The full academic capture contained only directed rows. P010’s historical resource and P169’s exact "
              "figure inputs remain unresolved.")
    require((ROOT / ("docs/" + GUIDE)).is_file(), "Missing guide to supplying or restoring inputs and interpreting results")
    return {"status": "native-subset-validated", "implementation_scope": detail, "required_actions": action,
            "public_commands": ["omnipath ligrec", "omnipath tf-target", "omnipath intercell"],
            "paper_notes": paper_notes, "P010_pooled_preparation": p010, "P169_original_table_comparisons": p169,
            "mixed_direction_diagnostic": mixed,
            "jar_sha256": build["jar_sha256"], "jar_bytes": build["jar_bytes"],
            "evidence_sha256": {f: sha((ROOT / DIR / f).read_bytes()) for f in EVIDENCE}}


def related_scopes(inventory, registry, paper, ledger, methods):
    notes = {
        "dorothea": ("P169 reused DoRothEA and OmniPath regulatory evidence. Use omnipath tf-target for reporting and "
                     "graph tables from the matched oncoEnrichR collections. A separate DoRothEA regulon import would "
                     "require source-specific edges, identifiers and grades. The paper describes regulatory evidence retrieval."),
        "oncoenrichr": ("Use omnipath tf-target for the TF-target reports and display networks from the validated "
                        "global and pan-cancer collections. P169 also used oncoEnrichR v1.4.2.1 for cancer and drug "
                        "associations, synthetic lethality, gene fitness and protein interactions. Those analyses "
                        "remain pending for this package.")}
    for key, note in notes.items():
        tool, = [r for r in inventory if r["id"] == key]
        provider, = [r for r in registry if r["id"] == key]
        require(tool["papers"] == ["P169"] and tool["implementation_status"] == provider["current_coverage"] == "missing",
                "Related family status or P169 membership changed")
        shared = {"family": TOOL, "command": "omnipath tf-target", "source": ENTRY, "evidence": DIR + COMPARISONS["P169"],
                  "guide": "docs/" + GUIDE, "new_family_credit": 0}
        for view in [tool, provider]:
            if view["coverage_note"] not in view.get("superseded_coverage_notes", []):
                view.setdefault("superseded_coverage_notes", []).append(view["coverage_note"])
            view.update(coverage_note=note, shared_validated_operation=shared)
        tool.update(implementation_scope=note, validation_note="See the P169 TF-target comparison for the shared operation.")
        obs, = [r for r in paper["tools"] if r["tool_id"] == key]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == key and r["pmcid"] == paper["pmcid"]]
        for row in (obs, review):
            require(row["evidence_paragraph_sha256"] == methods[key]["paragraph_sha256"], "Changed related P169 observation")
            row.update(implementation_scope_note=note, shared_validated_operation=shared)
    return notes


def transition(cache):
    before = {k: baseline(k) for k in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census differs")
    source = source_record(cache, False)
    roles = source["roles"]
    scope = qualify()
    detail, action, status = scope["implementation_scope"], scope["required_actions"], "native-subset-validated"
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Prior scope or study roster differs")
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, review):
            require(row["evidence_paragraph_sha256"] == role["paragraph_sha256"], "Existing review anchor changed")
            row.update(use_summary=role["use_summary"], implementation_scope_note=scope["paper_notes"][pid],
                       source_role_qualification={"record": SOURCE, "observed_resource_context": role["resource_context"],
                                                  "comparison_record": DIR + COMPARISONS[pid]})
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=detail)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=detail,
                validation_note=action, source_role_qualification=SOURCE, public_CLI_available=True, global_CLI_dispatch_available=True,
                public_commands=scope["public_commands"], current_documentation="docs/" + GUIDE,
                current_qualification=SCOPE, new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    p169, = [paper for paper in papers if paper["paper_id"] == "P169"]
    scope["related_P169_family_notes_without_additional_credit"] = related_scopes(inventory, registry, p169, ledger, source["related_P169_uses"])
    n = totals()
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY, omnipath_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    amended = reconcile_named_coverage(inventory, registry)
    require(not any(amended["provider_fields_corrected"].values()) and validate(papers, inventory, summary, ledger, registry) == n,
            "Unrelated provider records or census changed")
    for rows, oldpath, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(before[oldpath])
        if oldpath == META[7]:
            old = old["reviews"]
        fields = {"shared_validated_operation", "superseded_coverage_notes", "coverage_note", "implementation_scope",
                  "validation_note"} if key == "id" else {"shared_validated_operation", "implementation_scope_note"}
        def before_shared_note(entries):
            return [{k: v for k, v in r.items() if k not in fields} for r in entries if r[key] in RELATED]
        require(before_shared_note(rows) == before_shared_note(old), "Unrelated field of a P169 cross-listed tool changed")
        require([r for r in rows if r[key] not in RELATED | {TOOL}] == [r for r in old if r[key] not in RELATED | {TOOL}],
                "Unrelated rows changed: " + oldpath)
    def unchanged_articles(rows):
        return [dict(p, tools=[{k: v for k, v in r.items() if k not in {"shared_validated_operation", "implementation_scope_note"}}
                               if p["paper_id"] == "P169" and r["tool_id"] in RELATED else r
                               for r in p["tools"] if r["tool_id"] != TOOL]) for p in rows]
    require(unchanged_articles(papers) == unchanged_articles(json.loads(before[META[0]])), "Unrelated article changed")
    scope.update(previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing", qualified_family_credit=1,
                 new_native_family_credit=1, new_upstream_family_credit=0, new_observations=0, counts=n)
    after = {p: encode(v) for p, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, scope, registry])}
    after[HANDOVER] = handover(before[HANDOVER], n, detail, action)
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, "
              f"{n['upstream']} upstream) · 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("OmniPath signaling and regulatory interactions", counts, detail, action, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage", choices=["source", "qualified"], required=True)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--apply", action="store_true")
    args = cli.parse_args()
    if args.stage == "source":
        s = source_record(args.xml_cache, args.apply)
        print(f"{s['articles_checked']} articles verified; {s['distinct_paper_tool_uses']} existing study uses.")
    else:
        missing = [name for name in EVIDENCE if not (ROOT / DIR / name).is_file()]
        if missing:
            cli.exit(3, "SKIP3. Missing qualification records: " + ", ".join(missing) + ". Rerun after verification.\n")
        old, new = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
        print(json.dumps(totals(), sort_keys=True))
