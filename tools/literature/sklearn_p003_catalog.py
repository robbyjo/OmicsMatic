"""Publish the P003 t-SNE operation from an immutable qualification and frozen source catalog."""
import argparse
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

BASE = "5781784fe25758522388aa12a5538ee42d4973e7"
DIR = "docs/literature/scikit-learn/"
SCOPE = "docs/literature/sklearn-p003/CATALOG-SCOPE.json"
REGISTRY = "docs/literature/sklearn-p003/REGISTRY.json"
GUIDE = "literature/scikit-learn/TSNE.md"
NUMERICAL = "docs/literature/numerical-package-review/README.md"
ROLE_GUIDE = "docs/literature/numerical-package-review/SCIKIT-LEARN.md"
ROLE_EVIDENCE = "docs/literature/numerical-package-review/SCIKIT-LEARN.json"
EXACT_CONTROLS = "src/test/resources/tsne/provenance.json"
COMMAND = "sklearn tsne"
EXACT = "cell-embed --method tsne"
TSNE_HASH = "560ac5d2bf7bd0d360368be3db40d7da3cbeea427efe856f562781f8ef714a14"
YJ_HASH = "d4e62ddf010a30cf293384992a576d11d1522afabd0e436bf4f763c3b702881a"
P003_DOI = "10.1038/s41586-025-09890-3"
OPERATION = ("Java and a version-checked scikit-learn adapter fit two-dimensional Euclidean Barnes–Hut "
             "t-SNE on labeled observations. The original adapter also supports exact t-SNE. "
             "Versions 1.1.3, 1.3.2 and 1.7.1 provide reference settings for initialization and learning rate.")
ACTIONS = ("For P003 supply one row per genomic region with RAD, LAF, TransAB, RG, SpD and ICP, "
           "and standardize each feature once. Use perplexity 80, 300 iterations and seed 123. "
           "Report the selected scikit-learn release, initialization and learning rate because the paper omits them. "
           "Inspect neighborhood preservation and the recorded iteration status before interpreting clusters. "
           "For SKIP3 restore the named input or select an interpreter containing the requested release with --python. "
           "For FAIL2 correct the reported problem and retry in a fresh output directory.")
PENDING = "The separate P003 Yeo–Johnson transformation before SPIN state modeling still needs validation."


def qualification(commit):
    require(re.fullmatch(r"[a-f0-9]{40}", commit), "Supply an immutable P003 science commit")
    source = raw_git(commit, DIR + "P003-QUALIFICATION.json")
    proof = json.loads(source)
    require(proof.get("status") == "PASS" and re.fullmatch(r"[a-f0-9]{64}", proof.get("jar_sha256", ""))
            and all(isinstance(proof.get(key), str) and proof[key].strip() for key in ("study_note", "headline")),
            "Incomplete P003 science qualification")
    evidence = proof.get("evidence_sha256")
    require(isinstance(evidence, dict) and evidence, "Missing P003 public evidence")
    for name, digest in evidence.items():
        require(re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]*", name)
                and name != "P003-QUALIFICATION.json" and re.fullmatch(r"[0-9a-f]{64}", digest),
                "Invalid P003 evidence record: " + name)
        payload = raw_git(commit, DIR + name)
        require(hashlib.sha256(payload).hexdigest() == digest, "Changed P003 evidence: " + name)
        if name.endswith(".json"):
            item = json.loads(payload)
            if isinstance(item, dict) and "jar_sha256" in item:
                require(item["jar_sha256"] == proof["jar_sha256"], "Different JAR in " + name)
    return dict(proof, science_commit=commit, qualification_sha256=hashlib.sha256(source).hexdigest())


def refresh_handover(body, old_registry, proof):
    blocks = body.decode().split("\n\n")
    blocks[1] = replace_once(blocks[1], old_registry.removeprefix("docs/literature/"),
                             REGISTRY.removeprefix("docs/literature/"))
    priority, = (i for i, b in enumerate(blocks) if b.startswith("**Next implementation priority.**"))
    require("4D nucleome" in blocks[priority], "Missing preceding P003 priority")
    blocks[priority] = ("**Next implementation priority.** P014 used scikit-learn scaling and PLSRegression "
                        "for partial least squares discriminant analysis of human metabolites. Compare this "
                        "operation with the published data, then evaluate the related P024 partial least squares "
                        "comparison for predicting neuropathology and dementia. "
                        "[P014 methods](https://doi.org/10.1038/s41586-025-09843-w) · "
                        "[P024 methods](https://doi.org/10.1038/s41586-025-09573-z)")
    remaining, = (i for i, b in enumerate(blocks) if b.startswith("**Remaining numerical software.**"))
    blocks[remaining] = replace_once(blocks[remaining], "25 scikit-learn", "24 scikit-learn")
    blocks.insert(2, proof["headline"] + " " + PENDING + " [P003 data, command and limits](scikit-learn/TSNE.md)")
    return "\n\n".join(blocks).encode()


def verify_method_source(base, paper):
    require(paper["doi"] == P003_DOI and paper["pmcid"] == "PMC12804090"
            and paper["xml_sha256"] == "ba8bdba91bac062550a30b47fa2f0dba8a5caef915fedf15ee341d4c5bda6370",
            "The P003 source article changed")
    review = json.loads(raw_git(base, ROLE_EVIDENCE))
    reviewed, = (r for r in review["papers"] if r["paper_id"] == "P003")
    require(reviewed["doi"] == paper["doi"] and reviewed["xml_sha256"] == paper["xml_sha256"]
            and not reviewed["reported_versions"]
            and {(r["paragraph_index"], r["paragraph_sha256"]) for r in reviewed["evidence"]}
            == {(106, YJ_HASH), (128, TSNE_HASH)}, "The immutable scikit-learn source roles changed")


def refresh_family(tool, provider, papers, reviews, proof):
    label = tool["id"]
    require(tool["implementation_status"] == provider["current_coverage"] == "native-subset-validated",
            "Unexpected preceding family credit for " + label)
    roles = {}
    for paper in papers:
        pid = paper["paper_id"]
        matches = [u for u in paper["tools"] if u["tool_id"] == label]
        if not matches:
            continue
        use, = matches
        entry = reviews[(paper["pmcid"], label)]
        require(use["use_summary"] == entry["use_summary"]
                and use["evidence_paragraph_sha256"] == entry["evidence_paragraph_sha256"],
                "Source-review disagreement for " + pid + " " + label)
        roles[pid] = dict(use_summary=use["use_summary"], primary=dict(section=use["evidence_section"]))
        if pid != "P003":
            continue
        index, digest = (106, YJ_HASH) if label == "scikit-learn" else (128, TSNE_HASH)
        require(use["evidence_paragraph_index"] == index and use["evidence_paragraph_sha256"] == digest,
                "P003 primary source differs for " + label)
        for row in (use, entry):
            row["superseded_implementation_scope_note"] = row["implementation_scope_note"]
            row["implementation_scope_note"] = proof["study_note"] + (" " + PENDING if label == "scikit-learn" else "")
            row["tsne_qualification"] = dict(record=SCOPE, tested_operation=COMMAND,
                                             evidence_paragraph_index=128, evidence_paragraph_sha256=TSNE_HASH)
            if label == "scikit-learn":
                row["superseded_estimator_qualification"] = row["estimator_qualification"]
                row["estimator_qualification"] = dict(record=SCOPE, status="tested-t-SNE-operation",
                                                      pending_operation="Yeo-Johnson power transformation")
    require(set(tool["papers"]) == set(roles) and len(roles) == tool["paper_count"], "Missing " + label + " role")
    summaries = {pid:r["use_summary"] for pid,r in roles.items()}
    if label == "scikit-learn":
        require(summaries == tool["paper_role_coverage"] and tool["paper_roles_with_tested_operation"] == ["P234"]
                and tool["current_qualification"] == DIR + "CATALOG-SCOPE.json"
                and tool["current_documentation"] == DIR + "PCA.md" and tool["paper_count"] == 26,
                "Preceding PCA scope changed")
        commands = ["sklearn pca", COMMAND]
        qualifications = {"sklearn pca":tool["current_qualification"], COMMAND:SCOPE}
        docs = {"sklearn pca":tool["current_documentation"], COMMAND:"docs/" + GUIDE}
        tested = ["P003", "P234"]
    else:
        require(set(roles) == {"P003","P017","P047","P053","P055","P069"}
                and tool["existing_source"].endswith("/embedding/Tsne.java"), "Preceding exact t-SNE scope changed")
        commands = [EXACT, COMMAND]
        qualifications = {EXACT:EXACT_CONTROLS, COMMAND:SCOPE}
        docs = {EXACT:DATA + "/README.md", COMMAND:"docs/" + GUIDE}
        tested = ["P003"]
    for row in (tool, provider):
        previous = row["coverage_note"]
        row.setdefault("superseded_coverage_notes", []).append(previous)
        if label == "tsne":
            row["coverage_note"] = ("The cell-embed command supplies seeded exact t-SNE for up to 2,000 observations. "
                                    "Its affinities, KL divergence and gradient have independent reference checks. " + OPERATION)
        else:
            row["coverage_note"] = previous + " " + OPERATION
    tool.update(implementation_scope=tool["coverage_note"], native_commands=commands, public_commands=commands,
                upstream_commands=[COMMAND + " --python EXE"], qualification_by_command=qualifications,
                documentation_by_command=docs, current_qualification=SCOPE, current_documentation="docs/" + GUIDE,
                validation_note=tool["validation_note"] + " " + ACTIONS,
                study_validation_note=" ".join(filter(None, (tool.get("study_validation_note"), proof["study_note"]))),
                paper_role_coverage=summaries, paper_roles_with_tested_operation=tested,
                unvalidated_paper_package_roles=sorted(set(roles) - set(tested)), source_roles_reviewed=len(roles),
                public_CLI_available=True, global_CLI_dispatch_available=True, project_adapter_available=True,
                native_workflow_available=True, full_study_workflows_reproduced=False,
                new_scoped_integration_credit=0, new_native_family_credit=0, new_upstream_family_credit=0)
    return tool, roles


def transition(base, proof):
    before, papers, tools, summary, ledger, providers, registry, counts, old_notice = read_baseline(base)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    require(registry == "docs/literature/numpy-p204/REGISTRY.json" and old_notice == "numpy-p204-notice",
            "Unexpected preceding catalog")
    expected = dict(papers=250, named_labels=608, reviewed_uses=3138, pending_uses=0,
                    scoped_families=449, native=189, upstream=260, missing_labels=136)
    require(all(counts[k] == v for k,v in expected.items()), "Unexpected preceding corpus counts")
    extension = summary["released_code_extension"]
    require(extension["combined_distinct_tools"] == 620 and extension["combined_documented_observations"] == 3152,
            "Unexpected combined corpus")
    verify_method_source(base, next(p for p in papers if p["paper_id"] == "P003"))
    reviews = {(r["pmcid"],r["tool_id"]): r for r in ledger["reviews"]}
    groups = []
    for name in ("scikit-learn", "tsne"):
        tool, = (r for r in tools if r["id"] == name)
        provider, = (r for r in providers if r["id"] == name)
        groups.append(refresh_family(tool, provider, papers, reviews, proof))
    summary.update(current_effective_registry=REGISTRY, sklearn_tsne_scope=SCOPE)
    require(not any(reconcile_named_coverage(tools, providers)["provider_fields_corrected"].values())
            and validate(papers, tools, summary, ledger, providers) == counts,
            "Catalog counts or family credits changed")
    record = dict(status="verified", previous_catalog=base, prior_counts=counts, counts=counts,
                  previous_sklearn_scope=DIR+"CATALOG-SCOPE.json", previous_exact_tsne_controls=EXACT_CONTROLS,
                  evidence=proof, qualified_scope=OPERATION, required_actions=ACTIONS, applied_papers=["P003"],
                  applied_labels=["scikit-learn","tsne"], source_roles_preserved={"scikit-learn":26,"tsne":6},
                  new_article_observations=0, new_scoped_integration_credit=0, new_native_family_credit=0,
                  new_upstream_family_credit=0)
    after = {name:encode(value) for name,value in zip([*META[:3],META[7],REGISTRY,SCOPE],
                                                      [papers,tools,summary,ledger,providers,record])}
    after[HANDOVER] = refresh_handover(before[HANDOVER], registry, proof)
    before[NUMERICAL] = raw_git(base, NUMERICAL)
    after[NUMERICAL] = replace_once(before[NUMERICAL].decode(), "Seven further NumPy attributions, 12 SciPy "
                                    "attributions and 25 scikit-learn attributions",
                                    "P003 now has a native and original scikit-learn t-SNE comparison. " + PENDING
                                    + " [P003 comparison](../scikit-learn/TSNE.md) Seven further NumPy attributions, "
                                      "12 SciPy attributions and 24 scikit-learn attributions").encode()
    before[ROLE_GUIDE] = raw_git(base, ROLE_GUIDE)
    marker = "| Paper | Role | Reported scikit-learn |"
    after[ROLE_GUIDE] = replace_once(before[ROLE_GUIDE].decode(), marker,
                                    proof["headline"] + " " + PENDING + " [P003 comparison](../scikit-learn/TSNE.md)\n\n"
                                    + marker).encode()
    census = ("250 papers · 620 distinct names · 449 validated families "
              "(189 native, 260 upstream) · 3,152 documented observations · 136 missing article-text labels")
    notice = ("P003 chromatin structure t-SNE", census, proof["headline"], ACTIONS, GUIDE,
              "sklearn-p003-notice", old_notice)
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice))
    old = "(t.tool_id==='numpy'&&p.paper_id==='P204')?'<p>'+esc(t.implementation_scope_note)"
    new = old.replace(")?'", ")||(p.paper_id==='P003'&&['scikit-learn','tsne'].includes(t.tool_id))?'")
    after[META[8]] = replace_once(after[META[8]].decode(), old, new).encode()
    update_checksums(before, after)
    return before, after, record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default=BASE)
    parser.add_argument("--study", required=True, help="Immutable P003 science commit")
    mode = parser.add_mutually_exclusive_group(required=True)
    for name in ("plan", "apply", "check"):
        mode.add_argument("--" + name, action="store_true")
    args = parser.parse_args()
    before, after, record = transition(args.base, qualification(args.study))
    if args.apply:
        (ROOT / REGISTRY).parent.mkdir(exist_ok=True)
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(dict(counts=record["counts"], files=sorted(after))))
