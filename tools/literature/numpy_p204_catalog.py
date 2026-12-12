"""Publish the qualified P204 NumPy operation while preserving all existing family credits."""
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
from paper_role_publication import publish_review_views, require, update_outputs

BASE = "af6c24f0e85faf0ef1310bad3f5f2d3660ad665d"
DIR = "docs/literature/numpy/"
SCOPE = "docs/literature/numpy-p204/CATALOG-SCOPE.json"
REGISTRY = "docs/literature/numpy-p204/REGISTRY.json"
GUIDE = "literature/numpy/P204.md"
NUMERICAL = "docs/literature/numerical-package-review/README.md"
STATUS = "native-subset-validated"
NOTICE = "numpy-p204-notice"
COMMAND = "numpy gene-ld"
OPERATION = ("Java and a version-checked NumPy 1.23.5 adapter calculate counted-allele frequency, "
             "minor allele frequency and signed within-gene dosage correlations. An optional sample "
             "subset estimates LD while retaining the full cohort's frequencies.")
ACTION = ("Preserve variant order and allele coding when combining signed LD with effect estimates. "
          "Inspect the called-sample counts, undefined correlations and any identity completion. "
          "Check the missing-dosage policy before interpreting the matrix. "
          "For SKIP3 restore the named input or supply a NumPy 1.23.5 interpreter with --python. "
          "For FAIL2 correct the input or sample selection and use a fresh output directory. "
          "The 390,865-participant UK Biobank refit was skipped because the study genotypes and harmonized inputs require controlled access.")


def qualification(commit):
    require(re.fullmatch(r"[a-f0-9]{40}", commit), "Supply an immutable P204 science commit")
    source = raw_git(commit, DIR + "P204-QUALIFICATION.json")
    proof = json.loads(source)
    require(proof["status"] == "PASS" and re.fullmatch(r"[a-f0-9]{64}", proof["jar_sha256"])
            and all(isinstance(proof[key], str) and proof[key].strip() for key in ("study_note", "headline")),
            "Incomplete P204 science qualification")
    observed = proof["observed_data_evidence"]
    example = proof["author_example_evidence"]
    evidence = proof["evidence_sha256"]
    require(observed != example and {observed, example} <= evidence.keys(), "Missing distinct P204 comparisons")
    for name, digest in evidence.items():
        require(re.fullmatch(r"[a-zA-Z0-9_-]+\.[a-zA-Z0-9]+", name)
                and re.fullmatch(r"[a-f0-9]{64}", digest), "Invalid evidence record " + name)
        content = raw_git(commit, DIR + name)
        require(hashlib.sha256(content).hexdigest() == digest, "Changed P204 evidence " + name)
        if name in (observed, example):
            record = json.loads(content)
            if "jar_sha256" in record:
                require(record["jar_sha256"] == proof["jar_sha256"], "Mismatched P204 JAR in " + name)
    return dict(proof, science_commit=commit, qualification_sha256=hashlib.sha256(source).hexdigest())


def replace_once(body, old, new):
    require(body.count(old) == 1, "Unexpected text in the preceding catalog: " + old[:95])
    return body.replace(old, new)


def handover(body, registry, detail):
    blocks = body.decode().split("\n\n")
    blocks[1] = replace_once(blocks[1], registry.removeprefix("docs/literature/"),
                             REGISTRY.removeprefix("docs/literature/"))
    priority, = (i for i, b in enumerate(blocks) if b.startswith("**Next implementation priority.**"))
    require("P204's NumPy" in blocks[priority], "Unexpected preceding priority")
    blocks[priority] = ("**Next implementation priority.** Compare the scikit-learn t-SNE embedding of "
                        "chromatin structure features in P003, the human 4D nucleome study. Its published "
                        "methods identify the input feature classes. Twenty-five scikit-learn paper roles "
                        "still await operation-specific validation. The six MaxQuant and three MSFragger "
                        "paper roles still await licensed execution. [Scikit-learn paper roles]"
                        "(numerical-package-review/SCIKIT-LEARN.md) · [P003 methods](https://doi.org/10.1038/s41586-025-09890-3)")
    remaining, = (i for i, b in enumerate(blocks) if b.startswith("**Remaining numerical software.**"))
    blocks[remaining] = replace_once(blocks[remaining], "Eight NumPy", "Seven NumPy")
    blocks.insert(2, detail + " [P204 data, command and limits](numpy/P204.md)")
    return "\n\n".join(blocks).encode()


def transition(base, proof):
    before, papers, tools, summary, ledger, providers, registry, counts, old_notice = read_baseline(base)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    require(registry == "docs/literature/statsmodels/REGISTRY.json" and old_notice == "statsmodels-regression-notice",
            "Unexpected preceding registry or browser notice")
    expected = {"papers":250, "named_labels":608, "reviewed_uses":3138, "pending_uses":0,
                "scoped_families":449, "native":189, "upstream":260, "missing_labels":136}
    require(all(counts[k] == v for k, v in expected.items()), "Unexpected reviewed corpus baseline")
    extension = summary["released_code_extension"]
    require(extension["combined_distinct_tools"] == 620 and extension["combined_documented_observations"] == 3152,
            "Unexpected combined corpus")
    tool, = (r for r in tools if r["id"] == "numpy")
    provider, = (r for r in providers if r["id"] == "numpy")
    require(tool["implementation_status"] == provider["current_coverage"] == STATUS
            and tool["paper_roles_with_tested_operation"] == ["P007", "P009"]
            and tool["paper_count"] == len(tool["paper_role_coverage"]) == 10,
            "Unexpected preceding NumPy coverage")
    sklearn, = (r for r in tools if r["id"] == "scikit-learn")
    require("t-SNE" in sklearn["paper_role_coverage"]["P003"], "Missing source for next implementation priority")

    prior_scope = tool["current_qualification"]
    require(prior_scope == DIR + "CATALOG-SCOPE.json", "Unexpected preceding NumPy qualification")
    roles = tool["paper_role_coverage"]
    views = {}
    for p in papers:
        pid = p["paper_id"]
        if pid not in roles:
            continue
        use, = (r for r in p["tools"] if r["tool_id"] == "numpy")
        review, = (r for r in ledger["reviews"] if r["pmcid"] == p["pmcid"] and r["tool_id"] == "numpy")
        require(use["use_summary"] == roles[pid] == review["use_summary"]
                and use["evidence_paragraph_sha256"] == review["evidence_paragraph_sha256"], "Changed source for " + pid)
        views[pid] = dict(use_summary=roles[pid], primary=dict(section=use["evidence_section"]))
        if pid != "P204":
            continue
        require(p["pmcid"] == "PMC12808971" and p["doi"] == "10.1016/j.ajhg.2025.09.012"
                and p["xml_sha256"] == "19095a8cf795209c6a2cfb83096a9dddd3cecfe3915390f841d2ff5f7ed6d4cf"
                and use["reported_package_versions"] == ["1.23.5"] and use["evidence_paragraph_index"] == 36
                and use["evidence_paragraph_sha256"] == "d435fa8afc7f400f4d00922a09b7c26d662c6246b36386e09ad6b830708d1930",
                "P204 source attribution has changed")
        for row in (use, review):
            row["implementation_scope_note"] = proof["study_note"]
            row["numpy_qualification"] = dict(record=SCOPE, tested_paper_operation=True,
                                              uk_biobank_participant_refit=False)
    require(views.keys() == roles.keys(), "A NumPy paper is missing")
    for row in (tool, provider):
        previous = row["coverage_note"]
        row.setdefault("superseded_coverage_notes", []).append(previous)
        row["coverage_note"] = previous + " " + OPERATION
    tool["implementation_scope"] = tool["coverage_note"]
    for field, addition in (("native_commands", COMMAND), ("upstream_commands", COMMAND + " --python EXE"),
                            ("public_commands", COMMAND)):
        require(addition not in tool[field], "P204 command already registered")
        tool[field].append(addition)
    tested = sorted([*tool["paper_roles_with_tested_operation"], "P204"])
    tool.update(current_qualification=SCOPE, current_documentation="docs/" + GUIDE,
                qualification_by_command={"numpy polyfit":prior_scope, COMMAND:SCOPE},
                documentation_by_command={"numpy polyfit":tool["current_documentation"], COMMAND:"docs/"+GUIDE},
                validation_note=tool["validation_note"] + " " + ACTION,
                paper_roles_with_tested_operation=tested, unvalidated_paper_package_roles=sorted(roles.keys()-set(tested)),
                new_scoped_integration_credit=0, new_native_family_credit=0, new_upstream_family_credit=0)
    summary.update(current_effective_registry=REGISTRY, numpy_scope=SCOPE, numpy_polyfit_scope=prior_scope, numpy_p204_scope=SCOPE)
    require(not any(reconcile_named_coverage(tools,providers)["provider_fields_corrected"].values())
            and validate(papers,tools,summary,ledger,providers) == counts,
            "Family credits or paper counts changed")
    record = dict(status="verified", previous_catalog=base, previous_numpy_scope=prior_scope,
                  prior_counts=counts, counts=counts, evidence=proof, qualified_scope=OPERATION,
                  required_actions=ACTION, source_roles_preserved=len(roles), new_article_observations=0,
                  new_scoped_integration_credit=0, new_native_family_credit=0, new_upstream_family_credit=0)
    after = {name:encode(value) for name,value in zip([*META[:3],META[7],REGISTRY,SCOPE],
                                                      [papers,tools,summary,ledger,providers,record])}
    after[HANDOVER] = handover(before[HANDOVER], registry, proof["headline"])
    before[NUMERICAL] = raw_git(base, NUMERICAL)
    old = "Eight further NumPy attributions, 12 SciPy attributions and 25 scikit-learn attributions"
    new = ("P204 now has a native and original-release comparison of allele frequencies and signed LD. "
           "Its 390,865-participant UK Biobank refit requires controlled genotypes. "
           "[P204 comparison](../numpy/P204.md) Seven further NumPy attributions, 12 SciPy attributions and 25 scikit-learn attributions")
    after[NUMERICAL] = replace_once(before[NUMERICAL].decode(), old, new).encode()
    census = ("250 papers · 620 distinct names · 449 validated families "
              "(189 native, 260 upstream) · 3,152 documented observations · 136 missing article-text labels")
    notice = ("NumPy allele frequency and signed LD", census, proof["headline"], ACTION, GUIDE, NOTICE, old_notice)
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,views)],None,notice))
    # This row now has a measured paper-specific note. Display it with the implementation status.
    selector = "['sbayesr','depict','scarches'].includes(t.tool_id)?'<p>'+esc(t.implementation_scope_note)"
    replacement = selector.replace("].includes(t.tool_id)?", "].includes(t.tool_id)||(t.tool_id==='numpy'&&p.paper_id==='P204')?")
    after[META[8]] = replace_once(after[META[8]].decode(), selector, replacement).encode()
    update_checksums(before, after)
    return before, after, record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", default=BASE)
    parser.add_argument("--study", required=True)
    mode = parser.add_mutually_exclusive_group(required=True)
    for name in ("plan", "apply", "check"):
        mode.add_argument("--"+name, action="store_true")
    args = parser.parse_args()
    old, new, record = transition(args.base, qualification(args.study))
    if args.apply:
        (ROOT / REGISTRY).parent.mkdir(exist_ok=True)
    if not args.plan:
        update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
    print(json.dumps(record["counts"]))
