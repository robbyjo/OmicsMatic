"""Admit six source-reviewed package names and their individual roles to the frozen 250-paper catalog."""
import argparse
from collections import Counter
import hashlib
import importlib.util
import json
from pathlib import Path
import re

from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from dragen_catalog import encode, raw_git
from hprep_catalog import ROOT, DATA, META, SUMS, HANDOVER
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

DIR = "docs/literature/numerical-package-review/"
GUIDE = "literature/numerical-package-review/README.md"
REGISTRY, SCOPE = DIR + "REGISTRY.json", DIR + "CATALOG-SCOPE.json"
NOTICE = "numerical-package-review-notice"
FILES = ("SOURCE-MATCHES.json", "FIVE-PACKAGES.json", "SCIKIT-LEARN.json")
ROLES = {
    "numpy": "Numerical array operations, linear algebra and polynomial fitting",
    "scipy": "Scientific algorithms and statistical tests",
    "scikit-learn": "Machine learning, dimensionality reduction, imputation and evaluation",
    "statsmodels": "Statistical modeling, inference and multiple-testing procedures",
    "semopy": "Structural equation modeling for mediation analysis",
    "diana": "ImageJ object-based image colocalization analysis",
}
CONTEXTS = {"analysis": "analysis-method-description", "comparison-only": "benchmark-or-comparison",
            "library-list-only": "software-inventory-attribution"}
DETAIL = ("The frozen articles identify six additional packages in 59 paper–package observations across 39 papers. "
          "Forty-eight describe analysis, three describe executed comparators, and eight identify a library "
          "without assigning it a specific method.")
ACTION = ("Each package still needs an independently validated implementation of its documented workflow. "
          "Use the paper-specific operation and release when preparing a comparison. A dependency list alone "
          "does not identify an estimator or justify a reproduction claim.")


def totals():
    return json.loads((ROOT / SCOPE).read_bytes())["counts"]


def load_scan():
    path = Path(__file__).parent / "numerical-package-review/scan.py"
    spec = importlib.util.spec_from_file_location("numerical_source_screen", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def coordinate(record):
    if "paragraph_index" in record:
        return ("paragraph", record["paragraph_index"])
    return ("list", record["list_paragraph_ordinal"])


def source_roles(evidence_commit, xml_dir):
    scan = load_scan()
    files = {f: (ROOT / DIR / f).read_bytes() for f in FILES}
    if evidence_commit:
        for name, data in files.items():
            require(raw_git(evidence_commit, DIR + name) == data, "Unpublished adjudication differs: " + name)
    packages = json.loads(files["FIVE-PACKAGES.json"])["packages"]
    packages["scikit-learn"] = {"name": "scikit-learn", "papers": json.loads(files["SCIKIT-LEARN.json"])["papers"]}
    require(set(packages) == ROLES.keys(), "Expected six independently identified packages")
    live = list(scan.scan(ROOT / META[0], xml_dir))
    require([p for p, _, _ in live] == json.loads(files["SOURCE-MATCHES.json"]), "Frozen source screen differs")
    pointers = {(p["tool"], p["paper_id"], coordinate(p)): (p, text) for p, _, text in live}
    consumed = set()
    for tool, package in packages.items():
        for paper in package["papers"]:
            require(paper["role_class"] in CONTEXTS, "Unknown paper role " + paper["role_class"])
            for item in paper["evidence"]:
                key = (tool, paper["paper_id"], coordinate(item))
                require(key not in consumed and key in pointers, "Missing or duplicate adjudication: " + str(key))
                ptr, _ = pointers[key]
                require(all(item[k] == ptr[k] for k in ("section", "paragraph_sha256")) and
                        all(paper[k] == ptr[k] for k in ("doi", "pmcid", "xml_sha256")), "Evidence differs: " + str(key))
                consumed.add(key)
    require(consumed == pointers.keys() and len(live) == 105, "Incomplete numerical source review")
    return packages, pointers, scan.PATTERNS, {k: hashlib.sha256(v).hexdigest() for k, v in files.items()}


def add_family(tool, package, pattern, pointers, papers, ledger):
    name = package["name"]
    proof = DIR + ("SCIKIT-LEARN.json" if tool == "scikit-learn" else "FIVE-PACKAGES.json")
    qualification = f"The cited {name} article roles have been reviewed. Package-specific execution and independent validation are pending."
    provider = dict(id=tool, name=name, pattern="(?i:" + pattern.pattern + ")", role=ROLES[tool],
                    current_coverage="missing", existing_source=None, coverage_note=qualification)
    covered = {}
    for reviewed in package["papers"]:
        pid = reviewed["paper_id"]
        p = papers[pid]
        require(p["doi"] == reviewed["doi"] and p["xml_sha256"] == reviewed["xml_sha256"] and
                all(x["tool_id"] != tool for x in p["tools"]), "Existing or inconsistent observation: " + pid + " " + tool)
        evidence = reviewed["evidence"]
        primary = next((e for e in evidence if e["role_class"] in
                        ("analysis", "analysis-with-attribution-error", "executed-comparator")), evidence[0])
        ptr, text = pointers[(tool, pid, coordinate(primary))]
        match = pattern.search(text)
        require(match is not None, "Primary source name missing")
        versions = list(reviewed["reported_versions"])
        near = primary.get("reported_package_version")
        if near is None:
            # Do not move a version in a software list onto an estimator reported elsewhere.
            near = next((v for v in versions if re.match(r"^[^0-9]{0,22}" + re.escape(v) + r"(?![.0-9])",
                                                         text[match.end():])), None)
        fields = dict(tool_id=tool, analysis_role=ROLES[tool], use_summary=reviewed["scientific_role"],
                      implementation_scope_note=qualification, usage_context=CONTEXTS[reviewed["role_class"]],
                      matched_text=match.group(), evidence_section=primary["section"],
                      evidence_paragraph_sha256=primary["paragraph_sha256"], evidence_selection="individually-reviewed-paragraph",
                      evidence_locator=p["fulltext_url"] + " (section: " + primary["section"] + ")",
                      source_role_qualification=dict(record=proof, paper_role=reviewed["role_class"],
                                                     evidence_count=len(evidence)), reported_package_versions=versions)
        if "paragraph_index" in primary:
            fields["evidence_paragraph_index"] = primary["paragraph_index"]
        else:
            fields.update({"evidence_" + k: primary[k] for k in ("anchor_kind", "list_paragraph_ordinal", "xml_id", "xpath") if k in primary})
        use = dict(fields, tool=name, version_reported_near_name=near,
                   review_status="usage-summary-reviewed; paper-wide-completeness-review-open")
        # Preserve order of all prior records while inserting the new tool deterministically.
        offset = next((i for i, other in enumerate(p["tools"]) if other["tool_id"] > tool), len(p["tools"]))
        p["tools"].insert(offset, use)
        ledger["reviews"].append(dict(fields, pmcid=p["pmcid"], doi=p["doi"], version_reported=near))
        covered[pid] = dict(use_summary=reviewed["scientific_role"],
                            primary={"section": primary["section"], "sha256": ptr["paragraph_sha256"]})
    entry = dict(provider, papers=sorted(covered), paper_count=len(covered), implementation_status="missing",
                 implementation_source=None, implementation_scope=qualification, validation_note=ACTION,
                 current_documentation="docs/" + GUIDE, source_role_qualification=proof,
                 source_roles_reviewed=len(covered), paper_role_coverage={k: v["use_summary"] for k,v in covered.items()},
                 new_scoped_integration_credit=0, new_native_family_credit=0, new_upstream_family_credit=0)
    return provider, entry, covered


def handover(original, previous, counts, extra, registry):
    blocks = original.decode().split("\n\n")
    old = blocks[1]
    pairs = [(f"{previous['observations']:,} cataloged paper–tool observations", f"{counts['observations']:,} cataloged paper–tool observations"),
             (f"{previous['named_labels']} named tools", f"{counts['named_labels']} named tools"),
             (f"{previous['missing_labels']} missing labels", f"{counts['missing_labels']} missing labels"),
             (f"{extra['combined_distinct_tools']-5} distinct names", f"{extra['combined_distinct_tools']} distinct names"),
             (f"{extra['combined_documented_observations']-59:,} documented observations", f"{extra['combined_documented_observations']:,} documented observations"),
             (registry.removeprefix("docs/literature/"), REGISTRY.removeprefix("docs/literature/"))]
    for old_value,new_value in pairs:
        require(old.count(old_value) == 1, "Unexpected handover baseline: " + old_value)
        old = old.replace(old_value,new_value)
    blocks[1] = old
    index = 3 if blocks[2].startswith("**HPRep validation in progress.**") else 2
    blocks.insert(index, "**Numerical and imaging package review.** " + DETAIL + " " + ACTION +
                  " [Package roles and evidence](numerical-package-review/README.md)")
    return "\n\n".join(blocks).encode()


def transition(base, evidence_commit, xml_dir):
    before = {n: raw_git(base, n) for n in [*META, SUMS, HANDOVER]}
    papers, tools, summary, ledger = [json.loads(before[n]) for n in [*META[:3], META[7]]]
    previous_registry = summary["current_effective_registry"]
    providers = json.loads(raw_git(base, previous_registry))
    prior = validate(papers,tools,summary,ledger,providers)
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    packages, pointers, patterns, hashes = source_roles(evidence_commit,xml_dir)
    require(not ROLES.keys() & {t["id"] for t in [*tools, *providers]}, "A target package already has a provider")
    by_id = {p["paper_id"]:p for p in papers}
    groups = []
    for tool, package in sorted(packages.items()):
        provider, entry, roles = add_family(tool, package, patterns[tool], pointers, by_id, ledger)
        providers.append(provider)
        tools.append(entry)
        groups.append((entry, roles))
    added = sum(len(roles) for _,roles in groups)
    require(added == 59 and len(set.union(*(set(v) for _,v in groups))) == 39, "Reviewed additions differ")
    summary.update(paper_tool_observations=prior["observations"]+added, distinct_named_tools=len(tools),
                   reviewed_tool_uses=len(ledger["reviews"]), implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)),
                   current_effective_registry=REGISTRY, numerical_package_source_review=SCOPE)
    extension=summary["released_code_extension"]
    code_names = {x["name"].casefold() for p in papers for x in p.get("released_code_tools", [])}
    remaining_names = sorted(code_names - {x["id"] for x in tools})
    require(set(extension["released_code_only_names"])-set(remaining_names)=={"numpy"} and
            len(remaining_names)==len(extension["released_code_only_names"])-1, "Unexpected change in released-code coverage")
    extension.update(article_named_tools=len(tools), released_code_only_names=remaining_names,
                     added_named_tools=len(remaining_names), combined_distinct_tools=len(tools)+len(remaining_names),
                     article_text_uses=summary["paper_tool_observations"],
                     combined_documented_observations=summary["paper_tool_observations"]+extension["released_code_uses"])
    require(extension["released_code_uses"] == 14, "Changed released-code use count")
    corrected = reconcile_named_coverage(tools,providers)
    require(not any(corrected["provider_fields_corrected"].values()), "Other inventory coverage changed")
    counts = validate(papers,tools,summary,ledger,providers)
    for key, delta in {"native":0,"upstream":0,"scoped_families":0,"pending_uses":0,
                       "named_labels":6,"missing_labels":6,"provider_definitions":6,"observations":59,"reviewed_uses":59}.items():
        require(counts[key] == prior[key]+delta, "Unexpected change in " + key)
    role_counts = dict(Counter(p["role_class"] for pack in packages.values() for p in pack["papers"]))
    require(role_counts=={"analysis":48,"comparison-only":3,"library-list-only":8},"Adjudicated role classes differ")
    scope = dict(status="source-role-review-complete", base_catalog_commit=base, evidence_commit=evidence_commit,
                 prior_counts=prior, counts=counts, source_sha256=hashes, screened_papers=250,
                 matched_paragraphs=len(pointers), represented_papers=39, new_observations=added, new_family_credits=0,
                 paper_role_counts=role_counts, observations_by_package={t["id"]:len(v) for t,v in groups},
                 combined_distinct_tools=extension["combined_distinct_tools"],
                 combined_documented_observations=extension["combined_documented_observations"])
    outputs = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SCOPE],[papers,tools,summary,ledger,providers,scope])}
    outputs[HANDOVER] = handover(before[HANDOVER],prior,counts,extension,previous_registry)
    heading = (f"250 papers · {extension['combined_distinct_tools']} distinct tool names · {counts['scoped_families']} validated families "
               f"({counts['native']} native, {counts['upstream']} upstream) · {counts['observations']:,} article-text uses plus "
               f"14 released-code uses · {extension['combined_documented_observations']:,} documented observations · "
               f"{counts['missing_labels']} missing article-text labels")
    old_notice = re.search(rb'<body><aside id="([^"]+)"',before[META[8]])
    require(old_notice is not None, "Current catalog notice missing")
    notice = ("Numerical and imaging packages in the source papers",heading,DETAIL,ACTION,GUIDE,NOTICE,old_notice[1].decode())
    outputs.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice,"Paper roles and evidence"))
    update_checksums(before,outputs)
    return before,outputs,scope


if __name__ == "__main__":
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument("--base", required=True, help="Immutable 40-character pre-admission catalog commit")
    args.add_argument("--evidence", help="Immutable commit containing all three numerical review input files")
    args.add_argument("--xml-dir", type=Path, required=True)
    action = args.add_mutually_exclusive_group(required=True)
    for opt in ("plan","apply","check"):
        action.add_argument("--"+opt,action="store_true")
    opts=args.parse_args()
    if not re.fullmatch("[0-9a-f]{40}",opts.base) or (opts.evidence and not re.fullmatch("[0-9a-f]{40}",opts.evidence)):
        args.error("Specify immutable 40-character commit IDs.")
    if not opts.plan and not opts.evidence:
        args.error("--apply and --check require the published evidence commit.")
    before,after,record=transition(opts.base,opts.evidence,opts.xml_dir)
    if not opts.plan:
        update_outputs(ROOT,DATA,SUMS,before,after,opts.apply)
    print(json.dumps(record))
